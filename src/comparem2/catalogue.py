"""The v3 tool set.

Thirteen tools. Selected 2026-09-01 as fourteen; sylph was removed 2026-09-02
when reading its paper showed the command could never have worked. See DESIGN.md
for what was dropped and why.

**Pin minimum versions.** An unpinned bioconda solve will happily pick a
years-old build to satisfy some other constraint, and the result resolves
cleanly but crashes at runtime. Both instances found so far were of exactly
this shape:

- `bakta` unpinned resolved to 1.8.1 (2023), which calls `pyrodigal.OrfFinder`
  — renamed `GeneFinder` in pyrodigal 3.x.
- `panaroo` unpinned resolved to 1.1.2 (2020), which imports `Bio.Alphabet`
  — removed in Biopython 1.78.

Neither is a solver failure. Only running the tool reveals them, which is why
the verification table in DESIGN.md tracks execution rather than installation.

Database sizes marked `size=` were measured from `content-length`; the rest are
`None` and must not be guessed at.
"""

from __future__ import annotations

import sys

# Aliased because the tool below is also called `biosynthesis`, and a spec that
# shadows the module it names its own script from is a trap waiting for the next
# edit. `carve_scip`/`carveme` avoids this by accident; this one does it on
# purpose.
from . import biosynthesis as biosynthesis_script
from . import carve_scip, steps
from .tools import Context, Database, Registry, Scope, Tool, View

# --- Environments --------------------------------------------------
# Six, grouped by dependency ecosystem. Every rule runs in one of them:
# Snakemake deploys the tools, and there is no mode in which the pipeline
# expects a tool on PATH.
#
# **This was two until 2026-09-07, and thirteen tools co-solving is what
# broke.** The single `main` environment stopped solving — not on one machine
# and not from new configuration, but from channel drift: the identical spec
# built a working 6.0 GB environment on thylakoid on 09-03 and, re-solved there
# on 09-07, failed after 6 min 46 s. The Perl stack is the fault line.
# `perl-bioperl` could not be placed, which took `mlst` and `panaroo` (through
# `prokka`) with it, while `mashtree` wanted `perl >=5.32.1` and
# `perl-bio-samtools` was offered only as perl 5.26/5.22 builds.
#
# **What a co-solve actually costs is the thing to learn from that.** Thirteen
# tools in one environment means thirteen sets of transitive constraints that
# must simultaneously hold, so any one ecosystem going bad upstream takes the
# other twelve down — and it did. Measured the same day on GenomeDK, every
# group below solves on its own in under 30 s where the thirteen-way solve
# fails after 4 min 07 s:
#
#     basic 12 s · annotation 14 s · gtdbtk 17 s · carveme 14 s
#     checkm2 26 s · perl 28 s
#
# The split is therefore by *ecosystem*, not by tool. Fourteen environments
# would still be wrong — it is v2's 25 in another form — but two was buying a
# disk saving with the pipeline's ability to install at all.
#
# **Floors stay mandatory.** An unconstrained bioconda spec lets the solver
# reach back years to satisfy some other package's constraint; both bakta and
# panaroo have resolved to builds that installed cleanly and crashed on first
# use. Each floor below is the version actually verified on linux-64.

# Small standalone binaries plus the two fetch tools. Nothing here has a deep
# dependency tree, which is why the database downloads that are a plain URL
# live here: this is the group least likely to stop solving.
BASIC_ENV = (
    "bioconda::seqkit>=2.13.0",
    "bioconda::skani>=0.3.2",
    "bioconda::snp-dists>=1.2.0",
    "bioconda::fasttree>=2.2.0",
    "bioconda::treecluster>=1.0.5",
    # treecluster and treeswift ask for a bare `python`, and conda-forge still
    # serves `python-1.6`, a 2016 upload with no dependencies, which satisfies
    # it. On 2026-12-07 a curl build linking OpenSSL 4 left no Python 3 that
    # fit, and the linux-64 solve took 1.6: `TreeCluster.py` gave a
    # SyntaxError. This floor excludes that package; it is not a measured
    # minimum. Python 3.15.2 is what ran treecluster in CI on 2026-11-23.
    #
    # The floor alone was not enough. conda 26.9.4 then satisfied it with
    # GraalPy 23.0.0's Python 3.10.8 (2023, 327 MB, a JVM build), which also
    # has no OpenSSL ceiling. It ran the demo, but nobody chose it. The ABI
    # spec admits CPython only, and the solve then takes the OpenSSL 3 curl.
    "conda-forge::python>=3.10",
    "conda-forge::python_abi=*=*_cp*",
    # For the two database fetches that are a plain URL. Present on any Linux,
    # declared because a rule gets exactly the environment it asks for.
    "conda-forge::curl",
    "conda-forge::tar",
)

# The Perl ecosystem, quarantined. These three co-solve (28 s) and it is their
# contact with everything else that failed — moving `panaroo` out alone was
# measured and still fails, so the group is all three or nothing.
PERL_ENV = (
    # Floored below the verified 2.35.0: mlst 2.34/2.35 need libxcrypt1, which
    # conda-forge ships for linux only, so 2.33.1 is what a non-linux
    # exploration resolves to. linux-64 is the supported platform and gets
    # 2.35.0; the lower floor keeps the macOS finding in STATUS.md reproducible.
    "bioconda::mlst>=2.33",
    "bioconda::mashtree>=1.4.6",
    "bioconda::panaroo>=1.5",
)

# The two BLAST/DIAMOND annotators. Both also own a database fetch that runs a
# tool binary — `bakta_db` and `amrfinder_update` — so those rules land here too.
ANNOTATION_ENV = (
    # db 6.x is required by bakta 1.12.x and refused by nothing else, so a
    # drifted pin would fetch a database the tool then rejects at runtime.
    "bioconda::bakta>=1.10",
    "bioconda::ncbi-amrfinderplus>=4.2.7",
)

# Alone because it is the most heavily pinned thing in the catalogue —
# gPlace, prodigal, hmmer, skani — and the one whose database is 60.8 GB.
GTDBTK_ENV = (
    # 2.7+ is required by the database: only it accepts r232, and an older
    # build installs cleanly and then refuses the data. 2.9+ is required by the
    # rule, which passes `--gplace_max_memory`: 2.7 and 2.8 place with pplacer
    # and stop on an argument they do not know.
    "bioconda::gtdbtk>=2.9",
)

# Carries `biosynthesis` too, which reads CarveMe's model with ReFramed —
# ReFramed comes with CarveMe and not with CompareM2. Alone because the solver
# build is part of the pinned surface here; see `carve_scip.py`.
#
# SCIP is pinned to a minor version, with a ceiling. conda-forge's pyscipopt
# 6.2.1 links `libscip.so.10.0` but accepts scip 10.1, whose library is
# `libscip.so.10.1`; a fresh solve on 2026-09-24 took 10.1.0,
# `import pyscipopt` failed, and reframed reported "No solver available." for
# every genome. The ceiling is also honest on its own terms: the timings in
# `carve_scip.py` were taken on 10.0.x, so a new minor is re-measured first.
CARVEME_ENV = ("bioconda::carveme>=1.6.6", "conda-forge::scip>=10.0.3,<10.1")

# Separate since 2026-09-01, before any of the above, because CheckM2 pinned
# DIAMOND 2.1.x against current Bakta's 2.2.x. That pin went in checkm2's
# 2026-10-04 rebuild, which accepts >=2.1.11. It stays separate as the
# TensorFlow stack: the deepest dependency tree here, and the one with a ceiling.
#
# TensorFlow has a ceiling. conda-forge's x86-64 builds of 2.19.0 and 2.19.1
# link `libtensorflow_cc.so.2` asking for an executable stack, which glibc 2.41
# and later refuse to load — Debian 13, Ubuntu 25.04 on — so checkm2 died on
# import (conda-forge/tensorflow-feedstock#455). 2.17, 2.18 and 2.21 do not ask,
# nor do the aarch64 builds, and checkm2 1.1.0 accepts >=2.17,<2.20, so this
# leaves 2.18 on both architectures. Lift it when checkm2 admits a clean release
# above 2.19 and a real run has used it, not because a solve accepts one.
CHECKM2_ENV = ("bioconda::checkm2>=1.1.0", "conda-forge::tensorflow>=2.17,<2.19")

# --- Databases -----------------------------------------------------
# Sizes are measured, not estimated. `None` means nobody has measured it yet.

_CHECKM2_URL = "https://zenodo.org/records/14897628/files/checkm2_database.tar.gz?download=1"

CHECKM2_DB = Database(
    name="checkm2",
    url=_CHECKM2_URL,
    size=1_735_095_710,  # measured 2026-09-01
    # The URL pins a Zenodo record, so the layout inside the tarball is pinned
    # with it: `CheckM2_database/uniref100.KO.1.dmnd`. Verified against an
    # existing extracted copy 2026-09-02. Linking it to a stable name means
    # catalogue.py's path does not move if a later record renames the file —
    # but if that happens, this link target has to change too.
    fetch=lambda db: [
        ["mkdir", "-p", str(db / "checkm2")],
        ["curl", "-fSL", "--retry", "3", "-o", str(db / "checkm2" / "db.tar.gz"), _CHECKM2_URL],
        ["tar", "-xzf", str(db / "checkm2" / "db.tar.gz"), "-C", str(db / "checkm2")],
        ["ln", "-sf", "CheckM2_database/uniref100.KO.1.dmnd",
         str(db / "checkm2" / "checkm2.dmnd")],
        ["rm", "-f", str(db / "checkm2" / "db.tar.gz")],
    ],
    conda=BASIC_ENV,
    environment="basic",
    ready="checkm2/checkm2.dmnd",
)

# r232, because that is what the tool demands — not a preference. GTDB-Tk
# 2.7.2's `config/common.py` reads `COMPATIBLE_REF_DATA_VERSIONS = ['r232']`,
# so it refuses anything else outright. This was r226 for a day, which the
# installed tool would have rejected after a 141.4 GB download.
#
# The version coupling runs both ways and is the same shape as bakta's: pinning
# the tool without moving the database, or the database without moving the pin,
# is a runtime failure rather than a solve failure.
#
# The canonical host, and also the fastest measured from Denmark, which was not
# the expected result. Single-stream, 2026-09-02, same 60,806,405,195-byte
# object on all three:
#
#   data.gtdb.ecogenomic.org (primary)  9.7 MB/s
#   data.ace.uq.edu.au                  4.7 MB/s
#   data.gtdb.aau.ecogenomic.org        3.0 MB/s   <- the Danish mirror
#
# The cap is per connection, not per server: three extra streams alongside a
# running download each still got 3.4 MB/s off Aalborg, 13.2 MB/s in total. So
# a parallel fetcher would help — but one stream off the primary already
# reaches 9.7 of the ~14 MB/s this path can carry, which is not worth an aria2
# dependency for.
_GTDB_URL = (
    "https://data.gtdb.ecogenomic.org/releases/release232/232.0/"
    "auxillary_files/gtdbtk_package/full_package/gtdbtk_r232_data.tar.gz"
)

GTDB_DB = Database(
    name="gtdb",
    url=_GTDB_URL,
    # 60.8 GB, measured from content-length 2026-09-02 — less than half of
    # r226's 141.4 GB. GTDB-Tk 2.7 replaced FastANI and Mash with skani, so the
    # package no longer carries the reference genomes that dominated it; the
    # first directory in the tarball is now `skani/database/sketches.db`.
    size=60_806_405_195,
    # Published by the mirror at `<release>/MD5SUM.txt`. Not checked by the
    # fetch — hashing 60.8 GB takes minutes — but it is the way to tell a
    # truncated download from a corrupt one when the extraction fails.
    md5="25a59e0352b1fd150c589f56559767d4",
    # --strip-components=1 drops the tarball's own `release232/` wrapper so
    # GTDBTK_DATA_PATH can be the directory we chose rather than a name that
    # changes every release. Verified 2026-09-02 by listing the first entries
    # of the stream — `curl -r 0-3000000 <url> | tar -tzf -` — rather than by
    # downloading 60.8 GB to find out.
    #
    # The stamp remains the `ready` file: the wrapper is known now, but no
    # interior filename is, and a stamp is honest about that.
    # `-C -` because this is a six-hour transfer at the 3.0 MB/s measured from
    # thylakoid, and `--retry` alone does not resume: measured 2026-09-02, a
    # retried transfer truncated the file and restarted from byte 0. The mirror
    # sends `accept-ranges: bytes`, and a re-run of this rule now continues a
    # partial tarball instead of re-fetching 60.8 GB.
    #
    # The cost is one narrow case: if the tarball is *complete* but the
    # extraction failed, `-C -` asks for a range past the end and the mirror
    # answers 416, so curl exits 22 and the rule fails until the tarball is
    # deleted by hand. That is loud and costs one `rm`; the alternative was
    # silent and cost thirteen hours.
    fetch=lambda db: [
        ["mkdir", "-p", str(db / "gtdb")],
        ["curl", "-fSL", "--retry", "3", "-C", "-",
         "-o", str(db / "gtdb" / "db.tar.gz"), _GTDB_URL],
        ["tar", "-xzf", str(db / "gtdb" / "db.tar.gz"), "-C", str(db / "gtdb"),
         "--strip-components=1"],
        ["rm", "-f", str(db / "gtdb" / "db.tar.gz")],
        ["touch", str(db / "gtdb" / ".fetched")],
    ],
    conda=BASIC_ENV,
    environment="basic",
)

# v2 used `--type full` (30 GB compressed / 84 GB on disk). v3 uses light.
# 1.3 GB is Bakta's documented figure, not a content-length measurement,
# because there is no static URL — `bakta_db download` picks the record.
#
# The database version is tied to the Bakta version: 1.12.x requires db 6.x and
# refuses 5.1 outright. So the download must run from the same environment as
# the tool, and pinning Bakta without re-fetching the database is a runtime
# failure rather than a solve failure.
BAKTA_DB = Database(
    name="bakta-light",
    url="bakta_db download --type light",
    size=None,
    # `bakta_db download` insists on creating its own `db-light` subdirectory,
    # so it is fetched into a scratch directory and moved to where the tool
    # expects it. Note the database name and the directory differ, which is why
    # `ready` is relative to the database root rather than derived from `name`.
    fetch=lambda db: [
        ["bakta_db", "download", "--output", str(db / ".bakta_dl"), "--type", "light"],
        ["rm", "-rf", str(db / "bakta")],
        ["mv", str(db / ".bakta_dl" / "db-light"), str(db / "bakta")],
        ["rm", "-rf", str(db / ".bakta_dl")],
    ],
    # `bakta_db` is Bakta's own script, so this fetch needs Bakta itself.
    conda=ANNOTATION_ENV,
    environment="annotation",
    ready="bakta/version.json",  # verified to exist in a real db v6.0 light
)

AMRFINDER_DB = Database(
    name="amrfinder",
    url="amrfinder_update",
    # No static URL: the updater reads NCBI's directory listing and fetches
    # some 60 files. 245 MB on disk for 2026-10-29.1, measured with `du` on
    # thylakoid 2026-11-07 — not a content-length, so not recorded as a size.
    size=None,
    # `amrfinder_update -d <dir>`, not `amrfinder -u`. The second refuses `-d`
    # ("only operates on the default database directory", verified 2026-09-02),
    # which is why this database lived inside the conda prefix until
    # 2026-11-07. The standalone updater takes it: it writes
    # `<dir>/<version>/` and points `<dir>/latest` at it, and the tool is then
    # handed `-d <dir>/latest`. Output byte-identical to the in-prefix
    # database's on 116_2, verified on thylakoid 2026-11-07.
    #
    # The stamp, not `latest/version.txt`: the updater makes the symlink after
    # the download and *before* indexing, about 2 s ahead of the last BLAST
    # index file, so the real file would call an interrupted fetch ready.
    fetch=lambda db: [
        ["amrfinder_update", "-d", str(db / "amrfinder")],
        ["touch", str(db / "amrfinder" / ".fetched")],
    ],
    # `amrfinder_update` ships with the tool, and indexes with the tool's own
    # BLAST and HMMER, so the fetch runs where the tool does.
    conda=ANNOTATION_ENV,
    environment="annotation",
)


# --- Quality and taxonomy ------------------------------------------

seqkit = Tool(
    name="seqkit",
    summary="Per-contig lengths and GC, and the assembly statistics derived from them.",
    scope=Scope.GENOME,
    conda=BASIC_ENV,
    environment="basic",
    command=lambda c: [
        "seqkit", "fx2tab", "--name", "--length", "--gc", *c.args(),
        str(c.assembly), "-o", str(c.out("seqkit", "contigs.tsv")),
    ],
    outputs=lambda c: [c.out("seqkit", "contigs.tsv")],
)

checkm2 = Tool(
    name="checkm2",
    summary="Completeness and contamination for every genome.",
    scope=Scope.SET,
    conda=CHECKM2_ENV,
    environment="checkm2",
    # --database_path takes the DIAMOND file itself, not the directory it sits
    # in; passing a directory fails with IsADirectoryError deep inside CheckM2.
    # The download step normalises the release's own name to checkm2.dmnd so
    # this path does not move when upstream renames the file.
    #
    # --force, because CheckM2 refuses an output directory that is not empty,
    # and Snakemake deletes only the declared report before a re-run, not the
    # protein and DIAMOND files beside it. Without it, adding a genome to a
    # finished run failed checkm2 in every release up to 3.5.0 (thylakoid,
    # 2026-10-12). It empties `checkm2/` and nothing else; the log is outside.
    command=lambda c: [
        "checkm2", "predict", "--threads", str(c.threads),
        "--database_path", str(c.databases / "checkm2" / "checkm2.dmnd"),
        "--output-directory", str(c.out("checkm2")), "--force", *c.args(),
        "--input", *[str(a) for a in c.assemblies],
    ],
    outputs=lambda c: [c.out("checkm2", "quality_report.tsv")],
    database=CHECKM2_DB,
    threads=8,
    # CheckM2 is why every rule gets its own environment rather than sharing
    # one. It pinned an old DIAMOND (2.1.x) and could not co-solve with a
    # current Bakta, which needs 2.2.x. That pin has since gone: on 2026-10-12
    # a fresh solve gave checkm2 1.1.0 with DIAMOND 2.2.8, and nothing has
    # re-tested a co-solve. Verified 2026-09-01: bakta>=1.10 solves with
    # all thirteen other tools, and fails only when checkm2 is added. Leaving
    # both unpinned "solves" by silently selecting bakta 1.8.1, which then
    # crashes on pyrodigal 3.x (OrfFinder was renamed GeneFinder). A single
    # environment holding all fourteen therefore does not exist, which is what
    # makes per-rule deployment the only model — see DESIGN.md.
)

gtdbtk = Tool(
    name="gtdbtk",
    summary="Taxonomic assignment against the GTDB reference tree.",
    scope=Scope.SET,
    # Pinned because the database is, and because of `params`: see GTDBTK_ENV.
    conda=GTDBTK_ENV,
    environment="gtdbtk",
    # Each genome lives in its own directory once inputs are canonicalised, so
    # --genome_dir cannot be used and GTDB-Tk takes a --batchfile instead.
    #
    # Both of the steps around this command were described in a comment here
    # for a day without existing, which is worse than not having them: the rule
    # named a batchfile nothing created, so the command would have failed on its
    # first line, and it declared a summary file the tool never writes under
    # that name, so the job would have failed on a missing output even if the
    # command had worked. Neither had ever been executed, so neither showed up.
    # No `--skip_ani_screen`: that flag does not exist in 2.7.2. It belonged to
    # the versions whose ANI screen used Mash and needed either `--mash_db` or
    # permission to skip it; 2.7 screens with skani from the reference package
    # and the flag is gone. Checked against the installed tool's own `--help`,
    # which is the only place this was discoverable — the drafted command would
    # have died on `unrecognized arguments`.
    command=lambda c: [
        "gtdbtk", "classify_wf", "--cpus", str(c.threads),
        "--batchfile", str(c.workdir / ".comparem2" / "gtdbtk_batchfile.tsv"),
        "--out_dir", str(c.out("gtdbtk")), *c.args(),
    ],
    # Two columns, tab separated, no header: FASTA path, then the genome id.
    # The id is the sample name, which is already wildcard-safe, and which is
    # what makes the summary joinable to every other tool's output.
    #
    # Kept in `.comparem2/` beside the Snakefile rather than in the tool's own
    # output directory: it is a generated file of the same kind, and putting a
    # rule's input inside the directory the tool writes to invites the tool to
    # remove it.
    files=lambda c: {
        c.workdir / ".comparem2" / "gtdbtk_batchfile.tsv": "".join(
            f"{c.sample_out(s, f'{s}.fna')}\t{s}\n" for s in c.samples),
    },
    # A re-run starts from an empty directory. GTDB-Tk resumes its ANI screen
    # from whatever is there ("The ani_screen step has already been completed,
    # we load existing results"), so a genome added to a finished run was
    # never screened, went to pplacer, and the class-level tree asked for
    # 132 GB on a 125 GB machine (thylakoid, 2026-10-12). A stale
    # `*.ar53.summary.tsv` would also be merged below. The batchfile and the
    # log, which must survive, live outside this directory.
    pre=lambda c: [
        [sys.executable, steps.__file__, "remove", str(c.out("gtdbtk"))],
    ],
    # GTDB-Tk writes `<prefix>.bac120.summary.tsv` and `<prefix>.ar53.summary.tsv`
    # separately, and an all-bacterial set produces no ar53 file at all. Both
    # candidate directories are passed because the documentation does not say
    # which one classify_wf uses, and it has differed between versions.
    # The step is named by absolute script path, not `-m comparem2.steps`: see
    # steps.py. `-m` needs the package importable, and pixi provides it through
    # a relative PYTHONPATH that does not survive a rule's working directory.
    post=lambda c: [
        [sys.executable, steps.__file__, "merge-tsv",
         "--out", str(c.out("gtdbtk", "gtdbtk.summary.tsv")),
         str(c.out("gtdbtk", "*.bac120.summary.tsv")),
         str(c.out("gtdbtk", "*.ar53.summary.tsv")),
         str(c.out("gtdbtk", "classify", "*.bac120.summary.tsv")),
         str(c.out("gtdbtk", "classify", "*.ar53.summary.tsv"))],
    ],
    outputs=lambda c: [c.out("gtdbtk", "gtdbtk.summary.tsv")],
    # GTDB-Tk takes its database location *only* from the environment; there is
    # no flag for it. Without this the `--databases` value was silently ignored
    # and the tool would have used whatever GTDBTK_DATA_PATH happened to hold,
    # or failed. Found 2026-09-02 while wiring up the downloads.
    env=lambda c: [("GTDBTK_DATA_PATH", str(c.databases / "gtdb"))],
    # Without this, one genome the ANI screen does not settle costs the whole
    # set its taxonomy. GTDB-Tk 2.9 places bacteria in the full tree, gPlace
    # wants 303.7 GiB for it, and on a 125 GB machine the kernel refuses and
    # classify_wf exits 1. Given a limit, gPlace places the tree in tiles, with
    # the same result: over seven novel genomes on thylakoid, 2026-12-28, the
    # summary and both trees are byte-identical at 16, 32 and 64 GB.
    #
    # 16, because more buys nothing. The ANI screen and the alignment need
    # about 16 GB before placement starts, so less would not fit a smaller
    # machine, and 16 was no slower than 32 or 64 (STATUS.md, *GTDB-Tk places
    # genomes*). `--set gtdbtk--gplace_max_memory=64G` overrides it.
    params=(("--gplace_max_memory", "16G"),),
    database=GTDB_DB,
    threads=16,
)

# sylph was here, and is gone — see DESIGN.md 2026-09-02. It is a read-based
# metagenome profiler: `sylph profile` reads samples from FASTQ or .sylsp and
# treats positional FASTA as *reference genomes*, so passing assemblies to it
# could never have worked. The deeper problem is that v3's input is assemblies,
# which is not the question sylph answers; skani already covers fast
# assembly-to-assembly identity.


# --- Annotation and screening --------------------------------------

bakta = Tool(
    name="bakta",
    summary="Structural and functional genome annotation.",
    scope=Scope.GENOME,
    conda=ANNOTATION_ENV,
    environment="annotation",
    command=lambda c: [
        "bakta", "--db", str(c.databases / "bakta"), "--threads", str(c.threads),
        "--output", str(c.out("bakta")), "--prefix", str(c.sample), *c.args(),
        str(c.assembly),
    ],
    # Rules create their output directory before running, and bakta refuses to
    # write into an existing one. v2 passed --force for the same reason.
    params=(("--force", ""),),
    outputs=lambda c: [
        c.out("bakta", f"{c.sample}.gff3"),
        c.out("bakta", f"{c.sample}.faa"),
    ],
    database=BAKTA_DB,
    threads=8,
)

amrfinder = Tool(
    name="amrfinder",
    summary="Antimicrobial resistance and virulence genes.",
    scope=Scope.GENOME,
    conda=ANNOTATION_ENV,
    environment="annotation",
    # Protein-only mode, as v2 used. Combined nucleotide+protein mode calls
    # better in principle, but AMRFinder cross-checks contig identifiers
    # between the GFF and the FASTA, and Bakta renames contigs to `contig_1`
    # while the input assembly keeps its original accessions — so combined mode
    # fails with `GFF contig id "contig_1" is not in the DNA FASTA file`.
    # The cost is losing point-mutation detection, which needs --organism.
    needs=("bakta",),
    command=lambda c: [
        "amrfinder", "-p", str(c.out("bakta", f"{c.sample}.faa")),
        "-d", str(c.databases / "amrfinder" / "latest"),
        "--plus", "--threads", str(c.threads), *c.args(),
    ],
    outputs=lambda c: [c.out("amrfinder", "amrfinder.tsv")],
    stdout_to_output=True,
    database=AMRFINDER_DB,
    threads=4,
)

mlst = Tool(
    name="mlst",
    summary="Multi-locus sequence types against PubMLST.",
    scope=Scope.SET,
    conda=PERL_ENV,
    environment="perl",
    command=lambda c: ["mlst", *c.args(), *[str(a) for a in c.assemblies]],
    outputs=lambda c: [c.out("mlst", "mlst.tsv")],
    stdout_to_output=True,
)


# --- Relatedness ---------------------------------------------------

mashtree = Tool(
    name="mashtree",
    summary="Alignment-free tree of the whole set, built from mash distances.",
    scope=Scope.SET,
    conda=PERL_ENV,
    environment="perl",
    command=lambda c: [
        "mashtree", "--numcpus", str(c.threads), *c.args(),
        *[str(a) for a in c.assemblies],
    ],
    params=(("--genomesize", "5000000"), ("--mindepth", "5"),
            ("--kmerlength", "21"), ("--sketch-size", "10000")),
    outputs=lambda c: [c.out("mashtree", "mashtree.newick")],
    stdout_to_output=True,
    threads=8,
)

treecluster = Tool(
    name="treecluster",
    summary="Cluster assignments cut from the mashtree.",
    scope=Scope.SET,
    conda=BASIC_ENV,
    environment="basic",
    needs=("mashtree",),
    command=lambda c: [
        "TreeCluster.py", "-i", str(c.out("mashtree", "mashtree.newick")),
        "-o", str(c.out("treecluster", "treecluster.tsv")), *c.args(),
    ],
    # --threshold is mandatory; these are v2's config.yaml defaults.
    params=(("--method", "max_clade"), ("--threshold", "0.05")),
    outputs=lambda c: [c.out("treecluster", "treecluster.tsv")],
)

skani = Tool(
    name="skani",
    summary="All-against-all average nucleotide identity.",
    scope=Scope.SET,
    conda=BASIC_ENV,
    environment="basic",
    command=lambda c: [
        "skani", "triangle", "-t", str(c.threads), "--full-matrix",
        *c.args(),
        *[str(a) for a in c.assemblies],
        "-o", str(c.out("skani", "ani.tsv")),
    ],
    # skani's default c = 125 is tuned for complete, similar genomes. Its paper
    # documents three presets: c = 200 for >95% ANI with N50 >10 kb, c = 70 for
    # ANI <=95 or N50 <=10 kb, and c = 30 for N50 ~3 kb. v3 is a wide view that
    # has to survive fragmented MAGs, and it cannot know which it was given, so
    # it takes the middle setting: lowering c costs runtime and index size but
    # improves both ANI and aligned-fraction accuracy, and skani is fast enough
    # (>50x FastANI) to absorb it. Override with `--set skani-c=125` for a set
    # of complete isolate genomes.
    params=(("-c", "70"),),
    # `triangle --full-matrix` writes two files: the ANI matrix at -o, and the
    # aligned-fraction matrix at that path plus `.af`. Declaring both is not
    # bookkeeping — an ANI is emitted once alignment covers as little as ~15%
    # of a genome, so identity without coverage is half the result, and a high
    # ANI between a chromosome and a partial MAG means something quite
    # different. Verified from a real run's log 2026-09-02.
    outputs=lambda c: [c.out("skani", "ani.tsv"), c.out("skani", "ani.tsv.af")],
    threads=8,
)


# --- Pangenome and phylogeny ---------------------------------------

panaroo = Tool(
    name="panaroo",
    summary="Core and accessory gene content across the set.",
    scope=Scope.SET,
    conda=PERL_ENV,
    environment="perl",
    needs=("bakta",),
    command=lambda c: [
        "panaroo", "--clean-mode", "strict", "-a", "core", "-t", str(c.threads),
        "-o", str(c.out("panaroo")), *c.args(),
        "-i", *[str(c.sample_out(s, "bakta", f"{s}.gff3")) for s in c.samples],
    ],
    outputs=lambda c: [
        c.out("panaroo", "gene_presence_absence.Rtab"),
        # The filtered alignment, not `core_gene_alignment.aln`: Panaroo drops
        # each core gene whose alignment entropy is a Tukey outlier, and its
        # documentation recommends this file for core-genome phylogenies. On
        # seven S. aureus (2026-09-02) it cut SNP counts 20-60% and branch
        # lengths 26-71%, topology unchanged. Up to 3.4.0 both readers took the
        # unfiltered file, which nothing had recorded as a choice.
        c.out("panaroo", "core_gene_alignment_filtered.aln"),
    ],
    # Bakta writes a selenoprotein as one CDS read through its TGA
    # (`transl_except=Sec`), and panaroo reads that as a premature stop. Without
    # this flag it aborts the whole run on the first one, and every E. coli has
    # three (fdnG, fdoG, fdhF). Issue #156, reproduced on thylakoid 2026-10-09:
    # exit 1 in 1 s without it, exit 0 with 6 genes dropped. A run that already
    # succeeds had no invalid gene to drop, so the flag changes nothing there:
    # in 1.8.0's prokka.py its three uses each turn a raise into a skip.
    params=(("--remove-invalid-genes", ""),),
    # Panaroo 1.8.0 leaves `alignment_resume_state.json` behind even after a
    # successful run, and refuses to start while it is there unless given
    # `--resume`, which would reuse alignments made from a different genome set.
    # So any re-run into an existing output directory failed: a genome added,
    # a `--set`, or an upgrade that changed this rule. These are the four paths
    # panaroo's own error message says to delete to start over. Found re-running
    # the showcase on GenomeDK, 2026-10-09.
    pre=lambda c: [
        [sys.executable, steps.__file__, "remove",
         str(c.out("panaroo", "alignment_resume_state.json")),
         str(c.out("panaroo", "aligned_gene_sequences")),
         str(c.out("panaroo", "aligned_protein_sequences")),
         str(c.out("panaroo", "unaligned_dna_sequences"))],
    ],
    threads=16,
)

snp_dists = Tool(
    name="snp-dists",
    summary="Pairwise SNP distances across the core genome.",
    scope=Scope.SET,
    conda=BASIC_ENV,
    environment="basic",
    needs=("panaroo",),
    command=lambda c: [
        "snp-dists", *c.args(),
        str(c.out("panaroo", "core_gene_alignment_filtered.aln")),
    ],
    outputs=lambda c: [c.out("snp-dists", "snp-dists.tsv")],
    stdout_to_output=True,
)

fasttree = Tool(
    name="fasttree",
    summary="Approximate maximum-likelihood tree from the core genome alignment.",
    scope=Scope.SET,
    conda=BASIC_ENV,
    environment="basic",
    needs=("panaroo",),
    command=lambda c: [
        "FastTree", "-nt", "-gtr", *c.args(),
        str(c.out("panaroo", "core_gene_alignment_filtered.aln")),
    ],
    outputs=lambda c: [c.out("fasttree", "fasttree.newick")],
    stdout_to_output=True,
    # One thread, and measured rather than assumed. `bioconda::fasttree` ships
    # both `FastTree` and `FastTreeMP`, and `Tool.env` could hand the latter its
    # OMP_NUM_THREADS — so the switch is reachable. It just does not pay: on a
    # real 7-taxon x 2,066,459 bp core alignment, plain took 242.3 s and 209.4 s
    # on two reps, and FastTreeMP took 251.7 / 278.5 / 254.6 / 204.3 / 208.2 s
    # at 1 / 2 / 4 / 8 / 16 threads — every one inside the spread of the plain
    # binary against itself. On the 4-taxon test set MP is 2.3% slower.
    # Nor does that change with more genomes, which is the obvious objection:
    # 8 threads bought 1.13x at a simulated 25 taxa, 1.15x at 100 and 1.09x at
    # 400, for 40-65% more CPU and 8 cores Snakemake would reserve. Numbers in
    # DECISIONS.md, 2026-09-03. Re-measure before changing this.
    threads=1,
)


# --- Metabolic models ----------------------------------------------

carveme = Tool(
    name="carveme",
    summary="Draft genome-scale metabolic model for each genome.",
    scope=Scope.GENOME,
    # DIAMOND, pyscipopt and scip come with it — checked against the bioconda
    # 1.6.6 recipe, which matters because `carve` shells out to DIAMOND and an
    # environment holding only carveme would fail at its first step.
    conda=CARVEME_ENV,
    environment="carveme",
    needs=("bakta",),
    # Solves with open-source SCIP, so no CPLEX licence — but *not* with the
    # presolver conda-forge's SCIP ships. Measured 2026-09-02: 601 s in the MILP
    # and a model missing 253 of its annotated reactions, against 43 s and 45
    # with `presolving/milp/maxrounds=0`. Neither CarveMe nor ReFramed exposes a
    # solver parameter, so it is set by a wrapper; carve_scip.py carries the
    # numbers and the evidence that the presolver is wrong here rather than
    # slow.
    #
    # Run by a bare `python`, deliberately. The wrapper imports carveme, so it
    # needs the interpreter of the environment *the tool* is in — which under
    # `--use-conda` is not the one running CompareM2. That is the mirror image
    # of the `sys.executable` in gtdbtk's post step, which runs our own code.
    command=lambda c: [
        "python", carve_scip.__file__,
        "--faa", str(c.out("bakta", f"{c.sample}.faa")),
        "--output", str(c.out("carveme", f"{c.sample}.xml")),
        *c.args(),
    ],
    # Two, because `carve` names its DIAMOND output after its input and the
    # wrapper gives it an input inside this directory. Undeclared, that file
    # landed in Bakta's directory instead and silently replaced Bakta's own
    # `<sample>.tsv` — see carve_scip.py.
    outputs=lambda c: [
        c.out("carveme", f"{c.sample}.xml"),
        c.out("carveme", f"{c.sample}.tsv"),
    ],
)

biosynthesis = Tool(
    name="biosynthesis",
    summary="Which building blocks each genome can make, and which it must acquire.",
    scope=Scope.GENOME,
    # Needs ReFramed, which is where the SBML reader and the LP solver are, and
    # which arrives with CarveMe rather than with CompareM2 — see CARVEME_ENV.
    conda=CARVEME_ENV,
    environment="carveme",
    needs=("carveme",),
    # The one tool here whose program is ours. It exists because a model is not
    # a result: `carveme` produces a network, and the question a reader has is
    # what the network implies. Answered per compound rather than by simulating
    # growth on a medium, because growth is a single bit that one unreachable
    # metabolite destroys — measured: a *B. subtilis* draft answers 29 of the
    # 30 compounds and still grows 0.0000 on every defined medium.
    # biosynthesis.py carries the numbers, the counter-example that keeps that
    # from being read as a property of CarveMe, and the validation against both
    # a curated model and the reaction database.
    #
    # A bare `python` for the same reason as carveme's: the wrapper imports
    # `reframed`, so it needs the interpreter of the environment the tool is
    # in, which under `--use-conda` is not ours.
    command=lambda c: [
        "python", biosynthesis_script.__file__,
        "--model", str(c.out("carveme", f"{c.sample}.xml")),
        "--output", str(c.out("biosynthesis", f"{c.sample}.tsv")),
        "--media", str(c.out("biosynthesis", f"{c.sample}.media.tsv")),
        *c.args(),
    ],
    # The media table is a declared output rather than a log line because it is
    # the check the report has to make before it says anything quantitative:
    # every one of these models grows only on the complete medium, and a reader
    # about to run FBA needs to be told so.
    outputs=lambda c: [
        c.out("biosynthesis", f"{c.sample}.tsv"),
        c.out("biosynthesis", f"{c.sample}.media.tsv"),
    ],
)


# --- Views ----------------------------------------------------------
# Sections read across tools' outputs, with no rule of their own. Naming one
# in `--until` runs exactly the tools it reads. See `tools.View`.

# The MIMAG tiers (Bowers et al. 2017): CheckM2's completeness and
# contamination, plus the rRNA and tRNA genes in Bakta's annotation. Both
# halves were already on disk; the checkm2 section has said since 2026-09-02
# that it shows only the first. `mimag.py` holds the standard.
mimag = View(
    name="mimag",
    summary="The MIMAG quality tier of every genome: high-, medium- or low-quality draft.",
    needs=("checkm2", "bakta"),
)


CATALOGUE = Registry([
    seqkit, checkm2, gtdbtk,
    bakta, amrfinder, mlst,
    mashtree, treecluster, skani,
    panaroo, snp_dists, fasttree,
    carveme, biosynthesis,
], views=[mimag])


# What is known to fail on a platform CompareM2 runs on but does not support.
# `main()` warns with this before a run there; it stops nothing. Each entry is
# a failure measured through the pipeline (STATUS.md), and the warning works
# out from `needs` what fails with it. A platform with no entry still gets the
# warning that it is unsupported.
KNOWN_BROKEN: dict[str, dict[str, str]] = {
    "macOS": {
        # STATUS.md, *macOS arm64, end to end*: the one failure of the run.
        "checkm2": "its workers die under macOS's spawn start method, "
                   "chklovski/CheckM2#97",
    },
    "Linux on arm": {
        # STATUS.md, *linux-aarch64, end to end*: bakta 1.11.4, because 1.12
        # needs a blast Bioconda has no arm build of, with a pyhmmer it
        # predates.
        "bakta": "Bioconda's arm build crashes on pyhmmer 0.12",
    },
}

__all__ = ["CATALOGUE", "KNOWN_BROKEN", "Context", "Database", "Scope", "Tool",
           "View"]
