# CompareM2 v3 — decision log

How the design in [DESIGN.md](DESIGN.md) arrived. Read that first; this file is
for when you want to know *why* something is the way it is, or whether an idea
has already been tried and rejected.

**Rules for this file.** Entries are dated and append-only. If a decision is
reversed, edit the entry to say so and why — do not delete it, because the
reasoning that reversed it is usually worth more than the decision. Reversed
entries are the most useful thing here.

Measurements are labelled measured or documented. Never overwrite a measurement
with a guess.

---

## 2026-09-01

### Lives on branch `v3` in `cmkobel/comparem2`
Becomes CompareM2 v3 rather than a separate project, so the name, citation and
docs domain carry over. v2 was left in place on the branch for reference.

**Completed 2026-09-02** (`c7e8d91`): v2 removed — 92 files, `workflow/`,
`dynamic_report/`, `profile/`, `resources/`, `config/`, the launcher, Dockerfile,
environment.yaml, changelog.txt, the Rproj. History keeps all of it and `master`
still serves it. Deleting it forced rewrites of `pixi.toml`, CI, `CLAUDE.md`,
`README.md` and `docs/`, which had all been describing v2.

Repository history is **not** rewritten. Purging the 35.4 MB of PDFs
accidentally committed in `952a7d0` would only be worthwhile alongside the
157 MB of raw genome FASTA, and that sits below the branch point — so it would
rewrite `master` and every published SHA of v2 across ten remote branches. Not
worth the disk.

### Python only; R is dropped
CLI, TUI and report share one runtime. Removes R, pandoc, rmarkdown, tidyverse
and r-clusterProfiler — the heaviest non-database dependency in v2. The sixteen
existing `.rmd` report sections are not ported; they are rewritten.

### Snakemake is kept, as an executor rather than a framework
**Reversed within the day.** The first call was to drop Snakemake on the grounds
that a single-digit tool count makes a DAG engine overkill. That reasoning was
wrong: the DAG was never the hard part. The expected deployment is a workstation
or an HPC head node submitting to SLURM, and *cluster execution* is the hard
part — sbatch generation, `afterok` chains, `squeue`/`sacct` polling,
partial-failure recovery, retries. Snakemake's SLURM executor plugin already
solves it. The install-weight argument also fails on the numbers: Snakemake is
tens of MB against 141 GB of databases.

Cost accepted knowingly: **the TUI gets harder.** Snakemake owns the event loop
and its logging, so a live interface has to drive it through `snakemake.api` with
a custom log handler and depends on that log event schema. Resolved later the
same day — see below.

### Wide, not deep
See DESIGN.md. Consequence: antismash, gapseq, interproscan and eggnog are out
of the default path, which is what makes one environment possible.

### One environment, plus CheckM2 on its own — revised same day
**The first version of this decision was wrong, and how it was wrong is the
point.** The original solve succeeded, so "one environment" was recorded as
settled. It only succeeded because the solver quietly selected **bakta 1.8.1**
(2023), the newest Bakta that could co-exist with CheckM2 — and 1.8.1 then
crashes against pyrodigal 3.x, which renamed `OrfFinder` to `GeneFinder`.
**A solve is not a working environment**, and only running the tool revealed it.

Isolated afterwards, on `linux-64`:

| Combination | Result |
| ----------- | ------ |
| bakta ≥1.10 alone | solves — 1.12.1, diamond 2.2.5 |
| bakta ≥1.10 + checkm2 | **conflict** |
| bakta ≥1.10 + the other tools | solves |

CheckM2 pins DIAMOND 2.1.x; current Bakta needs 2.2.x. CheckM2 is too valuable
to drop, so it is the one tool marked `isolated=True`.

### The superseded single-environment measurement
Kept because it is the measurement the wrong decision above was based on.
Measured with pixi against `linux-64`:

| Environment | Packages | Download |
| ----------- | -------: | -------: |
| core 8 tools | 576 | 0.76 GB |
| core + bakta + snakemake | 830 | 0.83 GB |
| core + prokka + snakemake | 840 | 1.60 GB |

Prokka costs roughly twice bakta in package weight — it pulls perl and BLAST,
which is why bakta is the only annotator.

### The tool set: 14 in, 8 out
Selected tool by tool. v2 had 20. **Now thirteen — sylph removed 2026-09-02**,
see the post-mortem below.

**Kept** — seqkit, checkm2, gtdbtk, bakta, amrfinder, mlst, mashtree,
treecluster, skani, panaroo, snp-dists, fasttree, carveme.

**Dropped** — assembly-stats (seqkit covers it), prokka, eggnog, dbcan,
interproscan, gapseq, iqtree, clusterProfiler (an R package, and R is gone).

**New** — skani, for all-against-all ANI. sylph was also selected here and later
removed.

Two worth their reasoning:

- **carveme in, gapseq out.** Genome-scale metabolic models are the one
  capability Bactopia, funcscan and DRAM2 all lack. CarveMe keeps it at minutes
  rather than gapseq's hours, and solves with open-source SCIP — no CPLEX
  licence.
- **antismash dropped.** Selected, then dropped when it turned out to break the
  single environment: it pins `biopython 1.78` and `diamond 2.1.11` against the
  newer versions checkm2, bakta and gtdbtk require. One environment was judged
  worth more than one BGC caller, especially as funcscan ships four.

### Bakta light, not full
v2 downloads `--type full` (30 GB compressed, 84 GB on disk). v3 uses `light`.
Saves 29 GB for less specific annotation, which a wide view can absorb — but
note the Bakta paper's annotation-quality figures are measured on the full
database and do not transfer.

### Vertical slice runs end to end
seqkit → mashtree → treecluster on four *E. faecium* genomes, 7/7 steps, report
rendered. This closed the central architectural question: **Snakemake rules can
be generated from declarative specs**, including wildcards, dependencies and
stdout redirection. Three bugs it caught are in the post-mortems below.

### Passthrough parameters survive from v2
v2's `set_<tool>--<flag>: <value>` becomes `--set tool--flag=value`, backed by a
`params` field on each `Tool`. Defaults carried over from v2's `config.yaml`
verbatim, so v3 reproduces v2's behaviour unless told otherwise.

### Unit tests, which v2 never had
v2 validated only by running the pipeline in CI — the wrong instrument for a
generator. Started at 26 tests.

### TUI against Snakemake — no fork needed
Snakemake 9.26.1 ships a logger plugin system (`LogHandlerBase`, `LogEvent`,
`LoggerPluginRegistry`), and events can also be captured in-process by attaching
a `logging.Handler` to the `snakemake` logger while driving `SnakemakeApi`. A
spike captured 19 events on a two-job run, with structured fields rather than
scraped text: `run_info`, `job_info`, `job_started`/`job_finished`, `progress`,
`shellcmd`, `job_error`/`error`.

That is everything a live keyboard-driven interface needs. The offer to ship a
modified Snakemake stays unused, which is the better outcome — a fork would have
to be rebased forever.

**Amended 2026-09-02.** The spike counted events and did not read their fields.
`job_finished` turned out to carry neither `rule_name` nor `jobid` — it carries
`job_id`, with an underscore — so "the events exist" was true and "the events
say which rule finished" was not. See *The first `--tui` run* below.

---

## 2026-09-02

### Pin a minimum version for every tool
See the post-mortem below. The rule: pin a minimum in each spec's `conda` field,
and treat verification as tracking *execution*, never installation.

### The report explains itself, from the tools' own papers
The CompareM2 paper claims the report is accessible to non-bioinformaticians.
v2 delivered that with hand-written RMarkdown per section; v3 had one-line
`summary` strings and nothing else.

Every tool now carries a `Guidance` value — see DESIGN.md for the shape. Three
decisions inside it:

- **Guidance lives outside `catalogue.py`**, with a test enforcing completeness
  rather than proximity.
- **Collapsed by default.** An expert should not scroll past a page of prose to
  reach their data; a non-expert needs it one click away rather than in a manual.
- **Every number is quoted and grep-checked.** 178 quantitative claims were
  extracted with a verbatim quote each and verified by substring match against
  `pdftotext` output; all 178 passed. Where a statement is ordinary
  methodological caution rather than a paper's finding, the sentence says so.

The 24 papers are in `papers/` (untracked) with `papers/tools.bib`, and
`papers/SUMMARIES.md` holds the long-form reading including what the papers do
*not* answer.

### The unit tests are in the repository
`.gitignore` carried a blanket `tests` rule whose only live effect was keeping
`tests/unit/test_v3.py` out of git — the suite presented as v3's main improvement
over v2 existed in one working tree and could not run in CI. Nothing else under
`tests/` was caught by it. Replaced with narrow rules for unpacked genomes and
run output.

### Two docs pages are generated from the specs
`docs/30 what analyses does it do.md` and `docs/99 citation.md` are written by
`docs/generate.py`, and CI fails if they are stale. v2 hand-maintained both and
both drifted: the citation list kept dropped tools and missed added ones, and the
analyses page documented defaults that no longer matched `config.yaml`.

### Databases download themselves, as Snakemake rules
See DESIGN.md for the mechanism and the post-mortem below for what was wrong.
The fetch mechanisms are not uniform, which is presumably why it was deferred:

| Database | Fetch | Ready |
| -------- | ----- | ----- |
| checkm2 | curl + tar, then link the release's `.dmnd` to a stable name | `checkm2/checkm2.dmnd` |
| bakta-light | `bakta_db download`, then move its `db-light` into place | `bakta/version.json` |
| gtdb | curl + tar `--strip-components=1` | `gtdb/.fetched` (stamp) |
| amrfinder | `amrfinder -u` | `amrfinder/.updated` (stamp) |

Two use stamps and both reasons are measured, not assumed. **amrfinder**:
`amrfinder -u -d <dir>` exits with *"AMRFinder update option (-u/--update) only
operates on the default database directory. The -d/--database option is not
permitted"* — so its data goes into `$CONDA_PREFIX` and cannot live under
`--databases`. `Database.out_of_tree` records that rather than letting the spec
imply otherwise. **gtdb**: 141.4 GB has never been downloaded, so no interior
filename can be asserted; a stamp is the alternative to inventing one.

### Working checkout moved off scratch
Verification ran for a day in `/evo/postdoc/cm2v3`, a gitignored scratch
directory inside the `postdoc` repo, synced by rsync — which would silently
drift from the branch. Replaced by a real clone. Current paths are in
[STATUS.md](STATUS.md).

Two operational facts worth keeping: moving a pixi project invalidates its
environments, because conda bakes the absolute prefix into shebangs and RPATHs,
so `rm -rf .pixi && pixi install` is required after any move. And GenomeDK was
the alternative machine and is not reachable non-interactively
(`Permission denied (publickey,keyboard-interactive)`).

### v3 becomes `master`, and v2 is not preserved on a branch
Merged as a **fast-forward** — `v3` was 24 commits ahead of `master` and 0
behind, so no merge commit and no conflict. The default branch on GitHub was
already `master`, so nothing had to be repointed.

**v2 is deliberately not given a branch.** Carl's call, and worth recording
because the pre-merge survey argued the other way. Three facts that made the
argument, all measured:

- `origin/v2` is a 2019-era branch, **2,008 commits** behind the pre-merge
  `master`. It is *not* what the paper describes, despite an earlier claim in
  STATUS.md that said so — that claim was wrong and is corrected.
- The last v2 tag, `v2.9.1`, is **443 commits** behind the pre-merge `master`
  tip. Those 443 include the Bioinformatics paper, the Snakemake 7→9 migration
  and the docs rewrite, so no existing tag names the state v2 actually ended in.
- That tip survives in history and on the `ai-1` branch. Reachable, just not
  under an obvious name.

The consequence to accept: reconstructing a runnable v2 means finding a SHA, not
checking out a branch. The v2 *documentation* is unaffected — Read the Docs
builds `stable` from the newest tag, which is still `v2.9.1`, so
`/en/stable/` keeps serving v2 while `/en/latest/` follows `master` to v3.

### Docs stop describing v3 as a side branch
The merge invalidated the framing rather than any code. README and
`docs/index.md` told the reader to use `master` for the real thing — which is
now v3 itself — and `docs/05` and `docs/10` both said `git clone -b v3`. All
reframed to *pre-release*: v3 is the default branch, and what is missing is a
bioconda package and a container image, not a branch to find it on.

Version stays `3.0.0.dev0`. **Merging is not releasing**, and the release story
still needs the bioconda recipe, a container, and GTDB-Tk actually executed.

Also corrected here, found while editing: the unit-test count was given as 75 in
two places and 100 in a third, against 105 collected (103 passing, 2 skipped
without Snakemake, 1.05 s). And `docs/10` pointed at `DESIGN.md` for the
execution-status table, which lives in `STATUS.md`.

### The docs requirements are floors, not a lock
Publishing v3 to `master` moved four open Dependabot alerts onto the default
branch — 1 high, 2 moderate, 1 low, all in `docs/requirements.txt`, which was a
full transitive lock compiled in 2022 against Python 3.10 and never revisited.

Three of the four came from `pymdown-extensions`, pulled in only by
`mkdocstrings[python]`, which nothing used: `mkdocs.yml` loads the `search`
plugin alone and no page has a `:::` autodoc directive. Removed rather than
bumped. The fourth was `Markdown` 3.3.7, which floors resolve to 3.9.

Replaced the lock with `mkdocs>=1.6` and `markdown-include>=0.8`. A docs build
is not what a lock buys much for — `mkdocs build --strict` fails loudly and
immediately — and the lock's real effect was recurring alert noise. Verified in
a clean virtualenv: those two floors plus Markdown 3.9, no pymdown-extensions,
`mkdocs build --strict` clean.

### Relative paths resolve against `$INIT_CWD`, not the cwd
`pixi run cm2 *.fna --tui`, typed in `tests/E._faecium/`, reported
`no such file: 116_2 duplicate.fna, 116_2.fna, E8202.fna, SRR24.fna` — all four
of them sitting in the `ls` directly above it. Not the space in the filename,
which survives intact: **a pixi task executes from the workspace manifest root,
not from the shell's directory**, so the four relative names were looked up one
directory tree away.

Measured against pixi 0.78.0, from `<root>/sub` containing `a b.txt` and
`c.txt`:

```
✨ Pixi task (count): python3 -c '...' a b.txt c.txt
2 ['a b.txt', 'c.txt']      # two arguments, the space intact
PWD=/private/tmp/pixicwd            # the manifest root
INIT_CWD=/private/tmp/pixicwd/sub   # where it was typed
```

So `cli.py` now resolves every user-supplied path — inputs, `--output`,
`--databases` — against `$INIT_CWD` when it names a real directory, and the cwd
otherwise. Absolute paths are untouched; `base / path` is a no-op on them.

Rejected: a `cwd` on the task, which is static and cannot mean "wherever the
user is"; and telling users to type `"$PWD"/*.fna`, which is a workaround
written in the documentation rather than a fix, and leaves `--output` still
defaulting to a `results_comparem2` beside the manifest instead of beside the
genomes.

The error message now names the resolved path. `no such file: 116_2.fna` is
least useful in exactly the case that produced it — when the file is in the
directory the user is looking at — and the absolute form says where the lookup
happened.

### The remote follows the repository rename
`origin` now points at `cmkobel/CompareM2`, and the `cmkobel/comparem2` spelling
is gone from `mkdocs.yml` and the docs. GitHub redirected the old name, so this
fixes a notice on every push rather than a breakage. Occurrences inside dated
entries in this file are left as written — the log records what was true then.

### The bioconda package ships the pipeline, not the tools
The choice was between two recipes, and Carl took the first:

**A. Pipeline only.** Run dependencies are `python`, `snakemake-minimal`,
`textual`, the two executor plugins, and `conda`. Every analysis tool arrives
through `--software-deployment-method conda`, deployed from the `envs/*.yaml`
that `prepare()` already writes.

**B. The tools as run dependencies.** Rejected. It cannot include all thirteen —
CheckM2 pins DIAMOND 2.1.x against Bakta's 2.2.x — so it would ship twelve and
handle the thirteenth some other way, put a thirteen-tool solve inside
bioconda's CI, and break whenever any of the thirteen changed upstream.

This is the model v2 used too (25 environments deployed at run time, against
v3's 14), and it is why the recipe for a thirteen-tool pipeline is 60 lines.

What it cost in code:

- `pyproject.toml`, which did not exist. `pixi.toml` said outright that this
  was "a workflow application, not a distributable package" — that sentence was
  the blocker. setuptools, `dynamic` version read from `__init__.py`, and two
  entry points (`comparem2`, `cm2`).
- `--use-conda` and `--conda-prefix`, wired through both execution paths: the
  CLI's Snakemake subprocess and the TUI's `SnakemakeApi` call, which needed
  `DeploymentSettings(deployment_method={DeploymentMethod.CONDA})`.
- `Database.conda`. A download rule is a rule and needs an environment like any
  other, and two of the four fetches run a tool binary rather than curl.
- A PATH preflight. A fresh `conda install comparem2` has none of the thirteen
  tools, and without this the first thing a new user saw was a Snakemake
  traceback from whichever rule was scheduled first.

Version stays `3.0.0.dev0`; `recipe/README.md` holds the release steps.

### Two fields for the steps around a command
GTDB-Tk needs a file written before it runs and its output reshaped after, and
neither is an argument list. Rather than let one tool become a hand-written
rule, `Tool` gained two fields:

- **`files`** — path-to-content, rendered from the `Context`, written by
  `prepare()` and declared as a rule input. GTDB-Tk's two-column `--batchfile`,
  which exists because canonicalisation puts each genome in its own directory
  and `--genome_dir` therefore cannot be used.
- **`post`** — argument lists run after the command. The `bac120`/`ar53` merge.

Considered and rejected:

- **`awk`/`printf` in the rule.** Untestable, and the quoting of a tab-separated
  format inside a generated shell block is exactly the kind of thing that looks
  right and is not.
- **A pre-step symmetrical to `post`.** Unnecessary: the batchfile's content
  depends only on the sample list, which is known before anything runs, so it is
  data rather than a step. Fewer moving parts, and it becomes a declared input,
  which a shell step never could.
- **Declaring GTDB-Tk's real outputs instead of merging.** An all-bacterial set
  writes no `ar53` file, so a declared output would fail on most real input.

Two details that took a moment to see. The step runs through an absolute
`sys.executable`, because under `--use-conda` the rule's environment holds the
tool and not CompareM2. And a declared file is written **only when its content
changes** — it is a rule input, so rewriting an identical one moves its mtime
and re-runs GTDB-Tk, hours of work triggered by a four-line file.

A test asserts GTDB-Tk is the only tool using either field. `post` is not a
licence for shell work.

### No container image
Dropped as a release blocker, on Carl's call: pixi and conda have both got good
enough that a hand-built image would be a third installation path to keep in
step with the other two, for a case neither of them already covers badly.

Bioconda builds a BioContainer for the package automatically, so an image will
exist regardless — it just contains the pipeline and no analysis tools, which
is honest about what the package is. A thirteen-tool image was never going to
be one environment anyway (CheckM2's DIAMOND 2.1.x against Bakta's 2.2.x), so
it would have been two environments in one image, built and verified by hand.

v2 had one. This reverses "both existed for v2 and will return", which was
written in the README and in STATUS.md as recently as this morning.

### Environments are addressed by content, which AMRFinder needs
Read from Snakemake 9.26.1's `deployment/conda.py`: a deployed environment's
directory is `md5(realpath(envs_dir) + env file content)`, deliberately
excluding the env file's own path. Two consequences that are not cosmetic.

**It is what makes AMRFinder work at all under `--use-conda`.** `amrfinder -u`
refuses `-d` and writes into `$CONDA_PREFIX`, so the download rule and the
analysis rules have to end up in the *same* deployed environment — which means
their env files must be byte-identical, not merely equivalent. Hence
`_AMRFINDER_SPEC` as a shared constant, and a test asserting the two rendered
files are equal.

**It is why `--conda-prefix` defaults to a shared `~/.comparem2/envs`.** Moving
the prefix changes every hash, so all 14 environments re-solve and AMRFinder's
database is fetched again. Same reasoning as the database directory, one step
sharper.

### Snakemake by name, not by module
Found by running the installed package: `comparem2 ... --use-conda --dry-run`
from `/tmp/cm2venv/bin/comparem2`, without the environment activated, died with
`FileNotFoundError: 'snakemake'` out of `subprocess.run` — three lines after
printing what it was about to do. The CLI shelled out to a bare `snakemake`,
which is only on PATH when the environment happens to be active. It is now
`sys.executable -m snakemake`: this package's own dependency, so the right copy
is the one beside the running interpreter.

Under pixi this never surfaced, because `pixi run` activates the environment.

### CarveMe gets a wrapper, because a solver parameter is not reachable
`carve` spent 601 s of a 609 s run inside SCIP and then returned a model with
253 of its annotated reactions missing, because conda-forge's SCIP links PaPILO
and PaPILO presolves this problem's optimum away (see *What went wrong*). One
SCIP parameter fixes it. Neither CarveMe nor ReFramed exposes one, so
`src/comparem2/carve_scip.py` sets it and calls CarveMe in-process.

Considered and rejected:

- **Relaxing CarveMe's gap limit.** The cheapest-looking knob, and wrong: at a
  5% gap the run finishes in 33 s with a *1,160-reaction* model, worse than
  either. It buys speed by keeping the bad search's first feasible point.
  Measured, not reasoned about.
- **Pinning `scip`.** conda-forge has 10.0.2, and it carries PaPILO 3.0.0 and
  behaves the same — still in the MILP at 300 s. There is no conda-forge SCIP
  without PaPILO to pin to.
- **`pyscipopt` from PyPI**, whose wheel bundles a SCIP without PaPILO and
  solves in 9.8 s. It would mean a pip package shadowing the conda one that
  bioconda's carveme depends on, in an environment pixi and conda both manage —
  and nothing like it would work under `--use-conda`.
- **A rewrite, in Rust or otherwise.** The question that started this. Every
  line of Python in the path — CarveMe's included — is about 8 s of the 609:
  DIAMOND 1.8 s, universe model 1.7 s, scoring 4.0 s, SBML out 0.9 s. A perfect
  rewrite of all of it saves under 2%.
- **More threads.** SCIP's branch-and-bound here is one core, and CarveMe is
  per-genome, so the fan-out that matters is Snakemake's and already exists.

The wrapper runs under a bare `python`, which contradicts the rule `steps.py`
established a few entries above — and has to. `steps.py` is our code and needs
our interpreter; this imports `carveme` and needs the interpreter of the
environment the tool is in, which under `--use-conda` is a different one. Both
import nothing from their own package, for the same reason, and a test enforces
both halves.

It also earns its keep twice: giving `carve` an input path inside CarveMe's own
output directory is what stops it overwriting Bakta's feature table.
`Tool.executable` came with it, because the preflight now sees an interpreter as
argv[0] and would have looked for `python`, found it, and never reported carveme
missing.

---

## 2026-09-03

### FastTreeMP was reachable, measured, and rejected
The spec's comment claimed `threads=1` because there was "nowhere to set"
`OMP_NUM_THREADS` — commands are argument lists, not shell strings. That reason
had already expired: `Tool.env` was added for GTDB-Tk's `GTDBTK_DATA_PATH` and
`snakefile.py` emits an `export` line for it, and `bioconda::fasttree` ships
`FastTreeMP` in the same package as `FastTree`. The switch was a two-line change.

**Measured** on thylakoid, `fasttree 2.2.0` build `h7b50bb2_1` — the build in
`pixi.lock` — with the catalogue's own flags, `-nt -gtr`.

A real panaroo core alignment, 7 taxa x 2,066,459 bp:

| binary | threads | wall s |
| --- | ---: | ---: |
| FastTree | 1 | 242.3, 209.4 (two reps) |
| FastTreeMP | 1 | 251.7 |
| FastTreeMP | 2 | 278.5 |
| FastTreeMP | 4 | 254.6, 200.2 |
| FastTreeMP | 8 | 204.3 |
| FastTreeMP | 16 | 208.2 |

Two reps of the *same single-threaded binary* differ by 33 s, 14% — wider than
any plain-against-MP gap in the table, and the machine was carrying load 5–9
from other work throughout. On the quiet 4-taxon case (`tests/E._faecium`,
1,935,176 bp) the variance is small and the sign is consistent: 22.67 s plain
against 23.19 s at 4 threads and 23.23 s at 8, so MP is 2.3–2.5% **slower**.

Simulated alignments were needed to vary the one axis real data here cannot —
every core alignment on the machine has 4 or 7 taxa. 100 kbp, ~0.5% divergence
per branch:

| taxa | plain | MP x8 | speedup | CPU s, plain → MP |
| ---: | ---: | ---: | ---: | --- |
| 25 | 25.13 | 22.31 | 1.13x | 25.1 → 35.9 |
| 100 | 132.54 | 115.67 | 1.15x | 132.5 → 181.9 |
| 400 | 597.47 | 546.18 | 1.09x | 597.5 → 854.9 |

**The speedup does not grow with taxon count.** That was the obvious objection —
four taxa give FastTree one internal split to spread across threads, so of
course OpenMP does nothing; hundreds of genomes should be different. They are
not. From 25 to 400 taxa the payoff sits between 1.09x and 1.15x, for 40–65%
more CPU and 8 cores Snakemake would have reserved.

The 25- and 100-taxon runs are single measurements on a quiet machine (load
1.2–2.0). The 400-taxon row is the mean of two runs each, ordered
plain/MP/MP/plain so that drift in machine load cancels: the machine was busy
with other sessions and load fell monotonically across the four runs, 10.29 →
9.70 → 8.63 → 6.28 sampled during each. The plain runs therefore averaged load
8.29 against the MP runs' 9.17, which biases *against* MP — 1.09x is a floor,
not a ceiling.

**A first pass at 400 taxa was thrown away, and it is worth saying why.** It
reported MP at 580.9 s and 589.1 s against a plain baseline of 545.6 s, i.e. MP
slower, and that was an artifact: load was sampled once before each run rather
than throughout, and the baseline happened to start at load 1.10 while the MP
runs started at 7.11 and 9.99. Re-running the plain binary under realistic load
gave 615.1 s for the same work — a 13% penalty that had been credited to
FastTreeMP. The conclusion did not change, but the number did, and an
unbalanced benchmark on a shared machine is how you get a right answer for a
wrong reason.

Wall time equalled user+sys in every plain run. Every MP run exceeded it by
1.5–2.0x, whether given 2 threads or 16 — that is the average number of cores
actually kept busy, and it is what caps the speedup. It is not Amdahl on the
support phase either: with `-nosupport` removing that stage entirely, MP at 16
threads was still slower than one thread (619.0 s against 526.2 s).

One side effect, had it been adopted: at 7 taxa MP changes branch lengths in the
sixth decimal — `0.003849049` against `0.003847998` — from floating-point
summation order. Topology and support values are identical, MP is deterministic
across thread counts, and at 4 taxa the output is byte-identical.

### 59% of FastTree's runtime is support values nothing reads
Found while reading the phase log for the above. At 7 taxa the run reaches
"Optimize all lengths" at 99.25 s and reports `Total time: 239.96` — everything
after is SH-like support, 1000 resamples. Confirmed by running the flag:

| input | default | `-nosupport` | saved |
| --- | ---: | ---: | ---: |
| 7 taxa x 2.07 Mbp | 239.96 s | 98.03 s | 141.9 s, 59% |
| 4 taxa x 1.94 Mbp | 21.46 s | 12.93 s | 8.5 s, 40% |
| 400 taxa x 100 kbp | 545.58 s | 526.24 s | 19.3 s, 3.5% |

The fraction is a property of the shape, not of FastTree: support cost scales
with alignment length, the ML search with taxon count. Few genomes over a
megabase core alignment is the pipeline's normal case, so 59% is the figure
that applies here.

Topology and branch lengths come out byte-identical; only the `1.000` internal
labels drop. And `report.py`'s `draw_tree` writes text in an `elif node.name`
hanging off `if node.children`, so it labels leaves only — FastTree's support
values are parsed into `_Node.name` and never drawn. At the 4-taxon test-set
shape they do not even reach the newick: with 3 unique sequences of 4 there is
no non-trivial split to label, and `n4_plain.newick` and `n4_nosup.newick` are
byte-identical, so those 8.5 s produce nothing at all.

Not acted on, because `fasttree.newick` is a product in its own right and
someone opening it in iTOL at larger taxon counts would lose real information.
The choice is to drop the values or to render them, not to leave both.

### A fourteenth tool, and the niche-media idea that did not survive measurement
The ask was to make `carveme` more useful: simulate growth on media standing in
for ecological niches, score each genome on them, and get a high-level view of
its metabolism. The idea is right and the implementation it implies does not
work. What shipped instead is `biosynthesis`, per-compound rather than
per-medium.

**No draft grows on any defined medium.** Eleven real CarveMe models — four
*E. faecium* from `results_full13`, seven *S. aureus* from the `verify` run —
against CarveMe's own media, applied exclusively (every exchange to 0, then the
medium's compounds to −10 mmol/gDW/h, which is the paper's phenotype-array
protocol):

| medium | growing, of 11 |
| --- | ---: |
| M9 | 0 |
| M9[-O2] | 0 |
| M9[glyc] | 0 |
| LB | 0 |
| LB[-O2] | 0 |
| complete, every exchange at −10 | 11, at 9.9–21.1 h⁻¹ |

Cross-checked in two libraries — cobrapy 0.32.1 with GLPK and reframed 1.6.0
with SCIP — which disagree on the complete-medium *rate* and agree on every
zero. The rates differ because cobrapy's SBML reader adds exchange reactions for
`boundaryCondition="true"` species, of which CarveMe marks every extracellular
metabolite, so it solves a model with six more exchanges than CarveMe wrote.
ReFramed reads what is there, which is why the tool uses it.

**Growth is one bit that a single metabolite destroys.** Adding a demand
reaction per biomass precursor: on LB, `116_2` can produce 52 of its 53
precursors and fails on menaquinol-8. `COL` fails on asparagine, alone. Per
compound, 52 bits survive what kills the one — which is the whole argument for
the shape the tool ended up with.

**A plain M9 producibility scan cascades**, so it cannot be the readout either:
`116_2` comes out with 26 of 53 precursors unreachable, but no folate means no
purines means no ATP, and reading 26 as 26 auxotrophies is wrong. Hence three
verdicts — `de_novo` from M9 alone, `upstream` from M9 plus the rest of the
panel, `none` from neither.

**The background may not be the complete medium.** With every exchange open,
`COL` looks able to make asparagine: it imports the Gly-Asn dipeptide and
hydrolyses it. Salvage is not synthesis, and the panel background excludes
peptides by construction because they are not on the panel.

Two other framings were built and rejected on the way:

- *Greedy medium reduction* — close each non-M9 exchange in turn, keep it closed
  while growth survives. Fast (211 LPs, 1.4 s) and it separates the species
  cleanly, but it is order-dependent and says so out loud: it reports `116_2` as
  requiring L-methionine *S*-oxide (because `met__L` sorts first and was closed
  first), the tripeptide Pro-His-Glu, and benzoate. Nobody can act on that.
- *A Biolog-style carbon-source scan*, the one framing with published
  validation. It works — 196 substrates, 3 s a genome, and it recovers real
  biology: the *E. faecium* drafts use sugars and no TCA intermediates, which is
  correct for an organism without a complete TCA cycle, and the *S. aureus*
  drafts use αKG, succinate, fumarate and malate. But it is not comparable
  across genomes. It needs a background found by search, and `E8202` returned 11
  usable substrates against 53 and 67 for its two conspecifics purely because
  its background leaks 0.0154 h⁻¹ against their 0.0064 — the score tracks the
  background, not the metabolism. The panel size varies too, by 40–60 substrates
  between strains of one species, because a model only carries exchanges for
  what carving kept.

### The biosynthesis probe target is the pathway's product, not the vitamin
Three targets were tried and rejected, each against `iML1515` — *E. coli* K-12,
manually curated — where the answer is known:

| probed | verdict on iML1515 | why it is the wrong target |
| --- | --- | --- |
| `fol` | no route | de novo synthesis runs dihydropteroate → dihydrofolate → THF; folate is not an intermediate. It also called *S. aureus* unable to make the compound sulfonamides work by blocking. Use `thf` |
| `thm` | no route | free thiamine is a salvage substrate; synthesis ends at thiamine phosphate → ThDP. It called *E. coli* a thiamine auxotroph. Use `thmpp` |
| `lipoate` | no route | the de novo product is protein-bound lipoyl, not free lipoate. Returned "cannot make" for all eleven drafts, and would for any organism. Dropped |

`nad` replaced `nac` for the same reason in reverse: with both on the panel each
rescued the other, so the pair measured a kinase. The rule that came out of it —
one member per nutrient family, probed in the form the pathway ends at — is in
DESIGN.md and has a test.

With those fixed, **iML1515 returns 31 of 32 de novo**. The exception is
adenosylcobalamin, which *E. coli* genuinely cannot synthesise de novo. That is
the calibration for the whole section.

**The family rule was then checked empirically rather than argued.** Leave one
compound out of the panel, recompute, and see whether any *other* compound's
verdict moves, over five models. 2 of 32 move, and both are real precursor
relationships rather than interconvertible forms:

- dropping `met__L` flips `ile__L` from `upstream` to `none` in `116_2` and
  `E8202` — isoleucine via 2-oxobutanoate from methionine, an alternative to the
  threonine route.
- dropping `thr__L` flips `gly` the same way in the same two — glycine from
  threonine by threonine aldolase, alongside the serine route.

Which is exactly what `upstream` is for. It also settled the one family the unit
test got wrong on first writing: protoheme and siroheme are separate branch
products of uroporphyrinogen III, not forms of one nutrient, and dropping either
changes no verdict in any of the five models.

### What the panel does and does not recover
Measured on the eleven drafts. `none` in all four *E. faecium*: leucine,
methionine, threonine, tryptophan, valine, riboflavin, pantothenate, NAD,
biotin, and both quinones — with arginine and histidine in three of the four,
`E8202` having them as `upstream`. `none` in all seven *S. aureus*: thiamine
diphosphate, NAD, biotin — and asparagine.

The B-vitamin requirements are right; enterococci were the assay organisms for
those vitamins historically. Thiamine and nicotinate are in the described
chemically defined medium for *S. aureus*. Menaquinone-8 comes out de novo in
four *S. aureus* and unreachable in every *E. faecium*, and ubiquinone-8 in
neither — correct for Firmicutes.

**Asparagine in all seven *S. aureus* is a false call**, and it is left in the
report rather than special-cased: a uniform column is flagged as carrying no
comparative information, which is the general form of the warning, and a panel
member removed because one clade gets it wrong stops being comparable.

The duplicate pair is identical on both tables, which is the standing
cross-check.

---

## What went wrong

Each of these produced a rule in DESIGN.md. They are collected here so the
decisions above stay readable, but the rule and its reason belong together —
if you are about to undo one of those rules, this is the section to read first.

### A solve is not a working environment
Two tools silently resolved to years-old builds that install cleanly and crash on
first use:

| Tool | Unpinned resolved to | Breaks on |
| ---- | -------------------- | --------- |
| bakta | 1.8.1 (2023) | `pyrodigal.OrfFinder`, renamed `GeneFinder` in pyrodigal 3.x |
| panaroo | 1.1.2 (2020) | `Bio.Alphabet`, removed in Biopython 1.78 |

Neither is a solver failure — the solver did what it was asked. Bioconda keeps
old builds forever, and an unconstrained `tool = "*"` lets the solver satisfy
some *other* package's constraint by reaching back years.

### Three bugs the first end-to-end slice caught
None of which reading could have found:

1. **Bare `{sample}` in a shell block is a runtime NameError.** Snakemake
   resolves wildcards in `input:`/`output:` but exposes them as
   `wildcards.sample` inside `shell:`. The Snakefile parsed and built the right
   DAG, then failed on execution.
2. **`TreeCluster.py` requires `-t/--threshold`.** The drafted command omitted
   it. v2's defaults (`max_clade`, `0.05`) were adopted.
3. **Sample names can contain spaces.** v2's own test set ships
   `116_2 duplicate.fna`, which produced a silently broken wildcard.

### Four defects found by reading the tools' papers
Writing interpretation guidance meant checking each declared command against
what its paper says the tool does. Every one of these produces a Snakefile that
parses and a DAG that builds, which is why no test caught them:

| Tool | Defect | Fix |
| ---- | ------ | --- |
| sylph | `sylph profile <db>.syldb <assembly>.fna` passes assemblies as positional FASTA, which `profile` treats as **reference genomes**, not samples. With no FASTQ or `.sylsp` present it exits `No read files found`. | **removed** |
| skani | Ran at defaults `k=15, c=125`, described in the paper as tuned for complete, similar genomes. | `-c 70`, the paper's middle preset |
| panaroo | The report's Soft core (95–99%) and Cloud (<15%) bins are unreachable below 20 and 7 genomes, so two rows always read 0 and all accessory content piled into Shell. | exact counts below 20 genomes |
| fasttree | Declared `threads=4` but invoked plain `FastTree`, which is single-threaded. | `threads=1` |

**sylph was removed, not repaired, and that is the lesson.** It profiles
metagenomic *reads*; v3's input is assemblies, which is not the question it
answers. The broken command line was a symptom of selecting a tool by capability
blurb rather than by input type. skani already covers fast
assembly-to-assembly identity, so nothing was lost.

**The panaroo bin arithmetic was real on live data, not just in theory.** On four
genomes the old bins would have read `Core 2091 / Soft core 0 / Shell 1689 /
Cloud 0`. The switch-over is now pinned by tests, including one asserting that 20
is the smallest N at which all four conventional bins can hold a cluster.

### `Database.url` was dead code
`Database` carried a `url` for all four databases and **no code read it** — the
only `.url` in `src/` was `Citation.url`. So v3 declared four databases with
measured sizes, printed `databases: 143.2 GB + 2 of unknown size`, and then
never fetched anything. That is the worst of the three options: not having
downloads is defensible, announcing a total and failing minutes later inside a
tool is not.

It went unnoticed because the test machine's databases had been placed by hand.

### GTDB-Tk's database was unreachable through `--databases`
GTDB-Tk has no flag for its database; it reads `GTDBTK_DATA_PATH`, which the
generated rule set nowhere. So `--databases` was **silently ignored for the
largest database in the pipeline** — 91% of the install weight, pointed wherever
the ambient environment happened to point. `Tool.env` exists because of this.

### Snakemake locks the working directory, not the output directory
Two `cm2` runs in one checkout collided even with different `--output`, and a
killed run left a lock the next could not clear. The cause: Snakemake locks its
*working directory*, and `cli.py` ran it from the checkout root while pointing
`--snakefile` into the output directory.

Fixed by resolving `--output` to an absolute path and passing it as
`--directory`, so `.snakemake` lives in the output directory and the lock means
what it should. Rejected `--nolock`, which removes the guard entirely and would
let two concurrent runs on one output silently clobber each other. Cost,
accepted: absolute paths in the generated Snakefile, which was already true of
the input symlinks.

### `--set` could not express a single-dash flag
Found by adding skani's `-c 70`, the first single-dash parameter in the
catalogue. `parse_overrides` split on the first `--` and prepended `--` to the
rest:

| Written | Produced | |
| ------- | -------- | - |
| `skani-c=125` | `SystemExit` | rejected outright |
| `skani--c=125` | `-c 70 --c 125` | default not replaced, and `--c` is not a skani flag |

The flag now keeps whatever dashes it was written with, and the tool is matched
against the catalogue longest-first so `snp-dists` is not split on its own
hyphen. Every other tool's parameters happen to use long flags, which is why it
survived — a passthrough mechanism only gets exercised where a default exists to
exercise it.

### skani was throwing away half its output
`skani triangle --full-matrix` writes two matrices: identity at `-o`, and the
aligned fraction at that path plus `.af`. v3 declared only the first. Found by
reading a real run's log, not the paper — the paper says AF is computed, not
that the file appears next to the output.

It matters because skani emits an ANI once alignment covers as little as ~15% of
a genome, so identity alone cannot distinguish whole-genome relatedness from a
shared plasmid or conserved core. The four test genomes show it: 116_2 against
E8202 reads 99.14% ANI on an aligned fraction of 74–90%, depending on direction.

### GTDB-Tk's rule was wrong in four ways, and its comments said otherwise
The last unexecuted tool, taken apart before spending six hours downloading its
database. Every one of these would have surfaced only at runtime:

1. **The batchfile was never written.** `--batchfile` named a path no rule
   created. The comment above the command read "the rule writes a batchfile
   first".
2. **The summaries were never merged.** The declared `gtdbtk.summary.tsv` is not
   a name GTDB-Tk writes; it emits `bac120` and `ar53` separately. The comment
   read "the rule concatenates them".
3. **`--skip_ani_screen` does not exist in 2.7.2.** It was real in the versions
   whose ANI screen used Mash and needed either `--mash_db` or permission to
   skip. 2.7 screens with skani from the reference package and removed the flag,
   so the command would have exited on `unrecognized arguments`.
4. **The database was the wrong release.** The catalogue pointed at r226;
   `gtdbtk/config/common.py` in 2.7.2 reads
   `COMPATIBLE_REF_DATA_VERSIONS = ['r232']`. The tool would have refused the
   data after downloading 141.4 GB of it.

The pattern is the one this section keeps recording, in its purest form: two
comments describing steps that did not exist, in a rule nobody had run, plus
two facts about an installed tool that were never checked against the installed
tool. `gtdbtk --help` and one `grep` in the package answered both, in a minute.

Worth the note: (4) made things *better*. r232 is 60.8 GB against r226's
141.4 GB, because it dropped FastANI's reference genomes for skani sketches —
so the pipeline's largest cost more than halved, and the fix propagated to about
twenty numbers across the docs. `gtdbtk` is now pinned `>=2.7`, since the pin
and the database release are one decision, not two.

### A comment that was simply wrong
`pixi.toml` claimed the test genomes are listed rather than globbed because a
shell glob would split `116_2 duplicate.fna` into two arguments. False — glob
results are not word-split, only unquoted variable expansion is. Corrected after
a real run expanded `tests/E._faecium/*.fna` to four correct paths.

Kept as an entry because it is the same failure mode as the rest of this
section, applied to prose instead of code: a plausible mechanism asserted
without being tested.

### The first `--tui` run found five defects
Launched for the first time on thylakoid over the four *E. faecium* genomes.
checkm2 failed, and then the whole 13-tool run stopped: twelve tools that had
nothing to do with checkm2 stayed at `pending`, and a green `Report:` line was
printed for a run that had produced no output.

All five had one cause. `tui.execute()` duplicated `cli.py` instead of sharing
it, and drifted:

1. **The env files were never written.** `cli.py` called `render_envs()`; the
   TUI did not. checkm2's rule carries a `conda:` directive, so Snakemake ran
   the job and then failed *recording metadata* for it with a `WorkflowError`
   — which aborts the workflow, not the job. A missing 200-byte file killed a
   13-tool run.
2. **`--isolated-launcher` was dropped**, so `checkm2: command not found`.
3. **The Snakemake lock went back to the checkout**, because `runner.run()` was
   called without `workdir=`. Exactly the defect *Snakemake locks the working
   directory* records as fixed — fixed in the CLI, reintroduced beside it.
4. **`--until`, `--set`, `--keep-going` and `--dry-run` were ignored.** The TUI
   opened with all 13 tools selected regardless, putting GTDB-Tk's 141.4 GB one
   keypress away for a user who had asked for one tool.
5. **`runner.run(dry_run=True)` could not work.** `ExecutionSettings(dryrun=…)`
   raises `TypeError` — dry run is an executor plugin, not a setting — and the
   broad `except Exception` reported that as a failed workflow.

The fix is `snakefile.prepare()`, which writes the Snakefile *and* the env files
and is now the only way either entry point builds a workflow. The rest is
argument threading.

Two more surfaced while verifying the fix, both older than the run:

- **No tool could ever have been marked `done`.** `job_finished` carries
  `job_id`, and the runner read `jobid`, which is what `job_info` uses. Every
  finish event arrived with no rule attached and the TUI dropped it. A run that
  completed 6 of 6 steps reported that nothing had run. Only `job_info` carries
  `rule_name`, so the runner now remembers the mapping. Invisible before,
  because the report was rendered unconditionally — making the failure path
  honest is what exposed it.
- **The selection column was blank.** The marks were `[x]`, `[+]` and `[ ]`,
  and a `DataTable` cell given a `str` is parsed as Rich markup: `[x]` is a tag,
  not text. An interface for choosing tools showed no choices.

The lesson is the one this file keeps relearning, in a new place: **a second
implementation of a path that already works is where the bugs go.** The unit
tests were no help — 92 of them passed throughout, because not one of them
called `execute()`. There are now 100, and all 8 of the new ones fail against
the pre-fix source (checked by stashing `src/` and re-running them).

Two of the eight need real Snakemake and are skipped where it is absent, which
is deliberate: the defect was in Snakemake's own field names, and a fake event
stream would have agreed with whatever the code assumed.

### The default database directory was `./databases`, so it was per-run
A cwd-relative default meant the same command run from two directories fetched
a second copy of a set whose measured part is 143.2 GB. Nothing warned, and
nothing pointed the two runs at each other: the flag existed, so the fix on
thylakoid was to type `-d /evo/postdoc/cm2-databases` on every invocation and
write in STATUS.md that forgetting it re-downloads 6.9 GB. A default that has to
be overridden by hand on every run to avoid wasting 143 GB is the wrong default.

Now `~/.comparem2/databases`, with precedence `-d`, then
`$COMPAREM2_DATABASES`, then that. Home-relative rather than under `--output`
because databases outlive any one run's results, and outside any checkout so
deleting a checkout does not cost a re-download — which is the rationale
STATUS.md had already recorded for placing them by hand.

`$COMPAREM2_DATABASES` is a deliberate third way to say the same thing, against
the usual preference for fewer. It is the only one that can be set *once*: `-d`
has to be retyped, and a home directory is the wrong place for 143 GB on a
cluster with a quota on it. Without it the shared default is unusable exactly
where the sharing matters most, and the answer would be back to typing `-d`.

The resolved path is now printed with the download list, because the default is
no longer somewhere the user can see:

```
to download: checkm2, gtdb, bakta-light, amrfinder (143.2 GB + 2 of unknown size) -> /evo/postdoc/cm2-databases
```

Found alongside it: `render_report` was passed the *unresolved* `args.databases`
while `prepare` and the TUI got the resolved one. Harmless while the default was
relative to a cwd that had not changed, and a real divergence as soon as it was
not. A test now asserts the two agree.


### Nine minutes of CarveMe was a presolver eating the optimum
Carl asked whether CarveMe could be rewritten to run faster. It could not: the
Python is 8 s of 609. What the profile did show is that the 601 s in the MILP is
CarveMe's own hardcoded 600 s limit expiring, so the run was not solving, it was
giving up — and returning the best point it had found.

Then the same problem solved in 9.8 s, to proven optimality, under a different
SCIP build on the same machine. Byte-identical problem: the MILP was written out
from each build and the md5s matched (`fba2ad10…`), same carveme 1.6.6, same
DIAMOND hits.

| SCIP | MILP | status | model | annotated rx dropped |
| ---- | ---: | ------ | ----- | -------------------: |
| conda-forge 10.0.3, as shipped | 601 s | timelimit | 1,193 rx / 750 met | 253 |
| the same, `presolving/milp/maxrounds=0` | 42.7 s | gaplimit | 1,742 rx / 1,175 met | 44 |
| PyPI wheel 10.0.2 | 9.8 s | optimal | 1,738 rx / 1,176 met | 45 |

The one structural difference between the builds is PaPILO, which conda-forge
links and the wheel does not. Two hypotheses tested and rejected on the way: not
the SCIP version (conda-forge 10.0.2 has PaPILO 3.0.0 and was still in the
MILP when it was stopped at 300 s — it was never run to a conclusion, so "just
as slow" is an inference from that, not a measured end state), not symmetry
handling (`misc/usesymmetry=0` ran to the 900 s limit).

**The shipped run is also worse, not just later** — 253 of 1,069 annotated
reactions dropped against 45 — so "the models were fine, just slow" was never
available.

Reduced to the `scip` command line, one build (conda-forge 10.0.3 / SoPlex
8.0.3 / PaPILO 3.0.1), one written-out problem, `limits/gap 0.001`:

| run | reported | time | primal | dual |
| --- | -------- | ---: | -----: | ---: |
| `read lp; optimize` | time limit | 300.0 s | 913.500 | 935.696 |
| `read lp; read sol_947; optimize` | gap limit | 4.3 s | 947.500 accepted as feasible | 947.796 |
| `read lp; read sol_943; optimize` | **optimal** | 5.1 s | 943.500 | 943.500 |
| `read lp; set presolving milp maxrounds 0; optimize` | **optimal** | 7.5 s | 947.500 | 947.500 |

**This corrects the first reading of the same measurements**, which took the
943.4997 the PyPI wheel called optimal to be the optimum and PaPILO to be
straightforwardly unsound. It is not that clean. 947.4997 is feasible too, so
the wheel's "optimal" was also wrong — and **rounding either point's binaries to
exact integers leaves an infeasible LP**, checked independently of the solver's
own checker. Both are feasible only at tolerance: 5e-11 on the constraints,
exactly 1e-6 on integrality, against a default `feastol` of 1e-6.

So the honest statement is that "optimal" is not well defined on this problem at
default tolerances, because of CarveMe's conditioning: `minmax_reduction`
couples every flux to its indicator with bigM=1e3 against eps=1e-3, six orders
of magnitude apart. A SCIP maintainer would be within their rights to call the
dual bound a scaling consequence rather than a bug, and the report upstream is
scoped accordingly — the reproducible, tolerance-independent claim is that one
build and one file yield three different objective values, two of them labelled
optimal, and that this presolver costs 12–60x wall time and a quarter of the
annotated reactions.

Both genomes tested behave the same way — E8202, 3,185 proteins: 908.1 s and 261
annotated reactions dropped, against 16.7 s and 45. Both are *E. faecium*, which
is the limit of what has been checked.

Worth reporting upstream: any conda install of CarveMe has this, and the models
it produces are quietly smaller than the method asks for. The 4 MB models this
repository recorded as CarveMe's output on 2026-09-02 are those models.

### `carve` was silently overwriting Bakta's feature table
Found while tracing the above. `carve` derives its DIAMOND output path from its
*input* path — `os.path.splitext(inputfile)[0] + '.tsv'`, in `carve.py` — so
`carve …/bakta/<sample>.faa` writes `…/bakta/<sample>.tsv`. Bakta writes a
feature table under exactly that name.

In the run of 2026-09-02 morning, `samples/116_2/bakta/116_2.tsv` holds
12-column DIAMOND hits against BiGG gene ids. Nothing caught it because nothing
depends on that file: Bakta declares only its GFF3 and its FAA, and the report
reads the GFF3. So a declared-outputs discipline stopped this from breaking a
run, and did nothing to stop it happening — the file was wrong for anyone who
opened it.

The wrapper links the FAA into CarveMe's directory and points `carve` at the
link, which puts the hits in `carveme/<sample>.tsv` and makes them a declared
output rather than a stray. `Tool.files` could not have done it: it maps a path
to *content*, and this content is another rule's output, which does not exist
when the Snakefile is rendered.

### The content-addressed environment sharing was executed, not just argued
`catalogue.py` had a paragraph explaining why AMRFinder's fetch rule and its
analysis rules end up in the same deployed environment — necessary, because
`amrfinder -u -d <dir>` refuses any directory but the default, so the database
can only live inside `$CONDA_PREFIX`. The argument was read out of Snakemake's
`conda.py` and never run: the 09-02 `--use-conda` run stopped at
`--until seqkit mashtree treecluster skani checkm2`.

Run today. **Measured**: 6 → 8 environments in the shared prefix, five rules
(one fetch, four analysis) into one directory
`68e8563502afe8a0983c6c2bb5b459c1_`, because the two rendered env files are
byte-identical at md5 `cb5de824e5b0359eeb580a51570bd742`. The fetch rule built
the environment and the analysis rules joined it, so the sharing does not
depend on ordering — which was the specific way it might have "worked by
accident". Output byte-identical to the pixi run for all four genomes.

The evidence that matters is not exit 0. The pixi environment also carries
amrfinder 4.2.7 *and* database 2026-08-07.1, so correct output would not
distinguish the deployed binary from pixi's. AMRFinder prints its own software
and database directories on every run, and the per-sample log names the
deployed environment for both. Tools that report their own paths are worth more
than tools that do not, when the question is which copy ran.

### The stale thylakoid checkout was stashed, not discarded
STATUS.md had recorded the exact commands to bring `/evo/postdoc/CompareM2`
current and had verified nothing in its rsync snapshot was unique. The
amrfinder run forced the issue — it needs master's `catalogue.py`, and the main
checkout is the only one with a `.pixi`, so the other clones were not an option.

Carl's call was `git stash push -- src tests` plus a `.rsync-snapshot-backup/`
directory for the three untracked files, rather than the `git checkout --` and
`rm -f` the earlier plan proposed. Same end state, recoverable. The general
form: when a cleanup on a remote machine is believed safe but the belief has
not been tested by needing the files back, the reversible route costs nothing.

### `--use-conda` needs conda on `PATH`, and on thylakoid that is not obvious
The first attempt died at DAG construction with `Error running conda info. Is
conda installed and accessible?`. `conda` is not in `.bashrc`, not in the pixi
environment, and not in `pixi.toml` — it is a pixi **global** tool at
`~/.pixi/bin/conda`. The 09-02 script's `export PATH=$HOME/.pixi/bin:$PATH` was
load-bearing for a reason that had nothing to do with finding `pixi` itself.

Not a code defect: a bioconda install has conda by definition. Recorded because
it costs a failed run to rediscover, and the error message points at the
machine rather than at `PATH`.

### Snakemake installs the tools, and the flag that said so is gone
`--use-conda` was a flag, defaulting off, and the pixi environment carried all
thirteen co-solvable tools. Two models: pixi for development and HPC, per-rule
conda deployment for distribution.

Carl's call, and it is the right one: **pixi is how you install a development
environment, not a deployment model.** Snakemake can install the tools, so it
should, always. Deleted rather than automated — an earlier proposal in the same
conversation was a tri-state `--use-conda auto` that would guess from whether
the tools were on PATH, which is a heuristic standing in for a choice that
should not exist.

What went with the flag: `--isolated-launcher`, `Tool.isolated`,
`Tool.executable`, the `per_rule_conda` and `launcher` parameters threaded
through three modules, `missing_executables()`, and the thirteen tool
dependencies in `pixi.toml`. 417 insertions against 403 deletions across eleven
files, and the net effect is that a user types `cm2 *.fna`.

Two things this fixed that were not the point:

- **The tool set had been pinned in two files, and they had drifted.**
  `gtdbtk>=2.7` in `catalogue.py`, `gtdbtk = "*"` in `pixi.toml` — and the
  `osx-arm64` probe recorded in STATUS.md had already shown what the unpinned
  spec resolves to: gtdbtk 1.0.2 from 2019. `catalogue.py` is now the only
  place a tool is named.
- **`CheckM2` stopped being special.** `isolated=True` existed to give one tool
  a `conda:` directive when the others had none. Every rule has one now, so the
  DIAMOND 2.1.x-against-2.2.x conflict needs no mechanism — only a second
  environment, and a comment saying why.

The preflight shrank from fourteen checks to one. Nothing is expected on PATH,
so what is left to check is `conda` itself — which is the failure that actually
fires, and did, an hour earlier the same day.

### Two environments, not fourteen
Content addressing makes an environment per tool nearly free to write, and that
is the trap: fourteen solves cost fourteen copies of DIAMOND, python and numpy,
paid on first run. Eight single-tool environments had already measured 8.6 GB.
It is v2's 25 environments in a cheaper disguise.

So environments are **named** rather than derived per rule. `Tool.environment`
and `Database.environment` select a file; `Tool.conda` is the whole package list
of that environment, not the tool's own package. Eighteen rules, two names.
`render_envs` raises if one name is ever given two different package lists,
because that would write one file twice and let whichever rule rendered last
decide what the other one ran in.

**Measured 2026-09-03**, fresh prefix, all fourteen tools: 7.7 GB — `main`
6.0 GB, `checkm2` 1.8 GB — against 8.6 GB for eight of them separately. Both
solves took 76 s with a warm package cache, and 29 of the 30 rule activations
went to `main`.

Two rather than one is the DIAMOND conflict and nothing else. Verified
2026-09-01: `bakta>=1.10` co-solves with all thirteen others and fails only when
checkm2 joins.

**The thirteen-way co-solve was not a new risk.** It is the same solve
`pixi.toml` carried and every verification run used — 422 packages, seqkit
2.13.0, bakta 1.12.1, panaroo 1.8.0, gtdbtk 2.7.2, DIAMOND 2.2.5. What it does
change is the blast radius of an unconstrained spec: in a thirteen-way solve any
one tool can be reached backwards to satisfy another. So **every tool now
carries a `>=` floor**, at the build verified on linux-64, and a test enforces
it. Three had one before. `mlst` is floored at 2.33 rather than its verified
2.35.0, because 2.34+ need the Linux-only `libxcrypt1` and the lower floor keeps
the macOS finding in STATUS.md reproducible.

### The seven tools that had never been deployed
Making conda deployment the only model meant the seven tools never executed that
way had no verified route at all: gtdbtk, mlst, panaroo, snp-dists, fasttree,
carveme, biosynthesis. Two were the ones worth worrying about, because both
depend on *which interpreter a rule's shell gets* — `gtdbtk`'s post step runs
our own code through an absolute `sys.executable`, and `carve_scip.py` runs
under a bare `python` from the tool's environment, the mirror image. Both were
reasoned about in `catalogue.py` for exactly this case and neither had been run
in it.

Executed the same day: 31 of 31 steps, exit 0, all fourteen sections in the
report. Results agree with the pixi run — byte-identical for seqkit, amrfinder,
checkm2, gtdbtk, mashtree and treecluster; identical but for an embedded
absolute path for mlst and skani; identical values in a different row order for
snp-dists, whose order comes from panaroo's non-deterministic alignment; same
topology with sixth-decimal branch lengths for fasttree; same 3,780 clusters and
2,091 core for panaroo. Numbers in STATUS.md.

### `cm2 --setup`, and the install-time version that is not possible
The first run pays for the environment build, and it pays *before the first
job* — Snakemake deploys during DAG construction, so the run is silent for the
duration and looks hung. Carl asked what it would take for the installation to
have done it already.

**It cannot be the installation, and the reason is measured rather than
policy.** Snakemake addresses a deployed environment by
`md5(realpath(conda_prefix) + env file content)`, so the prefix is part of the
environment's identity. One byte-identical `main.yaml` went to three prefixes
and got three directories: `f35bbb1f…`, `00dbdb48…`, `efd5ffa1…`. The prefix is
a runtime choice — `--conda-prefix`, or `$COMPAREM2_CONDA_PREFIX`, which on a
cluster is set by everyone because home has a quota. A package deploying into
the default location at install time would therefore have built the wrong
directory for precisely the users who need it most.

Two further reasons, **not verified here** and flagged as such: `post-link.sh`
is the only hook and it runs inside the conda transaction that is installing
CompareM2, so it would be driving conda recursively against the same package
cache; and bioconda discourages post-link scripts, expecting them fast,
offline-safe and prefix-local. A 7.5 GB, 62 s post-link is none of those.

So it is an explicit step instead, and Snakemake already had the mode:
`--conda-create-envs-only`. Two properties make it usable as *setup* rather
than as a first run in disguise, both measured before the code was written:

- **No assemblies.** The DAG needs the per-sample FASTA at the bottom of it to
  exist, so a 26-byte stub goes into a temp directory and is deleted. Nothing
  reads it, because nothing runs.
- **No databases.** `-d` pointed at a directory that does not exist and the DAG
  still closed, because every database path in it is some rule's output. Setup
  works before any of the 62.5 GB has been fetched — which is the whole point,
  since otherwise "set up first" would mean "download 60.8 GB of GTDB first".

The temp workdir is safe because the *output* directory is not in the hash —
also measured: two runs with different `--output` against one prefix, and the
second built nothing.

Numbers: 61.7 s cold for both environments, 1.97 s when they exist, zero tool
outputs, no scratch left behind. The acceptance test is that a later real run
reuses it, and a `--until seqkit skani` run activated the same
`efd5ffa1fbfe3b0c3288c33676aaf20a_` and finished in 3.5 s.

`inputs` had to become `nargs="*"`, which means argparse no longer catches a
bare `cm2` — so that case now raises its own message naming `--setup`.

### Databases to /midifiler, environments to /evo
Carl's call, correcting a proposal of mine that put both on `/evo`: "the evo
drive is not very large." Measured — `/evo` is NVMe with 785 G free, and the
database root is 101 GB on disk. `/midifiler` is 13 T with 3.0 T free.

So the two variables now point at different volumes on purpose:

    COMPAREM2_DATABASES=/midifiler/carl/cm2_db_v3      13 T, spinning
    COMPAREM2_CONDA_PREFIX=/evo/postdoc/cm2-envs-two   NVMe

Databases are 94 GB of GTDB read sequentially, which is what a spinning volume
is good at. The environments stay on NVMe for three reasons: 7.5 GB does not
help the space problem, a conda environment is tens of thousands of small files
and every rule activates one, and **moving the prefix invalidates every
environment** because `realpath(conda_prefix)` is in Snakemake's hash. The
database path is in no hash at all, which is what made the move safe — verified
the same day, when `--setup` against a nonexistent `-d` and a real run against
the true one shared an environment.

Moved with `rsync -a` rather than `mv`: cross-filesystem, so `mv` is a
copy-then-unlink with no resumability and no verification. 101 GB in 12m23s at
138 MB/s, then `rsync -ani --delete` returned nothing and both roots measured
107,812,346,055 bytes. `bakta` is a *relative* symlink to `bakta_dl/db-light`
and survived. Proven working before anything was deleted: a full dry-run listed
only `amrfinder` to fetch — its marker is per-run by design — and a real
checkm2 run completed against the 2.9 GB database at the new path.

### `.bashrc` was pointing v3 at v2's databases
Found while checking whether the defaults were reasonable. Three stacked
`COMPAREM2_DATABASES` exports, v2-era, last one winning:
`/midifiler/carl/comparem2_databases`. It exists, holds 480 GB of v2 data
(`cm2_v2.15`, `cm2_v2.16`, `gtdb_sketch_release226`), and carries **none** of
v3's ready markers — no `bakta/version.json`, no `checkm2/checkm2.dmnd`, no
`gtdb/metadata/metadata.txt`.

So an interactive `cm2 <genomes>` with no `-d` would have seen all four
databases as absent and started refetching **62.5 GB**, including GTDB's
60.8 GB, into v2's directory. `/midifiler` has 3.0 T free, so it would have
succeeded — silently, slowly, and in the wrong place.

It never bit because every v3 verification run passed `-d` explicitly. That is
the shape of the problem: a default that is only ever exercised by people who
are not testing. The v2 lines are commented rather than deleted, since the
variable name is shared and a v2 run may still want them; `COMPAREM2_PROFILE`
is left alone because v3 never reads it. Backup at `~/.bashrc.bak-2026-09-03`.

**The defaults themselves are the right shape and the wrong place.** Both fall
back to `~/.comparem2/`, which is shared across runs and outside any checkout —
that shape was a fix, since the database default was once `./databases` and two
runs from different directories fetched up to 143 GB twice. But home here has
101 G free against ~108 GB of databases and environments, so the defaults would
just fit and be a bad idea; on a cluster with a quota they fail partway through
a 60.8 GB download. Which is the whole reason both variables exist.

---

## 2026-09-04

### `carve_scip.py` prints SCIP's status, gap and bounds for every solve
Instrumentation, not a fix. The 2026-09-02 seven-genome *S. aureus* run
(measured) had three genomes come back with 1,236–1,263 reactions against
1,609–1,636 for the other four — 22–24% short — at 613–619 s against 22–30 s,
and nothing said so. Reading the source afterwards explains why nothing could:

- `carveme/reconstruction/carving.py:180-184` sets `limits/time=600` **and**
  `limits/gap=0.001`, then calls `solve(allow_suboptimal=True)`. The pair is
  the design: stop at a 0.1% gap, or at 600 s if the gap has not closed. It
  applies to SCIP only — the Gurobi and CPLEX paths get no ceiling.
- `reframed/solvers/scip_solver.py:15,20` maps `timelimit` and `gaplimit` alike
  to `Status.SUBOPTIMAL`, and `solver.py:137` accepts SUBOPTIMAL when
  `allow_suboptimal` is set. So a model stopped by the clock is returned through
  the same path as one that converged, with no exception and exit 0, and the
  status CarveMe can see does not distinguish them.

The existing `SCIPSolver.solve` patch is the only place that still holds the
SCIP problem after a solve, so the report goes there. It prints and does not
act: **which of the two stopping criteria to move is not yet answerable.** If
the gap at cut-off is small then `limits/gap=0.001` is the wrong knob to be
strict about on this problem — the wrapper's docstring already argues that
"optimal" here describes solver tolerances rather than the network — and
relaxing it costs no packaging change. If the gap is large, the incumbent is
genuinely poor and the PyPI SCIP wheel (measured: 10 s and `optimal` on the
*E. faecium* instance where conda-forge gave 601 s and `timelimit`) is the
candidate, at the cost of a `pip:` entry in a conda environment. Nobody has the
gap number yet, which is the point of the line.

Raising the ceiling is already ruled out: N315 re-solved at 3,600 s still
returned `timelimit`, with 7 reactions *fewer* than the 600 s run (measured).
A commercial solver is not a candidate for a pipeline other people install.

Still undone, and separate: a truncated model reaches the report and
`biosynthesis` indistinguishable from a converged one. The status is not yet a
declared output, so nothing downstream can refuse or flag it.

### The CarveMe timeout is the instance, not the solver build — both candidates are dead
Measured 2026-09-04, numbers in STATUS.md. The entry above proposed two
branches, chosen by the gap at cut-off. The gap turned out to be 1.0–2.1%, and
**both branches are ruled out**:

- Relaxing `limits/gap` fails for the reason the small gap suggested it would
  work. At 2% the solver would stop *earlier*, on an incumbent just as sparse.
  The gap being small is not evidence that the answer is nearly right.
- The PyPI SCIP wheel fails outright: the same three genomes hit the same 600 s
  ceiling with the same ~1,245 reactions, PaPILO absent. The presolver fix was
  real on 116_2 and does not generalise, so **the slow instances are a property
  of the genome, not of the build.**

The number that reframes it: MRSA252's 1,251-reaction incumbent scores 920.4
where NCTC8325's *converged* model scores 907.1 with 1,629 reactions. CarveMe's
objective does not reward reaction count, so a third of the network can come or
go inside 1.5% of objective. Which model you get depends on the search path.
That is the formulation — bigM 1e3 against eps 1e-3, integrality feasible only
at `feastol` — and not something a solver swap or a longer clock addresses.

**So this stops being a fix to find and becomes a limitation to disclose**, and
the disclosure work that was filed as secondary is now the whole of it: the
solve status has to become a declared output, the report has to show it, and
`biosynthesis` must not read a truncated model as though it were converged.
Reversal is deliberate — the earlier entry named the wheel as the likely
answer and it is measured not to be.

One measurement would still change the severity, and has never been made:
whether the sparse models drop reactions the annotation supports. That column
is what convicted the shipped build on 116_2 (253 against 44) and is unknown
for these three. Small is not the same as wrong.

### The release after 3.0.0 is 3.1.0, not 3.0.1
Carl's call, 2026-09-04, having asked for 3.0.1 and been shown the objection.
`cm2 --demo` is a new user-facing flag, and the README, quick start and usage
pages are rewritten around it — a patch number would say "nothing new here"
about the one thing the release exists to ship. Nothing downstream is affected
either way: the recipe's `run_exports` pins at `max_pin="x"`, so 3.0.1 and
3.1.0 pin identically.

The other half of the release changed with it. **Pushing the tag is now the
whole release**: bioconda's autobump is on, and unlike the v2→v3 bump it is the
right tool for this one, because the published recipe is already the v3 shape
and a version-and-checksum bump is the entire change. The bot's #68821 was a
hazard only because it was generated from v2's recipe while the shape change
was in flight; it is closed. So no hand-written PR this time — see
[recipe/README.md](recipe/README.md), where the release steps now split at that
line.

What was tested first is in [STATUS.md](STATUS.md). A macOS check cannot run a
tool and never will, because `Tool.conda` renders the whole thirteen-tool
environment for any subset — so the laptop covers everything up to the first
job (DAG, extraction, wheel, entry points, both docs checks) and nothing after
it.

**Amended the same evening:** that was first written as an argument — the
tagged commit is two prose strings from the tree that ran 11 of 11, so its
tools "need not" be re-run. Carl asked why it had not simply been run, which
was the right question, and the answer is that ssh to thylakoid cost four
seconds: 11 of 11 at `v3.1.0` detached, identical seqkit md5 and identical
skani, mashtree and treecluster numbers. An argument that a run is unnecessary
is worth less than the run whenever the run is cheap, and here it was cheaper
than the paragraph defending it.

---

## 2026-09-07

### `--profile`, and the TUI submits too
The pipeline could not submit a job. Both execution paths were pinned to local
execution — `cli.py` built a Snakemake command with no `--executor`, and
`runner.py` passed `executor="local"` literally — while the docs claimed
`--cores 64` would submit. It starts 64 processes on the machine you typed it
on.

`--profile` is a passthrough. Cluster submission belongs to Snakemake and
already worked there; both executor plugins had been declared dependencies all
along, so SLURM, PBS, SGE and LSF arrive with the flag and no new code. v2
spelled the same thing `$COMPAREM2_PROFILE` and shipped fourteen profiles
in-tree — two of the four it advertised as cluster-specific were byte-identical
to the templates, placeholder account and all — so v3 ships none and documents
one.

The first proposal was to *refuse* `--profile` with `--tui`, on the grounds
that the API has no notion of a profile. Carl rejected it: watching a queue
from a frontend is exactly when a progress display earns its keep. The profile
branch therefore calls `snakemake.cli.parse_args()`/`args_to_api()` — Snakemake's
own CLI, in-process — because `config.yaml` is read as argparse *defaults*, and
hand-mapping that onto `execute_workflow(executor=..., executor_settings=...)`
would be re-implementing a parser and getting a subset right.

**A measurement retired the reason for one of the guards.** Withholding the
default `--cores 4` under `--profile` was justified in the code as preventing a
cluster run being capped at four jobs. Measured on GenomeDK: under `--cores 1`
against a profile's `jobs: 20`, all three test jobs still started at 2.2 s.
`--cores` governs local scheduling, not submission. The behaviour is kept for
the smaller true reason — a profile may set `cores:` itself and our default
would replace it — and the comment now says the measured thing.

### Downloads are `localrules`, because Snakemake decides where a rule runs
Carl's observation that running `--setup` on a frontend is obvious was correct,
and chasing it found the thing that is not: the four `download_*` rules are
*rules*, so under a profile Snakemake submitted them like everything else.
GenomeDK's compute nodes have no outbound network, so the 60.8 GB GTDB fetch
would have been sent to the one machine that cannot reach the internet. No
amount of user discipline fixes that.

Verified: given `localrules: fetch`, `fetch` ran on `fe-open-01` while a sibling
rule went to `cn-1050` in the same run.

### Two environments became six, because two stopped solving
**This reverses "Two conda environments, and adding a third needs a reason"**,
which stood from 2026-09-01. The reason turned out to be the strongest kind:
the thirteen-tool `main` environment stopped solving at all. Not on one machine
and not from new configuration — the identical spec built a working 6.0 GB
environment on thylakoid on 09-03 and, re-solved there on 09-07, failed after
6 min 46 s; on GenomeDK after 4 min 07 s. `perl-bioperl` could not be placed,
taking `mlst` and `panaroo` (through `prokka`) with it, while `mashtree` wanted
`perl >=5.32.1` and `perl-bio-samtools` was offered only as perl 5.26/5.22
builds.

Three things were ruled out by measurement before the split, and are recorded
so they are not re-tried: the `_python_rc` / python-3.14rc line is a red
herring — an earlier note blamed it and that was a misreading of the solver's
own tree; pinning `curl` and `tar`, the two specs with no floor, fails
identically; `channel_priority: strict` fails identically.

The lesson is about co-solving, not about perl. Thirteen tools in one
environment means thirteen sets of transitive constraints that must hold at the
same moment, so one ecosystem going bad upstream takes the other twelve down.
Every candidate group solves in under 30 s where the thirteen-way solve fails
after four minutes, so the split is by *ecosystem*: `basic`, `perl`,
`annotation`, `gtdbtk`, `carveme`, `checkm2`.

An environment per tool is still wrong — v2's 25 in another form — and the
floors are still mandatory for the same reason as before.

Two things fell out of it that were not the goal. A subset now builds only what
it needs: `--until seqkit skani` builds one 55 MB environment where it used to
build the whole thirteen-tool `main`. And all six together are 1.4 GB by `du`,
against 7.7 GB recorded for the old two — but conda hardlinks shared packages
and the two figures were measured differently on different machines, so that is
not a like-for-like comparison and is not claimed as one.

`envs/locks/` holds `conda list --explicit` from thylakoid's surviving
environments, 394 packages and 130. Nothing reads them. They were captured when
the split was still one of two options, and they stay as the record of a set
that ran — the lock installs on GenomeDK in 6.9 s where the floors-only solve
failed in 4 min 07 s, which is worth knowing if drift ever hits a group that
cannot be split further.

### The TUI reads the output directory before it shows anything
Opening `--tui` on a directory that had already been run in showed fourteen
rows of `pending`. The state dict was seeded `{t.name: PENDING for t in
CATALOGUE}` and nothing ever looked at the filesystem, so the interface whose
job is to say what still needs doing could not answer that question at all —
the only way to find out was to press `r` and watch Snakemake skip things.

The signal is the tools' **declared outputs**, which is the same thing
Snakemake's resumability is decided on, so what the table says on startup is
what a re-run would actually skip. Three places were already asking that
question in three different spellings — `cli.any_outputs_exist`,
`report.render_report`, and nothing at all in the TUI — so it became one
function, `tools.completion()`, counted per unit of work because the three
callers need three different answers from the same files:

| caller | question | reads |
| --- | --- | --- |
| TUI | which analyses are done | `units == complete` |
| `any_outputs_exist` | is there anything to report | `complete > 0` — one finished genome counts |
| report | does this section render | `started > 0` — partial runs stay readable |

`already run` is a separate state from `done`, not an alias: "done" is
something the user watched happen this session, and putting this session's name
on a file left by a run last week is the kind of small false claim that gets
believed. `part-finished` is its own state too, and the startup line says those
will be redone — missing one declared output is exactly what makes Snakemake
re-run a rule.

Two consequences fell out that were not the goal. A tool that is *not* selected
still reports results it has on disk, because the mark column already carries
the selection and `not selected` over a finished analysis reads as "there is
nothing there". And pressing `r` in a finished directory used to print
**"Nothing ran. No report written."** over a complete set of outputs: Snakemake
emits no job events for a rule it skips, so every row settled to `not run` and
the report was withheld. The TUI now calls `any_outputs_exist` for that
decision — the CLI's own answer since 09-02 — rather than counting the events
it happened to see, so the two paths cannot disagree about whether there is
anything to report.

### The TUI shows where the databases and environments come from
`$COMPAREM2_DATABASES` and `$COMPAREM2_CONDA_PREFIX` are exported once in a
shell profile and then never looked at again, and neither appeared anywhere in
the interface. The failure mode is on record above: three stacked
`COMPAREM2_DATABASES` exports in `.bashrc` had v3 pointed at v2's database
directory on 2026-09-03, which would have silently refetched 62.5 GB into the
wrong place. Neither variable produces an error when it is wrong — one costs a
re-download, the other a re-solve of every tool environment, because Snakemake
keys a deployed environment on the prefix's realpath.

So four lines above the tool table: output, databases, tool envs, execution,
each with **where the value came from** rather than just the value.
`run_settings()` lives in `cli.py`, next to the defaults that read those
variables. The case worth naming is the third one — a variable that is set *and*
overridden by a flag looks identical to a variable that was never set, so that
reads `given, overriding $COMPAREM2_DATABASES`. `execution` says `local` or the
profile, since "am I actually submitting to the queue" is the same class of
question.

### `--unlock` takes no assemblies
`pixi run comparem2 --unlock` exited on `no assemblies given — pass one or more
FASTA files`, which is a demand for input that clearing a lock never reads.
The flag was handled at the bottom of `main`, after the input requirement,
after canonicalisation and after `prepare` — so the one working invocation,
`comparem2 *.fna --unlock`, copied every genome into the workdir and re-rendered
the Snakefile before releasing anything. On a killed 60.8 GB download that is
the wrong order of operations twice over.

A lock belongs to an output directory. `--unlock` now returns early on
`--output` alone, reusing the Snakefile the dead run already left in
`<output>/.comparem2/` — if there is none, no run ever started there, so there
is no lock, and it says that instead of handing back a Snakemake traceback.
Assemblies are still accepted and still ignored: adding `--unlock` to the
command that just died is how anyone reaches for it, and unlike `--setup` and
`--demo` there is no risk of the command looking as though it analysed them.

### The TUI animates while it runs
"When you start the run there is no way to see if the screen is frozen" —
Carl, and correct: between pressing `r` and the first `job_started` event
nothing on screen changed at all. That gap is the *longest* one in a run,
because a first run solves six conda environments before Snakemake emits a
single job event, and the interface deliberately quietens Snakemake's own
"Creating conda environment" output because it scribbles over the display.

One line above the progress bar, at 10 fps: a spinner frame, the tools that are
running, and the elapsed clock. Two decisions in it worth keeping:

- **Driven by a `set_interval` timer on the UI thread, not by the worker.** That
  is what makes it evidence rather than decoration — if the interface is
  genuinely blocked, the spinner freezes with it. A spinner animated from the
  Snakemake thread would keep turning through exactly the failure it is there
  to detect.
- **When nothing is running the line says which nothing it is.** `starting up —
  the DAG, and tool environments on a first run` before the first job, `no job
  running — waiting on Snakemake` after it, `collecting outputs and writing the
  report` once the event stream has ended. Rendering the report reads every
  output and takes seconds on a real run, so without the third the line would
  have been claiming a conda solve at the moment a user is most likely reading
  it.

The progress bar goes indeterminate — it pulses — from `r` until the first
`progress` event carries a total, and reverts to a drawable total when the run
ends. An indeterminate bar animates for as long as it has no total, so leaving
one going after the run would be the same lie in the other direction. A run
that reported real numbers keeps them: a failure at 1 of 4 stays at 1 of 4
rather than being reset.

At the end the line is replaced by `not running — the last run took 4m 12s`. A
stopped spinner and a hung interface look identical, so the animation is
removed rather than frozen mid-frame.

Six tests, and the two that matter are about the honesty rather than the
motion: that the animation is torn down on every exit path including one that
raises, and that a spinner frame is never also a status glyph — `◐` already
means `part-finished` in the column two lines above.

### The TUI opens with nothing selected
"I don't think that all tools should be enabled as default. Let the user decide
what to run manually" — Carl. It had seeded the selection with all fourteen
tools whenever `--until` was absent, which made `r` a 60.8 GB download for
anyone who pressed it before reading the second line, and made the interface a
confirmation step for a decision already taken rather than the place the
decision gets made. `a` still selects everything in one keypress, and `--until`
still seeds, so `--tui --until mashtree treecluster` opens on exactly those.

The change is one line; what it cost is the second one. `r` on an empty
selection had been a silent no-op, which was harmless when empty was a state
you had to press `n` to reach and is the worst available answer now that it is
the state the interface opens in — the key that runs things appearing to do
nothing at all. It now says what is missing and which key fixes it, and the log
says so on startup too.

The CLI default is untouched: no `--until` still means all fourteen. A command
naming no tools is unambiguous about wanting the lot, and there is no table in
front of the user to choose from.

### The TUI can unlock the directory it opens on
`--unlock` existed but only as a second command: quit the interface, remember
which `--output` the dead run used, retype it. The lock is also the one
condition that makes everything else the table says unreachable, and Snakemake
only reports it several seconds into a run that has already announced it is
starting up.

So the interface reads `<output>/.snakemake/locks/` on opening, says so if
anything is there, refuses `r` while it is, and `u` clears it. `cli.unlock()`
is shared with the flag — it returns the problem as text rather than raising
`SystemExit`, which is what the TUI can use, and captures Snakemake's output
because anything written to stderr scribbles over a Textual display.

**It asks first, and the dialog is about the one thing that cannot be known.**
A lock file holds a list of paths and no process id, so neither the user nor
this code can distinguish a killed run's lock from a live run's — and clearing
a live one puts two Snakemake processes on the same outputs. The dialog says
that in those words rather than asking "are you sure". Two further honesty
rules in the same feature: `u` during a run refuses, because that lock is this
run's, and after `snakemake --unlock` returns 0 the directory is re-read rather
than declared clear, since the exit code is not the same statement.

Detection is presence of `*.lock`, not Snakemake's own `Persistence.locked`,
which asks whether the locked paths intersect *this* DAG's files and therefore
needs a built DAG — unavailable before the run starts, which is exactly when
the question is being asked. Every run in one output directory is the same
workflow over the same outputs, so presence is the right answer here.

Verified against a real `snakemake --unlock` and a real generated Snakefile, on
a lock written by hand in Snakemake's format: `r` refused, `u` opened the
dialog, `n` left the lock, `y` removed it, and `--unlock` did the same from the
command line. **The lock was not one a killed Snakemake left behind** — see
[STATUS.md](STATUS.md).

## 2026-09-07 — the interface is legible on eight colours, and quitting says what it costs

### The selection was invisible over SSH, and a colour could not fix it
Reported from a real session on GenomeDK: with the command palette open, no row
looked selected. Not a rendering accident — arithmetic.

tmux ships `default-terminal screen`, an eight-colour TERM, so Rich renders
through its `standard` colour system and every RGB colour in the theme is
downgraded to one of eight. Textual's *blurred* cursor is `$primary` at 30%
alpha: `#0178D44C` blended over the surface is `#153854`, which downgrades to
ANSI 8, against a surface that downgrades to ANSI 0 — two near-blacks — and
`block-cursor-blurred-text-style` is `none`, so nothing else distinguishes it.
The palette is where it showed first because its list is `can_focus=False` and
is therefore *always* drawn blurred. Every built-in theme has this, including
the two ANSI ones.

**The fix is an attribute, not a colour: `text-style: reverse`.** A colour
cannot be chosen safely here — `ansi-dark` and `ansi-light` set `surface` to
`ansi_default`, which is whatever the user's terminal background happens to be,
so nothing can be guaranteed distinct from it. `reverse` is SGR 7: it inverts
whatever the row already is, in every colour system and every theme. Verified
at the byte level — a `standard`-system console emits `\x1b[7;36;40m`, reverse
plus cyan on black — and by the resolved styles in the real app, where the
palette's highlight comes out opaque `#1E1E1E`/`#0178D4`, ANSI 0 against ANSI
6, with `reverse` set. Focus is carried by `bold` on top, for the same reason a
second colour would not do.

Measured candidates before settling on this: solid `$primary` survives the
downgrade in `textual-dark` (6 vs 0), `textual-light` (8 vs 15), `nord` (7 vs 8)
and `gruvbox` (7 vs 8), but darkened variants collide with the surface in nord
and gruvbox, and no colour at all works against `ansi_default`.

### `q` asks, and says what happens to the jobs
Quitting mid-run was silent about the only thing that mattered. What it
actually did was measured with a probe of this module's shape (Textual 8.2.8):
`App.run()` returns in 1.52 s, the worker's next `call_from_thread` raises
`App is not running` about a second later — so Snakemake stops being driven
almost at once — and **the child process survived its parent** and finished its
work twenty seconds on. So: nothing downstream starts, no report is written,
the lock stays, and the jobs keep going.

The dialog now says which of two situations the user is in, because the answers
differ: with a profile the jobs are in a queue that does not care that the
frontend is gone, and without one they are child processes of it. `s` quits and
stops them.

**Cancellation cannot go through Snakemake, and the reason is structural.** Its
scheduler reaches `executor.cancel()` from one place — a `KeyboardInterrupt`
inside its own loop — and installs the SIGTERM handler that would get it there
inside a `try/except ValueError` that silently skips when the scheduler is not
on the main thread (`job_scheduler.py:170-175`). `runner.run()` puts Snakemake
on a worker thread, so that handler is never installed and there is nothing to
signal. Reaching for the executor object is no better: the profile branch goes
through `args_to_api()`, which returns a bool.

So `cancel.py` does each half directly, and they are not symmetric:

- **A queue** is cancelled with `scancel --name <run_uuid>`. The SLURM executor
  plugin submits every job of a run under the run UUID as its job name *in
  order to* make `--name`-based cancellation possible — its own comment says so
  — and announces it as `SLURM run ID: <uuid>`, which `_Capture` now reads. One
  call covers jobs submitted but not yet started, which is the case that
  matters most.
- **This machine** needs the process tree signalled by hand, because
  Snakemake's local executor `cancel()` is `self.pool.shutdown()`
  (`executors/local.py:260`) — it stops *scheduling* and waits for what is
  running. It does not kill anything.

Both run under a profile, not one or the other: the analyses are queue jobs,
but the four `download_*` rules are `localrules` and run wherever Snakemake is,
so a 60.8 GB GTDB fetch is a child process rather than a job.

Two smaller decisions inside that. The outcome is printed by `departure()`
*after* the app has closed rather than inside it — `scancel` is allowed a
minute by the plugin's own code and the SIGTERM grace is three seconds, neither
of which belongs on a screen the user has just asked to leave, and text in a
restored terminal can be scrolled back to. And the decision is recorded on the
app (`left_mid_run`, `stop_requested`) at the moment it is made rather than
read back afterwards, because `self.running` is cleared by the worker thread
that is still coming down as the app exits — reading it after `run()` returns
is a race.

`action_quit` is overridden rather than binding `q` to a new action, so that
everything which quits goes through the question: the key, the command
palette's Quit entry, and ctrl+c — which in Textual 8 does not quit but points
at whichever key runs the `quit` action.

**What is not verified:** `scancel` has never been run from this code. The id
capture is tested against a synthetic log record, and the local half against a
real process tree, but no queue has been cancelled — see
[STATUS.md](STATUS.md).

### The process walk reads `ps`, not `pgrep`, because a zombie is not a job to stop
The test above passed on macOS and **failed on all three CI Pythons** —
`1 failed, 247 passed` on Linux against 250 passed on the laptop, the first red
CI on this branch. The log alone identifies the cause: the pid it complains
about survived SIGTERM *and* SIGKILL, which only an already-dead process can.

A process that has exited holds its place in the process table until its
parent reaps it, and in that test the parent is asleep for 30 s and never does.
`pgrep -P` lists such a zombie on Linux and does not on macOS — that difference
is the whole of the platform split, and it was never about the signalling.

So the walk now takes one `ps -A -o pid=,ppid=,stat=` snapshot and drops
anything in state `Z`, rather than one `pgrep -P` per node. Three reasons in
that order: **`ps` reports the state and `pgrep` cannot**, so the check is only
possible this way without a psutil dependency; one snapshot cannot shift
underneath the walk where a call per node can; and it is one subprocess instead
of one per node. Zombies are still walked *through* in case a table lags,
though a dying process's children are reparented at once.

This was a real defect and not only a red test: `stop_local()` re-scans after
the grace period and SIGKILLs what is left, so on Linux **every** cancelled
local run would have reported the processes its SIGTERM had already stopped as
having "needed SIGKILL" — the one line the user sees after the interface
closes, wrong about the only thing it says.

The new test asserts the zombie is gone from `descendants()` *and* that `ps`
still lists it as `Z`, so it is the unreaped case being checked rather than a
table that moved on. Verified to bite on macOS too, by running it against a
copy of the module with the state check removed: `[7034]` where the fixed one
returns `[]`.

### The release after 3.1.0 is 3.2.0, not 3.1.1
Same question as 2026-09-04, same answer, and for the same reason: `--profile`
is a new user-facing flag and a patch number would say "nothing new here" about
the thing the release exists to ship. The rest of the diff argues it harder than
3.1.0's did — the deployment shape changed from two environments to six, the
TUI grew a run picker, an unlock, a quit dialog and `cancel.py`, and `cli.py`,
`snakefile.py` and `tools.py` all changed. Nothing downstream is affected either
way: the recipe's `run_exports` pins at `max_pin="x"`.

**Why it goes out the same evening rather than after 3.1.0 lands.** Bioconda
holds an autobump PR for three days from *its own creation* and then merges it
(the rule is in [recipe/README.md](../recipe/README.md), with the evidence).
v3.1.0's PR was opened 2026-09-04T20:15:57Z, so it becomes eligible at
20:15:57Z on 09-07, and the bot pushes a newer tag onto that same PR rather
than opening a new one. A tag pushed this evening therefore ships tonight;
waiting for 3.1.0 to merge first starts a fresh three days and lands 3.2.0
around 09-11.

That is a timing convenience. The reason it is worth having is that **3.1.0 is
a version that cannot deploy its tools** — it renders the two-environment
`main`, which stopped solving upstream on 09-07 — so the channel currently has
nothing that works past the first job, and 3.2.0 is the fix.

## 2026-09-07 — the download rules get rows, not a special case

### A database is a row, keyed by its rule name
The four `download_*` rules were rules Snakemake reported on and rows the TUI
did not have, and the failure was silent by construction: `mark()` looked up
`download_gtdb` in a `self.state` keyed by the fourteen tools, missed both its
lookups, and returned. Three readers of that dict were wrong at the same
moment — the table, the activity line (`no job running — waiting on Snakemake`
through a 60.8 GB fetch), and `action_quit`'s count, which produced **"no job
has started yet"** in the dialog whose entire job is to stop that sentence
being read as *nothing to lose*.

**Rows rather than a message.** Special-casing the wording would have fixed one
of the three and left the other two, and a fourth reader added later would have
been wrong again. The table already is the answer to "what is this run made
of"; a download was simply missing from it.

**Keyed by rule name, and the key is `Database.rule` in `tools.py`.** Not
`db.name`: `checkm2` names both a tool and a database, so the two would collide
on one key and the display text no longer identifies a row. Putting the string
on the spec rather than in `snakefile.py` is the load-bearing half — it is what
`runner.Event.rule` carries back, so it is not only the generator's business,
and two definitions drifting apart would be invisible from both sides. The
Snakefile would still run; the interface would just stop finding the row again.

That change made `_row_key()` wrong. It read the *Tool column's text* and used
it as identity, which held only while every row was a tool. It now reads the
row's own key.

### `space` on a database does nothing, deliberately
Nothing chooses to download GTDB — GTDB-Tk chooses it by needing it — so the
row carries the dependency mark `▨` and no checkbox. The guard is not cosmetic:
without it the name falls into `self.selected` and the next `closure()` raises
`KeyError: unknown tool: download_gtdb` inside a Textual worker. Confirmed by
removing the guard and watching the test fail that way.

### What a real terminal found that the tests had not
Driven under tmux against a synthetic event stream, which is the only kind
available on macOS. Two defects were visible in the pane and in neither the
unit suite nor the review that preceded it:

- an unneeded database read `to download`, a promise nothing in the DAG keeps,
  where the tool rows say `not selected` from the same position;
- `settle()` re-labelled all four databases at the end of a run, flipping an
  unneeded one back from `not needed` — undoing, one second later, the thing
  `sync_table` had been careful about.

Both now have tests. The general point is the one worth keeping: this interface
is where a wrong claim is *read*, and the unit suite checks the values behind
the claims rather than the sentence the user ends up looking at. A pane capture
is cheap and should be part of changing it.

### The cost line was fixed once already, on the other path
`cli.py` filters the download total by each database's `ready_path`, with a
comment recording the bug — "how `databases: 143.2 GB` came to be printed
before a run that downloaded nothing at all". The TUI's cost line never got
that filter and still totalled every database the selection needed. Carried
across, with the distinction the CLI does not have to make: `no databases`
means this selection needs none, and `none — all present` means it needs them
and they are here. Collapsing those two into one string would be the same
class of wrong claim as the rest of this entry.

`refresh_cost()` is now also called from `settle()`. It hung off `sync_table()`,
which only the selection keys reach, so the figure sat at 60.8 GB after the
very session that downloaded it.

---

## 2026-09-08

### A cluster profile is picked up from `$SNAKEMAKE_PROFILE`, and there is no `$COMPAREM2_PROFILE`
The question was how to make v3 pick up a profile from `~/.config/snakemake`
automatically, and whether that wants a `$COMPAREM2_PROFILE` like v2's. It
wants neither a new variable nor a search: **Snakemake already defines both the
default location and the variable**, and v3 was obeying one of them by accident.

`~/.config/snakemake/<name>/` is Snakemake's own default because
`appdirs.AppDirs("snakemake", "snakemake")` is what its profile lookup uses —
`get_profile_dir()` searches the cwd, that directory, and the system one, which
is why a bare `--profile slurm` already worked. And its `--profile` is declared
`env_var="SNAKEMAKE_PROFILE"` on a parser that subclasses
`configargparse.ArgumentParser`. Verified by running it, not only by reading it:
with `SNAKEMAKE_PROFILE` exported, `parse_args([])` comes back with
`executor='slurm'` and `cores=32` out of the profile's `config.yaml`
(snakemake 9.26.1; source read at the pinned 9.16.3 is identical).

**So the variable was half-honoured, in the worst available way.** The CLI path
shells out to Snakemake, which read the variable itself — so an exported
profile *did* submit the run, while `run_settings()` reported
`execution: local`, and a `--cores 4` nobody typed went out over the profile's
own `cores:` because that gate tested `args.profile` rather than the effective
profile. The TUI path uses Snakemake's API, which has no notion of a profile,
so the same variable submitted nothing at all. One exported variable, two
behaviours, and the header wrong in one of them.

The fix is to read it in `resolve_profile()`, the single place both paths get
their value from. A second name would have needed a precedence rule and bought
nothing; the honest version of "like v2" is to follow the upstream variable.

**`none` is the escape, and it is why every Snakemake we launch now names its
profile.** Snakemake spells "no profile at all" as `--profile none`, which
`resolve_profile()` turns into None. But *omitting* `--profile` on the
subprocess is not a local run — it is whatever the environment says. So
`profile_flag()` always emits one, `none` included, and `--setup` and
`--unlock` pin it to `none` outright: both are login-node bookkeeping, and a
profile would have changed the defaults they run under. Verified that this
costs nothing in the local case — with no variable set, `--profile none` and
passing nothing parse identically (`profile`, `executor`, `cores`, `jobs` all
None).

Nothing would have been submitted by those two either way:
`--conda-create-envs-only` reaches `dag_api.conda_create_envs()` and `--unlock`
reaches `dag_api.unlock()` in the same `elif` chain that ends at
`execute_workflow()`.

**What was rejected: scanning `~/.config/snakemake` and using what is there.**
A directory existing is not a decision to submit, and with `slurm` and
`slurm-gpu` side by side there is no right answer. Discovery is not worth a
surprise of that size.

**Unverified on a cluster.** 267 unit tests cover the resolution, the
attribution and every command line built; the GenomeDK submission of 2026-09-07
was through `--profile`, and no run has yet been started from the variable.

### A run Snakemake refused to start was reported as a run with nothing to do
Found by asking what `--profile path/to` does. The answer is three answers —
a directory with `config.yaml` submits, a directory without one and a path that
does not exist both hand off to Snakemake's own profile search, which fails
naming every directory it looked in — and the third of those is where the
defect was.

**Snakemake's CLI refuses a command line by calling `exit()`.** That raises
`SystemExit`, which is not an `Exception`, so `runner.run()`'s handler never
saw it and `threading` discarded it without a word. Measured:
`list(run(..., profile='empty'))` returned `[]` — no `done`, no `error`, no
job events, nothing.

The CLI path is unaffected: Snakemake is a subprocess there, the message goes
to stderr and the exit code is 1. The TUI path read that empty stream as
success. In a fresh output directory it recovered by accident and said
`Nothing ran`, without saying why. **In a directory holding earlier results it
said "every selected tool's output was already up to date" and wrote a
report** — about a run that had never started. `have` is satisfied by outputs
on disk and cannot distinguish the two, and neither can the table: "no job
events" means either *Snakemake skipped everything* or *Snakemake never got as
far as a job*.

Two changes, because the event alone was not enough. `runner.run()` catches
`SystemExit` separately and ahead of `Exception`, naming `--profile` as the
only part of that argv the user supplied — Snakemake's own message names the
directories it searched, but it goes to stderr, which is not where a TUI user
is looking. And the TUI keeps `run_error`, so the up-to-date sentence is
withheld and replaced by "The run did not start. The report below describes
what was already on disk."

Verified against real Snakemake, 9.26.1: the two failing profiles now yield
one `error` event each, and a valid profile still yields
`started, job_started, done`.

**What was not done: pre-validating the profile in `cli.py`.** Checking for a
`config.yaml` ourselves would duplicate a search that has already changed
between the pinned 9.16.3 ("no config.yaml found") and 9.26.1 ("no
profile.yaml (or config.yaml) found") and accepts `config.v<major>+.yaml`
patterns besides. `resolve_profile()`'s docstring already says to let
Snakemake's search produce that error; the bug was never the message, it was
that one execution path threw the message away.

### The variable was verified on GenomeDK the same day, and it submits
`SNAKEMAKE_PROFILE=slurm`, no flag, `comparem2 --demo`: 11 of 11 steps, 10 jobs
on `cn-1060` and `cn-1103`. The numbers are in [STATUS.md](STATUS.md).

Two things the local tests could not have shown. The bare-name form is what a
cluster actually uses — `~/.config/snakemake/slurm` was already sitting on
GenomeDK, written from the installation docs — and that path is the one
`resolve_profile()` deliberately does *not* resolve, so it had never been run
end to end. And the remote Snakemake is 9.16.3, the pinned version, where the
`env_var=` declaration had only been read rather than executed; the laptop's
venv is 9.26.1.

`--profile none` and `--setup` were checked in the same session with the
variable still exported: both stayed on the frontend and `sacct` recorded
nothing for either.

### The release is 3.3.0, and it rides the PR that 3.2.2 is sitting in
Same question as 2026-09-04 and 09-07, same answer: `$SNAKEMAKE_PROFILE` is a
new user-facing way to decide where a run executes, `--help` and `docs/`
changed with it, and a patch number would say "nothing new here" about the
thing the release exists to ship. The TUI's false-success fix on its own would
have been a patch.

**Pushing it today is free, and waiting is not.** Bioconda
[PR #68904](https://github.com/bioconda/bioconda-recipes/pull/68904) — "Update
comparem2 to 3.2.2" — has been open since 2026-09-07T21:25:46Z, so mergify's
`created-at<3 days ago` makes it eligible at 2026-09-10T21:25:46Z. The bot
pushes a newer tag onto that same `bump/comparem2` branch and rewrites the
title, so 3.3.0 inherits that clock and publishes at the same moment 3.2.2
would have. Tagging after 09-10 21:25Z instead would publish 3.2.2 and start a
fresh three days for the next number.

So **3.2.2 will never be published**, overwritten exactly as 3.1.0 and 3.2.0
were, and the channel goes 3.2.1 -> 3.3.0. Nothing is lost: 3.2.2's content is
in 3.3.0, and `run_exports` pins at `max_pin="x"` either way.

No recipe change: the diff added no dependency, no build-script change and no
test-section change, which are the only three things autobump cannot do.

### The docs ship a real report, and it keeps the section that contradicts itself
Asked for: a complete HTML report of an interesting genome set, in `docs/`, to
show new users what the product is. The set chosen is eight complete
*Streptococcus mitis* group genomes — six pneumococci across serotypes and both
pandemic MDR lineages, plus *S. pseudopneumoniae* IS7493 and *S. mitis* B6 — and
it is on the *Streptococcus mitis* group because that is where the 95% ANI
species boundary is genuinely contested, so three of the fourteen sections have
something to disagree about rather than merely reporting one species eight times.

**Including D39 *and* R6 was the load-bearing choice, and it is what caught the
defect.** R6 is D39's unencapsulated laboratory derivative; the run puts them at
100.00% ANI, 65 core SNPs, the same ST595 and branch lengths of 1.7e-5 and
4.2e-5 from their common ancestor. Twelve sections agree they are one strain. The biosynthesis panel calls **18 of 32
compounds *de novo* for D39 and 0 for R6**, flipping 20 of the 32 one way. That
is not a subtle disagreement and a pneumococcal reader would see it immediately.

**The set was chosen partly on a heuristic that then failed.** The reasoning was
that ~2,000-protein genomes sit below the ~3,200 where the *S. aureus* run of
2026-09-04 started hitting CarveMe's 600 s MILP ceiling. Measured here: **3 of 8
hit the ceiling anyway**, at gaps of 2.3–4.0% — *worse* than that run's 1.0–2.1%.
Proteome size does not predict it. Do not re-derive the heuristic; it is retired.

**And it is not a time limit away — measured, 18x.** `Spn_D39` re-solved at
`limits/time=10800` ran the full 3 h, returned `timelimit` at a 2.01% gap, and
came back with **1,135 reactions against 1,134** — one more, for eighteen times
the budget, still 444 short of R6's 1,579. `Smitis_B6` gained five. The sparse
model is therefore not a truncated version of the dense one; it is where the
search lands and stays.

**Nor is it about convergence.** `Spn_P1031` stopped on CarveMe's own gap
criterion (7.6e-4, under `limits/gap=0.001`), re-solved to a certified optimum at
the same objective 790, and *still* answers 18 de novo against 0 for four other
converged models. `Spn_R6` reproduces to the same objective 813.6 in 15.2 s, so
the problem is deterministic, not noisy. Two certified-optimal models, opposite
panel verdicts: this is the degeneracy STATUS.md already records for the
*S. aureus* set, now shown to reach the **verdicts** and not only the reaction
counts. That is a stronger statement than the one STATUS.md flagged as unmeasured
— the truncated model does not merely drop reactions, it *gains* de novo calls.

**Three options were considered for the showcase.** Omitting the two metabolism
sections was rejected: they are two of the three things `docs/index.md`
advertises, and a showcase that quietly drops the inconvenient section is worse
than one that explains it. Choosing a set without the near-identical pair was
rejected for the same reason and worse — it would have hidden the defect rather
than fixed it, and the pair is what makes any of this checkable. Fixing the
disclosure first (threading SCIP's status into the carveme and biosynthesis
sections) is the right change and is *not* done here, because `report.py` would
have to read a rule's log, which is not a declared output — that is a
`DESIGN.md` question, not a docs task.

So the report ships whole, and `docs/07 an example report.md` states the
contradiction with its numbers under a heading that says so. The page uses it to
teach the habit the repo already runs on: **put a known duplicate or
near-duplicate in your set and see which sections agree.** That is the standing
cross-check, handed to the user.

### GTDB-Tk's ANI-against-own-radius colouring earns itself on a three-species set
First time the section has rendered on genomes that disagree below genus. The
shared lineage collapses to `Bacteria › Bacillota › Bacilli › Lactobacillales ›
Streptococcaceae › Streptococcus` and one Species column carries
*S. pneumoniae* (6), *S. pseudopneumoniae* and *S. mitis_AR* — GTDB's split of
*S. mitis*, at 100.0% ANI because B6 is that cluster's own reference. All eight
green against a 95.0 radius at 97.53–100.0.

The point is what skani says about the same genomes: *S. pseudopneumoniae* sits
at **93.98–94.51%** ANI to the pneumococci, i.e. below the conventional 95%, while
GTDB-Tk still assigns it a species — because it is 97.53% to *its own* closest
reference. A report that coloured against a global 95% would have shown a
contradiction that is not there.

### The "0 de novo" models cannot take up nitrogen, and that was diagnosable without a biological assumption
Follow-up to the entry above, same day. The showcase left one thing open: which
side of the D39/R6 biosynthesis split was wrong. Answering it looked like it
needed a judgement about pneumococcal physiology, which is exactly the kind of
call that should not be guessed. It did not.

**The first hypothesis was wrong, and is kept because it was.** 2-oxoglutarate
looked like the hinge: no oxidative TCA cycle in a lactic acid bacterium means
no route from glucose, no glutamate, and no transaminated amino acid — one
missing link, twenty zeros. Measured, `akg` and `glu__L` are indeed unreachable
from M9 in **all eight** models. But that is what the two models *agree* on, so
it cannot be what separates them. A hypothesis that explains both sides of a
disagreement explains neither.

**What separates them is upstream of every enzyme:** four of the eight models
are missing a link in the three-step ammonium uptake chain, and M9's only
nitrogen source is ammonium. The partition against the panel is exact — the four
with `EX_nh4_e`, `NH4tex` and `NH4tpp` answer 17–18 de novo, the four without
answer 0. All eight carry `GLUDy`, `ASPTA` and `ALATA_L` with identical bounds.

So the zeros are defects, the 17–18 are the defensible numbers, and the working
route is gene-associated rather than gap-filled (`R_GLUDy` ← `G_AJOIJO_01205`,
with glutamate and 2-oxoglutarate cycling catalytically, which is why aspartate
is producible while glutamate is not).

**The generalisation, and the change it produced.** A draft metabolic model has
to be checked for whether it can take up the medium's carbon and nitrogen
sources *before* any phenotype is read off it. `biosynthesis.py` already
computed the ingredients — the media table's `present` column counts how many of
a medium's compounds the model has an exchange for — but it is a **count**, and
that is why this hid: R6 and D39 both read 17 of 20 for M9, differing only in
which three (`na1 nh4 ni2` against `mobd na1 ni2`), and 17 of 20 looks fine.

Now `SOURCES` names M9's one carbon and one nitrogen source,
`unreachable_sources()` probes each, the media TSV carries `missing` and
`unreachable` columns, and `_starved_note()` renders the sentence **directly
beneath the de novo counts** rather than as a footnote under the media table —
the qualification belongs next to the number a reader would quote.

**`unreachable` is a flux probe, not set membership on `probe.exchanges`, and
that is the load-bearing part.** The obvious implementation is the cheap one:
is the source compound in the exchange set? It would have cleared
`Spn_ATCC700669`, which reads the *highest* `present` count of the eight
(18 of 20), carries `EX_nh4_e` and `NH4tex`, and has no
periplasm-to-cytoplasm `NH4tpp` — so ammonium reaches the periplasm and stops.
It was also the model that reached a certified optimum with the most reactions
in the set. Three of the four broken models would have been caught by the cheap
check and the fourth, the most deceptive one, would not. A unit test pins the
behaviour with a stub probe rather than the implementation's text.

Only the M9 family gets the claim. LB carries nitrogen in every amino acid, so
no single compound is its source and a missing `nh4` there is not a defect;
asserting otherwise would have produced a false alarm on every rich medium.

The showcase report was re-rendered over the fix, so the shipped artefact
diagnoses its own limitation instead of relying on the docs page to do it. The
diagnostic scripts are in `upstream/` so the next session does not re-derive
them.

## 2026-09-09 — the logo goes in, and the theme's avatar slot has to be undone

The mark is three rows of contigs — genomes of differing length and
fragmentation — in the report's own palette (`#2b6cb0` accent, `#7fb3e8` tint).
`docs/assets/logo/make_logo.py` renders it: `comparem2-icon{,-dark,-badge}` and
`comparem2-logo{,-dark}`, each as SVG and PNG, plus the three concepts that
lost (synteny, dot plot, pangenome) which the script still draws.

**The rendered files are committed, not generated at build time.** The script
needs `cairosvg`, `fontTools` and Inter SemiBold, and `FONT` points at
`/tmp/inter/extras/otf/Inter-SemiBold.otf` — a path that will not survive a
reboot. Read the Docs installs `docs/requirements.txt`, which is mkdocs and
markdown-include and should stay that small. So the SVG/PNG are the artefact;
the script is the record of how they were made, and re-running it means
re-fetching Inter first.

**`docs/assets/extra.css` is load-bearing, not cosmetic.** The built-in
`readthedocs` theme styles its logo slot for a square avatar — theme.css pins
`.wy-side-nav-search img` to `45px` square with `border-radius:100%` on a
`#2980b9` backdrop. The wordmark is 331.7×56, a 5.9:1 lockup in near-black ink.
Dropped in unstyled it is squashed into a circle; on the blue header the `M2`
in `#7fb3e8` sits at about 2:1 contrast. Hence: un-crop the image, and make
that panel white so dark ink has something to sit on. Deleting the file does
not return the sidebar to the theme default — it returns it to a cropped
wordmark.

**The favicon is `docs/img/favicon.ico` because that is the only hook left.**
`site_favicon` was removed from mkdocs' config schema (it is absent from
`config/defaults.py` in 1.6, so `--strict` would reject it), but both built-in
themes still emit `<link rel="shortcut icon" href="img/favicon.ico">` as the
fallback, and a file under `docs/` overrides the theme's copy. Verified against
the build, not assumed: `site/img/favicon.ico` is byte-identical to ours. The
ICO carries 16–256 px from the badge variant — the blue-square one, because at
16 px a transparent mark on browser chrome is three faint bars and the badge is
still recognisably the mark.

**The homepage leads with the wordmark instead of `# CompareM2`,** which is why
`nav` now says `Home: "index.md"` — the label used to come from that heading.
Two copies of the same lockup on one screen (sidebar and hero) was the
alternative and it read worse.

**The README uses `<picture>` with `prefers-color-scheme`** and relative paths.
Both were checked rather than assumed: GitHub's `POST /markdown` keeps
`<picture>`/`<source>` through sanitisation and wraps them in
`themed-picture`, so the dark variant does get used. Relative paths are right
because nothing renders this README off GitHub — `readme = "README.md"` in
`pyproject.toml` feeds a PyPI long description that is never published, since
the bioconda recipe builds from a GitHub tag tarball.

`exclude_docs` now keeps `generate.py`, the logo script and the 315 kB concept
sheet out of the built site. They are inputs to the documentation, not pages of
it.

**The report gets the mark too, and it is drawn rather than embedded.** The
heading carries it as inline SVG whose rects are filled from `var(--accent)`
and `var(--tint)` — a new custom property, `#7fb3e8` light and `#3f80c4` dark,
which is what `make_logo.py` already used for the two icon variants. Painting
from properties is the whole point: an `<img>` or a `background-image` cannot
see them, so the mark would sit in light-mode blue on a `#161616` page.
Measured on the two schemes: accent 5.42:1 on white and 8.20:1 on `#161616`,
tint 2.21:1 and 4.39:1. The tint is the quiet half of a decorative mark next to
a text heading, not information, so the low light-mode figure is the design and
not a defect.

`h1 .mark` has to set `display:inline-block`. Every other SVG in the report is
a full-width figure, so the sheet sets `svg { display:block }`, and the mark
first rendered on its own line above the title — 29.4 px in the right place,
one line too high. Cheapest thing to get wrong twice.

**The favicon is a `data:` URI holding the badge variant with literal
colours**, which cost one narrowing of `test_report_is_self_contained`: it
asserted `"<link" not in body`, and the rule it means is *nothing the browser
fetches*, so it now allows a `<link>` whose href is a data URI and fails on any
other. Literal colours because a data URI is a separate document and cannot see
the page's properties — the one place the mark cannot follow the reader's
scheme. The badge, not the plain mark, because at 16 px a transparent mark on
browser chrome is three faint bars of unspecified colour; blown up 10x, the
badge still reads. Safari may ignore an SVG favicon entirely and show its own
default; that is untested here.

The geometry is duplicated between `report.py` and `make_logo.py` rather than
shared. `docs/` is not in the package — `plasmids.zip` is the only non-Python
file that ships — so importing or reading the artwork would either break that
or add package data for five rectangles.

`docs/assets/example-report.html` was **patched, not re-rendered**: the run it
came from is on GenomeDK. The substitution is provably what the current
renderer emits, because the example's inlined `<style>` was byte-identical to
`report.py`'s `CSS` constant beforehand — so replacing that block, adding the
favicon `<link>` and putting the mark in the one `<h1>` reproduces today's
output for that run exactly, and the diff is five hunks all inside the head.
156,180 → 158,052 bytes. If a future change to `CSS` lands while the example
still needs updating, the same three substitutions are the recipe; a real
re-render needs the cluster.

### The prose drops the em dash, because the tells were mechanical and the content was not
Carl pointed at
[WP:AISIGNS](https://en.wikipedia.org/wiki/Wikipedia:Signs_of_AI_writing) and
asked for documentation that does not read as machine-written. Measured first:
309 em dashes across README and `docs/`, 17.4 per 1,000 words, against the 1–3
that ordinary technical prose runs. Also 52 rhetorical `rather than`
antitheses and 36 `**Bold lead-in.** Explanation` paragraphs. Now 28 and 1.5.

What the essay actually weights most was already absent, and that is the part
worth recording: no puffery vocabulary, no `serves as` for `is`, no "not only X
but Y", no vague attribution, no invented citations. Checked by grep after the
rewrite as well as before. So this was a surface pass and the content did not
move — verified by diffing every numeric token in `guidance.py` against the
previous commit (one `82%` gained a comma where a dash had been; nothing else)
and by comparing all 25 verbatim paper quotations byte-for-byte.

**The single biggest source was one line of `docs/generate.py`**, not the
prose. `parts.append(f"  - *{label}* — {text}")` emitted roughly 65 of page
30's em dashes on its own; it is now a colon. Worth knowing before anyone
hand-edits that page: it is generated, and the separator lives in the
generator. The report never had this problem, because `report.py` renders the
same pairs as a real `<dl>`/`<dt>`/`<dd>`.

Kept deliberately: em dashes inside verbatim UI output (`databases to download:
none — all present`, the quit dialog, the spinner's idle line), inside `| — |`
table cells meaning "not applicable", and in the FastTree 2 paper's actual
title. Those are quotations and data, not voice. Also kept: 21 `rather than` on
page 30, because it is a plain comparative that the essay does not flag, and in
most of them it carries the claim — "a statement about the model rather than
the organism" does not survive being reworded to hit a count.

Three stale test counts were fixed in passing. `README.md` said 276,
`docs/10 installation.md` 269, `CLAUDE.md` 275; CI and a local run both say
**274 passed, 2 skipped**.

## 2026-09-09 — the sidebar wordmark shrinks, and the white panel is reversed

Same day as the logo went in, and it undoes that entry's last move. Making the
sidebar header white so dark ink had something to sit on solved the contrast
problem and created a worse one: on a narrow screen the header sits directly
under `.wy-nav-top`, the theme's blue mobile bar, and the two backgrounds met
at a hard edge. Carl saw it on a phone. The panel was also carrying a 250 px
wordmark, so the same lockup appeared twice on the homepage at nearly the same
size.

The header keeps blue and the wordmark changes instead. `make_logo.py` now
renders a third lockup, `comparem2-logo-badge`, from the `badge` palette it
already had for the icon — white ink, `#bcd8f5` for the `M2` and the middle
contig row. That palette needed one new key, `wordmark_accent`, because
`badge` sets `accent` to white for the mark and the `M2` would otherwise
disappear into `Compare`. **The lockup leaves `bg` unused**: the blue comes
from whatever it sits on, so the header and the mark cannot drift apart.

Measured on the header blue, `#2b6cb0`: white 5.42:1, `#bcd8f5` 3.69:1 — above
3:1, and the wordmark is large text (cap height 15 px at the rendered size,
SemiBold). The reason the existing dark-background lockup could not be reused
is the same table: its `#7fb3e8` `M2` reads **2.46:1** there, and its `#3f80c4`
contig row is nearly invisible.

Both blue bars are now `#2b6cb0` rather than the theme's `#2980b9`, so the docs
chrome and the report agree on the accent, and white-on-blue goes from 4.30:1
to 5.42:1.

Size: 27 px tall, flush left, aligned to the search field's left edge (a −4px
margin cancels the link's own padding). Header height 101 px against 128 px
before. The homepage hero stays at 420 px — it is the page's title, and the
duplication was two *large* copies, not two copies.

**The theme's rule for that slot is `.wy-side-nav-search > a img.logo`.** A
plainer `.wy-side-nav-search img.logo` loses on specificity no matter how late
`extra.css` loads, and the first attempt at this change silently kept the
theme's `height:auto` — the header looked untouched. If a size here stops
taking effect, that is where to look. The `:hover` override went the other way:
it is *removed*, so the theme's white-10% highlight comes back now that there
is a blue background for it to lighten.

Verified in a real build — `mkdocs build` into a temp dir, screenshotted at
1280 and 390 px wide with the mobile nav both closed and open — rather than
read off the CSS. mkdocs is not a project dependency, so that was a throwaway
venv from `docs/requirements.txt`.

## 2026-09-09 — the mobile bar carries the wordmark too

Same day again, and it finishes the previous entry: with the header blue fixed,
the narrow-screen bar was the one place still spelling the name in bold white
text while the sidebar a swipe away showed the mark.

**A template override, not CSS image replacement.** `.wy-nav-top` gets no
`<img>` from the theme, so the alternative was hiding the text and painting a
`background-image` over it — which loses the alt text and leaves an empty blue
bar if the asset ever 404s. Instead `overrides/main.html` redefines the
`mobile_nav` block, and that is the theme's own documented hook: readthedocs'
`main.html` is a bare extends of `base.html` plus a comment saying to override
it and redefine blocks. `theme.custom_dir: overrides` in `mkdocs.yml`, one
file, and the site name survives as the image's `alt`.

Same asset and same 27 px as the sidebar. theme.css crops this slot to a 45 px
circle as well (`.wy-nav-top img`), so `extra.css` undoes it here too.

**`404.html` keeps the text**, because it is a static template that extends
`base.html` directly rather than through `main.html`. Overriding it as well
would mean copying the theme's 404 body into this repo to inherit one block;
not worth freezing that page's markup for the one bar nobody navigates by.

The bar's wordmark sits about 2 px below centre and 13 px right of it — the
floated hamburger takes that much out of the centred line box, and the text it
replaced was off by the same amount. Measured, not corrected: nudging it would
mean hard-coding an offset against markup the theme controls.

## 2026-09-09 — the mobile bar's size goes inline, because CSS is cached apart

The bar rendered as a small blue disc on a phone an hour after the change
above, while the same page was correct from a cold cache. Not a layout bug:
new HTML against a stylesheet one commit old. Read the Docs serves
`assets/extra.css` with `cache-control: max-age=1800`, so Chrome revalidated
the page and reused a still-fresh CSS. The tell was in the colours — the disc
was the theme's `#2980b9` while the bar around it was our `#2b6cb0`, and those
two rules shipped in different commits.

So the six declarations that undo `.wy-nav-top img`'s 45px circle moved into
the `style` attribute of the `<img>` in `overrides/main.html`. **An element
that is unreadable without particular rules should travel in the same file as
them.** The sidebar logo stays in `extra.css`, because that `<img>` comes from
the theme's template and CSS is the only hook there — and nothing about its
markup changed, so there is no pair to desynchronise.

Checked by simulating the skew rather than reasoning about it: build the site,
overwrite `site/assets/extra.css` with the previous commit's copy, reload. The
wordmark stays 160x27. Before this change that produced the disc.

Inline style is not the house style for anything else here, and the comment in
the template says why this one is the exception.

## 2026-09-09 — and the inline size goes straight back out

Reversed within the hour, Carl's call, and the reasoning is the file's own:
**one home for presentation.** `extra.css` is where anyone looking for the
docs' styling looks, and an inline `style` in a template sets a precedent the
next change either copies or trips over. The thing it guarded against is a
30-minute window per deploy, only for a reader who already had the page open,
and it heals with no action from anyone.

What stays is the diagnosis, because that is the part that costs an hour to
re-derive: **if the docs chrome looks wrong on one device and right from a cold
cache, suspect stylesheet skew before layout.** The colours localise it — a
rule from an older commit rendering next to one from a newer commit, here the
theme's `#2980b9` disc inside our `#2b6cb0` bar. `curl` the deployed
`assets/extra.css` and grep for the rule; if it is there, the site is fine and
the device is stale.

The simulation is worth keeping too, for the next time an HTML/CSS pair has to
land together: build, overwrite `site/assets/extra.css` with the previous
commit's copy, reload.

## 2026-09-09 — the release is 3.4.0, and it rides the PR 3.3.0 is sitting in

**Minor, not patch, and the reason is narrower than usual.** Nothing the panel
reported got corrected: R6 still says 0 of 32 de novo, and the number is right
— the model genuinely cannot build anything from M9 when it cannot take up
ammonium. What the release ships is *additive output*: the media TSV gained
`missing` and `unreachable`, and the report gained a paragraph beneath the de
novo counts. So this is a feature by the same test applied on 09-04, 09-07 and
09-08 — a patch number would say "nothing new here" about the thing the release
exists to ship. The docs page, the example report and the logo land with it.

The version-bump-as-bugfix reading was considered and rejected on that basis.
Had the fix changed a count, it would have been 3.3.1.

**Same free window as last time.** Bioconda
[PR #68904](https://github.com/bioconda/bioconda-recipes/pull/68904) has been
open since 2026-09-07T21:25:46Z and mergify's `created-at<3 days ago` makes it
eligible at 2026-09-10T21:25:46Z. The bot pushes a newer tag onto the same
`bump/comparem2` branch and rewrites the title, so 3.4.0 inherits that clock
and publishes at the moment 3.3.0 would have. Tagging after 09-10 21:25Z
instead publishes 3.3.0 without the biosynthesis fix and starts a fresh three
days.

So **3.3.0 will never be published either**, and the channel goes 3.2.1 ->
3.4.0. Two unpublished numbers in a row is not a problem — `run_exports` pins
at `max_pin="x"` and both numbers' content is in 3.4.0 — but it is now the
pattern rather than the exception, and the thing to check before a tag is the
open PR's `created-at`, not the last published version.

No recipe change: `git diff v3.3.0..HEAD -- pyproject.toml pixi.toml` is empty
except the version line, so no dependency, no build script and no test section
moved. Those are the only three things autobump cannot do.

**One consequence for an existing workdir.** Snakemake will not re-run the
biosynthesis rule for a `media.tsv` that already exists, so an older run keeps
the four-column file. `report.py` reads it defensively — `len(row) > 5` — and
renders without the note rather than failing. Delete the file to get the
diagnosis on an old run.

`CLAUDE.md` said 274 tests; the measured count is **276**. The two arrived in
`f4d033d` and `c258dd0` after the count was last written down, which is the
failure mode that file's own note predicts.

## 2026-09-10 — the biosynthesis panel keeps its design and loses three claims

A critical review of `biosynthesis.py` on thylakoid, against 17 models: the
curated `iML1515`, the six CarveMe 1.5.0 benchmark drafts that ship with
CarveMe, three drafts carved that day with 1.6.6 through this repo's own
`carve_scip.py`, five pipeline drafts, and the BiGG universe itself. The two
instruments worth keeping are in `upstream/`: `universe_ceiling.py` and
`panel_calibration.py`. The rest were one-off probes and the measurements they
produced are here and in STATUS.md rather than in a file of their own.

**Nothing was wrong with the linear programs.** `medium_constraints` does what
its tests say, all ~1,400 solves on drafts returned `Optimal`, `M9` and `LB` are
byte-faithful to CarveMe 1.6.6's `media_db.tsv` (and the anaerobic variants
there really are the aerobic ones minus `o2`), and `MAX_UPTAKE = 10.0` on every
compound including `h2o` and `h` is exactly what
`Environment.from_compounds(compounds, max_uptake=10)` does — no drift from
CarveMe. `iML1515` still returns 31 of 32. What went wrong was three sentences.

**The probe targets are validated at the database level now, not just against
one curated model.** The BiGG universe — 25,348 reactions, all 34 solves
`Optimal` — returns **32 of 32 de novo** from M9, once its bounds are capped
(it ships at ±inf) and M9 exchanges are added. Every panel target is a
representation the database can reach, so `thmpp`, `thf` and `pydx5p` are the
right metabolites and no verdict is an artefact of a badly chosen id.
`upstream/universe_ceiling.py`, ~12 min.

### `btn` and `q8` are the same answer for every genome
Measured `none` or `absent` in **12 of 12 CarveMe drafts across 8 species**,
`de novo` only in the curated `iML1515`. Four of those organisms — *E. coli*,
*B. subtilis*, *S. oneidensis*, *R. solanacearum* — are biotin prototrophs, and
*E. coli* and *S. oneidensis* both use ubiquinone-8. Traced on the fresh
*E. coli* draft: the biotin chain dies at pimeloyl-CoA (`pmcoa_c`, which
`iML1515` does not contain at all — it uses the ACP route), and no reaction in
the draft synthesises `q8` at all, only the eight quinol oxidations that cycle
it. Since the universe can make both, these are **carving losses, not database
limits**.

`guidance.py` had used ubiquinone-8 as its worked example of "a uniform column
can be a real lineage character and not a defect". It is the opposite, and
menaquinone-8 — de novo in four *S. aureus*, unreachable in every *E. faecium* —
is the example that argument wanted.

**Both were dropped the same day** — the panel is 30. The point of it is that
`iML1515` and every prototroph draft then agree at **29 of 30, missing only
adenosylcobalamin**: curated 31/32 → 29/30, and the *E. coli*, *B. subtilis*,
*P. aeruginosa*, *S. oneidensis* and *R. solanacearum* drafts stay at 29. The
Firmicute drafts keep their de novo counts, since neither compound was ever
de novo there, and lose two false dependencies each: `116_2` goes from 13
`none` to 11, `COL` from 5 to 3.

A test pins it, next to the salvage-target test and for the same reason: the
rule is now three, not two — probe the form the pathway ends at, one member per
nutrient family, **and no target that is the same answer for every genome**.

**The calibration is a script rather than a paragraph.**
`upstream/panel_calibration.py` carves the proteomes CarveMe bundles at
`carveme/data/benchmark/fasta/` through this repo's own `carve_scip.py` and
scores them, so 29 of 30 is re-measurable when CarveMe's version, universe or
scoring changes. Executed on 09-10 including the fresh-carve path —
*B. subtilis* re-carved in 23.4 s to a certified optimum at objective 1768,
matching the earlier run. *M. genitalium* G37 is in the set as the negative
control and returns 0 of 30.

Considered and rejected: keeping both and flagging them in the guidance. That
is a guard where a deletion works, and it leaves every genome's dependency
count two too high. The universe result is what makes the deletion revisitable
rather than final — the routes are there, so a future CarveMe that scores them
differently would make the compounds informative again, and the script is how
that gets noticed.

### "None of eleven drafts grows on any defined medium" was over-general
It is a fact about eleven Firmicute genomes. A draft of *E. coli* K-12 carved
the same way — 1.6.6, `carve_scip.py`, no gap-filling, certified optimum in
7.5 s — grows **0.7033 h⁻¹ on M9 and 5.2002 on LB** (0.2436 / 4.5097
anaerobic). The design decision it was offered as the reason for is unchanged
and the better argument is *B. subtilis* 168: its draft answers **29 of 32
de novo and still returns exactly 0.0000 on all four defined media**. That is
"growth is a single bit one metabolite destroys" said where the reader knows
the right answer.

The proteomes are bundled at `carveme/data/benchmark/fasta/`, so both numbers
are re-measurable in about a minute.

### `upstream` says why, never whether
`guidance.py` said "reading them as requirements would double the count". On the
minimal medium they *are* requirements. If a compound were reachable from M9
plus one the genome can already make, it would be reachable from M9 — so the
transitive closure of the panel from the `de_novo` set **is** the `de_novo` set,
measured and unchanged on 13 models. In `116_2` all six `upstream` compounds and
in `E8202` all nine are rescued only by `gly`, `ser__L`, `thr__L` or `met__L`,
and neither model can make any of the four.

### A count of LB exchanges does not explain a zero on LB
`report.py` said "a zero on a rich medium is usually missing transport" and
cited the 48–51 of 65 span as evidence. A *R. solanacearum* draft and `COL` both
carry **51 of 65** and grow **0.7714** and **0.0000**. The real answer is one
metabolite deep and per-model — `116_2` reaches 52 of its 53 biomass precursors
on LB and fails on menaquinol-8, `COL` on asparagine alone — and is not an
output yet. The causal claim is gone; the span stays as what it is.

### Two things left standing that were checked, not assumed
- **Supplying `upstream` rescuers through exchanges** is narrower than the
  docstring said: 6 to 8 of the 32 have no `R_EX_*_e` in any model measured,
  and they are the intracellular cofactors. Injecting all of them straight into
  the cytoplasm instead **moved no verdict in six models**, so this is a wording
  fix. Recorded because the negative result is what makes it one.
- **A non-`Optimal` LP was read as a zero, and is not any more.** `Unbounded`
  and `Infeasible` both became `0.0`. Not latent — pointed at the universe
  before its bounds were capped, the probe reported carbon *and* nitrogen
  unreachable and 29 of 32 compounds `none`, every one of them `Unbounded`
  misread. Fixed the same day; see below.

### `Unbounded` is the opposite of zero, and now reads as one

`flux_from(status, value)` and `growth_cell(status, value)` are pure functions
for exactly the reason `medium_constraints` is: the mapping from solver status
to verdict is the part that fails silently, and it can be checked without a
solver. `Unbounded` is `inf` — the demand carries arbitrary flux, which is more
producible than optimal, not less. Everything else non-optimal stays a zero:
`Infeasible` genuinely is one, and `Unknown` and `Suboptimal` are not
knowledge, where inventing a route would be worse than missing one.

**Verified on the case that produced it.** The uncapped universe, through the
changed module: sources reachable, **30 of 30 de novo**, and the run's own
status tally reads `{'Unbounded': 29, 'Optimal': 3}` — the 29 misreads are now
counted and printed instead of becoming zeros. `_Probe` keeps that tally and
`main()` prints a second stderr line when any solve was not optimal, because
otherwise a bad solve is invisible in a table already full of zeros.

The media table's growth cell now holds the status word rather than `0.0000`
when there is no solution, and `report.py` says so when it happens on the
complete medium — the row that exists to show the model can be solved at all.
`iML1515` carries `R_ATPM` at `lb = 6.86` and goes infeasible on a medium that
cannot pay it; CarveMe drafts carry `0.0`, which is why no real run has hit
this. Re-ran against `iML1515`, a fresh *E. coli* draft and `116_2` after the
change: every number identical to before it, and no non-optimal line printed.

Rejected: making `verdicts()` raise on a non-optimal solve. A partial answer
with the status reported is worth more than no report, and the pipeline's own
rule is that a rule which produced output should say what it produced.

`CLAUDE.md` said 276 tests; with the `link_input` guard's test, the one pinning
the two dropped panel targets and three for the status handling the count is
**281**.

## 2026-09-10 — the media table says what a model that did not grow was short of

The fourth item from the review, and the one that adds an output rather than
correcting a sentence. `report.py` used to explain a zero on LB with the count
of LB exchanges the model carries; that claim went in the prose commit because
it is not evidence — a *R. solanacearum* draft and `COL` both carry **51 of
65** and grow **0.7714** and **0.0000**. This is what replaces it.

**The definition is mechanical and it reproduces the hand-computed figures.**
A biomass precursor is a metabolite the model's own objective reaction
consumes — taken off the objective, because CarveMe's biomass composition is
the model's and not ours. Each gets a drain and is maximised on the medium,
like a panel compound. Measured before it was written:

| model | medium | precursors | blocked |
| --- | --- | ---: | --- |
| `116_2` | LB | **52/53** | `mql8` |
| `116_2` | M9 | 27/53 | 26 of them |
| `COL` | LB | **52/53** | `asn__L` |
| `COL` | M9 | 49/53 | `asn__L nad nadp thmpp` |

The docstring had claimed exactly "52 of 53 … menaquinol-8" and "asparagine
alone", hand-computed on 09-03. The mechanical definition returns both without
adjustment, which is the reason to trust it.

**One caveat, and it is in the code.** A drain asks for *net* production, which
is stricter than the biomass reaction needs for its maintenance term: `atp_c`
is consumed and `adp_c` produced in the same reaction, so growth needs the ATP
cycle rather than net synthesis of adenosine. It has not misled, because a
model that cannot make adenosine also fails on `datp_c` and `gtp_c`, which
biomass genuinely incorporates — `116_2` on M9 blocks all three together.
Rejected: excluding the ATP/H2O maintenance pair by pattern. It is a
hard-coded fudge, it would move the denominator off the 53 already in the
record, and the simple definition reproduces the measurements.

**Only on a medium that did not grow**, because the cost is real: 53 solves a
medium against ~70 for the whole of the rest of the module. Measured end to
end on thylakoid — a model that grows on everything pays nothing.

| model | grows on | before | after |
| --- | --- | ---: | ---: |
| *E. coli* K-12 draft | all five | ~3 s | **3.4 s** |
| `iML1515` | all five | ~3 s | **4.0 s** |
| `116_2` | complete only | ~3 s | **6.2 s** |
| `COL` | complete only | ~3 s | **6.6 s** |

So the worst case roughly doubles, on the models where the answer is wanted,
against `carve`'s 30–70 s ahead of it. Rejected: computing it on every medium
unconditionally, which costs 265 solves and 6.5–14 s a genome to explain media
that worked.

**The report names the medium a model came closest on**, not every medium it
failed. That is where the answer is a metabolite rather than a pathway —
`116_2` misses 26 of 53 on M9 and exactly one on LB, and only the second is a
diagnosis. Past four blocked precursors the list is counted and not named, for
the same reason.

**An existing workdir keeps its six-column `media.tsv`**, since Snakemake will
not re-run the rule for a file that exists. `report.py` reads short rows as
having nothing to say and renders without the note, which is the same
behaviour the 09-09 entry describes for `missing` and `unreachable`. Delete the
file to get the diagnosis on an old run.

`CLAUDE.md` said 281 tests; with three for the closest-medium note the count is
**284**.

## 2026-09-11 — what would unblock an `upstream` compound is a sentence, not a column

The last item from the 09-10 review. The plan was a `rescuers` column naming,
per blocked compound, the single panel compounds that restore it. The data was
measured first and argues against that shape:

```
116_2   cys__L ← gly ser__L thr__L      E8202   arg__L ← gly thr__L
        gly    ← thr__L                         cys__L ← gly ser__L thr__L
        ile__L ← met__L                         gly    ← thr__L
        ser__L ← gly thr__L                     his__L ← gly ser__L thr__L
        thmpp  ← gly ser__L thr__L               ile__L ← met__L
        thf    ← gly ser__L thr__L               ser__L ← gly thr__L
                                                thmpp  ← gly ser__L thr__L
                                                thf    ← gly ser__L thr__L
                                                pheme  ← gly ser__L thr__L
```

**Four of six rows identical, and five of nine**, and every rescuer in either
model is one of four compounds. A column that repeats itself down the page is
what took `btn` and `q8` off the panel two commits ago. Its content is one
sentence: the whole upstream block in those models traces to threonine and
methionine, and neither model can make either.

**The per-compound version also has a hole the union does not.** `upstream` is
decided on M9 plus *every* other panel compound, so a compound can pass that
test and be rescued by no single one — `gln__L` in the *M. genitalium* draft
needs two at once. A per-row list then prints an empty cell beside a verdict
reading "blocked upstream", which reads as a contradiction. A union simply does
not name it.

So: one `rescues` flag per panel row, and one sentence per genome in the
report. Cost is `|not de novo| x |upstream|` solves with a short-circuit, and
**zero for a model with nothing blocked upstream**, which is most of them —
`Sau_COL`, `Sau_N315` and `Eco_K12_MG1655` pay nothing in the run below.

**Skipping `de_novo` candidates is a proof, not an optimisation.** If X is
reachable from M9 plus Y and Y is reachable from M9, then X is reachable from
M9 and is not `upstream`. A unit test asserts the search never asks about a
`de_novo` compound, using a stub probe that records what it was asked — which
is also how the short-circuit is checked without a solver.

### The eight-genome review set, run 2026-09-11

Built on thylakoid to exercise the section rather than to compare a clade —
`Claude outputs/run_biosynth_report.py`, models under
`~ghrunner/cm2-report-run`. Six models were already on the machine; *E. coli*
K-12 and *M. genitalium* G37 were carved for it, 7.4 s and 275.6 s of solver.

| genome | de novo | upstream | no route | absent | M9 | LB | complete |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `Efm_116_2` | 11 | 6 | 11 | 2 | 0.0000 | 0.0000 | 18.1086 |
| `Efm_116_2_dup` | 11 | 6 | 11 | 2 | 0.0000 | 0.0000 | 18.1086 |
| `Efm_E8202` | 10 | 9 | 9 | 2 | 0.0000 | 0.0000 | 17.7031 |
| `Efm_SRR24` | 10 | 7 | 11 | 2 | 0.0000 | 0.0000 | 19.7474 |
| `Sau_COL` | 26 | 0 | 3 | 1 | 0.0000 | 0.0000 | 21.0601 |
| `Sau_N315` | 26 | 0 | 3 | 1 | 0.0000 | 0.0000 | 9.9381 |
| `Eco_K12_MG1655` | **29** | 0 | **0** | 1 | **0.7033** | **5.2002** | 51.2313 |
| `Mge_G37` | **0** | 3 | 24 | 3 | 0.0000 | 0.0000 | 1.6456 |

**The duplicate pair is identical** — panel and media tables both, ignoring the
sample-name column. The standing cross-check still holds with five columns
where it used to hold with four.

**All four *E. faecium* drafts return the same rescuer set**, `gly met__L
ser__L thr__L`, and *M. genitalium* a different one, `ile__L val__L`. That the
set is invariant across four independently carved *E. faecium* genomes is the
argument for the sentence being the right unit: it is a property of the
lineage's reconstruction, not of a compound.

**The biomass-precursor line reads the same way**: all four *E. faecium* reach
52/53 on LB and fail on `mql8`, both *S. aureus* 52/53 on `asn__L` — the
documented false call — and `Mge_G37` 35/53, over the naming budget and
correctly counted rather than listed.

**`Mge_G37` cannot reach nitrogen from M9**, which `_starved_note` catches: *"1
of 8 models cannot reach a source element from the minimal medium."* Its 0 of
30 is therefore a statement about the reconstruction, the same defect class as
the four pneumococci of 09-08. Worth knowing before anyone reads that row as
biology, and it is the first time the note has fired on a model that was not
part of the run that prompted it.

`CLAUDE.md` said 284 tests; with four for the rescuer search and its note the
count is **288**.

## 2026-09-11 — a carbon-and-energy lifestyle table is a measurement first, not a feature

Carl's idea: extend the biosynthesis module to score a genome's model on the
ways of harvesting carbon and energy — autotrophy, the acceptors, fermentation,
lithotrophy — the way the panel scores biosynthetic capability. It is the right
question to ask of a genome-scale model and nothing was built for it today, on
purpose. `upstream/lifestyle_calibration.py` is what was written instead: the
experiment that says whether the model-based version can work at all.

**The panel is protected by mass balance and a lifestyle table is not.** A
demand on `M_trp__L_c` carries flux only if the atoms came from the medium, so
no spurious cycle can fake it — which is why 30 per-compound bits survive on a
model whose growth is zero. ATP is not an atom. "Can this genome conserve
energy from H2 and CO2" is exactly the question a thermodynamically infeasible
cycle answers yes to for free, and draft models are not known to be free of
them. So the first thing the script does is MEMOTE's ATP-from-nothing gate, and
a model that fails it has its energy verdicts **voided rather than scored**.

**Everything is read as a difference, never as a level**, and that one decision
is doing three jobs at once. Each cell measures ATP and central-precursor
production twice — on salts plus substrate plus acceptor, and again with the
substrate removed — and credits the substrate only when removing it takes the
answer away. That is the local guard against a free-energy cycle, since a cycle
pays the same either way. It is also what keeps the carbon claim honest when
the *acceptor* carries carbon: fumarate, DMSO and TMAO are all carbon
compounds, and a plain producibility test on `glc + dmso` credits glucose for
carbon that may have come from DMSO. And it is what makes autotrophy askable —
on `h2 + co2`, dropping H2 leaves the carbon source in place and the precursors
unreachable, which is the claim "this genome fixes CO2 and needs the donor".

**Two probes per cell and not one, because the axes are orthogonal.** A single
growth score collapses chemolithoheterotrophy — H2 for ATP, acetate for carbon
— into a failure of autotrophy. Verdicts are `CE`, `E`, `C`, `-`, and `na` for
a model with no exchange to ask through, which is the panel's `absent` and
matters for the same reason: a strict anaerobe with no `EX_o2_e` was never
asked the aerobic question.

**No gap-filling, and the reason is worth writing down** because it looks like
an obvious improvement. Gap-fill a model to a lifestyle medium and then test
growth on that medium and the answer is yes by construction. The one
non-circular variant, reactions-to-add as a distance metric, is a MILP per cell
— and `carve_scip.py` already documents why *optimal* is not well defined on
CarveMe's MILP.

### Three things the design had to be told, that a reasonable version gets wrong

**Ten central precursors, not the classic twelve.** `accoa` and `succoa` are
off the list because a drain on them asks for net CoA synthesis — sulfur,
pantothenate, a second pathway — rather than for carbon assimilation. Same trap
as the `atp_c` note in `biomass_precursors`. The ten that remain are C/H/O/P.

**Sulfate and ferric iron come out of the background medium.** M9 carries `so4`
as the sulfur source and `fe3` as an iron source, which puts the acceptor of a
sulfate reducer and of an iron reducer into every medium and makes both columns
untestable. Dropping them costs nothing once `accoa` is off the precursor list:
none of the ten contains sulfur, and `fe2` remains as the iron source.

**A curated model has a second medium besides its exchanges.** Closing every
`R_EX_*_e` to uptake is the whole medium for a CarveMe draft, but BiGG models
also ship demand and sink reactions, and a sink with a negative lower bound is
a compound arriving from nowhere. `iJN1463` has one — `R_SK_pqqA_kt_c` at
`lb = -1`, a peptide's worth of carbon — out of 51 such reactions across the
seven curated models. One is enough to feed a precursor probe, so they are
pinned as sources and left alone as sinks.

### The prediction, on record before the run

Most lifestyle columns come out `-` for every draft. The reason is `btn` and
`q8` from the day before: routes the BiGG universe contains and carving does
not keep, wrong in 12 of 12 drafts across 8 species. Lifestyle reactions are
precisely the rare ones with thin gene evidence in a universe built mostly from
heterotrophs. If that is what the run says, the model-based version is dead and
the honest instrument for the autotrophy and lithotrophy axes is marker genes
off bakta's EC numbers and gene names — no new database, no new environment,
and the prior art (METABOLIC, DRAM) wants tens of gigabytes for the same answer.

**A related hole this exposed, and did not fix.** `catalogue.py` passes no
`--universe` to `carve`, so every genome including every archaeon is carved
from the default bacterial universe. Methanogenesis and the archaeal
Wood–Ljungdahl variant are unreachable by construction today. That is a real
defect independent of this idea, it caps anything built on it, and selecting
the universe would make `carveme` depend on GTDB-Tk's taxonomy — which is a
design cost worth weighing separately. Not touched here.

The script is written and **not run**: `reframed` and `carve` are Linux-only on
the laptop. Its Results section is empty on purpose and its docstring says so.

## 2026-09-15 — the draft model is the wrong object to ask a lifestyle question of

Carl's correction to the 09-11 entry: the point of doing this on a genome-scale
model is to say what DRAM and METABOLIC structurally cannot, and a fallback to
marker genes concedes exactly that. The full plan is in
[upstream/lifestyle.md](upstream/lifestyle.md); this entry records what
reversed and the evidence that moved it.

**The pathways are in BiGG. What loses them is carving.** Checked in the
downloaded curated models: `iJN678` — a *bacterium* — carries `RBPC`, `RBCh`,
`PSI`, `PSII`; `iHN637`, also a bacterium, carries `CODH_ACS`, `CODH4`,
`FTHFLi`, `MTHFC`, `MTHFD`, `MTHFR5`, `RNF` and `HYDFDN2r`, which is
Wood–Ljungdahl entire with Rnf and a bifurcating hydrogenase. So for every
bacterial lifestyle the reactions exist in the models CarveMe's universe is
built from, and a draft that cannot do them lost them at the MILP. That is
`btn` and `q8` again — 12 of 12 drafts across 8 species — one level up.

**Caveat that has to stay attached**: reactions present in a BiGG *model* were
verified; that they survive into `universe_bacteria` was **not**. It is a
reasonable inference and not a measurement, and `universe_ceiling.py` against
the lifestyle reaction sets is what settles it. That is now experiment one.

**So: interrogate the evidence, not the draft.** Carving is a global parsimony
MILP and a rare pathway loses to that objective; asking the result about
Wood–Ljungdahl asks a question the MILP answered on other grounds.
`carveme/<sample>.tsv` — the 12-column DIAMOND hit table, a declared output
since it overwrote Bakta's feature table — is on disk for every genome the
pipeline has ever run, and `reaction_scoring` turns it into a per-reaction
evidence score over the whole universe. Restrict the universe to what the
genome has evidence for, ask the question there, and report **how many
evidence-free reactions the flux solution still needed**. No new tool, no new
database, no recompute. That count degrades gracefully where a verdict on a
draft collapses to `-`, and it is module completeness generalised from a linear
pathway to a network.

### Gap-fill distance is rehabilitated, and the 09-11 dismissal was too broad

The circularity objection — gap-fill to a medium, test growth on that medium,
yes by construction — applies to gap-fill-then-test-binary. It does not apply
to cost-as-score: *k* = 0 and *k* = 12 are different answers and neither is
assumed. The instability objection was about CarveMe's 25,348-reaction global
MILP and its degenerate optima (947.4997 against 943; 1,579 reactions against
1,135 on near-identical siblings). In a small per-lifestyle problem degeneracy
means several equally short routes exist and the count is still the answer.

### The archaeal universe is promoted from footnote to blocker

`MCR` and `HDR` are in `iAF692`, an *archaeal* model, so they can only be in
`universe_archaea`. `catalogue.py` passes no `--universe`, so methanogenesis is
unreachable by construction today by any method built on this — not a scoring
problem and not fixable downstream. Selecting the universe would make `carveme`
depend on GTDB-Tk's taxonomy, which is a design cost to weigh separately. Still
not touched.

### Corrected

The 09-11 entry and `lifestyle_calibration.py` both said 53 demand/sink
reactions across the seven curated models. Recounted: **51** — 0, 2, 2, 33, 8,
6, 0. The claim that mattered is unchanged, exactly one has a negative lower
bound and it is `R_SK_pqqA_kt_c` in `iJN1463` at `lb = -1`.

### Still not built, and still on purpose

`grep -rn "lifestyle" src/ docs/ tests/` returns nothing. Three experiments
stand between this and a report column, in the order that kills it fastest, and
the fourth gate — does a column vary across the eight review-set genomes — can
fail after the first three all pass.

## 2026-09-15 (later) — the review of the lifestyle plan, and what it found before running anything

Carl asked whether the lifestyle idea should go into CompareM2, then to work
through the answer. Nothing ran: `reframed` and `carve` are Linux-only on the
laptop and **no Linux host was reachable** — thylakoid refuses the key, GenomeDK
wants keyboard-interactive. So all three experiments are still unrun and the
work below is what could be done without them. The plan is
[upstream/lifestyle.md](upstream/lifestyle.md); this entry is what changed.

### The recommendation, and the objection that is not in the plan

Worth measuring, not worth building yet. The plan already predicts that only the
acceptor axis survives gate 4 — O₂, nitrate, fumarate, DMSO, TMAO, fermentation
— because CompareM2's audience is heterotrophs. **Those six are exactly the
lifestyles that are single well-conserved operons** (*nar*, *frd*, *dms*, *tor*,
*nuo*, *cyd/cyo*), where marker-gene module completeness is already adequate.
The network-level argument has its force on autotrophy, lithotrophy and
methanogenesis, which are the columns gate 4 removes. The claim against DRAM and
the shippable table are close to disjoint; the plan states both facts and does
not put them together.

Also: *no new tool, no new database, no recompute* is true of arm three's inputs
and false of its compute. It loads the 25,348-reaction universe per genome
against a draft's ~1,500, and binds this to CarveMe **internal** API —
`reaction_scoring`, `load_diamond_results`, `minmax_reduction` — which a `>=`
floor does not protect.

### Two bugs that would have made the run confirm its own prediction

`verdict` compared `probe.precursors(full)` to `len(PRECURSORS)` = 10, but
`Probe.__init__` only builds drains for precursors the model actually has. **A
model missing any one of the ten could never reach 10, so every carbon cell in
its row read `-`** — not `na`. Same class on the energy side: no `M_atp_c` and
`makes_atp` returns False, so the row reads `-` everywhere *and* `free_energy`
reports `ok`, a gate that could not be run reported as one that passed.

Sparse drafts are exactly where this bites, and it points the same way as the
prediction on record — "most columns come out `-` for every draft". The run
would have confirmed itself. Fixed: a new verdict `?`, suffixed so a claim that
was established still reads (`E?` is "energy yes, carbon unaskable"), the gate is
tri-state, and what each model was short of is named in the summary rather than
left in the symbol.

### The archaeal universe costs nothing, and the 09-11 framing was wrong

`--set carveme--universe=archaea` **already works today with no code change**.
`carve` has `-u/--universe` (`carveme/cli/carve.py:280`), CarveMe ships five
universe files including `universe_archaea.xml.gz`, and `carve_scip.py` forwards
unknown arguments to `carve` verbatim — `parse_known_args`, line 197. The 09-11
and 09-15 entries both said fixing this "would make `carveme` depend on GTDB-Tk's
taxonomy", which is true only of picking the universe *per sample*. Carl's call:
the flag is the solution for now. `src/` is untouched; what remains is that a
mixed bacteria-and-archaea run still gets one universe for all of it.

### Arm three is implemented, and *k* is an upper bound

`evidence()` and `gap_count()`. The differential is kept — the universe
certainly contains free-energy cycles, being every reaction BiGG has, and the
difference is the only thing that cancels them. **pFBA minimises total flux, not
the number of evidence-free reactions**, so *k* = 0 is exact and means the
genome's own evidence suffices, while *k* = 7 does not mean seven are needed.
The exact count is a MILP per cell. Reported `k+t`, separating reactions BiGG
knows a gene for from reactions no gene could ever explain, which is the least
that can be done while their relative weight is unmeasured. Energy axis only:
the carbon probe is an AND over ten solves with no single flux solution to count
a support over.

**The gates were left written on drafts** by the 09-15 revision that moved the
object of study off drafts. Restated: arm three against curated is gate 3, and
draft-versus-curated becomes the comparator arm three has to beat.

### Ten benchmark genomes, and a defect they exposed with no solver running

Downloaded to `~/postdoc/cm2-lifestyle/genomes/` — 44.0 Mbp, 42,412 proteins,
63 MB, outside git — and the accessions are in `BENCHMARK` so `--benchmark`
re-fetches them from nothing. Every one resolved against the NCBI datasets API,
and **two would have been wrong from memory**: *G. metallireducens* GS-15 is
`GCF_000012925.1`, and RefSeq has no *M. barkeri* Fusaro at all.

They exist because `lac_so4` and `meoh_o2` had **no positive anywhere** in the
seven-organism set — BiGG has no curated sulfate reducer or aerobic methylotroph
— so those columns could only ever be confirmed negative. With `dvul` and
`mext`, all fifteen columns have at least one organism expected to fire them.

**And the set found this before it was run.** *S. oneidensis* MR-1 respires
nitrate, fumarate, DMSO, TMAO and Fe(III) — the whole acceptor axis, the only
axis expected to survive gate 4 — and does not catabolise glucose. Every
acceptor column pairs its acceptor with glucose, so MR-1 answers `-` down that
axis for a reason that is about the **donor**. `glc_fum`, `glc_dmso` and
`glc_tmao` have exactly one organism expected to fire them, *E. coli*, and the
natural second positive for all three is the organism the donor excludes. Three
of the six columns expected to ship rest on one organism. A donor baked into the
column is a design defect; which way to fix it is not decided here.

### Still not built, and still on purpose

`grep -rn "lifestyle" src/ docs/ tests/` still returns nothing.

## 2026-09-15 (evening) — experiment 1 ran, and the model-based lifestyle table is dead above the acceptor axis

thylakoid came back, so the experiment the plan put first — the one placed there
because it can kill the idea outright rather than merely disappoint it — ran.
It killed it. `upstream/lifestyle_ceiling.py`, 15.8 s, no carving and no solver.
Numbers in [STATUS.md](STATUS.md), *the lifestyle ceiling*.

**The inference the plan rested on is false.** The 09-15 entry above said that
reactions present in a BiGG *model* surviving into CarveMe's universe was "a
reasonable inference and not a measurement", and named `universe_ceiling.py` as
what would settle it. Measured: it is false for precisely the reactions the idea
needs. `CODH_ACS`, `MCR`, `HDR`, `FMFD_b`, `RNF`, `HYDFDN2r`, `PSI`, `PSII` are
in `bigg_universe` and in **none of the five universes `carve` can load**. Only
Wood–Ljungdahl's shared folate core — `FTHFLi`, `MTHFC`, `MTHFD` — survives,
which is the part that is not carbon fixation.

So autotrophy, lithotrophy and methanogenesis are unreachable by **any** draft of
any genome. That is a database limit, and the plan's own stopping condition was
"if the universe cannot reach CH₄ from H₂ + CO₂, that is a database limit and no
scoring rescues it". The acceptor axis — O₂, nitrate, fumarate, DMSO, TMAO,
sulfate, Fe(III) — is fully present.

**Which is the two halves the wrong way round.** The morning's review argued
that the contribution against DRAM is strongest exactly where gate 4 was
expected to fail, and weakest where it was expected to pass. The ceiling makes
that sharper than an argument: the columns carrying the network-over-markers
claim cannot be built at all, and the columns that can be built are single
well-conserved operons where marker genes are already adequate. Arm three does
not change this — restricting a universe to a genome's evidence cannot add a
reaction the universe does not have.

### The archaeal universe decision is reversed on its rationale, kept on its merits

`--set carveme--universe=archaea` was adopted this morning as the cheap fix for
`MCR` and `HDR` living in an archaeal model. **`universe_archaea` does not
contain them.** Checked as chemistry so it cannot be a naming difference:
coenzyme M, coenzyme B and methanofuran are not metabolites of any of the five
universes, so methanogenesis is not representable rather than merely unscored.
`M_ch4_c` is in `universe_archaea` with nothing that makes it.

Keep the flag — `iAF692` overlaps `universe_archaea` at 542 of 690 reactions
against 431 for bacteria, so it is the right universe for an archaeon on general
fit. It just does not buy the column it was adopted for, and the 09-11 framing
of this as "the archaeal blocker" was wrong twice over: the flag was free, and
the flag does not help.

**New and undecided: `universe_cyanobacteria` does restore photosynthesis.** All
five of `iJN678`'s photosynthesis reactions are there and four are in no other
universe. Nothing has been decided about it.

### Two numbers this repo had wrong

**The carving universe is 5,532 reactions, not 25,348.** That figure is
`bigg_universe.xml.gz`, an input to CarveMe's build; `config.cfg` points
`default_universe` at `universe_bacteria.xml.gz`. 20,070 of BiGG's 25,348
reactions are in no carving universe at all. Uses of 25,348 that describe
`bigg_universe` — `biosynthesis.py`, the unit test — are correct and untouched;
the ones describing what `carve` carves from were not.

**`universe_ceiling.py` was asking `bigg_universe`**, a 4.6x superset of the
thing a draft is a subnetwork of, so it was not measuring a ceiling. Corrected
to read `default_universe` from the config. The 09-10 conclusion survives —
`btn` and `q8` are reachable in the real universe too, so dropping them was
right — but **`adocbl` turns out to be a genuine ceiling**, absent from the
carving universe entirely. That is why every prototroph misses exactly it and
lands on 29 of 30: curated `iML1515` and five carved drafts alike. The number
was never a coincidence and nothing had explained it.

### What is left of the idea

The acceptor axis, on a database that supports it, scored by a method whose
advantage over marker genes is smallest there. Experiments 2 and 3 are still
unrun and still worth running — they say whether the surviving columns
discriminate — but they can no longer prove the thesis, because the columns that
carried it are not buildable. Nothing has been added to `src/`, `docs/` or
`tests/`, and `grep -rn "lifestyle" src/ docs/ tests/` still returns nothing.

## 2026-09-15 (evening, second) — the acceptor axis cannot be scored either, so the whole idea stops

Experiment 1 killed autotrophy, lithotrophy and methanogenesis on a database
limit. What it left was the acceptor axis, which is also the half this project's
users actually have. That ran next, on the seven curated models — no carving, so
it is the answer key checking itself, and drafts can only be worse. Numbers in
[STATUS.md](STATUS.md), *the surviving axis cannot be scored either*.

**Respiration is a yield, not a feasibility, and the design assumed otherwise.**
The differential that makes the rest of the instrument honest removes the
*donor*, which asks whether the donor is necessary — a different question from
whether the acceptor is used. Measured: `iML1515` reads `lac_so4` positive
because lactate is necessary while sulfate does nothing, so **E. coli is
reported a sulfate reducer**. Removing the acceptor instead inverts the error:
E. coli can ferment, so no acceptor is ever necessary and it stops being an
aerobe, 2 of 7. E. coli ferments *and* is the textbook organism for the entire
acceptor axis, so both binary tests fail on the case the axis exists for.

The yield ratio fixes it — within one organism. On `iML1515`: 2.80 on O2, 3.00
on nitrate, 1.50 on DMSO and TMAO, 1.40 on fumarate, and **exactly 1.00 on
sulfate**. Seven of seven, the true negative landing precisely where it should.

**And then it does not transfer.** Swept over all 31 testable cells in the seven
curated models, **precision never exceeds 0.50** — 13 true against 13 false at
the best threshold, worse in both directions. The cause is structural rather
than a bad cutoff: **13 of the 18 expected-false cells return `inf`**, because a
donor that yields no ATP alone makes any working acceptor an infinite ratio. No
finite threshold excludes an infinity. `ac_fe3` fires `inf` for *E. coli*,
*B. subtilis*, *Synechocystis* and *P. putida*; `FE3Ri` is in all five universes
and any model will dump electrons on ferric iron if you put it in the medium.

So the plan's open question — "is the ATP yield comparable across models, or
only within? Probably only within" — is answered harder than it was asked: only
within, and only within organisms that can ferment, which is where the ratio has
a finite denominator.

### The decision

**Do not build it.** Not the autotrophy half, which the database cannot support;
not the acceptor half, which cannot be scored to better than a coin flip on the
curated models. Arm three is irrelevant to both: restricting a universe to a
genome's evidence cannot add a missing reaction, and it cannot make a yield
comparable across genomes.

What was worth doing was the measuring, and that is now on disk rather than in
anyone's head. `upstream/lifestyle_ceiling.py` and `lifestyle_calibration.py`
are kept as the record; the ten benchmark genomes are kept because the set is
useful to anything else that needs lifestyle diversity.

The morning's review argued the contribution against DRAM was strongest exactly
where gate 4 would fail. That was an argument. This is the measurement, and it
is worse than the argument: the columns carrying the claim cannot be built, and
the columns that can be built cannot be scored.

### What is still open, and is not part of this

- **`universe_cyanobacteria` restores photosynthesis** and nothing has been
  decided about it. It is the one place a universe choice buys a real capability.
- **`--set carveme--universe=archaea`** stays available and costs nothing. It is
  the right universe for an archaeon on general fit — `iAF692` overlaps it at
  542 of 690 reactions against 431 — it just never bought methanogenesis.
- **`adocbl` is a genuine ceiling** in the carving universe, which explains the
  29 of 30 every prototroph lands on. That one is a real finding about the
  *panel*, not the lifestyle idea, and it is already in `universe_ceiling.py`.

`grep -rn "lifestyle" src/ docs/ tests/` returns nothing and now always will.

## 2026-09-15 (evening, third) — the report says when a compound was never the genome's to make

The one thing from the lifestyle work that belonged in the shipped code. The
ceiling experiment found that **`adocbl` is not in the carving universe at all**,
so no bacterial draft can contain it whatever the genome — and the report
rendered that as an ordinary `absent`, which is the verdict a reader is most
likely to read as a fact about their organism.

It also explains a number nothing had explained: **every prototroph lands on
exactly 29 of 30**, curated `iML1515` and CarveMe drafts of five prototrophs
alike, always missing adenosylcobalamin. That looked like agreement between the
curated model and the drafts, and it is — but over 29 comparable compounds, not
30. The thirtieth could not have come out any other way for any genome, so it
was never evidence of anything. `guidance.py` now says so in the same sentence
as the calibration figure.

`biosynthesis.UNIVERSE_CEILING` carries the fact with the measurement attached;
`report._ceiling_note` renders it, and only where such a compound actually came
back negative, so the sentence means something when it appears.

**Hedged on the universe rather than on the compound**, because that is where
the uncertainty is: `M_adocbl_c` is in `universe_archaea` and in
`bigg_universe`, and in none of `bacteria`, `gramneg`, `grampos` or
`cyanobacteria`. A run carved with `--set carveme--universe=archaea` is not
subject to it, and the note says that rather than overclaiming.

Also corrected: `guidance.py` still advertised the **31-of-32** calibration
figure in the `iML1515` citation note, stale since the panel went to 30 on
2026-09-10 and the figure to 29. Nothing failed, which is the point — the
generated docs were rebuilt in the same commit, and the doc-currency test is
what caught that they needed to be.

Three tests, 288 to **291**.

### Corrected the same evening: the note claimed more than it had measured

Carl's question — if `adocbl` is relevant for archaea, should it not stay in the
panel? It does stay; nothing was removed, and the change was only a note. But
the question exposed two things the note got wrong.

**It fired on `any` genome scoring the compound negative while claiming "the
same answer for every organism".** In a set carved with
`--set carveme--universe=archaea`, or a mixed one, a genome can answer
differently and the claim is then false — the note would explain away a real
result. Changed to `all`, which is what the sentence asserts.

**And "a run carved with `--universe archaea` is not affected" was too strong.**
Measured: *M. barkeri* MS carved from `universe_archaea` — 9.04 s, certified
optimal at objective 916.4 — still reports `adocbl` **absent**. The compound is
in that universe and carving dropped it anyway. So the ceiling is a fact about
the *database* and specific to bacterial reconstructions; it is not a promise
that an archaeal draft will contain the compound. Both the note and
`guidance.py` now say the narrower thing, and `guidance.py` names the one
archaeal draft measured rather than leaving the reader to assume.

This is the distinction the whole note exists to draw, one level down: `btn` and
`q8` were carving losses and were dropped; `adocbl` is a database ceiling for
bacteria and is kept, because for archaea it is a carving question and a carving
question can come out either way.

---

## 2026-09-17 — the TUI says which genomes it is over: one line, and `s` for the rest

Carl asked for the input genomes to be listed, and asked the layout question
first: is there room on the main screen, or does it belong behind a key. Both,
and the split is forced by a number. The interface's fixed chrome is nine rows
— header, the `#where` block, the cost line, the activity line, the progress
bar, the footer — so at 80x24 the panes get 15 rows while the tool table needs
19 (14 tools, 4 databases, a column header). It already scrolls. Anything whose
height grows with the sample count makes that worse, and the sample count is
the one quantity here with no bound: the bundled demo is 6 and a real set is
hundreds.

So the header gains **one row, and never two**: the names that fit in 48
characters, then `+N more`, then the directory they came from in the same slot
the other four rows use for the origin of their value. `sample_summary()`
budgets by characters rather than by a count of names, because three
accession-style names are wider than a terminal and ten short ones are not.

`s` opens the full list — sample, size, filename — as a screen rather than a
pane. A third pane was the other candidate and costs the log 20% of its width
permanently, to show something that is read once at the start.

**The list carries the rename that nothing else shows.** `canonicalise()`
prints `note: '116_2 duplicate.fna' -> sample '116_2_duplicate'` to stderr, and
the TUI then takes the alternate screen and wipes it — so under `--tui` the one
statement of what every output file will be keyed on was unreadable. The
heading counts them and the two columns show it.

**Two geometry defects found by rendering it headless rather than by reading
it**, both at 80x24 and neither visible at 110x34:

- `Size` was the third column and a 32-character accession name pushed it off
  the dialog entirely. Order is now sample, size, file: the last column is the
  one that gets clipped, and a clipped filename loses its extension while a
  clipped size loses the whole answer.
- The table's cap was CSS, `max-height: 20`. At 24 rows that is six rows taller
  than the dialog can show — and they are **clipped, not scrolled**: the widget
  believes they are visible, so the cursor walks into rows that are off-screen
  and the table never scrolls back. The cap is now computed from the screen
  height in `SampleList.fit()`, on mount and on resize. 300 assemblies at 80x24
  is the fixture that catches it.

**`#where` is `text-wrap: nowrap` now**, which clips a long path with an
ellipsis where it used to wrap. The block is auto-height above a table that
already scrolls, so a wrapped path silently took a row from the tool list —
and a visible ellipsis is a better loss than an invisible one. This is the
reason the samples row can promise to be one line.

Four tests, 292 to **296**. The screenshot in `docs/20 usage.md` predates the
samples row; it is a capture of a real run on thylakoid and was not regenerated
here.

## 2026-09-17 (later) — a cheat sheet, in one file and two places, and a Danish one

> **Reversed 2026-09-23.** Both sheets moved into `docs/`, the root copies and
> the `{!CHEATSHEET.md!}` include are gone, and the Danish one is now in
> `mkdocs.yml` — which the last paragraph below says it would not be. See the
> 2026-09-23 entry for why. What held: it is still one file per language, and
> the checked-in PDF still goes stale with nothing to fail.

Carl asked for a short reference that starts at `cd` and ends at `--set`, for
people who will not read `docs/20 usage.md`. 512 words, five sections, and
every number in it taken from `catalogue.py` or the pages generated from it
rather than written fresh: `skani -c 70`, `treecluster --threshold 0.05`,
60.8 GB of the 62.5 GB download.

**It is one file.** `CHEATSHEET.md` sits at the repository root, where GitHub
shows it in the listing, and `docs/06 cheat sheet.md` is a single
`{!CHEATSHEET.md!}` line, the same `markdown_include` hook `82 contributors.md`
already uses for `CONTRIBUTORS.md`. A page that a reader reaches two ways is
otherwise two copies within a month. The one consequence to know about: a
relative link inside that file has to work from both places, so the pointer to
the analyses page is the absolute readthedocs URL. `docs/30 …` is right from
the root and resolves to `docs/docs/…` once the same text is a page.

Prose follows the em dash pass recorded above: 0 em dashes, and the two
headings that wanted one take a colon instead. Nothing else about the pass
applies here, because a cheat sheet is mostly code blocks.

**The Danish version is tracked too**, at Carl's ask: `CHEATSHEET.da.md` and
`CHEATSHEET.da.pdf`, two A4 pages. Commands, flags, paths and the program's own
printed output are left in English, since they are what you type and what you
read on the screen; the prose and the `#` comments are translated. The colophon
carries the source file, the version and the date, which is the only thing
standing between a translation and silent drift.

The PDF is rendered pandoc → HTML → headless Chrome, because there is no TeX on
this machine and Chrome's print path honours `@page`. The recipe is the header
comment of `docs/assets/cheatsheet-print.css`, which is not loaded by the docs
site. **A checked-in PDF is a generated file with nothing to fail when it goes
stale**, so anyone editing `CHEATSHEET.da.md` has to run those two commands.
That is the cost of shipping the artefact rather than the recipe, and it was
taken deliberately: the point of the PDF is that it can be handed to someone.

The documentation site stays English. The Danish sheet is in the repository,
not in `mkdocs.yml`.

## 2026-09-17 (later) — the sample list, driven on thylakoid, and what that found

The 09-17 change above was tested by unit tests and by reading. Carl asked for
it to be driven on a real terminal instead, so it was: over tmux on thylakoid,
by five agents attacking layout, filenames, sample count, state and source
directories, each finding then re-tested by an agent told to refute it.

**The height fix was wrong at the other end, and that is the finding.** `fit()`
capped the table from the screen height while the dialog was *also* capped by
CSS `max-height: 90%`. Two authorities for one number, so the table was sized to
rows the dialog could not draw — the same clipping the method was written to
stop, now on tall terminals instead of short ones. Measured at 100x60 with 250
assemblies: **`genome_249` and `genome_248` could never be shown**, and above
30 rows the closing hint went with them. Confirmed independently twice.

So: the dialog is auto-height, the CSS cap is gone, and `fit()` is the only
thing that decides. It now **measures every child that is not the table**
rather than counting rows, because both of them wrap — the heading runs to four
lines at 80 columns with a long output path, the hint to two at 40 — and the
first attempt at this, a `FIXED_CHROME = 6` with the heading measured and the
hint counted, put the bottom border off a 12-row screen. The same defect one
level down.

**The closing hint moved into the border.** It is the only thing on screen that
says how to leave, and as a widget it was the row that got squeezed out first.
A border subtitle costs no rows and cannot be pushed off, because the border is
drawn whatever else fits. That is what makes 40x12 work: frame, heading, and a
table with genomes in it.

Verified on thylakoid at 40x12, 60x20, 80x24, 100x31, 100x60 and 200x60, 250
assemblies: last sample reachable, hint visible, at every one.

Four smaller things, all of them mine:

- **The 48-character budget was counted in characters and spent in cells.** Six
  CJK names cost 40 by `len()` and **70 on the screen**, so the row overran and
  the ellipsis ate the source directory — the column that exists to catch a
  glob pointing at the wrong place. `rich.cells.cell_len` now.
- **`a/batch` and `b/batch` both prefixed `batch/`**, disambiguating nothing
  while the header said `2 directories`. Colliding parent names get the whole
  path, which the dialog has the width for.
- **A newline in a directory name stole a row from the tool table** and dropped
  the filename from its cell. `text-wrap: nowrap` cannot help — the break is in
  the content, not the layout — so user-supplied strings go through
  `one_line()`.
- **A directory globbed instead of its contents read `4.1 kB`**, a plausible
  plasmid, because `stat()` on a directory succeeds. It says `directory`.

And one that was not mine but is next door and wrong in three places at once:
the title said **`1 assemblies`** over a single genome, the cost line `1 tools
selected`, the CLI's own opening line `1 assemblies, 1 tools` — while the new
sample list two keys away said `1 assembly`. `tools.counted()` now, beside
`human_bytes` and for the same reason.

**Reported, not fixed** — pre-existing, and none of them the sample list's
business. A dangling symlink is reported by its resolved target, so the message
names a file the user never typed. A symlink farm — the normal way to curate a
genome set — loses the names the user chose, because `cli.resolve()` follows
links before `canonicalise()` sees them; the samples row now makes this
*visible*, which is an argument for the row rather than against it. A sample
name whose tail is a 20x repeated unit aborts the whole run with Snakemake's
`PeriodicWildcardError`, naming no input file. And `cli.py` accepts a directory
as an assembly at all, because it tests `exists()` rather than `is_file()`.

Also corrected: DESIGN.md said nine rows of chrome and 15 for the pane. That
was the state *before* the samples row. Counted on thylakoid at 80x24: **ten
and 14.**

Ten tests, 296 to **306**. The five probe agents covered layout, names,
scale and origins; the state-machine dimension did not return, and was driven
by hand afterwards instead — see the next entry.

## 2026-09-18 — the state machine, driven by hand, and the one claim it caught

The dimension the fan-out never returned. Done over tmux on thylakoid, 250
assemblies, four database-free tools, a run long enough to interrupt.

**What holds.** Ten open/close cycles of the sample list with `s`, `esc` and
`q` — `q` inside the list closes the list and does not reach the app's quit.
`s` during a run: the list opens, the run keeps going to completion under it,
and the activity line keeps spinning and keeps naming the rule that is running
(`⠇ no…` → `⠏ se…` → `⠏ sk…` through one modal). `s` under the unlock dialog is
inert and stacks nothing, because a `ModalScreen` takes the app's bindings out
of the chain; `s` under the *quit* dialog quits and stops the jobs, which is
that dialog's own binding and is printed on it. `r` on a locked directory
refuses, `u` asks, `y` clears it — 1 lock file to 0. Reopening on a
part-finished directory reads `4 of 14 tools already ran`.

**And one false statement, which is the finding.** Quitting mid-run with `s`
printed *The output directory is still locked: comparem2 --unlock --output …*
over a directory holding **no lock files at all — 3 of 3 runs**. Stopping the
tree gives Snakemake's own cleanup its grace period and it usually takes the
lock with it, so the sentence sent the user to a command whose entire answer is
`nothing to unlock`, at the moment they are deciding what to do next. It is
read from the disk now rather than asserted. The `y` branch still says it
unconditionally and is right to: that run is alive and holding its lock.

Pre-existing, not part of the samples-row change — `departure()` has said this
since it was written. It took driving the thing to see it, which is the general
lesson of both these entries.

One test, 306 to **307**.

**Retired rather than found:** with the sample list open there are two
`DataTable`s in the application, and `apply_event`, `sync_table` and `settle`
all reach for `self.query_one(DataTable)` — which looked like a crash waiting
for the first job event to arrive under an open modal. It is not:
`App.query_one` scopes to the default screen, so it still resolves to the tool
table while a modal is up. Checked directly rather than reasoned about.

## 2026-09-21 — `--on-report`, and why it is a variable rather than an alias

Asked for as "run a command that is handed the report path", the mailing case
in mind. **The path was never the missing piece.** `report.py` writes
`workdir / "report.html"` and `workdir` is absolute by the time it gets there,
so the location is fully determined before the run starts and both interfaces
already print it — `report: <path>` on stderr, `Report:` in the TUI's log.
`comparem2 *.fna -o out && mail … out/report.html` needs nothing new.

What the shell cannot express is **whether this run wrote that report**:

- `&&` skips the command on a partial run, which is the one `--keep-going`
  exists to produce — twelve tools out of thirteen, a report describing all
  twelve, and a nonzero exit.
- `;` plus `[ -f out/report.html ]` fires on a report an earlier run left in
  the same directory, because the nothing-ran branch returns before
  `render_report` and never touches the old file.

That distinction is one line inside `main()` and a fiddly, wrong-by-default
guard outside it. The flag exists for that, not for path discovery.

**The environment, not the string.** `$COMPAREM2_REPORT` and
`$COMPAREM2_OUTPUT` are exported into the hook rather than substituted into it.
A `{report}` interpolated into a shell string breaks the first time an output
directory has a space in its name, and this project keeps `116_2
duplicate.fna` around precisely because that case is not hypothetical.

**`shell=True`, once.** The rule *commands are argument lists, never shell
strings* governs the command lines we generate from `catalogue.py`, where a
shell would be an injection surface over data we assembled. This one is the
user's own and wants a pipe and a redirect. `run_hook()`'s docstring says
which rule it is not violating; nothing else in the package may follow it.

**`$COMPAREM2_ON_REPORT` over a shell alias.** Carl's first thought was an
alias, and an alias is the one mechanism that fails in the case worth having:
`sbatch` runs a non-interactive shell that never sources `.bashrc`, so the
alias is gone for exactly the queue run nobody is watching. It also misses
`cm2` and `pixi run comparem2`. The variable is the same shape as
`$COMPAREM2_DATABASES` and `$COMPAREM2_CONDA_PREFIX`, with the flag winning
over it. Empty is unset, so one shell can disarm it.

**Three things it deliberately does not do.** Fire when no report was written;
fold the hook's exit status into the run's (a relay refusing a 40 MB
attachment is not a failed analysis); or pass `$COMPAREM2_ON_REPORT` down to
the hook, so a hook that runs `comparem2` cannot recurse without a bound.

Not surfaced in `run_settings()`: that row is four *locations*, sized for
paths, and an arbitrary shell string would wrap the header it is drawn in. It
is announced on its own line before the run instead, on the same principle as
the `execution:` line — silent in the unremarkable case, loud when a variable
exported months ago is about to do something.

Ten tests, 309 to **319**.

## 2026-09-22 — a bare `comparem2` runs on the directory you are standing in

Carl asked whether v3 had lost v2's shortest invocation. It had. v2 shipped
`input_genomes: "*.fna *.fa *.fasta *.fas"` as a default in `config.yaml` and
Snakemake globbed it against the terminal's directory, so `comparem2` on its
own analysed whatever was there. v3 deleted `config.yaml` and the default went
with it — not as a decision, which is why nothing in this file recorded it.
The behaviour survived only as the error message asking for more typing.

**Restored, with the three things a shell glob did for free done explicitly.**
`discover()` is not `*.fna` in a shell, and each difference was checked rather
than assumed:

- `Path.glob` matches a leading dot, unlike both the shell and `glob.glob`. A
  mac writing to a shared volume leaves `._116_2.fna` beside `116_2.fna`, and
  that would have arrived as a second sample.
- It matches directories. `batch.fna/` is a plausible name and `stat()` on a
  directory succeeds — the same defect that read a directory as a 4.1 kB
  plasmid in the TUI's sample list on 2026-09-17.
- A directory listing has no order. Sorted, so two runs over one directory
  produce the same sample order.

**One level deep, and that is not a limitation to fix later.** The workdir
holds `samples/<sample>/<sample>.fna` as a symlink to each input, so a
recursive search would feed a run its own output directory: the second bare
run in a directory would find every genome twice, the duplicate names would
collide in `canonicalise()`, and a `-o` outside the search path would be the
only way out. Non-recursive means `-o` never has to be consulted to make
discovery correct.

**It searches `invocation_dir()`.** Under `pixi run` the cwd is the workspace
manifest root, so globbing the cwd would have searched the checkout — the same
bug `$INIT_CWD` already fixes for relative paths, and it would have been
invisible in a git checkout that happens to contain no FASTA at the top level.

**Announced, with the directory in the line.** `no assemblies named, so using
the 4 assemblies in /data/genomes`. The count alone is not enough: the failure
this feature can produce is a run over the wrong set of genomes, and only the
path shows it. The empty case says where it looked and which four patterns it
looked for, because the reader is usually one directory above their genomes,
or holding `.fastq` and `.fna.gz` files that are deliberately not in the list.

**Gzipped FASTA stays out.** `canonicalise()` links every input to
`<sample>.fna` and each tool reads that path as plain text, so a `.fna.gz`
picked up by a bare invocation would fail inside the first rule instead of on
the command line. Naming one explicitly fails the same way — that is a
separate question, and not one this change answers.

**Discovery sits after `--setup`, `--demo` and `--unlock`**, all three of
which return or fill `inputs` before it runs. Standing in a directory full of
genomes must not turn `--demo` into "takes no assemblies", and `--unlock` must
not gain a workdir of symlinks to canonicalise on its way to clearing a lock.
A test holds that ordering.

Six tests, 319 to **324** (one replaced: the old bare-invocation test).

## 2026-09-23 — the `--on-report` hook gets `/dev/null` on stdin

Found by auditing the flag for release rather than by a failure, which is the
only reason it could still be changed: `--on-report` was committed in
`6cd3d75` and not yet in a tag.

Inherited stdin made the hook do four different things depending on how the run
was launched. Measured 2026-09-22 with `--on-report 'cat > /dev/null'`:

| stdin | result |
| --- | --- |
| `/dev/null` | returned in **0.07 s** |
| an open pipe nobody closes — an idle terminal, to a reader | **still running after 15 s** |

`sbatch` was safe, because SLURM hands a job `/dev/null`. An interactive run was
not: it sat there *after* the report had been written, with nothing on screen
saying what it wanted, and the only way out was Ctrl-D. It reached the
documented example, because `mutt -s X -a file -- addr` takes the message body
from stdin — which is why that example carried a `< /dev/null` nobody could
have known was load-bearing. Under `--tui` inheritance is not a convention but
a bug: the child would read a terminal Textual holds in raw mode.

`stdin=subprocess.DEVNULL`. **Not a guard — the simpler behaviour**: one
outcome instead of four, one sentence of documentation instead of a table. The
objection considered and rejected is that a shell hook conventionally inherits
stdin, the way `cmd1 && cmd2` does; the TUI settles it, since inheritance
cannot be right on one path and wrong on the other. A timeout was rejected as
an arbitrary number that trades a hang for a different surprise.

**It removes no capability.** A hook that wants the user reads `< /dev/tty`,
which reopens the controlling terminal whatever stdin is and fails rather than
hangs on a queue. Interaction becomes something asked for.

The `< /dev/null` came out of both examples in `docs/20 usage.md` in the same
change: leaving it would have taught the incantation rather than the rule.

Two tests, 324 to **326**. The first replaces fd 0 with a pipe holding a line
and asserts the hook does not read it — checked against the unfixed code, where
it fails with `SHOULD-NOT-BE-READ`. It is written that way on purpose: a test
that asserted the hang would hang CI on a regression instead of failing it.

## 2026-09-23 — the root is tidied, and the cheat sheets stop being root files

Carl asked for the cheat sheets and "stuff" to go into `docs/`. Offered three
readings — add the Danish sheet to the site with the files left where they
were, move the cheat sheets, or tidy the whole root — and he took the third.

**This reverses 2026-09-17's *one file, two places*,** which put `CHEATSHEET.md`
at the root because GitHub shows root files in the listing, and made
`docs/06 cheat sheet.md` a one-line `{!CHEATSHEET.md!}` include so a reader
reaching it two ways could not be reading two copies. That reasoning was sound
and the cost it avoided is real; what it bought was a GitHub listing entry,
against a Danish sheet that was on no documentation site at all and reachable
only by someone already browsing the repository. `README.md` links to both
paths, so the listing entry was never the only way in.

What moved:

| from | to | why |
| --- | --- | --- |
| `CHEATSHEET.md` | `docs/06 cheat sheet.md` | replaces the include stub; its closing pointer to *usage* is kept |
| `CHEATSHEET.da.md` | `docs/06 cheat sheet da.md` | and into `mkdocs.yml`, as *Snydeark (dansk)* |
| `CHEATSHEET.da.pdf` | `docs/assets/CHEATSHEET.da.pdf` | beside the print CSS that renders it; mkdocs copies it, so it is downloadable from the site |
| the Kobel et al. 2024 PDF | `papers/` | nothing referenced it, and `papers/` is what that directory is for |
| `E2E_FINDINGS_2026-09-02.md` | `notes/` | its own first line calls it scratch notes and *not one of the three canonical docs*, so it is not documentation and not context |

**One consequence is an improvement rather than a cost.** The 2026-09-17 entry
records that the pointer to the analyses page had to be an absolute
readthedocs URL, because a relative `docs/30 …` is right from the root and
resolves to `docs/docs/…` once the same text is a page. With one location that
constraint is gone, and both sheets now use `30 what analyses does it do.md`.

`DESIGN.md`, `DECISIONS.md`, `STATUS.md`, `CLAUDE.md`, `README.md`, `LICENSE`,
`citation.cff`, `CONTRIBUTORS.md` and the build files stay at the root. The
first four are the context files `CLAUDE.md` names; the rest are read from
there by GitHub, pip, pixi or Claude Code, and moving any of them breaks a
tool rather than tidies anything.

Every reference was followed rather than assumed: `README.md`, `STATUS.md`'s
link to finding 3, the pandoc recipe in the header of
`docs/assets/cheatsheet-print.css`, the Danish colophon's own two links, and
the relative `STATUS.md` link inside the findings file, which is a directory
deeper now. `mkdocs build --strict` is clean, which is what says the moved
links resolve; the PDF lands at `assets/CHEATSHEET.da.pdf` in the built site,
148 kB. 326 tests unchanged — nothing here is code.

## 2026-09-24 — four fixes before 3.5.0, and the one found by looking

Planned in `notes/BUGFIX_PLAN_2026-09-24.md` after the pre-bump release check
on thylakoid; the numbers are in STATUS.md under *The 3.5.0 release check*.

**SCIP gets a ceiling, `conda-forge::scip>=10.0.3,<10.1`.** This is the first
upper bound in the catalogue, so it needs a reason, and it has two. First, a
fresh solve that day took scip 10.1.0 under conda-forge's pyscipopt 6.2.1,
which links `libscip.so.10.0`. Every carveme job died on `No solver
available.`, in master and in the published 3.4.0. Second, the solver build
is already part of the pinned surface (`carve_scip.py`), and its timings were
taken on 10.0.x, so admitting a new minor unmeasured was never right. Lift the
ceiling when a 10.1+ build has been *run*, not when one solves. The rejected
alternative was pinning `pyscipopt` instead. The defect is that pyscipopt
does not constrain which scip it accepts, so pinning pyscipopt still leaves
that choice open.

**`{log}` is quoted, and the `mkdir` that made its directory is gone.**
Snakemake creates a log's parent itself, checked on 9.26.1 with a space in the
path. So `mkdir -p $(dirname {log})` was a second opinion, and it was the one
that split a spaced path into two directories. The rejected alternative was
quoting both lines, which keeps a line that does nothing.

**`--output` and `--databases` are refused unless a shell could take them
unquoted.** That is one allowlist, `[^\w@%+=:,./-]`, with Unicode `\w`, so
æøå pass. This reverses the same day's first version, which refused only
`{`, `}`, `"` and `\` and let a space through. Quoting `{log}` made the
Snakefile correct. The rerun on thylakoid with `--output 'efm fixed'` then
failed three tools *of their own accord*. GTDB-Tk refuses a genome path with
a space ("unsupported by downstream applications"). CheckM2's prodigal call
ran `sh: cannot create /…/efm`: without that directory already there, it
would have written a stray *file*. Panaroo runs cd-hit with `shell=True` on
the unquoted path. The same holds for a quote, `$`, `&` or any other shell
metacharacter, so a denylist of the characters *we* mishandle was the wrong
boundary. Braces also fail DAG construction (`out{x}dir` dies with `'x'`).
The refusal runs first in `main()`, because the first version fired after
`--demo` had already unpacked into `a{b}/`. The rejected alternative is
making every generated path relative to Snakemake's working directory, which
would let the output path hold anything. It is a refactor of `Context`, and
it cannot help `--databases`. Revisit it only if someone needs a path like
that.

**snp-dists and FastTree read `core_gene_alignment_filtered.aln`.** It is the
file Panaroo's own documentation calls "recommended for building core genome
phylogenies" (`docs/gettingstarted/output.md`, checked today). It drops each
core gene whose alignment entropy is a Tukey outlier (`generate_output.py` in
panaroo 1.8.0, read today). Until now the unfiltered file was used, and
nothing recorded that as a choice. On seven *S. aureus* (2026-09-02) the
switch cut pairwise SNPs 20–60% and branch lengths 26–71%, with the topology
unchanged. Both tools move together so that the matrix and the tree describe
one alignment. The guidance says so, and that counts from runs up to 3.4.0 are
not comparable. **This changes results. It was implemented on Carl's
instruction to implement the plan, which recommended it.** To revert, point
three lines of `catalogue.py` back at the unfiltered file.

**Measured after the switch, on the four *E. faecium* test genomes:**
68–81% fewer SNPs from 13% less alignment, and the closest pair changed
(SRR24–E8202, 8,907 → 1,699, went from most distant to closest). That is a
bigger move than the *S. aureus* figures the plan relied on. It does not
argue against the switch: those differences are concentrated in genes
Panaroo's own filter flags. But it is why the guidance now carries both
measurements, and why an old run's matrix must not be compared with a new
one's.

**`_profile_argv` takes `deploy` as its own argument.** "No prefix" and "do
not deploy" had been encoded as the same `None`.

**A test now hands a generated Snakefile to Snakemake**, over a plain path
and a spaced one, and asserts per-rule job counts derived from the catalogue.
CI installs `snakemake>=9,<10` for it, which also un-skips the two
`runner.run()` tests. Until now no Snakemake process had ever started on CI.

**Not done: every declared output checked three times at the end of a
run.** It is unmeasured, and a refactor across three modules, so it waits for
a measurement. On 2026-09-25 Carl decided it stays out of 3.5.0. The entry in
STATUS.md's *Known broken* has the count (2,411 `exists()` calls a pass for
300 genomes) and what would justify fixing it.

## 2026-10-09 — the path allowlist narrows to `_ . / -`, and 3.5.0 over 3.4.1

**`--output` and `--databases` may hold letters, digits and `_ . / -` only**
(`[^\w./-]`), not 2026-09-24's `_ @ % + = : , . / -`. That reverses part of
the entry above. The 2026-09-25 review ran `--output 'kørsel+a=b,c:d@e%f'` on
thylakoid and got 27 of 31 steps: Panaroo raises on a `,` in a GFF path,
because it writes paths into `gene_data.csv`. "What a shell can take
unquoted" was the wrong boundary for the same reason the first denylist was:
a tool can refuse something the shell accepts. `+ = : @ %` were dropped too,
not because they failed but because they never reached Panaroo, snp-dists or
FastTree in that run. The set that is left has run 31 of 31
(`kørsel-2026.09_x`). Add a character back only after a full run with it.

**`--setup` no longer checks `--output`.** It builds in a temporary directory
and never touches the output, and the default output sits in the current
directory, so the check refused `--setup` from any spaced path for nothing.

**Ship the SCIP ceiling as 3.5.0, not a 3.4.1 hotfix.** Issue #156 prompted a
fresh `--setup` of the published 3.4.0 on 2026-10-08, and its carveme is still
broken. A hotfix could have been tagged that day. Carl chose 3.5.0 because
bioconda's wait is the same either way, and a 3.4.1 tag would have blocked
the 3.5.0 tag until its bioconda PR merged.

**A weekly workflow builds and runs every tool environment.** That is
`.github/workflows/environments.yaml` with `tests/environments/check.py`, and
Carl asked for it. It builds, not just solves, because the carveme break solved
cleanly. For carveme it carves *E. coli* K-12 from CarveMe's bundled proteome
through `carve_scip.py` and requires `biosynthesis.py` to give the calibrated
29 of 30. On thylakoid on 2026-10-09 the check failed the published 3.4.0's
carveme with `No solver available.`. It passed a fresh build from the pinned
file (scip 10.0.3, solve 7.6 s, 29 of 30) in 25 s. Every other tool gets only
a version call. That catches a library that will not load, not a crash on real
input. The rejected alternative was having `comparem2 --setup` run the same
checks. It would tell a user at install time, but it moves test code into the
package and lengthens setup. Revisit it if users keep meeting broken
environments between releases.

**Panaroo runs with `--remove-invalid-genes`, and `--set` reaches every
tool.** Both come from issue #156. The diagnosis and reproduction are in
`notes/ISSUE156_2026-10-09.md`, by a parallel session. Bakta writes a
selenoprotein as one CDS read through its TGA. Panaroo reads that TGA as a
premature stop and, without the flag, aborts the whole run. On thylakoid,
*E. coli* K-12 + O157 Sakai exited 1 in 1 s without it and 0 with it, with 6
genes dropped. The flag cannot change a run that already succeeds: in panaroo
1.8.0's `prokka.py` all three of its uses turn a raise into a skip, so a set
with no invalid gene is untouched. The rejected alternative was leaving it to
`--set`, and that is where the second defect was: seven of fourteen command
lambdas (seqkit, checkm2, gtdbtk, mlst, panaroo, snp-dists, fasttree) never
spliced `c.args()`, so `--set` for them was accepted and silently ignored.
The docs promised it worked for every tool, so the code was changed to match,
not the docs. The splice comes before each tool's positional inputs, so with
no overrides every command line is unchanged. A parametrised test now probes
all fourteen.

**A re-run of panaroo into an existing output directory failed, and `Tool.pre`
exists to fix it.** This is in 3.4.0 too, and nobody had noticed. Re-running
the showcase on GenomeDK after the flag change failed panaroo in 1 m 44 s:
`Found an existing gene-alignment resume manifest … Re-run with --resume`.
Panaroo 1.8.0 writes `alignment_resume_state.json` on every run, finished or
not, and refuses to start while it exists. Snakemake removes only the declared
outputs before a re-run. So adding a genome, changing a panaroo `--set`, or
upgrading across a change to the rule broke panaroo, snp-dists and FastTree.
3.5.0 changes that rule twice, so every user resuming a 3.4.0 directory would
have hit it. The fix is a step before the command that deletes the four paths
panaroo's message names. Rejected: `--resume`, which continues an alignment
made from a different genome set. Also rejected: declaring the whole
directory as the output, which would change what completion and the report
read. `pre` mirrors `post` and has one user, and the existing test now holds
it to that.

## 2026-10-09 — a queued job is retried once (after v3.5.0)

Carl's decision, after the 3.5.0 showcase lost its pangenome branch to one
bakta job on one bad node (STATUS.md, *The 3.5.0 release check, on
GenomeDK*). Under a profile, `runner.queue_retries` sets Snakemake's
`retries` to 1 after Snakemake's own parser has read the profile, so a
profile's own `retries:` stands. The cost is that a profile's explicit
`retries: 0` reads the same as no setting, and is overridden. Rejected:
passing `--retries 1` on the command line, or a per-rule `retries:`
directive. Both override the profile, so a site profile's `retries: 3`
would silently become 1. Local runs get no retry: on this machine a failure
is the input's, and a retry only doubles the wait for it. Committed after
the v3.5.0 tag, so it ships in the next release.

## 2026-10-12 — the weekly workflow also runs the pipeline, on the demo

The environment check builds each environment with conda directly and never
goes through Snakemake. So the generated rules, Snakemake's own deployment and
re-runs had no automatic check, and that is where this release's
panaroo re-run failure lived. Carl chose tier 1 of two: `comparem2 --demo` in
the weekly workflow, then the same command again, which must print `Nothing to
be done`. The checks are the report's "4 of 4", identical seqkit tables for the
planted pair, 100.00% skani ANI, and a zero-distance mashtree cherry. The tools
took 4 s on thylakoid; the cost is two environment builds, estimated at 6–8
minutes a week on a free runner. Deferred, tier 2: the pangenome branch
(Bakta light, 1.3 GB, plus panaroo, snp-dists and FastTree on the demo
plasmids). It waits for a check that the plasmids give panaroo a non-empty
core. CarveMe stays out of it either way: a small proteome can hit the 600 s
solver ceiling (*M. genitalium* took 275 s), and the environment check already
carves *E. coli*.

## 2026-10-12 — 3.5.1 puts back 3.4.0's two log lines, before 3.5.0 ships

Carl's decision, on the morning 3.5.0's bump PR (#70113) was due to merge
itself. 3.5.0 replaced `mkdir -p $(dirname {log})` and `exec > {log} 2>&1`
with `exec > {log:q} 2>&1` in all eighteen rules (2026-09-24, above).
Snakemake's `code` trigger, on by default and never turned off here, compares
`rule.shellcmd`. So in an output directory 3.4.0 had used, 3.5.0 re-runs every
completed job, and fetches GTDB again (60.8 GB) where that directory had
downloaded it. If that refetch fails, Snakemake deletes the shared
`gtdb/.fetched` marker, so every other output directory sees GTDB as missing.
The pre-release code review reproduced both against a fake `curl`. New
installs were unaffected, and 3.5.0 was the first v3 release to touch those
lines: 3.2.1→3.3.0 and 3.3.0→3.4.0 left them alone.

The quoting bought nothing in 3.5.0 either. `cli.refuse_unsafe` already
refuses any `--output` or `--databases` a shell would split. The lines are now
`snakefile.LOG_LINES`, frozen at 3.4.0's text, and a test spells them out.
With the 3.4.0, 3.5.0 and 3.5.1 sources rendered with the same arguments,
**3.5.0 differs from 3.4.0 in all 18 rules' shell text, and 3.5.1 in seven.**
Four of those seven are changes meant to reach old results: panaroo
(`--remove-invalid-genes`, the stale-manifest step), snp-dists and FastTree
(the filtered alignment), and checkm2 (`--force`, below). The other three,
carveme, biosynthesis and gtdbtk,
embed the absolute path of the installed package or its Python. They differ
only when that path does, as after an environment moves to a new Python minor
version. That was already true of 3.4.0 and is not addressed here.

Rejected: shipping 3.5.0 with a release note, which makes every upgrading user
pay for a cosmetic change. Dropping `code` from the re-run triggers, which
would also stop real fixes reaching old results, such as the filtered
alignment above. That is a design change, not a release fix. Holding the PR,
which restarts the three-day clock for nothing that 3.5.1 cannot do. 3.5.1 is
cut from master, so it also carries the one retry for a queued job
(2026-10-09, above).

## 2026-10-12 — checkm2 runs with `--force`

Found by the 3.5.0 upgrade check on thylakoid, and older than 3.5.0. CheckM2
refuses an output directory that is not empty: `ERROR: Output directory must
be empty … Use --force`. Snakemake deletes only the declared
`quality_report.tsv` before a re-run, not the protein and DIAMOND files beside
it. So any re-run of checkm2 failed, and adding a genome to a finished run is
the common one: E8202 and SRR24, then the same plus 116_2, failed checkm2 in
4 s. The command line is unchanged since 3.0.0, so every v3 release has this.
`--force` is CheckM2's own answer: it empties the output directory and nothing
else (`fileManager.py`, read in the 1.1.0 build), and the rule's log lives in
`logs/`, outside it. Rejected: a `Tool.pre` step deleting the directory, as
panaroo has. That would hold a list of CheckM2's internal files that the flag
already knows. The cost is one checkm2 re-run on upgrade, because its shell
text changes, and that re-run is what the flag makes succeed.

## 2026-10-12 — quitting the interface acts on the key, and tells Snakemake to stop scheduling

Found by the 3.5.0 release check on thylakoid. The quit dialog's promises did
not hold. Under `s`, the jobs stopped 58 s after the key and a new bakta
started in between. Under `y` ("Nothing further starts"), a new bakta started
two minutes after the key and the terminal stayed held for about 3¾ minutes.
The cause was that `App.run()` joins the thread worker on the way out, and
the worker sat in `events.get()` until Snakemake's next event, which is the
end of the running job. Meanwhile Snakemake's thread kept scheduling, and an
ordinary exit then waited on its non-daemon job threads.

Three changes. `run()` takes a `stop` event and polls, so the stream ends
within 0.25 s of a quit. Pressing either key calls
`JobScheduler.exit_gracefully`, Snakemake's own SIGTERM handler, which was
never installed because the scheduler is off the main thread. After that,
nothing new is scheduled, and once its jobs are gone Snakemake releases its
lock. And `tui.launch()` ends the process with `os._exit` if Snakemake's
thread is still alive after departure, which is the only way to give the
terminal back while a job `y` left running is going.

The cost: a job `y` leaves running still finishes, but Snakemake has gone and
does not record it, so the next run does it again. That is the behaviour the
dialog was designed around: its docstring's probe "survived its parent and
finished its work". In practice, the held terminal had bought the record
instead, at the price of a job started after the key. The
scheduler is found with `gc`, because neither route into Snakemake hands one
back. Rejected: changing the dialog's text to match the old behaviour. "A new
job may start, and the terminal stays yours until the current one ends" is
not something a user who pressed quit wants to be told. Also rejected:
injecting `KeyboardInterrupt` into Snakemake's thread, which reaches
`executor.cancel()` and, for a local run, waits for the running jobs.

## 2026-10-12 — `--tui` exits with the run's status

Found by the 3.5.0 release check: `--until seqkit --set seqkit--bogus-flag=1`
under `--tui` showed "Nothing ran. Failed: seqkit." and exited 0, because
`cli.py`'s `--tui` branch returned 0 unconditionally. Without `--tui` the same
command exits 1. Now `launch()` returns `tui.exit_status()`. That is 1 when the
last run had a failed job or an error from Snakemake, which is how the command
line counts it. Leaving mid-run gives 130, the code a command line interrupted
by Ctrl-C returns, and Textual's own code for a crashed app overrides both.
Only the last run counts, because a session can run several.

## 2026-10-12 — `--tui` refuses a Snakemake older than 9.14.0

From the 3.5.0 code review. The recipe allows `snakemake-minimal >=9,<10`,
but `snakemake.logging.get_event` arrived in 9.14.0 (9.13.7 has none).
Without it `_Capture` drops every record, so on 9.0–9.13 a run under `--tui`
showed no job at all and ended "Nothing ran". The command line does not read
events and is unaffected. Raising the recipe's floor is the real fix, but it
means a hand-written bioconda PR, and this one was due to merge itself the
same evening. So `runner.events_unavailable()` checks for the function rather
than a version number, and the CLI refuses `--tui` with one sentence naming
both versions. Checked against real 9.13.7 (refused, exit 1) and 9.14.0
(passes). A fresh install resolves 9.22 or 9.27 today, so this is for an
environment pinned older.

## 2026-10-12 — GTDB-Tk starts every run from an empty directory

Found while checking that the checkm2 fix was the whole story, and also in
every v3 release. Two genomes classified in 55 s. Adding a third to the same
run failed after 676 s. GTDB-Tk logged "The ani_screen step has already been
completed, we load existing results", so the third genome was never
ANI-screened and went to pplacer. pplacer's class-level tree then asked for
132 GB on 125 GB. With the memory, it would still have been classified by a
different method than if it had been there from the start. A `Tool.pre` step
now removes `gtdbtk/` before the command; the batchfile and the log live
outside it. That also stops a stale `*.ar53.summary.tsv` from being merged
into a run with no archaea. The cost is GTDB-Tk's own resume after a crash,
which is the mechanism that was wrong here. Rejected: a GTDB-Tk flag, since
2.7.2 has none that makes it ignore earlier results, and deleting only
`classify/ani_screen`, which would keep a list of GTDB-Tk's internals.

## 2026-10-12 — the queued-job retry reaches the plain CLI

`queue_retries()` (2026-10-09, above) was applied only where the TUI calls
Snakemake's parser in-process. The plain CLI hands Snakemake a command line,
so on GenomeDK a failing SLURM job under `comparem2 --profile slurm` failed
once and the run shut down, while `--help` and `docs/20 usage.md` promised a
retry. `runner.queue_retries_flag()` now runs the same parser over the CLI's
own argv and appends `--retries 1` only when the profile left `retries`
unset, so the two paths make one decision in one place. Rejected: reading
`retries:` out of the profile's `config.yaml` by hand, which is a second
spelling of Snakemake's profile lookup (names, XDG dirs, `$SNAKEMAKE_PROFILE`)
and would drift from it.

## 2026-10-12 — Ctrl-C waits for Snakemake, and a locked directory is refused

On a plain CLI run, Ctrl-C printed a `KeyboardInterrupt` traceback and left
the Snakemake lock. CPython's `subprocess.run` SIGKILLs its child 0.25 s after
a SIGINT, while Snakemake, which took the same SIGINT from the terminal, was
still cancelling. On GenomeDK all 13 jobs were cancelled, but the next run
died on `LockException` and still rendered a report saying "some tools
failed". `cli.run_snakemake()` now waits for the child however long it takes,
forwards the SIGINT only when the terminal did not already deliver it, prints
one line and exits 130 with no report. A directory with lock files is refused
up front with the `--unlock` command, because Snakemake's refusal arrives as
an exit code that is indistinguishable from a failed tool. Rejected: a
timeout after which the child is killed anyway. That timeout is the bug, and
a user who wants Snakemake gone has `kill`. Present since 3.0.0.

## 2026-10-12 — a directory named as an assembly is refused

`cli.py` checked only `exists()`, so `comparem2 batch/` linked the folder in
as `samples/batch/batch.fna` and every tool failed on it. The TUI had grown a
`directory` label for this instead. Naming a folder is the natural slip now
that a bare `comparem2` reads the directory it is typed in, so the CLI refuses
it before anything is written, and the label, which nothing can now reach, is
gone. `discover()` already skipped folders.

## 2026-10-12 — `--report-only` over nothing is an error

It wrote an empty report, fired `--on-report` on it, and printed "to download:
… (62.5 GB)" for a command that fetches nothing. It now follows the rule a
failed run already follows, that a report describing no results is worse than
no report: `nothing to report`, exit 1, no hook. The download line is never
printed under `--report-only`.

## 2026-10-12 — off Linux, nothing is deployed

On macOS `--demo` got 14 s into a conda solve and died on an
"unsatisfiable" naming panaroo and prokka, which the demo does not use.
The docs said Linux only; the program did not. `main()` now refuses, before
`--demo` unpacks or `--setup` builds, on any platform that is not Linux,
and lets `--dry-run`, `--report-only` and `--unlock` through because they
deploy nothing. linux-aarch64 is not refused: some tools run there
(STATUS.md, *Environments*), and which ones is a per-tool question this check
cannot answer.

## 2026-10-26 — TensorFlow gets a ceiling, `<2.19`, in `checkm2`

The weekly environments run failed on checkm2 the week its runner moved to
Ubuntu 26.04. conda-forge's x86-64 TensorFlow 2.19 builds link
`libtensorflow_cc.so.2` asking for an executable stack, glibc 2.41 and later
refuse to `dlopen` one, and `checkm2 --version` died on import. The solve was
the same as the green week before; the host was not. Users get the same on
Debian 13 and Ubuntu 25.04 on. Numbers in STATUS.md, *Broken in 3.5.1, fixed in 3.5.2*.

**`conda-forge::tensorflow>=2.17,<2.19` in `CHECKM2_ENV`.** 2.18 is the newest
release below the bad builds that checkm2 1.1.0 accepts, it has an aarch64
build where 2.17 has none, and checkm2's `quality_report.tsv` was
byte-identical on 2.17, 2.18 and 2.19.1 on thylakoid. A changed environment
file is a new environment hash, so an upgraded install rebuilds checkm2 on its
next run and nobody has to delete anything. `check.py` now also loads
CheckM2's three models and predicts once, because `--version` loads none of
them and the ceiling moves keras, numpy and scikit-learn along with TensorFlow.

Rejected:

- **Pinning the runner to `ubuntu-24.04`.** CI green, users broken. The runner
  drifting forward is what found this.
- **`GLIBC_TUNABLES=glibc.rtld.execstack=2`.** The value that covers a
  `dlopen`ed library arrived in glibc 2.42 (its NEWS); Debian 13 ships 2.41.
  It also switches the protection off for the whole process instead of
  avoiding the one library that needs it.
- **`patchelf --clear-execstack` after deployment.** Works on any glibc and
  keeps 2.19, but edits a vendor binary in place and needs a post-deploy hook
  that `check.py` would have to replicate. Kept as the fallback if 2.18 stops
  solving.

**When it goes.** 2.21.0's builds are clean, but checkm2's bioconda recipe
stops at `<2.20` (widened from `2.17.*` on 2026-10-04, bioconda-recipes#69866,
which is how 2.19 got in). Lift the ceiling when checkm2 admits a clean
release above 2.19 and a real run has used it. Upstream, the TensorFlow
problem is conda-forge/tensorflow-feedstock#455, open since 2025-10-23; neither
2.19's nor 2.21's build script sets `-z noexecstack`, so 2.21 being clean is
not a guarantee for 2.22.

**And CheckM2's DIAMOND pin is gone, which was why `checkm2` was split out on
2026-09-01.** The same 2026-10-04 rebuild accepts `diamond >=2.1.11`; the
thylakoid comparison had 2.1.11 in one environment and 2.2.8 in the other, with
identical output. It stays split anyway: it is the TensorFlow stack, now behind
a ceiling, and merging it into `annotation` would put bakta and amrfinder
behind that ceiling too. A co-solve has not been tried. `DESIGN.md`, the
catalogue comment and `docs/10 installation.md` said the pin still held, and
`DESIGN.md` still described two environments and a `main`; all corrected.

## 2026-10-26 — 3.5.2 ships the ceiling alone

Cut as soon as it was verified rather than held for anything else, because
3.5.1 installs a checkm2 that cannot start on every new distribution. master
carried no code change since v3.5.1, so 3.5.2 is 3.5.1 plus the ceiling.

Upgrading re-runs checkm2 in an existing output directory: Snakemake's
software-environment trigger sees the changed file. Accepted, unlike 3.5.0's
re-run of everything: it is one tool, the environment really did change, the
result is byte-identical, and the whole upgraded run took 76 s for four
genomes on thylakoid, the new environment's build included. No database is fetched again. Release check in STATUS.md.

## 2026-10-27 — GTDB-Tk gets a weekly CI job, against a trimmed database

The real reference package is 60.8 GB and a free runner has about 14 GB of
disk, so GTDB-Tk was the one tool no CI could run. But the four test genomes
are all classified by the ANI screen, and GTDB-Tk 2.7 skips identify and align
when every genome is (read in `main.py`, then seen in the log). So a package
that keeps only what that path reads — everything but `msa/`, `pplacer/`,
`split/`, with the skani database cut to five species representatives — gives
the same answer in all 20 summary columns, at 40 MB. `gtdb_mock.sh` builds it;
it is a release asset rather than a file in the repository, because it is
derived GTDB data that only CI should ever download.

**Why it should not raise false alarms.** The package is frozen; a failure
means GTDB-Tk, skani or the pipeline moved. The two likeliest moves — a
GTDB-Tk that no longer accepts r232 (2.7.2 lists exactly one compatible
release), and a skani that cannot read 0.3-format sketches — break a user
holding the real r232 just the same. The one false alarm it can raise is a
GTDB-Tk that starts checking for a file the package leaves out, and that error
names the file.

**What it does not cover**, and must not be read as covering: prodigal, hmmer
and pplacer. A genome skani cannot place takes GTDB-Tk to the files this
package does not have. A pruned pplacer reference package was considered and
not tried: it means pruning and refitting the decorated backbone and
class-level trees and keeping the RED tables consistent with them, the real
class-level tree asked for 132 GB on thylakoid, and pplacer is pinned to one
build that has not moved.

## 2026-11-07 — AMRFinder's database moves under `--databases`

Recorded as impossible since 2026-09-02, on the strength of `amrfinder -u -d
<dir>` refusing with *"only operates on the default database directory"*. That
was true of the wrong binary. The package also ships `amrfinder_update`, whose
`-d DATABASE_DIR` is documented as "Directory for all versions of AMRFinder
databases": it writes `<dir>/<version>/`, indexes it with the tool's own BLAST
and HMMER, and points `<dir>/latest` at it. `amrfinder -d <dir>/latest` then
reads it. Nobody had read `amrfinder_update --help`.

What the old arrangement cost: the 245 MB lived in the `annotation`
environment and was fetched again whenever that environment was rebuilt; the
readiness stamp had to live in each run's output directory, so every new output
directory fetched it again too; `Database.out_of_tree` existed for this one
database; and bakta and amrfinder could never be regrouped into different
environments (DESIGN.md). All of that is gone, `out_of_tree` and
`marker_root` with it. `ready_path` takes only the database root now.

**The stamp, not `latest/version.txt`.** The updater makes the `latest` symlink
after the download and before indexing, measured about 2 s ahead of the last
BLAST index file. A real file would call an interrupted fetch ready, so the
rule touches `amrfinder/.fetched` after the updater exits 0.

**Verified on thylakoid**, 4.2.7: output byte-identical to the in-prefix
database's on 116_2 (8 lines), across database versions 2026-08-07.1 and
2026-10-29.1; then `--until amrfinder` through the pipeline into an empty
databases root, the duplicate pair identical, AMRFinder's log naming the new
database directory, and a second run with nothing to do. Upgrading costs one
24 s fetch and an AMRFinder re-run, seconds a genome, because the rule's input
and command line both changed. Accepted, like 3.5.2's checkm2 re-run: it is one
cheap tool and the database path really did change.

## 2026-11-07 — the end of a run walks the output tree once

`tools.completions()` returns `{tool: Completion}` for a closure, and
`any_outputs_exist` and `render_report` take it as `found=`. The TUI computes it
in the worker after the event stream ends and hands it to `settle`, so the walk
that used to run on the UI thread, three times in a row, now runs once and off
it. The CLI shares one walk between its two readers the same way. Nothing writes
to the directory between those reads, so the answers are the ones three walks
gave. Both readers still walk for themselves when not handed a map, so no other
caller had to change.

## 2026-11-08 — the quit dialog counts jobs, and `s` releases the lock

Both found by the first run of the TUI under SLURM, on GenomeDK (STATUS.md,
*The TUI under SLURM, and `s`*).

**Jobs, not rows.** The dialog said "1 job started" over four running bakta
jobs, because it counted table rows in the `running` state. It is the screen on
which the user decides whether to cancel, so the number is the point of it. The
TUI now keeps the ids of jobs that started and have not finished or failed, and
the dialog shows that count, never fewer than the running rows.

**`s` releases a lock that survives it.** 2026-10-12 made `departure()` read the
lock from disk instead of asserting it, because locally Snakemake's own cleanup
usually removed it within `SETTLE` (3 of 3 on thylakoid). Under SLURM it never
does: Snakemake learns its jobs are gone at its next poll of the queue, after
`SETTLE`, and `launch()` then ends the process. So every `s` printed a
`--unlock` command for a lock nothing could still hold. Under `s` the queue is
cancelled, the tree is stopped and the process is about to exit, and a second
run cannot have taken the lock because a locked directory is refused. So the
lock is stale by construction, and `departure()` releases it through `unlock()`,
the same call `u` and `--unlock` make. Only if that fails is the user sent to
`--unlock`. `y` is unchanged: that run's jobs are alive, and its lock is
reported, not released.

## 2026-11-09 — the docs get a dark mode, on the theme they already use

The site had none: the built-in `readthedocs` theme is light-only and has no
toggle. Two routes were weighed. Material for MkDocs has a built-in toggle
(`palette`, `scheme: slate`), but it is a theme migration: `overrides/main.html`
redefines a block only this theme has, and `extra.css` would need re-checking
against new markup. The other route is a `prefers-color-scheme: dark` block in
`docs/assets/extra.css`, which keeps the site exactly as it is in light mode,
and that is what went in.

**It follows the system setting; there is no toggle.** A toggle needs script
and a stored preference; the report has neither, and it follows the system the
same way. **The colours are the report's dark palette** (`report.py`, `CSS`), so
the docs and the report a reader opens from them match.

**There is no variable to flip.** theme.css and theme_extra.css set literal
colours, so the block re-states each one the docs actually use: page, sidebar,
tables, admonitions, code, search fields, and the previous/next buttons, which
the theme sets with `!important`. A mkdocs upgrade that renames a selector lets
the light colour through in that one place and fails nothing, so after one,
build and look at a page with a table, an admonition and a code block.

**Code highlighting is a second stylesheet, not more rules.** The
`extrahead` block in `overrides/main.html` loads highlight.js's `github-dark`
under the same media query, after the theme's `github`, at the same version
base.html pins (11.8.0). The homepage hero uses `<picture>` to switch to
`comparem2-logo-dark.svg`, as the README already did. The sidebar wordmark
needs nothing: it sits on the blue header in both modes.

Checked by building with `mkdocs build --strict` (clean) and screenshotting
headless Chromium with the dark preference forced: the home page, Installation
(warning and danger admonitions, a table, highlighted code) and the same page
in light mode, unchanged.

## 2026-11-09 — MkDocs stays, below 2.0

Weighed whether the docs should move to another framework, and decided they
should not: ten pages, the built-in `readthedocs` theme, one template override,
`extra.css`, `markdown_include` and `admonition`. Nothing there needs more than
MkDocs 1.6.1 provides. 1.6.1 is from August 2024 and nothing newer in the 1.x
line has been released, but a static site generator that still builds this site
correctly does not need releases, and `--strict` says when it stops doing so.

**What did need doing was a ceiling, `mkdocs<2`.** `docs/requirements.txt` was
`mkdocs>=1.6`, floors only (see *The docs requirements are floors, not a lock*).
MkDocs 2.0 is on PyPI as pre-releases since 2026-08-28 (`2.0.dev6` on
2026-09-15), and it is a rewrite: a single module, one built-in template, no
theme choice, no plugins, and three fixed Markdown extensions. Run against this
repository, `2.0.dev6` stops at once with
`Exception: Found mkdocs.yml config, but mkdocs 2.0 pre-release is installed`.
pip skips pre-releases, so nothing is broken today. The first Read the Docs
build after a final 2.0 would have failed. Same reasoning as `scip<10.1` and
`tensorflow<2.19`: lift it by migrating, not because a solve accepts it.

**And CI builds the site now.** `unit.yaml` checked that the generated pages
were current but never ran `mkdocs build`, so a broken docs build would have
shown up only on Read the Docs. A `mkdocs build --strict` step on the 3.13 leg
installs `docs/requirements.txt` and builds. Checked locally with
`mkdocs>=1.6,<2` (1.6.1) and `markdown-include` 0.8.1: clean. On Python 3.14,
markdown-include logs a `codecs.open()` DeprecationWarning, which `--strict`
does not count. That is the next thing to rot, not a failure yet.

Alternatives, not taken: Zensical (from the Material for MkDocs authors) reads
`mkdocs.yml` but targets the Material look, which would undo the dark mode just
added to this theme. Whether it supports `readthedocs` was not checked. MkDocs
2.0 would drop the theme, the includes and the admonitions. Sphinx and MyST are
more than ten pages need. Revisit if 1.6.1 stops building on a current Python
or Markdown.

## 2026-11-09 — the Danish cheat sheet leaves the menu

Carl asked for *Snydeark (dansk)* to be taken out of the site's menu. **This
partly reverses 2026-09-23**, which moved `CHEATSHEET.da.md` into
`docs/06 cheat sheet da.md` and added it to `mkdocs.yml`'s nav. Only the nav
entry is gone. The file stays where it is, MkDocs still builds it at
`/06 cheat sheet da/`, it is still in the search index, `README.md` still links
to it, and `docs/assets/CHEATSHEET.da.pdf` is untouched. MkDocs reports a page
left out of nav at INFO, so `mkdocs build --strict` stays clean. That was checked
with 1.6.1.

## 2026-11-09 — on-disk sizes are given in decimal GB

A documentation review found the database volume understated by 7 GB. The
download sizes are decimal GB, from `content-length`, and `human_bytes` prints
decimal. The on-disk sizes came from `du -h`, which counts in binary units and
rounds up, and the two sat in one table under one unit. The database root was
recorded as both "101 GB" and 107,812,346,055 bytes, which is 107.8 GB. So
"plan volumes around 101 GB" was 7 GB short.

Carl chose decimal GB everywhere. The root is now 107.8 GB, which is exact. GTDB
r232 on disk is about 101 GB: `du -h` printed 94G, which is at most 100.9 GB,
and the root's byte count pins it at 100.4–100.9. CheckM2 is about 3.1 GB and
Bakta light about 4.3 GB, both converted from `du -h` and marked approximate
until someone re-measures them with `du -sb`. **The environment sizes (1.4 GB,
55 MB and so on) were left alone**: they are "by `du`" with no flags recorded,
so their unit is not known, and converting them would be a guess. The same goes
for AMRFinder's 245 MB. The fetch deletes GTDB's tarball only after extracting
it, so `docs/` now also gives the peak while that happens, about 169 GB. That is
arithmetic from the fetch steps, not a measurement. Earlier entries in this file
keep the figures they were written with.

## 2026-11-09 — the recipe rule outlives its DIAMOND reason

DESIGN.md said the bioconda recipe could not list the tools because it "would
have to drop CheckM2 or Bakta". That stopped being true with checkm2's
2026-10-04 rebuild, which accepts DIAMOND >=2.1.11. **The rule stands** on the
two reasons that remain, as Carl confirmed. A recipe listing all fourteen is a
single co-solve, the shape that stopped solving on 2026-09-07, so one bad month
in bioconda would leave CompareM2 itself uninstallable. And it would pin the
tools in a second place, which is how `pixi.toml` drifted from `catalogue.py`
until 2026-09-03.

## 2026-11-09 — antiSMASH is a candidate again

**This reverses the reasoning of the first tool selection**, which dropped
antiSMASH because it pins `biopython 1.78` and `diamond 2.1.11` and "one
environment was judged worth more than one BGC caller". There has not been one
environment since 2026-09-07, and DESIGN.md allows a seventh for a dependency
set that conflicts with the rest. So the conflict no longer keeps it out, and
Carl moved it from *What CompareM2 deliberately does not do* to *Candidates*.
Nothing is added to the catalogue. Its databases are unmeasured, and that comes
first.

The same page said "Left out for the same reason" of eggNOG-mapper,
InterProScan, dbCAN, gapseq, IQ-TREE, clusterProfiler and Prokka. That sentence
had stopped being accurate before antiSMASH moved. The selection entry above
gives other reasons for those tools: *wide, not deep*, CarveMe over gapseq,
Prokka's package weight, R. The page now gives each tool's own reason. **IQ-TREE
has none recorded**, so the page only says that FastTree builds the core-genome
tree.

The same page also called two rules for a new tool "hard constraints": a
database size in bytes, and solving into an existing environment. Two shipped
databases are `size=None`, and DESIGN.md allows a seventh environment. The page
now matches DESIGN.md: a measured download size where there is a
`content-length`, otherwise declared unmeasured, and a new environment only for
a new ecosystem, with its reason written down.

## 2026-11-10 — the weekly environment check runs on arm too

**The goal is now full arm support, on Linux and on macOS** (Carl, 2026-11-10).
Nothing is supported yet. This is the first step: a check that says, every
week, how far off it is.

`build` in `environments.yaml` now runs on `ubuntu-26.04-arm` and
`macos-latest` (Apple silicon) as well as `ubuntu-latest`, and `demo` on the
two Linux runners. macOS gets no `demo` because `comparem2` refuses to start
there (2026-10-12, below); the environments are checked anyway, because that
check does not go through the CLI. Until today the only arm evidence was hand
runs on the laptop, each one stale the week after, because bioconda moves
underneath the environments. A solve on 2026-11-10 found a change nobody had
seen. bakta 1.12 needs `blast >=2.17`, and bioconda has no linux-aarch64 build
of that, so the solver falls back to bakta 1.11.4 with pyhmmer 0.12, and that
pair crashes on the first genome (STATUS.md, *linux-aarch64, end to end*).

**gtdbtk is left out of the arm builds rather than left failing.** Every
gtdbtk >=2.7 pins `pplacer 1.1.alpha19`, which is linux-64 only, until
bioconda-recipes#71426 is merged. A job everyone expects to be red teaches
everyone to ignore the workflow. So `gtdbtk-arm` inverts the test, on both
arm runners: it dry-runs the solve and fails when the solve *succeeds*, which
turns #71426 landing into a red run that says what to delete. It also
requires the failure to name pplacer alpha19, so a channel outage cannot pass
as "still blocked".

The lock artifacts are now named `<environment>-<os>-<arch>-lock`, because two
uploads with one name fail, and both arm runners report `ARM64`. The x86 names
changed with them, so comparing with a week before this one means matching
`basic-lock` against `basic-Linux-X64-lock`.

Rejected:

- **`ubuntu-24.04-arm`**, which is generally available where 26.04-arm is
  still a public preview (runner-images#14226). `ubuntu-latest` moves to 26.04
  this month (#14748). On 26.04 the two Linux jobs differ in architecture
  alone, and arm gets the newest glibc, which is what caught checkm2 on x86.
- **An arm `gtdbtk` job now.** It cannot get past building the environment.
  Add it on Linux arm when `gtdbtk-arm` goes red. On macOS, also wait for a
  GTDB-Tk release that carries #723.
- **Lifting the macOS refusal so `demo` can run there — not yet, rather than
  never.** Lifting it says macOS works, and nothing has run there through the
  pipeline. It is the next step once a run on the laptop under macOS has.

## 2026-11-10 — CheckM2 on macOS: what to do is paused, to see where CheckM1 goes

The first macOS pipeline run (STATUS.md, *macOS arm64, end to end*) failed
only at checkm2, on its name-mangled `mp.Process` targets under `spawn`.
Renaming four methods fixes it with thylakoid's numbers. What to do about it is
**deliberately undecided** (Carl, 2026-11-10), because the landscape around
CheckM moved this week, and the right answer depends on where it settles.

What was found, so it need not be looked up again:

- **CheckM2 is dormant, not dead.** Last commit 2025-03-20, release 1.1.0,
  55 open issues, most of them TensorFlow/Keras drift. The fix is open as
  chklovski/CheckM2#164 (2026-10-30), for #97 (2024-02). PyPI's `checkm2` is
  1.0.1 (2023).
- **CheckM1 is moving.** 82 commits in November 2026 after two years of
  almost none, three releases in three days, and 1.3.0 (2026-11-10) replaces
  pplacer with gPlace, results identical on 1,128 genomes. Its 2015 reference
  data will not be updated, by design (Ecogenomics/CheckM#219), and in 2024 its
  maintainer called v1 "largely deprecated" and pointed to v2 (#398).
- **gPlace bears on the GTDB-Tk blocker.** It reproduces pplacer's placements
  and ships linux-aarch64 wheels, no macOS build yet. GTDB-Tk #728 asks for it.
  If GTDB-Tk adopts it, the pplacer pin stops mattering on Linux arm.

The options weighed, and where each stands:

- **A bioconda recipe patch carrying #164.** Bioconda's guidelines allow it
  once the fix is upstream and linked. The only route reviewed by someone else.
  The 2026-10-04 rebuild (bioconda-recipes#69888) is *not* precedent for it:
  that changed dependency ranges, not CheckM2's code.
- **A maintained fork**, as an organisation (`<org>/CheckM2`), pooling fixes
  with predictions held byte-identical on reference genomes.
- **Rejected: our own channel, or pip from #164's commit.** Both ship code no
  one else has reviewed. pip only spares the hosting.
- **Rejected: replacing CheckM2 with CheckM1.** Its author says v2 is more
  accurate, its data is fixed at 2015, and 1.3.0 needs gPlace, which has no
  macOS build. **Running both, as GTDB has since R226 (2025-04-18), is still
  open**: two independent estimates, and a hedge on CheckM2's decay.

Not affected: Linux, which uses `fork` while the checkm2 environment stays
below Python 3.14. macOS stays refused regardless, until this is settled.

## 2026-11-11 — the logo becomes a contig ring, and the accent goes green

Carl was not happy with the mark of 2026-09-09: three left-aligned rows of
equal-height bars read as a list or "align text" icon before they read as
contigs. Asked for something "cool and simple" that kept the contig idea, he
chose among four contig arrangements and then, in a second round, ten palettes
and ten typefaces, both shown as a lockup on light and dark, the badge at 64,
32 and 16 px, the docs sidebar and the report heading. His pick, verbatim:
`ring original · Agar · Space Grotesk 700 · M2 by colour`.

**The mark** is one circular chromosome assembled from three contigs of
differing length; the break between last and first is wider than the other
two, so it reads as a C. Arcs `(50,158) (200,252) (294,320)` degrees clockwise
from three o'clock, radius 21, stroke 10, round caps, in the 64-unit box, the
long one in the accent. `make_logo.py` draws it as concept `ring` (now the
default); the losing `contigs` concept stays drawable. Two numbers are
judgement, not measurement: the lockup sets the ring's ink at **1.25× cap
height**, because a round shape at exactly cap height looks small beside flat
letters, and the badge draws it at **0.8** so the square keeps a margin. At
16 px the C still reads; checked on the rendered ICO, not assumed.

Known and kept: in the badge, the two short upper contigs and the long lower
one can read as a smiling face. "Flipped" and "turned" variants were offered
alongside; Carl chose the original orientation with them on screen.

**The wordmark is Space Grotesk Bold**, tracking −0.035 em, from google/fonts'
variable `SpaceGrotesk[wght].ttf` instanced at 700 inside the script (a static
Bold works too). Before switching, the toolchain was checked by re-running the
unchanged script with Inter 4.1's `Inter-SemiBold.otf`: byte-identical to the
committed SVGs, so the diff in these files is the new design and nothing else.
The font path is now `$LOGO_FONT`, not a hardcoded `/tmp`.

**`favicon.ico` is now written by `make_logo.py`**, from the badge rasterised
separately at 16, 32, 48, 64, 128 and 256 px — the same six sizes as the file
it replaces, which had been made by hand. Pillow joins the script's
requirements for it.

**Green is the accent everywhere, not only in the logo** — Carl's call, with
"logo and docs only" offered as the smaller option. "Agar": `#1d7a3e` accent
and `#7ccf8f` tint in light, `#6fdc8c` and `#2a8a4a` in dark, `#b6ecc3` for the
M2 and the minor contigs on green. Measured: accent on white 5.38:1 (the blue
was 5.42:1), white on the green bar 5.38:1 (5.42:1), `#b6ecc3` on it 4.04:1
(3.69:1), dark accent on `#161616` 10.59:1. In the report that is `--accent`,
`--tint`, the favicon, and the two figure fills that drew the accent as a
literal: the pangenome blocks and the overlap table's bars, now through a
module constant `ACCENT`. In the docs, both bars, the sidebar search border
(`#155e2f`), and links in both schemes; light-mode links were the theme's
`#2980b9` and now take the accent too, visited keeping the theme's purple.

**Two blues stay, on purpose.** The tree's cluster `PALETTE` is categorical,
not the accent: it already holds two greens (`#2f855a`, `#276749`), and turning
its blue green would put three near-identical greens in one legend. And
`#2f855a` is the *semantic* "good" colour of the CheckM2 and ANI columns. The
new accent sits **1.18:1** from it — indistinguishable — which is why `ACCENT`'s
comment says never to draw a status colour from it. The overlap table's neutral
bars and the quality table's "good" bars are now the same hue, and get away
with it only because they never share a table. If they ever do, one of them has to move, and it should not be the semantic one.

**`cheatsheet-print.css` and `CHEATSHEET.da.pdf` are still blue.** Rebuilding
the PDF needs pandoc and Chrome, neither on the machine this was done on, and
changing the CSS alone would leave it disagreeing with the PDF it describes.
Its header comment says so; switch both together.

> **Done 2027-01-01.** The sheet and the PDF are green, rebuilt together.

`docs/assets/example-report.html` was patched again, not re-rendered — the
method and the counts are in `STATUS.md`.

## 2026-11-11 — a solver that raises is a status, not a crash

Found in the day's biosynthesis review (STATUS.md, *biosynthesis review,
executed 2026-11-11*). `iAF692`, a curated archaeal model, makes SCIP give up
on 18 of its 818 LPs ("unresolved numerical troubles in LP"), and pyscipopt
raises a bare `Exception` from `optimize()`. Uncaught, that ended the rule, and
under Snakemake a failed rule is a genome with no section.

`_Probe._solve` now catches it. It counts `Error` like any other status that
is not `Optimal`, and prints the first message on stderr. `flux_from` reads it
as zero, and `growth_cell` as `error`. This is the 2026-09-10 rule applied to
one more case: a partial answer with the status reported is worth more than no
report.

**The solver is rebuilt after an error**, because reframed's `Solver.solve`
restores its temporary bounds with no `try/finally`. Measured, it is a
precaution rather than a repair. Every medium sets every bound any medium
touches, and on `iAF692` the outputs are identical with and without the
rebuild.

**Rejected: catching it around a whole verdict or medium.** One LP is the unit
that fails. Catching there keeps every other answer the model gives.

The report's note for a model unsolved on the complete medium gave one cause,
a maintenance floor. That explains `infeasible` and is false of `error`, so the
cause now follows the status.

## 2026-11-11 — the medium governs the exchanges; closing the other boundaries was tried and dropped

The review planned to make `medium_constraints` total. Every one-sided
reaction that is neither an `R_EX_*_e` exchange nor a drain would have its
supply direction shut, so that "exactly `compounds` available" held of any
model. The change was written, unit-tested and run on all 55 review models
before it was dropped.

**What it changed:**
- No verdict, in any of the 55.
- No table of any CarveMe draft, since no draft has such a reaction.
- The media table of three curated models, two of them for the worse:
  `iJN1463` and `iYS854` stopped growing on every medium, the complete one
  included.

Their sinks are not leaks. `SK_pqqA_kt_c`, `SK_apoACP_c` and `SK_2fe1s_c`
stand in for a peptide, a protein and a cluster the network has no way to
make, and the modellers put them there so that it could grow. Code cannot
tell those from a real leak, and neither could a list.

**It would not have fixed the leaks that exist, either.** The negative
controls (`upstream/biosynthesis_controls.py`) catch four curated models
making a panel compound from a medium that lacks one of its elements. Only
`iIT341`'s goes through a sink. `iYS854`, `iCN718` and `iCN900` keep theirs
with every sink shut, because the leak is an imbalanced reaction: `iYS854`'s
`SRK` creates a nitrogen, and `iCN900`'s `GLNSCP` a phosphate. No medium
closes that. The review had put `iYS854`'s leak down to its sinks, which was
an inference, and this run is what disproved it.

So the scope is written where it applies: `medium_constraints` says "exactly"
means through the exchanges. The instrument is committed, because it finds a
leak of either kind. If CarveMe ever emits a sink, the instrument's first run
on that draft is where it shows.

## 2026-11-11 — glucose has arrived when it is glucose 6-phosphate, too

The carbon half of `SOURCES` drained `glc__D_c`. A model whose only glucose
uptake is the phosphotransferase system never has free glucose in its
cytoplasm, since PTS hands it over as glucose 6-phosphate. The curated
*S. aureus* `iSB619` is one. It read `carbon` unreachable while making 25 of 30
panel compounds *de novo*, and the report's starved note would have put it
beside a claim that every compound fell at once.

`SOURCES` is now a `Source(element, compound, forms)`. Carbon is reached when
`glc__D_c` or `g6p_c` is. g6p is also where a permease's glucose goes next,
by hexokinase, so the pair covers both routes measured. The test pins the
compound itself as the first form, so the original meaning is kept and an
extra form has to be argued for in the comment.

**Rejected: pyruvate as the one probe.** Every glucose route reaches it, and
so it would cover the periplasmic route too. But it is downstream: a model
could fail to reach pyruvate and still make compounds from glucose, and then
the note's claim that a starved model builds nothing would be false. The
first cytoplasmic forms keep that claim true.

**Left uncovered, on purpose: glucose oxidised in the periplasm** and taken up
as gluconate, which enters at 6-phosphogluconate. No measured model depends on
it. The comment says so, which is where the next case will be noticed.

**The starved note no longer picks a cause.** It said a starved row was "a
property of the reconstruction and not of the organism". That is true of the
four pneumococci that lost `NH4tpp`. It is not clearly true of the six
Methanoflorens drafts: they make nothing from CO2 and H2 or from acetate
either, and methanogens do not live on glucose. Measured 2026-11-11 by
swapping M9's carbon source. The note now says the column says nothing about
the genome, and that the grid cannot tell organism from draft. It also names
a model with no solution on M9 at all, such as `iNF517`. That model read
`no route` for every compound, with nothing beside the count to say why.

## 2026-11-11 — the report reads the biosynthesis tables by column name

The closest-medium note was meant for "a model that grew on nothing", and its
sentence said so. It took any model with a medium it had failed on. Rendered
from the review's real tables it listed 16 models that grow, the 1.5.0
*E. coli* draft (4.83 h⁻¹ on LB) and five of the six benchmark drafts among
them, each for failing anaerobically. Any strict aerobe would be listed too.
The unit tests had a model that failed everything and one that grew
everywhere, and no model in between.

The cause was structural. "Did this model grow" was worked out once, inline,
for the summary sentence, and the note never asked. Both tables were read by
column index: `raw(sample, medium, 6)`, `len(row) > 5`, and `cell(s, m, 3)`,
spread through the section.

- `_read_named` reads a TSV by the file's own header. A table written before a
  column existed, or one a rule is still writing, simply lacks that key. It is
  the one place the section reads defensively.
- `_read_media` returns a `_MediumRow` per medium, and `_read_panel` returns
  the verdicts and rescuers.
- `_grew` is the one test of whether a model grew. The summary sentence counts
  with it and `_closest_note` skips with it, so the two cannot disagree again.
- The table's columns come from `biosynthesis.REFERENCE_MEDIA`, so a medium
  added there without a label fails at import.

The starved note's reason for a model with no solution on M9 is the
infeasibility alone. Every probe fails on such a medium, the source check
with it, so the unreachable elements it reports are not a second reason.

## 2026-11-11 — the calibration is a table of expected answers, not a count

The panel's calibration was "29 of 30, the same for the curated `iML1515` and
for CarveMe drafts of five prototrophs". The day's review re-carved the same
five through `carve_scip.py`, which is the pipeline's own path. They gave
29, 29, 28, 28 and 27. The 2026-09-10 figure had used CarveMe's bundled 1.5.0
drafts for *P. aeruginosa*, *S. oneidensis* and *R. solanacearum*, and carved
only *E. coli* and *B. subtilis*.

Two of the three lower figures are **right**. *P. aeruginosa* and
*R. solanacearum* annotate no menaquinone-pathway gene, only the `UbiE`
methyltransferase that ubiquinone synthesis shares, so menaquinone-8 should
not come out *de novo*. Ubiquinone-9 is *P. aeruginosa*'s major quinone (Vo et
al. 2020, J Biol Chem, PMC7335794). The 1.5.0 drafts that scored them 29 were
the wrong ones. A count would have kept saying 29 is the target.

So `upstream/panel_calibration.py` now holds what each bundled genome should
*not* make, each with a reason, and reports departures both ways:
- false dependencies: not *de novo*, and not expected;
- false prototrophy: expected, yet *de novo*.

*M. genitalium* stays as the negative control. Today it reports one departure,
*S. oneidensis* proline, which is untraced.
`tests/environments/check.py` compares *E. coli*'s misses as a set,
`{adocbl}`, rather than counting to 29. A draft that lost one compound and
gained another passed the count.

**`asn__L` is an expected miss for *R. solanacearum*, not a carving error.**
Its proteome annotates no asparagine synthetase and does annotate GatCAB, as
do both *S. aureus* proteomes and *A. baumannii*'s. No reaction in a BiGG model
represents GatCAB, so "no route to free asparagine" reads that genome
faithfully. What the organism needs is a separate question. The table says
"expected, because"; it does not say "required".

**Rejected: putting the RefSeq genomes in the script.** *K. pneumoniae*,
*M. tuberculosis*, *A. baumannii* and *P. putida* widened the review usefully.
*P. putida*'s seven false dependencies all come from one glutamine synthetase
lost in carving. But those proteomes need NCBI, and the script's point is
that it needs nothing CarveMe does not ship. Their numbers are in STATUS.

The two review instruments are committed beside it:
`biosynthesis_controls.py`, the negative controls, and
`biosynthesis_crosscheck.py`, the cobrapy reading. Both claims, 0 of 42
drafts making what they should not and 0 of 1,620 verdicts differing, are
re-measurable, not remembered.

## 2026-11-11 — the biosynthesis prose says what was measured, and the example report is re-rendered

The last of the review's changes, and the only one that is prose.

- **"No route means there is no route at all" was false for cofactors.** The
  panel probes the form a pathway ends at, which has no exchange, so the
  vitamin it is salvaged from is never offered. The *S. aureus* drafts make
  thiamine diphosphate from thiamine and NAD from nicotinate, and read `none`
  for both. The verdict is right, since the genome has to be given the
  vitamin, but the sentence was not. Rejected again, as on 2026-09-10: a fifth
  `salvage` verdict. It would offer the vitamin forms, and the
  one-member-per-family rule exists to keep them out.
- **The asparagine call is explained, not apologised for.** "Not a described
  requirement of that organism" was true and incomplete. The genomes annotate
  GatCAB and no asparagine synthetase. The carving universes have no
  asparaginyl-tRNA at all, only glutamyl-tRNA for heme, so "no free
  asparagine" is the faithful reading. Rejected: dropping `asn__L` from the
  panel, as `btn` and `q8` were. It is *de novo* in *E. coli*,
  *K. pneumoniae* and *L. monocytogenes*, so it varies, and it fails that test.
- **The growth caveat's "~0.88 h⁻¹, usually simulated" is now a measurement.**
  It is `iML1515` through this probe with oxygen unconstrained, 0.8770. This
  is `notes/PAPERS_PLAN_2026-11-11.md` item 1, done here because it is the
  same sentence. The caveat also says why the complete-medium figure runs
  above a COBRA tool's: ReFramed reads ±1000 as unbounded. `main()` now
  passes `use_infinity=True` explicitly, with the reason. Rejected: `False`.
  It is CarveMe's own reading, no verdict depends on it, and it would move
  every complete-medium number in the record.

**`docs/assets/example-report.html` was re-rendered, not patched.** It had
been patched twice since 3.5.0. A patch here would have put four new
paragraphs beside the old ones, which is the 2026-09-15 reason for
re-rendering. It ran over a copy of the GenomeDK run, with the title and
command passed explicitly. The only differences are in the biosynthesis
section, and they include finding 1 caught on the real report: `Spn_R6`
grows on LB and was listed as a model that did not grow.

## 2026-11-11 — GTDB-Tk on arm waits for gPlace, not for a pplacer pin

bioconda-recipes#71426, moving gtdbtk's pin from pplacer alpha19 to alpha23,
was **declined** by pchaumeil the same day. The evidence, he wrote, "answers
the questions we had when we pinned alpha19", but GTDB-Tk will replace pplacer
with gPlace in the coming weeks (Ecogenomics/GTDBTk#728), that release removes
pplacer from the recipe, and they would rather not change pplacer twice in a
short time. 2.8.0 keeps alpha19. He says the gPlace release brings
linux-aarch64 and osx-arm64 support, together with #723. On #728 he added that
GTDB-Tk will then place on the full trees directly, dropping the backbone and
class-level split that exists to keep pplacer within memory, and that there
will be no `--placer` option in the meantime.

This is what the 2026-11-10 CheckM2 entry anticipated ("if GTDB-Tk adopts it,
the pplacer pin stops mattering on Linux arm"), except that it now also covers
macOS: that entry found no macOS build of gPlace, and the maintainer says the
release will have one. **Unverified until it exists.**

What follows:

- **No more pplacer work for arm.** The pin was the maintainers' to change,
  they have said why not, and the route they named replaces the thing being
  pinned. The 234-genome alpha19/alpha23 comparison stays as the record; the
  unsent pplacer final-pass issue stays unsent.
- **`gtdbtk-arm` stays as it is.** It fails when the solve succeeds, and a
  gtdbtk without pplacer will solve on arm. If gPlace lacks a build for one
  of the two platforms, that solve fails on something other than alpha19, and
  the job goes red on its grep — also a signal to look. Only its comment, and
  the sentences in CLAUDE.md, STATUS.md and `arm_probe.sh` that named #71426
  as the unblocking event, changed.
- **When the release lands, the GTDB-Tk rule is unverified again.** Placement
  is restructured, so `catalogue.py`'s outputs, `steps.py`'s merge, the
  `gtdbtk` CI job's trimmed mock (`gtdb_mock.sh`, built against the R232
  layout) and `check.py gtdbtk` all need re-running before STATUS calls it
  verified on that version. Whether the reference package changes with it is
  not known. The rule carried six defects the first time it was run. And x86
  will not wait: `catalogue.py` gives gtdbtk a floor (`>=2.7`) and no
  ceiling, so every fresh solve takes the gPlace release once bioconda has
  it. The weekly `gtdbtk` job will be the first thing to run it.
- **#71426 is closed.** Carl answered and closed it the same day, and
  pchaumeil closed #728 at 16:16 UTC with "We'll update this issue when the
  gPlace version of GTDB-Tk is available." **Watch #728, not #71426.**

## 2026-11-17 — what is written for the team lives in a private repository

`cmkobel/CompareM2-internal` is private and is cloned at `internal/`, which
`.gitignore` excludes. **Anything sensitive goes there and never here.**
CLAUDE.md lists what counts. Engineering plans, decisions and measurements
stay in this repository, whose openness is deliberate.

**Check before pushing, because a push cannot be recalled.** Rewriting public
history changes every later commit. It moves the release tags, and with them
the source tarballs whose sha256 the published bioconda recipes pin. It leaves
hashes cited in these files pointing at nothing. And it still removes nothing
from existing clones, from the `refs/pull/*` refs and the event feed GitHub
keeps, or from archives. Material that has been pushed is therefore brought
in line with the rule from then on, not removed from history. A rewrite is
for credentials, after rotating them. An unpushed commit can be rebuilt at no
cost, which is why CLAUDE.md asks for `git log -p origin/master..HEAD` before
every push.

**A redaction does not describe what it removed.** Its diff already shows the
old lines to anyone who opens it. A commit message, or an entry here, that
lists what was taken out and where turns the commit into an index to it. Say
only that the files were brought in line with the rule.

**The mechanical half is enforced:**
`test_public_files_hold_nothing_meant_for_internal` fails on an email
address, a cluster project path, or a path to a file in `internal/` in any
tracked file. Placeholders (`you@example.org`, `/faststorage/project/x/`)
pass, and naming the directory itself is fine. It was checked against a
planted file carrying one of each. Names, correspondence and judgements of
people cannot be matched by a pattern, so that half stays a rule for whoever
writes the text.

## 2026-12-09 — `basic` floors Python, because two of its tools do not

The weekly run on 2026-12-07 failed `build (basic, ubuntu-latest)` and
`demo (ubuntu-latest)` on one cause. conda-forge published a curl 8.23.0
build linking OpenSSL 4 that day. Every Python 3 build still requires
`openssl <4`. treecluster 1.0.5 and treeswift 1.1.51 depend on a bare
`python`, and conda-forge still serves `python-1.6-0`, a 2016 upload with no
dependencies. The solver kept the newest curl, which is asked for directly,
and satisfied `python` with 1.6. `TreeCluster.py --version` gave
`SyntaxError: invalid syntax`. The arm runner passed only because the
OpenSSL 4 curl had no linux-aarch64 build yet.

**`BASIC_ENV` now carries `conda-forge::python>=3.10` and
`conda-forge::python_abi=*=*_cp*`.** The floor excludes that package and is
not a measured minimum. It was not enough on its own. CI's first run with it
(48406546808, conda 26.9.4) passed, but on GraalPy 23.0.0's Python 3.10.8, a
2023 JVM build of 327 MB that also has no OpenSSL ceiling. The laptop's conda
26.7.3 had given CPython 3.15.2 for the same file. The ABI spec admits
CPython only. Dry-run solves for linux-64 from this laptop with
`CONDA_SUBDIR=linux-64` and conda 26.9.4, on 2026-12-10, gave:

| `basic` with | Python | OpenSSL |
| --- | --- | --- |
| neither spec (26.7.3, 2026-12-09) | `python-1.6-0` | 4.1.1 |
| the floor | GraalPy `python-3.10.8` | 4.1.1 |
| both | CPython `python-3.15.2` | 3.6.5 |

`test_basic_floors_python_at_3` keeps both. They are `conda-forge::` specs,
so `test_every_tool_carries_a_minimum_version` would not have asked for them.

**Only `basic` gets one.** Across the same run's 14 locks, every other
environment on every platform got a Python between 3.11 and 3.15. Whether
their tools' own dependencies would hold that through a drift like this one
was not checked. Add a floor to another environment when a lock shows it
taking an ancient Python.

**The `demo` and `gtdbtk` jobs now print the tool logs when they fail.**
Snakemake's error names the log file and nothing more, and the runner is gone
by the time anyone reads it. This time the error came from the `build` job's
version check, which happened to call the same script.

## 2026-12-10 — no ceiling below gPlace: GTDB-Tk follows its newest release

GTDB-Tk 2.9.0 (2026-12-03) replaces pplacer with gPlace and places bacteria
in the full reference tree. It reached bioconda by 2026-12-07, and since then
every fresh solve of `gtdbtk>=2.7` takes it. The rule is verified on 2.7.2.
**Decided: no `gtdbtk<2.9` ceiling.** Users get the newest release while
[notes/GTDBTK_2.9_PLAN_2026-12-10.md](notes/GTDBTK_2.9_PLAN_2026-12-10.md)
runs it through the rule.

Why:

- **Ceilings here answer a breakage.** `scip<10.1` and `tensorflow<2.19` each
  went in after a release left a tool unable to start. Nothing has broken on
  2.9.0. Its environment builds, and the `gtdbtk` CI job passed on it three
  times (47850326927, 48406546808 and 48485013619).
- **The database does not move.** 2.9.0 reads the same R232 package. The
  release notes say so, and the CI mock is R232.
- **A ceiling would not hold users on a better-tested path.** It would put
  them on 2.8.0, which the rule has not run either; STATUS.md's verified
  version is 2.7.2. And a genome that reaches placement already fails on 2.8.0
  on a 125 GB machine, as it did on thylakoid on 2026-10-12. On 2.9.0 the same
  genome can be placed in a fraction of the memory.

**What it costs until the plan has run.** The rule passes no
`--gplace_max_memory`. Without it gPlace places the bacterial tree untiled,
~310 GiB by the release notes, and its documentation says it only warns when
memory is short. So a MAG or novel species is expected to fail on a typical
machine, on 2.9.0 as on 2.8.0. **Unverified.** That is Run 2a.

**The flag and a floor have to move together.** `--gplace_max_memory` does not
exist before 2.9.0, so passing it under `gtdbtk>=2.7` breaks every
environment built before 2026-12-07. Adding it means raising the floor to
`>=2.9` in the same commit. Snakemake then rebuilds the `gtdbtk` environment
for everyone, once. Both wait for Run 2b.

## 2026-12-14 — the checkm2 colours move onto MIMAG's own comparators

The checkm2 section coloured completeness green at `comp >= 90`, and its
guidance said "≥90%". The sentence the report prints above the same table
says ">90%", and so does MIMAG (Bowers et al. 2017, Table 1, read from the
PDF). A genome at exactly 90.0% was drawn as high quality and is not.
SUMMARIES.md had recorded both values since 2026-09-02, the comparator in its
own description and the quote in its table, without comparing them.

**Decided: the bounds are defined once, in `src/comparem2/mimag.py`, with the
comparator the paper prints.** `>90%` and `<5%` for high are strict, `≥50%`
for medium is inclusive, `<10%` for both medium and low is strict. The checkm2
colours and the sentence above the table now read them. The `mimag` view will
use the same functions for its tiers, so the two cannot disagree.

**What a user sees:** a genome at exactly 90.0% complete is amber, not green.
Report only, so nothing re-runs; `--report-only` shows it on an old run. Every
other value draws as before, including 50.0% (amber), 5.0% and 10.0%
contamination (amber and red).

## 2026-12-14 — MIMAG tiers, as a view rather than a fifteenth tool

The checkm2 section has said since 2026-09-02 that it shows only half of the
MIMAG standard (Bowers et al. 2017). The other half is the 23S, 16S and 5S
rRNA genes and a tRNA criterion, and Bakta's GFF3 already holds both. A
`mimag` table now applies the whole standard, and `--until mimag` runs exactly
checkm2 and bakta, so a user can ask for the table without knowing which
tools it needs. The plan is
[notes/MIMAG_PLAN_2026-12-14.md](notes/MIMAG_PLAN_2026-12-14.md). Five
decisions, each made by Carl on the plan:

1. **A view, not a rule.** A rule writing `mimag.tsv` would have needed no new
   concept. It would also have been a nineteenth rule: a SLURM job to parse two
   files, a `conda:` directive it never uses, and "15 tools" in every
   document. Old runs would have needed a re-run, where a view renders under
   `--report-only`. So `tools.View`: a name, a summary and the tools it reads,
   which `Registry.closure()` swaps for those tools. **What it costs:** there
   is no machine-readable tier on disk. Wanting one is the reason to write a
   tool instead.
2. **The table sits above the fourteen sections.** A view reads across the
   sections below it, and a genome's quality decides how to read the rest of
   them.
3. **tRNA means 18 of the 20 amino acids.** The paper states the criterion
   twice, and differently: Table 1 says "at least 18 tRNAs", the main text
   "tRNAs for at least 18 of the 20 possible amino acids". The text's is more
   specific and gives a reason. 18 tRNA genes is a bar nearly every genome
   clears; 116_2 has 68.
4. **10% contamination or more gets no tier.** Table 1 bounds every tier at
   "<10%". The text's "All other SAGs and MAGs ... should be reported as
   'low-quality drafts'" could be read as a catch-all. The CheckM2 paper
   treats >10% as its own group, and a 95%-complete, 30%-contaminated genome
   should not read like a clean 40% one.
5. **A partial rRNA gene does not count.** The paper does not say. Bakta marks
   a call covering 30–80% of its Rfam model, or one cut short, `pseudo=True`.
   The CheckM2 paper paraphrases the criterion as "full-length 16S RNA". A
   partial subunit is shown as `partial`, so the reason a genome is medium is
   on the page.

**The paper was read before any of this was written.** Bowers 2017 was read
from the published PDF, and its two 2018 corrections touch no criterion.
Bakta's markers were read from its 1.12 output on thylakoid, not from the
source alone: `gene=rrs|rrl|rrf`; `pseudo=True` on a partial rRNA; a
pseudo-tRNA keeps its `amino_acid=` and is marked `pseudogene=unknown`; `fMet`,
`Ile2` and `SeC` spelled as tRNAscan-SE spells them. The parser excludes a
pseudo-tRNA by its marker for exactly that reason.

`--until` also stopped tracebacking. A name that is neither a tool nor a view
used to raise `KeyError` from inside `closure()`. It now exits with the names
that would have worked.

## 2026-12-18 — the example report is re-run on thylakoid, not re-rendered

The example report needed the mimag table, and every earlier refresh had
re-rendered over the GenomeDK run of 2026-10-09 so that no number moved. That
run is no longer reachable from the maintainer's account. So the eight genomes
were run again, all fourteen tools, on thylakoid from the `mimag` branch, and
the report was rendered over that run. Carl chose this over the two
alternatives:

- **Splicing the mimag section into the old report.** It was possible, since
  the CheckM2 and Bakta sections of the two runs are byte-identical HTML, and
  the table reads nothing else. It would have put one run's table under
  another run's provenance line.
- **Waiting for GenomeDK**, Carl's first choice. With the old run out of
  reach it meant a fresh run either way, and thylakoid had one finished.

**What it costs: Panaroo moved.** The fresh `perl` environment solved to
panaroo 1.8.1 where the old run had 1.8.0, so Panaroo, snp-dists and FastTree
differ slightly: 1,254 core genes against 1,252, D39/R6 still 55 SNPs, and the
same topology. The other ten tool sections are byte-identical. `docs/07` was
re-checked against the new run and says which run it describes; its "How it
was produced" is no longer a SLURM run. The 2026-09-08 GTDB download timing
stays, labelled as that run's.

## 2026-12-18 — gtdbtk is built and run on arm in CI, macOS included

`gtdbtk-arm` went red on 2026-12-07, as it was written to, when GTDB-Tk
2.9.0 made `gtdbtk>=2.7` solvable on both arm platforms. It and the two
`gtdbtk` exclusions in `build` are deleted, and the `gtdbtk` job runs on
all three runners. Run 50341837247 passed on all three (STATUS.md).

- **macOS joins the `gtdbtk` job now, not later.** The 2026-11-10 entry held
  it back for Ecogenomics/GTDBTk#723, the hang at gene calling under
  `spawn`. 2.9.0's release notes say it carries the fix, and the job passed
  there. The trimmed package settles every genome by ANI screen, so gene
  calling is still not reached in CI. #723 is fixed by the release notes,
  not by this run.
- **The run on macOS switches off the refusal, in that job only.** That is
  the `arm_probe.sh` route, and it does not lift the refusal for users:
  checkm2 still dies under `spawn` there (2026-11-10). The job says so.
- **`md5sum` became a Python one-liner**, because macOS has no `md5sum`.
- **No replacement tripwire.** The thing being watched for has happened, and
  a gPlace that later loses its arm builds shows up as a red `build` job.

## 2026-12-18, later — macOS and Linux arm run with a warning, not a refusal

**Reverses** *"macOS stays refused regardless, until this is settled"*
(2026-11-10, CheckM2 on macOS), and the bullet above that kept the refusal
for users. Decided by Carl. `main()` now refuses Windows only. On macOS and
Linux on arm it prints a warning and goes ahead.

Why: the refusal stopped every tool for one that fails. `--until seqkit` was
refused on macOS, and so was `--until gtdbtk`, which CI had just run there.
The one macOS run through the pipeline (STATUS.md, 2026-11-10) failed at
checkm2 alone, and the remaining tools matched thylakoid.

- **A warning only. Nothing is left out of the run.** Dropping the broken
  tool on that platform was weighed, and it would make the tool set depend on
  the platform, which the design has nowhere else. A tool that fails here
  fails as on any machine, and `--keep-going` finishes the rest. The warning
  says so, unless `--keep-going` was given.
- **What fails is in `catalogue.KNOWN_BROKEN`**, beside the specs, because
  `cli.py` should not know tool names. It lists checkm2 on macOS and bakta on
  Linux arm. The warning names what reads their output from `needs`, so it
  lists only what this run reaches: `--demo` names nothing.
- **The checkm2 fix itself is still undecided**, as on 2026-11-10. This
  changes what a macOS user is allowed to try, not what works there.
- **CI.** `demo` runs on macOS now, and the `gtdbtk` job no longer patches
  `main()` there. `arm_probe.sh` runs `main()` unpatched as well.

## 2026-12-18 — a present database gets no download rule

Found while preparing 3.6.0. The Python floor `basic` gained on 2026-12-09
changed `basic.yaml`, and `download_gtdb` and `download_checkm2` run in
`basic`. Snakemake re-runs a job whose environment file changed. Its metadata
for a database's `ready` path lives in the output directory that ran the
fetch, so upgrading 3.5.2 to 3.6.0 and re-running into that directory would
have fetched GTDB (60.8 GB) again, then re-run GTDB-Tk on every genome, its
input being new. Every other output directory would not. Measured on a toy
workflow of the same shape with Snakemake 9.27.1: the download re-ran with
*"Software environment definition has changed since last execution"*, and
everything after it followed.

**For GTDB that is inferred from the toy, not seen.** In the release check
(STATUS.md) GTDB was linked in rather than fetched, to spare 60.8 GB, so the
output directory held no record of its fetch. CheckM2's was fetched, and
`master` without this fix did **not** re-run `download_checkm2`, though
Snakemake had recorded the same `software_stack_hash` for it as for seqkit,
which it did re-run. CheckM2's `ready` path is a symlink and GTDB's a plain
file, as the toy's was. Why the symlink escapes was not traced in
Snakemake's code.

**`render()` now writes a download rule, and lists it in `localrules`, only
for a database whose `ready` path is not on disk.** A present database is an
input nothing produces, as a genome is, so no trigger can reach its fetch. The
same toy, with the rule left out after the fetch and the environment changed:
*"Nothing to be done"*. `cli.py` already said "to download" by the same test,
and the TUI's `present` too.

Why this, and not:

- **`--rerun-triggers` without `software-env`.** It would also stop tools
  re-running when their environment really changed, which 3.5.1 (scip) and
  3.5.2 (TensorFlow) relied on.
- **A guard in the fetch's shell.** Snakemake deletes a job's outputs before
  re-running it, so the guard would need a second marker, and 3.5.2's
  databases do not have one.
- **Release notes telling users to pick a new output directory.** Adding a
  genome to a finished run is the workflow 3.5.1 made work.

What it gives up: nothing re-fetches a present database. Nothing did before,
in any output directory but the one that fetched it, so a new database release
already needed a new `ready` path. That is now true everywhere.

## 2026-12-19 — 3.6.0 ships `master`, not 3.5.2 plus the Python floor

3.5.2 has been broken for fresh installs since 2026-12-07: `basic` solves to
Python 1.6 and TreeCluster cannot start (STATUS.md, *The 3.6.0 release
check*). Cut now for that, as 3.5.2 was cut for checkm2.

**From `master`, rather than a 3.5.3 of the floor alone.** `master` had run
all fourteen tools on thylakoid on 2026-12-18, and every CI job had passed
on the code #159 merged. A 3.5.3 branch would have needed its own checks, and
3.6.0 after it anyway. Minor, not patch, because there is new behaviour: the
MIMAG view, and macOS and Linux arm warned rather than refused.

**The release check found the download re-run first** (DECISIONS.md, the
entry before this one). Without that fix, the Python floor would have shipped
a re-download of GTDB's 60.8 GB into some upgraded output directories.

**Upgrading in place re-runs AMRFinder and the five `basic` tools, and
nothing else**, byte-identical, 40 s on four genomes. The release notes say
so, and say that moving the install re-runs CarveMe, GTDB-Tk and Panaroo,
which is not fixed.

## 2026-12-19 — the report is left-aligned, and a table uses the window

The body was a centred 62rem block. Prose already stopped at its own 40em
measure, and the figures are drawn 944 wide and only scale down, so the cap
held back tables alone. In the example report four
of them scrolled at every window size, both skani matrices, snp-dists and
the shared gene content table, with half a wide screen empty either side.
The columns a scroll hides are the rightmost, and in the shared gene
content table that was the share itself. On macOS the scrollbar stays
hidden until used, at the foot of the table.

Carl raised it from a screenshot; the body is now left-aligned with no
max-width. Measured in headless Chrome on the example report: at 1280px no
table scrolls, at 1100 the three 1,010px matrices still do, by 20px. All
six figures stay 944px at every width.

**Why not keep the centred column and let tables break out of it.** That
needs `calc(100vw - …)`, and `100vw` counts the vertical scrollbar on Linux
and Windows, which gives the page itself a horizontal scrollbar. That is the
bug `_scroll` was added to remove.

**Two things went with it.** The *Present in* column wraps (`.wrapcell`, as
mlst's alleles do), so a seven-name pattern no longer pushes the numbers off
to the right; the table is 781px wide where it was 1,017. And the contents
line can wrap: its links and slashes had no whitespace between them, so it
was one 764px word and the whole page scrolled sideways on a phone, before
this change as well as after it. The contents line, footer and `pre` stop at
the figure width (`--column`, 59rem, which is `WIDTH`).

The example report was re-rendered over the thylakoid run of 2026-12-18,
from a copy of it. It differs from the checked-in one in the style block,
the header's version and time, those twelve cells, and the contents line.

## 2026-12-19 — 3.6.1 supersedes 3.6.0, rather than moving its tag

The wide report layout (the entry before this one) was merged a few hours
after 3.6.0 was tagged. Moving `v3.6.0` to include it was considered and
rejected:

- **Bioconda pins the tag's tarball by sha256.** Its bot had already opened
  the 3.6.0 update with the hash of the tagged tarball. A moved tag changes
  the tarball, and that build fails.
- **The bot watches for new version numbers, not moved tags.** It would
  never have picked the change up.
- **Two codebases would both call themselves 3.6.0.** Whoever installed or
  cloned it in those hours keeps the first, and neither a version string nor
  a bug report can tell them apart.

So 3.6.1, which is 3.6.0 plus the layout. Bioconda can go from 3.5.2
straight to 3.6.1; the 3.6.0 update PR could not be closed from this side,
since a bot's PR there closes only for bioconda members.

## 2026-12-28 — GTDB-Tk's placement is limited to 16 GB, and 2.9 is the floor

The placement run that *no ceiling below gPlace* (2026-12-10) owed. No
CompareM2 run had placed a genome before: every test genome was settled by the
ANI screen. As the rule stood, seven genomes with no species in R232 took the
whole job down. gPlace asked for 303.7 GiB for the bacterial tree, the kernel
of a 125 GB machine refused, and `classify_wf` exited 1, so the genomes the ANI
screen had already named lost their names too (STATUS.md, *GTDB-Tk places
genomes*).

**The rule passes `--gplace_max_memory 16G`, as a `params` default**, so
`--set gtdbtk--gplace_max_memory=64G` replaces it. The plan's candidate was
56G, just under the documentation's SLURM example. Measurement chose lower.
The summary and both trees are byte-identical at 16, 32 and 64 GB, 16 was no
slower with 6 queries or with 500, and GTDB-Tk needs about 16 GB for its ANI
screen and its alignment before placement starts. So a higher limit costs a
smaller machine the run and buys nobody anything.

**The floor moves to `gtdbtk>=2.9` in the same change, because the flag needs
it.** An environment is addressed by its spec. With the spec unchanged, an
upgraded install would reuse the 2.7.2 or 2.8.0 it already has, which stop on
an argument they do not know.

Rejected:

- **A limit worked out from the machine.** It would put the machine in the
  command line, so the same run on two nodes would have two commands and
  re-run. More memory changes neither the answer nor the time.
- **`mem_mb` on the rule.** It would override what a site's profile says for
  gtdbtk, as a per-rule `retries:` would have (2026-10-09). With the limit in
  place, the documented 64,000 MB is ample. No cluster run has checked it.

## 2026-12-28 — the install path leaves the shell text

Found by the 3.6.0 release check: the same output directory, asked for by a
CompareM2 installed somewhere else, re-ran CarveMe, GTDB-Tk and Panaroo as
*"Code has changed since last execution"*, and biosynthesis, snp-dists and
FastTree after them. Four rules run our own code by absolute path, and
Snakemake's `code` trigger compares the shell text. A new environment for each
release is an ordinary way to install, so this is not a rare case.

**The Snakefile now defines `COMPAREM2_PYTHON` and `COMPAREM2_DIR` at the top,
and the rules say `{COMPAREM2_PYTHON:q}` and `{COMPAREM2_DIR:q}/steps.py`.**
Snakemake compares `rule.shellcmd`, which is the text before substitution. The
command that runs is unchanged. `snakefile._word` does it to any argument that
is our interpreter or lies in our package, so `catalogue.py` still names real
paths and no tool is special.

**It costs one more re-run of those tools, on the first upgrade**, since their
text changes this once. GTDB-Tk's changes in the same release anyway, with the
memory limit above, and that is why the two ship together.

What it gives up: a new version of `carve_scip.py` or `biosynthesis.py` no
longer re-runs by the accident of living at a new path. It never did after an
in-place upgrade. A change to one that should reach old results has to change
the command as well.

Rejected:

- **Copying the scripts into `<output>/.comparem2/`.** The interpreter's path
  would still be in the text.
- **Environment variables.** They would have to survive every executor, and a
  Snakefile variable is defined wherever the Snakefile is read.
- **Dropping `code` from the triggers.** Rejected on 2026-10-12, for the same
  reason: real fixes would stop reaching old results.

## 2026-12-28 — a failed download is tried twice more

`bakta_db` ends by refreshing its AMRFinderPlus data from NCBI. In the 3.6.0
release check that step failed after 1.34 GB had been fetched and checked, and
worked by hand minutes later. Nothing tried again, so Bakta and everything that
reads it were lost to that run.

**The four download rules carry `retries: 2`.** The decision of 2026-10-09
stands for the tools: locally, a tool's failure is its input's. A download's is
mostly a server's. The objection to a per-rule `retries:` was that it overrides
the profile. It does here too, for four rules that never enter the queue.

A retry of Bakta fetches the 1.34 GB again, because `bakta_db` has no way to
repeat only its last step. GTDB resumes (`curl -C -`).

## 2027-01-01 — the TUI picture is an SVG, and the cheat sheet's recipe names the site

From a review of the documentation. Most of it was facts that had drifted, and
those are only fixed. Two choices are worth recording.

**`docs/assets/tui.svg` is drawn by the interface itself, not photographed.**
Textual's `export_screenshot` writes SVG, which is text. So
`test_public_files_hold_nothing_meant_for_internal` reads it like any other
file, where it has to skip a PNG, and a diff shows what changed. It is a frame
of a real run on thylakoid: `cli.main` with `--tui`, and `ComparemTUI.run`
replaced by `run_test` at 112 by 37. The run was inside `unshare -Urm`, with the
real directories bind-mounted at `/home/you` and `/srv/comparem2-databases`, so
the paths on screen are placeholders and nothing was edited
afterwards except the web-font rules, which were removed. Take the next one the
same way.

**The print recipe rewrites relative links to the documentation's address.**
Chrome writes a relative link into a PDF as a `file://` address on the machine
that printed it, so those links were dead for everyone who was handed the sheet.
The `sed` is in the header of `docs/assets/cheatsheet-print.css`.

**README.md and `docs/` no longer give a test count.** Three files gave three
numbers. `CLAUDE.md` keeps the one that is maintained.

## 2027-01-01 — output files are described in `guidance.py`, and troubleshooting is by hand

Nothing in `docs/` named `gtdbtk.summary.tsv` or `quality_report.tsv`.

**`Guidance.files` holds the descriptions, and `docs/22 output files.md` is
generated from it.** A test requires every output a spec declares to be there,
so a new tool cannot ship without them. It sits in `guidance.py` and not on the
`Tool` spec because it is prose about a result, and nothing that builds the
workflow reads it. The report does not show it. Files that are not declared
outputs, such as Bakta's GenBank file, are listed only after being seen in a real
run.

**`docs/25 troubleshooting.md` is written by hand**, and its failures were
produced on purpose (STATUS.md, *Small sets and one bad genome*). That changed
the advice. The draft said to look for the first `Error in rule`. Snakemake
repeats every failure at the end, not in the order they happened, and never lists
the tools that were only waiting, so the page says to read that list.
