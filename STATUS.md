# CompareM2 v3 — status

What is currently true of a real run. This file changes whenever something is
re-run, which is why it is not in [DESIGN.md](DESIGN.md) — decisions should not
need editing because a tool was verified again.

Last updated **2026-11-09**. The tool numbers are from runs on thylakoid; the
pre-tag checks for v3.1.0 are from the laptop and say so. The *mimag* section
below was added 2026-12-14 and extended 2026-12-18, and *GTDB-Tk places
genomes* on 2026-12-28. *Small sets and one bad genome* was added 2027-01-01.

## Small sets and one bad genome, executed 2027-01-01 on thylakoid

For `docs/25 troubleshooting.md`. The working tree of this branch, fresh
environments, 24 cores, the databases already on disk except AMRFinder's. All 14
tools with `--keep-going`, on *E. faecium* genomes from `tests/`:

| genomes | exit | wall | result |
| --- | --- | --- | --- |
| 1 (116_2) | **1** | 253 s, builds and AMRFinder's database included | Mashtree and Panaroo fail; TreeCluster, snp-dists and FastTree never start; nine tools finish |
| 2 (and E8202) | 0 | 173 s | 20 of 20 steps, all 14 tools |
| 3 (and SRR24) | 0 | 232 s | 25 of 25 steps, all 14 tools |

With one genome, quicktree says `Cannot build a tree with a single sequence`.
Panaroo takes its one GFF3 for a file listing others, and stops on `Invalid file
extension! ()`.

**An empty FASTA beside two good ones**, `--until seqkit bakta panaroo skani
snp-dists`: exit 1 with and without `--keep-going`. Bakta fails on it, Panaroo
and snp-dists never start for any genome, and skani leaves the genome out of its
matrix without an error. Bakta's table in the report keeps its row, with dashes.

**Upgrading 3.5.2 from bioconda gave 3.6.1** with `conda update -c conda-forge -c
bioconda comparem2` and with `pixi global update comparem2` (pixi 0.87.0).

## GTDB-Tk places genomes, executed 2026-12-28 on thylakoid

The first placement through the rule, on any version. GTDB-Tk 2.9.0 with
gPlace 0.1.2, the full R232 package, 16 threads, in
`/evo/postdoc/cm2-gplace`, each run in a cgroup limited to 100 GB with no swap.
**The changes here are on a branch and unreleased. 3.6.1 fails as the first
row does.**

The input was the *E. faecium* duplicate pair and seven RefSeq genomes
released after R232, six bacteria and one archaeon. They were picked by a
skani search against R232's own sketches: five had no hit, and the other two
had best hits of 85.1% and 92.9% ANI.

| `--gplace_max_memory` | exit | bacterial placement | whole run | cgroup peak, disk cache included |
| --- | --- | --- | --- | --- |
| none, the rule in 3.6.1 | **1** | stopped after 9 s | 225 s | 32.1 GB |
| 64G | 0 | 183 s | 399 s | 69.4 GB |
| 32G | 0 | 162 s | 382 s | 41.4 GB |
| 16G | 0 | 151 s | 361 s | 24.3 GB |

- **Without a limit** gPlace warned of *"estimated peak memory (303.7 GiB)"*,
  then died on `OSError: [Errno 12] Cannot allocate memory`. The archaeon had
  been placed by then, in 10 s, but no summary was written, so the pair the
  ANI screen had named was lost too. The kernel refused the allocation up
  front and nothing was OOM-killed. On a node with more memory than the job is
  allowed, the allocation may succeed and the job be killed later: inferred,
  not run.
- **The three limits give the same answer**: `gtdbtk.summary.tsv` and both
  classify trees are byte-identical.
- **500 queries**, every 379th R232 bacterial reference put through
  `gplace place` directly: 207 s at 16G, 217 s at 32G, 227 s at 64G. `gplace
  compare` finds all values identical for all 500.
- **The ANI screen and the alignment set the floor**: 16 GB of anonymous
  memory before placement starts, whatever the limit.
- **NCBI's lineages agree** with all seven down to order, once GTDB's names are
  allowed for (Rhizobiales is NCBI's Hyphomicrobiales). At family and genus
  they differ for three that NCBI files under families GTDB does not use.

**With `16G` as the rule's default**, a fresh environment and no flags: nine
genomes classified, exit 0, the table byte-identical to the 64G run's. The same
command again: *Nothing to be done*. A tenth genome added to the finished run:
exit 0, its own row added and the other nine unchanged. That is the case that
asked for 132 GB and failed on 2026-10-12.

**And a moved install re-runs nothing.** Four *E. faecium* through Bakta,
CarveMe, biosynthesis, GTDB-Tk, Panaroo, snp-dists and FastTree, 17 jobs, exit
0. Then the same output directory from a second checkout with its own Python:
*Nothing to be done*. In 3.6.1 that re-ran all but Bakta. The duplicate pair is
at 0 SNPs, with identical biosynthesis tables.

**Not run:** any of this under SLURM, agreement with 2.7.2 or 2.8.0 on genomes
both have placed, and placement on arm.

## The mimag view, executed 2026-12-14 on thylakoid

Branch `mimag`, run from a scratch copy at `/evo/postdoc/cm2-mimag`, against
the shared databases (*Where things live on thylakoid*) and a fresh conda
prefix. Nothing was pushed, so no CI has run on it.

**`--until mimag` over the eight showcase genomes**, fetched from NCBI's
datasets API the same day; all eight are 2.04–2.25 Mb, as `docs/07` says.
**10 jobs, exit 0, 274 s**, including building the three environments it
needs (`annotation`, `checkm2`, and `basic` for the CheckM2 fetch) in an empty
prefix. The jobs were eight bakta, one checkm2 and `all`, with no downloads,
since both databases were present. Bakta 1.12.2, database 6.0 light. CheckM2
gave exactly `docs/07`'s numbers: 100.0% complete (*S. mitis* B6 99.97%),
0.09–0.38% contamination.

**All eight are high-quality drafts, including Spseudo_IS7493.** The plan
expected IS7493 (3 rRNA, 41 tRNA in the example report) to be held back. Its
three rRNA genes are one complete operon, 5S, 23S and 16S at
2,078,047–2,082,935. Its 41 tRNA genes cover 19 of the 20 amino acids: there
is no valine tRNA in the assembly. MIMAG asks whether each gene is present, not
how many copies there are, and 19 clears 18.

**`--report-only` over copies of two older runs**, `CompareM2/results_full13`
(four *E. faecium*) and `cm2-e2e/results_full` (seven *S. aureus*). Among the
results, only `report.html` was written.

- 116_2 and `116_2 duplicate` get identical rows, high, 20 of 20: the standing
  cross-check holds here too.
- GCF_026920295.1, a 266-contig draft, is the one medium-quality draft: "no
  23S; 16S partial". Its rRNA calls are three 5S and one 16S that Bakta marks
  `pseudo=True`.
- The other nine are high.

**An independent reading agrees on every row.** An awk script reads the same
raw files and shares no code with `report.py`. It agrees with the rendered
table on all 19 genomes (4 + 7 + 8).

**Nothing re-runs because of this branch.** The generated Snakefile and
environment files match `master` byte for byte after normalising the
checkout's own path: 18 of 18 files, across the whole catalogue, the fast
four, checkm2 with bakta, and fasttree. `--until mimag` generates the same
Snakefile as `--until checkm2 bakta`. Over the finished showcase directory,
both the dry run and a second real run say "Nothing to be done", and the
second still writes the report.

Also run:

- `--setup --until mimag` deploys three environments.
- `--until mimg` exits with the list of tools and views, not a traceback.
- The old and new bakta counting give identical feature counts on all 55 Bakta
  GFF3s on thylakoid.
- 435 unit tests pass on the laptop (Python 3.14). On thylakoid 434 pass and 1
  skips, because the scratch copy is not a git checkout.

**Looked at, not only parsed.** Headless Chrome screenshots, light and dark at
1,100 px wide. The first version, nine columns with completeness and
contamination, overflowed the text column on the 38-character GCF name. The
seven-column table fits, and its reason column wraps in the worst case (all
six conditions missed).

**End to end, all fourteen tools and the view, 2026-12-18.** The same eight
genomes and output directory, with no `--until`: **51 jobs, exit 0, 904 s**,
building the three environments the first run had not needed. It ran as an
account that cannot write the shared database directory, so it used a
run-local `-d` holding links to the shared Bakta, CheckM2 and GTDB, and
fetched AMRFinder's database into it. The shared `amrfinder/` holds only its
`.updated` marker, so a run as `thylakoid` would also fetch it. Changing `-d`
changes the command lines, so Bakta and CheckM2 ran again.

- The mimag table is the report's first section, above seqkit, with the
  same eight rows as `--until mimag` gave.
- A dry run and a second real run both say "Nothing to be done".
- `--report-only` writes only `report.html`. It differs from the run's own
  report only in the provenance line.
- Screenshots, light and dark, show the table fitting the text column.

**Against the checked-in example report** (the GenomeDK run of 2026-10-09,
rendered 2026-11-11), section by section. Ten tool sections are
byte-identical HTML, trees included: seqkit, gtdbtk, bakta, amrfinder, mlst,
mashtree, treecluster, skani, carveme and biosynthesis. checkm2 differs only in
the two sentences this branch changed, and methods only by the Bowers entry.
Panaroo differs, and snp-dists and FastTree with it, because the fresh
`perl` environment solved to **panaroo 1.8.1** where that run had 1.8.0:

- 3,749 clusters and 1,254 core here, against 3,764 and 1,252;
- a filtered core alignment of 1,079,083 columns, against 1,077,439;
- D39/R6 still 55 SNPs, and the other pairs 2–221 more;
- the same tree topology, with branch lengths moving in the third digit.

**The example report is now this run**, rendered over it on 2026-12-18 with
the title and a relative command passed explicitly (181,781 bytes). It differs
from the run's own report only in the title and provenance line, and it holds
no absolute path. The GenomeDK run it replaces is no longer reachable from the
maintainer's account, so `--report-only` over it was not an option.
`docs/07` was checked figure by figure against this run: the D39/R6 branch
lengths (1.6e-5, 3.7e-5), the tree topology, and the 530 and 85 reactions
unique to R6 and D39 all hold. The filtered core alignment is now 1,079,083
columns. The shared-reaction figure was 1,048 and is 1,049: D39 has 1,134
reactions, 85 of them its own, and the SBML files agree.

## The docs showcase run: eight genomes, all fourteen tools, through SLURM

**Superseded as the checked-in report on 2026-10-09** by the 3.5.0 run (see
*The 3.5.0 release check, on GenomeDK*). That run was in turn superseded
on 2026-12-18 by the thylakoid run under *The mimag view*. What follows describes the 2026-09-08
run and its copies, which are still in `results_showcase` on GenomeDK.

2026-09-08 on GenomeDK. Eight complete *Streptococcus mitis* group genomes
(2.04–2.25 Mb, 1,992–2,242 CDS) fetched from RefSeq, `--profile` pointing at a
run-specific profile inside the project root so the shared `~/.config/snakemake/slurm`
was left alone. **53 jobs, 14 of 14 tools produced output, report 158,052 bytes**,
14 sections plus methods. The report is checked in at
`docs/assets/example-report.html`; the genome list and accessions are in
[`docs/07 an example report.md`](docs/07 an example report.md).

**The checked-in copy is 2026-09-09 patched, not re-rendered.** It was committed
at 156,180 bytes and the mark went into its heading here, on this laptop,
because the run directory it was rendered from is on GenomeDK and a round trip
for a presentational change is not worth it. What was substituted is exactly
what today's `report.py` emits: the whole `<style>` block — verified
byte-identical to the renderer's `CSS` constant before the edit — plus the
favicon `<link>` and the mark inside the one `<h1>`. Five hunks, all in the
head; not a byte of the run's own numbers, tables or figures moved. This
section previously said 155,829 bytes, which matches neither the committed file
nor its character count; where that figure came from is unknown, so it is
replaced by a measured one rather than explained.

**Patched again on 2026-11-11**, for the contig-ring logo and the move from blue
to green (`DECISIONS.md`, same date), by the same method: each substitution is
a string the old renderer provably emitted, swapped for what the new one emits,
with its expected count asserted first. The `<style>` block, favicon and mark
again, plus the colour of the 13 bars in the overlap table and the 8 blocks of
the pangenome figure, which drew in the accent as a literal. Colours only;
the run's numbers and geometry did not move. 172,503 → 172,596 bytes. The 8
tree labels still in `#2b6cb0` are the cluster palette, which stays blue.

| | |
| --- | --- |
| thirteen tools | **25 min** wall across the queue, 12:44:14 → 13:09 |
| GTDB-Tk | waited on its database, then **under a minute** for eight genomes |
| the GTDB download | **60.8 GB in 2 h 15 m**, measured **10.81 MB/s** on the front-end (973 MB in a 90 s window, and the same rate end to end) |
| extracted GTDB r232 | **92 GB** by `du` including the retained tarball |
| bakta-light | 3.6 GB on disk |
| conda environments | six, already present; `gtdbtk` was rebuilt because the catalogue hash had moved since 09-07 |

**Two seqkit jobs failed and it was the node, not the pipeline.** Jobs
62874391/62874392 (`Spn_ATCC700669`, `Spseudo_IS7493`) died after 3 s on
`Error running conda info` on `cn-1047`, while the other six seqkit jobs on
other nodes succeeded in the same run. `--keep-going` carried on and the report
was written for the twelve tools that finished; a plain resume re-ran exactly
those two jobs and both completed, which is what makes it transient rather than
a PATH problem. This is the failure mode `CLAUDE.md` records for conda on
`PATH`, arriving per-node.

**GTDB-Tk on three species, the first time that section has had anything to
resolve below genus.** Shared lineage collapsed to `Streptococcus`; six genomes
`s__Streptococcus pneumoniae` at 98.31–99.18 ANI, `Spseudo_IS7493`
`s__Streptococcus pseudopneumoniae` at 97.53, `Smitis_B6` `s__Streptococcus
mitis_AR` at 100.0 — all against a 95.0 radius, all `ani_screen`, AF 0.892–0.997.

The comparative sections, for the record and because they are the cross-check:

| | |
| --- | --- |
| skani | pneumococci 98.31–98.99% to each other; **D39/R6 100.00%**; *S. pseudopneumoniae* **93.98–94.51%**; *S. mitis* 91.03–92.09% |
| snp-dists | **D39↔R6 65**; pneumococci 10,685–16,922; pseudopneumoniae 62,231–62,757; mitis 82,970–88,439 |
| panaroo | **3,764 clusters, 1,252 core**, core alignment **1,183,231 columns**, 93 distinct presence patterns |
| fasttree | `(D39,R6)` sister at 1.7e-5 / 4.2e-5, mitis-group pair basal — correct topology |
| mlst | ST205, **ST595 for both D39 and R6**, ST81, ST268, ST303; *S. pseudopneumoniae* **no ST** with inexact alleles (`ddl(656?)`); *S. mitis* on the `smitis` scheme, ST167 |
| amrfinder | 9 resistance classes; 1, 1, 1, 2, 3, 5 across the pneumococci and **8 in *S. mitis* B6** |
| checkm2 | 100.0% complete (mitis 99.97), contamination 0.09–0.38% |

### And the metabolism sections contradict themselves on this set

**This is the important result of the run**, and it partly answers the question
the *S. aureus* section below flags as unmeasured and decisive.

`Spn_D39` and `Spn_R6` are the same strain by every other measure above. The
biosynthesis panel calls **18 of 32 compounds *de novo* for D39 and 0 for R6**,
flipping 20 of the 32 in one direction (D39 `de_novo` → R6 `upstream`). Their
models share 1,048 reactions, with 530 unique to R6 and **85 unique to D39**.

| genome | SCIP status | gap | solver s | reactions | de novo |
| --- | --- | --: | --: | --: | --: |
| Spn_R6 | optimal | 0 | 15.4 | 1,579 | **0** |
| Spn_ATCC700669 | optimal | 0 | 7.9 | 1,573 | 0 |
| Spn_Hungary19A | optimal | 0 | 18.8 | 1,555 | 0 |
| Spn_TIGR4 | gaplimit | 1.25e-4 | 363 | 1,523 | 0 |
| Spn_P1031 | gaplimit | 7.6e-4 | 380 | 1,571 | **18** |
| Spn_D39 | **timelimit** | 2.61e-2 | 600 | 1,134 | 18 |
| Spseudo_IS7493 | **timelimit** | 2.33e-2 | 600 | 1,051 | 18 |
| Smitis_B6 | **timelimit** | 4.01e-2 | 600 | 1,037 | 17 |

Four things follow, and three of them close a door:

1. **Proteome size does not predict the timeout.** 3 of 8 hit the 600 s ceiling
   at ~2,000 proteins, at gaps *worse* than the 3,200-protein *S. aureus*
   genomes' 1.0–2.1%. The heuristic that picked this set was wrong.
2. **It is not a gap tolerance away and not a time limit away.** `Spn_P1031`
   met CarveMe's own `limits/gap=0.001`, re-solved to a **certified optimum at
   the same objective 790**, and still answers 18 de novo against 0 for four
   other converged models.
3. **The problem is deterministic, not noisy.** `Spn_R6` re-solved to the same
   objective 813.6 in 15.2 s against 15.4 s in the pipeline run.
4. **The truncated model *gains* de novo verdicts rather than losing them.**
   D39's 1,134-reaction model reports more self-sufficiency than R6's
   1,579-reaction one. The 85 D39-unique reactions are what close its routes.

**And more time is now ruled out by direct measurement, not by analogy.** Jobs
62889010 (`Spn_D39`) and 62889013 (`Smitis_B6`) re-solved at
`limits/time=10800` and `limits/gap=1e-5` — 18x the solver time — through
[`upstream/carve_longsolve.py`](upstream/carve_longsolve.py), which patches
`SCIPSolver.solve` at the same point `carve_scip.py` does, because that is after
CarveMe sets its own limits. Both ran the full 10,800 s and returned
`timelimit`:

| genome | | 600 s | 10,800 s |
| --- | --- | --: | --: |
| Spn_D39 | gap | 2.61% | 2.01% |
| | objective | 825.1 | **825.3** |
| | reactions | 1,134 | **1,135** |
| | solutions found | 65 | 100 |
| Smitis_B6 | gap | 4.01% | 2.90% |
| | objective | 763.7 | 770.0 |
| | reactions | 1,037 | **1,042** |

**Eighteen times the time buys one reaction on D39 and five on Smitis_B6**, and
leaves D39 444 reactions short of R6's 1,579. So the sparse model is not a
truncated version of the dense one — it is where the search lands and stays.
Together with `Spn_P1031` (certified optimal, 1,571 reactions, 18 de novo) and
`Spn_R6` (certified optimal, 1,579 reactions, 0 de novo), neither reaction count
nor solver status nor solver time determines the verdict. What determines it is
*which* network comes back, and CarveMe's objective does not pin that down.

### Diagnosed: the four "0 de novo" models cannot take up ammonium

Measured 2026-09-08 with [`upstream/probe_akg.py`](upstream/probe_akg.py) and
[`upstream/find_entry.py`](upstream/find_entry.py), against the run's own
models. **This is the answer to which side of the D39/R6 split is wrong, and it
needed no biological assumption.**

The first hypothesis was wrong and is recorded because it was: 2-oxoglutarate
*is* the hinge — glutamate is unreachable from M9 in **all eight** models, which
is expected for a lactic acid bacterium with no oxidative TCA cycle — but that
is what the two models *agree* on, so it cannot be what separates them. What
separates them is upstream of the enzymes entirely:

| model | `EX_nh4_e` | `NH4tex` | `NH4tpp` | de novo |
| --- | :-: | :-: | :-: | --: |
| Spn_D39, Spn_P1031, Spseudo_IS7493, Smitis_B6 | yes | yes | yes | 17–18 |
| Spn_R6, Spn_TIGR4, Spn_Hungary19A | **no** | **no** | yes | **0** |
| Spn_ATCC700669 | yes | yes | **no** | **0** |

**M9's only nitrogen source is ammonium**, so a model missing any link in that
three-step chain can build nothing from it — one hole, thirty-two zeros, and the
cascade the `upstream` verdict exists to absorb cannot absorb a missing medium
component. The partition is exact: the four with a complete chain answer 17–18,
the four without answer 0.

All eight carry `GLUDy`, `ASPTA` and `ALATA_L` with identical bounds, so the
enzymes were never the difference. In D39 the working route is
gene-associated — `R_GLUDy` ← `G_AJOIJO_01205` at flux -10.0 with `R_NH4tpp`
at +10.0 — and glutamate/2-oxoglutarate cycle catalytically rather than being
net-synthesised, which is why `glu__L` is not itself producible while aspartate
is. That is ordinary biochemistry, not a gap-fill.

**So the zeros are model defects and the 17–18 are the defensible numbers.** And
the part that indicts the reconstruction rather than the luck: `Spn_R6`'s model
is the one that reached a **certified optimum in 15.4 s with the most reactions
of any model in the set, 1,579**, and it is the one that cannot eat. CarveMe's
objective does not require a viable uptake chain and nothing downstream checks
for one.

**The evidence was already in the report and unreadable.** `_section_biosynthesis`
printed the media table's `present` column — how many of a medium's compounds the
model has an exchange for. R6 and D39 both read **17 of 20** for M9, differing
only in *which* three were missing (R6: `na1 nh4 ni2`; D39: `mobd na1 ni2`). A
count cannot distinguish "no nickel" from "no nitrogen source".

**Fixed the same day, and the showcase report was re-rendered over it.**
`biosynthesis.py` gained `SOURCES` (M9's one carbon and one nitrogen source),
`add_source_demands()` and `unreachable_sources()`; the media TSV gained a
`missing` column naming the compounds and an `unreachable` column naming the
elements; `report.py` gained `_starved_note()`, which puts the sentence directly
beneath the *de novo* counts rather than in a footnote. Five unit tests, 274
total. Measured on the eight models after the change:

| model | present | missing | unreachable |
| --- | --: | --- | --- |
| Spn_R6, Spn_TIGR4, Spn_Hungary19A | 17/20 | `na1 nh4 ni2` | **nitrogen** |
| Spn_ATCC700669 | **18/20** | `na1 ni2` | **nitrogen** |
| Spn_D39, Spseudo_IS7493, Smitis_B6 | 17/20 | `mobd na1 ni2` | — |
| Spn_P1031 | 18/20 | `na1 ni2` | — |

The partition matches the de novo split exactly, and **`Spn_ATCC700669` is why
`unreachable` is a flux probe and not set membership on `probe.exchanges`**: it
reads the *highest* `present` count of the eight, carries `EX_nh4_e`, and still
cannot get nitrogen into the cytoplasm. A membership test clears it. The
rendered line in the shipped report is *"4 of 8 models cannot reach a source
element from the minimal medium."*

Every one of the eight models grows 0.0000 on M9 and on LB (except R6 at 0.4604
on LB) and only on the complete medium — consistent with a fastidious organism,
and now also with four of them having no nitrogen route.

What is left is disclosure, which `carve_scip.py` prints to a rule log that
`report.py` does not read. See the 2026-09-08 entry in
[DECISIONS.md](DECISIONS.md) for why that was not fixed as part of the docs work.

## Cluster submission: the mechanism works, the pipeline cannot yet use it

`--profile` was added 2026-09-07 and **submits to SLURM**, verified on GenomeDK
the same day. The tool environments are a separate matter and are broken there
— see the next section — so what ran was a hand-written three-rule Snakefile
through `runner.run(..., deploy=False, profile=...)`, which is the TUI's exact
data path minus conda.

| Question | Answer, measured |
| -------- | ---------------- |
| Do jobs reach the queue? | Yes. Three jobs submitted at 2.2 s, executed on `cn-1060`, not the login node |
| Does the TUI see progress? | Yes. `started` 1, `job_started` 4, `job_finished` 4, `progress` 4, `done` 1 — `_Capture` reads remote jobs the same as local ones |
| Does `--quiet all` parse? | Yes, to `{Quietness.ALL}` under Snakemake 9.16.3 |
| Does `--cores` throttle submission? | **No.** Under `--cores 1` against a profile's `jobs: 20`, all three jobs still started at 2.2 s. `--cores` governs local scheduling, not how many jobs reach the queue |

That last one retired the reason the code was written for. Withholding
CompareM2's default `--cores 4` under `--profile` is kept, but for the smaller
true reason: a profile's values arrive as argparse *defaults*, so a number
nobody typed would quietly replace a profile's own `cores:`.

**`runtime` in a profile is parsed as seconds, and the resource is minutes.**
`runtime: 60` becomes `Resource("runtime", 1)` — a one-minute walltime — while
`runtime: "12h"` becomes 720. Anyone writing `runtime: 240` for four hours gets
four minutes and every job dies. The installation docs carry this as a warning.

**The CLI path is no longer unverified** — that was written while the
environments below were unsolvable, and the next section is the run that closed
it: `comparem2 --demo --profile <slurm>`, 11 of 11 steps through the queue.
~~What is still unverified is the TUI's *rendering* under a profile, which needs
a terminal, and `cancel.stop_slurm()`, which no run has called.~~ **Both run on
GenomeDK on 2026-11-08**; see *The TUI under SLURM, and `s`* below.

### The TUI under SLURM, and `s` — 2026-11-08

On `fe-open-02`, reached through thylakoid's ControlMaster socket, from the
uncommitted working tree in
`<project>/comparem2/gaps-1108`, the `slurm`
profile, the TUI in a detached tmux session read with `capture-pane`.
`--tui --until bakta` over the four *E. faecium* genomes:

- **Rendering:** the header, the table, the `SLURM run id …` line, four
  `▸ bakta` lines, the spinner and the indeterminate bar all drew as they do
  locally. Four jobs were running on `cn-1040`, `cn-1057` and `cn-1060` 15 s
  after `r`.
- **`q` then `s`:** `Asked SLURM to cancel run e0003c50-…`, exit 130. `sacct`:
  all four `CANCELLED by 6768`, ending at 14:22:08, the second `s` was pressed.
  `squeue` showed them in `CG` for under a minute after.
- **Two defects, both fixed the same day and re-run:**
  - the dialog said **"1 job started"** over four running jobs. It counted
    rows, and a genome-scope tool is one row. It now counts live job ids, with
    the rows as a floor. Re-run: "4 jobs started".
  - **every `s` left the lock behind**, with "The output directory is still
    locked". Snakemake learns the jobs are gone at its next poll of the queue,
    after the 10 s `SETTLE`, and the process then exits. `departure()` now
    releases a lock that survives `s` through `unlock()`. Re-run: `Released the
    output directory's lock.`, no `.snakemake/locks`, and all four cancelled.
- **The stopped directory then resumed**, plain CLI, `--until amrfinder`
  through SLURM into a fresh `--databases` holding only a link to `bakta`:
  exit 0 in 244 s, 10 of 10 steps, 8 SLURM jobs `COMPLETED`. `download_amrfinder`
  ran on the login node into `dbroot/amrfinder/2026-10-29.1`; AMRFinder's log
  names it. 8 / 8 / 12 / 9 lines, the 2026-09-03 counts; the duplicate pair
  identical; 116_2's md5 `a2d53fef…` the same as thylakoid's.

**Not covered:** `y` under SLURM, and `s` while a download is running on the
login node.

**`$SNAKEMAKE_PROFILE` submits, verified on GenomeDK 2026-09-08** against
Snakemake 9.16.3 — the pinned version — with `SNAKEMAKE_PROFILE=slurm` and no
`--profile` on the command line. A bare name, resolved by Snakemake in
`~/.config/snakemake`, which is the case the flag never exercised.

| Command, variable exported | What happened |
| --- | --- |
| `comparem2 --demo` | `execution: slurm ($SNAKEMAKE_PROFILE)`, then `Using profile slurm` from Snakemake. **11 of 11 steps, 10 jobs** under one run id `e8e98e63…`, all COMPLETED on `cn-1060` and `cn-1103` at 14–16 s each |
| `--demo --until seqkit --profile none` | `execution: local (--profile none, overriding $SNAKEMAKE_PROFILE)`. No profile loaded, ran on the frontend, `sacct` empty |
| `--setup --until seqkit` | Deployed one environment. No profile loaded, nothing submitted |

**The 10 min 06 s that run took was 8 min 05 s of `perl` environment build on
the frontend**, against 1 min 20 s from the first submission to the last of the
11 steps. The prefix held `basic` and not `perl`, so this is the cost `--setup`
exists to move out of a run — and it is paid on the login node, not inside an
allocation.

Resources are unmeasured. The generated rules declare `threads:` and no
`mem_mb` or `runtime` (`snakefile.py:113`), so a profile's `default-resources`
decides every job, and there is no peak-RSS figure for any rule in this repo.

## Six environments, and a SLURM run that used them

**Fixed 2026-09-07 by splitting `main` into five.** `comparem2 --setup` builds
all six on GenomeDK, and `comparem2 --demo --profile <slurm>` then ran to
completion through the queue:

| | |
| --- | --- |
| steps | **11 of 11**, 78 s wall (11:35:14 → 11:36:32) |
| SLURM jobs | **10**, all `COMPLETED`, on `cn-1086` and `cn-1093` |
| report | 39,854 bytes |
| cross-check | duplicate pair at **100.00% ANI** and **0.00000** mash distance |

The environments and what landed in each, verified by the binaries present:

| Environment | Tools | Size |
| --- | --- | ---: |
| `basic` | seqkit, skani, snp-dists, fasttree, treecluster, curl, tar | 55 MB |
| `perl` | mashtree, mlst, panaroo | 543 MB |
| `annotation` | bakta, amrfinder | 83 MB |
| `gtdbtk` | gtdbtk | 62 MB |
| `carveme` | carveme, biosynthesis | 102 MB |
| `checkm2` | checkm2 | 645 MB |

**1.4 GB for all six**, by `du` on the prefix — but conda hardlinks shared
packages, so that is a deduplicated figure and **not comparable** to the 7.7 GB
recorded below for the two-environment layout, which was measured differently
on a different machine. Neither number includes the package cache. Treat the
7.7 GB in the older sections as the historical figure it is.

The database downloads did not run — `--demo` needs none — so the four
`download_*` rules remain unexercised under a profile, `localrules` and all.

## Broken since 2026-12-07: treecluster in a fresh linux-64 `basic`

Found by the weekly environments run of 2026-12-07 (47850326927).
`build (basic, ubuntu-latest)` gave `TreeCluster.py --version` exit 1,
`SyntaxError: invalid syntax`, and `demo (ubuntu-latest)` failed in the
`treecluster` rule. The solve took `python-1.6-0` alongside the
`openssl-4.1.1` that a new curl build pulled in. The cause and the fix are in
DECISIONS.md, 2026-12-09. The 2026-11-23 lock had `python-3.15.2`. Both arm
jobs passed, because the OpenSSL 4 curl had no linux-aarch64 build that day.

**Every 3.5.2 install that builds `basic` on linux-64 from 2026-12-07 on has
a treecluster that cannot start.** An environment built before then is
unaffected. The fix is two specs in `BASIC_ENV`, a Python floor and
CPython only, and it is unreleased. With the floor alone, the workflow run
48406546808 built `basic` and passed both demos, on GraalPy's Python
3.10.8. **With both specs, the workflow run 48485013619 (2026-12-10) built `basic`
on all three platforms and passed both demos.** The linux-64 lock has
CPython 3.15.2, OpenSSL 3.6.5 and curl 8.24.0 build `h4c5f8ca_0`.

## Broken in 3.5.1, fixed in 3.5.2: checkm2 on glibc 2.41 and later

Found 2026-10-26 by the weekly environments run (40304322202), the first on
the `ubuntu-26.04` runner image: `checkm2 --version` exit 1,
`libtensorflow_cc.so.2: cannot enable executable stack as shared object
requires: Invalid argument`. The solve matched the green 2026-10-19 run —
`libtensorflow_cc-2.19.1-cpu_h944eb50_55` both weeks, then on `ubuntu-24.04`.
The host changed, not the environment. **Every 3.5.1 install on glibc 2.41+
(Debian 13, Ubuntu 25.04 on) has a checkm2 that cannot start.** thylakoid
(glibc 2.36) and GenomeDK's login node (2.34) are unaffected.

**Which builds ask for an executable stack**, read from `PT_GNU_STACK` in the
shared objects of the conda packages themselves:

| `libtensorflow_cc` | linux-64 | linux-aarch64 |
| --- | --- | --- |
| 2.17.0 (build 3), 2.18.0 (builds 2 and 52) | RW | RW (2.18.0) |
| 2.19.0 (build 53), 2.19.1 (build 55) | **RWE** | RW (2.19.1) |
| 2.21.0 (builds 0 and 50) | RW | no build |

The rest of the 2.18.0 stack is RW too — `libtensorflow_framework` and the 69
objects in `tensorflow-base`, CPU and CUDA 12.6 builds alike — and so is every
shared object in the capped environment's solve: 680, across 136 of its 137
packages (prodigal was not fetched; it is a program, not a library). checkm2
reached 2.19 on 2026-10-04, when its bioconda build 2 widened `2.17.*` to
`>=2.17,<2.20`; the 3.5.1 release check on 2026-10-12 ran on thylakoid, which
loads it.

**The fix, `conda-forge::tensorflow>=2.17,<2.19`, executed on thylakoid
2026-10-26.** CPU builds, `checkm2 predict` over 116_2, E8202 and SRR24 against
the same database:

| | TensorFlow | keras | numpy | scikit-learn | DIAMOND |
| --- | --- | --- | --- | --- | --- |
| A, the 2026-09-02 environment | 2.17.0 | 3.11.2 | 1.26.4 | 1.6.1 | 2.1.11 |
| B, with the ceiling | 2.18.0 | 3.15.1 | 2.5.4 | 1.9.1 | 2.2.8 |
| C, without (what 3.5.1 solves) | 2.19.1 | 3.15.1 | 2.5.4 | 1.9.1 | 2.2.8 |

**`quality_report.tsv` byte-identical in all three**: completeness 100.0 for
each genome, contamination 0.47, 3.42 and 1.54. So the ceiling changes nothing
on a host that could already load 2.19. The new `check.py` exercise gave
`general 6.38 contamination 4.30 specific 2.17` in all three. B and C print
scikit-learn's `InconsistentVersionWarning` unpickling a scaler saved under
1.6.1 — checkm2's own `scikit-learn >=1.6.1`, not the ceiling, and the output is
unchanged. Called directly, CheckM2 dropped `116_2 duplicate.fna` (`File does
not exist: …/116_2 duplicate.gff.4`); the pipeline renames it first, so this
was not the duplicate-pair check.

### The 3.6.1 release check, 2026-12-19

3.6.1 is 3.6.0 plus the report's wide layout, and nothing else that a run
executes: no command, environment or database changed, so no tool was run
again. What ran is the report. `render_report` at 3.6.1, over a copy of
the 2026-12-18 showcase run on thylakoid, gave the checked-in example
report; against the one rendered before the version bump it differs only
in the version and the time. 445 unit tests pass on the laptop.

### The 3.6.0 release check, thylakoid, 2026-12-18

In `/evo/postdoc/cm2-upgrade-3.6.0/`: one checkout, a fresh conda prefix and
a fresh databases root, with GTDB linked in read-only from thylakoid's
existing databases root (*Where things live on thylakoid*) to spare 60.8 GB. Four *E. faecium* test
genomes, all fourteen tools, `--cores 20`.

- **v3.5.2 as installed today is broken.** Its `basic` environment solved to
  `python-1.6-0` with `openssl-4.1.1`, and TreeCluster died with
  `SyntaxError: invalid syntax`. With `--keep-going` the other tools finished:
  20 of 22 steps.
- **Bakta's database download failed once and then worked.** `bakta_db`
  fetched and checked its 1.34 GB, then failed refreshing its bundled
  AMRFinderPlus database (`amrfinder_update --force_update`, error code 1).
  The same command in the same environment, run by hand minutes later:
  database 2026-10-29.1, exit 0. Re-running v3.5.2 fetched it. Not caused by
  CompareM2's own AMRFinder fetch, which had finished 80 s before. So one
  NCBI hiccup in a first run costs Bakta and everything after it, with no
  retry outside a cluster profile, in 3.5.2 and 3.6.0 alike.
- **The upgrade, in place**: the same checkout moved to the release branch
  (`d20ffb0`), `pixi install`, the same `--output`. Dry run, then run: exit 0
  in 40 s, 14 jobs. **AMRFinder** on four genomes, after one fetch of its
  database into `<databases>/amrfinder`, because its rule changed. **seqkit,
  skani, snp-dists, FastTree and TreeCluster**, because `basic` changed: it
  now has CPython 3.15.3 and OpenSSL 3.6.5. **No database was fetched again,
  and CarveMe, GTDB-Tk, Panaroo and biosynthesis did not re-run.** A second
  run: *Nothing to be done*, in 2 s.
- **Every re-run output is byte-identical to v3.5.2's**: seqkit, skani,
  snp-dists, FastTree, and AMRFinder for all four genomes. TreeCluster, which
  3.5.2 could not run, puts all four in one cluster, duplicate pair included.
- **Control, `master` at `5151dfb`** (the Python floor without the download
  fix), dry run over the v3.5.2 directory: `download_checkm2` did **not**
  re-run. See DECISIONS.md, 2026-12-18, for what that does and does not show
  about GTDB.
- **The first attempt at the upgrade, from a second checkout, re-ran
  CarveMe, GTDB-Tk and Panaroo too**, as *"Code has changed since last
  execution"*. Their commands name the absolute path of CompareM2's own
  scripts (`carve_scip.py`, `steps.py`) and, for GTDB-Tk and Panaroo, of the
  Python running CompareM2. So installing CompareM2 anywhere else re-runs
  them in an existing output directory, biosynthesis and the trees with them.
  An in-place upgrade does not. A bioconda update keeps the path unless the
  environment's Python changes minor version. **Not fixed.**

### The 3.5.2 release check, 2026-10-26

3.5.2 is 3.5.1 plus the ceiling and nothing else: master carried no code
change between the v3.5.1 tag and this branch.

- **On the runner image that broke 3.5.1, the environments workflow on the
  branch (40404794452), `ubuntu-26.04`: 8 of 8 jobs green**, demo included. checkm2 solved
  `libtensorflow_cc-2.18.0-cpu_h032bec7_52`, `checkm2 --version` exit 0, and
  the model exercise gave exactly thylakoid's `general 6.38 contamination 4.30
  specific 2.17`.
- **The upgrade, on thylakoid**: 3.5.1 from a fresh clone of the tag with a
  fresh conda prefix, `--until checkm2` over 116_2, its spaced duplicate, E8202
  and SRR24, exit 0 in 132 s; then the branch over the same `--output` and
  prefix, exit 0 in 76 s. **The upgrade re-ran checkm2 and nothing else** —
  `--dry-run` gave the reason as "software environment definition has changed
  since last execution", and `download_checkm2` did not run. The two
  `quality_report.tsv` are byte-identical, and the duplicate pair agrees at
  100.0 / 0.47.
- **A GPU host gets CUDA builds**: 3.5.1 solved `tensorflow-base
  2.19.1-cuda128…_255`, the branch `2.18.0-cuda126…_251`. readelf over every
  shared object installed: **none of the 706 in the 2.18 environment asks for
  an executable stack; in the 2.19.1 one, four do** — `libtensorflow_cc`,
  `libtensorflow` and the two TFLite wrappers, the list
  conda-forge/tensorflow-feedstock#455 gives.

- **On GenomeDK through SLURM, 2026-10-27**: master at 7a7248c (`__version__`
  read back as 3.5.2) from a fresh clone, a fresh conda prefix, the `slurm`
  profile, the frontend on `fe-open-02`. **`--demo` 11 of 11 steps, exit 0, 10
  SLURM jobs, report 41,617 bytes**, in 705 s — slower than 3.5.1's 183 s
  because every environment was built, not reused. **`--until checkm2` over
  the E. faecium set, exit 0 in 869 s**: SLURM 6493783 `COMPLETED 0:0` on
  `cn-1053`, 5 m 03 s on 8 CPUs, `tensorflow-base 2.18.0-cpu…_52`, and the
  `quality_report.tsv` **byte-identical to thylakoid's**.

**Not covered:** linux-aarch64, where 2.18.0's `libtensorflow_cc` is RW, read
from the package, not run.

**Published 2026-10-27 at 20:24:48Z**, when
[bioconda-recipes#70819](https://github.com/bioconda/bioconda-recipes/pull/70819)
merged. 3.5.2 is what `conda install comparem2` gives.

## Known broken: the `main` environment no longer solves, anywhere

*Superseded by the split above; kept because the diagnosis is what justified
it, and because the same failure will recur in any group that co-solves too
much.*

2026-09-07. `comparem2 --setup` builds `checkm2` and then fails on `main` with
`LibMambaUnsatisfiableError`. **This is not machine-specific and not new
configuration — it is channel drift.** The identical spec built a working
6.0 GB environment on thylakoid on 09-03; re-solved there on 09-07 it fails
after **6 min 46 s**, and on GenomeDK after **4 min 07 s**.

The conflict is the Perl stack. `perl-bioperl` cannot be placed, and that takes
`mlst` and `panaroo` (via `prokka`) with it, while `mashtree` wants
`perl >=5.32.1,<5.33` and `perl-bio-samtools` is offered only as builds needing
perl 5.26.2 or 5.22, and `snp-dists` wants `libzlib >=1.3.1` against blast's
`zlib <1.3.0`.

A valid answer still exists in the channel — thylakoid's working environment
holds `perl-bio-samtools-1.43-pl5321h577a1d6_6`, a perl-5.32.1 build with
zlib 1.3.2, and `conda search` on GenomeDK lists that exact build. The solver
no longer finds the path to it.

Ruled out by measurement, so as not to be re-tried:

- **`_python_rc` / python 3.14rc is a red herring.** It appears high in the
  explanation tree but the same branch says python 3.7–3.13 "can be installed".
  An earlier note here blamed it; that was a misreading.
- **Pinning `curl` and `tar`**, the two specs with no floor, does not fix it —
  `curl>=8` plus `tar>=1.34` fails the same way.
- **`channel_priority: strict`** does not fix it. GenomeDK is on `flexible`,
  which was the obvious suspect; the strict solve fails after 4 min 07 s.

**What does work: an explicit lock.** `conda list --explicit` from thylakoid's
surviving environments is saved at `envs/locks/` — 394 packages for `main`, 130
for `checkm2`. On GenomeDK, `conda create --dry-run --file main.linux-64.lock`
returns **exit 0 in 6.9 s**, against 4 min 07 s to fail from floors.

Nothing reads those files yet. Adopting them means `render_envs()` shipping a
lock instead of a floors-only yaml, which is a change to the pinned surface and
to how a tool version is updated, so it is a decision rather than a fix.

### A third environment solves it, measured

Splitting the perl tools out restores the ability to solve at all. Measured on
GenomeDK 2026-09-07, `conda env create --dry-run` per subset:

| Subset | Result | Time |
| ------ | ------ | ---: |
| mashtree, mlst, panaroo | **solved** | 91 s |
| the other nine, plus curl and tar | **solved** | 33 s |
| those nine plus mashtree and mlst — i.e. only panaroo moved out | failed | 131 s |
| panaroo alone | solved | 69 s |
| mashtree, mlst | solved | 57 s |

So the split has to be all three perl tools, not just panaroo: moving panaroo
alone still fails. Together the two halves solve in 124 s where the single
environment fails after 4 min 07 s.

This is the same shape as the reason `checkm2` is already separate — an
incompatibility no one environment can hold — and it is the reason
`catalogue.py` would need for a third.

Sizes are **unmeasured**; these were dry runs. 341 packages in the perl subset
and 208 in the other, with 146 appearing in both. Conda hardlinks from the
package cache, so duplication should cost far less than twice the disk, but
that has not been checked either.

Untested: solving is not running. Under the rule at the top of this file, a
split would put all fourteen tools back to unverified until they are executed
again.

Two related facts from the same session:

- **GenomeDK compute nodes have no outbound network** — a job there died with
  `CondaHTTPError: HTTP 000 CONNECTION FAILED for url
  https://conda.anaconda.org/...`. That a human runs `--setup` on the frontend
  is ordinary practice and not worth recording; what mattered is that the four
  `download_*` rules are *rules*, so under a profile Snakemake submitted them
  too, and the 60.8 GB GTDB fetch would have died on a node with no route out.
  They are now `localrules`, which was verified to work: given
  `localrules: fetch`, `fetch` ran on `fe-open-01` and a sibling rule went to
  `cn-1050` in the same run.
- Non-interactive SSH to GenomeDK is refused (`publickey,keyboard-interactive`)
  until an interactive login warms a ControlMaster socket. `hpc.env` in the repo
  root configures the rest.

## Tool verification: 14 of 14

**Verified means executed** on the four *E. faecium* test genomes and producing
correct-looking output. It never means "installed" — see
[DECISIONS.md](DECISIONS.md#a-solve-is-not-a-working-environment).

**All fourteen have now been executed under conda deployment**, which since
2026-09-03 is the only way a tool arrives — the dates below are the first
execution of each command line, mostly under the pixi environment that no longer
carries the tools. See *Two environments, every tool deployed* below for the run
that closed that gap.

| Tool | Verified | Evidence |
| ---- | -------- | -------- |
| seqkit | 09-02 | per-contig lengths and GC; identical stats for the duplicate pair |
| checkm2 | 09-02, 09-03 | 100% complete all four, 0.47% contamination for the duplicate pair; `--database_path` wants the `.dmnd` **file**, not its directory. First run via the since-deleted `--isolated-launcher`; now the one tool with its own deployed environment |
| bakta | 09-02 | 4/4 against db v6.0 light; db `software-min` 1.11 against bakta 1.12.1 |
| amrfinder | 09-02, 09-03, 11-07 | 7 / 7 / 11 / 8 genes; database fetched by the pipeline itself. Re-run under `--use-conda` on 09-03 — byte-identical output, and the fetch and analysis rules shared one deployed environment; see below. On 11-07 with the database under `--databases`, byte-identical again; see *Known broken or unfinished* |
| mlst | 09-02 | ST32 / ST32 / ST117 / ST78 — duplicates agree |
| mashtree | 09-02 | duplicate pair at distance 0.00000 |
| treecluster | 09-02 | needed `--threshold`; v2's defaults adopted |
| skani | 09-02 | `-c 70` accepted; duplicates at 100.00% ANI; also writes an `.af` matrix |
| panaroo | 09-02 | 3,780 clusters, 2,091 core; core alignment 1,934,948 bp |
| snp-dists | 09-02 | 0 SNPs between the duplicate pair, identical gap counts |
| fasttree | 09-02 | at `threads=1`; duplicates at 0.0 branch length. `threads=1` is now measured, not assumed — FastTreeMP buys nothing here; see below |
| carveme | 09-02, again 09-04 | 4/4 SBML models. `carve_scip.py` took one *E. faecium* genome from ~9 min and a truncated model to **50 s and 1,743 reactions** — but that fix **does not generalise**: measured 09-04, three of seven *S. aureus* genomes still hit the 600 s ceiling under both SCIP builds, at 1,236–1,263 reactions against 1,609–1,636. See below, twice |
| gtdbtk | 09-02 | all four *E. faecium* at 99.0–99.2% ANI against a 95.0 radius, `ani_screen`; duplicates identical. Six defects had to be fixed first — see below |
| biosynthesis | 09-03 | 13-step Snakemake run, `--until biosynthesis`, exit 0. **3 s a genome** then, 3.4–6.6 s after the 09-10 biomass-precursor columns, duplicate pair identical, and byte-identical to the same probe run against the PyPI wheel on macOS. Calibration re-measured 09-10 on the 30-compound panel: **29 of 30 for the curated `iML1515` and for CarveMe drafts of five prototrophs alike** — see below |

### GTDB-Tk: six defects, none of which a solve would show
Found 2026-09-02 while making the tool runnable. Each was invisible because the
rule had never been executed, and the first two were described in comments as
though they already existed:

1. **The batchfile was never written.** `--batchfile` named a path no rule
   created, so the command would have died on its first line. Now `Tool.files`.
2. **The summaries were never merged.** GTDB-Tk writes `bac120` and `ar53`
   separately, so the declared `gtdbtk.summary.tsv` could not appear and the
   job would have failed on a missing output even with a working command. Now
   `Tool.post`.
3. **`--skip_ani_screen` does not exist in 2.7.2.** It belonged to the versions
   that screened with Mash; 2.7 screens with skani and dropped the flag.
   `unrecognized arguments` was the only way to find this, short of reading the
   installed tool's `--help` — which is how it was found.

4. **The database was the wrong release**, upstream of all of the above. The
   catalogue pointed at r226; `gtdbtk/config/common.py` in 2.7.2 reads
   `COMPATIBLE_REF_DATA_VERSIONS = ['r232']`, so the tool would have rejected
   the data *after* a 141.4 GB download. r232 is 60.8 GB, less than half,
   because it replaced FastANI's reference genomes with skani sketches.

The last two needed the real run, and both were in the fix for (2):

5. **`python -m comparem2.steps` could not import its own package.** pixi
   provides it through a relative `PYTHONPATH=src`, and a Snakemake rule runs
   with the output directory as its working directory, so `src` did not
   resolve. The classification succeeded and the run then died at the last
   line with `ModuleNotFoundError`. The step is now named by absolute script
   path, and `steps.py` imports nothing from its own package so that it can
   run as a plain script — with a test to keep it that way.
6. **The merge counted the same file twice.** `classify_wf` writes
   `gtdbtk.bac120.summary.tsv` into both `--out_dir` and `--out_dir/classify`.
   Both were passed as candidates because the documentation does not say which
   it uses, and unioning the matches would have merged four genomes into an
   eight-row table. The patterns are candidate *locations* for one file, so
   they now deduplicate by basename.

### GTDB-Tk, end to end
Completed 18:57 on 2026-09-02, `CM2_EXIT=0`, report written. Classification
itself took **17 seconds** for four genomes: r232 ships skani sketches, every
genome cleared the ANI pre-screen, and the identify and align steps were
skipped entirely. The 60.8 GB download was 100% of the wall time.

| | |
| --- | --- |
| all four genomes | `s__Enterococcus_B faecium` — `_B` is GTDB's split genus, not a typo |
| ANI / radius | 99.18, 99.18, 99.13, 99.03 against 95.0 |
| aligned fraction | 0.917, 0.917, 0.908, 0.872 |
| method | `ani_screen` for all four |
| **the duplicate pair** | **identical on every column** — the cross-check holds for the thirteenth tool |

The four questions this file said to ask, answered against the real file:

1. `closest_genome_reference_radius` **exists** under exactly that name, so the
   report's ANI colouring is live rather than silently degraded to plain text.
2. `classification_method` is `ani_screen` — 10 characters, against the
   51-character synthetic worst case. No column-width problem.
3. `user_genome` holds the **batchfile's genome id**, so it joins to every
   other section without translation.
4. The merged file is one header and four rows. Only `bac120` exists for an
   all-bacterial set, and `merge-tsv` tolerated the absent `ar53`.

The summary carries **20 columns, not the 18 the documentation lists** —
`closest_placement_radius` and `translation_table` are extra. Reading columns
by name rather than by position is why that cost nothing.

### GTDB-Tk against a trimmed package, for CI — 2026-10-27
`tests/environments/gtdb_mock.sh` built a **40 MB** package (157 MB unpacked)
from the r232 one on thylakoid: the real marker HMMs, taxonomy, radii, masks
and RED tables, a skani database of five species representatives in place of
the 80 GB one, and no `msa/`, `pplacer/` or `split/`. Against it, GTDB-Tk 2.7.2
classified the four test genomes in 2 s, and its summary was **identical in all
20 columns** to the real package's — `other_related_references` included,
because *E. lactis* at 94.35% is the only neighbour either one reports. Then
through the pipeline, `--until gtdbtk`, 19 s, report written, and
`check.py gtdbtk` passed; against an older run missing `116_2_duplicate` it
failed, as it should.

**Covers the ANI-screen path only.** Every genome here clears the screen, so
identify, align and pplacer never run, and the package has nothing for them.
**Green in CI** on 2026-10-27, run 40501843644: the `gtdbtk` job fetched the
package from the `ci-data` release (md5 `4f155d4b…`), and `check.py gtdbtk`
passed on all four genomes, 72 s for the job.

### The gtdbtk report section is written, and now validated on real output
`_section_gtdbtk` exists and renders: the lineage every genome shares stated
once, then a column per rank where they diverge, ANI coloured against *that
reference's* species radius rather than a global 95%, and a note when a genome
carries no species name. Twelve tests, including a real render.

Rendered from the real summary at 18:57: the shared lineage collapsed to
`Bacteria › Bacillota › Bacilli › Lactobacillales › Enterococcaceae ›
Enterococcus_B`, one Species column, ANI green against the 95.0 radius. The
renderer ran; the generic fallback did not.

It was written before the tool had ever produced a file, so its own tests are
still synthetic; what they could not answer is answered above. The header check
that would have degraded it to the generic table stayed in, and the 20-column
reality it did not expect cost nothing because columns are read by name.

Still untested there: an archaeal genome, so the `ar53` half of the merge and
the two-domain column layout have only ever seen fixtures.

### CarveMe was nine minutes for the wrong reason
Traced 2026-09-02. Nothing in CarveMe's Python is slow. Of the 609.3 s a genome
took (116_2, 2,588 proteins, 24 idle cores): DIAMOND 1.8 s, loading the universe
model 1.7 s, scoring reactions 4.0 s, writing the SBML 0.9 s — and **601 s in
the MILP**, which is CarveMe's own hardcoded 600 s limit expiring. So no rewrite
of the pipeline's or CarveMe's Python could have reached 2% of it.

The MILP is not hard. It is the solver build. Same machine, same interpreter,
same carveme 1.6.6, and a byte-identical problem — written out from each build,
md5 `fba2ad10…` both times:

| SCIP | MILP | status | model | annotated rx dropped | total |
| ---- | ---: | ------ | ----- | -------------------: | ----: |
| conda-forge 10.0.3, as shipped | 601 s | timelimit | 1,193 rx / 750 met | 253 | 609.3 s |
| the same, `presolving/milp/maxrounds=0` | 42.7 s | gaplimit | 1,742 rx / 1,175 met | 44 | 50.8 s |
| PyPI wheel 10.0.2 | 9.8 s | optimal | 1,738 rx / 1,176 met | 45 | 17.6 s |

The wheel does not link PaPILO and the conda-forge builds do
(`printExternalCodeVersions()`). Not the SCIP version: conda-forge 10.0.2
carries PaPILO 3.0.0 and was still in the MILP when it was stopped at 300 s,
seven times the 43 s the same version takes with the presolver off. Not symmetry
handling: `misc/usesymmetry=0` ran to the 900 s limit.

**And the shipped run returns a worse model, not just a later one** — 253 of
1,069 annotated reactions dropped against 45. E8202 (3,185 proteins) repeats
it: 908.1 s and 261 dropped, against 16.7 s and 45.

Reduced to the `scip` command line, no CarveMe and no Python — one build
(conda-forge 10.0.3 / SoPlex 8.0.3 / PaPILO 3.0.1), one written-out problem,
`limits/gap 0.001`:

| run | reported | time | primal | dual |
| --- | -------- | ---: | -----: | ---: |
| `read lp; optimize` | time limit | 300.0 s | 913.500 | **935.696** |
| `read lp; read sol_947; optimize` | gap limit | 4.3 s | **947.500 accepted as feasible** | 947.796 |
| `read lp; read sol_943; optimize` | **optimal** | 5.1 s | 943.500 | 943.500 |
| `read lp; set presolving milp maxrounds 0; optimize` | **optimal** | 7.5 s | **947.500** | 947.500 |

Three different objective values out of one build and one file, two of them
labelled optimal, and a dual bound 11.8 below a point the same build certifies
feasible.

**But "optimal" is not well defined on this problem, so the fix is not framed as
recovering the optimum.** `minmax_reduction` couples each flux to its indicator
with bigM=1e3 against eps=1e-3, and both of those points are feasible only to
tolerance: 5.4e-11 and 5.0e-11 on the constraints, but exactly 1e-6 on
integrality against a default `feastol` of 1e-6 — and **rounding the binaries to
exact integers makes the remaining LP infeasible for both**, checked
independently of the solver's own checker. A SCIP maintainer would be within
their rights to call that a scaling problem rather than a presolve bug, which is
how it should be reported. What survives either reading is the ordering: with
this presolver the run is 12–60x slower and keeps a quarter fewer of the
reactions the annotation supports.

Fixed by `src/comparem2/carve_scip.py`. **Verified through the pipeline on
thylakoid at 19:22**, one genome, `--until carveme`: bakta then carveme, 3/3
steps, exit 0, report written. The carveme rule took **50 s** wall (19:21:21 to
19:22:11), and the report counts **1,743 reactions / 1,175 metabolites / 728
genes** for 116_2. The counts in the table above are of distinct SBML reaction
and species ids and run one reaction lower than the report's own parse.

The log line to grep for when a genome takes nine minutes again is
`carve_scip: presolving/milp/maxrounds=0`.

Worth reporting upstream — every conda install of CarveMe has this.

### And it does not generalise: the slow instances are the genomes, not the build
Measured 2026-09-04 on thylakoid, four solves in parallel on 24 cores, through
`carve_scip.py` exactly as the rule invokes it, against the Bakta proteins the
09-02 seven-genome *S. aureus* run had already produced. `cdcdbc7` now prints
SCIP's own account of each solve, which is where these numbers come from.

conda-forge SCIP 10.0 / pyscipopt 6.2.1, PaPILO linked, presolver off — the
shipped configuration:

| genome | status | gap | MILP | model |
| ------ | ------ | --: | ---: | ----- |
| NCTC8325 | **optimal** | 0 | 10.3 s | 1,609 rx / 1,097 met |
| N315 | timelimit | 1.475% | 600.0 s | 1,246 rx / 833 met |
| MRSA252 | timelimit | 1.430% | 600.0 s | 1,263 rx / 844 met |
| GCF_026920295.1 (draft) | timelimit | 1.482% | 600.0 s | 1,236 rx / 823 met |

PyPI wheel, same pyscipopt and SCIP versions, **no PaPILO** among its external
libraries (SoPlex 8.0.2, CppAD, ZLIB, TinyCThread, AMPL/MP, Nauty, sassy,
Ipopt) — the build the section above proposes as the alternative fix:

| genome | status | gap | MILP | model |
| ------ | ------ | --: | ---: | ----- |
| NCTC8325 | gaplimit | 0.033% | 11.5 s | 1,629 rx / 1,107 met |
| N315 | timelimit | 1.042% | 600.0 s | 1,245 rx / 834 met |
| MRSA252 | timelimit | 2.064% | 600.0 s | 1,251 rx / 828 met |
| GCF_026920295.1 (draft) | timelimit | 1.881% | 600.0 s | 1,242 rx / 828 met |

Five things follow, and four of them close a door:

1. **The A/B is clean.** The conda-forge column reproduces 09-02 exactly — the
   same 1,609 / 1,246 / 1,263 / 1,236 reactions and the same metabolite counts,
   two days later on a fresh invocation. This problem is deterministic.
2. **The wheel does not fix it.** The same three genomes time out, at the same
   ~1,240–1,251 reactions. PaPILO was the whole story on 116_2 and is not the
   story here: **the split is by genome, not by solver build.**
3. **Relaxing `limits/gap` would make it worse.** The gap at cut-off is
   1.0–2.1%, so a 2% tolerance would stop *sooner* on an equally sparse
   incumbent. This looked like the cheap fix before the number existed.
4. **More time is already ruled out** — N315 at 3,600 s (09-02) still returned
   `timelimit`, with 7 reactions fewer than the 600 s run.
5. **The objective barely moves while the model changes by a third.**
   MRSA252's incumbent scores 920.4 against NCTC8325's *converged* 907.1 on the
   wheel — higher — with 1,251 reactions against 1,629. CarveMe's objective does
   not reward reaction count, so its near-optimal region holds networks of very
   different size and which one comes back depends on the search path. That is
   the formulation, not SCIP. Even the converged genome is build-dependent:
   1,609 rx at objective 916.3 under conda-forge, 1,629 at 907.1 under the wheel.

So the reaction deficit is **not** a solver-build artefact, is not bought off
with time, and is not a gap tolerance away. What is left is disclosure — the
status has to reach the report and `biosynthesis`, and does not yet — plus a
question about degenerate optima that belongs upstream.

**Not measured, and it decides how bad this is:** whether the sparse models drop
reactions the annotation supports. The `annotated rx dropped` column above (253
against 44) is what convicted the shipped build on 116_2; the equivalent has
never been computed for these three. Until it is, "1,236 rx against 1,609" says
the models differ, not that the small ones are wrong.

### `presolving/milp/maxrounds` does not exist without PaPILO
Found 2026-09-04 while building the wheel environment for the A/B above, and
fixed in `b6ad30d`. `setParam` raises `KeyError('Not a valid parameter name')`
on a SCIP that does not link PaPILO, so `carve_scip.py` died at the first solve
— exit 1, no model, four for four. The wrapper's own docstring says it "must not
be the reason a run fails", and it had made the build it recommends unusable.
The parameter is now set inside a `try`, and its absence is reported as what it
is: nothing to disable.

### `carve` was overwriting Bakta's feature table
Found 2026-09-02 while tracing the above, and unrelated to speed. `carve`
derives its DIAMOND output path from its *input* path, so
`carve …/bakta/<sample>.faa` wrote `…/bakta/<sample>.tsv`. In the run of that
morning, `samples/116_2/bakta/116_2.tsv` holds 12-column DIAMOND hits against
BiGG gene ids, not Bakta annotations.

Nothing caught it because nothing depends on that file: Bakta declares only its
GFF3 and its FAA, and the report reads the GFF3. The wrapper now links the FAA
into CarveMe's own directory and points `carve` at the link, so the hits land in
`carveme/<sample>.tsv`, where they are a declared output. Confirmed in the 19:22
run: `bakta/116_2.tsv` still opens with `# Annotated with Bakta / # Software:
v1.12.1`, and the DIAMOND hits are in `carveme/116_2.tsv`.

### biosynthesis, executed 2026-09-03 — and what has *not* been executed
`biosynthesis.py` was run directly, against 11 real CarveMe models on this
machine: the four *E. faecium* from `results_full13` and the seven *S. aureus*
from the `verify` run, plus `iML1515` as an external control. 1.2–1.8 s a
genome — negligible against the 50 s `carve` takes — and the `116_2` /
`116_2 duplicate` pair produces byte-identical tables.

| model set | de novo | upstream | no route | absent |
| --- | ---: | ---: | ---: | ---: |
| `iML1515`, curated *E. coli* | **31** | 0 | 1 | 0 |
| 4x *E. faecium* draft | 10–11 | 6–9 | 11–13 | 2 |
| 7x *S. aureus* draft | 25–26 | 0 | 4–5 | 1–3 |

The one non-de-novo verdict on `iML1515` is adenosylcobalamin, which *E. coli*
genuinely cannot synthesise de novo. Every other call on the curated model is
the described answer — but see below: 31 is the curated number, and a draft of
the same organism returns 29.

### biosynthesis review, executed 2026-09-10 — six new models, one new ceiling
Run on thylakoid from the `ghrunner` account (the `thylakoid` account still
rejects the laptop key), in
`/evo/postdoc/cm2-envs-two/6d67b6a4fe39c742e4d740c0d883faa6_` — reframed 1.6.0,
carveme 1.6.6. Working directory `~ghrunner/biosynth-review`. The two
instruments kept are `upstream/universe_ceiling.py` and
`upstream/panel_calibration.py`; everything below was measured with those or
with one-off probes not worth keeping.

**Three genomes carved that day** with CarveMe 1.6.6 through this repo's own
`carve_scip.py`, from the proteomes bundled at
`carveme/data/benchmark/fasta/` — *E. coli* K-12 MG1655 (7.5 s solver, certified
optimum), *B. subtilis* 168 (23.7 s, certified optimum), *M. genitalium* G37
(274.9 s, gaplimit 6.9e-5). Plus the six CarveMe 1.5.0 benchmark drafts that
ship with the package.

| model | de novo / 32 | M9 | LB | complete |
| --- | ---: | ---: | ---: | ---: |
| `iML1515`, curated *E. coli* | 31 | 0.5315 | 3.4309 | 30.76 |
| *E. coli* K-12, **1.6.6, this pipeline's path** | **29** | **0.7033** | **5.2002** | 51.23 |
| *B. subtilis* 168, **1.6.6, this pipeline's path** | **29** | 0.0000 | 0.0000 | 28.80 |
| *E. coli* / *B. subtilis* / *P. aeruginosa* / *S. oneidensis* / *R. solanacearum*, 1.5.0 | 29 | 0.24–0.67 | 0.77–4.83 | 6.5–47 |
| *M. genitalium* G37, 1.6.6 | 0 | 0.0000 | 0.0000 | 1.65 |
| `116_2` *E. faecium*, `COL` `N315` `TW20` *S. aureus* | 10–26 | 0.0000 | 0.0000 | 14.9–21.1 |

`iML1515`'s M9 figure is with oxygen capped at 10 like every other compound.
**With oxygen unconstrained it is 0.8770**, measured 2026-11-11 through the
same probe, and identical whether CarveMe's ±1000 bounds are read as ±1000 or
as unbounded. That is the figure the guidance used to give as "~0.88, usually
simulated", with no source.

Every prototroph draft lands on 29 and every one misses the same two, `btn` and
`q8`. **The BiGG universe reaches all 32** — 25,348 reactions, bounds capped
at ±1000, M9 exchanges added, all 34 solves `Optimal` — so every target on the
panel as it then stood is reachable in the database, and those two are carving
losses rather than database limits. All ~1,400
solves on drafts returned `Optimal`; `M9` and `LB` match carveme 1.6.6's
`media_db.tsv` exactly; `MAX_UPTAKE = 10.0` on every compound matches
`Environment.from_compounds`.

**The `de novo` column above is over the 32-compound panel, which is what it
was measured on.** `btn` and `q8` were dropped the same day, and because they
were never `de novo` in any draft the counts do not move — only the
denominator, to 30.

### The lifestyle ceiling, executed 2026-09-15 — and it kills half the idea
`upstream/lifestyle_ceiling.py`, on thylakoid in
`/evo/postdoc/cm2-envs-two/f35bbb1ff167437785dcb4a2729c2beb_` — carveme 1.6.6,
reframed 1.6.0. **15.8 s**, no carving, no solver. This is experiment 1 of
`upstream/lifestyle.md`, the one placed first because it can kill the idea
outright, and it did.

**The universe `carve` loads is 5,532 reactions, not 25,348.** That figure is
`bigg_universe.xml.gz`, an input to CarveMe's build; `config.cfg` points
`default_universe` at `universe_bacteria.xml.gz`.

| universe | reactions |
| --- | ---: |
| `universe_bacteria` (the default) | 5,532 |
| `universe_gramneg` / `grampos` / `cyanobacteria` / `archaea` | 5,571 / 5,664 / 5,680 / 5,724 |
| union of all five | 5,948 |
| `bigg_universe` | 25,348 — **20,070 of them in no carving universe** |

The inference the whole lifestyle plan rested on — that reactions in a BiGG
model survive into the universe CarveMe carves from — is **false for exactly
the reactions the idea needs.** All nineteen markers are in `bigg_universe`.

| lifestyle | markers | bact | arch | cyano |
| --- | --- | :-: | :-: | :-: |
| photoautotrophy | `RBCh` `PSI` `PSII` `PSI_2` | no | no | **yes** |
| Wood–Ljungdahl | `CODH_ACS` `CODH4` `MTHFR5` `RNF` `HYDFDN2r` `FDH7` | **no** | **no** | **no** |
| methanogenesis | `MCR` `HDR` `FMFD_b` `CODHr` `CODH2r` | **no** | **no** | **no** |
| acceptor axis | `FRD*` `NO3R*` `DMSOR*` `TMAOR*` `SULR*` `FE3Ri` | yes | yes | yes |

Only the shared folate core of Wood–Ljungdahl survives — `FTHFLi`, `MTHFC`,
`MTHFD` are in all five, and the six reactions that make it a carbon-fixation
pathway are in none.

**The archaeal universe does not restore methanogenesis**, which reverses the
reason `--set carveme--universe=archaea` was adopted earlier the same day.
Checked as chemistry so it cannot be a naming difference: **coenzyme M, coenzyme
B and methanofuran are not metabolites of any of the five universes.**
`M_ch4_c` is in `universe_archaea` with nothing that makes it. The flag is still
right for archaea on general fit — `iAF692` overlaps `universe_archaea` at 542
of 690 reactions against 431 for bacteria — it just does not buy the column.

**Photoautotrophy is reachable, from `universe_cyanobacteria` only**: all five
of `iJN678`'s photosynthesis reactions are there, four of them in no other
universe. Not previously known and no decision taken.

So autotrophy, lithotrophy and methanogenesis are out of reach for **any**
CarveMe draft of any genome, which is a database limit and the plan's own
stopping condition. The acceptor axis is fully supported — and those are the two
halves the wrong way round from what the plan expected.

### And the surviving axis cannot be scored either, executed 2026-09-15
`upstream/lifestyle_calibration.py --curated-only`, same environment, seven
curated BiGG models, no carving. **All 7 passed the free-energy gate.** This is
gate 2 — does the answer key reproduce its own organisms — and the acceptor axis
is what the ceiling left standing, so it is the whole remaining question.

**Respiration is a yield, and no binary test finds it.** Three scorings, same
models:

| probe | E. coli vs literature | what breaks |
| --- | --- | --- |
| remove the **donor** | 6/7, **+1 extra** | `lac_so4` fires: lactate is necessary, sulfate does nothing. Every fermenter scores on every acceptor column |
| remove the **acceptor** | **2/7** | E. coli stops being an aerobe — it ferments, so no acceptor is ever *necessary* |
| **yield ratio** | **7/7** | nothing, for E. coli |

Measured on `iML1515`, max ATP drain flux, uptake capped at 10.0 — donor plus
acceptor over donor alone:

    glc_o2 2.80   glc_no3 3.00   glc_dmso 1.50   glc_tmao 1.50
    glc_fum 1.40  lac_so4 **1.00**

Six true acceptors at 1.40–3.00 and the one true negative at exactly 1.00. E.
coli ferments *and* is the textbook organism for the whole axis, which is why
both binary tests fail on the case the axis exists for.

**But the ratio does not transfer across organisms, and a sweep says no
threshold exists.** Over all 31 testable cells in the seven curated models:

| threshold | TP | FN | FP | TN | precision | recall |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| ≥1.05 | 13 | 0 | 14 | 4 | 0.48 | 1.00 |
| **≥1.20** | 13 | 0 | 13 | 5 | **0.50** | 1.00 |
| ≥1.40 | 13 | 0 | 13 | 5 | 0.50 | 1.00 |
| ≥2.00 | 10 | 3 | 13 | 5 | 0.43 | 0.77 |
| ≥3.00 | 8 | 5 | 13 | 5 | 0.38 | 0.62 |

**Precision never exceeds 0.50**, and the reason is structural: **13 of the 18
expected-false cells return `inf`**, because the donor alone yields no ATP and
any acceptor that works at all then gives an infinite ratio. No finite threshold
can exclude an infinity. A non-fermenter scores `inf` on every acceptor it can
use and on several it cannot — `iJN1463` claims nitrate, sulfate, fumarate and
methanol this way; `ac_fe3` fires `inf` for *E. coli*, *B. subtilis*,
*Synechocystis* and *P. putida*, and `FE3Ri` is in all five universes.

So the yield separates perfectly **within** a fermenter and carries no
information across organisms — which answers the plan's open question ("probably
only within") with a harder answer than it expected. A column wrong half the
time **on the curated models that are supposed to be the answer key** cannot
ship, and drafts can only be worse.

### `universe_ceiling.py` had been asking a universe `carve` never loads
Found and fixed 2026-09-15, same environment. Its default was
`bigg_universe.xml.gz`; a ceiling measured against a 4.6x superset of the
carving universe is not a ceiling. Re-run against `universe_bacteria`:

| | panel | de novo | absent |
| --- | ---: | ---: | --- |
| `bigg_universe`, 25,348 — as measured 09-10 | 32 | 32 | none, "no ceiling" |
| `universe_bacteria`, 5,532 — what `carve` loads | 29/30 present | **29** | **`adocbl`** |

The 09-10 conclusion survives: `btn` and `q8` are reachable in the real universe
too, so dropping them as carving losses was right. What changes is that
**`adocbl` is a genuine ceiling** — not in the carving universe at all, so no
draft of any genome can produce it. That is why it is the single miss in every
prototroph, 29 of 30 for curated `iML1515` and five carved prototrophs alike.
The default now reads `config.get('generated', 'default_universe')`.

### The calibration is an executable script now, and it was executed
`upstream/panel_calibration.py`, run 2026-09-10 in the same environment. It
carves the proteomes CarveMe bundles at `carveme/data/benchmark/fasta/` through
this repo's own `carve_scip.py` and scores them, reusing any model already in
the workdir. **The fresh-carve path was exercised**, not just the scoring:
*B. subtilis* 168 re-carved from the proteome in **23.4 s** to a certified
optimum at objective 1768, matching the earlier run exactly.

| model | panel | de novo | not de novo |
| --- | ---: | ---: | --- |
| `iML1515`, curated | 30 | **29** | `adocbl` none |
| `Ecoli_K12_MG1655`, carved here | 30 | **29** | `adocbl` absent |
| `Bsubtilis_168`, carved here | 30 | **29** | `adocbl` absent |
| `M_genitalium_G37`, carved here | 30 | **0** | 3 upstream, 24 none, 3 absent |

*M. genitalium* is the negative control: a genome-reduced obligate parasite must
not come out prototrophic. **It needs the environment activated, not just its
interpreter** — `carve` shells out to DIAMOND, and running with only
`<env>/bin/python` fails the carve step with "Unable to run diamond". Scoring
existing models needs no DIAMOND.

### The `Unbounded` fix, verified on the case that produced it
The uncapped universe — 25,348 reactions at their shipped ±inf bounds — through
the changed module: sources reachable, **30 of 30 de novo**, status tally
`{'Unbounded': 29, 'Optimal': 3}`. Before the change the same input reported
carbon *and* nitrogen unreachable and 29 of 32 compounds `none`. The 29
misreads are now counted and printed rather than becoming zeros.

Re-ran the module against `iML1515`, the fresh *E. coli* draft and `116_2`
after the change. Every number is identical to before it and no non-optimal
line was printed:

| model | verdicts | M9 | M9[-O2] | LB | LB[-O2] | complete |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| `iML1515` | 29 de novo, 1 none | 0.5315 | 0.1574 | 3.4309 | 2.7393 | 30.7595 |
| *E. coli* K-12 draft | 29 de novo, 1 absent | 0.7033 | 0.2436 | 5.2002 | 4.5097 | 51.2313 |
| `116_2` | 11 de novo, 6 upstream, 11 none, 2 absent | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 18.1086 |

`116_2` was 11 / 6 / **13** / 2 on the 32-compound panel; the two that left are
`btn` and `q8`, both `none`, so only the `none` count moves.

### The biomass-precursor columns, executed 2026-09-10
The media TSV gained `precursors` and `blocked`, filled only on a medium that
did not grow. Run against four models in the same environment:

| model | grows on | LB precursors | blocked | M9 precursors | rule wall |
| --- | --- | ---: | --- | ---: | ---: |
| `116_2` *E. faecium* | complete only | **52/53** | `mql8` | 27/53 | **6.2 s** |
| `COL` *S. aureus* | complete only | **52/53** | `asn__L` | 49/53 | **6.6 s** |
| *E. coli* K-12 draft | all five | — | — | — | **3.4 s** |
| `iML1515` curated | all five | — | — | — | **4.0 s** |

**The two LB figures are the ones hand-computed on 09-03** and written into the
module docstring — 52 of 53 on menaquinol-8 for `116_2`, asparagine alone for
`COL`. The mechanical definition reproduces both without adjustment. `COL` on
M9 blocks `asn__L nad nadp thmpp`, which is its panel row read a second way.

The rule was ~3 s a genome and is 3.4–4.0 s where the model grows and 6.2–6.6 s
where it does not, against `carve`'s 30–70 s ahead of it. A model that grows on
every medium pays nothing, which is the point of the scoping.

`~ghrunner/biosynth-review` is ~130 MB and deletable — the three fresh models
are re-carvable in under six minutes from bundled proteomes.

### biosynthesis review, executed 2026-11-11 — what held, and what was fixed
On thylakoid, in `/evo/postdoc/cm2-envs-two/6d67b6a4fe39c742e4d740c0d883faa6_`
(carveme 1.6.6, reframed 1.6.0, SCIP 10.0), working directory
`/evo/postdoc/cm2-biosynth-review-1111`. 55 models:

| set | models | |
| --- | ---: | --- |
| curated BiGG | 13 | `iML1515` `iYO844` `iJN1463` `iSB619` `iYS854` `iNF517` `iCN900` `iIT341` `iNJ661` `iPC815` `iYL1228` `iCN718` `iAF692` |
| pipeline drafts | 17 | the four *E. faecium* of `rc-3.5.1-final-A/efm`, the seven *S. aureus* of `cm2-e2e/results_full`, six Methanoflorens |
| CarveMe 1.5.0 drafts | 6 | as shipped in `carveme/data/benchmark/models/` |
| carved that day | 19 | the six bundled proteomes and 13 RefSeq ones, through `carve_scip.py` |

**What held:**
- **An independent re-implementation agrees on every verdict.** It was cobrapy
  0.32.1, written from the docstring's definitions rather than from the code,
  and solved with HiGHS (53 models) and GLPK (34). **0 of 1,590 verdicts
  differ**, and M9 and LB growth agree to four decimals. `iNF517` and `iAF692`
  are the two not compared.
- **No CarveMe draft makes what it should not.** All 42 drafts were given seven
  control media: empty, and M9 without carbon, nitrogen, sulfur, phosphate,
  iron or cobalt. **None made a panel compound the missing element rules
  out.**
- None carries a boundary reaction other than `R_EX_*_e` that can supply a
  metabolite, a forced flux, or a mis-oriented exchange. Every solve on a draft
  was `Optimal`.
- master reproduces the stored rc-3.5.1 *E. faecium* tables byte for byte.

**The complete-medium figure is reframed's, not COBRA's.** `load_cbmodel`
defaults to `use_infinity=True`, which reads CarveMe's ±1000 bounds as ±∞. No
verdict moves: re-solved with `False`, `iML1515` and the 1.5.0 *E. coli* draft
give the same 29. But the complete-medium growth comes out higher than a
±1000 tool reports: `iML1515` **30.76 against 20.73**, the *E. coli* draft
47.13 against 26.55. M9 and LB are unchanged, because the uptake caps bind
first.

**Fixed: a solver that raises killed the rule.** `iAF692` makes SCIP give up on
18 of its 818 LPs ("unresolved numerical troubles in LP"). master exited 1 on
it. It now completes, with the 18 counted as `error` on stderr, and the other
54 models' tables are byte-identical before and after.

**Checked, and left alone: boundaries other than the exchanges.**
`upstream/biosynthesis_controls.py`, on all 55:
- **42 of 42 drafts are clean** and carry nothing the medium does not govern.
- **Four of 13 curated models leak.** `iIT341` makes cysteine with no sulfate
  through its `SK_ahcys_c` sink. `iYS854`, `iCN718` and `iCN900` leak through
  reactions that do not balance (`iYS854`'s `SRK` creates a nitrogen,
  `iCN900`'s `GLNSCP` a phosphate).
- **Closing every other boundary was tried and dropped.** It moved no verdict
  in 55 models, and it stopped `iJN1463` and `iYS854` growing on any medium,
  because their sinks stand in for a peptide and a protein the network cannot
  make.

**Fixed: the carbon check missed glucose that arrives phosphorylated.** It
drained free `glc__D_c`. The curated *S. aureus* `iSB619` takes glucose up by
PTS only, so it never has free glucose. It read `carbon` unreachable beside
25 of 30 *de novo*, and the report's note would have said every compound fell
at once. Glucose 6-phosphate now counts too. Across all 55 models the only
table that changes is `iSB619`'s media table, whose `carbon` empties. No
CarveMe draft measured is PTS-only.

The note itself now also names a model with no solution on M9 (`iNF517`, whose
fixed fluxes M9 cannot meet). It no longer calls a starved row "a property of
the reconstruction": the six Methanoflorens drafts make nothing from CO2 and H2
or from acetate either, so for them it is at least as much the organism.

**Fixed: the report called models that grew "models that did not grow".** The
closest-medium note took any model with a medium it failed on. Rendered from
the 55 models' real tables, it listed 16 that grow on some defined medium,
the 1.5.0 *E. coli* draft (4.83 h⁻¹ on LB) among them, for failing
anaerobically. It now takes only models that grew on no defined medium, by
the same test the summary counts them with. Re-rendered, the 16 are gone and
nothing else in the section moves but the starved note's wording.

**The calibration, re-measured on the pipeline's own carving.** This replaces
the "29 of 30 for `iML1515` and five carved prototrophs" of 2026-09-10 and
09-15 above. Three of those five were CarveMe 1.5.0 drafts shipped with the
package, and carved here they do not all give 29. `upstream/panel_calibration.py`
now scores the drafts against a table of what each genome should not make.
CarveMe 1.6.6, through `carve_scip.py`:

| draft | de novo | not de novo | expected? |
| --- | ---: | --- | --- |
| *E. coli* K-12 MG1655 | 29 | `adocbl` | yes, the universe ceiling |
| *B. subtilis* 168 | 29 | `adocbl` | yes |
| *P. aeruginosa* PAO1 | 28 | `adocbl` `mqn8` | yes: no menaquinone pathway annotated |
| *S. oneidensis* MR-1 | 28 | `adocbl` `pro__L` | **proline is a false dependency**, untraced |
| *R. solanacearum* GMI1000 | 27 | `adocbl` `asn__L` `mqn8` | yes: no Men pathway; no asparagine synthetase, GatCAB present |
| *M. genitalium* G37 | 0 | all 30 | yes, the negative control |
| *K. pneumoniae* MGH78578 ¹ | 29 | `adocbl` | — |
| *M. tuberculosis* H37Rv ¹ | 29 | `adocbl` | — |
| *A. baumannii* AYE ¹ | 27 | `adocbl` `asn__L` `mqn8` | — (the same two reasons as *R. solanacearum*) |
| *P. putida* KT2440 ¹ | 21 | `adocbl` `mqn8`, `gln__L` and six `upstream` | **seven false dependencies**: the draft has no `GLNS`, though `glnA` is annotated, and glutamine alone on M9 unblocks all six |

¹ RefSeq proteomes, not bundled with CarveMe, so not in the script. The
menaquinone and asparagine reasons were read off the proteomes' own
annotation. *K. pneumoniae* and *S. aureus* annotate the whole Men pathway,
and the four with none annotate only `UbiE`, which ubiquinone synthesis
shares. `tests/environments/check.py` now requires *E. coli*'s misses to be
exactly `{adocbl}`; run on thylakoid against a fresh carve, it passes.

**The prose says what was measured.** In the guidance, the module docstring
and the report:
- *No route* no longer means "no path at all". For a cofactor it is often a
  salvage-only route: the panel never offers the vitamin, and the *S. aureus*
  drafts (`COL`, `N315` tested) make thiamine diphosphate from thiamine and NAD
  from nicotinate.
- Asparagine is explained. The *S. aureus*, *R. solanacearum* and
  *A. baumannii* proteomes annotate GatCAB and no asparagine synthetase. The
  carving universes hold no asparaginyl-tRNA at all; their one tRNA species is
  glutamyl-tRNA, for heme.
- The growth caveat now cites `iML1515`'s 0.88 h⁻¹ as the measurement above,
  and says why the complete-medium figure runs high.

**The example report was re-rendered, not patched.** `render_report` ran with
this branch over a copy of `results_showcase_350` on GenomeDK, with the title
and command passed explicitly; the run itself was not touched. **172,596 →
174,142 bytes.** The style block, the favicon and all seven figures are
identical. The extracted text differs in six places: the header's version and
time, the guidance readings, the summary sentence, the starved note's
wording, the closest-medium note, and the `iML1515` citation.

The re-render shows finding 1 on the real report. Its summary says "1 of 8
genomes grow on any defined medium", which is `Spn_R6`, at 0.4604 h⁻¹ on LB.
The old closest-medium note listed R6 among the models that "did not grow",
in the same section. R6 is gone from the note, and the other seven read
exactly as before.

The tables under that report are 3.5.0's, and none of its eight models is in
the 55 above. Streptococci take up glucose by PTS, which is the case the carbon
probe changed for. So on 2026-11-12 the eight CarveMe models were copied from
GenomeDK to thylakoid, and this branch's module and master's both ran on them
in the carveme environment. All 16 tables are **byte-identical** to the stored
3.5.0 run, and every run exited 0. The example report is what a fresh run of
this branch would produce.

**End to end, through Snakemake, with the branch.** On thylakoid, the
rc-3.5.1-final-A install with the branch first on `PYTHONPATH` (CompareM2
3.5.2, snakemake 9.27.0), its own conda prefix, databases at
`/midifiler/carl/cm2_db_v3`. `--until biosynthesis` over the four
*E. faecium* genomes, fresh output:
- **13 of 13 steps, exit 0, 434 s**, and nothing in the log is a traceback
  or an error.
- All eight biosynthesis tables are **byte-identical** to the stored 3.5.1
  run's, and the duplicate pair agrees.
- The report is 54,105 bytes. Its biosynthesis prose reads as above, with no
  `nan` or `None`.

`comparem2 --demo` then ran twice into the same directory, and `check.py demo`
passed every check, the "nothing to do" re-run included. The unit suite
passes on Python 3.11.2 (thylakoid) and 3.14.8 (laptop), 399 tests each.
`universe_ceiling.py` and `lifestyle_calibration.py --curated-only`, both of
which drive the refactored probe, reproduce their 2026-09-15 results:
- 29 *de novo* in `universe_bacteria`, with `adocbl` absent;
- 7 of 7 through the free-energy gate.

**The independent reading is an instrument now.**
`upstream/biosynthesis_crosscheck.py` re-ran the cobrapy comparison against
this branch's tables: **0 of 1,620 verdicts differ across 54 models, with HiGHS
and again with GLPK**, and growth agrees on all four defined media. `iAF692`
can be compared now that it completes. `iNF517` cannot: cobrapy refuses its
arginine exchange, fixed at an uptake, once the medium closes it.

### biosynthesis through Snakemake, 13:51–14:03 on 2026-09-03
`--until biosynthesis` over the four *E. faecium* genomes: bakta, carveme and
biosynthesis, **13 of 13 steps, exit 0**, report written. The rule takes **3 s**
a genome (14:02:09 → 14:02:12 and the same for the other three) against carveme's
30–70 s, on a machine carrying load 27 from unrelated work.

**The conda build and the PyPI wheel agree exactly.** All four panel tables and
all four media tables are byte-identical to the ones produced on macOS against
`reframed 1.6.0` from PyPI. The conda `reframed` is 1.6.0 too and also reports
only the `scip` backend. The three things that were unverified — that the rule's
`python` is CarveMe's, that conda's ReFramed reads a BiGG-flavoured SBML the same
way, and that `load_cbmodel(..., flavor="bigg")` behaves the same across builds —
are all now answered.

Carving ran fresh rather than reusing the 09-02 models, so this also re-checks
CarveMe: the new `116_2` model has the **same 1,743 reactions, 1,175 metabolites
and 728 genes** as the old one and the same reaction id set, and `E8202` the same
1,813 / 1,221 / 784. The SBML md5s differ and the content does not.

Run from a **fresh clone at `/evo/postdoc/cm2-biosynth-check`**, reusing
`/evo/postdoc/CompareM2/.pixi/envs/default` on PATH rather than solving a second
8.5 GB environment, because the main checkout still carries the pre-commit rsync
state described under *Known broken*.

The 09-03 numbers above were first obtained on **macOS**, which the pipeline
does not support, and only because `reframed` and `pyscipopt` have arm64 wheels
on PyPI where the analysis tools have no `osx-arm64` conda builds. That was a way
to execute this one program's logic early; the Snakemake run is the verification.

### The whole product, produced whole
All thirteen tools in one run over the four *E. faecium* genomes, 19:22 on
2026-09-02: `CM2_EXIT=0`, **95,879 bytes, thirteen sections plus methods**. It
had never happened before — the twelve verified tools were verified across
separate runs and the largest previous report had four sections.

It took two attempts, and the first one is the more useful result. Twelve tools
produced output, amrfinder failed, and **no report was written at all** — see
the two defects below. AMRFinder now reports 7, 7, 11 and 8 genes across the
four genomes, the duplicate pair agreeing.

**339 seconds**, wall, for the whole catalogue over four genomes with every
database already present (19:10:26 to 19:16:05, from the run's Snakemake log —
this is the earlier attempt of the two, which reached carveme and everything
else). Per rule, summed across jobs:

| rule | jobs | total | longest job |
| ---- | ---: | ----: | ----------: |
| bakta | 4 | 350 s | 100 s |
| carveme | 4 | 164 s | 66 s |
| panaroo | 1 | 78 s | 78 s |
| checkm2 | 1 | 52 s | 52 s |
| fasttree | 1 | 27 s | 27 s |
| gtdbtk | 1 | 19 s | 19 s |
| mlst | 1 | 3 s | 3 s |
| seqkit, mashtree, skani, treecluster, snp-dists | 8 | <1 s each | — |

The critical path was bakta → panaroo → fasttree, ending at 339 s; the last
carveme job finished at 300 s, so **carveme is no longer on it**. Before the
presolver fix it would have been the only thing anyone waited for: its four jobs
started at 89, 152, 168 and 234 s and would have run ~610 s each, putting the
end of the run at about 844 s. That figure is arithmetic on this run's observed
start times and the measured 609.3 s per genome — not a re-run.

### Two defects the first full run found
Neither could surface without running the whole catalogue at once.

**AMRFinder's readiness marker outlived its data.** Its database lives in the
tool's conda prefix, not under `--databases`, but the marker recording the
update sat under `--databases` — so rebuilding the environment left a marker
describing data that no longer existed. The download rule was skipped on the
strength of it and the tool failed with `No valid AMRFinder database is found`
against a four-hour-old stamp. An out-of-tree database's marker now lives in
the **run's** output directory, which makes readiness per-run: at most one run
can be wrong about it, and a fresh output directory is always right.

**A partial run produced no report.** `--keep-going` finished twelve tools and
the CLI then returned Snakemake's failure without rendering anything, so the
product was withheld because a thirteenth tool failed. The TUI had always
rendered what succeeded; the CLI now does too, still returning the failure
exit code, and still refusing to write a report for a run that produced
nothing at all.

### Archaea, and both halves of the merge
Two *Methanoflorens* MAGs and two *E. faecium* genomes through gtdbtk, 22
seconds:

| Genome | Domain | Species | ANI |
| --- | --- | --- | --- |
| bog_38 | Archaea | *Methanoflorens stordalenmirensis* | 100.0 |
| fen_3 | Archaea | *Methanoflorens crillii* | 100.0 |
| 116_2 | Bacteria | *Enterococcus_B faecium* | 99.18 |
| E8202 | Bacteria | *Enterococcus_B faecium* | 99.13 |

GTDB-Tk wrote `ar53` and `bac120` summaries separately and `merge-tsv`
combined them into one 5-line, 20-column table — the reason `Tool.post` exists,
finally exercised. The report showed no shared-lineage line and all seven rank
columns, which is the two-domain layout that had only ever seen fixtures.

### The conda deployment model, executed
Both this section and the next describe runs made when `--use-conda` was a flag
and per-rule deployment was one of two models. **The flag was deleted on
2026-09-03 and there are now two environments rather than fourteen** — see *Two
environments, every tool deployed* below. What these two runs established still
holds; the command lines no longer parse.

The thing the whole bioconda package rests on, run for the first time at 19:12
on 2026-09-02 with a **fresh database root**, because the shared one carries an
amrfinder marker a new install would not have.

`--use-conda --until seqkit mashtree treecluster skani checkm2`, exit 0, 10 of
10 steps:

| | |
| --- | --- |
| environments built | **6** — five tools and checkm2's curl+tar download env, as predicted |
| on disk | 5.9 GB in `/evo/postdoc/cm2-conda-envs` |
| addressing | directories named by content hash, e.g. `7af73674e619f38c500a6b917fa7f67a_` |
| **CheckM2** | ran in its own environment **with no `--isolated-launcher`** — the isolation the bioconda package needs, working |
| results | 116_2 and its duplicate both 100.0% complete, 0.47% contaminated; skani 100.00% |
| report | 40,349 bytes, five sections |

That run stopped short of `amrfinder` — the one case the content-addressed
environment sharing actually has to carry. It has now been executed too; see
below.

### amrfinder under `--use-conda`: the environment sharing is real

*Superseded 2026-11-07: the database now lives under `--databases`, so the
sharing below is no longer load-bearing — see* AMRFinder's database under
`--databases` *in Known broken or unfinished. Kept as the record of how the old
arrangement was verified.*
Run 15:02:33–15:08:40 on 2026-09-03 from `/evo/postdoc/CompareM2` at `e792d5a`,
exit 0, 10 of 10 steps: `download_amrfinder`, 4 × `bakta`, 4 × `amrfinder`.
Four genomes from `tests/E._faecium/`, `--cores 8`, a **fresh `--output`**
(`results_amrfinder_conda`) so the `out_of_tree=True` marker could not
short-circuit the fetch, into the **existing** `--conda-prefix
/evo/postdoc/cm2-conda-envs`. No `--isolated-launcher`.

The claim in `catalogue.py` — that byte-identical env files under one
`--conda-prefix` deploy to one directory, which is what lets the fetch rule and
the analysis rule share a database that can only live inside the environment —
holds, and the log says so rather than the results implying it:

| | |
| --- | --- |
| environments in the prefix | 6 → **8**. Exactly two new: bakta's `e75d6f17a18c7e1351ea2993fbe52345_` and amrfinder's `68e8563502afe8a0983c6c2bb5b459c1_` |
| rules → directories | **4 rules, 2 directories.** `download_amrfinder` and all four `amrfinder` jobs logged `Activating conda environment: ../../cm2-conda-envs/68e8563502afe8a0983c6c2bb5b459c1_` |
| why | the rendered `download_amrfinder.yaml` and `amrfinder.yaml` are byte-identical, md5 `cb5de824e5b0359eeb580a51570bd742` (bakta's pair likewise, `19bdc5c050823a8ef26cbcbd681efcb1`) — the shared `_AMRFINDER_SPEC` doing its job |
| which direction | the **fetch** rule built the environment and the analysis rules reused it, so the sharing does not depend on the analysis rule going first |
| database | 241 MB at `<env>/share/amrfinderplus/data/2026-08-07.1`, `latest` symlinked to it. Version **2026-08-07.1**, as amrfinder prints it — the same version the pixi path fetched |
| fetch cost | **27 s** (25 s download + 2 s `amrfinder_index`), matching the ~26 s estimate |
| amrfinder itself | 7 s per genome, 14 s for four |
| on disk | 8.6 GB in the prefix; amrfinder's environment 1.3 GB of which 241 MB is the database (1010 MB without it), bakta's 1.5 GB |
| marker | `results_amrfinder_conda/amrfinder/.updated`, 0 bytes, 15:08 |
| report | 25,248 bytes, two sections; the AMR section is populated — an SVG heatmap, *10 resistance classes across 4 genomes*, totals 7 / 7 / 11 / 8 |

**The binary that ran came from the deployed environment, not from pixi.** This
needed checking because the pixi environment has amrfinder 4.2.7 *and* database
2026-08-07.1, so identical output would not discriminate. AMRFinder prints its
own paths, and `samples/116_2/logs/amrfinder.log` says
`Software directory: /evo/postdoc/cm2-conda-envs/68e8563502afe8a0983c6c2bb5b459c1_/bin/`
and `Database directory: .../68e8563502afe8a0983c6c2bb5b459c1_/share/amrfinderplus/data/2026-08-07.1`.
Not `/evo/postdoc/CompareM2/.pixi/envs/default/...`, which is what the same
binary reports when run outside an activated environment. The fetch log is the
matching half: `amrfinder_update -d <that same env>/share/amrfinderplus/data`.

Results are **byte-identical to the pixi run** in `results_full13` for all four
genomes — 7, 7, 11, 8 hits. The standing cross-check passes: `116_2` and
`116_2 duplicate` are identical in every column but the protein id, which
carries the sample name.

One operational note that is not about conda-sharing at all: `--use-conda`
needs `conda` on `PATH`, and on thylakoid it is a pixi **global** tool at
`~/.pixi/bin/conda` — nowhere in `.bashrc` or the pixi environment. Without
`export PATH=$HOME/.pixi/bin:$PATH` the run dies at DAG construction with
`Error running conda info. Is conda installed and accessible?`. The 09-02
script had that line; it is load-bearing on this machine and irrelevant to a
real bioconda install, where conda is by definition present.

Script: `/evo/postdoc/cm2-amrfinder-conda.sh`, log
`/evo/postdoc/cm2-amrfinder-conda.log`.

### Two environments, every tool deployed
All fourteen tools with Snakemake installing every one of them, into a **fresh
`--conda-prefix`** so the number is what a new install pays. Run 20:32:27–20:42:01
on 2026-09-03 from `/evo/postdoc/CompareM2` at `b351d3f`, `--cores 16`, exit 0,
**31 of 31 steps**. No `--use-conda` and no `--isolated-launcher`: both had been
deleted, and needing either would have meant the change was wrong.

| | |
| --- | --- |
| environments | **2**, as the CLI predicted before starting (`tool environments: 2`) |
| rules → environments | 30 rule activations: **29 → `main`**, **1 → `checkm2`**. The one is checkm2's own rule |
| on disk | **7.7 GB** — `main` 6.0 GB, `checkm2` 1.8 GB. For contrast the old per-tool prefix is 8.6 GB for **8 of the 14** |
| both solves | **76 s** total (20:32:27 → 20:33:43), main ~49 s and checkm2 ~26 s. **Warm cache** — `~/conda_pkgs_dir` holds 44 GB from earlier runs, so this is not a cold-download figure and should not be quoted as one |
| analysis | 8 min 18 s for four genomes, 14 tools |
| pixi environment | **8.8 GB → 843 MB** once the thirteen tools left `pixi.toml`. It now holds the pipeline, pytest and conda |
| report | 121,912 bytes, **all fourteen tool sections** plus methods |

**The seven tools that had never run this way all did.** Before this, conda
deployment had been executed for seqkit, mashtree, treecluster, skani, checkm2,
bakta and amrfinder. It had not for gtdbtk, mlst, panaroo, snp-dists, fasttree,
carveme or biosynthesis — and two of those were the interesting ones, because
`gtdbtk`'s post step runs our own code through an absolute `sys.executable`
while `carve_scip.py` runs under a bare `python` from the tool's environment.
Both were reasoned about in `catalogue.py` for the conda case without ever
having been executed in it. Both work.

Results agree with the pixi run in `results_full13`, and where they differ the
difference is not in a number:

| | |
| --- | --- |
| byte-identical | seqkit (4/4), amrfinder (4/4), checkm2, gtdbtk, mashtree, treecluster |
| identical but for the embedded absolute path | mlst (ST32/ST32/ST117/ST78), skani (100.00 / 100.00 / 99.14 / 98.91) |
| identical values, different row order | snp-dists — 0 for the duplicate pair, 6,190 to E8202, 8,193 to SRR24, 8,907 E8202↔SRR24. The order comes from panaroo's alignment, which is not deterministic |
| same topology, sixth-decimal branch lengths | fasttree — `((116_2,116_2_duplicate),E8202,SRR24)`, duplicate pair at 0.0, `0.001594939` against `0.001594545` |
| same counts, different cluster names | panaroo — **3,780 clusters, 2,091 core**, matching exactly |
| byte-identical to the 09-03 biosynthesis run | biosynthesis 116_2 — 11 de novo, 6 upstream, 13 none, 2 absent |

The standing cross-check passes on every tool: 116_2 and its duplicate give
2,588 CDS each, 7 AMR genes each, ST32 each, 0 SNPs, 0.0 branch length, 100.0%
complete at 0.47% contamination, identical biosynthesis verdicts, and CarveMe
models 30 bytes apart — 5,602,009 against 5,602,039, which is the sample name
inside the SBML.

Script: `/evo/postdoc/cm2-two-envs.sh`, log `/evo/postdoc/cm2-two-envs.log`.

### `cm2 --setup`, and why installation cannot do it
Added and measured 2026-09-03. Snakemake builds a missing environment during
**DAG construction, before the first job**, so a first run is silent for as long
as the solves take — 76 s on the run above, and on a cluster that is the point
at which someone kills it. `--setup` asks for the same work deliberately.

| | |
| --- | --- |
| cold, fresh prefix | **61.7 s**, both environments, **7.5 GB** |
| against an existing prefix | **1.97 s**, builds nothing |
| assemblies needed | **none** — a 26-byte stub FASTA is written to a temp directory to close the DAG, and deleted afterwards. Nothing reads it because nothing runs |
| databases needed | **none** — `-d` pointed at a directory that does not exist, and it was still not created. Every database path in the DAG is some rule's output, so the graph closes |
| what must match a later run | **`--conda-prefix` only**, however it is set. Its realpath is in the hash; the databases location is not in the env file at all, so `$COMPAREM2_DATABASES` need not be set before `--setup` and may change afterwards. Shown by the acceptance run below, which set up against a nonexistent `-d` and then ran against the real one, reusing the environment |
| tool outputs produced | **zero**, via Snakemake's own `--conda-create-envs-only` |
| scratch left behind | none; `/tmp/comparem2-setup-*` is removed in a `finally` |

**The acceptance test is that a later run reuses it**, and it does: a real
`--until seqkit skani` run against the setup-built prefix activated
`efd5ffa1fbfe3b0c3288c33676aaf20a_` — the same directory `--setup` created —
and finished 4 of 4 steps in **3.5 s** with no environment creation.

**The prefix is in the environment's identity; the output directory is not.**
One byte-identical `main.yaml` deployed to three prefixes on 2026-09-03:

| prefix | directory |
| --- | --- |
| `/evo/postdoc/cm2-envs-two` | `f35bbb1ff167437785dcb4a2729c2beb_` |
| `/evo/tmp/cm2_setup/envs` | `00dbdb482cad56de8230df17a6e17d7c_` |
| `/evo/tmp/cm2_setup_cold/envs` | `efd5ffa1fbfe3b0c3288c33676aaf20a_` |

The other half was measured too: two runs with **different `--output`** and one
prefix, and the second built nothing. That is what lets `--setup` work in a
temp directory it then deletes.

Two footguns that follow. A **relative `--conda-prefix` resolves against
`$INIT_CWD`**, so the same relative path typed from two directories is two
prefixes and two 7.5 GB builds — the shape of the old `./databases` default
bug; the home-relative default is safe, only an explicit relative path bites.
And **`--setup` is one-time per catalogue, not per machine**: bumping any spec
changes `main.yaml`, which changes the hash, which rebuilds all thirteen.

**Which is also why the bioconda recipe cannot do this at install time.** The
prefix is a *runtime* choice — `--conda-prefix`, or `$COMPAREM2_CONDA_PREFIX`,
which on a cluster is set by everyone because home has a quota — so a package
that deployed into `~/.comparem2/envs` during `conda install` would have built
a directory that the hash makes unusable for exactly those users. Two further
reasons, neither measured here and both worth checking before anyone tries:
the only hook is `post-link.sh`, which runs *inside* the conda transaction
installing CompareM2 and would be invoking conda recursively against the same
package cache; and bioconda discourages post-link scripts, expecting them to be
fast, offline-safe and prefix-local. A 7.5 GB, 62 s post-link is none of those.

Where the property *is* available: `cm2 --setup` in a `Dockerfile` layer or a
cluster module's build script. Snakemake also has `--containerize`, which
prints a Dockerfile with the environments baked in — a different thing from the
hand-maintained image rejected on 2026-09-02.

**One cost of having only two environments shows up here.** `Tool.conda` is the
environment's package list rather than the tool's own, so `--until seqkit`
renders the same `main.yaml` as everything: a subset does not get a smaller
environment, it gets the whole 6.0 GB one. `--setup --until <subset>` is
therefore not a cheaper setup. A test records this so it is a known trade rather
than a surprise.

### The standing cross-check
The test set contains `116_2.fna` and `116_2 duplicate.fna` — the same genome
twice, and a filename with a space. **Any tool that treats them differently is
wrong.** Every verified tool agrees: 0.00000 mash distance, 100.00% ANI, 0 SNPs,
identical contig statistics, identical CheckM2 values, model sizes within 30
bytes (the sample name is embedded in the SBML).

### Divergence sanity
A report whose numbers cannot be checked is not a result. 6,190 SNPs between
116_2 and E8202 over a 1,934,948 bp core alignment is 0.320% — the right order
for two strains of one species.

### FastTree's `threads=1` is measured
Checked 2026-09-03, `fasttree 2.2.0` build `h7b50bb2_1` — the build in
`pixi.lock` — with the catalogue's flags, `-nt -gtr`. `bioconda::fasttree` ships
`FastTreeMP` beside `FastTree`, and `Tool.env` can hand it `OMP_NUM_THREADS`, so
the switch was available and was rejected on the numbers.

| input | plain | FastTreeMP | verdict |
| --- | ---: | --- | --- |
| 4 taxa x 1,935,176 bp (test set) | 22.67 s | 23.19 s (x4), 23.23 s (x8) | 2.3–2.5% **slower** |
| 7 taxa x 2,066,459 bp (real run) | 242.3 s, 209.4 s | 251.7 / 278.5 / 254.6 / 204.3 / 208.2 s at 1 / 2 / 4 / 8 / 16 | inside the plain binary's own 14% spread |
| 25 taxa x 100 kbp (simulated) | 25.13 s | 22.31 s (x8) | 1.13x |
| 100 taxa x 100 kbp (simulated) | 132.54 s | 115.67 s (x8) | 1.15x |
| 400 taxa x 100 kbp (simulated) | 597.47 s | 546.18 s (x8) | 1.09x |

The 400-taxon row is two runs of each, ordered plain/MP/MP/plain against a busy
machine. **The payoff does not grow with genome count** — that was the objection
worth testing, and it did not survive. Full numbers and the discarded first pass
are in [DECISIONS.md](DECISIONS.md), 2026-09-03.

Two things that fell out of it, neither acted on:

- **59% of the 7-taxon run is SH-like support** (141.9 s of 239.96 s; 8.5 s of
  21.46 s at 4 taxa), and `report.py`'s `draw_tree` labels leaves only, so those
  values never reach the page. `-nosupport` leaves topology and branch lengths
  byte-identical. At the 4-taxon shape it changes the newick not at all — 3
  unique sequences of 4 leave no non-trivial split to label.
- **FastTreeMP would have shifted branch lengths** in the sixth decimal at 7
  taxa (`0.003849049` → `0.003847998`), from floating-point summation order.
  Topology and support identical, deterministic across thread counts, and at 4
  taxa byte-identical.

### `--set` passthrough, executed live 2026-09-09
Until now `--set` was asserted at `parse_overrides` only, and no run had ever
carried one. Two `--demo --until skani` runs on thylakoid from a fresh clone of
`a91c68d`, one with `--set skani-c=125` and one on the catalogue's default
`-c 70`:

| | |
| --- | --- |
| the rendered rule | `skani triangle -t {threads} --full-matrix -c 125 …` — `-c 125` once, `-c 70` absent |
| what the tool logged | `skani triangle -t 8 --full-matrix -c 125 …`, skani echoing the command line it was given |
| both runs | **2 of 2 steps**, reports written (17,731 and 17,711 bytes), 8 s and 2 s wall |
| and it changed the result | 116_2 against EF_VRE, **92.13 → 94.23 ANI** — the largest of the 21 pairs. Aligned fraction moved the other way: VB3240 against Dallas_55, 65.00 → 63.07 |

**The identical pair reads 99.91 aligned fraction at c = 125**, both
directions, while its ANI stays 100.00; at the default c = 70 it is 100.00.
Sparser sketching on plasmid-scale input, not a pipeline defect — but it is
[the standing cross-check](#the-standing-cross-check) bending by 0.09 pp under
a non-default setting, and only in the file the report reads for coverage.

**And through the queue on GenomeDK the same afternoon**, which is the case
that matters for `--set`: a profile's values arrive as argparse *defaults*, so
the override had to survive the path that once made the TUI ignore `--set`
entirely. Same clone of `a91c68d` under
`<project>/comparem2/set-check-0909`, `--profile
profiles/showcase`, against the six environments already in
`.comparem2-envs` — nothing rebuilt, because the clone's `catalogue.py` is
identical to the synced `repo/`'s and the prefix realpath did not move.

| | |
| --- | --- |
| `--set skani-c=125` | SLURM **63060448**, `COMPLETED 0:0` on `cn-1047`, 18 s, 8 CPUs; 2 of 2 steps, 221 s wall including queue |
| default `-c 70` | SLURM **63061851**, `COMPLETED 0:0` on `cn-1048`, 13 s; 97 s wall |
| what the compute node logged | `skani triangle -t 8 --full-matrix -c 125 …`, so the flag reached the *job*, not just the frontend's Snakefile |
| against thylakoid | both matrices **byte-identical** at both settings once the path prefix is stripped (`ani.tsv` md5 `27643123…` at c = 125, `9cff237f…` at c = 70) |

That last row is what makes the 99.91 a property of skani at c = 125 on this
input rather than one machine's oddity.

Caveat: run as user `ghrunner` from `~/cm2-set-check`, with its own `.pixi` and
its own conda prefix `~/cm2-envs` — not the `/evo/postdoc` checkout, which that
account cannot write. So `basic` was solved and built there fresh today, which
is the second datum: the 09-07 `perl` breakage still does not touch it. Reusing
thylakoid's *other* conda from a read-only prefix does not work, and the error
names the wrong thing — `conda env create` reads the base prefix's own
`conda-meta/*.json` while verifying the transaction and dies on
`PermissionError: … gitdb-4.0.12-pyhd8ed1ab_0.json` after a successful solve.

## Also verified

- **A bare `comparem2` picks up the directory — executed on thylakoid
  2026-09-22.** In a directory holding the four *E. faecium* test genomes
  beside five things that must not be picked up (`._116_2.fna`,
  `.hidden.fna`, a *directory* named `batch.fna/`, `E8202_reads.fna.gz` and
  `reads.fastq`), `--until seqkit mashtree treecluster skani` with no
  assemblies named ran on exactly the four: 8 of 8 steps, report written, and
  the standing cross-check held — **0.00000 mash distance and 100.00% ANI**
  between `116_2` and `116_2 duplicate`, which is also the filename-with-a-space
  case going through discovery. Verified on both paths into `invocation_dir()`:
  under `pixi run --manifest-path` from outside the workspace (`$INIT_CWD`) and
  through the interpreter directly (the cwd). A second bare run in the same
  directory found the same four and had nothing to do, so the output directory
  is not re-ingested. `--demo` there still ran the seven bundled plasmids —
  every sample symlinked into `demo_assemblies/`, 238 kB not 2.7 MB — and
  `--setup` still deployed rather than refusing. The TUI, driven under tmux at
  120x40, showed `4 assemblies`, the four names and the source directory in its
  header, and the sizes and original filenames in its sample list. A dangling
  `*.fna` symlink is skipped and a working one followed (`1 assembly`).
- `pixi install` — re-solved 2026-09-03 without the thirteen tools, 8.8 GB
  down to 843 MB, one environment instead of two
- **clean clone** — cloned fresh, environments built, tests pass,
  `test-fast` 8/8 (before the tools left `pixi.toml`)
- Automatic database download — `download_amrfinder` fetched database
  `2026-08-07.1` in 26 s as a workflow step, and again in 27 s from inside a
  deployed environment
- Snakemake lock now lives in the output directory
- **The package builds and installs.** `pip install --no-deps .` into a bare
  venv (Python 3.14, macOS): both entry points present, `comparem2 --version`
  and `cm2 --version` print `CompareM2 3.0.0.dev0`, and the metadata carries
  `License-Expression: GPL-3.0-or-later`.
- **The PATH preflight fired**, on the same installed package with no tools on
  PATH: `not on PATH: seqkit (seqkit), mashtree (mashtree)` and exit 1, before
  any Snakemake call. **That preflight is gone as of 2026-09-03** — nothing is
  expected on PATH any more — and what replaced it is a single check for
  `conda`, which is the failure that actually fires.
- **The deployment flags reach Snakemake unconditionally** — 9.26.1 echoed
  `--software-deployment-method conda --conda-prefix …` and built the DAG. First
  seen under the `--use-conda` flag; now on every run, with no flag.
- **`--tui`, end to end** — `--until mashtree treecluster --tui` under a real
  terminal: two tools selected from the command line, both `done`, report
  written, clean exit. And headlessly through `run_test()` with `seqkit` and
  `checkm2`, so the isolated launcher goes through the TUI path too. Five
  defects had to be fixed first, see [DECISIONS.md](DECISIONS.md). The
  isolated-launcher half of that no longer applies.
- **The TUI's activity line animates** — verified 2026-09-07 headlessly on
  macOS against a *synthetic* event stream, with the real Textual timer: the
  frame advanced every 100 ms, the phase text moved from `starting up` to the
  running tool's name on the first `job_started`, the bar went indeterminate
  and then took Snakemake's 1-of-4, and the line stopped at `not running — the
  last run took 2s`. **Not yet seen in a real terminal against a real run**,
  which is where the six-environment solve is the case it exists for.
- **Unlocking, both paths** — verified 2026-09-07 on macOS against a real
  `snakemake --unlock` (9.26.1) and a real generated Snakefile, over
  `.snakemake/locks/{0.input,0.output}.lock` written by hand in Snakemake's own
  format. `comparem2 -o out --unlock` printed `unlocked …`, exited 0 and left
  no `locks/` directory. Headlessly through `run_test()`, the TUI warned on
  opening, refused `r` with `Not started — the output directory is locked`,
  opened the dialog on `u`, left the lock alone on `n`, and on `y` ran the same
  subprocess and reported `Unlocked.` **The lock was hand-written, not left by a
  killed Snakemake** — the file format is Snakemake's and Snakemake consumed it,
  but the real case has not been re-driven since the two paths were made to
  share `cli.unlock()`. That refactor also stopped Snakemake's own `Unlocking
  working directory` line reaching the terminal, because the TUI cannot have it.
- **The cursor is legible at eight colours** — verified 2026-09-07 on macOS,
  two ways and neither of them by eye. The resolved styles in the real app:
  the palette's `CommandList` highlight comes out opaque `#1E1E1E` on
  `#0178D4` with `reverse` set, ANSI **0 against 6** after downgrade, where
  before it was `#153854` on `#1E1E1E`, ANSI **8 against 0** with no text
  style. And at the byte level, a Rich console at `color_system="standard"`
  emits `\x1b[7;36;40m` — SGR 7, cyan on black. **Not yet looked at over SSH**,
  which is where it was reported.
- **Quitting mid-run leaves the jobs running** — measured 2026-09-07 on macOS
  with a probe of `tui.py`'s shape (Textual 8.2.8): `App.run()` returned in
  1.52 s, the worker's next `call_from_thread` raised `App is not running`
  after about a second, and the child process survived its parent and finished
  its work 20 s later. That measurement is what the new quit dialog states.
- **Stopping a local run works on real processes** — `cancel.stop_local()`
  against a two-deep process tree in the unit suite: the grandchild was
  signalled and gone, the root untouched. **That held on macOS only until
  2026-09-07**, when the same test failed on all three CI Pythons
  (`1 failed, 247 passed` on Linux against 250 passed on the laptop): the
  process walk counted a zombie the sleeping parent had not reaped, which
  `pgrep -P` lists on Linux and not on macOS, so the SIGKILL re-scan found it
  and every cancelled local run there would have claimed the SIGTERM "needed
  SIGKILL". The walk now reads one `ps` snapshot and drops state `Z`; 251 tests
  pass on the laptop and CI is the check on Linux. **`cancel.stop_slurm()` has
  never been executed** — no `scancel` has been run from this code. The name it
  cancels by is read from the plugin's own `SLURM run ID:` line, and that
  capture is tested against a synthetic log record only, so a change of wording
  upstream would go quiet rather than fail. First real cluster run should check
  `squeue --name <id>` before and after pressing `s`.
- 200 unit tests, ~2.5 s — 8 for the steps around GTDB-Tk's command, 16 for the
  report rewrite, 6 for CarveMe's solver wrapper, 23 for `biosynthesis`, and
  the conda-deployment set rewritten when the flag was deleted
- CI green on GitHub, 18–22 s per run
- `mkdocs build --strict`
- `docs/generate.py --check` — generated pages current

### The download rules have rows, verified in a real terminal
Fixed 2026-09-07, after the 3.2.1 tag. The four `download_*` rules were rules
Snakemake reported on and rows the interface did not have: `self.state` was
keyed by the fourteen tools, so `mark(table, "download_gtdb", RUNNING)` missed
both its lookups and returned silently. Three things read that dict and all
three were wrong at once — the status table had nothing to update, the activity
line said `no job running — waiting on Snakemake`, and `action_quit` counted
zero, so the dialog offered **"no job has started yet"** over a 60.8 GB fetch.

Each database is now a row keyed by its rule name, which is `Database.rule` —
moved to `tools.py` so the generator and the interface cannot disagree about
the string an event carries back. That also settles a collision: `checkm2`
names both a tool and a database, and only one of the two is `download_checkm2`.

Driven under **tmux at 132x40**, a real terminal with the real Textual timer,
against a synthetic event stream — no tools exist on macOS, so `run()` was
replaced and everything above it is the real thing. The probe was a throwaway
in `/tmp` and is not kept; it is forty lines that monkeypatch `tui.run` to
yield `job_started`/`job_finished` for `download_gtdb` with a sleep between
them, and drive the app with `tmux send-keys` / `capture-pane`. What the pane
showed:

| | |
| --- | --- |
| opening | `▨ gtdb · to download · database, 60.8 GB`, `bakta-light · present`, `checkm2 · not needed` |
| cost line | `databases to download: 60.8 GB` — gtdbtk only, not the catalogue's 62.5 |
| during the fetch | row `downloading`, activity line `⠋ download_gtdb · 4s` |
| `q` during the fetch, under a profile | **"1 job started"**, and `A database download is in progress. A download runs here rather than in the queue, so s stops it.` |
| after | row `downloaded` — not overwritten by `present`, because `settle()` only moves a row that is still `pending` |
| cost line after | `none — all present` |

**Two defects the real terminal found that the unit tests had not.** An
unneeded database read `to download`, where the tool rows say `not selected`
from the same position; and at the end of a run `settle()` re-labelled all four
databases, flipping an unneeded one back from `not needed`. Both are fixed and
both now have a test — the second one caught by mutating the fix and watching
`test_tui_cost_line_moves_when_a_run_fetches_a_database` fail.

One related defect fixed in the same change, and it is a carry-across rather
than a discovery: the TUI's cost line totalled every database the selection
needed whether or not it was on disk, so it announced 62.5 GB on a machine that
would download nothing. `cli.py:566` had already been fixed for exactly this —
its comment records "how `databases: 143.2 GB` came to be printed before a run
that downloaded nothing at all" — and the TUI path never got it.

**260 unit tests**, 6.0 s, from 253. The six new ones were each checked by
mutation: reverting the fix they cover makes exactly that test fail, and
removing the guard on `action_toggle` reproduces the `KeyError: unknown tool`
it exists to prevent.

### And then against a real download, on GenomeDK
The paragraph that used to sit here said no real download had ever been
watched, and named the check: a `--tui` run that fetches a database. Run
2026-09-07 on `fe-open-01`, **inside tmux over SSH**, `--until checkm2` on one
*E. faecium* genome into a fresh `--output` and a `databases` root that did not
exist. `--until checkm2` because it is the only target with **one database and
no tool dependencies** — `--until amrfinder` pulls bakta in and fetches two.

| | |
| --- | --- |
| steps | **3 of 3** — `download_checkm2`, `checkm2`, `all` — `Finished`, bar at 100% |
| wall | 5m 02s, of which the first ~90 s was the `checkm2` environment solving |
| fetched | 1.7 GB tarball → **2.9 GB on disk**, `checkm2.dmnd` symlinked to `CheckM2_database/uniref100.KO.1.dmnd` |
| the log pane | `▸ download_checkm2` then `✓ download_checkm2` — the events arrive named exactly as `Database.rule` spells them |
| the row | **`downloaded`**, not `present` |
| the cost line | `1.7 GB` before, **`none — all present`** after |
| the other three | `not needed`, correctly, throughout |
| result | 116_2 at **100.0% complete, 0.47% contamination** — the standing figure |

**`downloaded` rather than `present` is the load-bearing observation.** Those
are different words for a reason: `present` is what the disk scan writes, and
`downloaded` can only be reached through a `job_finished` event arriving at
`mark()` and finding the row. So this is evidence about the event path, not
just about rendering.

It also closes the older gap two bullets up — **the TUI had never been looked
at over SSH**, which is where the eight-colour complaint came from. It renders.

Not covered by this run: a download under `--profile`. It would change nothing
— the four rules are `localrules` and run on the frontend either way — but that
is reasoning, not an observation.

### The 3.5.1 release check, thylakoid and GenomeDK, 2026-10-12

3.5.0's bump PR (#70113) was due to merge itself at 19:46Z. The checks that
morning found that 3.5.0 re-ran every job of an upgraded 3.4.0 output
directory, and that re-runs into an existing directory failed in three tools
in every v3 release. Carl's call: fix everything found, in 3.5.1, before the
merge. 3.5.0 is a tag that was never published.

**3.5.0 itself, as bioconda would ship it.** Built with conda-build from the
PR's exact recipe on thylakoid, then a fresh environment and a fresh prefix:
all fourteen tools over the *E. faecium* set ran 31 of 31 in 7 m 29 s, and 32
of 33 baseline numbers matched. FastTree's branch lengths differed at about
1e-7, because panaroo orders its alignment rows differently from run to run.
On GenomeDK, through SLURM: `--demo` 11 of 11 in 221 s, the same fourteen
tools exit 0 in 1,389 s. **Upgrading a 3.4.0 directory to 3.5.0 re-ran all 30
jobs** (`Code has changed since last execution` on every rule that had
completed) and failed checkm2, exit 1 after 642 s.

**What was fixed, each verified where it was found:**

| | before | after |
| --- | --- | --- |
| upgrade from 3.4.0, in place | 30 of 30 jobs re-run, checkm2 fails | 12 jobs (checkm2, snp-dists, FastTree, carveme ×4, biosynthesis ×4), no `download_*`, exit 0, 155 s |
| checkm2, a genome added | exit 1 in 4 s, "Output directory must be empty" | exit 0, 51 s |
| GTDB-Tk, a genome added | exit 1 after 676 s: old ANI screen reused, pplacer asked for 132 GB | exit 0, 22 s, all 3 ANI-screened |
| SLURM retry, plain CLI | 1 submission, no restart | 2 submissions, "Trying to restart job 1."; a profile's `retries: 2` stands |
| Ctrl-C, plain CLI, SLURM | traceback, lock left, next run "some tools failed" | exit 130, every job CANCELLED, no lock; resume 23 of 23, exit 0 |
| `--tui`, `s` | jobs stopped after 58 s, a new job started meanwhile | shell back in 3.7 s locally and 14 s under SLURM, nothing started after the key |
| `--tui`, `y` | new job started, terminal held about 3¾ min | shell back in 0.2 s locally and under 1 s under SLURM, running jobs finish on their own |
| `--tui`, a failed run | exit 0 | exit 1 |

Also refused up front now: `--tui` on Snakemake older than 9.14, a directory
given as an assembly, `--report-only` over a directory with no results, and
running tools off Linux. Why each was done this way is in DECISIONS.md,
2026-10-12.

**The final candidate, `5fcaacd`, end to end.**
- **thylakoid, fresh install and fresh prefix:** Python 3.14.8, Snakemake
  9.27.0. `--setup` built the six environments in 128 s. Three genomes, all
  fourteen tools: 26 of 26 in 327 s. Adding the fourth to the same directory
  ran 15 of 15 in 236 s, checkm2 and GTDB-Tk included, and a third invocation
  had nothing to do. Every baseline number held: the duplicate pair at 0
  SNPs, mashtree 0.00000 and skani 100.00 / 100.00, with 2,588 CDS each; one
  GTDB-Tk species for all four; biosynthesis 11/6/11/2, 10/9/9/2 and
  10/7/11/2; panaroo 3,780 / 2,091; SNPs 2,645 / 1,893 / 1,699.
- **The upgrade, at the original path.** As a control, 3.4.0 planned only
  its own 9 failed carveme and biosynthesis jobs. The candidate, installed
  into the same environment, planned the 12 jobs in the table, and a second
  run had nothing to do.
  - **Panaroo did not re-run, which was not predicted.** Its newly declared
    `core_gene_alignment_filtered.aln` already existed from 3.4.0 with no
    metadata record, and Snakemake skips the code check in that case.
    Harmless: panaroo had completed, so the new flag changes nothing.
- **GenomeDK, SLURM:** strict channel priority gave Python 3.13.16 and
  Snakemake 9.22.0. `--demo` ran 11 of 11 in 367 s (queue wait). The retry,
  Ctrl-C and both TUI quit keys behaved as in the table, the TUI's under a
  queue for the first time anywhere.
  - **Unit tests on GenomeDK found a test defect.** 8 of 384 failed, 23 with
    `SNAKEMAKE_PROFILE` exported. A fake `subprocess.run` met the SLURM
    plugin's import-time `scontrol` call, which only GenomeDK has. Fixed in
    the tests, `9885a56`. Then 384 of 384 passed on cn-1106, with and
    without the profile exported.

**Not covered:** GTDB-Tk on upgrade (the 3.4.0 run had none; that it re-runs
is read from the rendered Snakefile, not executed), GTDB-Tk under SLURM, a
driver killed by SIGHUP, and linux-aarch64. **Cosmetic, left:** under SLURM
the quit dialog said "1 job started" while `squeue` showed 4 running. The
checkm2 environment is 9.0 GB on a machine with a GPU, because the solve takes
CUDA tensorflow. `--report-only` that refuses still leaves `samples/`.
**Recipe floors**, `snakemake-minimal >=9.14` and `textual >=6`, need a
hand-written bioconda PR. Fresh installs resolve 9.22–9.27 and textual 8.2.8.

Bakta's "2,587 CDS" on GenomeDK against the baseline's 2,588 is not a
difference. Bakta's summary counts 2,587 `CDSs` plus 1 `sORF`, and the
GFF3, the `.faa` and this file all count 2,588.

### The 3.5.0 release check, on GenomeDK, 2026-10-09

From the bumped, uncommitted tree, `CompareM2 3.5.0`, with the env and database
directories from `hpc.env`.

**`--demo` via `SNAKEMAKE_PROFILE=slurm`: 11 of 11 steps, exit 0, 151 s**. All
10 SLURM jobs were COMPLETED under run id `d44b89e6`, and the report is 41,632
bytes.

**The showcase, all fourteen tools: 51 of 51 steps**, but only on the second
invocation. The first stopped at 43 of 51 after 1,039 s, on one bakta job
(`Spseudo_IS7493`, cn-1046). On that node alone, Snakemake's
`conda config --get channel_priority --json` exited 1, and a Snakemake bug
(`'str' object has no attribute 'decode'`) hid conda's message. The other 42
jobs completed on 9 nodes. With `--keep-going`, that one failure cost panaroo,
snp-dists and fasttree for every genome. The profile sets no `retries:`, so
nothing absorbed it. Re-invoking the same command ran the 8 missing steps,
exit 0, 1,171 s.

carveme was a fresh environment (the SCIP pin changes its hash): scip 10.0.3.
Against the 2026-09-08 showcase run:

| | |
| --- | --- |
| CarveMe models | same reaction set, all 8; D39/R6 still 1,048 shared, 530 R6-only, 85 D39-only |
| biosynthesis | same verdict on all 30 shared compounds, all 8 genomes |
| panaroo | same summary, 3,764 clusters, 1,252 core |
| core alignment | 1,183,231 → 1,077,439 columns filtered (8.9% fewer) |
| snp-dists | 11.2–20.8% fewer SNPs per pair; D39/R6 65 → 55 |
| fasttree | one of five splits moved: ATCC700669 is sister to P1031 (0.985–0.988 across re-runs), not to the Hungary19A/outgroup clade (1.000) |
| everything else | identical once the output path is normalised, apart from timestamps and row order (bakta JSON run times, DIAMOND hit order, GTDB-Tk's related-reference lists) |

The split is new information. S. aureus (2026-09-02) and E. faecium
(2026-09-24) both kept their topology, and the FastTree guidance now says that
this set did not. The report was rendered over the run with the title and
command passed explicitly, as on 2026-09-15, and is checked in at
`docs/assets/example-report.html` (172,503 bytes). It was re-rendered over the
same run on 2026-11-11 (174,142 bytes); see *biosynthesis review, executed
2026-11-11*.

**Then the issue #156 changes, and a defect 3.4.0 already had.** Adding
`--remove-invalid-genes` re-ran panaroo, snp-dists and FastTree, and panaroo
failed in 1 m 44 s: `Found an existing gene-alignment resume manifest`.
Panaroo 1.8.0 leaves `alignment_resume_state.json` after every run and will
not start while it is there. So any re-run of panaroo into an existing
directory had been failing. With `Tool.pre` deleting it and the three
alignment directories, the same directory, manifest still in place, re-ran
4 of 4 steps, exit 0, 1,097 s. Panaroo found no invalid gene in this set, the
summary was identical, all 64 snp-dists values were identical, and the tree
was identical bar one support value (0.988 → 0.985). On thylakoid, the four
*E. faecium* test genomes with the flag gave exit 0 in 70 s and the same
summary as without it (3,780 clusters, 2,091 core). The checked-in report was
re-rendered from these final outputs.

Unit tests: 363 on the laptop. Not run on the cluster this time.

**The weekly environment check, first run, 2026-10-09** (workflow_dispatch,
run 37971713173): all six built and passed in under 3 minutes each. carveme
solved `optimal` in 8.9 s and scored *E. coli* K-12 29 of 30. The runner had
105 GB free on a 145 GB disk, so the disk-freeing step written for an assumed
14 GB was removed.

**The weekly demo job, first green run, 2026-10-12** (run 38210568614):
`comparem2 --demo` from a pip install of master, conda from miniforge, Snakemake
9.27.0, Python 3.14.7. **11 of 11 steps, then a re-run with "Nothing to be
done"**, and all five checks in `check.py demo` passed. **1 m 59 s for the job**,
against the 6–8 minutes estimated. The first attempt (run 38210366724) failed
the re-run step with exit 1 after CompareM2 had finished cleanly. The step
ended in `exit` inside a login shell, which runs `~/.bash_logout`. Ending it in
`test` fixed it, which fits that cause but does not prove it.

**After the tag, unreleased: one retry for a queued job** (`runner.queue_retries`).
Checked only through Snakemake 9.26.1's own parser, with a profile with and
without `retries:`. No queued run has exercised a retry yet.

### The 3.5.0 release check, before the bump — and CarveMe no longer builds
Run on 2026-09-24 as `ghrunner` on thylakoid, from a fresh clone at `7a6f5b9`
(still `3.4.0` in `__init__.py`), with a **fresh conda prefix** `~/rc/envs`, so
every environment was solved that day. GenomeDK refused non-interactive SSH,
so this is not the SLURM check earlier releases got. That one is still owed.

- **Unit tests on Linux: exit 0 in 25 s.** The count was not printed: the
  `pytest` pixi task already passes `-q`, and adding a second `-q` suppresses
  the summary line.
- **`--demo`: 11 of 11 steps, exit 0, 52 s** including building both
  environments. The report is 41,759 bytes.
- **`--on-report`, first execution anywhere.** The hook ran after the report
  was on disk, and received `COMPAREM2_OUTPUT`, `COMPAREM2_REPORT`,
  `COMPAREM2_DATABASES` and `COMPAREM2_CONDA_PREFIX`, with stdin at
  `/dev/null`. A hook that exits 3 prints `the --on-report command exited 3;
  the report is at …`, and `comparem2` itself exits 0.
- **A bare `comparem2 --dry-run`** in a directory of four `.fna` files picked
  up all four and planned 14 tools.
- **A space in `--output` still breaks the run**: exit 1, `nothing ran; no
  report written`. It also leaves a stray empty directory *outside* the
  output: `--output ~/rc/with space` creates `~/rc/with/`. See *Known broken*.
- **All fourteen tools over `tests/E._faecium/`: carveme failed for 4 of 4
  genomes.** reframed raised `RuntimeError: No solver available.` because
  `import pyscipopt` fails with `libscip.so.10.0: cannot open shared object
  file`. The environment solved to `scip 10.1.0`, while conda-forge's
  `pyscipopt 6.2.1` build links against 10.0's soname. The working
  environments in `/evo/postdoc/cm2-envs-two` have the same carveme 1.6.6,
  pyscipopt 6.2.1 and python 3.14.7, and differ only in `scip 10.0.3`. This is
  upstream drift, not one of the 18 commits: **the published 3.4.0 renders the
  same spec, so a new 3.4.0 user hits this today.** Everything else finished,
  22 of 31 steps in 395 s.
- **Adding `conda-forge::scip>=10.0.3,<10.1` to `CARVEME_ENV` fixes it.**
  Tried in the scratch clone only, not committed. The environment solved to
  scip 10.0.3, `get_default_solver()` returned `scip`, and the resumed run
  finished the remaining **9 of 9 steps, exit 0, 75 s**. The report is 130,218
  bytes.

**The standing cross-check holds**, now through biosynthesis:
`116_2` against `116_2_duplicate` gives 0 SNPs, mashtree distance 0.00000,
skani 100.00 / 100.00, 2,588 CDS each, the same GTDB-Tk species
(*Enterococcus_B faecium*), and biosynthesis tables identical outside the
sample column. **The biosynthesis verdicts equal the 2026-09-11 review set**
(de novo / upstream / no route / absent): `116_2` 11/6/11/2, `E8202` 10/9/9/2,
`SRR24` 10/7/11/2. So the five biosynthesis commits since, `44e29f9`
included, changed the prose and not the answers.

### The fixes, run on thylakoid the same afternoon
Working tree synced into the scratch clone, not a commit: `7a6f5b9` plus the
four fixes in DECISIONS.md, 2026-09-24. Still `3.4.0` in `__init__.py`.

- **Unit tests on Linux: 340 of 340 in 25.4 s.** Locally: 340 of 340, with
  Snakemake 9.26.1 installed, so the new DAG test actually ran rather than
  skipped. Nine of the new tests fail against `7a6f5b9`'s source, which is
  what shows they test the fixes.
- **The first version of the path fix was wrong, and this run is what said
  so.** With `{log:q}` in and a space allowed, `--output 'efm fixed'` got
  every rule's shell right and then failed **checkm2, gtdbtk and panaroo** in
  the tools themselves. GTDB-Tk said: "The genome path contains a space, this
  is unsupported by downstream applications". CheckM2 printed `sh: cannot
  create /…/efm`. Panaroo's cd-hit command was split at the space. The same
  run also showed that `--demo --output 'a{b}'` created `a{b}/demo_assemblies`
  before the refusal fired. Both are fixed: the allowlist, and the check
  moved to the top of `main()`.
- **Refused in 0 s with nothing created:** `sp ace`, `q'uote` and `br{ace}`.
  **Accepted:** `--demo --output demo_kørsel`, exit 0 in 4 s.
- **All fourteen tools over `tests/E._faecium/` from scratch into
  `efm_fixed`: 31 of 31 steps, exit 0, 249 s.** CarveMe used the pinned
  environment (scip 10.0.3). The report is 131,424 bytes after a
  `--report-only` with the final guidance.
- **Cross-check, all holding:** 0 SNPs and FastTree branch length 0.0 for
  the duplicate pair, mashtree 0.00000, 2,588 CDS each, one GTDB-Tk species
  for all four, and biosynthesis 11/6/11/2, 10/9/9/2, 10/7/11/2 as before.
- **snp-dists and FastTree are verified on the filtered alignment**, and it
  moves the numbers more here than on *S. aureus*. Panaroo kept 1,826 of
  2,091 core genes, 1,934,948 → 1,675,940 columns (−13%). Pairwise SNPs:
  116_2–SRR24 8,193 → 2,645 (−68%), 116_2–E8202 6,190 → 1,893 (−69%),
  SRR24–E8202 8,907 → 1,699 (−81%). **The order changed:** SRR24–E8202 was
  the most distant pair and is now the closest. So most of the unfiltered
  differences sat in the 13% of the alignment the entropy filter drops.
  FastTree branches: 42–84% shorter, with the one split
  `{116_2, 116_2_duplicate} | {SRR24, E8202}` unchanged.

Not covered: the SLURM check on GenomeDK, which refused non-interactive SSH;
and the TUI, which needs a terminal. Scratch left on thylakoid under
`/home/ghrunner/rc/` is about 15 GB, most of it `envs/`, plus the old
`with/` directory left by the unfixed run.

### The 3.3.0 release check
From the bumped tree on GenomeDK, 2026-09-08, `SNAKEMAKE_PROFILE=slurm` and no
`--profile` flag: `CompareM2 3.3.0`, **11 of 11 steps, 2m 58.95s**, report
written. Against the 3.2.2 check's 2m 11s under `--profile` — the difference is
queue wait on a shared partition, not the pickup route.

Unit tests on the cluster: **265 of 269**. The four failures are the same
artefacts as last release — `HPC_PUSH_PATHS` is `"src tests pixi.toml
pixi.lock"`, so `pyproject.toml` and `docs/` are absent and the two
version-consistency and two generated-docs tests have nothing to read.

**One failure went unidentified, and that is worth writing down rather than
rounding off.** The first run after the push reported 5 failed / 264 passed;
the name was lost to a truncated pipe, and it did not recur — three subsequent
full runs gave the same four artefacts, and the 33 TUI, runner and profile
tests passed five times out of five. A cold-cache reproduction was not
attempted, because it needed a remote `rm` that the safety hook correctly
refuses. So: a single unreproduced failure on a shared login node, cause
unknown.

### The 3.2.2 release check
`comparem2 --demo --profile <slurm>` from the bumped tree, 2026-09-07: **11 of
11 steps, exit 0, 2m 11s**, **10 SLURM jobs all `COMPLETED`** under one run-id,
report 39,878 bytes, and the duplicate pair identical at 100.00 / 100.00 ANI.
The four-byte difference from 3.2.1's 39,882 is the output path, which the
report embeds and which is longer here — not a content change.

Unit tests on the cluster: **256 of 260**. The four failures are artefacts of
how the code gets there — `HPC_PUSH_PATHS` is `"src tests pixi.toml pixi.lock"`,
so `pyproject.toml`, `citation.cff`, `docs/` and `recipe/` are absent and the
two version-consistency tests and the two generated-docs tests have nothing to
read. All 25 download and database tests pass on Linux.

## Environments

**These are the two Snakemake deploys**, measured on `linux-64`. Until
2026-09-03 the same two shapes were a pixi manifest instead; the tool set and
the DIAMOND split are unchanged, which is why the co-solve was not a new risk.

| Environment | Packages | DIAMOND | Contents |
| ----------- | -------: | ------- | -------- |
| `main` | 568 | 2.2.5 | bakta 1.12.1 and twelve other tools, plus curl and tar. 6.0 GB deployed |
| `checkm2` | 127 | 2.1.11 | checkm2 1.1.0 alone. 1.8 GB deployed |

The two DIAMOND versions are the conflict that forced the split, so this is the
isolation working rather than an accident. Both minimum-version pins held —
bakta 1.12.1 and panaroo 1.8.0, not the 1.8.1 and 1.1.2 builds that install
cleanly and crash.

Earlier figure, kept for comparison: 1,142 packages / 1.58 GB, measured with
sylph still in the set.

### macOS on Apple silicon: three packages missing

*Re-solved 2026-11-10, see linux-aarch64, end to end.* Of the three below, only
pplacer still stands: intbitset is built for arm, panaroo no longer needs
prokka, and mlst still resolves to 2.33.1. Five of six environments solve on
osx-arm64, and CI builds and exercises all five there.

Solved 2026-09-02 from the laptop, `pixi lock` probes against conda-forge and
bioconda for `osx-arm64` — one per tool plus a combined solve, pixi 0.78.0.
**Nothing was installed and nothing was run**, so this says only what the solver
can reach; it is the weakest kind of evidence in this file. The project stays
Linux-only.

| Missing | Exists for | Required by | Consequence |
| ------- | ---------- | ----------- | ----------- |
| `intbitset` 3.0.2 | conda-forge: linux-64, osx-64, win-64 | panaroo, **every** version 1.5.0–1.8.0 | panaroo uninstallable — the tool is lost, not downgraded |
| `pplacer 1.1.alpha19.*` | bioconda: linux-64 only. arm64 has alpha20 and alpha22 | gtdbtk 2.7.0 / 2.7.1 / 2.7.2 | `catalogue.py`'s `gtdbtk>=2.7` is unsatisfiable; the newest arm build is 2.5.2 |
| `libxcrypt1` 4.4.38 | conda-forge: linux only — it is a glibc crypt library | mlst 2.34.0 and 2.35.0 | mlst falls back to 2.33.1, which does install |

The other ten tools solve. A combined solve of the remaining twelve default-env
dependencies resolves **422 packages** at versions identical to the `linux-64`
lock — seqkit 2.13.0, bakta 1.12.1, amrfinder 4.2.7, mashtree 1.4.6, treecluster
1.0.5, skani 0.3.2, snp-dists 1.2.0, fasttree 2.2.0, carveme 1.6.6 with scip
10.0.3, snakemake 9.16.3, textual 8.2.8. DIAMOND comes out 2.2.6 against linux's
2.2.5. The `checkm2` environment solves too, checkm2 1.1.0 with diamond 2.1.11 —
the same 2.1.x pin that forced the split. These are native arm builds rather
than repackaged x86: build strings and sizes differ from `osx-64`, e.g. skani
637,034 B (`h8f6e10a_0`) against 662,636 B (`h82ec203_0`).

**This probe is what settled the pinning question, and it has since been acted
on.** The solve above used `pixi.toml`'s specs, where `gtdbtk = "*"`; the
combined `osx-arm64` solve did not fail on that, it resolved **gtdbtk 1.0.2
`py_2`, from 2019** — a build that installs cleanly and is junk. That was the
concrete case for floors on every tool rather than three. On 2026-09-03 the
tools left `pixi.toml` entirely and `catalogue.py` became the only place they
are declared, with a `>=` floor on each and a test enforcing it. The probe is
not repeatable as written, because the manifest it probed no longer lists a
tool.

Two things this does not answer: whether gtdbtk 2.5.2 accepts the r232 database
the catalogue downloads (2.7.2 does, by `COMPATIBLE_REF_DATA_VERSIONS`; 2.5.2 is
unchecked), and what CarveMe's MILP costs on arm — every solver number in this
file is from thylakoid.

All three fixes are upstream, none of them local: an `osx-arm64` build on the
intbitset feedstock, a bioconda PR relaxing gtdbtk's `alpha19` pin to the
alpha22 that arm already carries, and a report that mlst's *noarch* recipe
declares a dependency on a Linux-only library. **The intbitset one is necessary
but not sufficient** — see below.

*Corrected 2026-10-05: the `alpha19` pin is deliberate, not stale*, and
GTDB-Tk's maintainers own the recipe, so the route is evidence put to them
rather than a PR around them. See *GTDB-Tk on arm* below. *Decided 2026-10-12:*
the evidence goes as a PR addressed *to* them, asking for their approval —
[upstream/gtdbtk-pplacer-pin-pr.md](upstream/gtdbtk-pplacer-pin-pr.md).

### panaroo on arm: intbitset is not the only blocker

Measured 2026-09-03 on the laptop. Unlike the section above, panaroo was built,
installed and **run** here; everything else in this file is from thylakoid.

*intbitset is a packaging gap, not a port.* The source is architecture-neutral —
the only machine-specific construct is `__builtin_popcountll`
(`intbitset_impl.c:157`), and `setup.py` sets `extra_compile_args = []`. Built
from the sdist with conda-forge's arm64 clang: 3.0.2 on py3.11 and 4.1.2 on
py3.13 both compile to `Mach-O 64-bit bundle arm64` and pass **13,930 tests**
(5.93 s, 7.07 s).

The feedstock simply never opted in: `conda-forge.yml` carries no `provider` or
`build_platform` entry for `osx_arm64`, so no rerender will ever emit arm
configs — the bot's newest PR (#20, 4.1.2, 2026-04-28) rerendered and produced
zero. Adding

```yaml
provider:
  osx_arm64: default
```

plus a build-number bump and `conda smithy rerender` emits
`osx_arm64_python3.{11,12,13,14}` — verified against a local clone. The PR has
to carry the version bump too: **3.0.2 fails to compile on py3.12**, while 4.1.2
built as a real `.conda` for arm at py3.11/3.12/3.13/3.14. The changelog from
3.1.0 to 4.1.2 is Python-version support and regenerated C only, no API change,
and panaroo uses the constructor, `|=`, `&`, `len` and iteration.

The feedstock is stalled rather than hostile: last human merge 2023-09-19, seven
open bot PRs, sole maintainer `gtonkinhill` — who also wrote panaroo. This costs
us on Linux today: `python 3.12` + panaroo is unsatisfiable because intbitset
has no py3.12 build, which is what holds the default environment at python
3.11.16.

**The maintainer is active; only the feedstock is stalled.** Checked 2026-09-04,
because the paragraph above reads as though he were gone and he is not: public
activity to 2026-09-03, two panaroo PRs merged 2026-07-02, a push to
`bioconda/bioconda-recipes` on 2026-08-23. That matters for how PR #21 is
handled — it is an argument for waiting rather than escalating.

*The second blocker is prokka.* With a locally built arm
intbitset in a channel, `panaroo>=1.5` still does not solve: prokka requires
`tbl2asn-forever >=25.7` (linux-64, linux-aarch64, osx-64), which repackages
NCBI's **prebuilt** tbl2asn binary; there is no macOS-arm build of it, and
`table2asn` has none either. prokka 1.15.6 still shells out to it
(`bin/prokka:1429`), and its release notes (2025-12-14) call it the last
release, recommending bakta. Drop prokka and the set solves: **128 packages** on
`osx-arm64`.

*Corrected 2026-09-28: prokka itself can run on arm.* "`table2asn` has none
either" was true of bioconda only. NCBI's own `mac.table2asn` has been arm64
since 2025-03-03. prokka 1.15.6 with every dependency but `tbl2asn-forever`
installs natively (222 packages). A shim in front of `table2asn` 1.29.324
translates three flags and maps its exit 2 to 0, and with it prokka exits 0 on
the duplicate pair, **43 s a genome**, identical outputs. Against real tbl2asn
25.7 under Rosetta on the same input: the same 2,675 features, 2,608 with
identical qualifiers, and the 67 tRNAs lose their anticodon `/note`. Packaging
it takes two upstream changes, none drafted. For panaroo, the one-line recipe
change above is still cheaper. Details:
[upstream/prokka-arm-table2asn.md](upstream/prokka-arm-table2asn.md).

panaroo never invokes the prokka binary — `panaroo/prokka.py` is a GFF parser;
only `run_prokka.py:119` shells out, and `run_prokka --help` still exits 0
without it. So the bioconda ask is one deleted line in `requirements: run:`, and
that recipe lists no `recipe-maintainers`, so it is not gated on upstream.

*Executed, not just solved.* panaroo 1.8.0 pip-installed `--no-deps` into that
128-package arm environment; input GFFs from prodigal 2.6.3 over
`tests/E._faecium` (2,587 / 2,587 / 3,192 CDS). `panaroo --clean-mode strict -a
core -t 4 --remove-invalid-genes` exited 0 in **3 min 0 s**: 3,569 clusters,
2,146 core, the duplicate pair differing in **0 of 3,569**. Core alignment
1,952,790 columns; snp-dists 1.2.0 on arm gives **0 SNPs** for the duplicate
pair and 4,111 to E8202. Caveats: prodigal, not bakta, so gene counts are not
comparable to the thylakoid run, and `--remove-invalid-genes` was needed for
prodigal's partial genes (E8202 3,192 → 3,128).

So arm panaroo needs two upstream changes, not one, and neither is a per-arch
recipe: panaroo is `noarch: python` and prokka `noarch: generic`, so
`additional-platforms` is meaningless for both. What is missing is the
dependency closure.

### Both changes are now written, built and proven sufficient

Measured 2026-09-03 on the laptop, later the same day. Notes:
[upstream/intbitset-feedstock-pr.md](upstream/intbitset-feedstock-pr.md) and
[upstream/bioconda-panaroo-pr.md](upstream/bioconda-panaroo-pr.md).

**The intbitset one was sent 2026-09-04 —
[conda-forge/intbitset-feedstock#21](https://github.com/conda-forge/intbitset-feedstock/pull/21).**
The four `osx_arm64` configs built green in conda-forge's own CI on the first
push, which is the claim below confirmed off this laptop. The linter then
failed the PR for a missing `{{ stdlib('c') }}`; adding it needed a second
rerender and a local py3.13 rebuild, and the linter is green after that. The
bioconda one has **not** been sent, and the pair is useless one at a time.

**#21 merged 2026-09-25**, and conda-forge now carries intbitset 4.1.2 for
`osx-arm64` at py3.11–3.14 — and for `linux-64` at the same four, which is what
lifts the 3.11.16 cap below. Probed 2026-09-28 with `pixi lock`, solve only:
`intbitset>=4.1` with python 3.13 resolves on `osx-arm64`, and `panaroo>=1.5`
still does not — every 1.6.0–1.8.0 build requires `prokka`, whose 1.15.6 needs
`tbl2asn-forever >=25.7`, still linux-64 / linux-aarch64 / osx-64 only; 1.5.x
needs `mkl`, which has no arm build. The prediction above held exactly: the
bioconda change is now the only thing missing. Checked against the published
build rather than a local channel: panaroo's recipe `run:` list minus
`prokka`, plus `snp-dists>=1.2.0` and `fasttree>=2.2.0`, solves on `osx-arm64`
from conda-forge and bioconda alone — **140 packages**, intbitset 4.1.2,
python 3.13.15. That `prokka` line is the panaroo author's own, added in
bioconda-recipes#21341 (2020-04-08).

**The bioconda one was sent 2026-10-05 — [bioconda-recipes#69901](https://github.com/bioconda/bioconda-recipes/pull/69901)**, after the panaroo author approved
removing the line by email on 2026-10-04. **Merged 2026-10-19 00:33 UTC**, and
bioconda published `panaroo 1.8.0 pyhdfd78af_1`, without prokka, two minutes
later. panaroo now installs and runs on `osx-arm64` — and gives a different
pangenome there; see *panaroo installs on arm, and its cleaning stage does
nothing there* below.

*The cascade is three tools, not one.* Worth stating because the sections above
do not: `snp-dists` and `fasttree` both take
`panaroo/core_gene_alignment.aln` as input (`catalogue.py:512,526`), so
intbitset costs the whole pangenome branch. macOS without these two fixes is
**10 of 14 tools**, not 13.

*The bioconda target moved.* The section above proposed deleting
`tbl2asn-forever` from **prokka's** run deps. That is the wrong recipe: prokka
1.15.6 really does shell out to the binary (`bin/prokka:1429`), so the result
would install and then fail. The change is to **panaroo's** recipe instead —
delete `prokka`. Verified in v1.8.0's source: panaroo's own `setup.py`
`install_requires` never listed prokka, `panaroo/prokka.py` is a GFF parser
with no `subprocess`, and only the separate `run_prokka` console script shells
out. All eight of bioconda's own `test: commands:`, `run_prokka --help`
included, exit 0 with no prokka on PATH.

*The intbitset recipe builds on arm.* `provider: osx_arm64: default` still
emits `osx_arm64_python3.{11,12,13,14}` under conda-smithy **2026.9.1** with
pinning 2026.09.03.11.37.26 — so the finding above holds against current
tooling, and current conda-forge docs confirm `provider`, not `build_platform`,
is the knob. All four configs then build with conda-build 26.7.1, exit 0, real
`.conda` artifacts, peak RSS 228.1 MB. **py3.13 included** — the config the
bot's stale PR #20 fails on. Why #20 fails is *not* known; its logs have
expired (HTTP 410).

*Sufficient, not just necessary.* With those four artifacts in a local channel
and panaroo's recipe carrying the one-line change, the catalogue's own specs
`panaroo>=1.5`, `snp-dists>=1.2.0` and `fasttree>=2.2.0` solve on `osx-arm64`
**from conda alone** — 141 packages, no pip, no `--no-deps`. panaroo 1.8.0
`py_1`, intbitset 4.1.2 `py313h2f2c7d1_0`, **python 3.13.15**, zero prokka.
That python version is the other half of the prize: intbitset 4.1.2 lifts the
cap holding the Linux environment at 3.11.16.

*And it runs.* Installed and executed, because a solve says nothing:

| | pip env (141 pkgs) | conda-only (141 pkgs) |
| --- | --- | --- |
| panaroo wall clock | 180.96 s | 213.27 s |
| gene clusters | 3,569 | 3,569 |
| core (99–100%) | 2,146 | 2,146 |
| shell (15–95%) | 1,423 | 1,423 |
| duplicate pair, clusters differing | **0 of 3,569** | **0 of 3,569** |
| `snp-dists` duplicate pair | **0** (4,111 to E8202) | **0** (4,111 to E8202) |
| `FastTree -nt -gtr` duplicate pair | branch length 0.0 | branch length 0.0 |

*Corrected 2026-10-20: every arm panaroo number in this file was produced with
panaroo's cleaning stage inert*, by a panaroo typo that CD-HIT resolves
differently on arm64 than on x86. The duplicate-pair checks above hold; the
cluster counts are not what x86 gives. See *panaroo installs on arm, and its
cleaning stage does nothing there* below.

*Corrected 2026-09-28:* the conda-only environment was recorded as 278
packages. It is 141: `pixi.lock` lists every package twice, and the figure
was a `grep` of URL lines (282 in `solveproof/pixi.lock`, 141 package
entries). The same miscount gave 280 for the 2026-09-28 solve above, until caught.

*Re-run 2026-09-28 against the **published** intbitset.* The locally built
`panaroo-1.8.0-py_1` alone in a fresh channel, everything else from
conda-forge and bioconda: 141 packages, intbitset 4.1.2 `py313ha083069_0`.
Same command, same prodigal GFFs: exit 0 in **191.66 s**, 3,569 clusters,
2,146 core, snp-dists 0 for the pair and 4,111 to E8202, and
`gene_presence_absence.Rtab` byte-identical to the 09-03 runs.

`gene_presence_absence.Rtab` is **byte-identical between the two
environments** (sha256 `0d0bebcc…`). `core_gene_alignment.aln` is not, and that
is the record-order nondeterminism panaroo already shows against itself — the
snp-dists distances off both are identical, which is the invariant that
matters. mafft is v7.526 in both, so the 32 s is not the aligner; it is laptop
variation and is not worth a cause.

FastTree had never been run on arm before this. Input is prodigal, not bakta,
so **gene counts still are not comparable to thylakoid** — a bakta-annotated
arm run needs the 1.3 GB light database. That has since been done; see below.

### The intbitset merge moved linux-64 too, and panaroo still runs

Since #21 merged, a fresh `perl` environment on `linux-64` resolves to
**intbitset 4.1.2 and python 3.12.3**, where every environment built before it
had intbitset 3.0.2 (thylakoid's from 2026-09-21: py3.11.9). Nothing on Linux
had executed the new pair. On 2026-10-08, prompted by issue #156, a fresh pixi
solve of `PERL_ENV` on thylakoid (panaroo 1.8.0, numpy 1.26.4, networkx 3.7)
ran the catalogue's panaroo command on the four `test22` bakta GFF3s: exit 0,
71 s, **3,780 clusters and 2,091 core**, matching the 09-02 row above. The
Rtab is not byte-identical to `test22`'s (first difference in the header),
which fits the cluster-naming nondeterminism already recorded and was not
chased further. Probe directory: `~/panaroo-probe-2026-10-08` on thylakoid.

The same day, the **published 3.4.0** (bioconda `pyhdfd78af_0`, which pixi
resolves onto python 3.14.8, as #156 reports) ran `comparem2 --setup` into an
empty `--conda-prefix` on thylakoid: **all six environments built, exit 0,
136 s** (warm package cache). A version call in each passes for 13 of 14
tools. **carveme does not:** the fresh solve took `scip 10.1.0` with
`pyscipopt 6.2.1`, and `import pyscipopt` fails on `libscip.so.10.0` — the
2026-09-24 break, live in the released package, because the `<10.1` ceiling
has not shipped. Rebuilding `perl` under a condarc that adds `defaults` and `r`
(as in #156's log), at strict and at flexible priority, changed nothing: all
344 packages still came from conda-forge and bioconda. Probe directory:
`~/setup-probe-2026-10-08`.

### bakta runs on arm, and gives thylakoid's numbers

Measured 2026-09-04 on the laptop, macOS 26.2 / Apple silicon, 10 cores. Second
tool executed on arm, after panaroo. Working material
`~/postdoc/cm2-macos/bakta/`.

*Installed from conda alone*, `bakta >=1.10` — the catalogue's own spec — into a
pixi project pinned to `osx-arm64`: **155 packages, 1.2 GB**, bakta 1.12.1
`pyhdfd78af_0`, **python 3.13.15**. bakta itself is `noarch`, and every compiled
dependency has a native arm build — `file` reports `Mach-O 64-bit executable
arm64` for diamond 2.2.6, blastn 2.17.0, aragorn 1.2.41, cmscan (infernal
1.1.5), pilercr 1.06 and amrfinder 4.2.7. No pip, no `--no-deps`, nothing built
locally, unlike panaroo.

*Database.* `bakta_db download --type light` — the catalogue's own step —
fetched db **v6.0** (2025-02-24, Zenodo 14916843): 1.34 GB in 4:28 at 5.01 MB/s,
**4.0 GB on disk**, matching the figure in the table below. `version.json`, the
catalogue's `ready` marker, is present.

*Executed*, with `catalogue.py`'s command line verbatim (`--db`, `--threads 8`,
`--output`, `--prefix`, `--force`), on `116_2.fna` and `116_2 duplicate.fna`:
exit 0 both, **66.42 s** and **60.18 s** wall. Not comparable to the 350 s / 100 s
in the per-rule table above — that was four jobs sharing 24 cores, this is two
run one after the other.

| | |
| --- | --- |
| CDS | **2,588** in the GFF3, both genomes — thylakoid's number exactly |
| why the summary says 2,587 | `.txt` counts `CDSs: 2587` and `sORFs: 1` separately; the GFF3 emits both as `CDS`. Same features, two conventions |
| duplicate pair | `.faa` **byte-identical**, sha256 `98c0541b…`; `.gff3` identical but for the lines carrying the sample name. The space in the filename is handled |
| other features | 68 tRNA, 1 tmRNA, 18 rRNA, 13 ncRNA, 34 ncRNA regions, 0 CRISPR, 2 oriC, 305 hypotheticals — identical across the pair |
| AMRFinder expert hits | **7** each, which is what thylakoid reports for these two |

Two caveats. This is bakta alone, not bakta inside a Snakemake run, and no
downstream tool has been fed these annotations on arm — the arm panaroo numbers
above are still prodigal's. And bakta 1.12.1 emits a `SyntaxWarning: invalid
escape sequence '\-'` from `bakta/features/annotation.py:28` under python 3.13;
it is cosmetic, and thylakoid does not see it because intbitset holds that
environment at 3.11.16.

Working material, outside git because it holds a `conda-bld` tree:
`~/postdoc/cm2-macos/` — the prepared feedstock branch, the four `.conda`
artifacts, the applied panaroo patch, and both runs.

### GTDB-Tk on arm: it runs up to the ANI screen, and pplacer is a different problem

Measured 2026-10-05 on the laptop, macOS 26.7 / Apple M5, 10 cores, **32 GB**.
Working material `~/postdoc/cm2-macos/gtdbtk/`.

*The pin is deliberate.* gtdbtk 2.5.2 required `pplacer >=1.1.alpha17`. 2.6.0
narrowed that to `=1.1.alpha19` (bioconda-recipes#61248, 2025-12-10, by
GTDB-Tk's own maintainer), and its release notes give two reasons: GTDB-Tk
crashed under alpha20 with `Dune__exe__Multiprocessing.Child_error`
(GTDBTk#668, #670, #674), and a fixed version "ensure[s] reproducibility of
results". alpha19 is the 2016 upstream binary, built for linux-64 only.
pplacer's alpha21 (2026-01-15) lists "Fix Child_error crash" (pplacer#391) and
an OCaml 5 multiprocessing deadlock (#393). **Unverified that this is GTDB-Tk's
crash**: #391 was reported against pplacer run directly. bioconda's arm builds
are alpha20 and alpha22, and alpha22 was published 2026-01-30, after the pin.

*Installed* from conda using the recipe's `run:` list verbatim except for
`pplacer ==1.1.alpha22`. gtdbtk 2.7.2 went in with `pip install --no-deps`
from the same PyPI sdist the recipe builds. The environment has python 3.13.15
and skani 0.3.2, the same skani version thylakoid logs. Every other dependency
has a native arm build. pplacer is `Mach-O 64-bit executable arm64`, but its
`--version` prints `4d00f36-dirty`. pplacer#397 fixes that, merged 2026-09-02
and not yet in a release. *Corrected 2026-11-09:* it shipped in alpha23
(2026-10-07), whose osx-arm64 binary reports `v1.1.alpha23`. bioconda's
**Linux** alpha20 and alpha23 still report `dev` — on GenomeDK's linux-64
and on linux-aarch64 — because #397 reads `PPLACER_VERSION` at build time
and `recipes/pplacer/build.sh` never sets it; fix sent 2026-11-09 as
[bioconda-recipes#71400](https://github.com/bioconda/bioconda-recipes/pull/71400)
([upstream/pplacer-recipe-version-pr.md](upstream/pplacer-recipe-version-pr.md)).

*Executed* with the catalogue's command line, against the r232 database already
on the laptop (`~/postdoc/cm2-databases/gtdb`), on `116_2` and
`116_2 duplicate`: exit 0, **20.3 s** wall, peak RSS **9.2 GB** (largest child,
`/usr/bin/time -l`). Both came out `ani_screen` against `GCF_029023785.1` at
99.18, AF 0.917, and every column matches thylakoid's 09-02 summary.

**This run never reached pplacer, and no CompareM2 run has on any platform.**
Every gtdbtk summary on disk says `ani_screen`: 4 *E. faecium* and 7
*S. aureus*. The *Streptococcus* run above also records `ani_screen`, and the
*Methanoflorens* run finished in 22 s, which is too fast for a placement.
Genomes go to pplacer only when no species representative lies within the 95%
radius, i.e. novel species and many MAGs. GTDB-Tk's documentation puts pplacer
at ~140 GB of RAM for bacteria and ~100 GB for archaea, and its code warns
below 55 and 40 GB. That puts it out of reach of this laptop on any
architecture. `--scratch_dir` memory-maps the data to disk instead, using a
file of roughly that size, and this laptop has 115 GB free. Not tried.

So two things were open, and only the first one is about arm:

- **alpha19 against alpha22 placements**, which is the evidence GTDB-Tk's
  maintainers would need before they lift the pin. *Run since; see below.*
- **Memory**, which no package fixes. A Mac with 32 GB can classify genomes of
  described species, and nothing else.

### pplacer alpha19 against alpha20, 22 and 23: the crash is found, and fixed

Run on GenomeDK (linux-64), 2026-10-05 and 2026-10-12, with bioconda's own
builds. Every number, and where the raw data lives:
[upstream/gtdbtk-pplacer-evidence.md](upstream/gtdbtk-pplacer-evidence.md).

*Placements agree.* 234 genomes — 232 GTDB r232 non-representatives (192
bacterial, 40 archaeal; 116 isolates ≥ 95.9 % complete, 116 MAGs at 52.9–80 %)
plus the *E. faecium* duplicate pair — through `gtdbtk classify
--place_species`, the same alignments for every build: **0 of 234
classifications differ** alpha19 → alpha20 / alpha22 / alpha23 (alpha23 with
skani held at 0.3.2), 0 of 428 placements change top edge, max |ΔlogL| 0.0013;
alpha22 and alpha23 placements are numerically identical. alpha22 took 72 min against 101 min for
each of two alpha19 runs. 472 further queries built to stress the optimiser
(copies of leaves on edges < 1e-5, masked to 50–90 %, 20 %-mutated and
chimeric rows) on ar53 and class-level trees 1 and 4: same top edge for all
but two, and those two are exact ties.

*The alpha20 crash is an assertion, fixed in alpha22.* The error in GTDB-Tk
#674 (and a comment on #670), `Dune__exe__Multiprocessing.Child_error(_)`, is
pplacer's wrapper for any exception in a worker. pplacer#391's own data
reproduces it with bioconda's alpha20; single-process (`-j 0`) it is
`three_tax.ml, line 43: Assertion failed` — `assert(prox_bl >= 0.)`, which
pplacer#394 (alpha22) replaced with a clamp. One read is enough: alpha20 exits
2, alpha19 / 22 / 23 exit 0 and place it identically. Over all 7,825 reads,
alpha22 and 23 put every read on alpha19's top edge. The alpha19 → alpha20
diff is a port to current OCaml, gsl-ocaml and Batteries with no change to
placement logic; why alpha19 survives the same read is not established.

*#668, where the pin was decided, is a different failure*: pplacer exited and
wrote a JSON with no placements. A worker that dies without raising (a signal)
is dropped silently and its query lost — the event loop treats the closed pipe
as done. Killing one worker 40 s into the #391 data: alpha19 and alpha23 both
exit 0 with 4,885 of 4,886 placements. So the pin does not guard against it;
why #668's worker died is unknown.

*Not shown:* that #670 / #674 crashed on this assertion rather than on the two
optimiser exceptions alpha21 catches. No GTDB-Tk input tried — the 234, nor
the 472 — crashed alpha20. And alpha23 catches those exceptions in the first
optimisation pass only, not the final one (`core.ml:373` at v1.1.alpha23);
from reading the source, never observed.

*On Apple silicon GTDB-Tk reaches pplacer, after one code fix.* 2026-10-12, on
the laptop: gtdbtk 2.7.2's run requirements with `pplacer =1.1.alpha23` solve
on linux-64, linux-aarch64 and osx-arm64 (52, 52, 49 packages). On GTDB's r232
mock database (`classify_wf --place_species -f`) the osx-arm64 run hangs at
"Running Prodigal": `biolib_lite/parallel.py` hands name-mangled private
methods to `mp.Process`, which cannot be pickled under macOS's `spawn`
(`'Parallel' object has no attribute '__process_manager'`). Renamed to single
underscores it exits 0, pplacer step included, with a summary byte-identical
to the run forced to `fork` (6.0 s, 233 MB peak). The same bug is live on Linux under Python 3.14's
`forkserver` (GenomeDK, 3.14.8): released code hangs, killed at 600 s; renamed,
exit 0 in 24 s. It is why bioconda caps gtdbtk at `python <3.14`. Mock data
only: no real genome has been placed on arm. Both upstream changes are drafted,
checked and unsent: [upstream/gtdbtk-parallel-spawn-pr.md](upstream/gtdbtk-parallel-spawn-pr.md)
first, then [upstream/gtdbtk-pplacer-pin-pr.md](upstream/gtdbtk-pplacer-pin-pr.md),
then the pplacer follow-up the second one promises,
[upstream/pplacer-final-pass-issue.md](upstream/pplacer-final-pass-issue.md)
(drafted 2026-10-24).

*Re-checked on GTDB-Tk 2.8.0, 2026-10-24* (released 2026-10-13, in the
bioconda recipe the same day, still with `pplacer =1.1.alpha19` and
`python <3.14`): the run list with alpha23 solves on linux-64, linux-aarch64
and osx-arm64 (52, 52, 49 packages, as for 2.7.2), and on the laptop the mock
database hangs as released under `spawn` (killed at 180 s) and exits 0 in
5.2 s with the rename, summary byte-identical to the `fork` run; on GenomeDK
under Python 3.14.9 it hangs as released (killed at 600 s) and exits 0 in
30 s with the rename (job 5869055). Re-reading pplacer for the
follow-up corrected one line of the evidence note: a query with every location
skipped ends the run at `failwith "empty results"` (`core.ml:333`), not at the
assert on line 353.

*Re-checked 2026-10-27, before sending; nothing has moved.* The bioconda
recipe is byte-identical to the base the recipe diff was made against (blob
`6e27d0d`: 2.8.0, build 0, `pplacer =1.1.alpha19`, `python <3.14`), with no
open gtdbtk PR. pplacer is still at alpha23 (`master` f60eef0f) with no issue
activity since 10-20. GTDB-Tk's latest release is still 2.8.0, its `master`
`parallel.py` is byte-identical to the draft's `.orig` (unchanged since 2020)
and the rename diff applies cleanly, and no PR there touches it. The one
maintainer statement the pin PR paraphrases is accurate: pchaumeil on #668,
2025-11-27, "for the time being while investigating … `v1.1.alpha20`". Two
GTDB-Tk issues since the drafts were written, #709 (PplacerException on r232)
and #716 (pplacer on the mock database), are memory and a missing `-f`, and bear
on neither draft. Both PRs are still unsent.

*The rename is pushed, with a test, 2026-10-27*: [cmkobel/GTDBTk:parallel-spawn](https://github.com/cmkobel/GTDBTk/tree/parallel-spawn), one commit on GTDB-Tk's `staging`, which their CONTRIBUTING.md names as the PR
target. The added unit test runs `Parallel` under every start method: with the
rename it passes on the laptop (Python 3.14.3) and on thylakoid (3.11.2,
3.11.16); against `staging` as is, `spawn` and `forkserver` time out at 60 s
and `fork` passes, on both. **Sent 2026-10-27 as
[Ecogenomics/GTDBTk#723](https://github.com/Ecogenomics/GTDBTk/pull/723)**, framed
around Linux on Python 3.14 first and macOS second. The pin PR is still unsent;
its `#NNN` is now #723.

*Merged 2026-11-09* at 08:08Z by pchaumeil, into `staging` as `5f13497`, for
the next GTDB-Tk release; he wrote that it should also resolve #619 and #683,
both now closed. Not released that day: the latest is still 2.8.0, and the
bioconda recipe still caps `python <3.14` and pins alpha19. The pin PR's body
now cites #723 as merged, and is the next thing to send.

*#668's genome, 2026-11-09.* The genome behind GTDB-Tk #668, the issue where
the alpha19 pin was decided, is attached to it (`bin.1.txt`, a 6-contig
metabat bin). Run on GenomeDK (jobs 7741880–83) with the reporter's settings
against r232, identify and align once, then `classify --place_species
--pplacer_cpus 5` under alpha19, alpha20 and alpha23: all three exit 0, place
it in class-level tree 5 on the same edge with the same likelihood, and call it
*Mycobacterium abscessus*. alpha20 does not reproduce #668 on r232; r226, the
reporter's release, was not tried. The same pass found the pin PR's bare
`#668`-style references would have linked to 2015–16 bioconda PRs, and that
bioconda's Linux pplacer reports `dev` (above), so a recipe PR for that now
goes first: sent as
[bioconda-recipes#71400](https://github.com/bioconda/bioconda-recipes/pull/71400).

*linux-aarch64, 2026-11-09.* This laptop is linux-aarch64. gtdbtk 2.8.0's run
list with `pplacer ==1.1.alpha23` installs natively (53 packages) and
**unpatched** gtdbtk 2.8.0 runs GTDB's r232 mock database end to end, pplacer
included: exit 0, 8.6 s, 205 MB, summary byte-identical to the Mac and
Python 3.14 runs. Linux uses `fork`, so the #723 rename is not needed there
below Python 3.14 — the pin alone opens linux-aarch64. Mock data only; no real
genome has been placed on arm. Details: *Result 6* in
[upstream/gtdbtk-pplacer-evidence.md](upstream/gtdbtk-pplacer-evidence.md).

*On GTDB-Tk 2.8.0, 2026-11-09.* The 234-genome comparison, re-run on 2.8.0
(the version the pin PR changes) with alpha19 and alpha23: 0 of 234
classifications and 0 of 428 top edges differ, max |ΔlogL| 0.0013, as on 2.7.2.
All the evidence, every table regenerated from the run directories, is public
at https://gist.github.com/cmkobel/527f5b02932f5eac7d6604fb52515f8d, and the pin
PR now links it. **The pin PR was sent the same day as
[bioconda-recipes#71426](https://github.com/bioconda/bioconda-recipes/pull/71426)**, before
[bioconda-recipes#71400](https://github.com/bioconda/bioconda-recipes/pull/71400)
merged: the two are independent, and the body says #71400 fixes `dev`.
*#71400 merged 2026-11-10* (bgruening); bioconda's alpha23 build 1 reports
`v1.1.alpha23` on linux-64 and linux-aarch64, checked with `pixi exec`. At his
request the root cause went upstream as
[matsen/pplacer#399](https://github.com/matsen/pplacer/issues/399). #71426 was
labelled and waited for pchaumeil and aaronmussig; its body's `dev` sentence is
now history.

*Declined 2026-11-11* by pchaumeil, on the PR: the evidence "answers the
questions we had when we pinned alpha19", but GTDB-Tk will replace pplacer
with gPlace "in the coming weeks"
([Ecogenomics/GTDBTk#728](https://github.com/Ecogenomics/GTDBTk/issues/728)),
that release drops pplacer from the recipe, and they would rather not change
pplacer twice. 2.8.0 keeps alpha19. He says the gPlace release brings
linux-aarch64 and osx-arm64 support, with #723. On #728 the same day: GTDB-Tk
will place directly on the full trees, dropping the backbone and class-level
split that exists to keep pplacer within memory, and there will be no
`--placer` option meanwhile. **None of that release exists yet; nothing here
has run it.** Carl answered and closed the PR the same day, and pchaumeil
closed #728 saying he will update it when the gPlace version of GTDB-Tk is
available: #728 is the one to watch.

### panaroo on linux-aarch64 needs intbitset alone

Measured 2026-10-05 on the laptop in native aarch64 containers. Note:
[upstream/intbitset-linux-aarch64.md](upstream/intbitset-linux-aarch64.md).
conda-forge has never built intbitset for linux-aarch64, and that is the only
gap: prokka's chain solves there (453 packages), so #69901 is not needed on
this platform. intbitset 4.1.2 py3.13 built in conda-forge's own aarch64 image
with a one-line `conda-forge.yml` change, and bioconda's **published** panaroo
1.8.0 against it — 456 packages — ran the prodigal test set to 3,569 clusters,
0 of 3,569 differing for the duplicate pair, 0 SNPs, and a
`gene_presence_absence.Rtab` byte-identical to the osx-arm64 runs. Native
Windows is out on both architectures: five bioconda tools have no Windows
build. All four aarch64 configs, py3.11–3.14, built locally and passed the
import test; the change was sent the same day as [intbitset-feedstock#25](https://github.com/conda-forge/intbitset-feedstock/pull/25).

*Corrected 2026-10-20:* "byte-identical to the osx-arm64 runs" was two arm64
builds agreeing on the same wrong answer — see the next section. linux-aarch64
is the same ISA, so #25 would carry the problem to it.

*#25 merged 2026-10-25*, and conda-forge now publishes intbitset 4.1.2 for
linux-aarch64 (checked on anaconda.org 2026-10-27, beside linux-64, osx-64,
osx-arm64 and win-64). So "never built" above is history: panaroo should now
install on linux-aarch64 from published channels alone. **Not run** — no install
from the published packages has been tried. Until bioconda carries panaroo 1.8.1
([bioconda-recipes#70730](https://github.com/bioconda/bioconda-recipes/pull/70730),
still open on 2026-10-27; the channel's latest is 1.8.0), what installs there
is 1.8.0 with the `-aS` typo. *#70730 merged 2026-10-27 at 20:37:26Z*, so 1.8.1
is now what the channel offers; an install on linux-aarch64 from published
packages alone has still not been tried.

### panaroo installs on arm, and its cleaning stage does nothing there

Measured 2026-10-19 and 10-20, laptop (`osx-arm64`) against thylakoid
(`linux-64`): the catalogue's panaroo command on the four bakta GFF3s in
`results_full13/samples/`, the files thylakoid's 09-02 run read.

*It installs and runs.* `PERL_ENV` as the catalogue declares it solves and
installs natively on `osx-arm64` from conda alone: panaroo `pyhdfd78af_1`,
intbitset 4.1.2, mlst 2.33.1, python 3.12.15. Exit 0, and the duplicate pair
differs in 0 of 4,060 clusters.

*It gives a different pangenome.* **4,060 clusters / 1,974 core on arm against
3,780 / 2,091 on linux-64** — the 09-02 run, and a rerun on 2026-10-19 in the
3.5.1 release check's `perl` environment, which has the same networkx 3.7 and
intbitset 4.1.2 as arm. Pinning arm to linux's numpy 1.26.4 and scipy 1.17.1
changed nothing. Both platforms build the same pre-filter graph (4,290 nodes,
4,711 edges) from a byte-identical first CD-HIT clustering (4,063 clusters),
and part in the cleaning stage.

*The cause is a typo in panaroo meeting undefined behaviour in CD-HIT.*
`iterative_cdhit` passes `aS=AS` where it means `aS=aS` (`panaroo/cdhit.py`
lines 333, 417 and 431 on master, checked 2026-10-20; lines 193 and 206 are
right), so every clustering in the cleaning stage runs `cd-hit -aS 99999999` —
a coverage *fraction*. CD-HIT 4.8.1 computes `min_aln_lenS = (int)(double(len)
* options.short_coverage)` (`cdhit-common.c++:2700`), which overflows `int`, and
an out-of-range double→int conversion is undefined. x86's `cvttsd2si` returns
INT_MIN, so the filter passes everything; arm64's `fcvtzs` saturates to
INT_MAX, so it rejects every alignment. Which instruction each build emits is
inferred, not disassembled; the behaviour is measured — `cd-hit -c 0.9` on
panaroo's 11,187 proteins:

| `-aS` | linux-64 | osx-arm64 |
| --- | --- | --- |
| 0.0, what panaroo means | 3,578 | 3,578, byte-identical |
| 0.0001 | 3,582 | 3,582, byte-identical |
| 0.5 | 3,598 | 3,598, byte-identical |
| 21.69, impossible but no overflow | 11,174 | — |
| 99999999, what panaroo passes | **3,582**, byte-identical to 0.0001 | **11,174**, byte-identical to 21.69 |

So on arm the iterative clustering that collapses gene families merges nothing.

*It is the whole difference.* With the three lines patched in a shadow copy on
`PYTHONPATH`, neither environment touched, both platforms give **3,778 clusters
/ 2,092 core**, identical gene-to-cluster partitions, a byte-identical
`gene_presence_absence.Rtab`, and all 1,826 per-gene blocks of the filtered core
alignment identical. The alignment files still differ, in concatenation order
only: panaroo orders genes by `os.listdir()` (`generate_output.py:405`), which
is filesystem order. Pairwise SNPs counted off both are 0 / 1,893 / 2,645 /
1,699, the 09-02 snp-dists figures.

*The typo moves linux-64 too, slightly*: 3,780 → 3,778 clusters, 2,091 → 2,092
core. Any positive `-aS` enters CD-HIT's coverage branch (line 2698), and that
alone moves four short sequences (141–198 aa) out of clusters with longer
representatives. Why that branch rejects them at a zero threshold was not
traced.

The typo was reported in 2024 as panaroo#303. The author confirmed it but
judged it harmless, on the grounds that global alignment overrides `-aS`. CD-HIT
4.8.1 does not do that: line 2698 enables coverage control regardless of `-G`,
and every measurement above ran in global mode. Only the two reported lines were
fixed (`1662aed`, 2024-09-20).

CompareM2 runs on linux-64 only and is not affected. The fix is three
characters in panaroo, **sent 2026-10-20 as
[gtonkinhill/panaroo#382](https://github.com/gtonkinhill/panaroo/pull/382)**, merged
2026-10-22 and released in panaroo v1.8.1 on 2026-10-26; note in
[upstream/panaroo-cdhit-aS.md](upstream/panaroo-cdhit-aS.md). The bioconda
update to 1.8.1, [bioconda-recipes#70730](https://github.com/bioconda/bioconda-recipes/pull/70730),
was open on 2026-10-26. Until a run on 1.8.1 is measured, the arm numbers above
describe 1.8.0.

### linux-aarch64, end to end — 2026-11-10

**The goal is now full arm support on Linux and macOS.** This is the first
pipeline run on arm. Measured on the laptop, an M1 MacBook Pro running Asahi
Linux: aarch64, **16 KiB pages**, 8 cores, 16 GB. Also measured by CI on the
`arm-support` branch, run 42813563765: `ubuntu-26.04-arm` at 4 KiB pages and
`macos-latest` (arm64) at 16 KiB. Working material, outside git:
`~/cm2-aarch64/` on the laptop.

*The pipeline's own environment* is in `pixi.lock` for linux-aarch64 and
osx-arm64 since 2026-11-11: python 3.14.10 and snakemake 9.27.1 on both, the
versions `arm_probe.sh`'s copy solved to on linux-aarch64, against 3.11.16 and
9.16.3 on linux-64. On linux-aarch64, on the laptop, the 389 unit tests pass
(399 after the biosynthesis merge, rerun from the lock 2026-11-15)
and `pixi run test-fast` gives 8 of 8 steps, the duplicate pair at 100.00% ANI
and 0.00000 mash distance. **osx-arm64 is solved, not installed**: nothing has
run on macOS from this lock.

*Solve*, the six files `render_envs` writes, `pixi lock` per platform. **Five
of six on linux-aarch64, and five of six on osx-arm64.** gtdbtk fails on both,
on `pplacer 1.1.alpha19` (bioconda-recipes#71426, declined for the gPlace
release; see *On GTDB-Tk 2.8.0* above). *Since GTDB-Tk 2.9.0, six of six on
both: see* GTDB-Tk 2.9.0 on Linux arm and macOS, in CI *below.* Versions that differ from
linux-64: linux-aarch64 gets **bakta 1.11.4**, because bakta 1.12 needs
`blast >=2.17` and bioconda's blast recipe has linux-aarch64 commented out
(CircleCI timeouts, bioconda-recipes#58217). osx-arm64 gets bakta 1.12.2, and
mlst 2.33.1 as on 2026-09-02.

*As shipped.* `--demo`: 11 of 11, exit 0, 53 s. A second run found nothing to
do, and `check.py demo` passes. The thirteen tools other than GTDB-Tk, over
`tests/E._faecium`, with the pipeline fetching its own databases (bakta light
1.34 GB in 3:01 at 7.4 MB/s): **exit 1 at bakta, 414 s.** bakta 1.11.4 came
with pyhmmer 0.12.3, and `orf.py` calls `hit.name.decode()` on what pyhmmer
0.12 made a `str`: `AttributeError: 'str' object has no attribute 'decode'`.
bioconda's 1.11.4 allows any `pyhmmer >=0.10.15`. Draft:
[upstream/bakta-linux-aarch64.md](upstream/bakta-linux-aarch64.md). Run again
with `--keep-going` by `tests/environments/arm_probe.sh` (exit 1, 511 s): mlst,
CheckM2 and skani match thylakoid, and **nothing downstream of bakta runs** —
AMRFinder, panaroo, snp-dists, FastTree, CarveMe and biosynthesis. One crash
costs seven of the thirteen tools.

*bakta 1.11.4 itself is sound.* With pyhmmer 0.11.4, on the four genomes,
93–110 s each at 8 threads: **every count in the summary and every `.faa` is
identical to thylakoid's bakta 1.12.1** (`results_two_envs`), and the
duplicate pair is identical to itself.

*With the annotation environment patched*: `pyhmmer <0.12` installed into it,
in a separate conda prefix. That is the one departure from what a user gets.
**29 of 29 steps, exit 0, 923 s**, at `--cores 4`:

| | linux-aarch64 | thylakoid |
| --- | --- | --- |
| bakta CDS | 2,588 / 2,588 / 3,180 / 2,815 | same |
| AMRFinder genes | 7 / 7 / 11 / 8 | same |
| mlst | ST32 / ST32 / ST117 / ST78 | same |
| CheckM2 | 100.0 at 0.47 / 0.47 / 3.42 / 1.54 | same |
| skani, 116_2 to its pair / E8202 / SRR24 | 100.00 / 99.14 / 98.91 | same |
| snp-dists | pair 0; strains 1,699 / 1,893 / 2,645 | same |
| FastTree | pair joined at 0.0 | same |
| CarveMe reactions | 1,743 / 1,743 / 1,813 / 1,743 | same, 2026-09-03 |
| biosynthesis, de novo / upstream / none / absent | 11/6/11/2 twice, 10/9/9/2, 10/7/11/2 | same |
| panaroo clusters / core | **3,780** / 2,092 | 3,778 / 2,092 |

*panaroo's 3,780 is 1.8.1, not arm.* 1.8.1 carries #382, the `-aS` fix, and a
second fix, #381, where `find_missing.py` used a stale `sid` and assigned every
merged node to one genome. 3,778 was measured on 2026-10-20 with the `-aS` fix
alone. With #381 reverted in a shadow copy, 1.8.1 on arm gives **3,778 /
2,092**, and thylakoid's own bakta 1.12.1 GFF3s give 3,780 here as well, so
neither the annotations nor the architecture are the cause. x86 on 1.8.1 is
inferred to give 3,780. **Not run**: the probe on thylakoid was not executed in
this session.

*The CI checks, on three platforms.* `check.py run` against the laptop's
deployed environments passes all five. In CI all 22 jobs pass. CarveMe's
*E. coli* carve reaches the same optimum, **primal 1951.8, on x86 (7.1 s),
Linux arm (10.9 s), macOS arm64 (10.0 s)** and the laptop (7.7 s), and comes
out 29 of 30 on each. CheckM2's zero vector gives thylakoid's `general 6.38
contamination 4.30 specific 2.17` on all of them. The Linux arm demo passes.

**The annotation check passes on a bakta that crashes.** It only calls
`--version`, the blind spot check.py's docstring names (bakta 1.8.1 on
pyrodigal 3.x). Catching this needs bakta on real input, which needs the
1.3 GB database. Not added.

**Not covered:** GTDB-Tk, which cannot be installed on arm. x86 on panaroo
1.8.1. 16 KiB pages on Linux, which only this laptop has (GitHub's Linux arm
runner is 4 KiB). macOS through the pipeline: `comparem2` refuses there, and
CI checks only the environments. `tests/environments/arm_probe.sh` is the
script for running it there. *Run on macOS the same day: see the next section.*

### macOS arm64, end to end — 2026-11-10

The first pipeline run under macOS. The same M1 laptop, booted into macOS
(Darwin 27.2.0, 16 KiB pages), `arm_probe.sh` at `1c68c93`, which calls
`main()` with the platform refusal switched off. Working material, outside git:
`~/cm2-arm-probe/`. osx-arm64 resolves bakta 1.12.2, mlst 2.33.1, panaroo
1.8.1, carveme 1.6.6, and checkm2 1.1.0 on Python 3.12.15.

*`--demo`, twice:* 4 of 4 tools, `check.py demo` passes, and the second run
found nothing to do. *The thirteen tools other than GTDB-Tk* over
`tests/E._faecium`, with databases and environments already in place: **exit 1,
on checkm2 alone.** Against thylakoid, **19 of 20 hold**: bakta CDS, AMRFinder,
mlst, skani, panaroo 3,780 / 2,092 (the 1.8.1 figure, as on linux-aarch64),
snp-dists, FastTree, and CarveMe and biosynthesis for all four genomes. The
duplicate pair agrees in every tool that ran.

*The wall time is not a measurement.* 2,385 s, of which **about 1,285 s was the
laptop asleep**: `pmset -g log` has idle sleep at 14:16:05 for 595 s and
maintenance sleep at 14:26:09 for 690 s, matching to the second the two gaps in
panaroo's alignment step, after which all four genes in flight finished
together. Awake, the run was about 18 minutes at `--cores 4` and panaroo's
alignments about 4. The probe now restarts itself under `caffeinate -i` on
Darwin.

**checkm2 fails under `spawn`, macOS's default start method.** The same bug
GTDB-Tk had (#723): `predictQuality.py` hands four name-mangled methods,
`__set_up_prodigal_thread`, `__reportProgress`, `__set_up_metadata_thread` and
`__report_progress_metadata`, to `mp.Process`, and the child process cannot look
them up again by name. Every prodigal worker dies, and the run ends at `No
protein files were generated`. Reproduced outside Snakemake, then run from a
shadow copy with the four renamed to one underscore, on 116_2:

| | `spawn` | `forkserver` | `fork` |
| --- | --- | --- | --- |
| as released | AttributeError, 10 s | AttributeError, 10 s | 100.0 / 0.47, 49 s |
| renamed | 100.0 / 0.47, 56 s | 100.0 / 0.47, 56 s | 100.0 / 0.47, 50 s |

Renamed, over all four genomes: **completeness 100.0, contamination 0.47 /
0.47 / 3.42 / 1.54**, thylakoid's numbers, in 1 min 54 s.

It is known upstream and not moving. Issue
[chklovski/CheckM2#97](https://github.com/chklovski/CheckM2/issues/97) has been
open since 2024-02; [#164](https://github.com/chklovski/CheckM2/pull/164), open
since 2026-10-30 and unreviewed, makes the same four renames plus `== None` to
`is None`. The last commit to CheckM2's `main` is 2025-03-20, and the release
is still 1.1.0. The bioconda recipe is `noarch: python` with no patches, so a
recipe patch would reach every platform at once. Linux is not exposed while
the environment stays below Python 3.14, where `forkserver` becomes the
default. **What holds it there is TensorFlow**: checkm2 1.1.0's own
`tensorflow >=2.17,<2.20` has no build for Python 3.13 or 3.14 on linux-64,
linux-aarch64 or osx-arm64, so `pixi lock` finds no solution for `python
3.13.*` or `3.14.*` on any of the three and solves `3.12.*` (2026-11-11).
Linux is exposed the day that range admits a 3.14 build.

**#164 itself, run on linux-aarch64 on 2026-11-11**, applied to a copy of
bioconda's build 2: `predict` over the four genomes gives a report
byte-identical to the 11-10 `fork` run under `spawn`, `forkserver` and `fork`
alike, and the released copy fails under `spawn` on Linux exactly as on macOS.
Through the real `bin/checkm2` under `spawn`, `checkm2 testrun` fails as
released with #97's message and passes patched. conda-build 26.9.1 builds the
patched recipe, and its `run_test.py` passes with the patch and fails without
it. Not yet run on macOS as the exact diff. Draft recipe patch, numbers and the
database-free test:
[upstream/checkm2-spawn-recipe-pr.md](upstream/checkm2-spawn-recipe-pr.md).

**CI is blind to it.** `check.py`'s CheckM2 check loads the three models on a
zero vector and never reaches `predict`'s prodigal stage, which is why
`macos-latest` passes.

### GTDB-Tk 2.9.0 on Linux arm and macOS, in CI — 2026-12-18

GTDB-Tk 2.9.0 replaced pplacer with gPlace, and `gtdbtk>=2.7` now solves on
linux-aarch64 and osx-arm64. `gtdbtk-arm`, the job that failed once that
solve succeeded, did so in the 2026-12-07 and 2026-12-14 weekly runs. Run
50341837247 on the `gtdbtk-arm` branch, with that job deleted and the
`gtdbtk` exclusions dropped from `build`:

| job | ubuntu-latest | ubuntu-26.04-arm | macos-latest |
| --- | --- | --- | --- |
| `build (gtdbtk)` | pass | pass | pass |
| `gtdbtk` (`--until gtdbtk`, trimmed R232) | pass | pass | pass |

All three ran gtdbtk 2.9.0 with gtdb-gplace 0.1.2, and `check.py gtdbtk`
gave each the same four answers: *s__Enterococcus_B faecium* by ANI screen
at 99.18, 99.18, 99.13 and 99.03. On macOS the pipeline ran through `main()`
with the platform refusal switched off, as `arm_probe.sh` does; that is what
a user cannot do. Every macOS job waited for a runner and was cancelled in
the first attempt; the second attempt ran all but `build (basic)`, which was
cancelled again for the same reason and has built on macOS in earlier weeks.

**What this covers is the ANI screen.** The trimmed package has no
placement trees, so gPlace is installed and never run, on any platform. A
placement on arm is the step after `notes/GTDBTK_2.9_PLAN_2026-12-10.md`.

*Later the same day, with the macOS refusal replaced by a warning*
(DECISIONS.md): run 50366532739. **`comparem2 --demo` as a user types it
passed on macOS** for the first time in CI. It printed the warning, gave
`check.py demo`'s four checks (pair identical in seqkit, 100.00% ANI in
skani, joined at 0 in mashtree), and the second run found nothing to do. The
macOS `gtdbtk` job, now unpatched, gave the same four classifications. Every
other job passed except `build (basic, macos-latest)`, which never got a
runner. The macOS `demo` built that environment and ran in it.

## Databases

| Database | Download | On disk | Note |
| -------- | -------: | ------: | ---- |
| GTDB r232 | 60.8 GB | **~101 GB** | download measured; on-disk measured 2026-09-03 when the root was moved, as `du -h` 94G. 97% of the measured download total. **r226 was wrong**: gtdbtk 2.7.2 accepts only r232 |
| CheckM2 | 1.7 GB | ~3.1 GB | measured, as `du -h` 2.9G |
| Bakta light | 1.3 GB | ~4.3 GB | download figure is Bakta's documented one; on-disk measured, as `du -h` 4.0G |
| AMRFinder | unmeasured | ~245 MB | by `du`, flags not recorded; version `2026-10-29.1`, 24 s to fetch with `amrfinder_update -d`, measured on thylakoid 2026-11-07. Under `--databases` since then; it lived in `$CONDA_PREFIX` before. No static URL, so no `content-length` to record as a download size |

On-disk figures in this table are converted to decimal GB, the unit the
downloads are in. `du -h` counts in binary units and rounds up, so 94G is at
most 100.9 GB, and the root's byte count below pins GTDB at 100.4–100.9 GB.
They were recorded in binary units until 2026-11-09, which understated the
volume to plan by 7 GB. Re-measure with `du -sb` before quoting any of them
more precisely.

Software was 7.7 GB deployed in the two-environment layout (1.4 GB by `du`
for the six since 2026-09-07; see *Environments*) against 62.5 GB of measured
downloads, and GTDB-Tk is 60.8 GB of it. (This line said 1.58 GB until 2026-09-04; that was the
superseded pixi-manifest figure recorded under *Environments* above, measured
with sylph still in the set, and it contradicted the two-environment table on
this same page.) It was 143 GB until the release changed. **On disk the root is
107.8 GB** (107,812,346,055 bytes, measured when it was moved to `/midifiler`,
before AMRFinder's database moved in; `du -h` printed 101G) — extraction
inflates GTDB from 60.8 to about 101 GB, which is the figure to plan a volume
around rather than the download size. The fetch deletes the tarball only after
extracting it, so the peak while GTDB extracts is about 169 GB (not measured;
the root plus the tarball).

## Where things live on thylakoid

24 cores, 125 GB RAM. `/evo` is NVMe, 1.8 T with 785 G free; `/midifiler` is
spinning (`/dev/sda`, `rotational=1`), 13 T with 3.0 T free; `/home` sits on the
other NVMe with 101 G free, which is why neither default location is used.
Measured 2026-09-03. Earlier note: 914 GB free on `/evo` (2026-09-02, before the
60.8 GB download).

| | |
| --- | --- |
| checkout | `/evo/postdoc/CompareM2` — a real clone, current with `origin/master` as of 2026-09-03, and **the only one with a `.pixi`** (843 MB now that the tools are Snakemake's job, down from 8.8 GB). **The path followed the repository rename**; the old lowercase path does not exist |
| scratch clone | `/evo/postdoc/cm2-biosynth-check` — at `e5b181a`, one behind, no `.pixi` of its own; the biosynthesis verification ran here, and it is now deletable |
| databases | `/midifiler/carl/cm2_db_v3` — **107.8 GB** (about 101 of it GTDB r232; `du -h` 101G and 94G), deliberately **outside** any checkout so deleting a checkout does not cost a re-download. Moved off `/evo` on 2026-09-03 at Carl's call: `/midifiler` is 13 T where `/evo` had 785 G free. 12m23s at 138 MB/s, verified byte-identical at 107,812,346,055 |
| conda prefix | `/evo/postdoc/cm2-envs-two` — 7.7 GB, **2** environments (`main` 6.0 GB, `checkm2` 1.8 GB). The older `cm2-conda-envs` (8.6 GB, 8 single-tool environments) is orphaned and deletable |
| pixi | `/home/thylakoid/.pixi/bin/pixi`. `conda` now comes from the pixi *environment* (a declared dependency, 26.7.1); the pixi **global** at `~/.pixi/bin/conda` is what the 09-03 failure was about and is no longer relied on |

**As of 2026-10-12 `ssh thylakoid` logs in as `thylakoid` again**, with
the key in `~/.ssh/config`. What follows is what was true before.

**Getting in, as of 2026-09-09: the `thylakoid` account rejects the laptop's
key** — `Permission denied (publickey)` on all three host aliases, with
`~/.ssh/id_ed25519` offered and refused. The `ghrunner` account on the same
machine and port (`kbintra-test2` in `~/.ssh/config`) takes the same key and
logs in. That account reads `/evo/postdoc` but writes nothing in it, so work
from there means its own clone, its own `.pixi` and its own
`$COMPAREM2_CONDA_PREFIX` under `/home/ghrunner` — 73 G free on `/`, and pixi's
package cache is shared, so `pixi install` was 2 s. `/home/thylakoid/.pixi/bin/pixi`
is world-executable, and `git` is `/usr/bin/git`; there is no `/usr/bin/time`.

```bash
cd /evo/postdoc/CompareM2

pixi run pytest          # 250 tests, no tools or databases needed
pixi run test-fast       # 4 genomes, no databases needed

pixi run comparem2 --setup     # deploy the six environments, once
pixi run comparem2 my/*.fna \
  --output results_myrun \
  --cores 24
```

**No path flags needed, as of 2026-09-03.** Both variables are now in
`.bashrc` and a run with neither `-d` nor `--conda-prefix` was verified to pick
them up:

```bash
export COMPAREM2_DATABASES=/midifiler/carl/cm2_db_v3     # 13 T, spinning
export COMPAREM2_CONDA_PREFIX=/evo/postdoc/cm2-envs-two  # NVMe
```

**The split is deliberate.** Databases are 101 GB and mostly GTDB read
sequentially, so they belong on the big spinning volume; the environments are
only 7.5 GB, so moving them would not help, they are tens of thousands of small
files activated by every rule, and moving the prefix **invalidates every
environment** because its realpath is in Snakemake's hash.

**Both exports are load-bearing, and one was actively wrong before this.**
`.bashrc` had three stacked v2-era `COMPAREM2_DATABASES` lines, the last
winning: `/midifiler/carl/comparem2_databases`, which holds 480 GB of *v2* data
and **none of v3's ready markers**. So a `cm2` run without `-d` would have seen
four databases as absent and refetched 62.5 GB into it. Every v3 verification
run passed `-d` explicitly, which is why it never bit. The v2 lines are now
commented; a v2 run needs its path passed. `COMPAREM2_PROFILE` is left alone —
v3 never reads it.

**No `--isolated-launcher` and no `--use-conda`** — both were deleted on
2026-09-03.

To skip the 60.8 GB:

```bash
--until seqkit checkm2 bakta amrfinder mlst mashtree treecluster skani \
        panaroo snp-dists fasttree carveme biosynthesis
```

## Packaging

The code side of the bioconda package is done; the release is not. What exists:
`pyproject.toml`, the `comparem2`/`cm2` entry points, `--conda-prefix`, and a
draft recipe in `recipe/`. The model is *pipeline only*, and since 2026-09-03 it
is the *only* model — see [DESIGN.md](DESIGN.md#one-deployment-model-and-six-environments).

| | |
| --- | --- |
| environments a full run builds | **6** since 2026-09-07 — 18 rules over `basic`, `perl`, `annotation`, `gtdbtk`, `carveme` and `checkm2`. 1.4 GB by `du`, deduplicated by hardlinks, so not comparable to the 7.7 GB the two-environment layout was measured at |
| flags the user needs for any of this | **none.** `--use-conda` and `--isolated-launcher` were deleted. `comparem2 --setup` is available to do the build up front |
| published recipe today | `comparem2` **3.0.0**, `noarch: python`, maintainer `cmkobel`, on anaconda.org since 2026-09-04 12:16:47Z. It replaced 2.16.2, `noarch: generic` |
| **3.1.0 was tagged and never published** | its autobump PR [#68842](https://github.com/bioconda/bioconda-recipes/pull/68842) has been open and green since 2026-09-04T20:15:57Z. Nothing is wrong with it: bioconda's `.mergify.yml` auto-merges an autobump PR only once it is more than three days old, so it becomes eligible 2026-09-07T20:15:57Z |
| version here | **3.2.1**, in four files: `src/comparem2/__init__.py`, `pixi.toml`, `citation.cff` and the draft `recipe/meta.yaml`. A unit test enforces the first two agreeing |

**The deployment model has been executed whole**: all fourteen tools, both
environments, 31 of 31 steps, correct results, report rendered — see *Two
environments, every tool deployed* above. **There is no untested case left in
it.** The recipe's `run` requirements are already the right shape: the pipeline,
its Snakemake plugins, and `conda`, with the tools deliberately absent.

### The package was built and installed, 2026-09-03

Run in a directory that did not exist beforehand, `/evo/postdoc/cm2-install-test`
on thylakoid, from a `git clone` of `origin/master` at `f9ab013` turned into a
tarball with `git archive --prefix=CompareM2-3.0.0/ HEAD`. That is the same
construction GitHub serves for a tag, so nothing uncommitted in a working tree
could leak into what was tested. **No pixi anywhere in this.**

| step | result |
| --- | --- |
| `conda create` of the recipe's `run` deps + `pip`/`setuptools` | 17.6 s. python 3.12.14, snakemake 9.26.1, textual 8.2.8, setuptools 84.0.0, conda 26.7.1 |
| `python -m pip install . --no-deps --no-build-isolation` — the recipe's build script verbatim | wheel built, `comparem2-3.0.0.dev0-py3-none-any.whl`, 118,589 bytes |
| the recipe's four test commands | all exit 0: `import comparem2`, `comparem2 --version`, `comparem2 --help`, `cm2 --help` |
| `comparem2 --dry-run`, all fourteen tools | **31 of 31 steps** in the DAG, exit 0; the three database rules correctly seen as satisfied |
| `comparem2 --setup` into an empty `--conda-prefix` | **60.9 s**, both environments built. Warm package cache — not a cold-download figure |
| `comparem2 ... --until seqkit mashtree treecluster skani` | 8 of 8 steps, exit 0, **7.4 s**, `report.html` written |
| `conda-build recipe/` | **2m48.9 s**, `comparem2-3.0.0-py_0.conda`, 117,314 bytes, test section passed |
| `conda create ... comparem2` from that package | 16.3 s; `bin/cm2` and `bin/comparem2` both present and working |
| the same four-tool run from the *package* install | 8 of 8, exit 0, **4.9 s**, seqkit output md5-identical to the pip-installed run |

The standing cross-check holds through both installs: mashtree distance 0.00000
and skani 100.00% for the duplicate pair, identical seqkit tables
(`1b7a857b4009c7ee69d822b904e33b4f` from both).

**The one blocker is the version.** The built package is labelled `3.0.0` by
`meta.yaml` while the wheel inside it is `comparem2-3.0.0.dev0.dist-info` and
`comparem2 --version` prints `CompareM2 3.0.0.dev0`. Release step 1 in
[recipe/README.md](recipe/README.md) already covers it; this is what it looks
like if it is skipped.

Four things this answered that a solve could not:

- **`noarch: python` ships no `bin/` files.** `info/files` lists only
  `site-packages/…`; the two entry-point scripts are generated at install time
  from `info/link.json`. Confirmed by installing the built package rather than
  by reading the file list.
- **A read-only package prefix is fine.** `prepare()` writes the Snakefile and
  the env files under `<output>/.comparem2/`, never beside the installed
  module, and both real runs did exactly that. *Superseded 2026-09-04 in one
  respect:* `src/comparem2/` no longer holds only Python. `demo/plasmids.zip`
  is there and does need a `[tool.setuptools.package-data]` entry — measured in
  the built wheel at **582,959 bytes** against **122,612** for the same tree
  with the archive deleted (2026-09-04; the earlier "572 KB against 109 KB"
  mixed units), and `--demo` extracts it
  into `<output>/demo_assemblies/` rather than beside the module, so the
  read-only conclusion still holds.
- **`conda` as a run dependency works as intended.** Activating the environment
  puts `conda` on PATH and Snakemake finds it; the deployed environments landed
  in the prefix given by `$COMPAREM2_CONDA_PREFIX`.
- **The recorded `depends` are exactly the five plus python**: `conda`,
  `python >=3.11`, `snakemake-executor-plugin-cluster-generic`,
  `snakemake-executor-plugin-slurm`, `snakemake-minimal >=9,<10`, `textual`.
  License lands as `GPL-3.0-or-later` with `LICENSE` in
  `dist-info/licenses/`.

conda-build emitted two warnings, both benign: the missing source hash (the
source was a local file by design) and its generic "Number of parsed outputs
does not match detected raw metadata blocks", which the two `{% set %}` lines
provoke in recipes that have no `outputs:` at all.

The source tarball is **30 MB, 29 MB of it `tests/`** (the zipped genomes).
Bioconda downloads that on every build. Not a blocker, and not worth splitting
the test data out over.

`/evo/postdoc/cm2-install-test` is **9.8 GB**, 7.7 GB of it a second copy of the
two tool environments in its own prefix. Deletable once this is written down.

### v3.0.0 is on bioconda, and what the next release owed
Released 2026-09-04. `v3.0.0` points at **`b217b50`**, tarball sha256
**`f7644b3a…`**. [PR #68805](https://github.com/bioconda/bioconda-recipes/pull/68805)
merged at **12:14:21Z** (`8278c92`, approved by bgruening) and
`noarch/comparem2-3.0.0-pyhdfd78af_0.conda` was on anaconda.org at
**12:16:47Z** — 2m26s from merge to available. Tag, merged recipe and published
package all agree; the hash was re-verified against a fresh download and the
61 files of `b217b50` compared byte-for-byte against the tarball.

The tag moved three times — `009c88b` → `b217b50` → `42e2d0d` → `b217b50` —
and the round trip needs explaining, because `b217b50` is knowingly **not** the
best commit. Its own CI is red: `1da59af` added a caveat to `guidance.py`
without regenerating the page derived from it, and the four commits from there
to `ec9b19c` all fail `docs/generate.py --check`. `42e2d0d` fixes that and adds
the unit test that would have caught it.

**It went back because the PR had already merged.** A second recipe update
carrying `42e2d0d`'s hash was pushed to the fork branch at 12:16:51Z — 2m30s
*after* the merge and 4 s after the package was uploaded — so it went nowhere
and the PR head stayed at `ddb0a1c`. (An earlier version of this entry blamed a
GitHub sync failure over eleven minutes. That was wrong: nothing failed to
sync, the branch simply no longer had an open PR.) Moving the tag back to
`b217b50` was then not tidiness but a requirement — the shipped recipe declares
`f7644b3a`, and a tag pointing anywhere else would leave the release
unrebuildable. Re-tagging reproduced `f7644b3a` exactly. The orphan commit
`5e4d7c7` was reset off the branch.

**What went wrong, and it was luck that it did not:** the tag was force-moved to
`42e2d0d` at roughly 12:15–12:16Z, inside the 12:14:21–12:16:47Z window in
which bioconda was building against it. The build succeeded, so it fetched bytes
hashing to `f7644b3a` — but whether that is because it downloaded before the
move or because GitHub served a cached archive is not determinable after the
fact. **Do not move a tag once its recipe is merged and building.** The check
that would have caught it is one line: read `.merged_at` before touching the tag.

The cost of tagging the red commit is bounded and cosmetic: the stale page is
mkdocs source, readthedocs builds from `master`, and the conda package neither
builds nor ships it — three platform builds passing on that exact tarball is the
evidence. What ships is right; what is tagged has a red docs check.

**So the next release owes the contents of `42e2d0d`** — the regenerated page
and its test. Both are on `master` and ship in **v3.1.0**; nothing else was
outstanding from this round.

**The published package installs.** `conda install -c conda-forge -c bioconda
comparem2` into a clean environment resolves to v3, checked by Carl on
2026-09-04 — so the `=3` the docs recommend is a guard against a resolver
falling back to a v2 build under conflict, not a workaround for a channel that
does not yet serve v3. An earlier version of the docs said the pin was needed
"until the channel settles", which named no mechanism and was wrong.

Loose end, **now closed**: autobump
[PR #68821](https://github.com/bioconda/bioconda-recipes/pull/68821), opened by
the bot at 12:25:44Z after the tag moved. Its hash was correct but it was a
version-only bump — it neither dropped v2's `build.sh` nor set `noarch: python`,
so merging it would have undone the recipe #68805 landed. Only bioconda could
close it, and it is closed (checked 2026-09-04, `state: CLOSED`,
`mergedAt: null`).

**And that inverts the bot's role from here on.** #68821 was dangerous because
it was generated from v2's recipe while the shape change was still in flight.
The published recipe is now the v3 shape, so a version-only bump is exactly the
right change — which is what autobump does, and it is enabled. From v3.0.0
onward **pushing the tag is the release**; see
[recipe/README.md](recipe/README.md).

### `cm2 --demo` has been run
Measured on thylakoid 2026-09-04 at `7c98aa9`, against an existing
`--conda-prefix`: **11 of 11 steps, about 3 s** (20:15:08 → 20:15:11), report
**39,716 bytes**. The six bundled plasmids extracted to
`out/demo_assemblies/`, and the seventh input — `116_2 duplicate.fna` —
canonicalised to sample `116_2_duplicate`, space and all.

The pair it exists to demonstrate comes out right in all four analyses:

| analysis | the pair | verdict |
| --- | --- | --- |
| skani | **100.00%** ANI, and identical rows against all five others (93.26 / 95.13 / 92.13 / 93.95 / 94.34) | correct |
| mashtree | **0.00000** branch length | correct |
| treecluster | both in cluster 1 | correct |
| seqkit | `contigs.tsv` md5 `e2ec2407…` for both | correct |

The set is not only a smoke test: `Dallas_55` and `ISMMS_VRE_1` come out at
**99.38%** ANI and share a TreeCluster cluster, while `EF_VRE` sits at 92.13%
against `116_2` — so the ANI matrix and the tree have real structure to read,
which is what makes it worth putting in front of a first-time user.

### What was checked before tagging v3.1.0
Run 2026-09-04 on the laptop (macOS 26.2, Apple silicon), against `0555836` —
the commit the tag names. A macOS check has a hard ceiling and it is worth
stating first: **no real run is possible here and never will be**, because
`Tool.conda` is the whole environment's package list, so even `--until skani`
renders the thirteen-tool `main.yaml`, which does not solve on `osx-arm64`.
Tool execution is thylakoid's job. What is reachable is everything up to the
first job, plus the package.

| check | result |
| --- | --- |
| unit suite, python 3.13.12 | **210 passed, 2 skipped**, 1.46 s. The two skips are the Snakemake-backed runner tests; `snakemake` is not in this venv, and CI runs them |
| the same suite, python **3.14.3** | identical, 1.55 s — worth running because the published package resolved to python 3.14.7 on this machine, so 3.14 is a version users already get |
| `docs/generate.py --check` | *2 generated pages up to date* — the check `42e2d0d` added, which is what v3.0.0's tag was red on |
| `mkdocs build --strict` | clean |
| report render, real file not fixture | `report.html`, **14,852 bytes**, guidance and citations sections present |
| wheel | **582,959 B**, and `comparem2/demo/plasmids.zip` (460,821 B) is the **only** non-`.py` file in it — the `package-data` entry holds |
| the wheel installed `--no-deps` into a clean venv | both entry points work; `demo.extract()` writes **7 files** from `site-packages`, and the duplicate is byte-identical (md5 `f8805711…` for both) |

**`cm2 --demo --dry-run` plans the same 11 steps thylakoid executed**: 7 ×
seqkit, mashtree, skani, treecluster, `all`. Run from `src` through the
interpreter of the published 3.0.0 pixi-global install (python 3.14.7,
snakemake 9.26.1, conda 26.7.1), which is also the only conda on this laptop —
`command -v conda` is empty, so the run is only possible with that
environment's `bin` prepended, and **the preflight fired correctly without it**
(`not on PATH: conda`, exit 1, before any Snakemake call).

The CLI's own edges, all exit 1 with the intended message: `--demo` with
assemblies (*"--demo takes no assemblies"*, and **no output directory created**
— the check runs before extraction), and no inputs at all (*"pass one or more
FASTA files, --demo to run the bundled ones, or --setup"*). `--demo --until
skani` overrides the fixed list, 2 jobs.

**The quick start's quoted output is verbatim**, not illustrative: two
assemblies with all fourteen tools and an absent `-d` prints `to download:
checkm2, gtdb, bakta-light, amrfinder (62.5 GB + 2 of unknown size)`.

### And the tag itself was run on thylakoid
The section above originally ended by saying the tagged tree's tools were
unexecuted, on the grounds that `0555836` differs from the demo-verified
`7c98aa9` by **two prose strings** — one `--set` help line and one sentence in
`guidance.py`. Carl asked why that was left as an argument rather than a run.
It is now a run.

22:06:57–22:07:02 on 2026-09-04, from `/evo/postdoc/CompareM2` **checked out
detached at `v3.1.0`** (`446fcf2`, `__version__` read back as `3.1.0` in the
working tree), `pixi run cm2 --demo --output results_demo_v310 --cores 8`
against the existing `/evo/postdoc/cm2-envs-two`: **11 of 11 steps, 4.24 s**
wall, report **39,778 bytes**. No environment was rebuilt, which is the other
thing it shows — bumping `pixi.toml`'s version does not invalidate the prefix.

| analysis | the pair | and the rest |
| --- | --- | --- |
| seqkit | `contigs.tsv` md5 **`e2ec2407…`** for both — the same md5 the `7c98aa9` run recorded | |
| skani | **100.00%** ANI | `Dallas_55`↔`ISMMS_VRE_1` **99.38%**, `EF_VRE`↔`116_2` **92.13%** — both unchanged |
| mashtree | both at **0.00000** | `((EF_VRE,(116_2_duplicate,116_2)),((ISMMS_VRE_1,Dallas_55),E8202),VB3240)` |
| treecluster | both **cluster 1** | `Dallas_55` and `ISMMS_VRE_1` together in **2**; `VB3240`, `EF_VRE`, `E8202` singletons at `-1` |

The report is 62 bytes larger than the 39,716 of the `7c98aa9` run, and **that
is not verified down to the byte**: the output directory name appears 4 times
in the page and this one is 14 characters longer, and the embedded invocation
differs by `--cores 8`, which accounts for ~65 — but the earlier run's
directory has since been deleted, so the two pages cannot be diffed. What is
checked is the tool output rather than the wrapper: identical seqkit md5 and
identical skani, mashtree and treecluster values.

### What was checked before tagging v3.2.0
Run 2026-09-07 on the laptop against `8c68d1e`, plus the GenomeDK runs recorded
at the top of this file. The same macOS ceiling applies as for v3.1.0 — no tool
can run here — so the laptop covers everything up to the first job.

| check | result |
| --- | --- |
| unit suite | **251 passed**, 5.3 s |
| the same suite on Linux, 3.11 / 3.12 / 3.13 | **green at `8c68d1e`**, and it was *red* at `52d3a74` — the process walk counted a zombie. That is what the tag would have shipped without today's fix |
| `docs/generate.py --check` | *2 generated pages up to date* |
| `mkdocs build --strict` | clean |
| wheel | **601,283 B**, built from `HEAD` |
| the wheel installed into a clean venv, with the recipe's own dependencies | the four commands bioconda's `test:` section runs — `import comparem2`, `comparem2 --version`, `comparem2 --help`, `cm2 --help` — all pass |
| the recipe's `run:` list against `pyproject.toml` | unchanged since 3.0.0, so autobump's version-and-checksum bump is the whole change and no hand-written PR is needed |

**And the tree that will be tagged was run on GenomeDK**, through the queue,
because the morning's run was from the tree rsynced at 11:18 CEST and `src/`
moved 1,014 insertions after it — `cli.py`, `snakefile.py`, `tools.py`,
`runner.py`, `report.py`, all of `tui.py` and the new `cancel.py`. Two of those
decide what a run *is*, so this was not ceremony.

18:49:00–18:51:31 CEST on 2026-09-07, `8bb961c` rsynced to
`<project>/comparem2/repo` (`__version__` read back as
**3.2.0** there), `comparem2 --demo --profile <slurm>` with the frontend on the
login node and `COMPAREM2_CONDA_PREFIX` pointed at the six environments built
that morning:

| | |
| --- | --- |
| steps | **11 of 11**, exit 0. Snakemake 18:49:17 → 18:50:50, **93 s** |
| SLURM jobs | **10**, all `COMPLETED` `0:0` on `cn-1041`, 14–18 s each |
| job name | one UUID for all ten, `7063cf30-d7ee-46c4-…` — the handle `cancel.stop_slurm()` would `scancel` by, now seen on a real queue even though no cancel has been run |
| environments rebuilt | **none.** Zero `Creating conda environment` lines: the release does not invalidate the six, because `catalogue.py` is untouched and `snakefile.py`'s only change since is a Python comment |
| report | **39,882 bytes** — against 39,854 for the morning's run and 39,778 at `v3.1.0`, on output directory names of different lengths |

The standing cross-check, all four tools agreeing with what earlier runs
recorded: seqkit md5 **`e2ec2407…`** for both members of the duplicate pair —
the same md5 as the `7c98aa9` run — skani **100.00%** ANI for the pair and
**92.13%** for `EF_VRE`↔`116_2`, mashtree **0.00000** with the recorded
topology unchanged, and TreeCluster putting the pair in cluster 1,
`Dallas_55`/`ISMMS_VRE_1` in 2, the other three at `-1`.

### 3.2.1 replaced it the same evening, and was run the same way
A review of the release diff found four user-facing messages that were false —
`stop_local()` reporting an unreadable process table as an empty one, its two
scans counted so that "Stopped 0 job processes (2 needed SIGKILL)" was
reachable, "Nothing to do" printed above "1 of 3 failed", and an unquoted
`--unlock` path — none of which touch what a run computes. They went out as
3.2.1 rather than waiting, because bioconda holds the bump PR until 20:15:57Z
and a tag before then rides the same PR. **3.2.0 is therefore a tag that exists
and was never published**, the same shape as 3.1.0.

Re-run on GenomeDK from the bumped tree, 19:41:36–19:44:05 CEST, `--version`
read back as **3.2.1** on the cluster: **11 of 11 steps**, exit 0, **10** SLURM
jobs all `COMPLETED` on `cn-1110`/`cn-1096`/`cn-1046`, no environment rebuilt.
Byte-for-byte the same result as the 3.2.0 run above — report **39,882 bytes**,
seqkit md5 `e2ec2407…` for both duplicates, the identical mashtree string,
100.00% ANI — which is what the fixes being message-only predicts.

253 unit tests, and CI green on Linux 3.11/3.12/3.13 at `d18bb31`, the commit
carrying the code this tag ships.

## Known broken or unfinished

- **The TUI can show a failed step as done**, when Snakemake still has other
  work to start: the row reads `done` and the count of failures is missing. The
  exit code is right. Reproduced 2027-01-01 with real Snakemake, not fixed:
  [#168](https://github.com/cmkobel/CompareM2/issues/168).
- **One genome on its own always exits 1**, because Mashtree and Panaroo need
  two (*Small sets and one bad genome*). Documented, and nothing refuses or
  skips them.
- **GTDB-Tk fails on any set with a novel bacterium**, on a machine with less
  than about 304 GB, in 3.6.1 and earlier with GTDB-Tk 2.9 installed. **Fixed
  2026-12-28, unreleased** (*GTDB-Tk places genomes*). Until then,
  `--set gtdbtk--gplace_max_memory=16G` does the same.
- ~~**3.5.2 as installed since 2026-12-07 cannot run TreeCluster**~~: `basic`
  solved to Python 1.6 (*The 3.6.0 release check*). **Fixed for new installs
  since 2026-12-22T08:45Z**, when bioconda published 3.6.1, straight after
  3.5.2.
- ~~**Moving CompareM2 re-runs CarveMe, GTDB-Tk and Panaroo**~~ in an existing
  output directory, and biosynthesis, snp-dists and FastTree after them.
  Their commands named absolute paths into the installed package and the
  Python running it. Found in the 3.6.0 release check. **Fixed 2026-12-28,
  unreleased.** The first upgrade to it re-runs those tools once more.
- ~~**Bakta's database download has no retry for NCBI**~~: `bakta_db` refreshes
  AMRFinderPlus from NCBI after its own download, and that failed once in
  the 3.6.0 release check and worked on the re-run. **All four downloads are
  tried twice more since 2026-12-28, unreleased.** Tested with real Snakemake
  over a fetch made to fail once, and never over a real NCBI failure.
- ~~**CarveMe does not build from a fresh solve**~~ **Fixed 2026-09-24, and
  shipping in 3.5.1, since 3.5.0 was never published. Still broken in the
  published 3.4.0 until then.** Reconfirmed on a fresh `--setup` of 3.4.0 on
  2026-10-08, and again on 2026-10-12, when carveme failed 4 of 4. PR #70113
  has carried 3.5.1 since 10:34Z on 2026-10-12, with all three required checks
  green at 10:49Z, and may merge from 19:46Z: read its `merged_at` before
  saying it did. Found the same day, in master and in 3.4.0. `scip 10.1.0` resolves against a `pyscipopt`
  that links 10.0, so there is no solver. The fix, `scip>=10.0.3,<10.1` in
  `CARVEME_ENV`, is now in `catalogue.py`. Existing environments
  built before the drift are unaffected. See *The 3.5.0 release check* and
  [notes/BUGFIX_PLAN_2026-09-24.md](notes/BUGFIX_PLAN_2026-09-24.md).
- ~~**A space in `--output` breaks every rule**~~, in every release from 3.0.0
  to 3.4.0. **Fixed 2026-09-24, in two halves, and the first half is
  reverted in 3.5.1.** `{log:q}`, with the `mkdir` deleted, made the
  Snakefile correct. The rerun then showed that GTDB-Tk, CheckM2 and Panaroo
  cannot take a spaced path themselves, so the CLI now refuses any `--output`
  or `--databases` a shell could not take unquoted. That refusal is the fix.
  3.5.1 put the two log lines back as 3.4.0 wrote them, because changing them
  re-runs every job of an upgraded output directory. See DECISIONS.md,
  2026-09-24 and 2026-10-12.
- ~~**snp-dists and fasttree read Panaroo's *unfiltered* core alignment**~~
  **Switched to `core_gene_alignment_filtered.aln` on 2026-09-24**; see
  DECISIONS.md. What follows is the finding that prompted it. Nothing had
  recorded the old input as a choice. `catalogue.py` hands both
  `core_gene_alignment.aln`; `-a core` also writes
  `core_gene_alignment_filtered.aln`, which Panaroo's own documentation calls
  the one "recommended for building core genome phylogenies". Re-run on the
  filtered file over the seven *S. aureus* genomes of 2026-09-02: **branch
  lengths down 26–71%, pairwise SNP counts down 20–60%, topology unchanged.**
  Neither number is wrong — they measure different alignments — but the
  pipeline should say which it means, or switch. From
  [notes/E2E_FINDINGS_2026-09-02.md](notes/E2E_FINDINGS_2026-09-02.md), finding 3, still
  true on 2026-09-06.
- ~~**AMRFinder's database still lives in the conda prefix**~~ **Moved under
  `--databases` 2026-11-07**, fetched by `amrfinder_update -d` — not by
  `amrfinder -u`, which is the binary that refuses `-d`. The old bullet called
  this a cost: 241 MB inside the environment, refetched whenever it was rebuilt,
  and by every fresh output directory, since the stamp lived with the run.
  **Executed on thylakoid**, from the working tree in
  `/evo/postdoc/cm2-amrdb-test` with the main checkout's pixi environment and
  `/evo/postdoc/cm2-envs-two`, AMRFinder 4.2.7:
  - by hand: `amrfinder_update -d` exit 0 in 24 s, database 2026-10-29.1,
    245 MB on disk. `amrfinder -d <dir>/latest` over 116_2's Bakta proteins gave
    output **byte-identical** to the in-prefix database's, which was 2026-08-07.1.
  - through the pipeline: `--until amrfinder` over 116_2 and its spaced
    duplicate into an empty `--databases` with only `bakta` linked in, exit 0 in
    110 s. `dbroot/amrfinder/` holds `2026-10-29.1/`, `latest` and `.fetched`;
    the two `amrfinder.tsv` are identical to each other and to the hand run;
    AMRFinder's log names the prefix as its software directory and
    `dbroot/amrfinder/2026-10-29.1` as its database. A second run: "Nothing to
    be done".

  **Not run:** the upgrade of an existing output directory, which by
  construction re-runs the fetch and AMRFinder (DECISIONS.md, 2026-11-07).
- ~~**`--tui` has not been run against a failing workflow interactively.**~~
  **Run 2026-10-12**, on thylakoid in tmux: a failing seqkit shows "1 of 2
  failed: seqkit", and the exit status, 0 until then, is now 1.
- ~~**The four `download_*` rules are invisible to the TUI.**~~ **Fixed
  2026-09-07**, after 3.2.1 — see *The download rules have rows* below.
- ~~**`runner._profile_argv` deploys conda only when a prefix is set.**~~
  **Fixed 2026-09-24:** `deploy` is its own argument, and a test covers the
  no-prefix case. With
  `deploy=True` and `conda_prefix=None` the profile branch omits
  `--software-deployment-method conda` entirely, where the API branch enables
  it unconditionally and lets Snakemake choose the prefix. Not reachable from
  the CLI — `cli.main` always resolves `default_conda_prefix()`, so no user
  path passes None — but the two branches disagree, and the docstring's "conda
  deployment is on by default and nothing in the pipeline turns it off" is
  true of only one of them.
- ~~**The end of a run walks the output tree three times**~~ **Once, since
  2026-11-07**, and in the worker: `tools.completions()` is computed after the
  event stream ends and handed to `settle`, `any_outputs_exist` and
  `render_report`. A unit test counts the walk's calls by thread. **Not
  measured** on the case that prompted it — a few hundred genomes on a network
  filesystem — so the freeze it described is removed by construction, not
  observed gone.
- ~~**The panaroo section drops its overlap table without saying so.**~~
  **Says so since 2026-11-07.** Above `_OVERLAP_VOCABULARY_MAXIMUM` (12
  genomes, `report.py`) the *Shared gene content* heading still appears, with
  one sentence saying why the table is not shown and pointing at the partition
  table and `gene_presence_absence.Rtab`. Prompted by the reporter on #156, at 139
  *E. coli*, 2026-10-27. A test renders 12 and 13 genomes. Unit-tested only; no
  report over more than 12 genomes has been rendered with it.
- **`/evo/postdoc/cm2v3`** is the old rsync scratch directory, now redundant,
  holding an 8.5 GB pixi environment that can be deleted.
- **The bioconda package exists** — 3.0.0, published 2026-09-04, so this bullet
  is no longer a gap; it is kept for the one thing still true of it. **A
  hand-built container image is not planned** — decided 2026-09-02, see
  [DECISIONS.md](DECISIONS.md). Bioconda builds a BioContainer of the pipeline
  automatically, with no analysis tools in it.
- ~~**What is in the channel cannot deploy its tools.**~~ **Fixed at
  2026-09-07T20:17:22Z**, when [PR #68842](https://github.com/bioconda/bioconda-recipes/pull/68842)
  merged and **3.2.1 became the published version**. Until that moment the
  channel held only 3.0.0, which renders the two-environment `main` — a spec
  that stopped solving upstream on 2026-09-07 (6 min 46 s to fail on thylakoid,
  4 min 07 s on GenomeDK), so such an install worked up to the first job and
  then died at environment creation. **3.2.1 is the first published version
  whose environments solve.** 3.1.0 and 3.2.0 remain tags that were never
  published, the bot having overwritten each with the next on the same PR.

  **3.2.2 missed this window and is unpublished.** It was tagged 19:29:52Z, but
  the autobump bot runs roughly hourly at :15–:20 past and mergify merged 3.2.1
  at 20:17:22Z before the bot took the newer tag. So 3.2.2 gets a *fresh* PR
  and a fresh three-day clock — expected to land around 2026-09-10. Nothing is
  lost: 3.2.1 carries everything except the TUI's download rows, and the
  behaviour that matters most for a new user — the interface no longer arming
  all fourteen tools, `76bdb35` — is in 3.2.1 already.
- **The old per-tool conda prefix `/evo/postdoc/cm2-conda-envs` is orphaned.**
  8.6 GB, 8 single-tool environments, addressed by env-file content that no
  longer renders — the two-environment change gives every rule a different hash.
  Deletable. `/evo/postdoc/cm2-envs-two` (7.7 GB) is the live one.
- **The `/evo/postdoc/cm2-databases` copy is still there**, 101 GB, now
  redundant: the live root is `/midifiler/carl/cm2_db_v3`, verified
  byte-identical and exercised by a real checkm2 run and by a run with no path
  flags at all. Deleting it frees 101 GB on the smaller volume, which was the
  point of the move — **not done here because it is 101 GB and GTDB alone is a
  1.7 h refetch**, so it is Carl's call.
- **The thylakoid checkout is current**, fixed on 2026-09-03 before the
  amrfinder run, because that run needed master's `catalogue.py` and the main
  checkout is the only one with a `.pixi`. Carl chose the reversible route over
  the discard the earlier version of this bullet proposed:
  `git stash push -m "pre-v3 rsync snapshot 2026-09-03" -- src tests`, the three
  untracked source files moved to `.rsync-snapshot-backup/`, then
  `git merge --ff-only origin/master`. Now at `12bf984` with only run outputs
  and that backup directory untracked, and the snapshot recoverable with
  `git stash pop`.

  Re-checked against `e792d5a` after the fact, because the earlier version of
  this bullet undersold one file. The tracked nine hold **zero non-blank lines
  master does not have** (`git diff stash@{0} e792d5a -- src tests` is 1,397
  insertions against 19 deletions, and all 19 are blank) — fully redundant. Of
  the three untracked, `steps.py` and `pyproject.toml` are byte-identical to
  master. `carve_scip.py` is **not**, and the claim that it "differs in one
  docstring table header" was wrong: its whole docstring is an earlier
  measurement round — dual bound 934.37 against a feasible 943.4997, and
  `usesymmetry=0` at 907.8 s — where master carries the fuller one, 935.7 at
  300 s against 947.5, the four-configuration comparison, and 253 of 1069
  annotated reactions. Master's is the superset in substance and the more
  careful claim; the backup's prose says the optimum "was presolved away", which
  master retracts as not answerable on this problem. The only precision lost is
  `907.8 s`, which master rounds to the 900 s limit. **Dropping the stash and
  `.rsync-snapshot-backup/` is safe.**
- **`/evo/postdoc/cm2-biosynth-check`** is the clone the biosynthesis
  verification ran from, with `results_biosynth/` inside it. It has no `.pixi`
  of its own — it borrows the main checkout's environment through PATH — and the
  main checkout is now current, so it is **cheap to delete**. It is also one
  commit behind (`e5b181a`), which is why the amrfinder run did not use it.
  Its `results_biosynth/` is still the baseline the 2026-09-03 two-environment
  run's biosynthesis output was compared against, so delete the clone and keep
  nothing else in mind.
- **iML1515's "~0.88 h⁻¹ with oxygen unconstrained" in the report has never
  been measured or sourced** (`guidance.py`, biosynthesis's growth caveat).
  The 0.53 next to it is this file's 2026-09-10 measurement. Not run yet: solve
  iML1515 on M9 with `EX_o2_e` unconstrained on thylakoid, then reword. See
  [notes/PAPERS_PLAN_2026-11-11.md](notes/PAPERS_PLAN_2026-11-11.md), which
  also holds the `papers/README.md` fixes and a fetch script.

## Deliberately left alone

- **The 69 MB of test zips in git.** Real input data, in HEAD, referenced by
  `tests/README.md`. If they ever have to go it is a git-lfs or
  external-hosting decision, not a cleanup one.
- **v2 itself.** Not preserved on a branch, deliberately — a decision taken on
  2026-09-02 when v3 was merged to `master`. `origin/v2` is a 2019-era branch,
  2,008 commits behind the pre-merge `master`, and is *not* what the paper
  describes; the paper-era state is the pre-merge `master` tip, in history and
  on the `ai-1` branch. It is also **tagged**: `origin` carries 39 tags up to
  `v2.16.2` (`ad352f2`), which is what bioconda's published recipe builds from.
  An earlier version of this line said the `v2.*` tags stopped at `v2.9.1` —
  that was this checkout's stale tag list, not the remote's; `git fetch --tags`
  brings the rest. Read the docs at
  [readthedocs `/en/stable/`](https://comparem2.readthedocs.io/en/stable/)
  rather than trying to reconstruct a v2 checkout.
- **The 35.4 MB of PDFs in history.** See
  [DECISIONS.md](DECISIONS.md#lives-on-branch-v3-in-cmkobelcomparem2) — purging
  them would mean rewriting `master`.

### A pixi-installed CompareM2 finds its own conda
Checked 2026-09-04 on macOS, against published 3.0.0 — and worth checking
rather than assuming, because `carve_scip.py`'s neighbouring note records a run
dying at DAG construction with `Error running conda info` when conda was
reachable only through a pixi global.

**There was no conda on `PATH` at all on the test machine** (`command -v conda`
empty), which is what makes the result mean anything. Both pixi routes then ran
`comparem2 <two plasmids> --dry-run --until seqkit` to completion, 3 jobs
planned:

| route | how conda is found |
| --- | --- |
| `pixi add comparem2` in a workspace | `.pixi/envs/default/bin/conda`, on `PATH` inside `pixi run` |
| `pixi global install … comparem2` | `~/.pixi/envs/comparem2/bin/conda`; the trampoline at `~/.pixi/bin/comparem2` sets `path_diff` to that env's `bin`, so the process sees it |

The global install exposes only `comparem2` and `cm2` — **not** `conda` — so the
`path_diff` mechanism is the whole reason it works. If pixi ever stopped setting
it, a global install would break in exactly the documented way.

`pixi global install` needs `--channel conda-forge --channel bioconda`
explicitly unless the channels are already configured; without them it fails
with "No candidates were found for comparem2 *".

### The eight-genome biosynthesis review set, executed 2026-09-11
Built to exercise the section across the panel's whole range rather than to
compare a clade. Six models were already on thylakoid; `Eco_K12_MG1655` and
`Mge_G37` were carved for it through `carve_scip.py` from the proteomes CarveMe
bundles — 7.4 s solver to a certified optimum, and 275.6 s to a 6.9e-5 gap.
Report at `~ghrunner/cm2-report-run/report.html`, 52,099 bytes, two sections.

| genome | reactions | de novo | upstream | no route | absent | M9 | LB | complete |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `Efm_116_2` | 1,743 | 11 | 6 | 11 | 2 | 0.0000 | 0.0000 | 18.1086 |
| `Efm_116_2_dup` | 1,743 | 11 | 6 | 11 | 2 | 0.0000 | 0.0000 | 18.1086 |
| `Efm_E8202` | 1,813 | 10 | 9 | 9 | 2 | 0.0000 | 0.0000 | 17.7031 |
| `Efm_SRR24` | 1,743 | 10 | 7 | 11 | 2 | 0.0000 | 0.0000 | 19.7474 |
| `Sau_COL` | 1,632 | 26 | 0 | 3 | 1 | 0.0000 | 0.0000 | 21.0601 |
| `Sau_N315` | 1,246 | 26 | 0 | 3 | 1 | 0.0000 | 0.0000 | 9.9381 |
| `Eco_K12_MG1655` | 2,880 | **29** | 0 | **0** | 1 | **0.7033** | **5.2002** | 51.2313 |
| `Mge_G37` | 872 | **0** | 3 | 24 | 3 | 0.0000 | 0.0000 | 1.6456 |

**The duplicate pair is identical** in both tables, ignoring the sample-name
column — the standing cross-check, now across five panel columns instead of
four.

**Rescuer sets**: `gly met__L ser__L thr__L` for all four *E. faecium*,
`ile__L val__L` for *M. genitalium*, empty for both *S. aureus* and for
*E. coli* because nothing is blocked upstream there. **Biomass precursors**:
all four *E. faecium* reach 52/53 on LB and fail on `mql8`, both *S. aureus*
52/53 on `asn__L`, `Mge_G37` 35/53.

**`Mge_G37` cannot reach nitrogen from M9**, so its 0 of 30 describes the
reconstruction rather than the organism — the same defect class as the four
pneumococci of 09-08, and the first time `_starved_note` has fired on a model
outside the run that prompted it. Everything else on that row should be read
with it.

`Eco_K12_MG1655` is the only model here that grows on a defined medium, and
the only one with no `no route` at all.

### The docs showcase report was re-rendered, 2026-09-15
Not patched. The 2026-09-08 run is still at
`<project>/comparem2/results_showcase` on GenomeDK and
was **not re-run** — `render_report` was called over its existing outputs with
3.4.0, title and command passed explicitly so the provenance header still names
the command that produced the numbers. The header's version and timestamp move,
which is correct: the rendering is new, the run is not.

The checked-in copy had drifted four content changes across three weeks — no
rescuers sentence, no precursor columns, no `adocbl` ceiling note, and the
superseded "absent from every Gram-positive draft" guidance, plus biotin,
ubiquinone-8 and a 32-compound panel. A surgical patch like 2026-09-09's would
have put new text beside stale text, which is why that approach was dropped here.

**158,052 → 159,906 bytes.** Every *de novo* count is unchanged — 17, 0, 18, 0,
18, 0, 0, 18 — so the D39/R6 18-against-0 result the page is built on is intact;
only the denominator and the *no route* column moved, which is what
`docs/07 an example report.md` predicted when the panel went to 30.

Rendering it found a real defect. The summary table tallied **whatever rows the
TSV had** while the sentence above it and the grid below it used `PANEL`, so the
re-render put "30 building blocks per genome" over a table whose rows summed to
32. Only visible when a run's tables outlive the panel that wrote them — which
is precisely what `--report-only` is for. Fixed to tally over `PANEL`, one test,
292 total.
