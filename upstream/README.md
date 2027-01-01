# Upstream reports

Drafts of things this project found in software it depends on, kept here so they
do not evaporate with the session that wrote them. Each file says what it is,
where it goes, and what it still needs. **Eight have been sent** — the status
column is the record of which.

| draft | destination | status |
| ----- | ----------- | ------ |
| [carveme-205-comment.md](carveme-205-comment.md) | comment on [cdanielmachado/carveme#205](https://github.com/cdanielmachado/carveme/issues/205) | unsent |
| [scip-question.md](scip-question.md) | issue or discussion on [scipopt/scip](https://github.com/scipopt/scip) | unsent |
| [panaroo-intbitset-note.md](panaroo-intbitset-note.md) | issue or discussion on [gtonkinhill/panaroo](https://github.com/gtonkinhill/panaroo) | unsent, and incomplete on purpose — see its last section |
| [intbitset-feedstock-pr.md](intbitset-feedstock-pr.md) | PR against [conda-forge/intbitset-feedstock](https://github.com/conda-forge/intbitset-feedstock) | **sent 2026-09-04, merged 2026-09-25** — [PR #21](https://github.com/conda-forge/intbitset-feedstock/pull/21) |
| [bioconda-panaroo-pr.md](bioconda-panaroo-pr.md) | PR against [bioconda/bioconda-recipes](https://github.com/bioconda/bioconda-recipes) `recipes/panaroo` | **sent 2026-10-05, merged 2026-10-19** — [PR #69901](https://github.com/bioconda/bioconda-recipes/pull/69901); author approved by email 2026-10-04 |
| [panaroo-cdhit-aS.md](panaroo-cdhit-aS.md) | PR against [gtonkinhill/panaroo](https://github.com/gtonkinhill/panaroo) `panaroo/cdhit.py` | **sent 2026-10-20, merged 2026-10-22, released in v1.8.1 2026-10-26** — [PR #382](https://github.com/gtonkinhill/panaroo/pull/382). Three-character fix; without it arm64 skips gene-family collapsing (4,060 vs 3,780 clusters) |
| [prokka-arm-table2asn.md](prokka-arm-table2asn.md) | two PRs against [bioconda/bioconda-recipes](https://github.com/bioconda/bioconda-recipes): `recipes/table2asn`, then `recipes/tbl2asn-forever` (route A) or `recipes/prokka` | not drafted — measurements only. Route A (`tbl2asn-forever` arm build over `table2asn`) would make the panaroo PR unnecessary |
| [intbitset-linux-aarch64.md](intbitset-linux-aarch64.md) | PR against [conda-forge/intbitset-feedstock](https://github.com/conda-forge/intbitset-feedstock) | **sent 2026-10-05, merged 2026-10-25** — [PR #25](https://github.com/conda-forge/intbitset-feedstock/pull/25); all four configs built locally first. It alone puts panaroo on linux-aarch64 |
| [gtdbtk-parallel-spawn-pr.md](gtdbtk-parallel-spawn-pr.md) | PR against [Ecogenomics/GTDBTk](https://github.com/Ecogenomics/GTDBTk) `gtdbtk/biolib_lite/parallel.py` | **sent 2026-10-27, merged 2026-11-09**, in the next release after 2.8.0. [PR #723](https://github.com/Ecogenomics/GTDBTk/pull/723), to `staging`, from [cmkobel/GTDBTk:parallel-spawn](https://github.com/cmkobel/GTDBTk/tree/parallel-spawn), with a unit test — fixes GTDB-Tk on macOS and on Python 3.14 |
| [pplacer-recipe-version-pr.md](pplacer-recipe-version-pr.md) | PR against [bioconda/bioconda-recipes](https://github.com/bioconda/bioconda-recipes) `recipes/pplacer` | **sent 2026-11-09, merged 2026-11-10** — [PR #71400](https://github.com/bioconda/bioconda-recipes/pull/71400). One `export`; bioconda's Linux pplacer now reports `v1.1.alpha23`. The reviewer asked for an upstream fix: [matsen/pplacer#399](https://github.com/matsen/pplacer/issues/399), opened 2026-11-10, text recorded in the same file |
| [gtdbtk-pplacer-pin-pr.md](gtdbtk-pplacer-pin-pr.md) | PR against [bioconda/bioconda-recipes](https://github.com/bioconda/bioconda-recipes) `recipes/gtdbtk` | **sent 2026-11-09, declined 2026-11-11** — [PR #71426](https://github.com/bioconda/bioconda-recipes/pull/71426), before #71400 merged (the two are independent; the body says so). Evidence: [gist](https://gist.github.com/cmkobel/527f5b02932f5eac7d6604fb52515f8d). pchaumeil keeps alpha19 for 2.8.0: GTDB-Tk replaces pplacer with gPlace in the next weeks ([GTDBTk#728](https://github.com/Ecogenomics/GTDBTk/issues/728)), dropping the dependency. Still open; not yet closed by us |
| [pplacer-final-pass-issue.md](pplacer-final-pass-issue.md) | issue on [matsen/pplacer](https://github.com/matsen/pplacer) | **not sending**, decided 2026-11-10: never observed, alpha19 shares the gap, and it is pplacer's to find. Kept as a record |
| [bakta-linux-aarch64.md](bakta-linux-aarch64.md) | PR against [bioconda/bioconda-recipes](https://github.com/bioconda/bioconda-recipes) `recipes/bioconda-repodata-patches`: `pyhmmer <0.12` on bakta 1.8.2–1.11.4 | **sent 2026-12-18, merged 2026-12-25** — [PR #73671](https://github.com/bioconda/bioconda-recipes/pull/73671), tested against the live `noarch` repodata first. linux-aarch64 resolves bakta 1.11.4 with pyhmmer 0.12, which crashes; with pyhmmer 0.11 it matches thylakoid's 1.12.1 exactly. The real fix, blast 2.17 for linux-aarch64, is blocked on bioconda's CI ([#58217](https://github.com/bioconda/bioconda-recipes/issues/58217)) |
| [checkm2-spawn-recipe-pr.md](checkm2-spawn-recipe-pr.md) | PR against [bioconda/bioconda-recipes](https://github.com/bioconda/bioconda-recipes) `recipes/checkm2`: carry [chklovski/CheckM2#164](https://github.com/chklovski/CheckM2/pull/164) as a patch | unsent, drafted 2026-11-11 — sending it is part of the CheckM2 pause in DECISIONS.md. Built with conda-build on linux-aarch64: its `run_test.py` passes with the patch and fails without it. Reports byte-identical under `spawn`, `forkserver` and `fork`. A comment for #164 goes first; cc wwood, a CheckM2 author and bioconda member. Not yet built on macOS |

The first two findings are in [../STATUS.md](../STATUS.md) (*CarveMe was nine
minutes for the wrong reason*), [../DECISIONS.md](../DECISIONS.md) and
`../src/comparem2/carve_scip.py`.

## Six scripts, not drafts

`carve_longsolve.py`, `probe_akg.py` and `find_entry.py` are the instruments
behind the strongest evidence the CarveMe and SCIP drafts have, and neither
draft has been rewritten to use them yet. `panel_calibration.py` and
`universe_ceiling.py` came out of the 2026-09-10 review of `biosynthesis.py`
and are the two checks that should be re-run when CarveMe moves.
`lifestyle_calibration.py` is the newest and the only one that has not been run
at all. All six run under the tool environment's own python and import nothing
from `comparem2`, like `carve_scip.py` and `biosynthesis.py`.

**`lifestyle_ceiling.py` is the seventh, added 2026-09-15, and it is the one
that produced a result.** It asks whether a lifestyle is out of reach for every
possible draft, and the answer is that autotrophy, lithotrophy and
methanogenesis are: `CODH_ACS`, `MCR`, `HDR`, `RNF`, `PSI` and `PSII` are in
`bigg_universe` and in **none of the five universes `carve` can load**. That is
a database limit and no scoring rescues it, which was the stopping condition
[lifestyle.md](lifestyle.md) set for itself. It also found that **the carving
universe is 5,532 reactions, not 25,348** — the larger number is
`bigg_universe.xml.gz`, an input to CarveMe's build that `carve` never loads —
and that `universe_ceiling.py` had been asking that wrong file. 15.8 s to run.

**`panel_calibration.py`** carves the proteomes CarveMe bundles at
`carveme/data/benchmark/fasta/` and scores them, so the panel's calibration is
re-measurable rather than a paragraph: **29 of 30 de novo** for the curated
`iML1515` and for drafts of *E. coli*, *B. subtilis*, *P. aeruginosa*,
*S. oneidensis* and *R. solanacearum* alike, adenosylcobalamin the only miss in
any of them. *M. genitalium* G37 is the negative control at 0 of 30. Needs the
environment activated, not just its interpreter — `carve` shells out to DIAMOND.

**`lifestyle_calibration.py`** has a companion, [lifestyle.md](lifestyle.md) —
the development notes for the idea it measures: the claim against DRAM, what is
verified and what is inference, the two positions reversed on 2026-09-15, the
three experiments in the order that kills the idea fastest, and the gates a
column has to pass to reach the report. Read that first; this paragraph is the
summary.

It asks whether a carved model still knows how its
organism makes a living — the measurement that decides whether a carbon-and-
energy lifestyle table can be built on CarveMe drafts at all. Fourteen models:
seven curated BiGG reconstructions spanning six lifestyles, and drafts of the
same seven organisms. Fifteen lifestyles, two probes each, both read as the
difference between a medium and the same medium with the substrate removed —
which is at once the guard against free-energy cycles, the reason a
carbon-bearing acceptor like DMSO cannot be miscredited, and what makes
autotrophy askable. A MEMOTE ATP-from-nothing gate runs first and voids the
energy half of any model that fails it.

**Written 2026-09-11, arms one to three implemented 2026-09-15, still not run** —
`reframed` and `carve` are Linux-only on this machine, so its Results section is
empty on purpose and its docstring says so. The expectation on record before
running: most lifestyle columns come out `-` for every draft, for the same
reason `btn` and `q8` left the panel — the routes are in the BiGG universe and
carving does not keep them. The nine BiGG and UniProt identifiers it fetches
were checked against the live endpoints on 2026-09-11.

Two things the 09-15 review changed, both of which would have distorted that
run. **An axis that could not be asked said no**: a model short one of the ten
precursors, or missing a piece of the ATP drain, returned `-` rather than a
"could not ask", and the free-energy gate reported `ok` when it had not run.
Sparse drafts are where that bites, and it points the same way as the prediction
— the run would have confirmed itself. And **`--benchmark`**: ten complete RefSeq
genomes, one per way of making a living, accessions resolved against the NCBI
API. They exist because `lac_so4` and `meoh_o2` had no positive anywhere in the
seven-organism set, so those columns could only ever be confirmed negative.

The benchmark set found a defect before it was run. *S. oneidensis* MR-1 has the
whole acceptor axis — the only axis expected to reach the report — and does not
catabolise glucose, which every acceptor column pairs its acceptor with. Details
in [lifestyle.md](lifestyle.md).

**`universe_ceiling.py`** asks whether a panel compound is out of reach for
*every* possible draft, since a draft is a subnetwork of the universe it was
carved from. On 2026-09-10 the answer was that nothing is: all 32 compounds on
the panel as it then stood are reachable, which is what showed `btn` and `q8`
to be carving losses rather than database limits and got them dropped. It is
also the script that exposed `Unbounded` being read as zero flux — the universe
ships every reaction at ±inf, and before the fix this returned 29 of 32 `none`.

**Corrected 2026-09-15: it had been asking `bigg_universe.xml.gz`**, which is
4.6x larger than the universe `carve` loads, so it was not measuring a ceiling.
Re-run against `universe_bacteria` the 09-10 conclusion survives — `btn` and
`q8` are reachable there too — but **`adocbl` is a real ceiling**, absent from
the carving universe entirely. That is why every prototroph misses exactly it
and lands on 29 of 30, curated and carved alike, which nothing had explained.

**`probe_akg.py` and `find_entry.py` found a second, sharper CarveMe defect than
the one `carveme-205-comment.md` currently describes: a draft model that cannot
take up the medium's nitrogen source.** Of the eight *S. mitis* group models
from the 2026-09-08 docs showcase run, **four are missing a link in the
three-step ammonium uptake chain** — three lack `EX_nh4_e` and `NH4tex`
outright, one lacks `NH4tpp` — and those four are exactly the four that report
0 of 32 biosynthesis panel compounds as producible from M9, whose only nitrogen
source is ammonium. The four with a complete chain report 17–18. All eight carry
`GLUDy`, `ASPTA` and `ALATA_L` identically, so the enzymes are not the
difference.

The reason this is a reconstruction bug and not a search accident: the worst
affected model, `Spn_R6`, is the one that reached a **certified optimum in 15.4 s
with the most reactions in the set (1,579)**. CarveMe's objective does not
require the network to be able to eat. This is a cleaner thing to report
upstream than degenerate optima, because it is a yes/no property of the output
that any user can check.

`carve_longsolve.py` is the one that rules out solver time. It re-solves one genome with SCIP's time limit raised, patching
`SCIPSolver.solve` at the same point `carve_scip.py` does. Measured with it on
2026-09-08 (the docs showcase run, *S. mitis* group): **eighteen times the
solver budget bought one reaction.** `Spn_D39` at `limits/time=10800` ran the
full 3 h, still `timelimit` at a 2.01% gap, 1,135 reactions against 1,134 at
600 s — and 444 short of the 1,579 its near-identical sibling `Spn_R6` reaches
in 15.4 s. So the sparse model is not a truncated dense one, which is the claim
`carveme-205-comment.md` currently cannot make. Full numbers in
[../STATUS.md](../STATUS.md), *the docs showcase run*.

## The two GTDB-Tk PRs are a pair, in order

[gtdbtk-parallel-spawn-pr.md](gtdbtk-parallel-spawn-pr.md) first, then
[gtdbtk-pplacer-pin-pr.md](gtdbtk-pplacer-pin-pr.md) the same day, citing it.
The pin draft asks GTDB-Tk's maintainers to move `pplacer =1.1.alpha19` to
`=1.1.alpha23`, which alone makes gtdbtk solvable on osx-arm64 and
linux-aarch64; the spawn fix is what lets it get past gene calling on a Mac,
and on its own it fixes Python 3.14 on Linux, so it is the one that asks
nothing of them. ANI-screen classification works on a Mac with the pin alone.

Both texts were checked sentence by sentence on 2026-10-12; that pass changed
seven things, the largest being that #668 — where the pin was decided — is not
the crash the rest of the evidence explains. Every number, where the raw data
lives on the laptop and on GenomeDK, and what is still not shown:
[gtdbtk-pplacer-evidence.md](gtdbtk-pplacer-evidence.md). Each draft's last
section says what to re-check before sending and what the text commits to — one
of those is a follow-up to matsen/pplacer, drafted 2026-10-24 as
[pplacer-final-pass-issue.md](pplacer-final-pass-issue.md).

GTDB-Tk 2.8.0 came out on 2026-10-13, the day after the check. Both drafts were
moved to it on 2026-10-24: the recipe diff now sits on 2.8.0 build 0, and the
three-platform solve, the Mac mock-database run and the Linux Python 3.14 run
were all repeated on 2.8.0 with the same results. The evidence note's
*Re-check on GTDB-Tk 2.8.0* has the numbers.

## The two panaroo-on-macOS PRs are a pair

`intbitset-feedstock-pr.md` and `bioconda-panaroo-pr.md` are what it takes to
make panaroo installable on Apple silicon, and **neither works alone**. Verified
together on 2026-09-03: with both applied, `panaroo>=1.5`, `snp-dists>=1.2.0`
and `fasttree>=2.2.0` solve on `osx-arm64` from conda alone. Sequence them in
either order, but do not send one and stop.

`panaroo-intbitset-note.md` is a different question — whether panaroo should
carry the dependency at all — and its answer was *probably yes, leave it*. It is
not a prerequisite for either PR.

Working material for both, including the prepared feedstock branch, the applied
patch and the local arm builds, is in `~/postdoc/cm2-macos/` — outside git,
because it holds a conda-bld tree.

Deliberately **not** filed: conda-forge's `scip` feedstock and bioconda's
`carveme` recipe. PaPILO is a legitimate part of the feedstock's build, there is
no PaPILO-free conda SCIP to pin to, and the fix belongs in CarveMe.

## The reproducer

Both drafts offer three attachments: the written-out MILP and two solutions.
They are generated files, not kept in git. To rebuild them from a protein FASTA
in an environment that has carveme:

```python
# write the MILP exactly as `carve` would build it, then stop
import pandas as pd
from carveme import config, project_dir
from carveme.reconstruction.carving import minmax_reduction
from carveme.reconstruction.diamond import load_diamond_results
from carveme.reconstruction.scoring import reaction_scoring
from reframed import load_cbmodel
from reframed.core.transformation import apply_bounds
from reframed.solvers.scip_solver import SCIPSolver

universe = load_cbmodel(project_dir + config.get('generated', 'default_universe'),
                        flavor='bigg')
universe.id = "probe"
apply_bounds(universe)
gprs = pd.read_csv(project_dir + config.get('generated', 'bigg_gprs'))
gprs = gprs[gprs.reaction.isin(list(universe.reactions))]
scores, _ = reaction_scoring(load_diamond_results("hits.tsv"), gprs)

def solve(self, *a, **k):
    self.problem.writeProblem("carveme.lp")
    raise SystemExit(0)

SCIPSolver.solve = solve
minmax_reduction(universe, dict(scores[['reaction', 'normalized_score']].values),
                 default_score=-1.0, uptake_score=0.0, soft_score=1.0)
```

`hits.tsv` is what `carve` leaves beside its input: `diamond blastp -d
<carveme>/data/generated/bigg_proteins.dmnd -q proteins.faa -o hits.tsv
--more-sensitive --top 10 --quiet`.

The two solutions come from the LP itself, no CarveMe needed:

```bash
scip -c "read carveme.lp set presolving milp maxrounds 0 set limits gap 0.001 \
         optimize write solution carveme_947.sol quit"     # the 947.4997 point
scip -c "read carveme.lp set limits gap 0.001 optimize \
         write solution carveme_943.sol quit"              # with the wheel's SCIP
```

The copies used for the numbers in these drafts were produced on thylakoid from
`tests/E._faecium/116_2.fna` on 2026-09-02 and staged, gzipped, in
`~/Downloads/carveme-scip-repro/` on the laptop — which is not a durable
location, hence the recipe above.
