# GTDB-Tk 2.9.0: a full-run comparison before the pipeline relies on it

2026-12-10. A plan, partly carried out.

**Outcome so far, 2026-12-28.** Run 2 is done on thylakoid, except 2d:
STATUS.md, *GTDB-Tk places genomes*. The rule failed without a memory limit
and works with one, and the limit is 16 GB and not the 56 suggested below
(DECISIONS.md, 2026-12-28). Its genomes are not from run 1c, which has not been
run: they are species described after R232, chosen by screening them against
R232 with skani. **Still not run: Run 1** (agreement with 2.7.2 and 2.8.0 on
234 genomes), **2d** (under SLURM) and **Run 3**, though the eight showcase
genomes have been through 2.9.0 on thylakoid (STATUS.md, 2026-12-18).

## Why now

GTDB-Tk 2.9.0 was released on 2026-12-03 and reached bioconda by 2026-12-07.
`GTDBTK_ENV` is `gtdbtk>=2.7` with no ceiling, so **every fresh install on
every platform now gets 2.9.0**. The verified version is 2.7.2 (STATUS.md,
*Tool verification*). DECISIONS.md, 2026-11-11, said this release would make
the rule unverified again. This plan does the re-verification.

What 2.9.0 changes, from its release notes:

- **Placement uses gPlace, not pplacer and guppy.** gPlace's own validation
  reports identical placements to pplacer alpha19 on GTDB R226: 127,343
  genomes on the class-level trees and 10,000 on the full bacterial tree.
- **Bacteria are placed in the full bacterial tree.** The backbone tree and
  the class-level trees are gone. *"Bacterial classifications can therefore
  differ from v2.8.x; they match `--full_tree` in earlier versions."*
  Archaea are unchanged.
- **The reference package is still R232.** No new download.
- **Memory.** The release notes say an untiled bacterial placement needs
  ~310 GiB. `--gplace_max_memory 64G` makes gPlace place the tree tile by
  tile, and gPlace's documentation says the results are identical. **Without
  that flag, gPlace detects the available memory only to warn.** The gPlace
  memory page does not say that it then tiles or stops.
- **Renames.** `summary.tsv`'s `pplacer_taxonomy` column is now
  `placement_taxonomy`. `report.py` reads `classification` and
  `classification_method`, not that column. `classify/intermediate_results/pplacer/`
  is now `…/gplace/`. `--scratch_dir` and `--full_tree` are ignored, with a
  warning.
- **The parallel-step hang on macOS and Python 3.14 is fixed** (#723), and
  gPlace has linux-aarch64 and osx-arm64 builds.

Already known on 2.9.0:

- **The ANI-screen path works through the pipeline.** The `gtdbtk` CI job
  passed on 2.9.0 against the trimmed R232 mock: runs 47850326927 and
  48406546808, and 48485013619 on 2026-12-10. That covers prodigal-free
  classification only. No placement.
- **The environment solves and builds** on linux-64 (CI `build`), and solves
  on linux-aarch64 and osx-arm64 (`gtdbtk-arm`, red as intended). *Done
  2026-12-18, see the* Arm *bullet below.*

## The hazard this plan is mostly about

**The rule passes no memory flag.** A genome the ANI screen does not settle
goes to placement. On 2.9.0 that placement would ask for ~310 GiB untiled.
thylakoid has 125 GB. The SLURM profile in `docs/10 installation.md` gives
`gtdbtk` `mem_mb: 64000`. So on 2.9.0, any MAG or novel species, on either
machine, either gets OOM-killed or swaps. **Unverified which one.** 2.7.2
needed ~140 GB for the same case, and on 2026-10-12 thylakoid already failed
it at 132 GB. So this is not a regression for users of 125 GB machines. It is
a failure that 2.9.0 can fix with one flag, which the rule does not pass.

## Questions

1. **Does the rule work end to end on 2.9.0, placement included?** That
   means our outputs, the `merge-tsv` step's globs, the `pre` removal, a
   re-run, and the report section.
2. **What does the rule need to pass for memory**, and what happens without
   it on a 125 GB machine?
3. **Do classifications agree with 2.7.2 and 2.8.0** on genomes that were
   already compared? Archaea should be identical. Bacteria may differ by
   design, and each difference should be explained by the full tree.
4. **Are tiled and untiled results identical** on R232, as gPlace says?

## Runs

### Run 1: the 234 genomes, on GenomeDK (questions 3 and 4)

The 234-genome set from `upstream/gtdbtk-pplacer-evidence.md`: 232 R232
non-representatives (192 bacterial and 40 archaeal; 116 isolates and 116
MAGs), plus the *E. faecium* duplicate pair. Baselines already exist in
`<project>/comparem2/pplacer-compare/`: `shared/` (identify and align, on 2.7.2
and on 2.8.0) and the alpha19 `classify --place_species` runs on 2.7.2 and
2.8.0.

- **1a.** `gtdbtk classify --place_species` on 2.9.0 against the 2.8.0
  alignments, with `--gplace_max_memory 64G`. This isolates the placement
  change from identify and align.
- **1b.** The same command untiled, if a GenomeDK node offers about 320 GB.
  **Check the partition limits first.** If no node does, question 4 is
  answered only by gPlace's own validation, and this plan says so.
- **1c.** `gtdbtk classify_wf` on 2.9.0 from the FASTA files, without
  `--place_species`, the way the pipeline calls it. It shows which of the 234
  the ANI screen settles and which go to placement. Run 2 needs those.
- **Compare**, with `compare.py` extended for the new file names:
  - classifications, all 234, against alpha19 on 2.8.0 and on 2.7.2;
  - archaeal top edges and logL against alpha19, which should be identical;
  - each bacterial difference, at the rank where it starts, and whether it is
    a backbone-to-class-tree artefact or a gPlace difference;
  - 1a against 1b byte for byte, if 1b ran;
  - wall time and `sacct` MaxRSS, against alpha19's 101 min.

### Run 2: the pipeline on thylakoid, placement included (questions 1 and 2)

`comparem2 … --until gtdbtk` from master, against the real R232 in
`$COMPAREM2_DATABASES`. The input set is the E. faecium duplicate pair, plus
at least five genomes with no R232 species representative, bacterial and
archaeal. `classify_wf` has no `--skip_ani_screen` in 2.7 and later, so only
genomes like these reach placement. Take them from the ones 1c sent to
placement. If 1c sends fewer than five, add MAGs of species described after
R232's cutoff. **No CompareM2 run has placed a real genome yet.** Every
summary on disk says `ani_screen`, so this is the rule's first placement on
any version.

- **2a. The rule as it is, with no memory flag, under a cgroup limit**
  (`systemd-run --user --scope -p MemoryMax=100G`), so that an OOM kills the
  run and not the machine's other work. Record what gPlace prints and how the
  run ends. gPlace reads cgroup limits, so it should warn.
- **2b.** The same with `--set gtdbtk--gplace_max_memory=64G`. Expect exit 0,
  a placement in `classification_method`, the summary merged from wherever
  2.9.0 writes it, and the report's GTDB-Tk section rendered.
- **2c.** Run 2b again, which must find nothing to do. Then add a genome to
  the finished run, which is the 2026-10-12 case that asked pplacer for
  132 GB.
- **2d. The same input under SLURM on GenomeDK**, using the profile in
  `docs/10 installation.md` as written, `mem_mb: 64000` included. STATUS.md
  lists GTDB-Tk under SLURM as not covered, and that example is the memory
  figure users copy. Measure with `sacct` MaxRSS, which changes no shell
  text, and set it beside 2b's and beside the ~130 GB alpha19 measured in
  `upstream/gtdbtk-pplacer-evidence.md`.
- **Cross-check:** the duplicate pair gets the same classification, and every
  genome 1c also classified gets the same name in 2b.

### Run 3: the 3.5.0 showcase genomes, on GenomeDK (regression)

The eight *S. mitis* group genomes behind `docs/assets/example-report.html`,
`--until gtdbtk`, on 2.9.0. They were all ANI-screened, so
`gtdbtk.summary.tsv` should match the 3.5.0 run's, except for the renamed
column. Cheap, and it covers the case most users hit.

## What will likely change afterwards (decide on the evidence)

- **`catalogue.py`.** Pass `--gplace_max_memory` by default. The candidate is
  just under the SLURM example's 64 GB, such as `56G`, overridable with
  `--set`. Whether the value should follow a memory setting instead is open,
  since rules declare threads and not memory. The same question is whether
  the gtdbtk rule should declare `mem_mb` itself. Then the SLURM example
  would not have to, and the two numbers could not drift apart. 2a, 2b and 2d
  decide it.
- **`GTDBTK_ENV` floor to `>=2.9`**, so that everyone gets the same placement
  method and the same memory behaviour. The floor rule in CLAUDE.md asks for
  the verified version, which this would make 2.9.0.
- **Arm.** *Done 2026-12-18, `gtdbtk` job green on all three runners
  (STATUS.md).* Delete `gtdbtk-arm` and the two `build` exclusions. Add the arm
  runner to the `gtdbtk` job. macOS also needs #723, which 2.9.0 carries. A
  real arm placement (the Mac has 32 GiB, so it needs `--gplace_max_memory`)
  is its own step, after this plan.
- **Text that becomes false:**
  - `guidance.py` and `docs/30 what analyses does it do.md` describe *"pplacer
    into a backbone tree and then a class-level subtree"*. The new text comes
    from the release notes, not the paper, and has to say so.
  - The comments in `catalogue.py` that name pplacer (`GTDBTK_ENV`, `pre`).
  - The SLURM memory example in `docs/10 installation.md`.
  - ~~The `gtdbtk-arm` paragraph in CLAUDE.md.~~ Done 2026-12-18.
  - `gtdb_mock.sh`, because the `split/` folder is unused from 2.9.0 on.
  - STATUS.md's verification table, and an entry in DECISIONS.md.

## Open before starting

- ~~**Between now and the verdict.**~~ **Decided 2026-12-10: no ceiling.**
  Users get the newest GTDB-Tk. See DECISIONS.md of that date. The two sides
  as they were weighed:
  - *For a `gtdbtk<2.9` ceiling:* it holds new installs on 2.8.0, the
    version the 234-genome comparison ran on, until 2.9.0 has been run
    through the rule. That is the terms the two existing ceilings are lifted
    on.
  - *Against it:* both existing ceilings went in after a release broke
    something, and nothing has broken on 2.9.0. The ANI path is green in CI.
    On a 125 GB machine, 2.8.0's placement fails too (2026-10-12), while
    2.9.0's can succeed once the rule passes one flag. And 2.8.0 is not the
    version STATUS.md calls verified through the rule either. That is 2.7.2.
- Whether a GenomeDK node offers about 320 GB, for 1b.
- thylakoid's free space on `/evo`, for 2.9.0's environment and the run
  directories. It was 785 G on 2026-09-03.
