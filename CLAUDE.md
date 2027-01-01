# CLAUDE.md

Guidance for Claude Code working in this repository.

**v3 is a rewrite, and it is what `master` now holds.** v2 has been removed —
no `workflow/`, no `dynamic_report/`, no R, no 25 conda environments, no
`./comparem2` launcher, no `config/config.yaml`. Those exist only in history
before the v3 merge and under the `v2.*` tags. Do not reintroduce v2 patterns.

Three files carry the context, and they are deliberately separate:

- **`DESIGN.md`** — what v3 is and why it is shaped this way. No dates. Read
  this before making a design decision, especially the *Rules that must not be
  quietly undone* section.
- **`DECISIONS.md`** — the dated log of how it got here, including decisions
  reversed within a day and a *What went wrong* section. Read this before
  undoing one of those rules, or to check whether an idea has already been
  tried.
- **`STATUS.md`** — what is currently true of a real run: which tools have
  actually been executed, measured database sizes, where things live on
  thylakoid, and what is known broken.

**`internal/` is a different repository.** `cmkobel/CompareM2-internal` is
private and is cloned at `internal/`, which `.gitignore` excludes.

**Anything sensitive goes there, never here.** "Here" includes commit
messages, PR and issue text, and the drafts under `upstream/`, which are all
public too. Sensitive means:

- positioning against named competitors, and paper plans before the preprint;
- anything that names and judges people, or plans how to approach them: who
  to ask, who is slow, who to route around;
- private correspondence. Say what was agreed and when, and never quote an
  email;
- people outside the project by full name. Use their GitHub handle or their
  role ("the issue's reporter");
- cluster accounts, project names, and paths with a username in them. Write
  `<project>/comparem2/…`.

Engineering plans, decisions, status and measurements stay here, in `notes/`,
`DECISIONS.md` and `STATUS.md`. This repository's openness is deliberate, and
`internal/` is the exception to it, not a second home.

**No file in this repository cites a file in `internal/`.** A decision
recorded here must stand on its own reasoning, because for everyone else the
link is dead. Nothing here depends on `internal/` existing. When planning
work, read `internal/README.md` first if it is present: it says which plan is
current.

**Check before pushing, not after.** `git log -p origin/master..HEAD` is the
last point where a slip is cheap. An unpushed commit can be rebuilt without
it. A pushed one stays in clones, PR refs, GitHub's event feed and archives,
whatever is rewritten afterwards (DECISIONS.md, 2026-11-17).

**A redaction does not say what it removed.** Its diff already shows the old
lines, and a message that lists them makes the commit an index to them.

`test_public_files_hold_nothing_meant_for_internal` catches the mechanical
half: email addresses, cluster project paths, and paths to files in
`internal/`. Names, correspondence and judgements are not mechanical, so that
half is on whoever writes the text.

## What this is

CompareM2 v3: a Snakemake-driven pipeline that runs 14 analysis tools over a set
of microbial assemblies and produces one self-contained HTML report.
**Supported on x86-64 Linux only.** On macOS and Linux on arm `main()` runs,
after a warning naming what is known to fail there (`KNOWN_BROKEN` in
`catalogue.py`: checkm2 on macOS, bakta on Linux arm, and what reads them).
Windows is refused, leaving `--dry-run` and `--report-only`. `pixi.toml` locks `linux-64`, `linux-aarch64` and
`osx-arm64` all the same, so `pixi install` should work on an Apple-silicon
Mac: solved, not yet installed there from the lock (STATUS.md).
Arm is checked, not supported (see *Testing*). Unit tests are pure Python and
run anywhere.

**Publication (describes v2):** Kobel et al. "CompareM2 is a genomes-to-report
pipeline for comparing microbial genomes." *Bioinformatics* 41(9), btaf517
(2025). doi:10.1093/bioinformatics/btaf517.

## Architecture

Declarative specs, generated workflow. There is no hand-written Snakefile.

```
src/comparem2/
  tools.py      the contract: Tool, View, Database, Context, Registry, Scope
  catalogue.py  the 14 Tool specs — command lines and outputs. THE source of truth.
  guidance.py   what each tool does and how to read its output, for the report,
                and which files it leaves, for docs/22 (docs/generate.py)
  snakefile.py  generates a Snakefile (and envs/*.yaml) from the specs
  cli.py        argument parsing, input canonicalisation, hands off to Snakemake
  runner.py     drives Snakemake via its API, emits structured events
  tui.py        Textual interface over those events
  cancel.py     stopping a run that is already going: `scancel --name <run id>`
                for a queue, the process tree for a local one. Snakemake will
                not do either for us — the docstring says why
  report.py     renders the HTML report
  mimag.py      the MIMAG standard: its bounds, each defined once with the
                comparator Bowers 2017 prints, and `classify`. The checkm2
                colours and the `mimag` view both read it
  steps.py      the small steps a rule runs around a command (GTDB-Tk's merge,
                panaroo's stale resume state)
  carve_scip.py the wrapper in front of `carve` — see the solver convention below
  biosynthesis.py  the one tool that is ours: what each model can build, and
                   the 30-compound panel the report reads from
  demo/         six bundled E. faecium plasmids and what `--demo` runs on them.
                `plasmids.zip` is the *only* non-Python file in the package, so
                it needs its `[tool.setuptools.package-data]` entry to ship
```

The flow: `cli.py` canonicalises every input to
`<workdir>/samples/<sample>/<sample>.fna`, `snakefile.py` renders a Snakefile
from `CATALOGUE`, Snakemake executes it, `report.py` renders the result.

**Adding or changing a tool means editing `catalogue.py` and `guidance.py`.**
Nothing else should need to know a tool exists. A test enforces that the two
stay in step.

**A view is the same, plus a renderer in `report.py`'s `SECTIONS`.** A view
(`tools.View`) is a report section read across tools, with a name `--until`
accepts and no rule: `closure()` swaps it for the tools it reads. There is
one, `mimag`. Iterating `CATALOGUE` yields tools only, so a view moves none of
the counts below. Tests require each view's guidance and renderer.

### Two things that follow from the design

- **Wildcard rendering.** A `Context` built with `sample="{sample}"` and
  `threads="{threads}"` makes every path and command come out templated, which
  is how the same code renders both a real command and a Snakemake rule. Inside
  a `shell:` block, wildcards are `{wildcards.sample}`, not `{sample}` — the
  bare form parses fine and fails at runtime.
- **Declared outputs.** A tool declares its outputs rather than writing wherever
  it likes. That is what buys resumability, progress reporting, and the report's
  knowledge of what to render.

## Development

```bash
# Unit tests — pure Python, no pixi needed, runs on macOS
python -m pytest tests/unit -q          # or: pixi run pytest

# On linux. pixi installs the *pipeline*, never the tools.
pixi install
pixi run comparem2 --help
pixi run test-fast                      # 4 genomes, no databases required
pixi run comparem2 <assemblies>... --dry-run
```

Snakemake deploys the tools on first use, into `--conda-prefix` (default
`~/.comparem2/envs`, or `$COMPAREM2_CONDA_PREFIX`). There is **no flag for
this** and no mode without it. `comparem2 --setup` does that build up front — no
assemblies, no databases needed — so the first real run does not pay for it. `conda` is a declared pixi dependency for that
reason — it used to be reached through a pixi global at `~/.pixi/bin/conda`,
which is not on PATH inside `pixi run`, and a run died at DAG construction with
`Error running conda info` on a machine that plainly had conda.

Moving a pixi project invalidates its environments — conda bakes the absolute
prefix into shebangs and RPATHs — so `rm -rf .pixi && pixi install` after any
move.

### Testing

`tests/unit/test_v3.py`, 450 tests, ~37 s. This is the primary instrument: the
codebase is a generator, and a wrong wildcard produces a Snakefile that parses
cleanly and builds the wrong DAG, which an end-to-end run catches slowly if at
all. CI (`.github/workflows/unit.yaml`) runs it on 3.11–3.13 without pixi.

**The environments are checked weekly, by a different workflow.**
`.github/workflows/environments.yaml` builds each of the six from the files
`render_envs` generates, Mondays and on demand, and runs
`tests/environments/check.py` in it: a version call per tool, a toy FastTree,
a real CarveMe carve of *E. coli* scored by `biosynthesis.py`, whose one
miss must be adenosylcobalamin, and CheckM2's three bundled models loaded and run on a zero
vector, which must give the numbers measured on thylakoid. Solving is not the
test. On 2026-09-24 carveme solved, installed, and had no solver. The runner is
`ubuntu-latest` on purpose: its move to 26.04 is what caught checkm2 failing
on glibc 2.41+, on 2026-10-26. `build` also runs on `ubuntu-26.04-arm` and
`macos-latest` (Apple silicon), and `demo` on the Linux arm runner. All six
environments build on all three since GTDB-Tk 2.9.0 replaced pplacer, whose
pinned alpha19 was linux-64 only, with gPlace; the tripwire job that waited
for that, `gtdbtk-arm`, went red and was deleted on 2026-12-18. Full arm
support on Linux and macOS is the goal; arm is checked there, not yet
supported. A new environment needs an entry in
`check.py`, and a unit test enforces that. The same workflow's `demo` job runs
`comparem2 --demo` as a user would, then again, and `check.py demo` requires
the planted duplicate pair to agree in all four tools and the second run to
find nothing to do. Its `gtdbtk` job runs, on all three runners, `--until gtdbtk` against a 40 MB
trimmed GTDB that `tests/environments/gtdb_mock.sh` builds, published as the
`ci-data` release asset; `check.py gtdbtk` requires the four test genomes to
come out as the real 60.8 GB package classifies them. That covers the ANI
screen only — prodigal, hmmer and gPlace are never reached. Those two jobs
are the only CI that runs the generated rules. For a machine CI cannot stand in
for — macOS on the laptop, Linux at 16 KiB pages — `tests/environments/arm_probe.sh`
runs the pipeline whole, with `--keep-going`, and sets its numbers beside
thylakoid's.

**A green run on the laptop is not a green CI**, and anything touching
processes, paths or signals is where they diverge: `cancel.py`'s walk read
`pgrep -P`, which lists a zombie on Linux and not on macOS, so one test passed
here and failed on all three CI Pythons. Check the run rather than assuming —
`gh run list --repo cmkobel/CompareM2 --limit 1`.

Test genomes are shipped zipped under `tests/`; `pixi run unpack` extracts them.
Unpacked `.fna` files are gitignored on purpose.

`tests/E._faecium/` contains `116_2.fna` and `116_2 duplicate.fna` — the same
genome twice, and a filename with a space. Any tool that treats them differently
is wrong, and it is the standing cross-check: 0.00000 mash distance, 100.00%
ANI, 0 SNPs, identical CDS counts.

## Conventions that matter

- **Pin a minimum version for every tool.** An unconstrained bioconda spec lets
  the solver reach back years to satisfy some other package's constraint. Both
  bakta and panaroo resolved to builds that installed cleanly and crashed on
  first use. **`pixi install` succeeding says nothing about whether the pipeline
  works.**
- **Commands are argument lists, never shell strings.** A tool that writes to
  stdout declares `stdout_to_output=True` and the redirect is added by whatever
  runs it.
- **A solver build is part of the pinned surface, and it changes the result.**
  CarveMe's MILP takes 601 s and returns a model missing 253 of its annotated
  reactions with the SCIP conda-forge ships (it links PaPILO), and 9.8 s with
  the PyPI wheel's, on a byte-identical problem. `carve_scip.py` turns that
  presolver off; deleting the line costs nine minutes a genome *and* the model.
  Numbers, and the reasons "optimal" is not well defined on this problem, are in
  the wrapper's docstring — re-measure before changing it. And `scip` is pinned
  `<10.1` in `CARVEME_ENV`, one of the catalogue's two ceilings, because
  pyscipopt's conda-forge build accepts a SCIP it cannot load: on 2026-09-24 a
  fresh solve left carveme with no solver.
- **The other ceiling is `tensorflow<2.19` in `CHECKM2_ENV`.** conda-forge's
  x86-64 2.19.x builds ask for an executable stack, which glibc 2.41+ (Debian
  13, Ubuntu 25.04 on) refuses to load, so checkm2 died on import. 2.17, 2.18,
  2.21 and the aarch64 builds do not; checkm2 gave identical output on 2.17,
  2.18 and 2.19.1 on thylakoid. Lift it when checkm2 admits a clean release
  above 2.19, not when a solve accepts one.
- **Six conda environments, grouped by dependency ecosystem.** `basic`
  (seqkit, skani, snp-dists, fasttree, treecluster, curl, tar), `perl`
  (mashtree, mlst, panaroo), `annotation` (bakta, amrfinder), `gtdbtk`,
  `carveme` (with biosynthesis) and `checkm2`. Eighteen rules point at those
  six, and a test enforces the list.

  This was two until 2026-09-07, when the thirteen-tool `main` **stopped
  solving at all** — the same spec that built a working environment on 09-03
  failed on 09-07 on two different machines, because the Perl stack went bad
  upstream and took the other ten with it. A co-solve is a shared fate: every
  tool in one environment must have its transitive constraints hold at the same
  moment. Grouping by ecosystem is what keeps one bad month in bioconda from
  making the pipeline uninstallable. **An environment per *tool* is still
  wrong** — that is v2's 25 in another form.

  **Every spec still needs a `>=` floor**, and a test enforces that too.
- **Databases declare a measured size**, taken from `content-length`. `None`
  means unmeasured — never guess, and say "unmeasured" when totalling.
- **Passthrough parameters**: `--set tool--flag=value` on the CLI, `params` on
  the spec. v2 spelled this `set_tool--flag: value` in `config.yaml`.
- **Report guidance is quoted from papers and checked.** Numbers in
  `guidance.py` were copied from the tool's own paper and verified against the
  PDF text. If you add a number there, it needs the same treatment; if a claim
  is methodological caution rather than a paper's finding, say so in the
  sentence, and if it is a measurement of this pipeline, say which run.
- **The biosynthesis panel probes the form a pathway ends at, one member per
  nutrient family.** `thmpp` not `thm`, `thf` not `fol`, and no `lipoate` at
  all — free thiamine, folate and lipoate are salvage substrates, and probing
  them called *E. coli* a thiamine auxotroph. Two members of one family rescue
  each other and the pair then reports a kinase. **And a target that is the
  same answer for every genome is not a target**: `btn` and `q8` were dropped
  on 2026-09-10 after coming out `none` in 12 of 12 drafts across 8 species,
  including organisms that make both. Tests enforce all three. **The
  calibration is a table of expected answers, not a count**:
  `upstream/panel_calibration.py` says what each genome CarveMe bundles should
  not make and why, and reports departures. Adenosylcobalamin is expected of
  all of them, since the carving universe lacks it. So is menaquinone-8 of the
  two with no menaquinone pathway, so 29 of 30 is not every prototroph's
  answer. Measured 2026-11-11: one departure, *S. oneidensis* proline. Its
  negative controls are `upstream/biosynthesis_controls.py`, and an
  independent cobrapy reading is `upstream/biosynthesis_crosscheck.py`. Adding
  a compound means checking its BiGG representation the same way.
- **The documentation ships with the change, not after it.** A change that
  makes something in these files wrong is not finished until that file says so
  — in the same commit, so the two cannot drift apart between one session and
  the next. The test is whether an existing sentence has become false, not
  whether the diff was interesting: a refactor behind an unchanged interface, a
  test, a comment, a typo needs nothing. Which file depends on what changed,
  and they do not overlap:

  | changed | update |
  | --- | --- |
  | a flag, a default, what the user sees or types | `docs/` — and `--help` in `cli.py`, which is documentation too |
  | a tool, a database, an environment, a spec in `catalogue.py` | `docs/`, and the tool table in `README.md` if the count moved |
  | why the design is now shaped differently | `DESIGN.md`, especially *Rules that must not be quietly undone* |
  | a decision the next session could undo without knowing why | `DECISIONS.md` — dated, append-only, and it records reversals rather than deleting them |
  | what a real run actually did or now does | `STATUS.md`, which tracks *execution* and never installation |
  | the test count, the environment list, the architecture map | `CLAUDE.md` — this file goes stale first, because nothing fails when it is wrong |
  | positioning against competitors, paper plans, anything that judges people | `internal/` — never `notes/`, which is public |

  Nothing here fails a build, which is exactly why it has to be habit: a wrong
  `CLAUDE.md` misleads the next session silently, and stale `docs/` is a
  promise to a user that the code no longer keeps. Cheapest check after
  touching the pipeline: `grep -rn "<the flag, count or name you changed>"
  docs/ *.md` — if it returns nothing, there was nothing to sync. Do not
  document something not yet executed: say what is verified and label the rest
  unverified, in the same sentence.

## Verification status

`STATUS.md` carries the table of which tool command lines have actually been
executed. **It tracks execution, never installation** — a clean `pixi install`
says nothing about whether a tool runs. Commands drafted against documented
interfaces and never executed are the standing risk here. All 14 are now
verified; GTDB-Tk was the last, and its rule turned out to carry six defects.
