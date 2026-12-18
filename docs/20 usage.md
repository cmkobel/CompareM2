# Usage

```bash
comparem2 [assemblies]... [options]            # conda, or pixi global
pixi run comparem2 [assemblies]... [options]   # a pixi workspace, or a git checkout
```

The examples below use the first form. Inside a pixi workspace or a git
checkout, read each one as `pixi run comparem2 …`. Either way you also get
`cm2` as a shorter alias, interchangeable with `comparem2` everywhere.

Assemblies are passed as paths, and the shell expands the glob:

```bash
comparem2 genomes/*.fna
```

Relative paths mean what they look like they mean, from any directory. That
includes under `pixi run`, which would otherwise resolve them against the
workspace root instead of your shell's directory. Inputs, `--output` and
`--databases` are all resolved against where you typed the command, so results
land next to the genomes.

### Naming none of them

Standing in the directory that holds the genomes, the assemblies can be left
off entirely:

```bash
cd genomes
comparem2
```

That runs on the `*.fna`, `*.fa`, `*.fasta` and `*.fas` files in that
directory, and says so before anything else happens:

```
no assemblies named, so using the 4 assemblies in /data/genomes
4 assemblies, 14 tools
```

Read that line. It is the one place a run over the wrong set of genomes shows
up, and the directory is printed for exactly that reason. Four things it does
*not* pick up, each of them on purpose:

- **Subdirectories.** The search is one directory deep, so `results_comparem2/`
  from an earlier run in the same place cannot feed the next one.
- **Hidden files.** Including the `._genome.fna` files a mac leaves on a shared
  volume, which a shell glob would not have shown you either.
- **Compressed FASTA.** `genome.fna.gz` is not an extension in the list; every
  tool reads the file as plain text.
- **Anything else.** `.fastq`, `.gbk`, `.txt` and the rest are ignored, so a
  directory holding reads beside the assemblies is not a problem.

Naming even one assembly turns the search off — it is what happens when nothing
was named, and nothing more. In an empty directory the run stops and says where
it looked.

## Options

| Option | Default | What it does |
|---|---|---|
| `-o`, `--output` | `results_comparem2` | output directory |
| `-d`, `--databases` | `~/.comparem2/databases` | where databases live |
| `-t`, `--cores` | `4` | cores for Snakemake; under a profile, left to the profile unless given |
| `--profile DIR\|NAME` | `$SNAKEMAKE_PROFILE` | Snakemake profile, for submitting to a cluster queue; `none` runs locally despite the variable |
| `--until TOOL...` | *(all)* | run only these tools and their dependencies; a view, such as `mimag`, runs the tools it reads |
| `--set TOOL-FLAG=VALUE` | — | override a tool argument; repeatable |
| `--tui` | off | interactive keyboard interface |
| `--conda-prefix DIR` | `~/.comparem2/envs` | where the tool environments go |
| `--setup` | off | build those environments and exit; takes no assemblies |
| `--demo` | off | run the bundled plasmids; takes no assemblies |
| `--keep-going` | off | keep running independent tools after a failure |
| `--dry-run` | off | show what would run |
| `--report-only` | off | re-render the report from existing outputs |
| `--on-report COMMAND` | `$COMPAREM2_ON_REPORT` | shell command to run once the report is written |
| `--unlock` | off | release a stale lock on `--output` and exit; takes no assemblies |
| `--version` | | print the version and exit |

`--output` and `--databases` may hold letters (æøå included), digits and
`_ . / -`, and nothing else. A space, a quote, a comma, `$`, braces or any
other punctuation is refused before anything is written, because GTDB-Tk,
CheckM2 and Panaroo pass paths to a shell of their own unquoted, Panaroo also
refuses a comma, and the run would fail partway through instead. Before 3.5.0, a space in `--output` made
every rule fail. Input *filenames* are unaffected: `my genome.fna` is copied
in under a safe name (see [sample names](#sample-names) below).

There is no flag for *whether* to deploy the tools. Snakemake always does, into
`--conda-prefix`; see [Installation](10 installation.md).

`--profile` is a passthrough to Snakemake, and it is what makes jobs go to a
queue instead of to this machine. `--cores` never submits anything. The flag
takes a directory holding `config.yaml`, or a bare name looked up under
`~/.config/snakemake`. With no flag at all it follows **`$SNAKEMAKE_PROFILE`**,
which is Snakemake's own variable, so exporting it once submits every run from
that shell. `--profile none` is how one run stays local anyway. There is a
worked profile under [HPC](10 installation.md#hpc).

Under a profile, a job that fails is retried once. On a shared cluster one bad
node can fail a job that would succeed anywhere else, and with no retry that
one job costs every tool downstream of it. A `retries:` in your profile
replaces the default, except `retries: 0`, which reads the same as no setting.
Runs on this machine are not retried.

## Running a subset

`--until` takes tool names and pulls in whatever they need:

```bash
comparem2 *.fna --until fasttree     # runs bakta, panaroo, fasttree
comparem2 *.fna --until seqkit skani # runs just those two
```

There are no fixed presets to memorise: name what you want and the
prerequisites follow. Two combinations worth knowing:

```bash
# Fast, and no databases at all
--until seqkit mashtree treecluster skani

# Everything except the 60.8 GB GTDB download
--until seqkit checkm2 bakta amrfinder mlst mashtree treecluster skani \
        panaroo snp-dists fasttree carveme biosynthesis
```

The second is the single biggest saving available. GTDB-Tk is 60.8 GB of the
download and everything else together is roughly 3 GB.

### Views

A view is the one name `--until` takes that is not a tool. It is a table the
report builds from tools that have already run, and naming it runs exactly
those tools. There is one:

```bash
comparem2 *.fna --until mimag    # runs checkm2 and bakta, adds the MIMAG table
```

`mimag` gives each genome its tier under the MIMAG standard: high-, medium- or
low-quality draft, from CheckM2's completeness and contamination and the rRNA
and tRNA genes in Bakta's annotation. A view has no step of its own, so it
appears in any report whose run included the tools it reads, a full run
included. `--report-only` adds it to a report from an earlier run without
re-running anything. What each column means is in
[the analyses page](30 what analyses does it do.md#views).

## Passthrough parameters

Any argument can be forwarded to any tool:

```bash
comparem2 *.fna \
  --set treecluster--threshold=0.1 \
  --set skani-c=125 \
  --set bakta--gram=+
```

Write the flag exactly as the tool spells it, dashes and all, which is why
`treecluster--threshold` has two and skani's `-c` has one. Naming one flag
replaces only that flag; the tool's other defaults stay. A flag with no value
is passed bare: `--set bakta--force=`.

Every tool's defaults are listed on
[what analyses does it do](30 what analyses does it do.md), generated from the
specs so they cannot drift from what actually runs.

!!! note "Two things worth overriding"
    `--set skani-c=125` if all your genomes are complete isolates. The default
    of 70 is the more accurate setting for fragmented MAGs but costs runtime.

    `--set treecluster--threshold=…` if the clusters look wrong. The threshold
    dominates the answer: TreeCluster's own paper moved from 181,574 clusters
    to 10,112 by sweeping it, so re-run at a couple of nearby values before
    reporting a grouping.

## The TUI

```bash
comparem2 *.fna --tui
```

![The CompareM2 TUI: the tool table on the left, the run log on the right](assets/tui.png)

The header names the genomes the run is over, then where output, databases and
tool environments are going and where each of those paths came from: `default`,
an environment variable, a flag. The tool table is on the left, the run log on
the right, and the footer carries the keys. Above, a run of mashtree has just finished and three more
tools are starting; `carveme` is under the cursor and `bakta` is marked `▨`
because something selected needs it.

It is a keyboard interface over the same run, showing per-tool progress, the
download size before anything is fetched, and failures as they happen. It
drives Snakemake through its logger plugin system instead of scraping stdout,
so the events are structured. That needs Snakemake 9.14.0 or newer, the first
whose log records say which event they are. On an older one `--tui` says so and
stops, and the same command without `--tui` runs as usual.

`space` selects and deselects the tool under the cursor, `a` and `n` select all
and none, `r` runs, `s` lists the input genomes, `u` releases a lock, `q` quits
and asks first if a run is going. `▣` is chosen, `▨` is pulled in as a dependency of something chosen, `▢`
is off.

Below the fourteen tools are the four databases, which are rows in the same
table because they are steps in the same run. They are not selectable and have
no `▢`: nothing chooses to download GTDB, GTDB-Tk chooses it by needing it. A
database the current selection needs is marked `▨`, the same mark a tool gets
when something pulls it in.

!!! note "It works on an eight-colour terminal"
    Which is not a corner case: tmux ships `default-terminal screen`, so a
    session inside tmux over SSH has eight colours whatever the terminal
    attached to it can do. Every cursor and selection in the interface is drawn
    with an inverted block instead of a tinted background, because a tint
    downgrades to the same ANSI colour as the surface behind it and
    disappears. That is exactly what happened to the selected row in the
    command palette.

    Nothing needs configuring for that. If you would rather have the colours,
    give tmux a terminal that has them: `set -g default-terminal tmux-256color`
    in `~/.tmux.conf`, plus `set -ga terminal-overrides ",*256col*:Tc"` for
    24-bit.

Nothing is selected when it opens. Choosing the analyses is what the interface
is for, and selecting all fourteen by default put GTDB-Tk's 60.8 GB download
one keypress from someone who had not read the table yet. `a` is still one key
away if you do want everything. `--until` seeds the selection, so
`--tui --until mashtree treecluster` opens with exactly those two chosen.

### What it says before you press anything

**Which analyses already ran here.** Open it on a directory you have run in
before and the status column is filled in from what is on disk: `already run`
where every declared output is present, `part-finished` where some are missing.
Those are read from the same files Snakemake decides resumability on, so the
table is what a re-run would actually skip, and a `part-finished` tool is one
that will be redone. A tool you have not selected still reports what it has;
whether it is selected is what the mark column says.

**Which databases you already have.** The four database rows read `present` for
one that is here, `to download` for one this selection needs and does not have,
and `not needed` for one nothing selected asks for. `present` is decided by the
same file the download rule declares as its output, so it agrees with what
Snakemake will skip:

```
      checkm2       not needed     database, 1.7 GB
▨     gtdb          to download    database, 60.8 GB
      bakta-light   present        database, unmeasured
      amrfinder     not needed     database, unmeasured
```

The cost line above the table counts only what is missing, so a machine that
already holds GTDB reads `databases to download: none — all present` instead of
announcing 60.8 GB it is not going to fetch. `unmeasured` means exactly that:
Bakta and AMRFinder have no static URL to read a `content-length` from, so
their size is not guessed.

**Which genomes it is over.** The first header row, and `s` for the rest:

```
samples   116_2, 116_2_duplicate, ecoli_k12_MG1655 +3 more  ~/genomes/batch3
```

One line whatever the sample count is — the names that fit, then a count, then
the directory they came from, or `2 directories` when they are spread. The full
list is behind `s`, which is where hundreds of assemblies can be scrolled
without taking space from the table:

```
╭──────────────────────────────────────────────────────────╮
│  6 assemblies from ~/genomes/batch3                      │
│  1 name was changed to be usable as a path — outputs     │
│  use the left column                                     │
│                                                          │
│   Sample            Size    File                         │
│   116_2             2.1 MB  116_2.fna                    │
│   116_2_duplicate   2.1 MB  116_2 duplicate.fna          │
│   ecoli_k12_MG1655  4.6 MB  ecoli_k12_MG1655.fna         │
╰──────── ↑↓ ←→ scroll · s or esc close ───────────────────╯
```

The left column is the sample name every output file, every rule and every
report row is keyed on, and it is not always the filename: spaces and shell
metacharacters are replaced, because a Snakemake wildcard containing a space
produces a broken rule rather than an error. The CLI says the same on stderr as
it happens, where the interface then covers it up. The size column is the other
half of the check: `missing` is a file that has moved since the run's output
directory was created. A folder named instead of the genomes inside it never
gets this far; it is refused before anything runs.

**Where the run's four locations come from.** Below that:

```
output    /faststorage/project/x/run/results_comparem2  given
databases /faststorage/project/x/comparem2_databases    $COMPAREM2_DATABASES
tool envs /home/carl/.comparem2/envs                    default
execution local                                         default
```

The right-hand column is the *origin*, not the value: `default`, `given` for
something you typed, or the name of the environment variable the value came
from. `given, overriding $COMPAREM2_DATABASES` means the variable is set and a
`-d` beat it, which is worth seeing, because a variable exported in `.bashrc`
months ago and silently overridden looks exactly like no variable at all. Two
of these decide whether existing work gets re-used: a databases directory that
is not the one holding your 62.5 GB re-downloads it, and a moved
`$COMPAREM2_CONDA_PREFIX` re-solves every tool environment.

The `execution` row is the third, and it decides where the work runs at all. It
reads `local` for a run on this machine, or the profile that is submitting it,
attributed to `$SNAKEMAKE_PROFILE` when that variable is what turned submission
on, and `--profile none, overriding $SNAKEMAKE_PROFILE` when you have asked for
a local run in a shell that exports one. The CLI prints the same line, but only
when a profile or the variable is in play.

**Whether the output directory is locked**, and `u` clears it. A run that was
killed leaves a lock Snakemake refuses to start on; see [After a run is
killed](#after-a-run-is-killed) for what that is. `r` on a locked directory
refuses to start instead of letting the run fail several seconds in, and `u`
does the same thing `--unlock` does without leaving the interface.

It asks first, and the question is not "are you sure" but "is anything else
running": a lock file lists paths and carries no process id, so neither you nor
CompareM2 can tell a dead run's lock from a live one's, and clearing a live
one's puts two Snakemake processes on the same outputs. Check before saying
yes.

### What it says while it runs

Above the progress bar, one line answers "is this still going, or has it
frozen":

```
⠹ bakta, gtdbtk · 4m 12s
```

A spinner, what is running now, and how long since you pressed `r`. A database
fetch names itself there too, by its rule name:

```
⠹ download_gtdb · 41m 08s
```

which is worth knowing before you conclude nothing is happening. On a 3 MB/s
link GTDB is a six-hour transfer, and it is the longest single thing the
pipeline does.

When no job is running the line says why. `starting up — the DAG, and tool
environments on a first run` is the long one, because a first run solves six
conda environments before anything else happens, and Snakemake's own output for
that is quietened under the interface. The progress bar has no total to draw
until Snakemake reports one, so it pulses instead of sitting at 0%.

The animation is driven by the interface's own event loop, which is the point:
if it is genuinely wedged, the spinner stops with it rather than reassuring you
it hasn't. When the run ends the line is replaced by `not running — the last
run took 4m 12s`, so a still screen never has to be interpreted.

### Quitting while a run is going

`q` asks, because quitting does not stop the run and that is not guessable:

```
Quit while a run is going?

3 jobs started · profile slurm

Jobs already submitted keep running — the queue does not care that this
process is gone. Nothing further is submitted. No report is written. y
leaves the output directory locked; s releases it.

y  quit, leave the run going
s  quit and cancel this run's queued jobs
n  stay
```

Without a profile the same dialog says the other true thing: jobs already
started are child processes of the interface and are **not** killed on the way
out, so they keep running unattended.

If a database is being fetched the dialog says so before either of those, and
under a profile it says the part the queue sentence does not cover:

```
A database download is in progress. A download runs here rather than in
the queue, so s stops it.
```

The four `download_*` rules are `localrules`. They run wherever you started the
interface, not on a compute node, because a compute node may have no outbound
network. So under a profile they are the one job `y` leaves as an orphan on
your login node instead of as a job in a queue.

`s` stops them, and the two halves are done differently because they have to
be. A queue is cancelled with `scancel --name <run id>`. The SLURM executor
plugin submits every job of a run under that one name precisely so this works,
and the interface logs the id (`SLURM run id 4f1c…`) when the plugin announces
it, so it is also the handle from any other terminal:

```bash
squeue --name 4f1c9a02-…      # what is still queued
scancel --name 4f1c9a02-…     # stop the run from anywhere
```

Either key first tells Snakemake to start nothing further, so no new job
begins once you have pressed it. Local jobs are then stopped by signalling the
process tree, SIGTERM, three seconds, then SIGKILL, because Snakemake's own local cancellation stops *scheduling* and
waits for what is running rather than ending it. Under a profile both happen:
the analyses are queue jobs, but the four database downloads are `localrules`
and run wherever Snakemake is, so a 60.8 GB GTDB fetch is a child process of
the interface and not a job.

Either way the outcome is printed after the interface closes, not inside it, so
it survives the screen going away.

!!! warning "Leaving with `y` leaves the directory locked, and half-written outputs"
    After `s`, the interface waits up to ten seconds for Snakemake to see its
    jobs are gone and remove its own lock. Under a profile it usually has not
    by then, because Snakemake only learns at its next poll of the queue, so
    the interface releases the lock itself (`Released the output directory's
    lock.`): nothing is left that could hold it. After `y` the directory always
    stays locked, because the process holding the lock ends before the jobs it
    left running do. Release it with `u` next time, or `comparem2 --unlock
    --output <dir>`.

    The partial outputs are handled: CompareM2 runs with `--rerun-incomplete`,
    so a rule that was interrupted is redone instead of trusted. That includes
    a job `y` left running. It finishes, but Snakemake is no longer there to
    record it, so the next run does it again.

    `s` under a profile whose executor is not the SLURM plugin
    (`cluster-generic` for PBS, SGE and LSF) leaves the queue alone and says
    so. There is no equivalent one-name handle to cancel by, so check with your
    own queue command.

The exit status is the same as without `--tui`: 1 when the last run failed,
and 130 when you quit with a run still going.

Every other flag works the same way with `--tui` as without it. `--until` seeds
the selection, and `--set`, `--keep-going` and `-d` are all honoured:

```bash
comparem2 *.fna --tui --until mashtree treecluster
```

`--dry-run` is refused with `--tui`, because the tool list is already the dry
run and it shows the download size too.

## The bundled demo

```bash
comparem2 --demo
```

Six *Enterococcus faecium* plasmids ship inside the package at 461 KB, the only
non-Python file in it, so this needs no genomes of your own, no databases and
no network beyond the tool environments themselves. They are extracted to
`<output>/demo_assemblies/`, where you can look at them and delete them.

It runs `seqkit`, `mashtree`, `treecluster` and `skani`: the four analyses that
need no database. That list is fixed rather than defaulted, because the inputs
are **plasmids**. CheckM2 would report a completeness near zero, correctly and
uselessly, since it is looking for a chromosome's marker genes. Naming
`--until` yourself still overrides it, on the assumption that you have a
reason.

A seventh input is the sixth one again as `116_2 duplicate.fna`. It costs
nothing to ship and it gives the report something to check itself against: the
pair must come out at 0.00000 mash distance and 100.00% ANI, and the space in
the filename exercises sample-name canonicalisation on the way.

## Sample names

Every input is linked to `<output>/samples/<name>/<name>.fna`, and that is what
every tool reads. The name comes from the filename stem with anything outside
`[A-Za-z0-9._-]` replaced by `_`, because a space in a filename otherwise
produces a silently broken workflow rule. CompareM2 tells you when it renames:

```
note: '116_2 duplicate.fna' -> sample '116_2_duplicate'
```

Two inputs that reduce to the same name is an error, not a silent overwrite.

## Where databases go

Databases are shared across runs and not stored per-run, so deleting a checkout
does not cost a re-download. Precedence is `-d`, then `$COMPAREM2_DATABASES`,
then `~/.comparem2/databases`. A home directory is the wrong place for about
108 GB on a cluster with a quota:

```bash
export COMPAREM2_DATABASES=/evo/postdoc/cm2-databases
```

Whichever location wins is printed before anything is fetched, listing only
what is actually missing:

```
to download: checkm2, gtdb, bakta-light, amrfinder (62.5 GB + 2 of unknown size) -> /evo/postdoc/cm2-databases
```

All four live under this root. GTDB-Tk is the one handed its database
differently: it has no flag for it, so it is passed
`GTDBTK_DATA_PATH=<root>/gtdb` instead. (Up to 3.5.2, AMRFinder's database was
the exception, kept inside its conda environment.)

Sizes are in [Installation](10 installation.md#databases).

## Re-rendering the report

The report is regenerated on every run, but you can rebuild it alone, which is
useful after a partial run or when only the report code changed:

```bash
comparem2 *.fna --report-only
```

Sections appear only when their outputs exist, so a partial run still gives a
readable document. Over a directory where no tool has finished, it says
`nothing to report` and exits 1 rather than writing an empty report, and
`--on-report` does not run.

## Doing something with the report when it is ready

`--on-report` takes a shell command and runs it once the report has been
written. The report's location arrives in the environment, not in the command
string:

| Variable | What it holds |
|---|---|
| `$COMPAREM2_REPORT` | the absolute path of `report.html` |
| `$COMPAREM2_OUTPUT` | the output directory it sits in |

```bash
comparem2 *.fna --on-report 'mutt -s "CompareM2" -a "$COMPAREM2_REPORT" -- you@example.org'
```

Note the **single** quotes: the variables are the hook's to expand, not your
shell's. Quote `"$COMPAREM2_REPORT"` inside the command too, as you would any
path in a shell command.

Set `$COMPAREM2_ON_REPORT` to make it every run, which is what a queue run
nobody is watching needs:

```bash
export COMPAREM2_ON_REPORT='mutt -s "CompareM2" -a "$COMPAREM2_REPORT" -- you@example.org'
```

`--on-report` on the command line overrides the variable, and
`COMPAREM2_ON_REPORT=` (empty) disarms it for one shell without unsetting it.
Use the variable rather than a shell alias: aliases are not expanded in the
non-interactive shell an `sbatch` script runs in, which is exactly the run
worth being told about.

Five things it is careful about:

- **It runs on a partial run.** `--keep-going` salvaging twelve tools out of
  thirteen still produces a report, and the hook still fires. This is what
  `comparem2 … && mail …` cannot express, because the run exits nonzero.
- **It does not run when no report was written.** A run that produced nothing
  writes nothing, and the hook stays silent rather than mailing whatever an
  earlier run left in that directory.
- **Its exit status is reported, not adopted.** A mail server refusing a large
  attachment does not turn a finished run into a failed one.
- **`$COMPAREM2_ON_REPORT` is removed from the hook's own environment**, so a
  hook that itself runs `comparem2` does not recurse.
- **Its stdin is `/dev/null`**, so a command that reads standard input gets end
  of file instead of waiting for you. That is why the `mutt` line above needs
  no `< /dev/null`: inheriting a terminal, it would have sat there after the
  report was written with nothing on screen to say what it wanted. A hook that
  does want you reads `< /dev/tty`, which reopens the terminal whatever stdin
  is — and fails rather than hangs on a queue, where there is nobody to ask.

Mail is the example, not the limit — the command is yours, and `rsync`, a
webhook or a `chmod` are all the same shape. Note that a self-contained
`report.html` can exceed the 10–25 MB most mail relays accept.

## After a run is killed

Snakemake locks the output directory, so a run that died without releasing it
(SIGKILL, a lost node, a power cut) leaves the next one refusing to start:

```
/home/you/results_comparem2 is locked: another run is writing there, or one
was stopped before it could clean up. If nothing else is running on it:
comparem2 --unlock --output /home/you/results_comparem2
```

Ctrl-C is not one of those. It stops the run cleanly: CompareM2 waits while
Snakemake cancels its jobs (`scancel` on a queue) and releases the lock, which
can take a moment, and then the same command picks up where it stopped.

Nothing is wrong with the results. Release the lock and carry on:

```bash
comparem2 --unlock         # add -o if the run wrote somewhere else
comparem2 *.fna            # picks up where it stopped
```

The lock belongs to the output directory, not to the assemblies, so `--unlock`
needs only `-o`. Naming the assemblies as well is accepted, since adding the
flag to the command that just died is the obvious move, and they are not read.

Under `--tui` this is `u`, which asks before clearing. Either way, make sure no
other run is writing to that directory first: the lock is what stops two
Snakemake processes from corrupting each other's outputs, and nothing in it
says whether the process that made it is still alive.

Downloads resume rather than restart. A killed GTDB fetch continues its partial
tarball instead of fetching 60.8 GB again.

## Output layout

```
results_comparem2/
├── report.html                     the product; self-contained
├── <tool>/…                        whole-set results
├── logs/<tool>.log                 one per whole-set step
├── samples/<name>/<name>.fna       canonical link to your input
├── samples/<name>/<tool>/…         per-genome results
├── samples/<name>/logs/<tool>.log  one per per-genome step
└── .comparem2/
    ├── Snakefile                   generated from the tool specs
    ├── envs/                       the six generated conda env files
    └── gtdbtk_batchfile.tsv        generated input: genome path, genome id
```

A log sits beside the results it describes, so a per-genome tool leaves one log
per genome rather than one for the run. Database downloads are the exception:
they log to `<databases>/logs/`, next to the data instead of next to the run.

The generated `Snakefile` is a normal Snakemake workflow. If something fails,
that file plus the matching log is where to look, and you can run Snakemake
against it directly with any profile you already use.
