# Troubleshooting

## When a tool fails

Look at the end of the output, below the line `Exiting because a job execution
failed`. Every tool that failed is listed there as an `Error in rule`, with the
path of its log:

```text
Error in rule panaroo:
    …
    log: /home/you/genomes/results_comparem2/logs/panaroo.log (check log file(s) for error details)
```

Open that log. The cause is usually in its last few lines.

One failure holds back every tool that needs the result, and those are not
listed. When Panaroo fails, `snp-dists` and `fasttree` never start, because they
read its output. When Bakta fails for one genome, Panaroo does not start for any
of them. The *Needs* column in
[the summary table](30 what analyses does it do.md#summary) says what each tool
waits for.

Fix the cause, or leave the genome out, and **run the command again**. Finished
steps are kept, and only what is missing runs.

Without `--keep-going`, the first failure stops everything that has not started
yet. With it, every tool that does not need the failed one still finishes:

```bash
comparem2 *.fna --keep-going
```

Either way you get a report over what finished. A tool that produced nothing has
no section in it. A genome that failed in a per-genome tool keeps its row in
that tool's table, with dashes for values.

Logs for whole-set tools are in `logs/` under the output directory, and for
per-genome tools in `samples/<name>/logs/`. Downloads log to
`<databases>/logs/`. See [output files](22 output files.md#logs).

## One genome on its own

Mashtree and Panaroo compare genomes, so with a single genome both stop, and
TreeCluster, snp-dists and FastTree have nothing to read. Mashtree's log says
`Cannot build a tree with a single sequence`, and Panaroo's says `Invalid file
extension! ()`. The other nine tools work on one genome:

```bash
comparem2 genome.fna --keep-going
```

The run still ends with `some tools failed`. Two genomes are enough for all 14
tools.

## Problems a newer version fixes

Check `comparem2 --version` first. These were faults in CompareM2 or in what
it installed, and any version before the one named can show them:

| What you see | Fixed in |
|---|---|
| GTDB-Tk stops with `Cannot allocate memory` | the version after 3.6.1; until then, [set a limit](#gtdb-tk-runs-out-of-memory) |
| TreeCluster stops with `SyntaxError: invalid syntax` | 3.6.0 |
| CheckM2 stops with `cannot enable executable stack`, on Debian 13, Ubuntu 25.04 or newer | 3.5.2 |
| CarveMe stops with `No solver available.` | 3.5.1 |
| Panaroo stops with `Error reading prokka input!`, on *E. coli* among others | 3.5.1 |
| Panaroo, CheckM2 or GTDB-Tk fails when you add a genome to a finished run | 3.5.1 |

To upgrade:

```bash
pixi global update comparem2
# or: conda update -c conda-forge -c bioconda comparem2
```

What changed in each version is in
[the release notes](https://github.com/cmkobel/CompareM2/releases), including
whether a database has to be fetched again. The next run after an upgrade redoes
the steps whose command or environment changed.

## GTDB-Tk runs out of memory

CompareM2 3.6.1 and earlier set no memory limit, and with GTDB-Tk 2.9 a single
bacterium that has to be placed in the tree asks for 304 GB. On a machine with
less, the step fails, and no genome in the set gets a name. In 3.5.1 to 3.6.1,
set the limit yourself:

```bash
comparem2 *.fna --set gtdbtk--gplace_max_memory=16G
```

3.4.0 and earlier accept that option and ignore it, so upgrade instead. GTDB-Tk
2.7 and 2.8 place genomes with another program and stop on the option, so leave
it out if your `gtdbtk` environment holds one of those.

Newer versions set that limit themselves. GTDB-Tk still needs about 24 GB in
all; see [requirements](10 installation.md#requirements). If that is too much,
[leave GTDB-Tk out](20 usage.md#running-a-subset).

## The first run seems to hang

It is building the tool environments, which takes a minute or more and prints
very little. `comparem2 --setup` does it in advance and on its own, which is also the
way to find out whether a failure is in the environments or in a tool.

## A download stops or fails

Run the same command again. The GTDB download continues where it stopped, and
the other three start over. The log is in `<databases>/logs/`. CompareM2 tries a
failed download twice more by itself; 3.6.1 and earlier do not.

If a compute node has no route to the internet, start CompareM2 on the login
node. Downloads and environments are handled there, and only the analyses go to
the queue. See [HPC](10 installation.md#hpc).

## The output directory is locked

An earlier run was killed, or is still going. See
[after a run is killed](20 usage.md#after-a-run-is-killed).

## Finished steps run again

A step runs again when its command, its inputs or its environment changed.

- **You added or removed a genome.** Every whole-set tool runs again, because
  its input is the set. Per-genome tools run only for the new genome.
- **You upgraded.** See [above](#problems-a-newer-version-fixes).
- **You installed CompareM2 somewhere else**, in 3.6.1 and earlier. CarveMe,
  GTDB-Tk and Panaroo ran again, and what reads their output.

`comparem2 *.fna --dry-run` lists what would run and why, without running it.

## A section or a table is missing from the report

A section appears only when its tool finished, so look for the failure. In the
Panaroo section, the table of shared gene content is left out above 12 genomes;
the partition table and `panaroo/gene_presence_absence.Rtab` hold the same
answer.

## Windows, macOS and arm

Windows itself is refused. WSL2 is Linux, and CompareM2 runs there: a user has
run 139 *E. coli* genomes in it
([#156](https://github.com/cmkobel/CompareM2/issues/156)). We have not tested it
ourselves.

On macOS, and on Linux on arm, a run starts with a warning naming the tools
known to fail. Add `--keep-going` to finish the others. See
[requirements](10 installation.md#requirements).

## Reporting a problem

[Open an issue](https://github.com/cmkobel/CompareM2/issues) with:

- the output of `comparem2 --version`, and your operating system
- the command you ran, and how many genomes of what kind
- the log file of each tool that failed, as named under `Error in rule`

Logs contain your file paths and genome names, and issues are public.
