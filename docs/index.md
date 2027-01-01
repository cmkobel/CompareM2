<p class="comparem2-hero">
  <picture>
    <source srcset="assets/logo/comparem2-logo-dark.svg" media="(prefers-color-scheme: dark)">
    <img src="assets/logo/comparem2-logo.svg" alt="CompareM2" width="420">
  </picture>
</p>

CompareM2 takes microbial genome assemblies, isolates or MAGs and from any
sequencing technology, and produces one portable HTML report comparing them.

!!! note
    Looking for the original CompareM (AAI and codon usage)? See
    [github.com/donovan-h-parks/CompareM](https://github.com/donovan-h-parks/CompareM).

[![The first screen of a CompareM2 report: the MIMAG quality tier of each of eight Streptococcus genomes, with its 23S, 16S and 5S rRNA genes and tRNA amino acids](assets/report-first-screen.png)](07 an example report.md)

## MIMAG tiers, first

The report opens on the MIMAG quality tier of every genome: high-, medium- or
low-quality draft under the standard (Bowers et al. 2017), with the reason a
genome falls short of high quality. It applies the whole standard, not only
completeness and contamination: CheckM2 supplies those, and Bakta's annotation
supplies the 23S, 16S and 5S rRNA genes and the tRNAs. The standard's assembly
condition is not assessed, and the report says so.

To get just that table for a folder of bins:

```bash
comparem2 bins/*.fa --until mimag
```

That runs CheckM2 and Bakta and nothing else, so it skips GTDB-Tk's 60.8 GB
download. It needs CheckM2's database (1.7 GB) and Bakta's light one (1.3 GB,
by Bakta's own documentation). [Views](20 usage.md#views) has the details.

## Built for many genomes at once

Fourteen analyses run across the whole set and land in one report. Cost scales
close to linearly with the number of assemblies, which is the benchmark result
the design is built on, so a hundred genomes is an ordinary input.

## What it does

  - **Quality.** Contig lengths, GC and N50 (SeqKit); completeness and
    contamination (CheckM2); the MIMAG tier of every genome, from those two
    and Bakta's rRNA and tRNA genes
  - **Taxonomy.** GTDB-Tk against the Genome Taxonomy Database
  - **Annotation.** Bakta
  - **Screening.** Antimicrobial resistance and virulence (AMRFinderPlus),
    sequence typing (MLST)
  - **Relatedness.** Alignment-free tree (Mashtree), clusters (TreeCluster),
    all-against-all ANI (skani)
  - **Pangenome.** Core and accessory gene content (Panaroo), SNP distances,
    core-genome tree (FastTree)
  - **Metabolism.** Draft genome-scale metabolic models (CarveMe), and which of
    a 30-compound panel of amino acids, vitamins and cofactors each genome can
    build for itself instead of having to acquire

[What analyses does it do](30 what analyses does it do.md) is the full
reference, generated from the tool specs themselves.

## An interpretative report

Every section says what the tool does, how to read the specific columns on
screen, and what the result *cannot* tell you. The numbers in it are quoted
from each tool's own paper and checked against it. The report ends with a
*Methods and citations* list covering exactly the tools that ran, which is the
thing you paste into a manuscript.

## Where to start

Want to see a report before committing any genomes of your own? There is
[an example report](07 an example report.md) here, all fourteen tools over
eight *Streptococcus mitis* group genomes. And once installed,
`comparem2 --demo` runs four analyses over six bundled *Enterococcus faecium*
plasmids and needs no databases.

  - [Quick start](05 quick start.md): install and run
  - [An example report](07 an example report.md): a real run, all 14 tools
  - [Installation](10 installation.md): conda, pixi, databases, HPC
  - [Usage](20 usage.md): the CLI, the TUI, passthrough parameters
  - [Output files](22 output files.md): what each tool leaves on disk
  - [Troubleshooting](25 troubleshooting.md): when a run fails
  - [What analyses does it do](30 what analyses does it do.md): the 14 tools
  - [Citing](99 citation.md): CompareM2 and every tool it runs
