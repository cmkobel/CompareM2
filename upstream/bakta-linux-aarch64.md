# Draft: bakta on linux-aarch64 installs, then crashes on the first genome

**Sent 2026-12-18 as [bioconda-recipes#73671](https://github.com/bioconda/bioconda-recipes/pull/73671), merged 2026-12-25**,
from `cmkobel/bioconda-recipes:bakta-pyhmmer-ceiling`, with the text below
unchanged and the version set to 20261218. Destination: a PR
against [bioconda/bioconda-recipes](https://github.com/bioconda/bioconda-recipes),
`recipes/bioconda-repodata-patches/`, from a fork branch. Measured 2026-11-10
on the laptop, an M1 running Asahi Linux (linux-aarch64, 16 KiB pages).
Working material, outside git: `~/cm2-aarch64/` — the failed pipeline run
(`full13/`), the bakta 1.11.4 runs with pyhmmer 0.11.4
(`bakta1114-pyhmmer011/`), and the patched-prefix run (`full13b/`).

## The PR as drafted

Everything below this section is the working note it was written from.

**Title:** `Update repodata patch: pyhmmer <0.12 for bakta <1.12.0`

**Body:**

> pyhmmer 0.12.0 (2026-01-21) made the text attributes of its result objects
> `str` instead of `bytes`. bakta followed in 1.12.0 (oschwengers/bakta#421)
> and now requires `pyhmmer >=0.12.0`. Every earlier bakta that depends on
> pyhmmer, 1.8.2 to 1.11.4, calls `.decode()` on those attributes, for
> example
> [`bakta/features/orf.py` line 25 at v1.11.4](https://github.com/oschwengers/bakta/blob/v1.11.4/bakta/features/orf.py#L25),
> but declares `pyhmmer >=0.10.x` with no ceiling. A fresh install of any of
> them therefore gets pyhmmer 0.12 and fails on the first genome:
>
> ```
>   File ".../bakta/features/orf.py", line 25, in detect_spurious
>     orf = orf_by_aa_digest[hit.name.decode()]
> AttributeError: 'str' object has no attribute 'decode'. Did you mean: 'encode'?
> ```
>
> This hits everyone who pins bakta <1.12. It hits linux-aarch64 without a
> pin: bakta 1.12 needs `blast >=2.17.0`, which has no linux-aarch64 build
> yet (#58217), so the solver falls back to bakta 1.11.4.
>
> This PR adds `<0.12` to the pyhmmer dependency of bakta <1.12.0, the same
> pattern as the nanosim/scikit-learn entry above it.
>
> - Every tag from v1.8.2 to v1.11.4 has `.decode()` calls on pyhmmer
>   attributes (2 up to 1.9.4, 5 from 1.10.0), and v1.12.0 has none.
> - Run against the current `noarch/repodata_from_packages.json`, the script
>   changes 19 records more than it does without this entry: every bakta
>   build from 1.8.2 to 1.11.4, and nothing else.
> - With pyhmmer 0.11.4, bakta 1.11.4 on linux-aarch64 gives the same
>   summary counts and byte-identical `.faa` files as bakta 1.12.1 on
>   linux-64, on four *E. faecium* genomes against the db v6.0 light
>   database.

**Diff**, against `master` at the time of drafting (`meta.yaml` version
20260824). Set the version to the day it is sent:

```diff
--- a/recipes/bioconda-repodata-patches/gen_patch_json.py
+++ b/recipes/bioconda-repodata-patches/gen_patch_json.py
@@ -176,6 +176,14 @@
             for i, dep in enumerate(deps):
                 if dep.startswith("scikit-learn") and has_no_upper_bound(dep):
                     deps[i] += ",<=0.22.1"  # append an upper bound
+                    break
+
+        # bakta <1.12.0 calls .decode() on pyhmmer's text attributes, which are str from pyhmmer 0.12.0 on
+        # bakta 1.12.0 moved to pyhmmer >=0.12.0: https://github.com/oschwengers/bakta/pull/421
+        if record_name == 'bakta' and has_dep(record, "pyhmmer") and parse_version(version) < parse_version("1.12.0"):
+            for i, dep in enumerate(deps):
+                if dep.startswith("pyhmmer") and has_no_upper_bound(dep):
+                    deps[i] += ",<0.12"
                     break
 
         # snakemake <8.1.2 requires pulp <2.8.0
--- a/recipes/bioconda-repodata-patches/meta.yaml
+++ b/recipes/bioconda-repodata-patches/meta.yaml
-{% set version = "20260824" %}
+{% set version = "<YYYYMMDD of sending>" %}
```

**How it was checked, 2026-12-18:**

- *Where patches go now.* `bioconda/bioconda-repodata-patches` has not been
  pushed to since 2021-03-15. The patches moved into bioconda-recipes as the
  recipe `bioconda-repodata-patches`, which is maintained: #62267 (snakemake,
  merged 2026-01-30) and #64539 (snakemake-minimal, merged 2026-04-20) each
  changed `gen_patch_json.py` and nothing else.
- *That anaconda.org serves them.* snakemake-minimal 9.10.0 has no
  `referencing` in `noarch/repodata_from_packages.json` and has it in the
  served `noarch/repodata.json`. bakta is `noarch`, the one subdir a
  linux-aarch64 solve reads bakta from, and `noarch` is in the script's
  `SUBDIRS`, though linux-aarch64 is not.
- *The tags.* A blobless clone of oschwengers/bakta, `git grep` for
  `.(name|accession|description).decode(` at every tag from v1.8.2 to
  v1.12.2. In v1.11.4: `expert/protein_hmms.py` lines 24, 26, 29,
  `features/cds.py` 371, `features/orf.py` 25.
- *The script.* The current `gen_patch_json.py`, run with `SUBDIRS` cut to
  `noarch` and the downloaded repodata, with and without the entry, and the
  two `patch_instructions.json` compared.
- *Not done:* a solve against the patched index, which only exists once the
  PR is merged. That linux-aarch64 then resolves bakta 1.11.4 with pyhmmer
  0.11.4 is inferred from the 2026-11-10 solve with `pyhmmer <0.12` added by
  hand.

## What happens

`catalogue.py`'s `ANNOTATION_ENV` (`bakta>=1.10`, `ncbi-amrfinderplus>=4.2.7`)
solves on linux-aarch64 to **bakta 1.11.4 with pyhmmer 0.12.3**. On linux-64
and osx-arm64 the same specs give bakta 1.12.2. The pipeline's bakta rule then
fails on every genome, after gene calling:

```
  File ".../bakta/features/orf.py", line 25, in detect_spurious
    orf = orf_by_aa_digest[hit.name.decode()]
AttributeError: 'str' object has no attribute 'decode'. Did you mean: 'encode'?
```

## Two causes, one in each of two recipes

1. **bakta 1.12 needs `blast >=2.17`, and bioconda has no linux-aarch64 build
   of blast 2.17.0.** The recipe has the platform commented out:
   `# CircleCI arm.large runner times out as the build takes too long`.
   bioconda-recipes#62276 ("re-add ARM builds", merged 2026-01-30) brought
   back osx-arm64 only, and its thread ends with the aarch64 build still
   timing out. The infrastructure issue is bioconda-recipes#58217, open. The
   newest linux-aarch64 blast is 2.16.0 build 5. So the solver steps back to
   the newest bakta that accepts 2.16, which is 1.11.4.
2. **bioconda's bakta 1.11.4 allows any `pyhmmer >=0.10.15`**, with no
   ceiling. pyhmmer 0.12.0 (2026-01-21) made `name` and the other text
   attributes `str` instead of `bytes`, a breaking change listed as such in
   its changelog. bakta followed in 1.12.0 ("Update PyHMMER to v0.12.0",
   bakta#421): `orf.py` line 25 is `hit.name.decode()` at v1.11.4 and
   `hit.name` at v1.12.0. So 1.11.4 installs cleanly beside the pyhmmer that
   breaks it.

## bakta 1.11.4 itself is fine

With `pyhmmer <0.12`, the solver picks 0.11.4, and bakta 1.11.4 on linux-aarch64
runs the catalogue's command against the db v6.0 light database the pipeline
fetches (`software-min` 1.11). Four genomes, `tests/E._faecium`, exit 0 at
93–110 s each, 8 threads. Against thylakoid's bakta 1.12.1 (linux-64,
`results_two_envs`, 2026-09-03):

- **every count in the `.txt` summary identical** for all four genomes, from
  tRNAs to oriTs. 116_2: 68 tRNA, 1 tmRNA, 18 rRNA, 13 ncRNA, 34 ncRNA
  regions, 2,587 CDS + 1 sORF, 305 hypotheticals, 2 oriC. E8202 3,180 CDS,
  SRR24 2,815.
- **the `.faa` byte-identical** for all four genomes, and the duplicate pair
  is identical to each other.

## Routes, cheapest first

- **A ceiling on bakta <=1.11's pyhmmer, as a repodata patch. Chosen
  2026-12-18**, and drafted above. With it, linux-aarch64 resolves a bakta
  that works, with no rebuild. It covers 1.8.2 to 1.11.4, the versions that
  depend on pyhmmer with no ceiling, all of which call `.decode()` on it.
- **blast 2.17 for linux-aarch64.** This is the real fix, and it gives
  linux-aarch64 the same bakta as everyone else. It is blocked on bioconda's
  CI, not on the recipe, and nothing here can speed up NCBI's build. Watch
  #58217. Do not open a duplicate.
- **Nothing in `catalogue.py`.** Weighed again 2026-12-18 in an arm-only
  form: `render_envs` runs on the host, so it could add the ceiling on
  linux-aarch64 alone. Not done: it would make an environment file depend on
  the platform for the first time, and it would need a tripwire to come out
  when blast 2.17 reaches arm, or arm would stay on 1.11.4. Linux arm is
  unsupported and its warning names bakta, so the wait costs little. A
  `pyhmmer <0.12` for every platform would push linux-64
  and osx-arm64 down to bakta 1.11.4 too, because bioconda's bakta 1.12.2
  requires `pyhmmer >=0.12.0` (and `blast >=2.17.0`). A floor of
  `bakta>=1.12` would make the environment fail to build on linux-aarch64
  rather than fail at run time. That is more honest, but it also takes
  AMRFinder with it, which shares the environment and works. Leave the floor
  where it is, so that either route above fixes linux-aarch64 with no change
  here.

## What is left

- ~~Send it.~~ Sent 2026-12-18, #73671. The fork's `master` holds four
  commits of its own (the closed gapseq PR #54075), so GitHub's *Sync fork*
  cannot fast-forward it, and the gh token, which lacks the `workflow` scope,
  cannot create a branch at bioconda's `master` on it. The branch was pushed
  over SSH from a shallow, sparse clone instead.
- After merge: a fresh linux-aarch64 build of the `annotation` environment
  should resolve pyhmmer 0.11.x. Then delete bakta's `Linux on arm` entry
  from `KNOWN_BROKEN` in `catalogue.py`, run bakta on arm through the
  pipeline, and record that in STATUS.md.
