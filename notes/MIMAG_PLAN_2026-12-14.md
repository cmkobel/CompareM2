# MIMAG tiers in the report, and `--until mimag`

2026-12-14. **Carried out the same day, on branch `mimag`.** What was built,
what changed from the plan and what was run is in *Outcome*, at the end. The
plan below is as it was written.

## What it is

The CheckM2 section shows half of the MIMAG standard: completeness and
contamination. It says so itself, in `guidance.py`: *"Green and green is not
MIMAG high quality"*. The other half is the 23S, 16S and 5S rRNA genes and a
tRNA criterion. Bakta already writes both to the GFF3 it declares, and the
report already counts them in the bakta section. So the tier can be computed
from files on disk, with no new tool, environment or database.

Two deliverables:

1. **A MIMAG table** at the top of the report: one row per genome, its tier,
   and what kept it from the tier above.
2. **`comparem2 --until mimag`**, which runs exactly what the table needs
   (checkm2 and bakta, plus their two databases) without the user having to
   know that.

The second is a new concept, a **view**: a name that selects tools and adds a
section, but generates no rule. It is built once in the general form, so that
a later per-genome overview is a second view rather than a second mechanism.

## Decided 2026-12-14, so the next session does not reopen them

1. **A report-only view, not a fifteenth rule.** A rule writing `mimag.tsv`
   would need nothing new, but it would cost a nineteenth rule (a SLURM job to
   parse two files), a `conda:` directive the rule never uses, and "15 tools"
   in every document. Old runs would also need a re-run, where a view renders
   under `--report-only`. The cost of the choice: there is no machine-readable
   tier on disk.
2. **The table sits above the fourteen sections.** Views read across the
   sections below them, and quality decides how to read the rest: a
   60%-complete genome's missing AMR genes, or a small core.
3. **tRNA means distinct amino acids.** Bowers 2017 contradicts itself here.
   Table 1 says *"at least 18 tRNAs"*. The main text says *"tRNAs for at least
   18 of the 20 possible amino acids"*, and gives a reason. The text's reading
   is the more specific one, and 18 tRNA genes is a bar nearly every genome
   clears (116_2 has 68). The guidance names the discrepancy.
4. **Contamination ≥10% gets no tier.** Table 1 bounds every tier at <10%.
   The text's *"All other SAGs and MAGs … should be reported as 'low-quality
   drafts'"* could be read as a catch-all, but the CheckM2 paper, already
   quoted in SUMMARIES.md, treats >10% as a separate group. A 95%-complete,
   30%-contaminated genome should not read the same as a clean 40% one.
5. **Partial rRNAs do not count.** Bowers 2017 says nothing about partial
   genes. The CheckM2 paper paraphrases the criterion as *"full-length 16S
   RNA"*. A partial gene is shown as `partial`, so the reader sees why a genome
   is medium.

## What the sources say

Read on 2026-12-14 from PMC6436528 and from Bakta's `main` branch. **Neither
has been checked against what the pipeline actually runs.** See *Gates*.

**Bowers et al. 2017**, Table 1 and *Mandatory standard metrics*:

| Tier | Completeness | Contamination | Also |
|---|---|---|---|
| High-quality draft | `>90%` | `<5%` | 23S, 16S and 5S rRNA; tRNAs (see decision 3) |
| Medium-quality draft | `≥50%` | `<10%` | — |
| Low-quality draft | `<50%` | `<10%` | — |

- High-quality's assembly criterion, *"Multiple fragments where gaps span
  repetitive regions"*, cannot be computed here. Nor can *Finished*.
- Every tier is labelled `(SAG/MAG)`. The paper does not address isolates.
- Two 2018 corrections exist (Nat Biotechnol 36:196 and 36:660). Neither has
  been read.

**Bakta's GFF3** (`bakta/io/gff.py`, `features/r_rna.py`, `features/t_rna.py`):

- **rRNA:** type `rRNA`, `gene=rrf|rrs|rrl` for 5S, 16S and 23S (Rfam
  RF00001, RF00177, RF02541). Parse on `gene=`, not on the product string.
- **Partial rRNA:** a hit covering 30–80% of the model's length, or one that
  cmscan reports as truncated, is written with `pseudo=True`. Hits under 30%
  are dropped. The product and type do not change.
- **tRNA:** type `tRNA`, with `amino_acid=Ala` and `anti_codon=tgc`.
  Undetermined and suppressor tRNAs have no `amino_acid`. Pseudo-tRNAs carry
  `pseudogene=unknown`, which is not the attribute rRNA uses.
  - Casing as tRNAscan-SE emits it, so compare case-insensitively.
  - `fMet` counts as Met, and `Ile2` as Ile (it decodes AUA).
  - `SeC` and `Pyl` are not among the 20.
- **The light database:** its README says it carries *"all non-coding
  feature information"*. The pipeline's existing runs already count rRNAs
  with it: 18 on 116_2, and 3 on Spseudo_IS7493 in the example report.

## Design

### 1. One definition of the bands: `src/comparem2/mimag.py`

A pure module, like the panel in `biosynthesis.py`. It holds the standard as
data, plus the one function that applies it:

```python
class Tier(Enum):
    HIGH = "high-quality draft"
    MEDIUM = "medium-quality draft"
    LOW = "low-quality draft"
    NONE = "no tier"              # contamination ≥10%: outside every tier

# Each bound once, with the comparator Table 1 prints.
def complete_for_high(c: float) -> bool:   return c > 90    # ">90%"
def complete_for_medium(c: float) -> bool: return c >= 50   # "≥50%"
def clean_for_high(c: float) -> bool:      return c < 5     # "<5%"
def clean_for_a_tier(c: float) -> bool:    return c < 10    # "<10%"
RRNA = ("23S", "16S", "5S")
TRNA_AMINO_ACIDS = 18             # "at least 18 of the 20 possible amino acids"

@dataclass(frozen=True)
class RNAs:                       # what Bakta found in one genome
    rrna: frozenset[str]          # full-length subunits
    partial_rrna: frozenset[str]  # pseudo=True only
    amino_acids: frozenset[str]   # of the 20, with a non-pseudo tRNA

@dataclass(frozen=True)
class Verdict:
    tier: Tier
    short_of_high: tuple[str, ...]  # "no 5S", "16S partial", "17 of 20 amino acids", "88.2% complete"

def classify(completeness: float, contamination: float, rnas: RNAs) -> Verdict: ...
def completeness_band(c: float) -> Tier: ...   # what the checkm2 colours use
def contamination_band(c: float) -> Tier: ...
```

**This also fixes a boundary bug that already ships.** `report.py:1308`
colours completeness green at `comp >= 90`, and `guidance.py:232` says
"≥90%". The page text at `report.py:1322`, and MIMAG itself, say ">90%". A
genome at exactly 90.0% is green today and medium under the standard. The
checkm2 colours move onto `completeness_band` and `contamination_band`, so the
colours and the tier cannot disagree again. SUMMARIES.md line 139 ("Green in
the report is >=90%") is our own description, not a quote, and changes with
them.

### 2. Readers shared by a section and a view

The checkm2 and bakta renderers each parse their file inline. The view needs
both parses, and copying them is how the view would drift from the sections.
Extract:

- `_read_checkm2(ctx) -> dict[str, tuple[float, float]]`: sample to
  (completeness, contamination), through `_sample_of`. `_section_checkm2`
  becomes a renderer over it.
- `_read_bakta(gff) -> Annotation`: one pass over the GFF3. It returns the
  feature-type counts the bakta section already shows, plus `RNAs` from the
  attributes. `_section_bakta` renders `counts`, and the view uses `rnas`.

There's no behaviour change, and it lands as its own commit. A report renders
each GFF3 twice, once per section. That's acceptable at this size, and a cache
is not worth a second concept.

### 3. `View`: a name that selects tools and adds a section

In `tools.py`, beside `Tool`:

```python
@dataclass(frozen=True)
class View:
    """A report section read from other tools' declared outputs.

    Not a tool: no command, environment, database or outputs, so no rule is
    generated for it and adding one re-runs nothing. Naming it in `--until`
    selects its `needs`, which is the whole of what a pseudo rule does.
    """
    name: str
    summary: str
    needs: tuple[str, ...]  # tool names; a view does not need a view
```

The `Registry` gains views, but iterating it still yields tools only:

- `Registry(tools, views=())`. A view whose name collides with a tool's, or
  whose `needs` names anything but a known tool, raises at construction.
- `expand(selected)` swaps each view name for its needs, keeps order and
  removes duplicates. An unknown name raises `UnknownName`, whose message
  lists every tool and view.
- `closure()` calls `expand()` first. **That one change is what makes the
  pseudo rule work.** The CLI, `snakefile.render`, `render_envs`,
  `databases()`, `completions()`, the report and the TUI all go through
  `closure()`, so all of them accept `mimag` with no edit of their own.
- `views_for(selected)` returns the views whose needs all lie in
  `closure(selected)`. With `selected=None` that is every view, so a plain
  `comparem2` renders the table too.
- `__iter__`, `__len__` and `__contains__` stay tools-only, on purpose.
  `len(CATALOGUE) == 14`, the eighteen rules, the six environments, the docs
  loops and the TUI's rows are unaffected. The TUI's
  `name not in CATALOGUE` test for database rows keeps working.

The view is declared in `catalogue.py`, beside the tools it reads:

```python
mimag = View(name="mimag", summary="The MIMAG quality tier of every genome.",
             needs=("checkm2", "bakta"))
CATALOGUE = Registry([...the fourteen...], views=[mimag])
```

### 4. The section

`render_report` renders the views before the tool loop. A view renders when
every one of its needs has `found[need].started`, the threshold sections
already use. Its rows are only the genomes with both inputs, and the rest are
marked by `_in_sample_order` and `_absent_note` as elsewhere. Small refactors
that come with it:

- `_about(tool)` reads only `tool.name`, so it becomes `_about(name)`.
- The heading, summary, about and body block written in the tool loop becomes
  `_section(name, summary, body)`, which both loops call.
- `SECTIONS` stays one dict keyed by name. A view has no fallback table, so a
  test requires every view to have an entry.
- The view's name joins `ran`, so `_methods` cites Bowers 2017 only when the
  table was shown. The "N of M tools produced output" line counts tools, as
  before.

The table has these columns: Genome, Tier, Short of high, Completeness,
Contamination, 23S, 16S, 5S, tRNA amino acids (`17 of 20`).

- rRNA cells read `yes`, `partial` or `absent`, never `—`, which already means
  "this tool produced nothing for this genome".
- The tier is coloured with the checkm2 section's three colours, and
  `no tier` gets a fourth.
- A sentence above the table counts the tiers, states the thresholds, and
  says that assembly-quality criteria are not assessed.

The checkm2 guidance line *"Green and green is not MIMAG high quality"* stays,
and adds that the MIMAG table at the top completes it when Bakta has run.

### 5. Guidance, citation, papers

- **`GUIDANCE["mimag"]`** is a full entry: blurb, method, reading and
  caveats. `citation` is a new `BOWERS` record. `also` is empty, because
  CheckM2 and Bakta are cited by their own sections.
- **Reading** explains Tier, Short of high, `partial`, how the 20 amino acids
  are counted (fMet, Ile2, SeC, Pyl, undetermined, pseudo), and `no tier`.
- **Caveats**, each labelled as either the paper's finding or our caution:
  - MIMAG is defined for SAGs and MAGs, so for an isolate the tier is an
    assembly check.
  - The assembly criteria are not assessed.
  - The paper's two tRNA phrasings differ, and this reads the text's.
  - The ≥10% reading is ours.
  - Short-read assemblies collapse rRNA operons. This is methodological
    caution, the same as the bakta guidance already gives.
  - CheckM2's own error, MAE 2.1±2.9% (already quoted), makes 89.5% and
    90.5% indistinguishable.
- **The 30–80% partial threshold** is a constant in Bakta's source, not a
  paper's finding. The sentence has to say so, and name the Bakta version it
  was read from.
- **`papers/tools.bib` and SUMMARIES.md** get a Bowers 2017 section with a
  *Quantitative record* of verbatim quotes, checked against the PDF, before any
  tier is rendered. `papers/README.md`'s table gets a row, if that table lists
  papers rather than tools.

### 6. CLI, TUI, docs generator

- **The CLI** validates `--until` once, right after parsing and before
  `--setup` (which also reads it). `UnknownName` becomes a `SystemExit` naming
  the valid names. **Today `--until bogus` ends in a `KeyError` traceback**
  (checked 2026-12-14). `--help` for `--until` changes to: "run only these
  tools and their dependencies; a view such as `mimag` selects the tools it
  reads".
- **The TUI** gets no row for a view. Its table already scrolls at 80x24, and
  a row that cannot run is a state it has no glyph for. `--tui --until mimag`
  seeds the selection with `CATALOGUE.expand(...)`, so checkm2 and bakta show
  as selected and toggling them behaves.
- **`docs/generate.py`:**
  - The analyses page gets a *Views* section after the summary table, with
    the name, the tools it selects, the blurb, the method and the reading.
  - The citation page includes Bowers.
  - `test_the_generated_docs_are_current` covers both.

## Order of work

One branch, six commits, each green on its own:

1. **Bands.** `mimag.py`'s bands, with the checkm2 colours and both prose
   strings on them. Also SUMMARIES.md line 139, and a DECISIONS entry for the
   comparator change, which is visible: exactly 90.0% turns amber. Report
   only, so nothing re-runs.
2. **Readers.** `_read_checkm2` and `_read_bakta`. No behaviour change.
3. **Views.** `View`, `Registry.expand`, `views_for`, `UnknownName`, the CLI
   error and the TUI seeding. Tested on a toy registry, with no view in the
   catalogue yet.
4. **Bowers 2017** in `papers/`, after gate G1.
5. **The `mimag` view:** catalogue entry, `classify`, renderer, guidance, the
   docs generator and the hand-written docs. Also DESIGN.md, CLAUDE.md and
   DECISIONS.md. After gate G2.
6. **STATUS.md**, and the example report re-rendered with `--report-only`
   over the showcase output. After G3 and G4.

## Gates before a tier is shown

- **G1. The paper.**
  - Bowers 2017's PDF, and both 2018 corrections, read for any change to
    the criteria.
  - The quotes above confirmed verbatim into SUMMARIES.md.
- **G2. Real Bakta output** from a pipeline run on bakta 1.12.x with the light
  database: 116_2, its duplicate, and the eight showcase genomes. Confirm:
  - `gene=rrs|rrl|rrf`;
  - `pseudo=True` on partial rRNAs;
  - the `amino_acid` values and their casing (fMet, Ile2, SeC);
  - `pseudogene=` on pseudo-tRNAs.

  The source was read on `main`, not the 1.12 tag. A trimmed real GFF3 becomes
  the test fixture, instead of one written from the source.
- **G3. The showcase.**
  - Rendered tiers match a hand reading of the eight genomes' GFF3s and
    CheckM2 table. Spseudo_IS7493 (3 rRNA, 41 tRNA) should be the one held
    back.
  - 116_2 and its duplicate get identical rows: the standing cross-check.
- **G4. Nothing re-runs.**
  - `--report-only` over an existing output directory renders the table.
  - `--dry-run` with the full catalogue over the same directory reports
    nothing to do. That proves no shell text changed.

## Tests

- **Registry:**
  - `closure(["mimag"])` gives checkm2 and bakta, in catalogue order.
  - A view name that collides, or that needs an unknown tool or a view,
    raises.
  - `len(CATALOGUE) == 14` still holds.
  - `views_for(None)` holds mimag, and `views_for(["checkm2"])` does not.
- **Snakefile:** `--until mimag` renders `rule all` over checkm2's and bakta's
  outputs, with exactly the `download_checkm2` and `download_bakta_light`
  rules, and no `rule mimag`. The eighteen-rule test is unchanged.
- **CLI:** `--until bogus` exits with a message listing the views, not a
  traceback.
- **`classify` at every boundary:**
  - completeness 90.0 is medium and 90.01 can be high; 50.0 is medium and
    49.99 is low;
  - contamination 4.99 can be high, 5.0 is medium at best, and 10.0 is
    `no tier`;
  - 17 against 18 amino acids;
  - a partial 16S is not high;
  - fMet plus Met counts once; SeC, an undetermined tRNA and a pseudo-tRNA
    each count zero.
- **Bands:** the checkm2 section colours exactly 90.0% amber.
- **Report:**
  - The mimag section is first when both inputs exist, and absent with only
    checkm2.
  - Partial bakta output marks the absent rows.
  - Bowers appears in Methods only when the table rendered.
  - `test_report_is_self_contained` still passes.
  - A test requires every view to have a renderer.
- **Guidance:** `set(GUIDANCE)` equals the tool names plus the view names.
- **Docs:** `test_hand_written_docs_name_real_tools_in_until_examples` accepts
  view names.
- **TUI:** `--until mimag` seeds `{"checkm2", "bakta"}`.

## Documentation that ships with it

| File | What changes |
|---|---|
| `docs/20 usage.md` | `--until mimag`, and what a view is |
| `docs/30 …` | regenerated: the Views section, Bowers in citations |
| `cli.py --help` | `--until` names views |
| DESIGN.md | *The report is the product*: views. *Rules*: "a view is not a tool", and "a threshold is defined once, with the comparator its source prints". The module map |
| DECISIONS.md | the five decisions above, and the 90.0% comparator change |
| CLAUDE.md | the architecture map (`mimag.py`, `View`), the test count, and "a view means `catalogue.py`, `guidance.py` and a renderer" |
| SUMMARIES.md, `tools.bib` | Bowers 2017; line 139's comparator |
| STATUS.md | G2 and G3, once run |

The README's tool count does not move.

## Not in this plan

- **Tier markers on other sections' rows**, such as the pangenome and
  biosynthesis grids, or a "no route in a low-quality genome" flag.
- **An expected core-recovery note** computed from CheckM2 completeness.
- **A per-genome overview of every tool.** It would be a second view, which is
  why the mechanism is general.
- **A machine-readable `mimag.tsv`.** It needs a rule, and decision 1 declined
  that.
- **Telling isolates from MAGs automatically.** The guidance says how to read
  the tier for each.

## Unverified

- That Bakta 1.12.x writes what `main` writes (G2).
- That the light database's rRNA calls match the full database's, beyond the
  counts already seen.
- The two 2018 corrections to Bowers 2017 (G1).
- Whether rendering each GFF3 twice is noticeable at a few hundred genomes. It
  has not been measured.

## Outcome

*Written as the work landed; completed by the last commit on the branch.*

**Order.** The papers commit went first rather than fourth, because gate G1
was done before any code was written, so the bands could cite Bowers directly.
Then the bands, the readers, the view mechanism and the `mimag` view, as
planned.

**Changes from the plan:**

- `mimag.py` exposes `completeness_band` and `contamination_band`, which
  return a `Tier`, instead of four predicates. The colours and `classify` both
  use them.
- The RNA parsing went into the readers commit, not the view's. `_read_bakta`
  reads the RNA genes in the same pass as the feature counts, and `RNAs` was
  needed to say what it returns.
- `no tier` is drawn in the same red as `low`, the red the checkm2 section has
  always drawn 10% contamination in, rather than a fourth colour.
- A CheckM2 row whose numbers do not parse, `nan` included, is now a genome
  with no result. The checkm2 section used to draw it as 0.0%.
- The report's own docstring used "view" for a rendered form. It now says
  "figure and table", so the word has one meaning in the package.
- **The table has no completeness or contamination column**, and the tier
  reads `high`, `medium`, `low` or `no tier`, with the summary line above
  spelling the tiers out. With both numbers and the full tier names, nine
  columns ran past the 944 px text column on a RefSeq-length genome name and
  hid the rRNA columns behind a scrollbar. Seen on the first real report, from
  the copy of `cm2-e2e/results_full` on thylakoid. Both numbers are the checkm2
  section's, from the same reader, and one that costs a genome its tier is
  quoted in the last column with the bound it misses. That column wraps, in
  the report's existing `.wrapcell`.

**The gates.**

- **G1:** Bowers 2017 read from the published PDF. Five quotes match
  `pdftotext` output, and the `≥` was checked on the rendered page. Neither
  correction touches the criteria.
- **G2:** Bakta's markers read from its 1.12.1 and 1.12.2 output on thylakoid.
  The test fixture is lines from that output.
- **G3:** the eight showcase genomes, run through `--until mimag`. They are
  all high-quality drafts, Spseudo_IS7493 included. The plan's expectation
  that it would be held back was wrong: one operon is enough, and 19 of 20
  amino acids clears 18.
- **G4:** `--report-only` over two older runs wrote only `report.html` among
  the results. The generated files match `master`.

An independent awk reading agrees with the table on all 19 genomes. STATUS.md
has the numbers.

**Not done:** the example report. It predates views, and the run behind it is
on GenomeDK, where `--report-only` would add the table without re-running
anything.
