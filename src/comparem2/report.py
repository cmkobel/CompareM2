"""The report.

Once the tools are commodity, this is the product — so it has four rules.

First, **every tool gets a section**. A generic table renderer means a tool
cannot silently produce nothing, which is how v2 ended up running antiSMASH,
InterProScan, IQ-TREE, FastTree and TreeCluster without displaying any of them.
A specific renderer is an improvement on the fallback, never a prerequisite.

Second, **sections appear only when their outputs exist**, so a partial run
still produces a readable document. The same rule holds one level down: a
per-genome table lists every genome and marks the ones a tool produced nothing
for, because a row that is simply absent reads as a genome that was never
submitted.

Third, **genomes are listed in one order everywhere** — the order they were
given on the command line. Tools emit their rows in whatever order suits them;
echoing that back means no two sections can be read across.

Fourth, **every figure and table has a form that survives 100 genomes**. A
numeric matrix is unreadable past about a dozen columns and a per-gene column
is unrenderable past a few thousand, so the matrix renderers switch to a
heatmap and the pangenome figure bins to sub-pixel columns. Nothing here may
scale as O(genomes x genes) in elements emitted.

Views (`tools.View`) come first. A view is a section read across other tools'
outputs rather than a tool's own, and it renders whenever every tool it reads
has produced something.

Output is one self-contained HTML file with no external assets, so it survives
being emailed, copied off a cluster, or opened offline.
"""

from __future__ import annotations

import csv
import html
import math
import re
from collections.abc import Mapping
from datetime import datetime, timezone
from itertools import count
from pathlib import Path
from typing import NamedTuple
from urllib.parse import quote

from . import __version__
# The panel is data the wrapper and the report have to agree on, so it lives in
# one place. Importable from here because `biosynthesis.py` keeps its `reframed`
# imports inside the functions that solve — this process has no solver.
from .biosynthesis import (ABSENT, COMPLETE, DE_NOVO, LB, NO_ROUTE, PANEL,
                           REFERENCE_MEDIA, UNIVERSE_CEILING, UPSTREAM)
from .guidance import GUIDANCE, citations
from .mimag import (HIGH_COMPLETENESS, HIGH_CONTAMINATION, MEDIUM_COMPLETENESS,
                    RNAs, RRNA, TIER_CONTAMINATION, TRNA_AMINO_ACIDS, Tier,
                    classify, completeness_band, contamination_band,
                    standard_amino_acid)
from .tools import (Completion, Context, Registry, Scope, Tool, View,
                    completions, counted)

# The width a figure is drawn at, in CSS pixels, and the width a designed table
# is meant to fit: what a laptop window leaves after the page's padding. It was
# the content column until the report stopped centring a 62rem body (see the
# CSS). Figures carry it as their `width` attribute and only ever scale down,
# so one SVG unit is one pixel at full size and a `font-size="12"` in a figure
# is the same size as 12px of body text. They used to be drawn 720 wide and
# scaled up by 1.31, which is why their labels came out larger than the prose.
WIDTH = 944

# The light-scheme accent ("Agar" green), as a literal for the places that
# cannot read `--accent`: the favicon, and figure fills that predate the
# property. It is not the "good" green of the quality columns (#2f855a), which
# is semantic and stays; the two sit 1.18:1 apart, so a status colour must
# never be drawn from this. The tree's cluster PALETTE is categorical, and
# keeps its own blue for the same reason in reverse.
ACCENT = "#1d7a3e"

# The CompareM2 mark: one circular chromosome assembled from three contigs of
# differing length, the wider break between last and first making it a C. Each
# arc is (start, end, solid?) in degrees clockwise from three o'clock, on a
# ring of radius 21 and stroke 10 centred in a 64-unit box, with round caps;
# the solid one takes the accent, the rest the tint. On the badge the ring is
# drawn at 0.8 so the panel keeps a margin.
#
# The geometry is duplicated from `docs/assets/logo/make_logo.py`, which renders
# the same shape to the files the documentation uses. It is copied rather than
# imported or read because `docs/` is not in the package — `plasmids.zip` is the
# only non-Python file that ships — and drawing it in Python keeps that true.
MARK_ARCS = ((50, 158, True), (200, 252, False), (294, 320, False))


def _arc(a0: float, a1: float, r: float = 21) -> str:
    def at(a: float) -> tuple[float, float]:
        t = math.radians(a)
        return 32 + r * math.cos(t), 32 + r * math.sin(t)
    (x0, y0), (x1, y1) = at(a0), at(a1)
    large = 1 if (a1 - a0) % 360 > 180 else 0
    return f"M{x0:.2f} {y0:.2f} A{r} {r} 0 {large} 1 {x1:.2f} {y1:.2f}"


def _mark(accent: str, tint: str, *, panel: str | None = None, cls: str = "") -> str:
    """The mark as inline SVG. `accent`/`tint` may be CSS `var()` references."""
    arcs = "".join(
        f'<path d="{_arc(a0, a1)}" fill="none" stroke="{accent if solid else tint}" '
        f'stroke-width="10" stroke-linecap="round"/>'
        for a0, a1, solid in MARK_ARCS)
    if panel:
        arcs = (f'<rect width="64" height="64" rx="14" fill="{panel}"/>'
                f'<g transform="translate(32 32) scale(.8) translate(-32 -32)">{arcs}</g>')
    attr = f' class="{cls}"' if cls else ""
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 64 64"'
            f'{attr} aria-hidden="true">{arcs}</svg>')


# The favicon is the badge variant — the mark on its own blue panel — because at
# 16 px a transparent mark on browser chrome is a faint ring of unknown
# colour. Its colours are literals, not `var()`: a data URI is a separate
# document and does not see the page's custom properties, which is also why it
# cannot follow the reader's colour scheme. Safari may ignore an SVG favicon
# and fall back to its own default. Inline, so the report stays one file.
FAVICON = "data:image/svg+xml," + quote(
    _mark("#ffffff", "#b6ecc3", panel=ACCENT), safe="/:=")

CSS = """
:root { --fg:#1a1a1a; --mut:#666; --line:#e3e3e3; --accent:#1d7a3e; --bg:#fff;
        --tint:#7ccf8f; --measure:40em; --column:59rem; }
@media (prefers-color-scheme: dark) {
  :root { --fg:#e8e8e8; --mut:#9a9a9a; --line:#333; --accent:#6fdc8c; --bg:#161616;
          --tint:#2a8a4a; }
}
* { box-sizing: border-box; }
/* Left-aligned and uncapped, so a wide table uses the window before it
   scrolls. The body was a centred 62rem block: a table wider than 944px
   scrolled inside it with half a wide screen empty either side, and the
   columns it hid were the ones at the right, which in the shared gene content
   table was the share itself. A scrollbar at the foot of a tall table, hidden
   until used on macOS, is easy to miss. Prose keeps its own measure below,
   and figures their drawn width (`WIDTH`), so only tables gain. */
body { font: 15px/1.6 -apple-system, BlinkMacSystemFont, "Segoe UI", system-ui, sans-serif;
       color: var(--fg); background: var(--bg); margin: 0;
       padding: 3rem clamp(1.5rem, 5vw, 4rem); }

/* Prose is capped at a readable measure while tables and figures keep the full
   width. The body used to be a single 62rem block, which set every sentence at
   a median of 105 characters — around 1.5x the width at which a line is
   comfortable to track back from. Measured in em rather than rem so the cap
   resolves against each element's own size: at a fixed pixel width the .85rem
   citations ran 20 characters longer per line than the body text. */
p, dl, ul, ol { max-width: var(--measure); }

h1 { font-size: 1.75rem; margin: 0 0 .25rem; letter-spacing: -.02em; }
/* The mark sits on the run's own title, which is the only place the report is
   branded: the version and the command are in .meta below it. Sized in em so
   it tracks the heading, and nudged off the baseline to sit optically centred
   on the cap height rather than hanging below it. `display` and `margin` are
   overrides, not decoration — every other svg here is a full-width figure, so
   the rule below sets `display:block`, which puts the mark on its own line. */
h1 .mark { display: inline-block; width: 1.05em; height: 1.05em;
           vertical-align: -.14em; margin: 0 .42em 0 0; }
h2 { font-size: 1.15rem; margin: 3rem 0 .2rem; letter-spacing: -.01em;
     scroll-margin-top: 1rem; }
h3 { font-size: .82rem; margin: 1.9rem 0 .5rem; color: var(--mut);
     text-transform: uppercase; letter-spacing: .05em; font-weight: 600; }
.dots { font-family: ui-monospace, SFMono-Regular, Menlo, monospace;
        letter-spacing: .18em; white-space: nowrap; }
code { font-family: ui-monospace, SFMono-Regular, Menlo, monospace; font-size: .9em; }
.sub { color: var(--mut); margin: 0 0 .15rem; }
.meta { color: var(--mut); margin: 0 0 1.4rem; font-size: .82rem; }
.summary { color: var(--mut); margin: 0 0 .9rem; font-size: .93rem; }
.note { color: var(--mut); font-size: .82rem; margin: .5rem 0 0; }

/* One line per section, so a 13-section document that runs several screens
   deep can be entered anywhere and linked to by section. */
/* Capped at the figure width rather than the prose measure: it is a row of
   links, not a paragraph, but across a whole wide screen it is one long line. */
nav.toc { margin: 0 0 1rem; font-size: .84rem; line-height: 1.9;
          max-width: var(--column); }
nav.toc a { color: var(--accent); text-decoration: none; }
nav.toc a:hover { text-decoration: underline; }
nav.toc .sep { color: var(--line); margin: 0 .2rem; }

/* Tables size to their contents. At width:100% a four-column table spread its
   values across the full column, which put a genome name and its value 700px
   apart with nothing in between. */
.scroll { overflow-x: auto; max-width: 100%; margin: .1rem 0; }
table { border-collapse: collapse; width: auto; max-width: 100%;
        font-size: .87rem; font-variant-numeric: tabular-nums; }
th, td { text-align: left; padding: .4rem .8rem; border-bottom: 1px solid var(--line);
         white-space: nowrap; }
th:first-child, td:first-child { padding-left: 0; }
th:last-child, td:last-child { padding-right: 0; }
/* Except where the cell is shaded: trimming the padding off a background makes
   the last column's numbers look clipped by their own colour. */
table.matrix td:last-child { padding-right: .8rem; }
/* No text-transform: these headers are sometimes the tool's own column names,
   and matrix row labels are genome names. Uppercasing data turned
   `116_2_duplicate` into `116_2_DUPLICATE`, a label that no longer matched the
   name the same genome carried three sections earlier. */
thead th { font-weight: 600; color: var(--mut); font-size: .8rem; letter-spacing: .03em; }
tbody th { font-weight: 500; }
th.n, td.n { text-align: right; }
/* Matrix shading. The ramp lives here rather than baked into each cell so the
   two colour schemes can have different ones — an alpha that reads as a faint
   tint over white is nothing over #161616. The floor cell used to sit at a
   contrast ratio of 1.067 against the dark page, where 1.0 is literally
   indistinguishable; it is 1.115 now, matching light mode's 1.114. Both ramps
   span the same range (top ~2.3 against the background) and every shade stays
   above 4.5:1 against the text printed on it — the binding constraint is amber
   at full shade in dark, which is why the span is .58 and not more. */
:root { --shade-floor:.08; --shade-span:.50; }
@media (prefers-color-scheme: dark) { :root { --shade-floor:.13; --shade-span:.58; } }
.s0{--shade:0} .s1{--shade:.125} .s2{--shade:.25} .s3{--shade:.375} .s4{--shade:.5}
.s5{--shade:.625} .s6{--shade:.75} .s7{--shade:.875} .s8{--shade:1}
td.shade { background: rgba(var(--rgb),
           calc(var(--shade-floor) + var(--shade-span) * var(--shade))); }
path.shade { fill-opacity: calc(var(--shade-floor) + var(--shade-span) * var(--shade)); }
stop.shade { stop-opacity: calc(var(--shade-floor) + var(--shade-span) * var(--shade)); }

/* Cells in a table the report did not design: one long value must not set the
   column width for the whole table. Hovering gives the full text. */
table.clip td, table.clip th { max-width: 28ch; overflow: hidden;
                               text-overflow: ellipsis; }
/* An inline-block inside a nowrap cell gets its own wrapping context, which is
   how the one prose-shaped column in the report (mlst's allele list) wraps
   without letting every numeric column wrap too. */
.wrapcell { display: inline-block; white-space: normal; max-width: 26rem;
            vertical-align: top; }
pre { background: color-mix(in srgb, var(--fg) 5%, transparent); padding: .8rem;
      border-radius: 6px; overflow-x: auto; font-size: .8rem; max-width: var(--column); }
.missing { color: var(--mut); font-style: italic; }
svg { max-width: 100%; height: auto; display: block; margin: .2rem 0 .4rem; }
/* Figures are laid out against measured glyph widths for this stack, so they
   have to be drawn in it — an SVG <text> otherwise falls back to the browser
   default sans and every computed gutter is wrong. */
svg text { font-family: inherit; }
footer { margin-top: 4rem; color: var(--mut); font-size: .8rem; max-width: var(--column);
         border-top: 1px solid var(--line); padding-top: 1rem; }

/* The explanatory block. Collapsed by default: someone who already knows the
   tools should not have to scroll past a page of prose to reach their data,
   and someone who does not needs it one click away rather than in a manual. */
details.about { margin: .3rem 0 1.2rem; font-size: .88rem; }
details.about > summary { cursor: pointer; color: var(--accent); font-size: .82rem;
    text-transform: uppercase; letter-spacing: .04em; font-weight: 600;
    list-style: none; padding: .2rem 0; }
details.about > summary::-webkit-details-marker { display: none; }
/* Literal glyphs, not CSS escapes: in `content: "\\25B8 "` the trailing space
   terminates the hex escape instead of being part of the string, which ran the
   marker straight into the word after it. */
details.about > summary::before { content: "▸ "; }
details.about[open] > summary::before { content: "▾ "; }
details.about > div { border-left: 2px solid var(--line); padding: .1rem 0 .1rem 1rem;
    margin-top: .5rem; }
details.about p { margin: .55rem 0; }
details.about .method { color: var(--mut); }
/* h4, not h3: these label a panel that is itself subordinate to the section,
   and h3 is the section's own subheading level. */
details.about h4 { font-size: .78rem; margin: 1.5rem 0 .4rem; color: var(--mut);
    text-transform: uppercase; letter-spacing: .05em; font-weight: 600; }
details.about dl { margin: .55rem 0; }
details.about dt { font-weight: 600; margin-top: .7rem; font-size: .84rem; }
details.about dd { margin: .15rem 0 0; color: var(--mut); max-width: var(--measure); }
details.about ul { margin: .35rem 0; padding-left: 1.1rem; color: var(--mut); }
details.about li { margin: .3rem 0; }
details.about .cite { font-size: .82rem; color: var(--mut); margin-top: .9rem; }
a { color: var(--accent); }
.refs { font-size: .85rem; }
.refs li { margin: .5rem 0; }
.refs .aside { color: var(--mut); font-style: italic; }
"""


def _read_tsv(path: Path, limit: int | None = None) -> list[list[str]]:
    with path.open() as fh:
        rows = [r for r in csv.reader(fh, delimiter="\t") if r]
    return rows[:limit] if limit else rows


def _scroll(table: str) -> str:
    """Wrap a table so an over-wide one scrolls instead of overflowing the page.

    The amrfinder matrix used to run 1,713px wide inside a 992px column because
    one resistance class is named `Lincosamide/Macrolide/Streptogramin`, pushing
    a horizontal scrollbar onto the whole document.
    """
    return f'<div class="scroll">{table}</div>'


# How wide a cell may get in a table the report did not design. A tool without
# a renderer can emit anything: GTDB-Tk's summary is twenty columns, four of
# them a seven-rank taxonomy string, and one long cell sets its column's width
# — 6,161px of table inside a 944px scroll strip. Clipping keeps every column
# reachable and the scroll finite, and the full value stays in the title.
_UNDESIGNED_CELL_CHARS = 28


def _table(rows: list[list[str]], header: list[str] | None = None,
           clip: bool = False) -> str:
    if not rows:
        return '<p class="missing">No rows.</p>'
    head = header or rows[0]
    body = rows if header else rows[1:]
    # A header sits over its column, so it takes the column's alignment. These
    # used to be left-aligned over right-aligned numbers, which put `CONTIGS`
    # 193px to the left of every value beneath it.
    #
    # Column 0 is exempt: in every table here it is an identifier — a genome, a
    # partition, a cluster number — and an identifier that happens to parse as a
    # number is still an identifier, not a quantity to line up the decimal of.
    numeric = {
        i for i in range(1, len(head))
        if body and all(_numeric(r[i]) for r in body if len(r) > i and r[i] not in _ABSENT)
        and any(_numeric(r[i]) for r in body if len(r) > i)
    }
    def full(text: str) -> str:
        """A title carrying the whole value, for a cell the CSS will clip."""
        return f' title="{html.escape(text)}"' if clip and len(text) > _UNDESIGNED_CELL_CHARS else ""

    cells = "".join(
        f'<th class="n"{full(c)}>{html.escape(c)}</th>' if i in numeric
        else f"<th{full(c)}>{html.escape(c)}</th>"
        for i, c in enumerate(head)
    )
    opening = '<table class="clip">' if clip else "<table>"
    out = [f"{opening}<thead><tr>{cells}</tr></thead><tbody>"]
    for row in body:
        tds = "".join(
            f'<td class="n"{full(c)}>{html.escape(c)}</td>'
            if i in numeric or (i and _numeric(c))
            else f"<td{full(c)}>{html.escape(c)}</td>"
            for i, c in enumerate(row)
        )
        out.append(f"<tr>{tds}</tr>")
    out.append("</tbody></table>")
    return _scroll("".join(out))


# What counts as a number *for display purposes* — i.e. what should be
# right-aligned in a table. `float()` is the wrong test in both directions:
# it rejects "2,091" (so formatted numbers ended up left-aligned) and accepts
# "116_2" (Python allows underscores in numeric literals), which right-aligned
# a sample name as though it were 1162.
_NUMBER = re.compile(r"^[-+]?(\d{1,3}(,\d{3})+|\d+)(\.\d+)?%?$")

# What a cell holds when the tool produced nothing for that genome. Kept out of
# the numeric-column test so one absent genome does not left-align a column of
# numbers.
_ABSENT = {"—", "·"}


def _numeric(value: str) -> bool:
    return bool(_NUMBER.match(value.strip()))


def _raw_table(rows: list[list[str]], header: list[str],
               numeric_columns: set[int] | None = None) -> str:
    """A table whose cells already contain markup.

    `_table` escapes everything, which is right for values read out of a tool's
    output. This variant is for cells the report itself builds — bars, dots —
    so callers must escape any tool-derived text they embed.
    """
    numeric_columns = numeric_columns or set()
    cells = "".join(
        f'<th class="n">{html.escape(c)}</th>' if i in numeric_columns
        else f"<th>{html.escape(c)}</th>"
        for i, c in enumerate(header)
    )
    out = [f"<table><thead><tr>{cells}</tr></thead><tbody>"]
    for row in rows:
        tds = "".join(
            f'<td class="n">{c}</td>' if i in numeric_columns else f"<td>{c}</td>"
            for i, c in enumerate(row)
        )
        out.append(f"<tr>{tds}</tr>")
    out.append("</tbody></table>")
    return _scroll("".join(out))


# --- ordering ------------------------------------------------------
# Genomes appear in input order in every section. Tools emit rows in whatever
# order suits them — mlst by scheme, snp-dists by its own matrix, TreeCluster
# by cluster — and echoing that back meant five different row orders across
# eleven tables in a four-genome report.


def _in_sample_order(found: dict[str, list[str]], samples: tuple[str, ...],
                     columns: int, absent_cell: str = "—"
                     ) -> tuple[list[list[str]], int]:
    """Rows for every sample, in input order, with the absent ones marked.

    Returns the rows and how many samples the tool produced nothing for. A
    genome that a tool skipped used to vanish from its table, so a reader
    comparing four genomes saw three rows and no indication why. `absent_cell`
    is the filler: plain for `_table`, which escapes, and markup for
    `_raw_table`, which does not.
    """
    rows: list[list[str]] = []
    absent = 0
    for sample in samples:
        row = found.get(sample)
        if row is None:
            rows.append([sample, *[absent_cell] * (columns - 1)])
            absent += 1
        else:
            rows.append(row)
    for name, row in found.items():  # anything the tool named that we did not submit
        if name not in samples:
            rows.append(row)
    return rows, absent


def _absent_note(count: int, total: int) -> str:
    if not count:
        return ""
    # The noun agrees with the total, not the count: "1 of 3 genomes".
    word = "genome" if total == 1 else "genomes"
    return (f'<p class="note">{count} of {total} {word} produced no output for '
            "this tool; those rows are marked —.</p>")


# --- tool-specific sections ----------------------------------------
# Anything without an entry here falls back to a plain table of its output.


# Viridis, sampled at nine stops and interpolated. Hardcoded because importing
# matplotlib to obtain nine colours would cost more than every analysis tool in
# the pipeline combined.
VIRIDIS = ["#440154", "#482777", "#3f4a8a", "#31678e", "#26838f",
           "#1f9d8a", "#6cce5a", "#b6de2b", "#fee825"]


def viridis(fraction: float) -> str:
    """Colour for a value in [0, 1], linearly interpolated between stops."""
    f = max(0.0, min(1.0, fraction)) * (len(VIRIDIS) - 1)
    i = min(int(f), len(VIRIDIS) - 2)
    t = f - i
    a, b = VIRIDIS[i], VIRIDIS[i + 1]
    channels = (
        round(int(a[1 + 2 * k:3 + 2 * k], 16) * (1 - t)
              + int(b[1 + 2 * k:3 + 2 * k], 16) * t)
        for k in range(3)
    )
    return "#" + "".join(f"{c:02x}" for c in channels)


_ids = count()


def _gid(prefix: str) -> str:
    """A document-unique id, for SVG gradients and their `url(#...)` refs."""
    return f"{prefix}{next(_ids)}"


# Glyph widths in em for the body font stack, measured once with
# `CanvasRenderingContext2D.measureText` at 100px and grouped to the nearest
# 0.02 em — a third of a pixel at the sizes figures use. Figures set
# `font-family: inherit` so they are drawn in the font these describe.
#
# They are metrics for one resolution of that stack, `-apple-system` on macOS;
# a reader on Linux gets DejaVu Sans and slightly different numbers. That is
# why `_text_width` adds slack and why every gutter computed from it is a
# minimum rather than an exact fit.
_EM: dict[str, float] = {}
for _width, _chars in (
    (0.21, " ,.:;ijl|I"),
    (0.27, "!'"),
    (0.28, "/\\"),
    (0.31, "frt"),
    (0.32, "()[]{}"),
    (0.40, '"*'),
    (0.44, "1-"),
    (0.47, "sxz"),
    (0.49, "?Jkvy"),
    (0.50, "`ac"),
    (0.51, "e"),
    (0.53, "L_nuF"),
    (0.55, "7bdghpqoE"),
    (0.59, "2357PSRT"),
    (0.60, "0489BK#$+<=>^~"),
    (0.62, "69AVXYZ"),
    (0.68, "CD&"),
    (0.70, "GHNU"),
    (0.73, "OQw"),
    (0.81, "%m"),
    (0.85, "M@"),
    (0.92, "W"),
):
    for _c in _chars:
        _EM[_c] = _width
_DEFAULT_EM = 0.60  # anything outside printable ASCII


def _text_width(text: str, size: float) -> float:
    """Rendered width of `text` at `size`, in user units.

    The per-character term is not slack: at the sizes figures use, glyph
    advances are quantised and come out consistently wider than the linear
    scale from the 100px metrics — by 0.3 to 0.8px per character across the
    strings this was checked against. Summing the em table alone under-measured
    a genome label by 6%, which is what pushed the leftmost name in the contig
    figure two pixels outside its own viewBox. The 3% on top is the slack.
    """
    ems = sum(_EM.get(ch, _DEFAULT_EM) for ch in text)
    return (ems * size + 0.55 * len(text)) * 1.03


def _clamp(value: float, low: float, high: float) -> float:
    return max(low, min(high, value))


def _svg(body: str, width: int, height: float, label: str) -> str:
    return (f'<svg viewBox="0 0 {width} {height:.0f}" width="{width}" '
            f'height="{height:.0f}" role="img" aria-label="{html.escape(label)}">'
            f"{body}</svg>")


def _bp(value: float) -> str:
    if value >= 1e6:
        return f"{value / 1e6:.3g} Mb"
    if value >= 1e3:
        return f"{value / 1e3:.3g} kb"
    return f"{value:.0f}"


def _ticks(maximum: float, target: int = 4) -> list[float]:
    """Round tick positions at or below `maximum`.

    Quartering the largest genome gives labels like `819.114 kb`. Steps are
    picked from 1/2/2.5/5 x 10^k instead, so the axis reads 0, 1 Mb, 2 Mb, 3 Mb.
    """
    if maximum <= 0:
        return [0.0]

    rough = maximum / max(target, 1)
    magnitude = 10 ** math.floor(math.log10(rough))
    for multiple in (1, 2, 2.5, 5, 10):
        step = multiple * magnitude
        if rough <= step:
            break
    out, value = [], 0.0
    while value <= maximum + step * 1e-9:
        out.append(value)
        value += step
    return out


# One rect per fasta record is right for four genomes and is 20,000 elements
# for a hundred draft assemblies. Past this budget the smallest records in each
# genome are merged into one trailing segment, which keeps their total length
# and mean GC on the figure and their exact count in the table beneath it.
_CONTIG_RECT_BUDGET = 3000


def _merge_tail(contigs: list[tuple[int, float]], keep: int
                ) -> tuple[list[tuple[int, float]], int]:
    """The `keep - 1` longest records in file order, plus the rest as one segment.

    The kept records stay where they sit in the file, which is the whole point
    of the figure; the merged segment is a documented departure appended at the
    end, carrying the combined length and length-weighted mean GC of everything
    too small to draw.
    """
    if len(contigs) <= keep:
        return contigs, 0
    cutoff = sorted((length for length, _ in contigs), reverse=True)[keep - 2]
    kept: list[tuple[int, float]] = []
    rest: list[tuple[int, float]] = []
    for record in contigs:
        if record[0] >= cutoff and len(kept) < keep - 1:
            kept.append(record)
        else:
            rest.append(record)
    total = sum(length for length, _ in rest)
    mean_gc = (sum(gc * length for length, gc in rest) / total) if total else 0.0
    return [*kept, (total, mean_gc)], len(rest)


def draw_contigs(rows: list[tuple[str, float, list[tuple[int, float]]]],
                 width: int = WIDTH) -> str:
    """Contig sizes per genome, coloured by GC content.

    One row per genome, one rect per fasta record, width proportional to the
    record's length and fill given by its GC. Ported from v2's
    `sequence_lengths` figure, which is the fastest way to see a fragmented
    assembly, an outsized genome, or a contig whose GC does not match its
    neighbours.
    """
    if not rows:
        return '<p class="missing">No contigs.</p>'

    n = len(rows)
    row_h = _clamp(round(1600 / n), 8, 18)
    font = _clamp(row_h - 4, 7, 11)
    label_room = min(
        max(_text_width(f"{s} ({gc:.1f}%)", font) for s, gc, _ in rows) + 10,
        width * 0.42,
    )
    longest = max(sum(l for l, _ in contigs) for _, _, contigs in rows) or 1
    gcs = [gc for _, _, contigs in rows for _, gc in contigs]
    lo, hi = (min(gcs), max(gcs)) if gcs else (0.0, 1.0)
    if hi - lo < 1e-9:
        lo, hi = lo - 1, hi + 1

    # Gutter for the colour key: the gap before the bar, the bar, and whichever
    # is wider of its tick labels and the "GC%" caption beneath it. Guessing a
    # constant here clipped the top tick of a two-digit scale.
    legend_gap, legend_bar, tick_gap = 20.0, 11.0, 5.0
    ticks = [f"{value:.0f}" for value in (lo, (lo + hi) / 2, hi)]
    legend_room = max(
        legend_gap + legend_bar + tick_gap + max(_text_width(t, 10) for t in ticks),
        legend_gap + _text_width("GC%", 10),
    ) + 4
    span = width - label_room - legend_room

    budget = max(20, _CONTIG_RECT_BUDGET // n)
    axis_h = 30
    height = n * row_h + axis_h + 8
    parts: list[str] = []
    merged = 0

    for i, (sample, overall_gc, contigs) in enumerate(rows):
        y = i * row_h
        parts.append(
            f'<text x="{label_room - 8:.1f}" y="{y + row_h / 2 + font / 3:.1f}" '
            f'text-anchor="end" font-size="{font:.0f}" fill="currentColor">'
            f"{html.escape(sample)} ({overall_gc:.1f}%)</text>"
        )
        drawn, folded = _merge_tail(contigs, budget)
        merged += folded
        x = float(label_room)
        for length, gc in drawn:
            w = span * length / longest
            parts.append(
                f'<rect x="{x:.2f}" y="{y + 2:.1f}" width="{max(w, 0.4):.2f}" '
                f'height="{row_h - 4:.1f}" fill="{viridis((gc - lo) / (hi - lo))}">'
                f"<title>{html.escape(sample)}: {length:,} bp, {gc:.1f}% GC</title>"
                "</rect>"
            )
            x += w

    # x axis
    base = n * row_h + 4
    parts.append(
        f'<line x1="{label_room:.1f}" y1="{base:.1f}" x2="{label_room + span:.1f}" '
        f'y2="{base:.1f}" stroke="currentColor" stroke-opacity="0.35"/>'
    )
    for value in _ticks(longest):
        x = label_room + span * value / longest
        parts.append(
            f'<line x1="{x:.1f}" y1="{base:.1f}" x2="{x:.1f}" y2="{base + 4:.1f}" '
            'stroke="currentColor" stroke-opacity="0.35"/>'
        )
        parts.append(
            f'<text x="{x:.1f}" y="{base + 16:.1f}" text-anchor="middle" font-size="10" '
            f'fill="currentColor" fill-opacity="0.7">{_bp(value)}</text>'
        )

    # GC legend
    gid = _gid("gc")
    lx = label_room + span + legend_gap
    ly = 4
    lh = min(n * row_h - 8, 150)
    parts.append(
        f'<defs><linearGradient id="{gid}" x1="0" y1="1" x2="0" y2="0">'
        + "".join(
            f'<stop offset="{j / (len(VIRIDIS) - 1):.3f}" stop-color="{c}"/>'
            for j, c in enumerate(VIRIDIS)
        )
        + "</linearGradient></defs>"
    )
    parts.append(
        f'<rect x="{lx:.1f}" y="{ly}" width="{legend_bar:.0f}" height="{lh:.1f}" '
        f'fill="url(#{gid})"/>'
    )
    for frac, text in zip((0.0, 0.5, 1.0), ticks):
        y = ly + lh - lh * frac
        parts.append(
            f'<text x="{lx + legend_bar + tick_gap:.1f}" y="{y + 3.5:.1f}" '
            f'font-size="10" fill="currentColor" fill-opacity="0.7">{text}</text>'
        )
    parts.append(
        f'<text x="{lx:.1f}" y="{ly + lh + 14:.1f}" font-size="10" fill="currentColor" '
        'fill-opacity="0.7">GC%</text>'
    )

    svg = _svg("".join(parts), width, height,
               "contig sizes coloured by GC content")
    if merged:
        svg += (f'<p class="note">The smallest records are folded into one '
                f"trailing segment per genome — {merged:,} in total — carrying "
                "their combined length and mean GC. Exact counts are in the "
                "table below.</p>")
    return svg


class _Node:
    __slots__ = ("name", "length", "children", "x", "y")

    def __init__(self, name: str = "", length: float = 0.0) -> None:
        self.name = name
        self.length = length
        self.children: list[_Node] = []
        self.x = 0.0
        self.y = 0.0


def parse_newick(text: str) -> _Node:
    """Parse a newick string into a tree.

    Deliberately dependency-free: pulling in a phylogenetics library to draw a
    tree would undo the install-weight discipline the whole redesign is about.
    """
    pos = 0

    def parse_node() -> _Node:
        nonlocal pos
        node = _Node()
        if text[pos] == "(":
            pos += 1
            while True:
                node.children.append(parse_node())
                if text[pos] == ",":
                    pos += 1
                    continue
                if text[pos] == ")":
                    pos += 1
                break
        start = pos
        # Stop at structural characters only. `:` must NOT be here — it
        # separates the label from its branch length and belongs to the label.
        while pos < len(text) and text[pos] not in ",);":
            pos += 1
        label = text[start:pos]
        if ":" in label:
            name, _, length = label.partition(":")
            node.name = name.strip("'\"")
            try:
                node.length = float(length)
            except ValueError:
                node.length = 0.0
        else:
            node.name = label.strip("'\"")
        return node

    return parse_node()


def _leaves(node: _Node) -> list[_Node]:
    return [node] if not node.children else [x for c in node.children for x in _leaves(c)]


PALETTE = ["#2b6cb0", "#b7791f", "#2f855a", "#9b2c2c", "#6b46c1", "#0987a0", "#b83280",
           "#3182ce", "#975a16", "#276749", "#742a2a", "#553c9a", "#086f83", "#97266d"]


def draw_tree(root: _Node, clusters: dict[str, str] | None = None,
              width: int = WIDTH) -> str:
    """A rectangular phylogram as inline SVG."""
    leaves = _leaves(root)
    n = len(leaves)
    row = _clamp(round(1700 / max(n, 1)), 11, 26)
    font = _clamp(row - 5, 8, 13)

    for i, leaf in enumerate(leaves):
        leaf.y = i * row + row / 2

    def place(node: _Node, x: float) -> float:
        node.x = x + node.length
        if node.children:
            for child in node.children:
                place(child, node.x)
            node.y = (node.children[0].y + node.children[-1].y) / 2
        return node.x

    place(root, 0.0)
    depth = max(n.x for n in _walk(root)) or 1.0

    colours: dict[str, str] = {}
    if clusters:
        for name in sorted(set(clusters.values())):
            colours[name] = PALETTE[len(colours) % len(PALETTE)]

    def label_of(leaf: _Node) -> str:
        cluster = (clusters or {}).get(leaf.name)
        return f"{leaf.name} · {cluster}" if cluster else leaf.name

    # Measured, not reserved: a constant 260-unit gutter left 30% of the figure
    # blank for labels like `116_2` and would have clipped a long strain name.
    label_room = min(
        max((_text_width(label_of(leaf), font) for leaf in leaves), default=0) + 12,
        width * 0.5,
    )
    scale = (width - label_room) / depth

    parts: list[str] = []
    for node in _walk(root):
        px = (node.x - node.length) * scale
        parts.append(
            f'<path d="M{px:.1f},{node.y:.1f} H{node.x * scale:.1f}" '
            'fill="none" stroke="currentColor" stroke-width="1.4"/>'
        )
        if node.children:
            top, bottom = node.children[0].y, node.children[-1].y
            parts.append(
                f'<path d="M{node.x * scale:.1f},{top:.1f} V{bottom:.1f}" '
                'fill="none" stroke="currentColor" stroke-width="1.4"/>'
            )
        elif node.name:
            cluster = (clusters or {}).get(node.name)
            fill = colours.get(cluster, "currentColor") if cluster else "currentColor"
            tag = f" · {html.escape(cluster)}" if cluster else ""
            parts.append(
                f'<text x="{node.x * scale + 8:.1f}" y="{node.y + font / 3:.1f}" '
                f'font-size="{font:.0f}" fill="{fill}">'
                f"{html.escape(node.name)}{tag}</text>"
            )

    return _svg("".join(parts), width, n * row + row / 2, "phylogenetic tree")


def _walk(node: _Node):
    yield node
    for child in node.children:
        yield from _walk(child)


def _clusters(workdir: Path) -> dict[str, str]:
    """TreeCluster assignments, when they exist, keyed by sample name."""
    path = workdir / "treecluster" / "treecluster.tsv"
    if not path.exists():
        return {}
    rows = _read_tsv(path)
    return {r[0]: r[1] for r in rows[1:] if len(r) >= 2}


def _section_tree(tool: Tool, ctx: Context, workdir: Path) -> str:
    """Render whichever newick this tool declares — not a hardcoded path.

    Both mashtree and fasttree produce a newick, so the renderer takes the path
    from the tool's own `outputs`, which is what the contract is for.
    """
    newicks = [p for p in tool.outputs(ctx) if p.suffix == ".newick"]
    path = newicks[0] if newicks else None
    if path is None or not path.exists():
        return '<p class="missing">No tree.</p>'
    text = path.read_text().strip()
    try:
        svg = draw_tree(parse_newick(text), _clusters(workdir))
    except (IndexError, ValueError):
        # A malformed tree should degrade to the newick, not lose the section.
        return f"<pre>{html.escape(text)}</pre>"
    note = ""
    if _clusters(workdir):
        note = '<p class="summary">Leaves coloured by TreeCluster assignment.</p>'
    return note + svg


def _sample_of(value: str, samples: tuple[str, ...]) -> str:
    """Map a tool's file-path column back to a sample name.

    Tools that take file paths echo them back verbatim, which makes for an
    unreadable report. Inputs are canonicalised to samples/<name>/<name>.fna,
    so the stem is the sample name.
    """
    stem = Path(value).stem
    return stem if stem in samples else value


def _section_seqkit(tool: Tool, ctx: Context, workdir: Path) -> str:
    """Contig sizes coloured by GC, plus the statistics derived from them."""
    found: dict[str, list[str]] = {}
    figure_rows: list[tuple[str, float, list[tuple[int, float]]]] = []

    for sample in ctx.samples:
        path = ctx.sample_out(sample, "seqkit", "contigs.tsv")
        if not path.exists():
            continue
        # Kept in file order, so the figure shows each fasta record where it
        # actually sits rather than an ordering the report invented.
        contigs = [
            (int(float(rec[1])), float(rec[2]))
            for rec in _read_tsv(path)
            if len(rec) >= 3 and _numeric(rec[1]) and _numeric(rec[2])
        ]
        if not contigs:
            continue

        total = sum(length for length, _ in contigs)
        mean_gc = (sum(gc * length for length, gc in contigs) / total) if total else 0.0
        figure_rows.append((sample, mean_gc, contigs))

        lengths = sorted((length for length, _ in contigs), reverse=True)
        run, n50 = 0, lengths[-1]
        for length in lengths:
            run += length
            if run >= total / 2:
                n50 = length
                break
        found[sample] = [sample, f"{len(lengths)}", f"{total:,}", f"{lengths[0]:,}",
                         f"{n50:,}", f"{mean_gc:.1f}"]

    if not found:
        return '<p class="missing">No data.</p>'

    rows, absent = _in_sample_order(found, ctx.samples, 6)
    return (
        '<p class="summary">Each bar is one genome, each segment one fasta '
        "record, sized by length and coloured by its GC content. Hover a "
        "segment for its length.</p>"
        + draw_contigs(figure_rows)
        + "<h3>Assembly statistics</h3>"
        + _table(rows, header=["Genome", "Contigs", "Total length", "Largest",
                               "N50", "GC %"])
        + _absent_note(absent, len(ctx.samples))
    )


def _section_mlst(tool: Tool, ctx: Context, workdir: Path) -> str:
    path = ctx.out("mlst", "mlst.tsv")
    if not path.exists():
        return '<p class="missing">No results.</p>'
    found: dict[str, list[str]] = {}
    for rec in _read_tsv(path):
        if not rec:
            continue
        name = _sample_of(rec[0], ctx.samples)
        scheme = rec[1] if len(rec) > 1 else ""
        st = rec[2] if len(rec) > 2 else ""
        alleles = ", ".join(rec[3:]) if len(rec) > 3 else ""
        found[name] = [name, scheme, st, alleles]
    rows, absent = _in_sample_order(found, ctx.samples, 4)
    # The allele list is the one cell in the report that should wrap: it is
    # prose-shaped, and nowrap would widen the table by several hundred pixels.
    body = _raw_table(
        [[html.escape(r[0]), html.escape(r[1]), html.escape(r[2]),
          f'<span class="wrapcell">{html.escape(r[3])}</span>']
         for r in rows],
        header=["Genome", "Scheme", "Sequence type", "Alleles"],
        numeric_columns={2},
    )
    return body + _absent_note(absent, len(ctx.samples))


# --- matrices ------------------------------------------------------
# A numeric cell needs about 70px, so a matrix stops fitting the 944px column
# at roughly a dozen genomes. Past that the same data is drawn as a heatmap,
# which is legible to a hundred and beyond.
_NUMERIC_MATRIX_MAXIMUM = 12

# Shades in a heatmap ramp. Nine is what a sequential ColorBrewer scale uses
# and about what the eye can order; it also decides how often neighbouring
# cells merge into one subpath, so raising it costs bytes for resolution
# nobody can read.
_SHADES = 8


def _read_skani_matrix(path: Path, samples: tuple[str, ...]
                       ) -> tuple[list[str], list[list[float | None]]]:
    """A skani triangle matrix: a genome count, then names down the side."""
    names: list[str] = []
    matrix: list[list[float | None]] = []
    for rec in _read_tsv(path)[1:]:  # first line is the genome count
        if len(rec) < 2:
            continue
        names.append(_sample_of(rec[0], samples))
        matrix.append([float(v) if _numeric(v) else None for v in rec[1:]])
    return names, matrix


def _read_labelled_matrix(path: Path, samples: tuple[str, ...]
                          ) -> tuple[list[str], list[list[float | None]]]:
    """A matrix whose first row is a header: snp-dists writes its own version
    into the corner cell, which the generic fallback rendered as a column
    heading reading `snp-dists 1.2.0`."""
    rows = _read_tsv(path)
    if len(rows) < 2:
        return [], []
    names: list[str] = []
    matrix: list[list[float | None]] = []
    for rec in rows[1:]:
        if len(rec) < 2:
            continue
        names.append(_sample_of(rec[0], samples))
        matrix.append([float(v) if _numeric(v) else None for v in rec[1:]])
    return names, matrix


def _reorder(names: list[str], matrix: list[list[float | None]],
             samples: tuple[str, ...]) -> tuple[list[str], list[list[float | None]]]:
    """Permute a square matrix into input order, rows and columns alike."""
    if len(names) != len(matrix) or any(len(r) != len(names) for r in matrix):
        return names, matrix  # not square; leave it as the tool wrote it
    order = [names.index(s) for s in samples if s in names]
    order += [i for i in range(len(names)) if i not in order]
    return ([names[i] for i in order],
            [[matrix[i][j] for j in order] for i in order])


def _numeric_matrix(names: list[str], matrix: list[list[float | None]],
                    rgb: str, fmt, frac) -> str:
    """The matrix as a shaded table of numbers. Small sets only."""
    head = "".join(f'<th class="n">{html.escape(n)}</th>' for n in names)
    # The hue is the only part of the shading the markup carries; how dark each
    # step is belongs to the stylesheet, which is what lets dark mode differ.
    out = [f'<table class="matrix" style="--rgb:{rgb}">'
           f"<thead><tr><th></th>{head}</tr></thead><tbody>"]
    for name, row in zip(names, matrix):
        cells = []
        for value in row:
            if value is None:
                cells.append("<td></td>")
                continue
            shade = round(_clamp(frac(value), 0.0, 1.0) * _SHADES)
            cells.append(f'<td class="n shade s{shade}">{fmt(value)}</td>')
        out.append(f"<tr><th>{html.escape(name)}</th>{''.join(cells)}</tr>")
    out.append("</tbody></table>")
    return _scroll("".join(out))


def _grid(row_labels: list[str], col_labels: list[str],
          fracs: list[list[float | None]], rgb: str, *,
          row_notes: list[str] | None = None,
          cell_values: list[list[str]] | None = None,
          width: int = WIDTH, label: str = "matrix") -> str:
    """A heatmap as inline SVG, emitted as one path per shade.

    A hundred genomes against a hundred genomes is ten thousand cells. As
    `<rect>` elements that is close to a megabyte of markup in a document whose
    whole point is being small enough to email, so shades are quantised to 17
    steps and runs of equal shade along a row are merged into one subpath.
    """
    if not row_labels or not col_labels:
        return '<p class="missing">Nothing to show.</p>'

    font = 10.0
    left = min(max(_text_width(s, font) for s in row_labels) + 10, width * 0.32)
    right = 0.0
    if row_notes:
        right = max(_text_width(s, font) for s in row_notes) + 12
    cell = _clamp((width - left - right) / len(col_labels), 5, 46)
    grid_w = cell * len(col_labels)
    # Cells are wider than they are tall, like the table rows they stand in for.
    row_h = _clamp(cell * 0.62, 9, 26)
    # Column labels are rotated, so a long resistance-class name costs vertical
    # space (cheap) instead of horizontal (which is what overflowed the page).
    show_cols = cell >= 7
    top = (min(max(_text_width(s, font) for s in col_labels) + 10, 260.0)
           if show_cols else 6.0)

    parts: list[str] = []
    for j, name in enumerate(col_labels):
        if not show_cols:
            break
        x = left + cell * j + cell / 2
        parts.append(
            f'<text x="{x:.1f}" y="{top - 6:.1f}" font-size="{min(font, cell - 1):.1f}" '
            f'fill="currentColor" fill-opacity="0.75" text-anchor="start" '
            f'transform="rotate(-90 {x:.1f} {top - 6:.1f})">{html.escape(name)}</text>'
        )

    # Integer cell edges, so a subpath is `M112,300h8v6h-8z` rather than
    # `M112.4,300.2h8.3v6.2h-8.3z`. Snapped rather than rounded independently,
    # so neighbouring cells still tile exactly instead of leaving hairlines.
    def edge(j: int) -> int:
        return int(left) + round(cell * j)

    def row_edge(i: int) -> int:
        return int(top) + round(row_h * i)

    buckets: dict[int, list[str]] = {}
    for i, row in enumerate(fracs):
        y0, y1 = row_edge(i), row_edge(i + 1)
        j = 0
        while j < len(col_labels):
            value = row[j] if j < len(row) else None
            b = None if value is None else int(round(_clamp(value, 0.0, 1.0) * _SHADES))
            k = j + 1
            while k < len(col_labels):
                nxt = row[k] if k < len(row) else None
                nb = None if nxt is None else int(round(_clamp(nxt, 0.0, 1.0) * _SHADES))
                if nb != b:
                    break
                k += 1
            if b is not None:
                x0, x1, h = edge(j), edge(k), y1 - y0
                buckets.setdefault(b, []).append(
                    f"M{x0},{y0}h{x1 - x0}v{h}h{x0 - x1}z")
            j = k

    for b in sorted(buckets):
        parts.append(
            f'<path class="shade s{b}" d="{"".join(buckets[b])}" fill="rgb({rgb})"/>'
        )

    if cell_values and cell >= 24:
        for i, row in enumerate(cell_values):
            for j, text in enumerate(row):
                if not text:
                    continue
                parts.append(
                    f'<text x="{left + cell * j + cell / 2:.1f}" '
                    f'y="{top + i * row_h + row_h / 2 + 3.4:.1f}" text-anchor="middle" '
                    f'font-size="{min(11, row_h - 6):.0f}" fill="currentColor">'
                    f"{html.escape(text)}</text>"
                )

    for i, name in enumerate(row_labels):
        y = top + i * row_h + row_h / 2 + font / 3
        parts.append(
            f'<text x="{left - 6:.1f}" y="{y:.1f}" text-anchor="end" '
            f'font-size="{min(font, row_h - 1):.1f}" fill="currentColor">'
            f"{html.escape(name)}</text>"
        )
        if row_notes and i < len(row_notes):
            parts.append(
                f'<text x="{left + grid_w + 8:.1f}" y="{y:.1f}" '
                f'font-size="{min(font, row_h - 1):.1f}" fill="currentColor" '
                f'fill-opacity="0.75">{html.escape(row_notes[i])}</text>'
            )

    height = top + len(row_labels) * row_h + 4
    return _svg("".join(parts), width, height, label)


def _ramp(rgb: str, low_label: str, high_label: str) -> str:
    """A horizontal shade key, so a stretched scale states its own bounds."""
    gid = _gid("ramp")
    # Same classes as the cells they key, so the legend cannot drift from the
    # matrix when the ramp changes.
    stops = "".join(
        f'<stop class="shade s{i}" offset="{i / _SHADES:.3f}" '
        f'stop-color="rgb({rgb})"/>' for i in range(_SHADES + 1)
    )
    body = (f'<defs><linearGradient id="{gid}" x1="0" y1="0" x2="1" y2="0">{stops}'
            "</linearGradient></defs>"
            f'<rect x="0" y="4" width="150" height="9" fill="url(#{gid})"/>'
            f'<text x="0" y="26" font-size="10" fill="currentColor" '
            f'fill-opacity="0.75">{html.escape(low_label)}</text>'
            f'<text x="150" y="26" font-size="10" text-anchor="end" '
            f'fill="currentColor" fill-opacity="0.75">{html.escape(high_label)}</text>')
    return (f'<svg viewBox="0 0 200 30" width="200" height="30" role="img" '
            f'aria-label="shading key">{body}</svg>')


def _matrix_block(names: list[str], matrix: list[list[float | None]], rgb: str, *,
                  fmt, frac, low_label: str, high_label: str, label: str) -> str:
    """A numeric table for a small set, the same data as a heatmap for a large."""
    if len(names) <= _NUMERIC_MATRIX_MAXIMUM:
        return _numeric_matrix(names, matrix, rgb, fmt, frac)
    fracs = [[None if v is None else frac(v) for v in row] for row in matrix]
    return (_grid(names, names, fracs, rgb, label=label)
            + _ramp(rgb, low_label, high_label))


def _section_skani(tool: Tool, ctx: Context, workdir: Path) -> str:
    """ANI and aligned fraction, as two shaded matrices.

    Both, not just ANI: skani reports an identity once alignment covers as
    little as ~15% of a genome, so a high ANI between genomes of very different
    size or completeness can reflect a shared plasmid or conserved core rather
    than whole-genome relatedness. `triangle --full-matrix` writes the aligned
    fraction to `<output>.af` and v3 ignored it until 2026-09-02.
    """
    path = ctx.out("skani", "ani.tsv")
    if not path.exists():
        return '<p class="missing">No results.</p>'
    names, matrix = _reorder(*_read_skani_matrix(path, ctx.samples), ctx.samples)
    if not names:
        return '<p class="missing">Not enough genomes to compare.</p>'

    def floor_of(m: list[list[float | None]]) -> float:
        values = [v for row in m for v in row if v is not None and v < 100]
        return min(values) if values else 95.0

    low = floor_of(matrix)
    parts = [
        f'<p class="summary">Average nucleotide identity, shaded from '
        f"{low:.2f}% to 100%.</p>",
        _matrix_block(
            names, matrix, "43,108,176",
            fmt=lambda v: f"{v:.2f}",
            frac=lambda v: 0.0 if low >= 100 else (v - low) / (100 - low),
            low_label=f"{low:.2f}%", high_label="100%",
            label="average nucleotide identity"),
    ]

    af_path = ctx.out("skani", "ani.tsv.af")
    if af_path.exists():
        af_names, af_matrix = _reorder(
            *_read_skani_matrix(af_path, ctx.samples), ctx.samples)
        if af_names:
            af_low = floor_of(af_matrix)
            parts += [
                "<h3>Aligned fraction</h3>",
                '<p class="summary">How much of the genome in each <em>row</em> '
                "aligned to the genome in each column — so unlike the matrix "
                "above, this one is not symmetric. Read it together with the "
                "ANI: a high identity over a small aligned fraction is not "
                f"whole-genome relatedness. Shaded from {af_low:.2f}% to 100%.</p>",
                _matrix_block(
                    af_names, af_matrix, "183,121,31",
                    fmt=lambda v: f"{v:.2f}",
                    frac=lambda v, lo=af_low: 0.0 if lo >= 100 else (v - lo) / (100 - lo),
                    low_label=f"{af_low:.2f}%", high_label="100%",
                    label="aligned fraction"),
            ]

    return "".join(parts)


def _section_snp_dists(tool: Tool, ctx: Context, workdir: Path) -> str:
    """Pairwise SNP counts, shaded like the ANI matrix rather than dumped raw.

    Two distance matrices in one document rendered two different ways is a
    reader's problem, not an implementation detail: this one used to arrive
    through the generic fallback, unshaded and headed `snp-dists 1.2.0`.
    """
    path = ctx.out("snp-dists", "snp-dists.tsv")
    if not path.exists():
        return '<p class="missing">No results.</p>'
    names, matrix = _reorder(
        *_read_labelled_matrix(path, ctx.samples), ctx.samples)
    if not names:
        return '<p class="missing">Not enough genomes to compare.</p>'

    values = [v for row in matrix for v in row if v is not None]
    hi = max(values) if values else 1.0
    return (
        f'<p class="summary">SNP differences across the core-genome alignment, '
        f"shaded darkest at 0 and lightest at {hi:,.0f}. The scale is stretched "
        "to this set, so read the numbers rather than the shades when comparing "
        "with another run.</p>"
        + _matrix_block(
            names, matrix, "43,108,176",
            fmt=lambda v: f"{v:,.0f}",
            frac=lambda v: 1.0 - (v / hi if hi else 0.0),
            low_label=f"{hi:,.0f} SNPs", high_label="0 SNPs",
            label="pairwise SNP distances")
    )


def _section_treecluster(tool: Tool, ctx: Context, workdir: Path) -> str:
    """Cluster sizes and membership.

    The raw two-column file arrived through the fallback as a table headed
    `SequenceName` / `ClusterNumber` that restated, in words, what the tree
    directly above it already showed in colour. What the tree cannot show at a
    hundred genomes is how many clusters there are and how big they get.
    """
    path = ctx.out("treecluster", "treecluster.tsv")
    if not path.exists():
        return '<p class="missing">No results.</p>'
    assignments = _clusters(workdir)
    if not assignments:
        return '<p class="missing">No assignments.</p>'

    members: dict[str, list[str]] = {}
    for sample in ctx.samples:  # input order inside each cluster, too
        cluster = assignments.get(sample)
        if cluster is not None:
            members.setdefault(cluster, []).append(sample)
    for name, cluster in assignments.items():
        if name not in ctx.samples:
            members.setdefault(cluster, []).append(name)

    # TreeCluster writes -1 for a genome it placed in no cluster. That is a
    # result, not a cluster called "-1", and it sorts last.
    def key(item: tuple[str, list[str]]) -> tuple[int, int, str]:
        return (1 if item[0] in ("-1", "") else 0, -len(item[1]), item[0])

    rows = []
    for cluster, names in sorted(members.items(), key=key):
        shown = ", ".join(names[:8])
        if len(names) > 8:
            shown += f", and {len(names) - 8} more"
        label = "unclustered" if cluster in ("-1", "") else cluster
        rows.append([label, f"{len(names)}", shown])

    real = [c for c in members if c not in ("-1", "")]
    singletons = sum(1 for c in real if len(members[c]) == 1)
    summary = (f"{len(real)} cluster{'s' if len(real) != 1 else ''} across "
               f"{sum(len(v) for v in members.values())} genomes")
    if singletons:
        summary += f", {singletons} of them a single genome"
    if len(real) == 1 and not singletons:
        summary = ("Every genome fell into one cluster at this threshold, so the "
                   "cut separates nothing in this set")
    return (f'<p class="summary">{summary}. Leaves in the trees above are '
            "coloured by these assignments.</p>"
            + _table(rows, header=["Cluster", "Genomes", "Members"]))


def _bar(value: float, colour: str, width: int = 90) -> str:
    """A bar drawn with a div, so it survives being emailed as one file."""
    pct = max(0.0, min(100.0, value))
    return (
        f'<span style="display:inline-block;width:{width}px;height:8px;'
        f'background:color-mix(in srgb, currentColor 12%, transparent);'
        f'border-radius:4px;vertical-align:middle;margin-right:.5rem">'
        f'<span style="display:block;width:{pct:.0f}%;height:100%;'
        f'background:{colour};border-radius:4px"></span></span>'
    )


# What each band looks like, wherever a band is drawn. Medium and low are the
# CheckM2 section's amber and red; `NONE` is contamination at 10% or more,
# which that section has always drawn red.
_TIER_COLOUR = {Tier.HIGH: "#2f855a", Tier.MEDIUM: "#b7791f",
                Tier.LOW: "#9b2c2c", Tier.NONE: "#9b2c2c"}


# --- readers shared by a tool's section and the views that use it -------
# A view reads the same files as the sections above it. Parsing them twice,
# once per renderer, is how the two would come to disagree about one genome.


def _checkm2_quality(rows: list[list[str]], samples: tuple[str, ...]
                     ) -> dict[str, tuple[float, float]] | None:
    """Each genome's (completeness, contamination) from CheckM2's table.

    None when the table lacks its three columns by name. A row whose numbers do
    not parse is left out, so it reads as a genome CheckM2 produced nothing for.
    It used to be drawn as 0.0%, which a tier would have read as a low-quality
    draft.
    """
    header = rows[0] if rows else []
    try:
        i_name = header.index("Name")
        i_comp = header.index("Completeness")
        i_cont = header.index("Contamination")
    except ValueError:
        return None
    found: dict[str, tuple[float, float]] = {}
    for rec in rows[1:]:
        if len(rec) <= max(i_name, i_comp, i_cont):
            continue
        comp, cont = _number(rec[i_comp]), _number(rec[i_cont])
        # `float()` takes "nan", and a NaN fails every comparison, so it would
        # band as low rather than as missing.
        if comp is None or cont is None or not math.isfinite(comp + cont):
            continue
        found[_sample_of(rec[i_name], samples)] = (comp, cont)
    return found


def _read_checkm2(ctx: Context) -> dict[str, tuple[float, float]] | None:
    """`_checkm2_quality` over this run's report, or {} when there is none."""
    path = ctx.workdir / "checkm2" / "quality_report.tsv"
    rows = _read_tsv(path) if path.exists() else []
    return _checkm2_quality(rows, ctx.samples) if len(rows) > 1 else {}


# Bakta's `gene=` for the three rRNA models it searches, Rfam RF02541, RF00177
# and RF00001. Keyed on the gene symbol rather than the product, so a reworded
# product cannot hide a subunit.
_BAKTA_RRNA = {"rrl": "23S", "rrs": "16S", "rrf": "5S"}


class _Annotation(NamedTuple):
    counts: dict[str, int]  # GFF3 feature type -> how many
    rnas: RNAs


def _gff_attributes(column: str) -> dict[str, str]:
    """A GFF3 attribute column as a dict.

    Values stay percent-encoded: Bakta writes a comma in a product as `%2C`,
    and none of the attributes read here ever needs decoding.
    """
    out: dict[str, str] = {}
    for pair in column.rstrip("\n").split(";"):
        key, sep, value = pair.partition("=")
        if sep:
            out[key] = value
    return out


def _read_bakta(gff: Path) -> _Annotation:
    """One pass over Bakta's GFF3: feature counts, and the RNA genes.

    The markers, as Bakta 1.12.1 and 1.12.2 write them on thylakoid:

    - A partial rRNA carries `pseudo=True`. That is a call covering 30-80% of
      its Rfam model, or one cmscan reports as cut short; Bakta drops a call
      under 30% (`HIT_COVERAGE` and `HIT_COVERAGE_TRUNCATED` in its
      `features/r_rna.py`).
    - A pseudo-tRNA carries `pseudogene=unknown` and keeps its `amino_acid=`,
      so it has to be excluded by the marker, not by a missing amino acid.
    - An undetermined tRNA is `tRNA-Xxx`, with no `amino_acid=` at all.
    """
    counts: dict[str, int] = {}
    full: set[str] = set()
    partial: set[str] = set()
    acids: set[str] = set()
    with gff.open() as fh:
        for line in fh:
            # The sequences follow, and GFF3 allows no feature after them.
            if line.startswith("##FASTA"):
                break
            if line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 3:
                continue
            kind = fields[2]
            counts[kind] = counts.get(kind, 0) + 1
            if kind not in ("rRNA", "tRNA") or len(fields) < 9:
                continue
            attrs = _gff_attributes(fields[8])
            if kind == "rRNA":
                subunit = _BAKTA_RRNA.get(attrs.get("gene", ""))
                if subunit:
                    (partial if "pseudo" in attrs else full).add(subunit)
            elif "pseudogene" not in attrs and "pseudo" not in attrs:
                acid = standard_amino_acid(attrs.get("amino_acid", ""))
                if acid:
                    acids.add(acid)
    return _Annotation(counts, RNAs(rrna=frozenset(full),
                                    partial_rrna=frozenset(partial - full),
                                    amino_acids=frozenset(acids)))


def _section_checkm2(tool: Tool, ctx: Context, workdir: Path) -> str:
    """Completeness and contamination — the 'is this genome usable' answer."""
    path = ctx.out("checkm2", "quality_report.tsv")
    if not path.exists():
        return '<p class="missing">No results.</p>'
    rows = _read_tsv(path)
    if len(rows) < 2:
        return '<p class="missing">No genomes assessed.</p>'
    quality = _checkm2_quality(rows, ctx.samples)
    if quality is None:
        return _table(rows)

    found: dict[str, list[str]] = {}
    for name, (comp, cont) in quality.items():
        # The MIMAG bands, from the one module that defines them: green at
        # >90%, so a genome at exactly 90.0% is amber. This read `>= 90` until
        # 2026-12-14, against the ">90%" printed above the table.
        comp_colour = _TIER_COLOUR[completeness_band(comp)]
        cont_colour = _TIER_COLOUR[contamination_band(cont)]
        found[name] = [
            name,
            f"{_bar(comp, comp_colour)}{comp:.1f}%",
            f"{_bar(min(cont * 5, 100), cont_colour)}{cont:.2f}%",
        ]

    rows_out, absent = _in_sample_order(found, ctx.samples, 3)
    body = _raw_table(
        [[html.escape(name), *cells] for name, *cells in rows_out],
        header=["Genome", "Completeness", "Contamination"], numeric_columns={1, 2})
    return ('<p class="summary">Green is high quality by MIMAG conventions: '
            f"&gt;{HIGH_COMPLETENESS:g}% complete, &lt;{HIGH_CONTAMINATION:g}% "
            "contaminated. Contamination bars are "
            'scaled &times;5 so small values stay visible.</p>'
            + body + _absent_note(absent, len(ctx.samples)))


# GTDB's seven ranks, in order, keyed by the one-letter prefix its
# classification strings use: `d__Bacteria;p__Bacillota;…;s__Enterococcus faecium`.
_GTDB_RANKS = (("d", "Domain"), ("p", "Phylum"), ("c", "Class"), ("o", "Order"),
               ("f", "Family"), ("g", "Genus"), ("s", "Species"))


def _gtdb_ranks(classification: str) -> list[str] | None:
    """Split a classification into seven values, blanks included.

    `None` for anything carrying no `x__` prefix at all: GTDB-Tk writes a bare
    `Unclassified Bacteria` in some failure modes, and that is a value to
    display, not a lineage to parse.

    A rank that is present but *empty* stays empty on purpose. A bare `s__`
    means GTDB-Tk would not commit to a species, which guidance.py explains is
    a result rather than a failure — so it has to survive parsing to be shown.
    """
    tags = [tag for tag, _ in _GTDB_RANKS]
    values = [""] * len(_GTDB_RANKS)
    found = False
    for part in classification.split(";"):
        tag, sep, value = part.strip().partition("__")
        if not sep or tag not in tags:
            continue
        values[tags.index(tag)] = value.strip()
        found = True
    return values if found else None


def _gtdb_shared_depth(lineages: list[list[str]]) -> int:
    """How many leading ranks every genome agrees on, ignoring blanks.

    A set of one species shares all seven; a set spanning two phyla shares one.
    The shared part is stated once above the table so the columns can show only
    where the genomes actually differ — the same reason the pangenome figure
    collapses identical presence patterns.
    """
    depth = 0
    for rank in range(len(_GTDB_RANKS)):
        values = {lineage[rank] for lineage in lineages}
        if len(values) != 1 or not lineages[0][rank]:
            break
        depth += 1
    return depth


def _gtdb_ani(ani: str, radius: str) -> str:
    """ANI to the closest reference, judged against *that reference's* radius.

    Which is the point guidance.py makes: the species cut-off is per-reference,
    not a global 95%, so the comparison worth drawing is against the radius the
    tool reported next to it.
    """
    if not _numeric(ani):
        return "—"
    value = float(ani)
    if not _numeric(radius):
        return f"{value:.2f}%"
    limit = float(radius)
    colour = "#2f855a" if value >= limit else "#b7791f"
    return (f'<span style="color:{colour}" title="species radius {limit:.2f}%">'
            f"{value:.2f}%</span>")


def _section_gtdbtk(tool: Tool, ctx: Context, workdir: Path) -> str:
    """Where each genome sits in GTDB, and how far down the name is trustworthy.

    Reads the merged summary that `Tool.post` writes from GTDB-Tk's separate
    `bac120` and `ar53` files, so archaea and bacteria arrive in one table.
    """
    path = ctx.out("gtdbtk", "gtdbtk.summary.tsv")
    if not path.exists():
        return '<p class="missing">No results.</p>'
    rows = _read_tsv(path)
    if len(rows) < 2:
        return '<p class="missing">No genomes classified.</p>'

    at = {name.strip(): i for i, name in enumerate(rows[0])}
    if "user_genome" not in at or "classification" not in at:
        # Not the summary this was written against. Show the file rather than
        # guess at it: the columns are documented, but this one has never been
        # seen here and GTDB-Tk has changed its output between major versions.
        return _table(rows, clip=True)

    def value(rec: list[str], column: str) -> str:
        i = at.get(column)
        return rec[i].strip() if i is not None and len(rec) > i else ""

    found: dict[str, dict[str, str]] = {}
    lineages: dict[str, list[str] | None] = {}
    for rec in rows[1:]:
        name = _sample_of(value(rec, "user_genome"), ctx.samples)
        lineages[name] = _gtdb_ranks(value(rec, "classification"))
        found[name] = {
            "raw": value(rec, "classification"),
            "ani": _gtdb_ani(value(rec, "closest_genome_ani"),
                             value(rec, "closest_genome_reference_radius")),
            "af": value(rec, "closest_genome_af") or "—",
            "method": value(rec, "classification_method") or "—",
        }

    parsed = [lineage for lineage in lineages.values() if lineage is not None]
    shared = _gtdb_shared_depth(parsed) if parsed else 0
    # Never show no ranks at all: a set of one species agrees on all seven, and
    # the species is the column a reader came for.
    start = min(shared, len(_GTDB_RANKS) - 1)
    shown = list(range(start, len(_GTDB_RANKS)))

    cells: dict[str, list[str]] = {}
    for name, lineage in lineages.items():
        if lineage is None:
            # Unparseable, so nothing is dropped: the raw value goes in the
            # first rank column and the rest are marked absent. Marked as
            # missing rather than set like the others, because that column has
            # a rank for its heading and GTDB-Tk's `Unclassified Bacteria` is a
            # domain-level failure — under a `Species` heading, in the same
            # type as `Enterococcus faecium` above it, it reads as a species.
            raw = html.escape(found[name]["raw"]) or "—"
            ranks = [f'<span class="missing" title="GTDB-Tk returned no '
                     f'parseable lineage for this genome">{raw}</span>']
            ranks += ["—"] * (len(shown) - 1)
        else:
            ranks = [html.escape(lineage[i]) or "—" for i in shown]
        cells[name] = [html.escape(name), *ranks, found[name]["ani"],
                       html.escape(found[name]["af"]), html.escape(found[name]["method"])]

    columns = 1 + len(shown) + 3
    rows_out, absent = _in_sample_order(cells, ctx.samples, columns)
    body = _raw_table(
        rows_out,
        header=["Genome", *[label for _, label in
                            (_GTDB_RANKS[i] for i in shown)], "ANI", "AF", "Method"],
        numeric_columns={columns - 3, columns - 2},
    )

    notes = []
    if start:
        # `start`, not `shared`: when every genome is one species all seven
        # ranks are shared, and naming the species here as well as in the
        # column below it says the same thing twice.
        lineage = " › ".join(parsed[0][:start])
        word = "genome" if len(parsed) == 1 else "genomes"
        notes.append(
            f'<p class="summary">All {len(parsed)} classified {word} share '
            f"<strong>{html.escape(lineage)}</strong>. The columns below start "
            "where they diverge.</p>")
    notes.append(
        '<p class="summary">ANI is identity to the closest reference, green '
        "when it clears <em>that reference's own</em> species radius rather "
        "than a global 95% — hover for the radius. Read it with AF: a high "
        "identity over a small aligned fraction is not evidence of one "
        "species.</p>")

    # Two different outcomes, counted separately. A blank species is a genome
    # GTDB-Tk placed but would not name; an unparseable classification is one
    # it did not place. Folding them into one count made the note account for
    # half the empty-looking cells in the column.
    tail = []
    unnamed = sum(1 for lineage in parsed if not lineage[-1])
    if unnamed:
        word = "genome carries" if unnamed == 1 else "genomes carry"
        tail.append(f'<p class="note">{unnamed} {word} no species name. GTDB-Tk '
                    "found no reference within the species radius, which says the "
                    "genome is novel relative to this release — not that the "
                    "assignment failed.</p>")
    unplaced = sum(1 for lineage in lineages.values() if lineage is None)
    if unplaced:
        word = "genome" if unplaced == 1 else "genomes"
        tail.append(f'<p class="note">{unplaced} {word} came back with no '
                    "parseable lineage at all, shown in italic where a rank "
                    "would be. That is not the same as a missing species: "
                    "GTDB-Tk placed no lineage for it.</p>")
    return ("".join(notes) + body + "".join(tail)
            + _absent_note(absent, len(ctx.samples)))


def _section_bakta(tool: Tool, ctx: Context, workdir: Path) -> str:
    """Feature counts per genome, read straight from the GFF3."""
    found: dict[str, list[str]] = {}
    for sample in ctx.samples:
        gff = ctx.sample_out(sample, "bakta", f"{sample}.gff3")
        if not gff.exists():
            continue
        counts = _read_bakta(gff).counts
        found[sample] = [
            sample,
            f"{counts.get('CDS', 0):,}",
            f"{counts.get('tRNA', 0):,}",
            f"{counts.get('rRNA', 0):,}",
            f"{sum(v for k, v in counts.items() if k not in ('CDS', 'tRNA', 'rRNA', 'region')):,}",
        ]
    if not found:
        return '<p class="missing">No annotations.</p>'
    rows, absent = _in_sample_order(found, ctx.samples, 5)
    return (_table(rows, header=["Genome", "CDS", "tRNA", "rRNA", "Other features"])
            + _absent_note(absent, len(ctx.samples)))


def _swatch(colour: str) -> str:
    """A small square of a band's colour, beside text that keeps the page's.

    The bands' colours are drawn as fills everywhere else, never as text: as
    text, the red and amber fall below a readable contrast on the dark scheme.
    """
    return (f'<span style="display:inline-block;width:.65em;height:.65em;'
            f'border-radius:2px;background:{colour};margin-right:.4em;'
            f'vertical-align:baseline"></span>')


# Short, because the summary above the table spells the tiers out and the
# column has to leave room for the rRNA and tRNA columns beside it.
_TIER_LABEL = {Tier.HIGH: "high", Tier.MEDIUM: "medium", Tier.LOW: "low",
               Tier.NONE: "no tier"}


def _rrna_state(subunit: str, rnas: RNAs) -> str:
    if subunit in rnas.rrna:
        return "yes"
    # Not "—": in every table here that means the tool produced nothing.
    return "partial" if subunit in rnas.partial_rrna else "absent"


def _tier_tally(tiers: list[Tier]) -> str:
    """`3 high-quality drafts, 1 medium-quality draft, 1 with no tier`."""
    parts = [counted(tiers.count(t), t.value, t.value + "s")
             for t in (Tier.HIGH, Tier.MEDIUM, Tier.LOW) if t in tiers]
    if Tier.NONE in tiers:
        parts.append(f"{tiers.count(Tier.NONE)} with no tier")
    return ", ".join(parts)


def _section_mimag(view: View, ctx: Context, workdir: Path) -> str:
    """The MIMAG tier of every genome that has both of its inputs.

    Read through the same two readers as the checkm2 and bakta sections, so
    this table cannot disagree with them about a genome's numbers, and judged
    by `mimag.classify`, which uses the bounds the checkm2 colours use.
    """
    quality = _read_checkm2(ctx)
    if quality is None:
        return ('<p class="missing">CheckM2\'s table has no Completeness and '
                "Contamination columns to read, so no tier can be given.</p>")

    found: dict[str, list[str]] = {}
    tiers: list[Tier] = []
    for sample in ctx.samples:
        gff = ctx.sample_out(sample, "bakta", f"{sample}.gff3")
        if sample not in quality or not gff.exists():
            continue
        comp, cont = quality[sample]
        rnas = _read_bakta(gff).rnas
        verdict = classify(comp, cont, rnas)
        tiers.append(verdict.tier)
        reasons = "; ".join(verdict.short_of_high)
        found[sample] = [
            sample,
            _swatch(_TIER_COLOUR[verdict.tier]) + _TIER_LABEL[verdict.tier],
            *[_rrna_state(subunit, rnas) for subunit in RRNA],
            f"{len(rnas.amino_acids)} of 20",
            # Prose, so it wraps where the cells beside it do not.
            f'<span class="wrapcell">{html.escape(reasons)}</span>' if reasons else "",
        ]
    if not found:
        return ('<p class="missing">No genome has both a CheckM2 estimate and a '
                "Bakta annotation yet.</p>")

    # No completeness or contamination column: both are the checkm2 section's,
    # read by the same reader, and a value that costs a genome its tier is
    # quoted in the last column with the bound it misses. With them, nine
    # columns ran past the 944px text column on a RefSeq-length genome name and
    # hid the rRNA columns behind a scrollbar (thylakoid, 2026-12-14).
    rows, absent = _in_sample_order(found, ctx.samples, 7)
    body = _raw_table(
        [[html.escape(name), *cells] for name, *cells in rows],
        header=["Genome", "MIMAG tier", *RRNA, "tRNA amino acids",
                "Short of high quality"],
        numeric_columns={5})
    note = ""
    if absent:
        note = (f'<p class="note">{absent} of '
                f"{counted(len(ctx.samples), 'genome', 'genomes')} lack a CheckM2 "
                "estimate or a Bakta annotation; those rows are marked —.</p>")
    return (f'<p class="summary">{_tier_tally(tiers)}. A high-quality draft is '
            f"&gt;{HIGH_COMPLETENESS:g}% complete and &lt;{HIGH_CONTAMINATION:g}% "
            "contaminated, with full-length 23S, 16S and 5S rRNA genes and tRNAs "
            f"for at least {TRNA_AMINO_ACIDS} of the 20 amino acids. Medium is "
            f"&ge;{MEDIUM_COMPLETENESS:g}% complete and low below that, both "
            f"&lt;{TIER_CONTAMINATION:g}% contaminated. The standard's assembly "
            "condition is not assessed.</p>" + body + note)


def _section_amrfinder(tool: Tool, ctx: Context, workdir: Path) -> str:
    """Resistance classes per genome, as a presence grid.

    Per-genome tables would mean one section per sample; across a wide set the
    useful question is which classes appear where. Drawn rather than tabulated
    because the class names are long — `Lincosamide/Macrolide/Streptogramin` is
    one of them — and a column per class overflowed the page at four genomes.
    Rotated, a long name costs vertical space instead.

    A row with no class is not a class. `--plus` also reports virulence genes,
    and AMRFinderPlus writes them out with `Class=NA` — a literal string, not an
    empty field, so accepting any non-empty `Class` gave them a column of their
    own. It sorted between Mercury and Quaternary Ammonium and drew as `Na`, in
    the styling of a real class: in the seven-genome *S. aureus* run of
    2026-09-02 it took 121 of 220 rows, and because shading is scaled to the
    peak, one genome's 22 virulence hits pushed every genuine class into the
    bottom third of the ramp. It also reversed the row totals — TW20 with 29
    real hits printed a lower total than N315 with 27. They are counted and
    named in the summary instead, because `--plus` asks for them deliberately
    and the per-genome TSV is where they are legible.
    """
    per_genome: dict[str, dict[str, int]] = {}
    classes: dict[str, None] = {}
    unclassed = 0
    for sample in ctx.samples:
        path = ctx.sample_out(sample, "amrfinder", "amrfinder.tsv")
        if not path.exists():
            continue
        rows = _read_tsv(path)
        if not rows:
            continue
        header = rows[0]
        try:
            i_class = header.index("Class")
        except ValueError:
            continue
        counts: dict[str, int] = {}
        for rec in rows[1:]:
            if len(rec) > i_class and rec[i_class]:
                name = rec[i_class]
                if name.strip().upper() == "NA":
                    unclassed += 1
                    continue
                counts[name] = counts.get(name, 0) + 1
                classes.setdefault(name, None)
        per_genome[sample] = counts

    # Named rather than merely subtracted: a reader who counts the rows of the
    # TSV and the cells of this grid should be told where the difference went.
    note = (f" A further {unclassed} hit{'s' if unclassed != 1 else ''} "
            "carried no resistance class and are not shown — `--plus` also "
            "reports virulence genes, which have none. They are in each "
            "genome's own table." if unclassed else "")

    if not per_genome:
        return '<p class="missing">No resistance genes detected.</p>'
    if not classes:
        return ('<p class="summary">Every genome was searched and none carried a '
                f"gene with a resistance class assigned.{note}</p>")

    order = sorted(classes)
    absent = len(ctx.samples) - len(per_genome)
    peak = max((c for counts in per_genome.values() for c in counts.values()), default=1)

    # Every genome gets a row, including one the tool produced nothing for: an
    # empty row and a — for its total says "not run", where leaving it out says
    # "carries no resistance genes".
    fracs, values, totals = [], [], []
    for sample in ctx.samples:
        counts = per_genome.get(sample)
        if counts is None:
            fracs.append([None] * len(order))
            values.append([""] * len(order))
            totals.append("—")
            continue
        fracs.append([(counts[c] / peak) if c in counts else None for c in order])
        values.append([str(counts.get(c, "")) for c in order])
        totals.append(str(sum(counts.values())))

    return (
        f'<p class="summary">{len(order)} resistance class'
        f"{'es' if len(order) != 1 else ''} across {len(per_genome)} genome"
        f"{'s' if len(per_genome) != 1 else ''}. Shading is the number of hits in "
        f"that class, darkest at {peak}; the figure after each row is the "
        f"genome's total.{note}</p>"
        + _grid(list(ctx.samples), [c.title() for c in order],
                fracs, "43,108,176", row_notes=totals, cell_values=values,
                label="resistance classes per genome")
        + _absent_note(absent, len(ctx.samples))
    )


# A hard ceiling on the elements the pangenome figure may emit, across all
# rows. Sub-pixel gap merging alone is not a bound — it depends on the data
# interleaving favourably, and a set whose patterns alternate on the pixel grid
# produced a megabyte of markup for sixty genomes. Beyond this budget the
# coarsest distinctions survive and the finest are painted over, which is the
# right way round: they were narrower than a pixel to begin with.
_PANGENOME_SUBPATH_BUDGET = 12_000

# Hover targets are one transparent rect per pattern, and unlike the row paths
# they cannot be run-merged — so they need their own bound. A block narrower
# than a pixel cannot be hit with a pointer anyway, which is what the floor
# costs: on the seven-genome Staphylococcus set it drops 23 of 83 patterns and
# the remaining 60 still cover 99.2% of the clusters.
_PANGENOME_HOVER_MINIMUM = 1.0
_PANGENOME_HOVER_BUDGET = 1_500

# How much of a block's contents the tooltip names before it stops.
_HOVER_GENE_EXAMPLES = 8
_HOVER_MEMBER_LIMIT = 6


def _coarsen(runs: list[list[float]], cap: int) -> list[list[float]]:
    """Merge the narrowest gaps until at most `cap` runs remain."""
    if len(runs) <= cap:
        return runs
    gaps = sorted(runs[i + 1][0] - runs[i][1] for i in range(len(runs) - 1))
    threshold = gaps[len(runs) - cap - 1]
    merged = [list(runs[0])]
    for run in runs[1:]:
        if run[0] - merged[-1][1] <= threshold:
            merged[-1][1] = run[1]
        else:
            merged.append(list(run))
    return merged


def draw_pangenome(names: list[str], patterns: list[tuple[tuple[bool, ...], int]],
                   width: int = WIDTH, hints: list[str] | None = None) -> str:
    """The pangenome presence matrix, as inline SVG.

    Genes sharing a presence pattern are drawn as one block whose width is
    proportional to how many genes share it. Blocks run from most to least
    common, so the core sits on the left and the genome-specific genes on the
    right.

    Two things make that survive a hundred genomes. Block widths are exact
    fractions of the span — the old code gave every block a 0.6px minimum, so a
    set with thousands of patterns ran the figure several times past its own
    viewBox and everything after the first screenful was drawn outside it and
    never seen. And a row is one `<path>` whose subpaths are the maximal runs
    where that genome is present, rather than one `<rect>` per block, which at
    100 genomes x 10,000 patterns would be a million elements.

    `hints` is one tooltip string per pattern, drawn as a transparent rect over
    the whole column. Per column and not per filled cell, because a target per
    cell is exactly the million-element figure the row paths exist to avoid —
    so the blank half of a column answers too, which is why the text names the
    genomes the pattern is in rather than assuming the pointer is on one.
    """
    if not names or not patterns:
        return '<p class="missing">No pangenome.</p>'

    n = len(names)
    row = _clamp(round(1500 / n), 6, 22)
    font = _clamp(row - 4, 7, 12)
    label_room = min(max(_text_width(s, font) for s in names) + 10, width * 0.32)
    span = width - label_room
    total = sum(count for _, count in patterns) or 1
    height = n * row + 26
    cap = max(24, _PANGENOME_SUBPATH_BUDGET // n)

    edges: list[tuple[float, float]] = []
    x = float(label_room)
    for _, cnt in patterns:
        w = span * cnt / total
        edges.append((x, x + w))
        x += w

    parts: list[str] = []
    coarsened = 0
    for i, name in enumerate(names):
        y = i * row
        parts.append(
            f'<text x="{label_room - 8:.1f}" y="{y + row / 2 + font / 3:.1f}" '
            f'text-anchor="end" font-size="{font:.0f}" fill="currentColor">'
            f"{html.escape(name)}</text>"
        )
        runs: list[list[float]] = []
        for (x0, x1), (pattern, _) in zip(edges, patterns):
            if i >= len(pattern) or not pattern[i]:
                continue
            # Merge across sub-pixel gaps. The alternative is dropping blocks
            # too narrow to see, which would hide exactly the genome-specific
            # genes the right-hand end of the figure exists to show.
            if runs and x0 - runs[-1][1] < 0.35:
                runs[-1][1] = x1
            else:
                runs.append([x0, x1])
        if len(runs) > cap:
            runs = _coarsen(runs, cap)
            coarsened += 1
        if not runs:
            continue
        d = []
        for x0, x1 in runs:
            w = max(x1 - x0, 0.5)
            x0 = min(x0, label_room + span - w)
            d.append(f"M{x0:.2f},{y + 2:.1f}h{w:.2f}v{row - 4:.1f}h{-w:.2f}z")
        parts.append(
            f'<path d="{"".join(d)}" fill="{ACCENT}" fill-opacity="0.85"/>')

    if hints:
        # Widest first, so what survives the budget is what a pointer could
        # plausibly have been aiming at.
        targets = sorted(
            ((x1 - x0, x0, hint) for (x0, x1), hint in zip(edges, hints)
             if hint and x1 - x0 >= _PANGENOME_HOVER_MINIMUM),
            key=lambda t: -t[0])
        for w, x0, hint in targets[:_PANGENOME_HOVER_BUDGET]:
            parts.append(
                f'<rect x="{x0:.2f}" y="0" width="{w:.2f}" '
                f'height="{n * row:.1f}" fill="transparent">'
                f"<title>{html.escape(hint)}</title></rect>"
            )

    parts.append(
        f'<line x1="{label_room:.1f}" y1="{n * row + 2:.1f}" x2="{width}" '
        f'y2="{n * row + 2:.1f}" stroke="currentColor" stroke-opacity="0.25"/>'
    )
    parts.append(
        f'<text x="{label_room:.1f}" y="{n * row + 18:.1f}" font-size="11" '
        f'fill="currentColor" fill-opacity="0.6">core</text>'
    )
    parts.append(
        f'<text x="{width}" y="{n * row + 18:.1f}" text-anchor="end" '
        f'font-size="11" fill="currentColor" fill-opacity="0.6">genome-specific</text>'
    )
    svg = _svg("".join(parts), width, height, "pangenome presence matrix")
    if coarsened:
        svg += ('<p class="note">Blocks narrower than a pixel are painted over '
                f"in {coarsened} of {n} rows, so a gap that thin reads as "
                "present. The counts below are exact.</p>")
    return svg


# Below this many genomes, the conventional pangenome bins are arithmetically
# unreachable and the table lies by omission. Soft core (95–99%) needs
# (N−1)/N >= 0.95, i.e. N >= 20; Cloud (<15%) needs 1/N < 0.15, i.e. N >= 7.
# At 20 all four bins can hold something, so that is the switch-over.
_PARTITION_VOCABULARY_MINIMUM = 20

# Above this many genomes the dot column is wider than the page and its legend
# is a list as long as the genome set, so the overlap table is dropped: the
# partition table answers the same question by frequency instead of by name.
_OVERLAP_VOCABULARY_MAXIMUM = 12


def _partitions(shared: dict[int, int], n: int, total: int) -> str:
    """The core/accessory split — exact counts on small sets, bins on large ones.

    The Core/Soft core/Shell/Cloud vocabulary is what the literature uses, but
    its boundaries are fractions of N, so on a handful of genomes two of the
    four bins cannot contain anything and every accessory cluster piles into
    Shell. Printing a structurally-empty row as though it were a measurement is
    worse than not printing it, so below `_PARTITION_VOCABULARY_MINIMUM` the
    table shows what was actually counted: clusters against the number of
    genomes sharing them.
    """
    if n >= _PARTITION_VOCABULARY_MINIMUM:
        bins = [("Core (≥99%)", 0.99, 1.01), ("Soft core (95–99%)", 0.95, 0.99),
                ("Shell (15–95%)", 0.15, 0.95), ("Cloud (<15%)", 0.0, 0.15)]
        rows = []
        for label, low, high in bins:
            count = sum(c for k, c in shared.items() if low <= k / n < high)
            rows.append([label, f"{count:,}",
                         f"{100 * count / total:.1f}%" if total else "—"])
        rows.append(["Total", f"{total:,}", "100.0%"])
        return _table(rows, header=["Partition", "Gene clusters", "Share"])

    rows = []
    for k in range(n, 0, -1):
        count = shared.get(k, 0)
        if k == n:
            label = f"All {n} genomes (core)"
        elif k == 1:
            label = "1 genome only"
        else:
            label = f"{k} of {n} genomes"
        rows.append([label, f"{count:,}", f"{100 * count / total:.1f}%" if total else "—"])
    rows.append(["Total", f"{total:,}", "100.0%"])
    return _table(rows, header=["Shared by", "Gene clusters", "Share"])


def _pattern_hint(pattern: tuple[bool, ...], count: int, total: int,
                  names: list[str], examples: list[str], named: int) -> str:
    """The tooltip for one block of the pangenome figure.

    A block is a presence pattern, not a gene: the core block of the
    seven-genome Staphylococcus set is 2,169 clusters, 61% of the pangenome, and
    at full width one gene is 0.46 px. So the tooltip names the pattern and then
    samples the gene names inside it, rather than pretending to name the gene
    under the pointer.

    Panaroo names a cluster only where the annotation agreed on one — 641 of
    3,558 clusters in that set, and 143 of the 1,389 accessory ones — so most
    blocks are mostly `group_NNNN`. The named count is printed rather than
    implied, because a handful of acronyms out of hundreds otherwise reads as a
    description of the block.
    """
    n = len(pattern)
    members = [names[i] for i, p in enumerate(pattern) if p]
    if len(members) == n:
        who = f"All {n} genomes"
    elif len(members) == 1:
        who = f"Only {members[0]}"
    elif len(members) <= _HOVER_MEMBER_LIMIT:
        who = ", ".join(members)
    else:
        who = (f"{len(members)} of {n}: "
               + ", ".join(members[:_HOVER_MEMBER_LIMIT]) + ", …")
    share = 100 * count / total if total else 0.0
    pct = f"{share:.1f}%" if share >= 0.05 else "<0.1%"
    head = f"{who} — {count:,} cluster{'' if count == 1 else 's'} ({pct})"
    if not named:
        return f"{head}\nNo cluster here carries a gene name."
    tail = ", ".join(examples)
    if named > len(examples):
        tail += ", …"
    return f"{head}\n{named:,} named: {tail}"


def _section_panaroo(tool: Tool, ctx: Context, workdir: Path) -> str:
    """Pangenome structure: the presence matrix, the overlaps, and the split."""
    path = ctx.out("panaroo", "gene_presence_absence.Rtab")
    if not path.exists():
        return '<p class="missing">No pangenome.</p>'
    rows = _read_tsv(path)
    if len(rows) < 2:
        return '<p class="missing">No genes.</p>'

    file_names = rows[0][1:]
    n = len(file_names)
    if n == 0:
        return '<p class="missing">No genomes in the matrix.</p>'
    # Panaroo emits its columns in its own order; put them back in input order
    # so the figure's rows line up with every other section's.
    order = [file_names.index(s) for s in ctx.samples if s in file_names]
    order += [i for i in range(n) if i not in order]
    names = [file_names[i] for i in order]

    tally: dict[tuple[bool, ...], int] = {}
    per_genome = [0] * n
    private = [0] * n
    # Clusters counted by how many genomes carry them. This is the raw quantity;
    # both partition views below are derived from it, so neither can disagree
    # with the other or with the matrix.
    shared: dict[int, int] = {}
    # Gene names for the tooltips. Only the named clusters, and only the first
    # few per pattern: a thousand-genome run has hundreds of thousands of
    # clusters and none of them belong in memory just to label a block.
    examples: dict[tuple[bool, ...], list[str]] = {}
    named: dict[tuple[bool, ...], int] = {}
    for rec in rows[1:]:
        raw = rec[1:1 + n]
        if len(raw) != n:
            continue
        pattern = tuple(raw[i].strip() == "1" for i in order)
        tally[pattern] = tally.get(pattern, 0) + 1
        gene = rec[0].strip()
        if gene and not gene.startswith("group_"):
            named[pattern] = named.get(pattern, 0) + 1
            seen = examples.setdefault(pattern, [])
            if len(seen) < _HOVER_GENE_EXAMPLES:
                seen.append(gene)
        k = sum(pattern)
        for i, present in enumerate(pattern):
            if present:
                per_genome[i] += 1
                if k == 1:
                    private[i] += 1
        shared[k] = shared.get(k, 0) + 1

    total = sum(tally.values())
    if not total:
        return '<p class="missing">No genes.</p>'
    # Most-shared first, so the matrix reads core on the left.
    ordered = sorted(tally.items(), key=lambda kv: (-sum(kv[0]), -kv[1]))

    hints = [_pattern_hint(pattern, cnt, total, names,
                           examples.get(pattern, []), named.get(pattern, 0))
             for pattern, cnt in ordered]

    parts = [
        f'<p class="summary">{total:,} gene clusters across {n} genomes, in '
        f"{len(tally):,} distinct presence patterns. Each block below is one "
        "pattern, its width proportional to the number of genes sharing it. "
        "Hover a block for the genomes it covers and a sample of its gene "
        "names.</p>",
        draw_pangenome(names, ordered, hints=hints),
    ]

    if n <= _OVERLAP_VOCABULARY_MAXIMUM:
        # Overlaps. The presence pattern is shown as dots in a fixed genome
        # order rather than a comma-separated name list: the lists grow
        # unreadable past a handful of genomes, and dots line up column-wise so
        # patterns are scannable and match the row order of the figure above.
        by_size = sorted(tally.items(), key=lambda kv: -kv[1])
        top, rest = by_size[:12], by_size[12:]
        overlap_rows = []
        for pattern, cnt in top:
            dots = "".join("●" if p else "·" for p in pattern)
            members = [names[i] for i, p in enumerate(pattern) if p]
            if len(members) == n:
                label = "all genomes"
            elif len(members) == 1:
                label = f"only {html.escape(members[0])}"
            else:
                label = ", ".join(html.escape(m) for m in members)
            share = 100 * cnt / total
            # Wrapped, so a pattern of seven names does not push the count
            # and the share off to the right behind a scrollbar.
            overlap_rows.append([
                f'<span class="dots">{dots}</span>',
                f'<span class="wrapcell">{label}</span>', f"{cnt:,}",
                _bar(share, ACCENT, width=60) + f"{share:.1f}%",
            ])
        if rest:
            other = sum(c for _, c in rest)
            overlap_rows.append([
                "", f"{len(rest):,} further patterns", f"{other:,}",
                _bar(100 * other / total, ACCENT, width=60)
                + f"{100 * other / total:.1f}%",
            ])
        legend = " ".join(
            f'<span class="dots">{"·" * i}●{"·" * (n - i - 1)}</span> {html.escape(name)}'
            for i, name in enumerate(names)
        )
        parts += [
            "<h3>Shared gene content</h3>",
            f'<p class="summary">Reading order: {legend}</p>',
            _raw_table(overlap_rows,
                       header=["Pattern", "Present in", "Gene clusters", "Share"],
                       numeric_columns={2, 3}),
        ]
    else:
        # Said, not just skipped: a reader who has seen the small example
        # report takes a missing table for a failed run (#156).
        parts += [
            "<h3>Shared gene content</h3>",
            f'<p class="summary">Not shown for {n} genomes. This table names '
            "the genomes in each presence pattern, which stops being readable "
            f"above {_OVERLAP_VOCABULARY_MAXIMUM}. The partition table below "
            "answers the same question by how many genomes share a gene "
            "rather than which ones, and the full matrix is in Panaroo's "
            "<code>gene_presence_absence.Rtab</code>.</p>",
        ]

    parts.append("<h3>Pangenome partitions</h3>")
    if n < _PARTITION_VOCABULARY_MINIMUM:
        parts.append(
            f'<p class="summary">With {n} genomes the usual Core/Soft core/Shell/Cloud '
            "bins are fractions that cannot all be reached, so this shows the exact "
            "count instead. See the notes above.</p>")
    parts.append(_partitions(shared, n, total))

    parts += [
        "<h3>Genes per genome</h3>",
        '<p class="summary">Private clusters are those found in this genome and '
        "no other.</p>",
        _table(
            [[name, f"{per_genome[i]:,}", f"{100 * per_genome[i] / total:.1f}%",
              f"{private[i]:,}"]
             for i, name in enumerate(names)],
            header=["Genome", "Gene clusters", "Of pangenome", "Private"],
        ),
    ]
    return "".join(parts)


def _section_carveme(tool: Tool, ctx: Context, workdir: Path) -> str:
    """Model size per genome, counted straight out of the SBML.

    Genome-scale metabolic models are the one capability no comparable pipeline
    offers, so the report should say something about them rather than noting a
    file exists. Counted by streaming the XML — a 4 MB model per genome is not
    worth a parser dependency.
    """
    found: dict[str, list[str]] = {}
    for sample in ctx.samples:
        path = ctx.sample_out(sample, "carveme", f"{sample}.xml")
        if not path.exists():
            continue
        reactions = species = genes = 0
        with path.open() as fh:
            for line in fh:
                reactions += line.count("<reaction ")
                species += line.count("<species ")
                genes += line.count("<fbc:geneProduct ")
        found[sample] = [sample, f"{reactions:,}", f"{species:,}", f"{genes:,}"]
    if not found:
        return '<p class="missing">No models.</p>'
    rows, absent = _in_sample_order(found, ctx.samples, 4)
    return ('<p class="summary">Draft models in SBML, ready for flux balance '
            "analysis. Not gap-filled for a specific medium.</p>"
            + _table(rows, header=["Genome", "Reactions", "Metabolites", "Genes"])
            + _absent_note(absent, len(ctx.samples)))


# Dark is a dependency, not an ability: the cells worth looking at are the ones
# a genome has to be given. Reversing this put nine tenths of a prototrophic
# genome's row at full shade and made the two interesting cells invisible.
#
# `de_novo` is one step up from the floor rather than on it, because a cell at
# the floor is nearly indistinguishable from the unshaded blank that means "not
# in this model" — and "makes it itself" against "was never in the network" is
# the last pair of meanings that should be allowed to look alike.
_SHADE_BY_VERDICT = {DE_NOVO: 0.12, UPSTREAM: 0.55, NO_ROUTE: 1.0}
# A glyph as well as a shade, so the grid survives being printed, and a reader
# who cannot separate two ambers still gets the four states apart. `·` for
# absent is the same mark the tables use for a cell a tool produced nothing for.
_GLYPH_BY_VERDICT = {DE_NOVO: "", UPSTREAM: "~", NO_ROUTE: "×", ABSENT: "·"}

# The media table's columns, in the order biosynthesis.py writes its rows. A
# medium added there without a label here fails at import, not in a report.
_DEFINED_MEDIA = tuple(name for name, _, _ in REFERENCE_MEDIA)
_MEDIA_LABEL = {"M9": "M9", "M9[-O2]": "M9 anaerobic", "LB": "LB",
                "LB[-O2]": "LB anaerobic", COMPLETE: "Complete"}
_MEDIA_COLUMNS = tuple((name, _MEDIA_LABEL[name])
                       for name in (*_DEFINED_MEDIA, COMPLETE))

# How many compound names are worth spelling out in a note. Past this the
# sentence is longer than the grid it describes.
_BIOSYNTHESIS_NAME_BUDGET = 12


def _biosynthesis_naming(varying: list) -> str:
    """Name whichever of the two sets is short enough to be useful.

    Which columns to look at is the point of the sentence. At one species most
    of the panel varies and the short list is the *uniform* one; across phyla it
    is the other way round; at a hundred genomes neither is worth printing.
    """
    if not varying:
        return "."
    if len(varying) <= _BIOSYNTHESIS_NAME_BUDGET:
        return ": " + ", ".join(c.name for c in varying) + "."
    same = [c for c in PANEL if c not in varying]
    if len(same) <= _BIOSYNTHESIS_NAME_BUDGET:
        return ". The same in every genome: " + ", ".join(c.name for c in same) + "."
    return "."


# The reason a model cannot use M9 when it is the LP rather than an element:
# no solution on the medium at all, which makes every compound `no route`.
INFEASIBLE = "infeasible"


def _starved_note(starved: dict[str, list[str]], total: int) -> str:
    """Which models the minimal medium says nothing about, and why.

    `starved` maps a sample to its reasons: the elements of
    `biosynthesis.SOURCES` it cannot get into its cytoplasm from M9, and
    `INFEASIBLE` when it has no solution on M9 at all — a maintenance floor or a
    fixed flux the medium cannot meet. The curated `iNF517` is one, and reads
    `no route` for every compound with nothing else to say why. Empty when no
    model is starved, so the sentence only appears when it applies.

    **It says what is known and no further.** A model whose glucose never
    arrives may be of an organism that does not live on glucose — none of six
    Methanoflorens drafts makes anything from CO2 and H2 or from acetate either
    — or a draft that lost the route, as four pneumococci lost `NH4tpp`. The
    grid cannot tell those apart, and the note used to pick the second.
    """
    if not starved:
        return ""

    def why(reasons: list[str]) -> str:
        elements = [r for r in reasons if r != INFEASIBLE]
        said = [f"no {' or '.join(elements)}"] if elements else []
        if INFEASIBLE in reasons:
            said.append("no solution on M9")
        return "; ".join(said)

    listed = ", ".join(f"{html.escape(sample)} ({why(reasons)})"
                       for sample, reasons in starved.items())
    return (
        f'<p class="summary"><strong>{len(starved)} of {total} models cannot '
        "use the minimal medium</strong>, so for those the <em>de novo</em> "
        f"column above says nothing about the genome: {listed}. A model whose "
        "glucose or ammonium never reaches the cytoplasm, or that has no "
        "solution on M9 at all, cannot build from it anything that needs what "
        "is missing — on this panel, everything without carbon and everything "
        "but menaquinone-8 without nitrogen. That can be the organism, which "
        "may not live on glucose, or the draft, which may have lost the route; "
        "the grid cannot say which.</p>")


def _ceiling_note(named: list[str],
                  verdicts: dict[str, dict[str, str]]) -> str:
    """Compounds no draft could have made, because the database has no route.

    Only rendered where such a compound actually came back negative, so a run
    whose models somehow carry it says nothing. The distinction this draws is
    the one a reader cannot make from the grid: `absent` on `adocbl` looks
    identical to `absent` on anything else, and means something different —
    every genome scores it, so it is not a comparison between these genomes at
    all.

    Hedged on the universe rather than on the compound because that is where the
    uncertainty is: `M_adocbl_c` is in `universe_archaea`, so a run carved with
    `--set carveme--universe=archaea` is not subject to this.
    """
    # Every genome, not any. The claim this makes is that the column carries no
    # comparison, and that is only true when nothing in the run answered
    # differently — `adocbl` is in `universe_archaea`, so a set carved with
    # `--set carveme--universe=archaea`, or a mixed one, can have a genome that
    # does make it. There the column is a real result and must not be explained
    # away.
    blocked = [c for c in PANEL if c.bigg in UNIVERSE_CEILING
               and all(verdicts[s].get(c.bigg, ABSENT) in (NO_ROUTE, ABSENT)
                       for s in named)]
    if not blocked:
        return ""
    listed = ", ".join(f"<em>{html.escape(c.name)}</em>" for c in blocked)
    many = len(blocked) > 1
    verb, them, columns = (("are", "them", "these columns") if many
                           else ("is", "it", "this column"))
    return (
        f'<p class="note">{listed} {verb} not in the reaction database CarveMe '
        f"carves from, so <strong>no draft model can produce {them} whatever "
        "the genome</strong>. That is a limit of the database rather than a "
        "property of these genomes, and it is the same answer for every "
        f"organism, so {columns} carries no comparison. The ceiling is specific "
        "to bacterial reconstructions: the compound is in the archaeal reaction "
        "set, so a run carved with "
        "<code>--set carveme--universe=archaea</code> is not subject to it, "
        "though carving may still drop it there.</p>")


# How many blocked precursors are worth naming. Past a handful the model is
# short of a pathway rather than a metabolite, and the list stops being a
# diagnosis: `116_2` on M9 misses 26 of 53 and on LB exactly one.
_PRECURSOR_NAME_BUDGET = 4

# The measured rescuer sets hold four compounds at most. Past twice that the
# sentence is longer than the block it describes.
_RESCUER_NAME_BUDGET = 8


def _rescuer_note(rescues: dict[str, list[str]], named: list[str]) -> str:
    """What would unblock the compounds marked `upstream`, per genome.

    One set per genome rather than one list per blocked compound, because the
    per-compound version repeats itself: in the *E. faecium* drafts measured,
    four of six and five of nine blocked compounds have the identical rescuer
    list, and every rescuer in either model is one of four compounds. See
    `biosynthesis.rescuers`.

    Empty when nothing is blocked upstream anywhere, which is most sets — of
    the models measured, only the *E. faecium* and *M. genitalium* drafts have
    any.
    """
    by_name = {c.bigg: c.name for c in PANEL}
    lines = []
    for sample in named:
        found = rescues.get(sample)
        if not found:
            continue
        if len(found) <= _RESCUER_NAME_BUDGET:
            which = ", ".join(html.escape(by_name.get(b, b)) for b in found)
        else:
            which = f"{len(found)} compounds on the panel"
        lines.append(f"{html.escape(sample)} — {which}")
    if not lines:
        return ""
    return ('<p class="note">What would unblock the compounds marked '
            f"<em>upstream</em>, if the genome were given it: {'; '.join(lines)}. "
            "Supplying any one of these on the minimal medium restores at least "
            "one blocked compound. None of them is something the genome can "
            "already make — if it were, the compound it rescues would not be "
            "blocked — so each name here is itself <em>upstream</em> or "
            "<em>no route</em>, and the block is shared rather than resolved.</p>")


# What a status in a growth cell means, for the two a real model produces.
# `infeasible` is a fact about the model; `error` is the solver giving up, and
# says nothing about it — see `biosynthesis._Probe._solve`.
_STATUS_CAUSE = {
    "infeasible": "An infeasible model has a constraint no medium here can meet, "
                  "usually a maintenance reaction with a lower bound it cannot "
                  "pay, so nothing in this section describes it.",
    "error": "An error is the solver giving up on the problem rather than "
             "finding no solution: it says nothing about the model, and the "
             "rest of that model's rows can still stand.",
}


def _unsolved_note(unsolved: dict[str, str], total: int) -> str:
    """Models whose complete-medium growth cell holds a status, not a number.

    On the complete medium a status is the one result here that says the model
    is broken rather than fastidious — that row exists to show the model can be
    solved at all. Never seen on a CarveMe draft, which carries no maintenance
    floor and has never made the solver raise. Said only when it happens.
    """
    if not unsolved:
        return ""
    listed = ", ".join(f"{html.escape(s)} ({html.escape(v)})"
                       for s, v in unsolved.items())
    causes = " ".join(_STATUS_CAUSE[v] for v in sorted(set(unsolved.values()))
                      if v in _STATUS_CAUSE)
    return (f'<p class="summary"><strong>{len(unsolved)} of {total} models could '
            "not be solved even on the complete medium</strong>, the row that "
            f"exists to show a model can be solved at all: {listed}. {causes}</p>")


class _MediumRow(NamedTuple):
    """One row of a biosynthesis media table, read by `MEDIA_HEADER` name."""

    cell: str              # the growth cell as written: a rate, or a status
    growth: float | None   # the rate, or None where the cell is a status
    present: int | None    # how many of the medium's compounds have an exchange
    missing: list[str]     # the ones that do not
    unreachable: list[str]  # `SOURCES` elements, M9 family only
    reached: str           # e.g. "52/53"; empty on a medium that grew
    blocked: list[str]     # the biomass precursors it could not make


def _read_named(path: Path) -> list[dict[str, str]]:
    """A TSV's rows as dicts keyed by the file's own header row.

    By name rather than by position, so a table written before a column
    existed, or one a rule is still writing, simply lacks that key; the fields
    a short row does not reach are empty. This is the one place the
    biosynthesis tables are read defensively.
    """
    rows = _read_tsv(path)
    if not rows:
        return []
    header = rows[0]
    return [{name: row[i].strip() if i < len(row) else ""
             for i, name in enumerate(header)} for row in rows[1:]]


def _number(text: str) -> float | None:
    try:
        return float(text)
    except ValueError:
        return None


def _read_media(path: Path) -> dict[str, _MediumRow]:
    """A model's media table, by medium. A row with no growth cell is skipped."""
    out = {}
    for row in _read_named(path):
        cell = row.get("growth", "")
        if not row.get("medium") or not cell:
            continue
        present = _number(row.get("present", ""))
        out[row["medium"]] = _MediumRow(
            cell, _number(cell), None if present is None else int(present),
            row.get("missing", "").split(), row.get("unreachable", "").split(),
            row.get("precursors", ""), row.get("blocked", "").split())
    return out


def _read_panel(path: Path) -> tuple[dict[str, str], list[str]]:
    """A model's verdicts by compound, and the compounds flagged as rescuers.

    An older table has no `rescues` column and so flags none.
    """
    rows = [r for r in _read_named(path) if r.get("compound") and r.get("verdict")]
    return ({r["compound"]: r["verdict"] for r in rows},
            [r["compound"] for r in rows if r.get("rescues")])


def _grew(rows: dict[str, _MediumRow]) -> bool:
    """Whether a model grows on any defined medium.

    The complete medium is not one: it is the control that the model can be
    solved at all, and almost every draft grows on it. The summary's count and
    `_closest_note` both use this, so they cannot disagree about a model.
    """
    return any((rows[name].growth or 0.0) > 0 for name in _DEFINED_MEDIA
               if name in rows)


def _closest_note(media: dict[str, dict[str, _MediumRow]]) -> str:
    """For each model that grew on no defined medium, the one it came closest on.

    Which is the question a column of zeros raises: growth is one bit, and the
    thing worth knowing is what the model was short of. The closest medium is
    the one with the fewest unreachable biomass precursors, because that is
    where the answer is a metabolite rather than a pathway — `116_2` misses 26
    of 53 on M9 and exactly one, menaquinol-8, on LB.

    **Only models that grew nowhere.** It used to take any model with a medium
    it failed on, under a sentence calling them models that did not grow: the
    1.5.0 *E. coli* draft, at 4.83 h⁻¹ on LB, was listed for failing
    anaerobically. Five of the six benchmark drafts were, and so would any
    strict aerobe be.
    """
    lines = []
    for sample, rows in media.items():
        if _grew(rows):
            continue
        # A medium that grew has no `precursors` cell, so these all failed.
        failed = [(name, row) for name, row in rows.items() if "/" in row.reached]
        if not failed:
            continue
        name, row = min(failed, key=lambda item: len(item[1].blocked))
        named = (": " + ", ".join(html.escape(b) for b in row.blocked)
                 if 0 < len(row.blocked) <= _PRECURSOR_NAME_BUDGET else "")
        lines.append(f"{html.escape(sample)} reaches {html.escape(row.reached)} "
                     f"on {html.escape(name)}{named}")
    if not lines:
        return ""
    return ('<p class="note">What each model that grew on no defined medium was '
            "short of, on the medium it came closest on — the biomass "
            "precursors its own objective reaction needs and it cannot make. "
            f"{'; '.join(lines)}. A model missing one metabolite is a curation "
            "away from growing; one missing a dozen is missing a pathway.</p>")


def _section_biosynthesis(tool: Tool, ctx: Context, workdir: Path) -> str:
    """What each genome can build, and what it has to be given.

    Three states per compound rather than two, and a grid rather than a table:
    30 compounds is more columns than a table holds, and the comparison a
    reader wants is down a column — which genome differs from the others.

    Both tables are read by column name (`_read_named`), because a run's tables
    outlive the code that wrote them and `--report-only` re-renders old runs.
    """
    verdicts: dict[str, dict[str, str]] = {}
    rescues: dict[str, list[str]] = {}
    media: dict[str, dict[str, _MediumRow]] = {}
    for sample in ctx.samples:
        panel = ctx.sample_out(sample, "biosynthesis", f"{sample}.tsv")
        if panel.exists():
            verdicts[sample], found = _read_panel(panel)
            if found:
                rescues[sample] = found
        table = ctx.sample_out(sample, "biosynthesis", f"{sample}.media.tsv")
        if table.exists():
            media[sample] = _read_media(table)
    if not verdicts:
        return '<p class="missing">No capability tables.</p>'

    counts: dict[str, list[str]] = {}
    for sample, found in verdicts.items():
        tally = {k: 0 for k in (DE_NOVO, UPSTREAM, NO_ROUTE, ABSENT)}
        # Over `PANEL`, not over whatever rows the file happens to have, and
        # defaulting the same way the grid does. The table is read as a
        # breakdown of the count in the sentence above it, so it has to be over
        # the same compounds: a run whose tables were written by an older
        # biosynthesis.py carries rows for compounds since dropped, and tallying
        # those put "30 building blocks per genome" above a table summing to 32.
        # Found re-rendering the docs showcase, whose tables are from 2026-09-08
        # when the panel still had biotin and ubiquinone-8 — which is exactly
        # what `--report-only` invites.
        for compound in PANEL:
            verdict = found.get(compound.bigg, ABSENT)
            if verdict in tally:
                tally[verdict] += 1
        counts[sample] = [sample, str(tally[DE_NOVO]), str(tally[UPSTREAM]),
                          str(tally[NO_ROUTE]), str(tally[ABSENT])]
    rows, absent = _in_sample_order(counts, ctx.samples, 5)

    # Only the genomes that produced a table get a grid row, and the summary
    # above already says which did not — a blank grid row would read as a
    # genome that makes everything.
    named = [s for s in ctx.samples if s in verdicts]
    fracs, cells, notes = [], [], []
    for sample in named:
        found = verdicts[sample]
        fracs.append([_SHADE_BY_VERDICT.get(found.get(c.bigg, ABSENT)) for c in PANEL])
        cells.append([_GLYPH_BY_VERDICT.get(found.get(c.bigg, ABSENT), "") for c in PANEL])
        notes.append(str(sum(1 for c in PANEL if found.get(c.bigg) == NO_ROUTE)))

    varying = [c for c in PANEL
               if len({verdicts[s].get(c.bigg, ABSENT) for s in named}) > 1]

    # M9 is the medium `de_novo` is measured on, so a model that cannot reach
    # carbon or nitrogen from it, or has no solution on it, answers `de_novo`
    # to nothing and its row says nothing about the genome. Said here, beside
    # the counts a reader would quote, rather than left to the media table
    # further down: on 2026-09-08 four of eight models could not reach
    # ammonium and all four reported 0 of 32, while the media table's
    # `present` count read a reassuring 17 of 20.
    starved = {}
    for sample in named:
        m9 = media.get(sample, {}).get("M9")
        if m9 is None:
            continue
        # On an infeasible M9 every probe fails, the source check with them, so
        # only the infeasibility is the reason.
        reasons = [INFEASIBLE] if m9.cell == INFEASIBLE else m9.unreachable
        if reasons:
            starved[sample] = reasons

    parts = [
        f'<p class="summary">{len(PANEL)} building blocks per genome. '
        "<em>De novo</em> is a complete route from a minimal medium. "
        "<em>Upstream</em> and <em>no route</em> are both things the genome has "
        "to be given on that medium, and the difference between them is the "
        "reason: <em>upstream</em> means the route is there and another compound "
        "on the list is what is missing, <em>no route</em> means nothing on the "
        "medium or the list leads to it — for a cofactor, often that the genome "
        "can use the vitamin but not make it. These describe the draft model, not "
        "the organism — see the notes above.</p>",
        _table(rows, header=["Genome", "De novo", "Upstream", "No route",
                             "Not in model"]),
        _absent_note(absent, len(ctx.samples)),
        _starved_note(starved, len(named)),
        _ceiling_note(named, verdicts),
        "<h3>Building blocks per genome</h3>",
        '<p class="summary">Darkest is <em>no route</em> (×), mid is '
        "<em>upstream</em> (~), lightest is <em>de novo</em>, and an unshaded "
        "cell (·) is a compound this model does not contain. The glyphs appear "
        "where the grid is wide enough for them. The figure after each row is "
        "the genome's <em>no route</em> count.</p>",
        _grid(named, [c.name for c in PANEL], fracs, "183,121,31",
              row_notes=notes, cell_values=cells,
              label="building blocks each genome can make"),
    ]
    if len(named) > 1:
        parts.append(
            f'<p class="note">{len(varying)} of {len(PANEL)} compounds differ '
            f"between these {len(named)} genomes"
            + _biosynthesis_naming(varying)
            + " A column that is the same everywhere carries no comparative "
            "information, and can be a real lineage character as easily as a gap "
            "in the reaction database.</p>")
    parts.append(_rescuer_note(rescues, named))

    if media:
        grew = [s for s in named if _grew(media.get(s, {}))]
        present = [rows["LB"].present for rows in media.values()
                   if "LB" in rows and rows["LB"].present is not None]
        mrows = {sample: [sample, *(rows[name].cell if name in rows else "—"
                                    for name, _ in _MEDIA_COLUMNS)]
                 for sample, rows in media.items()}
        ordered, missing = _in_sample_order(mrows, ctx.samples, 6)
        parts += [
            "<h3>Growth on the reference media</h3>",
            '<p class="summary">The feasibility check to make before running flux '
            "balance analysis on these models, in h⁻¹, with every compound capped "
            "at 10 mmol/gDW/h. Not a growth rate to quote — the cap applies to "
            f"oxygen too. {len(grew)} of {len(named)} genomes grow on any defined "
            "medium here; the complete medium is the control that the model is "
            "feasible at all.</p>",
            _table(ordered, header=["Genome", *[label for _, label in _MEDIA_COLUMNS]]),
            _absent_note(missing, len(ctx.samples)),
            # A growth cell that is a word is a solver status: on the complete
            # medium, a model that cannot be solved at all.
            _unsolved_note({s: rows[COMPLETE].cell for s, rows in media.items()
                            if COMPLETE in rows and rows[COMPLETE].growth is None},
                           len(media)),
            _closest_note(media),
        ]
        # How much of LB arrived, and deliberately no causal claim attached to
        # it. The note that used to stand here said a zero on a rich medium is
        # usually missing transport and cited this span as the evidence; it is
        # not evidence, because a *R. solanacearum* draft and an *S. aureus* one
        # both carry 51 of LB's 65 and grow 0.7714 and 0.0000. What separates
        # them is the biomass precursor named above.
        if present:
            lo, hi = min(present), max(present)
            span = f"{lo}" if lo == hi else f"{lo}–{hi}"
            parts.append(
                '<p class="note">These models carry exchange reactions for '
                f"{span} of LB's {len(LB)} compounds, so a zero on the rich "
                "medium is partly a question of how much of it arrived. It does "
                "not settle one: at equal coverage some drafts grow and others "
                "do not.</p>")
        # The compounds themselves, for the minimal medium only. A count cannot
        # distinguish a missing trace metal from a missing nitrogen source, and
        # the ids are what a reader checks against the medium definition.
        gone = {sample: rows["M9"].missing for sample, rows in media.items()
                if "M9" in rows and rows["M9"].missing}
        if gone:
            listed = ", ".join(
                f"{html.escape(s)} ({', '.join(html.escape(c) for c in ids)})"
                for s, ids in gone.items())
            parts.append(
                '<p class="note">M9 compounds these models have no exchange '
                f"reaction for: {listed}. Whether that matters depends on which "
                "compound it is, which is what the line above the grid "
                "reports.</p>")

    return "".join(parts)


SECTIONS = {
    "mimag": _section_mimag,  # a view: rendered first, and it has no fallback
    "carveme": _section_carveme,
    "biosynthesis": _section_biosynthesis,
    "seqkit": _section_seqkit,
    "checkm2": _section_checkm2,
    "gtdbtk": _section_gtdbtk,
    "bakta": _section_bakta,
    "amrfinder": _section_amrfinder,
    "mashtree": _section_tree,
    "treecluster": _section_treecluster,
    "mlst": _section_mlst,
    "skani": _section_skani,
    "snp-dists": _section_snp_dists,
    "panaroo": _section_panaroo,
    "fasttree": _section_tree,  # same phylogram renderer, its own newick
}


def _about(name: str) -> str:
    """The explanatory block for one tool or view, or nothing without guidance.

    Every string here is tool-independent prose from `guidance.py`, but it is
    escaped anyway: the alternative is a module where some fields may contain
    markup and some may not, which is the kind of distinction that stops being
    true the first time someone adds an entry.
    """
    entry = GUIDANCE.get(name)
    if entry is None:
        return ""

    parts = [
        f"<p>{html.escape(entry.blurb)}</p>",
        f'<p class="method">{html.escape(entry.method)}</p>',
    ]

    if entry.reading:
        items = "".join(
            f"<dt>{html.escape(label)}</dt><dd>{html.escape(text)}</dd>"
            for label, text in entry.reading
        )
        parts.append(f"<h4>Reading this section</h4><dl>{items}</dl>")

    if entry.caveats:
        items = "".join(f"<li>{html.escape(c)}</li>" for c in entry.caveats)
        parts.append(f"<h4>What this cannot tell you</h4><ul>{items}</ul>")

    papers = [entry.citation, *entry.also]
    cites = "; ".join(
        f'{html.escape(c.text)} <a href="{html.escape(c.url)}">doi:{html.escape(c.doi)}</a>'
        for c in papers
    )
    parts.append(f'<p class="cite">{cites}</p>')

    return ('<details class="about"><summary>What this is, and how to read it'
            f'</summary><div>{"".join(parts)}</div></details>')


def _methods(names: list[str]) -> str:
    """Every paper behind the tools that actually ran.

    At the end rather than the top, and flat rather than per-tool, because its
    job is to be pasted into a manuscript's methods section — which is also why
    a tool that produced no output must not appear in it.
    """
    papers = citations(names)
    if not papers:
        return ""
    items = []
    for c in papers:
        note = f' <span class="aside">{html.escape(c.note)}</span>' if c.note else ""
        items.append(
            f'<li>{html.escape(c.text)}. '
            f'<a href="{html.escape(c.url)}">doi:{html.escape(c.doi)}</a>{note}</li>'
        )
    return (
        '<h2 id="methods">Methods and citations</h2>'
        '<p class="summary">Every tool that produced output above, and the '
        "underlying methods it runs. Please cite these alongside CompareM2.</p>"
        f'<ol class="refs">{"".join(items)}</ol>'
    )


def _fallback(tool: Tool, ctx: Context, workdir: Path, samples: int = 0) -> str:
    """A plain table of the tool's first output. Every tool gets at least this."""
    outputs = list(tool.outputs(ctx))
    # One row per genome plus a header is the floor: a 50-row cap silently
    # truncated any per-genome fallback on a set bigger than that.
    cap = max(51, samples + 1)
    for path in outputs:
        if path.exists() and path.suffix in {".tsv", ".txt", ".Rtab"}:
            rows = _read_tsv(path, limit=cap + 1)
            notes = []
            if len(rows) > cap:
                rows = rows[:cap]
                notes.append(f"First {cap - 1:,} rows.")
            if any(len(c) > _UNDESIGNED_CELL_CHARS for r in rows for c in r):
                notes.append("Long values are clipped — hover a cell for the "
                             f"whole text, or read {html.escape(path.name)} "
                             "for the table itself.")
            note = f'<p class="note">{" ".join(notes)}</p>' if notes else ""
            return _table(rows, clip=True) + note
    shown = ", ".join(html.escape(p.name) for p in outputs)
    return f'<p class="missing">Produced {shown}; no table renderer yet.</p>'


def render_report(registry: Registry, selected: list[str] | None, workdir: Path,
                  databases: Path, samples: tuple[str, ...],
                  title: str | None = None, command: str | None = None,
                  found: Mapping[str, Completion] | None = None) -> Path:
    """Write the report and return its path.

    `found` is a `completions()` map the caller has already read from this
    directory; without one, the report reads it itself.
    """
    if found is None:
        found = completions(registry, selected, workdir, databases, samples)
    sections: list[str] = []
    toc: list[str] = []
    shown = 0
    ran: list[str] = []

    def section(name: str, summary: str, body: str) -> None:
        anchor = html.escape(name)
        toc.append(f'<a href="#{anchor}">{anchor}</a>')
        sections.extend([
            f'<h2 id="{anchor}">{anchor}</h2>',
            f'<p class="summary">{html.escape(summary)}</p>',
            _about(name),
            body,
        ])

    # Views first: each reads across the sections below it, and the one there
    # is, MIMAG's tiers, decides how to read the rest. Rendered on the same
    # threshold as a tool's section, `started`, for every tool it reads, so a
    # partial run shows the genomes that have both. A view has no fallback
    # table, so it must have a renderer; a test holds every view to that.
    for view in registry.views_for(selected):
        if not all(found[need].started for need in view.needs):
            continue
        ran.append(view.name)
        set_ctx = Context(workdir, databases, 1, samples, sample=None)
        section(view.name, view.summary, SECTIONS[view.name](view, set_ctx, workdir))

    for tool in registry.closure(selected):
        ctx = Context(workdir, databases, tool.threads, samples,
                      sample=samples[0] if tool.scope is Scope.GENOME else None)
        # `started`, not `done`: a section appears as soon as anything is there,
        # so a partial run stays readable. Each renderer checks the file it
        # reads for itself.
        if not found[tool.name].started:
            continue
        shown += 1
        ran.append(tool.name)
        renderer = SECTIONS.get(tool.name)
        body = (renderer(tool, ctx, workdir) if renderer
                else _fallback(tool, ctx, workdir, len(samples)))
        section(tool.name, tool.summary, body)

    if not shown:
        sections.append('<p class="missing">No results yet.</p>')
    methods = _methods(ran)
    if methods:
        toc.append('<a href="#methods">methods</a>')

    heading = html.escape(title or workdir.name)
    total = len(registry.closure(selected))
    # Provenance at the top, not the bottom: this file is meant to be copied off
    # a cluster and read somewhere else, where when it was made and by what are
    # the first two questions.
    meta = [f"CompareM2 {__version__}",
            datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")]
    if command:
        meta.append(f"<code>{html.escape(command)}</code>")

    parts = [
        '<!doctype html><html lang="en"><head><meta charset="utf-8">',
        '<meta name="viewport" content="width=device-width, initial-scale=1">',
        f'<link rel="icon" href="{FAVICON}">',
        f"<title>{heading}</title><style>{CSS}</style></head><body>",
        f'<h1>{_mark("var(--accent)", "var(--tint)", cls="mark")}{heading}</h1>',
        f'<p class="sub">{len(samples)} assemblies &middot; '
        f"{shown} of {total} tools produced output</p>",
        f'<p class="meta">{" &middot; ".join(meta)}</p>',
    ]
    if toc:
        parts.append(
            # A space after each separator, or the links and slashes are one
            # unbreakable word: 764px of it, which scrolled the whole page
            # sideways on a phone. No-break before, so a line ends on a slash.
            '<nav class="toc">'
            + '&#160;<span class="sep">/</span> '.join(toc)
            + "</nav>"
        )
    parts += sections
    parts.append(methods)
    parts.append(f"<footer>CompareM2 {__version__} — {heading}</footer></body></html>")

    path = workdir / "report.html"
    path.write_text("".join(parts))
    return path
