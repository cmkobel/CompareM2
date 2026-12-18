"""Keyboard-driven interface.

The point is that a non-bioinformatician should be able to see what will run,
what it will cost to install, and how far along it is, without reading a manual
or a scrolling wall of Snakemake output.

Tool state comes from `catalogue.py` and progress from `runner.Event`, so this
module knows nothing about Snakemake and nothing about which tools exist.

Opening state comes from the output directory. A tool's declared outputs are
the same thing Snakemake's resumability is decided on, so what the table says
on startup is what a re-run would actually skip.
"""

from __future__ import annotations

import os
import shlex
import sys
import threading
from pathlib import Path
from time import monotonic

from rich.cells import cell_len
from textual.app import App, ComposeResult
from textual.containers import Horizontal, Vertical
# textual, not rich: rich is textual's dependency rather than this package's.
# `cell_len` above is the exception — textual re-exports no equivalent, and the
# question it answers is how wide a string draws, which is rich's to answer.
from textual.markup import escape
from textual.screen import ModalScreen
from textual.timer import Timer
from textual.widgets import DataTable, Footer, Header, ProgressBar, RichLog, Static

from .catalogue import CATALOGUE
from .cli import any_outputs_exist, lock_files, run_hook, run_settings, unlock
from .report import render_report
from .runner import Event, run, snakemake_alive, stop_scheduling
from .snakefile import prepare
from .tools import Completion, completions, counted, human_bytes

PENDING, RUNNING, DONE, FAILED, SKIPPED, NOT_RUN = "·", "▸", "✓", "✗", "–", "○"
# Results found on disk when the interface opened, as against results this
# session produced. Distinct from DONE on purpose: "done" is something the user
# watched happen, and claiming it for a file left by a run last week would put
# this session's name on someone else's output.
EXISTS, PARTIAL = "◆", "◐"
LABEL = {PENDING: "pending", RUNNING: "running", DONE: "done",
         FAILED: "failed", SKIPPED: "not selected", NOT_RUN: "not run",
         EXISTS: "already run", PARTIAL: "part-finished"}

# The same states said in the words a database takes. A download is not an
# analysis: `already run` over GTDB is the wrong noun, and `pending` does not
# say the thing the user is deciding about, which is whether pressing `r` is
# about to fetch 60.8 GB. EXISTS and DONE stay distinct for the reason above —
# one was found here, the other was watched arriving.
DB_LABEL = {PENDING: "to download", RUNNING: "downloading", DONE: "downloaded",
            FAILED: "failed", NOT_RUN: "to download", EXISTS: "present",
            PARTIAL: "part-fetched",
            # A database no selected tool needs. `to download` over it would be
            # a promise nothing in the DAG is going to keep, and the tool rows
            # already say `not selected` in exactly this position.
            SKIPPED: "not needed"}

# The selection column. These were `[x]`, `[+]` and `[ ]` and rendered as
# nothing at all: a DataTable cell given a `str` is parsed as Rich markup, and
# `[x]` is a tag, not text. The selection UI had no visible selection.
MARK_ON, MARK_DEP, MARK_OFF = "▣", "▨", "▢"
# A database is never selected directly — it is pulled in by whichever tool
# needs it — so its row gets the dependency mark or nothing at all. An empty
# checkbox would be an offer the row cannot honour.
MARK_NONE = " "

# Liveness. A run's first minutes are silent — the DAG, then conda solving six
# environments — and a still screen in that state is indistinguishable from a
# hung one. The frames are driven by a Textual timer on the UI thread, which is
# the property that makes them worth having: if the interface is genuinely
# blocked, the spinner stops with it rather than reassuring the user it hasn't.
SPINNER = "⠋⠙⠹⠸⠼⠴⠦⠧⠇⠏"
SPINNER_INTERVAL = 0.1  # 10 fps reads as motion; the clock only needs 1 Hz

# What the activity line says when no job is running. Three distinct cases, and
# they are worth distinguishing: the first is where minutes go on a first run,
# and the last is where they go at the end of a long one.
STARTING = "starting up — the DAG, and tool environments on a first run"
WAITING = "no job running — waiting on Snakemake"
REPORTING = "collecting outputs and writing the report"


# How much of the header's samples row the names may take. The row has to stay
# one line — `#where` is fixed chrome above a table that already scrolls on an
# 80x24 terminal — and the label and the source directory need the rest of the
# width. Anything past this is a count, and the full list is behind `s`.
SUMMARY_BUDGET = 48


def elapsed_text(seconds: float) -> str:
    """`3s`, `4m 12s`. Whole seconds, so a short run does not read `0m 3s`."""
    total = int(seconds)
    return f"{total}s" if total < 60 else f"{total // 60}m {total % 60:02d}s"


def one_line(text: str) -> str:
    """A user-supplied string with nothing in it that can claim a second row.

    A directory may contain a newline — it is a legal byte in a path — and the
    header block is five rows on the promise that nothing in it wraps.
    `text-wrap: nowrap` does not defend against this: the break is in the
    content, not the layout, so it stole a row from the tool table and, in a
    table cell, dropped everything after it.
    """
    return " ".join(text.split())


def sample_summary(samples: tuple[str, ...], budget: int = SUMMARY_BUDGET) -> str:
    """The sample names that fit on one line, and a count for the rest.

    Budgeted by the width the names actually occupy rather than by a fixed
    number of names: sample names come from filenames, and three of
    `GCF_000005845_2_ASM584v2_genomic` is already wider than a terminal. The
    first name is always shown even when it alone busts the budget — a row that
    says only `+6 more` answers nothing.

    Width, not `len()`: CJK names are one character and two cells each, so six
    of them cost 40 against the budget and 70 on the screen, and the source
    directory — the column that catches a glob pointing at the wrong place —
    was pushed off the end by the ellipsis.
    """
    if not samples:
        return "none"
    shown: list[str] = []
    used = 0
    for name in samples:
        cost = cell_len(name) + (2 if shown else 0)
        if shown and used + cost > budget:
            break
        shown.append(name)
        used += cost
    rest = len(samples) - len(shown)
    line = ", ".join(shown)
    return f"{line} +{rest} more" if rest else line


def file_size(path: Path) -> str:
    """An input's size, or what is wrong with it.

    `missing` is a real state rather than a defensive branch: every input is a
    symlink into `<workdir>/samples/` by the time this runs, and a link left by
    an earlier run whose assemblies have since moved dangles. Saying so here is
    cheaper than finding out from inside a tool.

    No `directory`: `cli.py` refuses one before the interface opens. It used
    to arrive here as `4.1 kB`, a plausible size for a small plasmid.
    """
    try:
        return human_bytes(path.stat().st_size)
    except OSError:
        return "missing"


def sample_rows(samples: tuple[str, ...],
                inputs: list[Path]) -> list[tuple[str, str, str]]:
    """One row per sample: the name every tool will use, its file, its size.

    Paired by index, because `cli.canonicalise()` derives the names from the
    inputs in that order. If the two lengths disagree the pairing is dropped
    rather than guessed — a sample shown against the wrong file is worse than a
    sample shown against none, and the TUI is constructed with no inputs in
    several tests and from `--setup`-shaped paths.

    The file column is a bare filename, which is unambiguous by construction:
    `canonicalise()` refuses a run whose inputs slug to the same sample name,
    so two rows cannot show the same one. The exception is inputs gathered from
    several directories, where the parent is prepended — it is then the only
    thing telling `batch1/ecoli.fna` from `batch2/ecoli.fasta`.

    And the parent *name* only when that is enough to tell them apart. Two
    directories can share one: `a/batch` and `b/batch` both prefix `batch/`,
    which disambiguates nothing while the header row asserts `2 directories`
    over rows that appear to come from one. Then the whole parent path goes in,
    which the dialog has the width for.
    """
    if len(inputs) != len(samples):
        return [(name, "", "") for name in samples]
    parents = {path.parent for path in inputs}
    ambiguous = len({parent.name for parent in parents}) < len(parents)

    def label(path: Path) -> str:
        if len(parents) == 1:
            return path.name
        return f"{path.parent if ambiguous else path.parent.name}/{path.name}"

    return [(name, one_line(label(path)), file_size(path))
            for name, path in zip(samples, inputs)]


def renamed(samples: tuple[str, ...], inputs: list[Path]) -> int:
    """How many sample names are not their file's stem.

    `cli.canonicalise()` prints this to stderr as it happens — and the TUI then
    takes the alternate screen and wipes it, so the one place a user could see
    that `116_2 duplicate.fna` became `116_2_duplicate` was a scrollback they
    never get back.
    """
    if len(inputs) != len(samples):
        return 0
    return sum(1 for name, path in zip(samples, inputs) if name != path.stem)


class ConfirmUnlock(ModalScreen[bool]):
    """Ask before clearing a lock, and say what cannot be known.

    Snakemake refuses to start on a locked directory, and the way out is
    `--unlock` — which means quitting the interface, finding the right
    `--output`, and typing a second command. So the interface offers it.

    It asks first, and this is the one dialog in the application, because the
    question is not "are you sure" but "is something else running": a lock file
    carries a list of paths and no PID, so neither the user nor this code can
    tell a dead run's lock from a live one's. Clearing a live one puts two
    Snakemake processes on the same outputs.
    """

    BINDINGS = [
        ("y", "yes", "Unlock"),
        ("n", "no", "Cancel"),
        ("escape", "no", "Cancel"),
    ]

    def __init__(self, workdir: Path, locks: int) -> None:
        super().__init__()
        self.workdir = workdir
        self.locks = locks

    def compose(self) -> ComposeResult:
        files = "1 lock file" if self.locks == 1 else f"{self.locks} lock files"
        yield Static(
            f"[bold]Unlock the output directory?[/]\n\n"
            f"{escape(str(self.workdir))}\n"
            f"[dim]{files} in .snakemake/locks/[/]\n\n"
            "Snakemake locks a directory while it runs and leaves the lock "
            "behind if it was killed. A lock file lists paths and no process "
            "id, so [bold]this cannot tell you whether that run is still "
            "alive[/] — check that nothing else is writing here before you "
            "say yes. Two Snakemake runs over one directory corrupt each "
            "other's outputs.\n\n"
            "[dim]y unlock · n cancel[/]",
            id="confirm")

    def action_yes(self) -> None:
        self.dismiss(True)

    def action_no(self) -> None:
        self.dismiss(False)


class ConfirmQuit(ModalScreen[str]):
    """Ask before leaving, and say what happens to the jobs.

    Quitting mid-run is silent about the one thing that matters, and what it is
    silent about was measured rather than assumed (Textual 8.2.8, a probe with
    this module's shape): `App.run()` returns in 1.52 s, the worker's next
    `call_from_thread` raises `App is not running` about a second later — so
    Snakemake stops being driven almost at once — and the child process
    **survived its parent** and finished its work twenty seconds on. Nothing
    downstream starts, no report is written, and Snakemake's lock stays on the
    output directory.

    So the dialog says which of the two situations the user is in, because they
    need different things done about them: with a profile the jobs are in a
    queue that does not care that this process is gone, and without one they
    are child processes of it. `s` acts on either — see `cancel.py` for why
    each half has to be done by hand.

    That probe's events kept arriving. With a real job running for minutes and
    none arriving, neither the return nor the stop held, and Snakemake started
    another job after the key. `ComparemTUI.departing()` is where both are now
    made true.

    Returns `quit`, `stop` or `stay`.
    """

    BINDINGS = [
        ("y", "quit", "Quit"),
        ("s", "stop", "Quit and stop the jobs"),
        ("n", "stay", "Stay"),
        ("escape", "stay", "Stay"),
    ]

    def __init__(self, in_flight: bool, running: int,
                 profile: str | None, downloads: int = 0) -> None:
        super().__init__()
        # Two different questions: whether a run is going at all, and how many
        # of its jobs have started. A first run spends its first minutes
        # solving conda environments with nothing started, and "0 jobs running"
        # would read as "nothing to lose" at exactly the wrong moment.
        self.in_flight = in_flight
        self.running = running
        self.profile = profile
        # How many of those are database fetches. Kept separate because under a
        # profile the sentence above them is false of a download: the four
        # `download_*` rules are `localrules`, so they run here as children of
        # this process while everything else is in the queue. `departure()`
        # already knows this and calls `stop_local()` under a profile too.
        self.downloads = downloads

    def compose(self) -> ComposeResult:
        yield Static(self.text(), id="confirm")

    def text(self) -> str:
        if not self.in_flight:
            # Thin on purpose. There is no consequence to state, and "are you
            # sure" is the dialog this application does not otherwise have.
            return ("[bold]Quit?[/]\n\nNothing is running.\n\n"
                    "[dim]y quit · n stay[/]")
        # `started` under a profile, because a job this interface has not been
        # told about may still be sitting in the queue: what is counted here is
        # what Snakemake said began, which is a floor and not a total.
        state = "started" if self.profile else "running"
        jobs = ("no job has started yet" if not self.running else
                f"1 job {state}" if self.running == 1 else
                f"{self.running} jobs {state}")
        where = (f"[dim]{jobs} · profile {escape(self.profile)}[/]"
                 if self.profile else f"[dim]{jobs} · on this machine[/]")
        what = (
            "Jobs already submitted [bold]keep running[/] — the queue does not "
            "care that this process is gone. Nothing further is submitted."
            if self.profile else
            "Jobs already started are child processes of this one and are "
            "[bold]not killed on the way out[/] — they keep running "
            "unattended. Nothing further starts."
        )
        stop = ("[dim]s[/] quit and cancel this run's queued jobs"
                if self.profile else
                "[dim]s[/] quit and stop them")
        # Said only when one is running, and said under a profile especially:
        # the paragraph above has just told the user their jobs are safe in a
        # queue, and a download is the one job that is not.
        fetching = ""
        if self.downloads:
            which = ("A database download is" if self.downloads == 1 else
                     f"{self.downloads} database downloads are")
            fetching = (
                f"\n\n[bold]{which} in progress.[/] A download runs here "
                "rather than in the queue, so [dim]s[/] stops it."
                if self.profile else
                f"\n\n[bold]{which} in progress.[/]")
        return (
            f"[bold]Quit while a run is going?[/]\n\n{where}{fetching}\n\n"
            f"{what} No report is written. [dim]y[/] leaves the output "
            f"directory locked; [dim]s[/] releases it.\n\n"
            f"[dim]y[/] quit, leave the run going\n{stop}\n[dim]n[/] stay")

    def action_quit(self) -> None:
        self.dismiss("quit")

    def action_stop(self) -> None:
        # Nothing to stop when nothing is running, and dismissing as `stop`
        # would send the caller looking for processes that were never there.
        self.dismiss("stop" if self.in_flight else "quit")

    def action_stay(self) -> None:
        self.dismiss("stay")


class SampleList(ModalScreen[None]):
    """The genomes this run is over, in full.

    A screen rather than a pane, because the one thing known about the number
    of samples is that it is not bounded: the bundled demo is 6 and a real set
    is hundreds. Everything else in the interface is fixed chrome around a
    table that already scrolls at 80x24, so a list whose height is the sample
    count is the one shape the main screen has no room for. The header carries
    a one-line summary; this is where the rest of it lives.

    Not a confirmation, which is the other kind of screen here — nothing is
    decided, so every key closes it.
    """

    BINDINGS = [
        ("escape", "close", "Close"),
        ("s", "close", "Close"),
        ("q", "close", "Close"),
    ]

    # The dialog's own frame: two rows of border, two of padding. The only
    # constant left, because it is the only part that cannot wrap.
    FRAME = 4

    def __init__(self, samples: tuple[str, ...], inputs: list[Path],
                 source: str) -> None:
        super().__init__()
        self.samples = samples
        self.inputs = inputs
        # The same string the header's samples row shows, passed in rather than
        # recomputed: two answers to "where did these come from" that could
        # disagree would be worse than one.
        self.source = source

    # In the border rather than on a row of its own, which is not decoration:
    # it is the only thing on screen that says how to close the dialog, and as
    # a widget it was the row that got squeezed out first — at 40x12 a wrapped
    # heading and a wrapped hint together left no room for the bottom border.
    # A border subtitle costs nothing and cannot be pushed off, because the
    # border is drawn whatever else fits. `←→` because a long sample name makes
    # the table wider than the dialog, and nothing said so.
    HINT = "↑↓ ←→ scroll · s or esc close"

    def compose(self) -> ComposeResult:
        with Vertical(id="samples"):
            yield Static(self.heading(), id="samples-heading")
            yield DataTable(cursor_type="row", zebra_stripes=True)

    def heading(self) -> str:
        count = counted(len(self.samples), "assembly", "assemblies")
        where = f" [dim]from {escape(self.source)}[/]" if self.source else ""
        changed = renamed(self.samples, self.inputs)
        # Said only when it happened, and said in the imperative the user needs:
        # the name in the first column is what every output file and every
        # report row will be keyed on from here, not the name of their file.
        note = ""
        if changed:
            which = "1 name was" if changed == 1 else f"{changed} names were"
            note = (f"\n[yellow]{which} changed[/] to be usable as a path — "
                    "outputs use the left column")
        return f"[bold]{count}[/]{where}{note}"

    def fit(self) -> None:
        """Cap the table at the rows the dialog can actually draw.

        This is the difference between scrolled and clipped. A table taller
        than what encloses it is not cut off at the bottom — the widget
        believes those rows are visible, so the cursor walks down into rows
        that are not on the screen and the table never scrolls to bring them
        back. The last sample becomes unreachable.

        **One authority for the height, and this is it.** The first version had
        two — a CSS `max-height: 20` on the table and a `max-height: 90%` on the
        dialog — and they disagreed at both ends: 20 was six rows too many at
        24 rows of terminal, and at 60 rows the 90% cap clipped a table this
        method had sized to the full screen. Measured on thylakoid at 100x60,
        two samples of 250 could never be shown. Whatever bounds this table has
        to be the thing that draws it, so the dialog is auto-height and the
        number is computed here.

        **Everything that is not the table is measured, not counted.** Both of
        them wrap: the heading runs to four lines at 80 columns with a long
        output path, and the closing hint takes two at 40. Counting the hint as
        one row put the dialog's bottom border off a 12-row screen — the same
        defect as the constant it replaced, one level down.
        """
        table = self.query_one(DataTable)
        others = sum(
            child.outer_size.height + child.styles.margin.height
            for child in self.query_one("#samples").children if child is not table)
        table.styles.max_height = max(
            3, self.app.size.height - self.FRAME - others)

    def on_resize(self) -> None:
        # After the refresh, not during: the heading rewraps on the new width,
        # and its height before that is the answer to the previous question.
        self.call_after_refresh(self.fit)

    def on_mount(self) -> None:
        self.query_one("#samples").border_subtitle = self.HINT
        self.call_after_refresh(self.fit)
        table = self.query_one(DataTable)
        # Size before file, which reads oddly and survives a narrow terminal:
        # the columns are laid out left to right and whatever does not fit is
        # clipped at the dialog's edge, so the last column is the one that
        # disappears. An accession-style sample name is 32 characters and took
        # `Size` off the screen entirely at 80 columns. A clipped filename
        # loses its extension; a clipped size column loses the whole answer.
        table.add_column("Sample", key="sample")
        table.add_column("Size", key="size")
        table.add_column("File", key="file")
        for sample, source, size in sample_rows(self.samples, self.inputs):
            # The file column is escaped and the other two are not: a cell given
            # a `str` is parsed as Rich markup, and a filename may contain `[`.
            # Sample names cannot — `cli.slug()` has already replaced it.
            table.add_row(sample, size, escape(source), key=sample)

    def action_close(self) -> None:
        self.dismiss(None)


class ComparemTUI(App):
    """Pick tools, watch them run, open the report."""

    CSS = """
    Screen { layout: vertical; }
    #cost { padding: 0 1; color: $text-muted; }
    /* Five rows and never six. Wrapping is what the height budget cannot
       survive: `#where` is auto-height, so one long path on a narrow terminal
       silently takes a row from a table that already scrolls — the tools and
       databases need 19 rows and the pane gets 14 at 80x24, measured. Clipped
       with an ellipsis is a visible loss; a table one row shorter is not. */
    #where { padding: 0 1; text-wrap: nowrap; text-overflow: ellipsis; }
    #panes { height: 1fr; }
    #activity { padding: 0 1; height: 1; }
    DataTable { width: 46%; border: round $primary; }
    RichLog { width: 1fr; border: round $primary; padding: 0 1; }
    ProgressBar { padding: 0 1; }
    /* The indeterminate bar is $error by default — red, for a run that is
       merely still going. */
    Bar > .bar--indeterminate { color: $accent; }

    /* The cursor has to be visible on a terminal that has eight colours and no
       more, which is the normal case rather than a corner one: tmux ships
       `default-terminal screen`, an eight-colour TERM, so every run inside tmux
       over SSH is one. Textual's blurred cursor is $primary at 30% alpha, and
       an alpha blend is what defeats the downgrade — #0178D44C over #1E1E1E is
       #153854, which lands on ANSI 8 against a surface on ANSI 0, and
       `block-cursor-blurred-text-style` is `none`, so there is nothing else to
       tell them apart. The command palette is where it showed: its list is
       `can_focus=False` and therefore always drawn blurred, and the selected
       command was invisible. `reverse` is an SGR attribute rather than a
       colour, so it survives every colour system, and every theme — including
       the two whose surface is `ansi_default`, where no colour choice could. */
    DataTable > .datatable--cursor,
    OptionList > .option-list--option-highlighted {
        background: $surface; color: $primary; text-style: reverse;
    }
    /* Which widget has focus is carried by an attribute too, for the same
       reason: a second colour would have the same problem as the first. */
    DataTable:focus > .datatable--cursor,
    OptionList:focus > .option-list--option-highlighted {
        text-style: bold reverse;
    }

    ConfirmUnlock { align: center middle; }
    ConfirmQuit { align: center middle; }
    #confirm {
        width: 64; padding: 1 2;
        border: round $warning; background: $surface;
    }

    /* $primary, not the dialogs' $warning: nothing here is a decision. */
    SampleList { align: center middle; }
    /* Wider than the dialogs, because this one is a table and they are
       paragraphs: three columns over a 32-character accession name do not fit
       in 64, and the width the terminal has is the width to use.

       No `max-height` here on purpose — see `SampleList.fit()`. A second cap
       on the height is a second answer to the same question, and the one that
       loses is the closing hint. */
    #samples {
        width: 90%; max-width: 92; height: auto; padding: 1 2;
        border: round $primary; background: $surface;
    }
    /* Capped, so that a heading which wraps far enough to leave no room takes
       the loss itself. The hint line under the table is the only thing on
       screen that says how to close the dialog; the heading's fourth line is
       half a directory name. */
    #samples-heading { margin-bottom: 1; max-height: 4; }
    /* Overrides the 46% and the border the main screen's table carries — this
       one is inside a dialog. `height: auto` so six samples get a six-row box;
       the cap that keeps six hundred on the screen is set in `fit()`, which is
       the only place that knows how tall the screen is. */
    #samples DataTable { width: 1fr; height: auto; border: none; }
    """

    BINDINGS = [
        ("space", "toggle", "Select/deselect"),
        ("a", "all", "Select all"),
        ("n", "none", "Select none"),
        ("r", "start", "Run"),
        ("s", "samples", "Samples"),
        ("u", "unlock", "Unlock directory"),
        ("q", "quit", "Quit"),
    ]

    def __init__(self, inputs: list[Path], workdir: Path, databases: Path,
                 samples: tuple[str, ...], cores: int | None,
                 selected: list[str] | None = None,
                 overrides: dict[str, tuple[tuple[str, str], ...]] | None = None,
                 keep_going: bool = False,
                 conda_prefix: Path | None = None,
                 command: str | None = None,
                 profile: str | None = None,
                 on_report: str | None = None,
                 base: Path | None = None) -> None:
        super().__init__()
        self.inputs = inputs
        self.workdir = workdir
        self.databases = databases
        self.samples = samples
        self.cores = cores
        self.overrides = overrides
        self.keep_going = keep_going
        self.conda_prefix = conda_prefix
        # A Snakemake profile directory or name. When set, jobs go to a queue
        # instead of this machine, and the run this interface is watching is a
        # frontend process waiting on sbatch — which is the case the progress
        # display is most useful in.
        self.profile = profile
        # Passed in rather than read from sys.argv here: the CLI already
        # renders it, and the TUI's job is to display what it was given.
        self.command = command
        # `--on-report`, already resolved against `$COMPAREM2_ON_REPORT` by the
        # CLI, and the directory its relative paths mean. Both arrive resolved
        # for the same reason `command` does: precedence is one decision and it
        # is made in one place.
        self.on_report = on_report
        self.base = base
        # Seeded from `--until` when given, and otherwise empty: the user
        # chooses. Selecting all fourteen by default put gtdbtk's 60.8 GB
        # download one keypress from a user who had not read the table yet, and
        # it made the interface a confirmation step rather than a choice. `a`
        # is still one key away for anyone who does want everything.
        #
        # A view seeds the tools it reads, since a view has no row to mark:
        # `--tui --until mimag` opens on checkm2 and bakta, each toggleable.
        # Seeding the name itself would leave it in the set unseen, where no
        # key could ever remove it.
        self.selected: set[str] = (set(CATALOGUE.expand(selected))
                                   if selected else set())
        # Every database in the catalogue, and the rule name that fetches each.
        # All four are shown rather than only the ones the selection needs: the
        # row is as much an answer to "do I already have GTDB" as it is a
        # progress display, and that question does not depend on what is
        # ticked.
        self.dbs = CATALOGUE.databases(None)
        self.download_rules: list[str] = [db.rule for db in self.dbs]
        # What is already in the output directory, and the live state of this
        # session. Kept apart: the second is overwritten by every event, and the
        # first is the answer to "what did I run here last time" — which the
        # table has to keep giving for a tool the user has since deselected.
        self.disk: dict[str, str] = self.scan()
        # Databases kept in their own dict rather than folded into `self.disk`,
        # which several lines count to say "N of 14 tools already ran".
        self.db_disk: dict[str, str] = self.scan_databases()
        self.state: dict[str, str] = {**self.disk, **self.db_disk}
        # Table order, and the only list that knows a run has more moving parts
        # than there are tools. `activity_text` and `action_quit` read it: both
        # used to ask `CATALOGUE` what was running, so a 60.8 GB fetch — which
        # is a rule but not a tool — counted as nothing at all.
        self.row_order: list[str] = ([t.name for t in CATALOGUE]
                                     + self.download_rules)
        self.running = False
        self.cost_text = ""
        # The animation. `phase` is what the line says when no rule is running,
        # and it has to be maintained rather than assumed: after the last event
        # the worker is still rendering the report, and "starting up" would then
        # be a false statement at the moment a user is most likely reading it.
        self.frame = 0
        self.phase = STARTING
        self.started_at: float | None = None
        self.activity_timer: Timer | None = None
        # Whether Snakemake has said how many jobs there are. Until it has, the
        # bar has nothing to show, and a bar parked at 0% was the other half of
        # this same complaint.
        self.progress_seen = False
        # The jobs Snakemake has said began and not yet said ended, by id. The
        # quit dialog counts these, not rows: a genome-scope tool is one row
        # and a job per genome, so four running bakta jobs read "1 job started"
        # on GenomeDK on 2026-11-08, on the screen deciding whether to cancel.
        self.live_jobs: set[int] = set()
        # Whether an `error` event arrived. Read at the end of a run, because
        # "no job events" has two causes that look identical from the table —
        # everything was already up to date, or Snakemake never got as far as a
        # job — and only one of them is worth congratulating.
        self.run_error: str | None = None
        # The name the SLURM executor plugin submits every job of this run
        # under, learned from its own log line. Without it a queue cannot be
        # cancelled — see `cancel.stop_slurm()`.
        self.slurm_run_id: str | None = None
        # What the user chose on the way out, read by `launch()` after the
        # interface has given the terminal back. Recorded at the moment of the
        # decision rather than looked up afterwards: `self.running` is cleared
        # by the worker thread, which is still finishing as the app exits, so
        # reading it after `run()` returns is a race.
        self.left_mid_run = False
        self.stop_requested = False
        # Set on the way out, and handed to `run()` so the worker stops reading
        # at once rather than at Snakemake's next event — see `departing()`.
        self.leaving = threading.Event()
        # Whether the last run failed, for the exit status: a job that failed,
        # or an error from Snakemake itself, as the command line counts it.
        self.failed = False

    def scan(self, found: dict[str, Completion] | None = None) -> dict[str, str]:
        """Read the output directory: which tools already have results there.

        Opening the interface on a directory that had been run in showed
        fourteen rows of `pending`, so the only way to find out what was already
        done was to run it again and watch Snakemake skip things.

        `found` is a `completions()` map read elsewhere — at the end of a run,
        by the worker, so the walk happens off the UI thread and once.
        """
        if found is None:
            found = completions(CATALOGUE, None, self.workdir, self.databases,
                                self.samples)
        return {name: EXISTS if done.done else (PARTIAL if done.partial else PENDING)
                for name, done in found.items()}

    def scan_databases(self) -> dict[str, str]:
        """Which databases are already here, keyed by download rule name.

        One `stat` each, against the same `ready_path` the rule declares as its
        output — so this agrees with what Snakemake will decide to skip by
        construction rather than by care. There is no PARTIAL: a half-fetched
        database has no marker, which is the whole design of `ready`.
        """
        return {db.rule: (EXISTS if db.ready_path(self.databases).exists()
                          else PENDING)
                for db in self.dbs}

    def label(self, name: str, state: str) -> str:
        """A row's status in the words its kind takes."""
        return (DB_LABEL if name in self.download_rules else LABEL)[state]

    # --- layout ----------------------------------------------------

    def compose(self) -> ComposeResult:
        yield Header(show_clock=False)
        yield Static(self.where_text(), id="where")
        yield Static(id="cost")
        with Horizontal(id="panes"):
            yield DataTable(cursor_type="row", zebra_stripes=True)
            yield RichLog(highlight=False, markup=True, wrap=True)
        yield Static(id="activity")
        yield ProgressBar(total=100, show_eta=False)
        yield Footer()

    def source_text(self) -> str:
        """Where the assemblies came from — the samples row's third column.

        The same slot the other rows use for the origin of their value, and the
        same question: a glob that matched the wrong directory is as quiet a
        failure as a `$COMPAREM2_DATABASES` pointing somewhere unexpected, and
        the names alone do not show it.

        `N directories` rather than a common ancestor when the inputs are
        spread: the common ancestor of two sibling directories is a path that
        contains neither set of genomes, which is worse than a count.
        """
        if not self.inputs:
            return ""
        dirs = {path.resolve().parent for path in self.inputs}
        return (one_line(str(dirs.pop())) if len(dirs) == 1
                else counted(len(dirs), "directory", "directories"))

    def where_text(self) -> str:
        """What this run is over, and the four locations it depends on.

        Databases, tool environments and execution are settable by environment
        variable, which makes them the three settings most likely to be wrong
        without anyone noticing: all are exported once in a shell profile and
        never looked at again. The first two cost a re-download or a re-solve
        rather than an error; `$SNAKEMAKE_PROFILE` — Snakemake's own, honoured
        by `cli.resolve_profile()` — decides whether this is a queue run, which
        is why the row says where the value came from and not just what it is.

        The samples row is first because it is the subject and the rest are
        where its results go, and it is one line whatever the sample count is:
        `#where` is fixed chrome above a table that already scrolls at 80x24.
        `s` opens the full list.
        """
        rows = [("samples", sample_summary(self.samples), self.source_text())]
        rows += run_settings(self.workdir, self.databases, self.conda_prefix,
                             self.profile)
        width = max(len(what) for what, _, _ in rows)
        # Escaped: a path may contain '[', which Rich reads as a markup tag.
        return "\n".join(
            f"[dim]{what.ljust(width)}[/] {escape(where)}  [dim]{escape(origin)}[/]"
            for what, where, origin in rows)

    def on_mount(self) -> None:
        self.title = f"CompareM2 v3 — {counted(len(self.samples), 'assembly', 'assemblies')}"
        table = self.query_one(DataTable)
        # Explicit column keys: update_cell() matches on the key, not the label.
        table.add_column(" ", key="sel", width=3)
        table.add_column("Tool", key="tool", width=12)
        table.add_column("Status", key="status", width=13)
        table.add_column("What it does", key="summary")
        for tool in CATALOGUE:
            table.add_row(MARK_OFF, tool.name, LABEL[PENDING], tool.summary, key=tool.name)
        # The databases, below the tools and keyed by rule name. Their own rows
        # rather than a special case in the message, because there are three
        # separate places that were wrong about a running download and only one
        # of them is a message: the status table, the activity line, and the
        # quit dialog's count. A row fixes all three at once.
        #
        # The size goes in the summary column because it is the number the
        # decision turns on, and it is the one column with room for it.
        for db in self.dbs:
            table.add_row(MARK_NONE, db.name, DB_LABEL[PENDING],
                          f"database, {db.human_size}", key=db.rule)
        # Not refresh_cost(): nothing is selected unless `--until` seeded it,
        # and the marks and statuses have to say so before anything is drawn.
        self.sync_table()
        log = self.query_one(RichLog)
        log.write("[dim]space[/] select · [dim]a[/] all · [dim]r[/] run · [dim]q[/] quit")
        if not self.selected:
            # Said in words, because an empty selection is the one state where
            # the table looks the same whether the interface is waiting for the
            # user or has decided there is nothing to do.
            log.write("[bold]Nothing is selected[/] — pick the analyses you "
                      "want, then press [dim]r[/]")
        # Said once, in words, because the table's own answer is spread over
        # fourteen rows: a directory that has been run in before is the case
        # where "what still needs doing" is the first question.
        done = [n for n, s in self.disk.items() if s == EXISTS]
        part = [n for n, s in self.disk.items() if s == PARTIAL]
        if done:
            log.write(f"[bold]{len(done)} of {len(CATALOGUE)} tools[/] already ran "
                      "in this directory — [dim]a run re-uses their output[/]")
        if part:
            # Missing one declared output is what makes Snakemake re-run a rule,
            # so this is a statement about what pressing `r` will do.
            log.write(f"[yellow]part-finished, and will be redone:[/] "
                      f"{', '.join(sorted(part))}")
        # Said on opening rather than only on `r`: a lock is the one condition
        # that makes everything else this table promises impossible, and the
        # user is reading the log at that moment anyway.
        if lock_files(self.workdir):
            log.write("[bold yellow]The output directory is locked.[/] A run is "
                      "either still going or was killed before it could clean "
                      "up — [dim]press u to release the lock[/]")

    # --- leaving ----------------------------------------------------

    # Overriding Textual's own `quit` action rather than binding `q` to a new
    # one, so that everything which quits goes through the question: the `q`
    # key, the command palette's Quit entry, and ctrl+c — which in Textual 8
    # does not quit but points at whichever key runs the `quit` action.
    async def action_quit(self) -> None:
        # Counted over every row. Counting CATALOGUE alone meant a run whose
        # only live job was a 60.8 GB download reported "no job has started
        # yet" — the exact wording this dialog exists to avoid, offered over
        # the most expensive thing the pipeline does.
        rows = sum(1 for n in self.row_order if self.state.get(n) == RUNNING)
        # Jobs, with the rows as a floor: every running row is at least one
        # job, whether or not its start event carried an id.
        running = max(len(self.live_jobs), rows)
        downloads = sum(1 for n in self.download_rules
                        if self.state.get(n) == RUNNING)
        self.push_screen(
            ConfirmQuit(self.running, running, self.profile, downloads),
            self.departing)

    def departing(self, decision: str | None) -> None:
        if decision == "stay":
            return
        self.left_mid_run = self.running
        self.stop_requested = decision == "stop"
        # Both options promise that nothing further starts, and both have to
        # act on the key, not later. `App.run()` returns only when the worker
        # does, and the worker was waiting in the event stream for the running
        # job to finish: on thylakoid on 2026-10-12, `s` took 58 s to stop
        # anything and `y` held the terminal for nearly four minutes, and under
        # both Snakemake started another bakta in the meantime. So Snakemake is
        # told to schedule nothing more, and the stream is told to end.
        if self.running:
            stop_scheduling()
        self.leaving.set()
        self.exit()

    # --- the samples ------------------------------------------------

    def action_samples(self) -> None:
        # Allowed mid-run, unlike every other key here: it reads nothing the
        # run is writing, and "which genome is this" is a question a run makes
        # more pressing rather than less.
        self.push_screen(SampleList(self.samples, self.inputs,
                                    self.source_text()))

    # --- the lock ---------------------------------------------------

    def action_unlock(self) -> None:
        log = self.query_one(RichLog)
        if self.running:
            # This run holds the lock. Clearing it would be clearing our own.
            log.write("[dim]not while a run is going — that lock is this run's[/]")
            return
        locks = lock_files(self.workdir)
        if not locks:
            log.write(f"[dim]not locked: {escape(str(self.workdir))}[/]")
            return
        self.push_screen(ConfirmUnlock(self.workdir, len(locks)), self.unlocked)

    def unlocked(self, confirmed: bool | None) -> None:
        """What the dialog decided. Runs on the UI thread; the work does not."""
        if confirmed:
            # A subprocess, so it goes to a thread: it is quick, but a blocked
            # UI thread is the state the spinner exists to make impossible.
            self.run_worker(self.do_unlock, thread=True)
        else:
            self.query_one(RichLog).write("[dim]left locked[/]")

    def do_unlock(self) -> None:
        problem = unlock(self.workdir)
        log = self.query_one(RichLog)
        if problem:
            self.call_from_thread(log.write, f"[red]{escape(problem)}[/]")
            return
        # Re-read rather than assume: `snakemake --unlock` exiting 0 is not the
        # same statement as "there is no lock now", and the difference decides
        # whether pressing `r` is about to fail.
        left = len(lock_files(self.workdir))
        if left:
            self.call_from_thread(
                log.write, f"[yellow]still locked[/] — {left} lock files remain "
                           f"in {escape(str(self.workdir))}/.snakemake/locks/")
        else:
            self.call_from_thread(log.write, "[green]Unlocked.[/] [dim]r runs[/]")

    # --- selection -------------------------------------------------

    def refresh_cost(self) -> None:
        chosen = sorted(self.selected)
        closure = CATALOGUE.closure(chosen) if chosen else []
        # Only what is actually going to be fetched. `install_size()` totals
        # every database the selection needs whether or not it is already here,
        # so this line announced 62.5 GB on a machine that would download
        # nothing — the same defect `cli.py` fixed once and this path never
        # got. The disk is the arbiter, via each rule's own declared output.
        wanted = CATALOGUE.databases(chosen) if chosen else []
        pending = [db for db in wanted if self.db_disk.get(db.rule) != EXISTS]
        known = sum(db.size for db in pending if db.size is not None)
        unknown = [db for db in pending if db.size is None]
        if not wanted:
            cost = "no databases"
        elif not pending:
            # Distinct from "no databases", and the difference is the whole
            # point: this selection does need them, and they are already here.
            cost = "none — all present"
        else:
            cost = f"{known / 1e9:.1f} GB" if known else ""
        if unknown:
            cost += (" + " if known else "") + \
                f"{len(unknown)} of unknown size ({', '.join(d.name for d in unknown)})"
        pulled = len(closure) - len(chosen)
        extra = (f", {counted(pulled, 'pulled in as a dependency', 'pulled in as dependencies')}"
                 if pulled > 0 else "")
        self.cost_text = (
            f"{counted(len(closure), 'tool', 'tools')} selected{extra}"
            f" — databases to download: {cost}")
        self.query_one("#cost", Static).update(self.cost_text)

    def _row_key(self) -> str | None:
        """The key of the row under the cursor — not the text in its cells.

        It used to read the Tool column and use that string as the identity,
        which held only while every row was a tool. The database rows broke it
        twice over: `checkm2` names both a tool and a database, so the cell text
        no longer picks a row out, and a download's key is its rule name and is
        deliberately not what the column displays.
        """
        table = self.query_one(DataTable)
        if table.cursor_row < 0:
            return None
        return str(table.ordered_rows[table.cursor_row].key.value)

    def action_toggle(self) -> None:
        name = self._row_key()
        if name is None or self.running:
            return
        if name not in CATALOGUE:
            # A database row. It is not selectable, because nothing chooses to
            # download GTDB — gtdbtk does, by needing it. Silent rather than
            # scolding: the row shows no checkbox, so `space` on it is a
            # question, not a mistake. And it must not fall through: an unknown
            # name reaching `self.selected` makes the next `closure()` raise.
            return
        self.selected.symmetric_difference_update({name})
        self.sync_table()

    def action_all(self) -> None:
        if not self.running:
            self.selected = {t.name for t in CATALOGUE}
            self.sync_table()

    def action_none(self) -> None:
        if not self.running:
            self.selected.clear()
            self.sync_table()

    def sync_table(self) -> None:
        table = self.query_one(DataTable)
        closure = {t.name for t in CATALOGUE.closure(sorted(self.selected))} if self.selected else set()
        for tool in CATALOGUE:
            mark = MARK_ON if tool.name in self.selected else (
                MARK_DEP if tool.name in closure else MARK_OFF)
            table.update_cell(tool.name, "sel", mark)
            if not self.running:
                # An unselected tool still reports results it has on disk.
                # Whether it is selected is what the mark column is for, and
                # "not selected" over a finished analysis reads as "missing".
                state = (self.state[tool.name] if tool.name in closure
                         else (self.disk[tool.name] if self.disk[tool.name] != PENDING
                               else SKIPPED))
                table.update_cell(tool.name, "status", LABEL[state])
        # A database is marked when the current selection needs it, using the
        # same mark a tool gets when it is pulled in as a dependency — which is
        # exactly what a database is. Its status is disk state, not selection
        # state: whether GTDB is here does not change with what is ticked.
        needed = {db.rule for db in CATALOGUE.databases(sorted(self.selected))
                  } if self.selected else set()
        for rule in self.download_rules:
            table.update_cell(rule, "sel",
                              MARK_DEP if rule in needed else MARK_NONE)
            if not self.running:
                # Same shape as the tool line above: what is on disk is
                # reported whether or not it is wanted, and only a database
                # that is neither wanted nor here reads as out of play.
                state = (self.db_disk[rule]
                         if rule in needed or self.db_disk[rule] == EXISTS
                         else SKIPPED)
                table.update_cell(rule, "status", DB_LABEL[state])
        self.refresh_cost()

    # --- liveness --------------------------------------------------

    def activity_text(self) -> str:
        """One line: a frame, what is running, and how long it has been.

        The elapsed clock does the same work as the spinner and survives a
        screenshot, which is the form the question usually arrives in.
        """
        frame = SPINNER[self.frame % len(SPINNER)]
        # Over every row, not over CATALOGUE: a database fetch is a rule and not
        # a tool, so this line read "no job running — waiting on Snakemake"
        # through a 60.8 GB GTDB download, while the log pane two columns over
        # said `▸ download_gtdb`. The rule name is shown as-is, which is what
        # makes the two agree.
        active = [n for n in self.row_order if self.state.get(n) == RUNNING]
        shown = ", ".join(active[:3]) if active else self.phase
        if len(active) > 3:
            shown += f" +{len(active) - 3} more"
        since = elapsed_text(monotonic() - self.started_at) if self.started_at else ""
        return f"[cyan]{frame}[/] {shown} [dim]· {since}[/]"

    def refresh_activity(self) -> None:
        self.query_one("#activity", Static).update(self.activity_text())

    def advance_activity(self) -> None:
        self.frame += 1
        self.refresh_activity()

    def stop_activity(self) -> None:
        """Stop the animation, and say why it stopped.

        A still spinner and a hung interface look identical, so the line is
        replaced rather than frozen mid-frame.
        """
        if self.activity_timer is not None:
            self.activity_timer.stop()
            self.activity_timer = None
        took = elapsed_text(monotonic() - self.started_at) if self.started_at else ""
        self.query_one("#activity", Static).update(
            f"[dim]not running — the last run took {took}[/]" if took else "")
        if not self.progress_seen:
            # An indeterminate bar animates for as long as it exists. Left
            # going after the run it would be exactly the false signal the
            # spinner is here to avoid.
            self.query_one(ProgressBar).update(total=100, progress=0)

    # --- running ---------------------------------------------------

    def action_start(self) -> None:
        if self.running:
            return
        if not self.selected:
            # `r` on an empty selection used to be a silent no-op, which is the
            # worst answer available now that empty is the opening state: the
            # key that runs things appears to do nothing at all.
            self.query_one(RichLog).write(
                "[yellow]Nothing selected[/] — [dim]space picks the tool under "
                "the cursor, a selects all[/]")
            return
        if lock_files(self.workdir):
            # Refused here rather than left to Snakemake: from inside the run
            # this arrives as a WorkflowError several seconds in, by which time
            # the interface has already claimed to be starting up.
            self.query_one(RichLog).write(
                "[bold yellow]Not started — the output directory is locked.[/] "
                "[dim]press u to release the lock[/]")
            return
        self.running = True
        chosen = sorted(self.selected)
        # Reset to what is on disk, not to `pending`: Snakemake will skip a tool
        # whose outputs are current, so no event will ever arrive for it, and
        # `pending` would be a claim that its results are not there.
        self.disk = self.scan()
        for tool in CATALOGUE.closure(chosen):
            self.state[tool.name] = self.disk[tool.name]
        # Same for the databases, and for the same reason: one that is already
        # here gets no events either, so anything but its disk state would be a
        # claim the run will never correct.
        self.db_disk = self.scan_databases()
        self.state.update(self.db_disk)
        self.frame = 0
        self.phase = STARTING
        self.progress_seen = False
        self.live_jobs.clear()
        self.run_error = None
        self.started_at = monotonic()
        # Indeterminate until Snakemake says how many jobs there are: a bar
        # that cannot know its total should not draw itself at 0%.
        self.query_one(ProgressBar).update(total=None)
        self.refresh_activity()
        self.activity_timer = self.set_interval(SPINNER_INTERVAL,
                                                self.advance_activity)
        self.run_worker(self.execute(chosen), thread=True, exclusive=True)

    async def execute(self, chosen: list[str]) -> None:
        log = self.query_one(RichLog)
        # try/finally around the whole run: the animation is a claim that work
        # is happening, so it has to come down even on a path that raises.
        try:
            snakefile = prepare(CATALOGUE, chosen, self.workdir, self.databases,
                                self.samples, overrides=self.overrides)
            names = [t.name for t in CATALOGUE.closure(chosen)]

            self.call_from_thread(log.write, f"[bold]Running {len(names)} tools[/]")
            # Snakemake's own "Creating conda environment" lines are quietened in
            # the API path, so a first run would otherwise look hung while the
            # environments solve.
            self.call_from_thread(
                log.write, f"[dim]deploying tool environments in {self.conda_prefix}"
                           " — first run only[/]")
            for event in run(snakefile, self.cores, workdir=self.workdir,
                             keep_going=self.keep_going,
                             conda_prefix=self.conda_prefix,
                             profile=self.profile, stop=self.leaving):
                self.call_from_thread(self.apply_event, event)
            if self.leaving.is_set():
                # Quit mid-run: the screen this would settle and report on is
                # gone, and `launch()` says what happened instead.
                return

            # Rendering the report reads every output and takes seconds on a
            # real run, with no events left to arrive. Naming that phase is
            # what keeps the spinner's line true to the end.
            self.phase = REPORTING
            # The output tree, read once and here, in the worker. `settle`,
            # `any_outputs_exist` and `render_report` all want it, and each used
            # to walk it for itself — the first on the UI thread, which on a
            # large run over a network filesystem froze the spinner.
            found = completions(CATALOGUE, None, self.workdir, self.databases,
                                self.samples)
            # Safe to read self.state here: call_from_thread blocks until the UI
            # thread has applied the update, so every event above has landed.
            self.call_from_thread(self.settle, names, found)
            done = [n for n in names if self.state[n] == DONE]
            failed = [n for n in names if self.state[n] == FAILED]
            self.failed = bool(failed) or self.run_error is not None
            # Is there anything to report? Asked of the files, and of the same
            # function the CLI asks, so the two paths cannot disagree about it.
            # Snakemake emits no job events for a rule it skips, so a directory that
            # was already current produced none at all, every row settled to
            # `not run`, and the report was withheld over a complete set of outputs.
            have = any_outputs_exist(chosen, self.workdir, self.databases,
                                     self.samples, found)

            if not have:
                reason = f" Failed: {', '.join(failed)}." if failed else ""
                self.call_from_thread(
                    log.write,
                    f"[bold red]Nothing ran.[/]{reason} No report written.")
            else:
                # `and not failed`: `have` is satisfied by *any* output in the
                # closure, including one an earlier run left, so a run in which
                # every job failed can reach here with nothing done — and the
                # line below would then contradict the failure line under it.
                if not done and not failed and self.run_error is None:
                    self.call_from_thread(
                        log.write,
                        "[dim]Nothing to do — every selected tool's output was "
                        "already up to date.[/]")
                elif not done and not failed:
                    # An error with no job events at all means Snakemake never
                    # reached a job — a command line it refused, a locked
                    # directory — so the sentence above would be false, and the
                    # report under it describes an earlier run rather than this
                    # one. `have` is satisfied by outputs on disk and cannot
                    # tell the two apart.
                    self.call_from_thread(
                        log.write,
                        "[yellow]The run did not start.[/] The report below "
                        "describes what was already on disk.")
                if failed:
                    self.call_from_thread(
                        log.write,
                        f"[yellow]{len(failed)} of {len(names)} failed:[/] {', '.join(failed)}")
                report = render_report(CATALOGUE, chosen, self.workdir,
                                       self.databases, self.samples,
                                       command=self.command, found=found)
                self.call_from_thread(log.write, f"[bold green]Report:[/] {report}")
                if self.on_report:
                    self.call_from_thread(
                        log.write, f"[dim]on report: {escape(self.on_report)}[/]")
                    # Captured, not inherited: this runs while a full-screen
                    # interface owns the terminal, and a hook that printed one
                    # line to stdout would draw it over the table. Into the log
                    # instead, where the rest of the run's output already is.
                    code, out = run_hook(self.on_report, report, self.workdir,
                                         self.base, capture=True)
                    for line in out.splitlines():
                        self.call_from_thread(log.write, f"[dim]{escape(line)}[/]")
                    if code:
                        self.call_from_thread(
                            log.write,
                            f"[yellow]The on-report command exited {code}.[/] "
                            f"The report is at {report}")
        finally:
            self.running = False
            if not self.leaving.is_set():
                self.call_from_thread(self.stop_activity)

    def settle(self, names: list[str],
               found: dict[str, Completion] | None = None) -> None:
        """Once the run is over, a tool that never started reads `not run`.

        Leaving twelve rows at `pending` after the workflow had aborted was how
        a total failure came to look like a run still in progress.

        A row still marked `running` is left alone: that job did start, and the
        stream ended before saying how it went. Calling that `not run` would be
        a false statement rather than an unknown one.

        The disk is re-read first, so a tool that finished without its finish
        event arriving — and one whose outputs a failed run part-wrote — reads
        as what it left behind rather than as `not run`.
        """
        table = self.query_one(DataTable)
        self.disk = self.scan(found)
        for name in names:
            if self.state[name] == PENDING:
                self.state[name] = (self.disk[name] if self.disk[name] != PENDING
                                    else NOT_RUN)
                table.update_cell(name, "status", LABEL[self.state[name]])
        # The databases settle the same way, and only from PENDING for the same
        # reason: a row this session watched reach `downloaded` or `failed` is
        # a statement about what happened, and the disk cannot improve on it.
        # What it does fix is one Snakemake skipped, which emits no event and
        # would otherwise still read `to download` beside a directory that
        # plainly has it.
        self.db_disk = self.scan_databases()
        # Only the databases this run needed. The others were never in its DAG,
        # so `not run` is not a fact about them — and settling all four flipped
        # an unneeded one from `not needed` back to `to download` the moment a
        # run ended, which is the claim `sync_table` had just been careful not
        # to make.
        wanted = {db.rule for db in CATALOGUE.databases(names)}
        for rule, found in self.db_disk.items():
            if rule in wanted and self.state[rule] == PENDING:
                self.state[rule] = found if found != PENDING else NOT_RUN
                table.update_cell(rule, "status", DB_LABEL[self.state[rule]])
        # The cost line is about what a *next* run would fetch, so a run that
        # has just fetched 60.8 GB has to move it. Nothing else calls this
        # after a run: `refresh_cost` hangs off `sync_table`, which only the
        # selection keys reach, so the figure sat at 60.8 GB over a database
        # the same session had finished downloading.
        self.refresh_cost()

    # NB: not `on_event` — Textual reserves that for its own event dispatch,
    # and overriding it swallows every framework message.
    def apply_event(self, event: Event) -> None:
        log = self.query_one(RichLog)
        table = self.query_one(DataTable)

        if event.kind == "job_started" and event.jobid is not None:
            self.live_jobs.add(event.jobid)
        elif event.kind in ("job_finished", "job_error") and event.jobid is not None:
            self.live_jobs.discard(event.jobid)

        if event.kind == "job_started" and event.rule:
            self.mark(table, event.rule, RUNNING)
            log.write(f"[cyan]▸[/] {event.rule}")
            # Whatever the wait is from here on, it is not the first solve.
            self.phase = WAITING
        elif event.kind == "job_finished" and event.rule:
            self.mark(table, event.rule, DONE)
            log.write(f"[green]✓[/] {event.rule}")
        elif event.kind == "job_error":
            if event.rule:
                self.mark(table, event.rule, FAILED)
            log.write(f"[red]✗ {event.rule or 'error'}[/] {event.message}")
        elif event.kind == "progress" and event.total:
            self.progress_seen = True
            self.query_one(ProgressBar).update(
                total=event.total, progress=event.done or 0)
        elif event.kind == "slurm_run_id":
            self.slurm_run_id = event.message
            # Shown, not just kept: it is the handle on the queue from any
            # other terminal too — `squeue --name <id>`, `scancel --name <id>`
            # — which matters most in the case this interface cannot help
            # with, a frontend that died with the run still queued.
            log.write(f"[dim]SLURM run id {escape(event.message)}[/]")
        elif event.kind == "error":
            self.run_error = event.message
            log.write(f"[red]{event.message}[/]")
        elif event.kind == "done":
            log.write("[bold green]Finished[/]")

    def mark(self, table: DataTable, rule: str, state: str) -> None:
        # Rule names replace '-' with '_' for Snakemake; map back. A download
        # rule needs no mapping — `Database.rule` is the key its row was added
        # under — so it is found by the first branch and labelled as a fetch.
        name = rule if rule in self.state else rule.replace("_", "-")
        if name in self.state:
            self.state[name] = state
            table.update_cell(name, "status", self.label(name, state))


# How long leaving with `s` waits for Snakemake to notice its jobs are gone.
SETTLE = 10.0

# What a shell reports for a command stopped by Ctrl-C, and so what an
# interrupted command-line run returns. Leaving the interface mid-run is the
# same thing said with a different key.
INTERRUPTED = 130


def exit_status(left_mid_run: bool, failed: bool, return_code: int) -> int:
    """The process's exit status, agreeing with the command line's.

    A failed run under `--tui` said "Nothing ran. Failed: seqkit." and then
    exited 0, where the same command without it exits 1. Textual's own
    non-zero code, for an app that crashed, wins over either.
    """
    if return_code:
        return return_code
    if left_mid_run:
        return INTERRUPTED
    return 1 if failed else 0


def departure(mid_run: bool, stop: bool, profile: str | None,
              slurm_run_id: str | None, workdir: Path) -> list[str]:
    """What to do and to say once the interface has closed.

    Deliberately not done inside the app. Cancelling means `scancel`, which the
    plugin's own code allows a minute for, and a process tree that gets three
    seconds to take a SIGTERM — both of them on a screen the user has just
    asked to leave. Doing it here means the terminal is already back, the
    outcome is ordinary text they can scroll to, and none of it can leave a
    half-torn-down Textual display behind.

    Split from `launch()` so it can be tested: it is the branch that decides
    whether a queue gets cancelled, and it should not need a terminal to check.
    """
    if not mid_run:
        return []
    if not stop:
        note = ["Left the run going."]
        if profile:
            note.append("  Jobs already submitted stay in the queue. Nothing "
                        "further will be submitted and no report was written.")
            if slurm_run_id:
                note.append(f"  squeue --name {slurm_run_id}   "
                            f"scancel --name {slurm_run_id}")
        else:
            note.append("  Jobs already started keep running unattended. "
                        "Nothing further will start and no report was written.")
        # Quoted, because this line is meant to be pasted: an output directory
        # with a space in it otherwise prints a command that reads the tail as
        # a positional. `_invocation()` and `snakefile._rule` already quote for
        # the same reason, and `tests/E._faecium/116_2 duplicate.fna` exists to
        # keep that honest.
        note.append(f"  The output directory is still locked: "
                    f"comparem2 --unlock --output {shlex.quote(str(workdir))}")
        return note

    from .cancel import stop_local, stop_slurm

    lines = []
    if profile:
        if slurm_run_id:
            lines.append(stop_slurm(slurm_run_id))
        else:
            # No id means the plugin never announced one: nothing had been
            # submitted yet, or the executor is not the SLURM plugin at all —
            # cluster-generic for PBS and SGE goes through this same branch and
            # has no equivalent handle. Either way, guessing at job ids would
            # be worse than saying so.
            lines.append("No SLURM run id had been announced, so the queue was "
                         "left alone — either nothing was submitted yet, or "
                         "this profile's executor is not the SLURM plugin. "
                         "Check with: squeue -u $USER")
    # Run in both cases. Under a profile the analyses are in the queue, but the
    # four database downloads are `localrules` and run here on the login node —
    # a 60.8 GB GTDB fetch is a child of this process, not a job.
    lines.append(stop_local())
    # Snakemake was told to start nothing further when the key was pressed, so
    # with its jobs gone it shuts down and removes its own lock — given the
    # moment it needs to notice. A queue it learns about only at its next
    # status check, so this is bounded and the lock is read either way.
    snakemake_alive(wait=SETTLE)
    # Read, not asserted. The `y` branch above says this unconditionally and is
    # right to: that run is alive and holding its lock. Here the tree has just
    # been signalled and given its grace period, which is usually long enough
    # for Snakemake's own cleanup to remove the lock — measured 3 of 3 on
    # thylakoid, 250 assemblies, quitting mid-run with `s`. Printing "still
    # locked" over a directory that is not sends the user to a command whose
    # whole answer is "nothing to unlock", at the moment they are deciding what
    # to do next. It stays for the case where the kill was not clean, which is
    # the case the sentence was written for.
    #
    # And under `s` the lock that is left is stale by construction, so it is
    # released rather than reported. Nothing will hold it: the queue is
    # cancelled, the tree is stopped, and `launch()` ends this process, the
    # Snakemake inside it included, right after. Nothing else can have taken it
    # either, since a second run on a locked directory is refused. Under a
    # profile this is the usual case, not the rare one: Snakemake learns the
    # jobs are gone at its next poll of the queue, after SETTLE, so on GenomeDK
    # on 2026-11-08 every `s` left the lock behind and a command to clear it.
    if lock_files(workdir):
        problem = unlock(workdir)
        if problem is None and not lock_files(workdir):
            lines.append("Released the output directory's lock.")
        else:
            lines.append(f"The output directory is still locked: "
                         f"comparem2 --unlock --output {shlex.quote(str(workdir))}")
    return lines


def launch(inputs: list[Path], workdir: Path, databases: Path,
           samples: tuple[str, ...], cores: int | None,
           selected: list[str] | None = None,
           overrides: dict[str, tuple[tuple[str, str], ...]] | None = None,
           keep_going: bool = False,
           conda_prefix: Path | None = None, command: str | None = None,
           profile: str | None = None, on_report: str | None = None,
           base: Path | None = None) -> int:
    app = ComparemTUI(inputs, workdir, databases, samples, cores, selected,
                      overrides, keep_going, conda_prefix, command, profile,
                      on_report, base)
    app.run()
    for line in departure(app.left_mid_run, app.stop_requested, profile,
                          app.slurm_run_id, workdir):
        print(line)
    status = exit_status(app.left_mid_run, app.failed, app.return_code or 0)
    if app.left_mid_run and snakemake_alive():
        # Snakemake is still on its thread, waiting for the jobs `y` left
        # running, or for a queue to report what `s` cancelled. An ordinary
        # exit waits for it too, because its job threads are not daemons, and
        # that was the terminal held for nearly four minutes after `y`. It has
        # already been told to start nothing, so ending the process here
        # loses only the wait: the jobs carry on, and the lock stays, as the
        # lines above say.
        sys.stdout.flush()
        sys.stderr.flush()
        os._exit(status)
    return status
