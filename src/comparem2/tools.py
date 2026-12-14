"""The tool contract.

Every analysis in CompareM2 v3 is one `Tool` value. Adding or removing an
analysis means adding or removing a spec — the runner, CLI, TUI and report all
read from this contract and none of them need to know which tools exist.

A tool declares its outputs rather than writing wherever it likes. That single
choice buys resumability (a job whose outputs are present and current is
skipped), progress reporting, and the report's knowledge of what to render.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from enum import Enum
from pathlib import Path

__all__ = ["Completion", "Context", "Database", "Registry", "Scope", "Tool",
           "UnknownName", "View", "completion", "contexts", "counted",
           "human_bytes"]


def counted(n: int, singular: str, plural: str) -> str:
    """`1 assembly`, `7 assemblies`.

    Here rather than in one caller because three of them say these numbers and
    all three were wrong together: the TUI's title read `1 assemblies` over a
    single genome, its cost line `1 tools selected`, and the CLI's own opening
    line `1 assemblies, 1 tools`. A run over one genome is an ordinary thing to
    do, and English is not the pipeline's business to reinvent per call site.
    """
    return f"{n} {singular if n == 1 else plural}"


def human_bytes(size: int | float) -> str:
    """A byte count in the units a person reads.

    Free-standing rather than a method, because two unrelated things are
    measured in bytes here: a database's download size and an input assembly's
    file size. One ladder, so 60.8 GB and 2.1 MB cannot disagree about what a
    kilobyte is.
    """
    n = float(size)
    for unit in ("B", "kB", "MB", "GB", "TB"):
        if n < 1000 or unit == "TB":
            return f"{n:.1f} {unit}" if unit != "B" else f"{n:.0f} B"
        n /= 1000
    raise AssertionError("unreachable")


class Scope(Enum):
    """How often a tool runs."""

    GENOME = "genome"  # once per input assembly
    SET = "set"  # once over the whole set of assemblies


@dataclass(frozen=True)
class Database:
    """A reference database a tool needs before it can run.

    `size` is measured, never estimated: it is the `content-length` of `url`.
    The total across selected tools is shown to the user before anything is
    downloaded, because install weight is the constraint v3 exists to respect.

    `fetch` is what makes that promise real. Until 2026-09-02 this class carried
    a `url` that no code read: the total was announced and then nothing
    downloaded anything, so a run failed minutes later inside a tool with a
    tool-specific error. Declaring a size without a way to satisfy it is worse
    than declaring neither.
    """

    name: str
    url: str  # or the command that fetches it, when there is no static URL
    size: int | None = None  # bytes; None means not yet measured — never guess
    sha256: str | None = None
    # Whichever digest the source publishes, recorded rather than computed. The
    # fetch does not check it: hashing 141.4 GB costs minutes, and this exists
    # to tell a truncated download from a corrupt one after something failed.
    md5: str | None = None
    # How to fetch it, given the database root. Returns steps, each an argv
    # list — same discipline as `Tool.command`, and for the same reason.
    fetch: Callable[[Path], Sequence[Sequence[str]]] | None = None
    # What the fetch itself needs installed. A download step is a rule like any
    # other, so it gets an environment like any other — which it must, because
    # two of these fetches run a tool binary rather than curl (`bakta_db
    # download`, `amrfinder_update`) and the other two need curl and tar. Omitting
    # it means the download rule runs in the pipeline's own environment, where
    # none of those exist.
    conda: tuple[str, ...] = ()
    # Which named environment those packages constitute. Same contract as
    # `Tool.environment`: the name selects the file, the packages are its
    # content, and a name used twice must mean the same packages both times.
    environment: str = "main"
    # Path relative to the database root whose presence means "ready". This is
    # the download rule's declared output, so Snakemake skips a database that
    # is already complete and re-runs one that is half-finished. Prefer a real
    # file the tool itself needs over a stamp: a stamp can outlive the data.
    ready: str = ""
    def ready_path(self, databases: Path) -> Path:
        """The file that proves this database is usable.

        Always under `--databases`. Until 2026-11-07 AMRFinder's was a stamp in
        the run's output directory, because its data lived in the conda prefix
        and a shared stamp outlived it — see DECISIONS.md.
        """
        return databases / (self.ready or f"{self.name}/.fetched")

    @property
    def rule(self) -> str:
        """The Snakemake rule name that fetches this database.

        Here rather than in `snakefile.py` because it is not only the
        generator's business: this is the name `runner.Event.rule` carries back
        for a download, so anything watching a run has to be able to derive it
        from the spec. The TUI keys its download rows on it — which is also
        what keeps `checkm2` the database from colliding with `checkm2` the
        tool, since only one of the two is called `download_checkm2`.
        """
        return f"download_{self.name.replace('-', '_')}"

    @property
    def human_size(self) -> str:
        # "unmeasured", never a guess: `size` is a `content-length` or nothing.
        return "unmeasured" if self.size is None else human_bytes(self.size)


@dataclass(frozen=True)
class Context:
    """Everything a tool needs to build its command line.

    Inputs are canonicalised: before anything runs, each input assembly is
    linked to `<workdir>/samples/<sample>/<sample>.fna`, and every tool reads
    from there. That is what lets the same code render both a real path and a
    Snakemake wildcard path — build a Context with `sample="{sample}"` and
    every path comes out templated.
    """

    workdir: Path  # output directory for this run
    databases: Path  # root of the database directory
    # `int` when running for real. During rule generation this is the literal
    # string "{threads}", so Snakemake substitutes the count it actually
    # granted — the same substitution trick as `sample="{sample}"`.
    threads: int | str
    samples: tuple[str, ...]  # every sample name, in input order
    sample: str | None = None  # set for Scope.GENOME, None for Scope.SET
    # Tool defaults merged with any user overrides. Carried over from v2's
    # `set_<tool>--<flag>: <value>` passthrough, which let users reach any
    # tool argument without the pipeline having to know about it.
    params: tuple[tuple[str, str], ...] = ()

    def args(self) -> list[str]:
        """Parameters as a flat argument list, in declaration order.

        A flag with an empty value is emitted bare, so `--verbose: ""` works.
        """
        out: list[str] = []
        for flag, value in self.params:
            out.append(flag)
            if value != "":
                out.append(value)
        return out

    @property
    def assembly(self) -> Path:
        """This sample's canonical assembly. Only valid for Scope.GENOME."""
        if self.sample is None:
            raise ValueError("assembly is only defined for Scope.GENOME tools")
        return self.sample_out(self.sample, f"{self.sample}.fna")

    @property
    def assemblies(self) -> list[Path]:
        """Every sample's canonical assembly, in input order."""
        return [self.sample_out(s, f"{s}.fna") for s in self.samples]

    def out(self, *parts: str) -> Path:
        """A path inside this tool's output directory."""
        if self.sample is None:
            return self.workdir.joinpath(*parts)
        return self.sample_out(self.sample, *parts)

    def sample_out(self, sample: str, *parts: str) -> Path:
        """A path inside another sample's output directory.

        Set-scope tools need this to collect per-genome results from the tools
        they depend on — the pangenome reading every genome's annotation, say.
        """
        return self.workdir.joinpath("samples", sample, *parts)


@dataclass(frozen=True)
class Tool:
    """One analysis step."""

    name: str
    summary: str  # one line; shown in the TUI and above the report section
    scope: Scope
    # The full package list of the environment this tool runs in — not just its
    # own package. Several tools share one list, which is the point: Snakemake
    # deploys by content, so rules whose env files are identical are one
    # environment on disk.
    conda: tuple[str, ...]
    command: Callable[[Context], Sequence[str]]
    outputs: Callable[[Context], Sequence[Path]]
    needs: tuple[str, ...] = ()  # names of tools that must finish first
    database: Database | None = None
    threads: int = 1
    # Default arguments, overridable per run. Values carried from v2's
    # config.yaml so v3 reproduces v2's behaviour unless told otherwise.
    params: tuple[tuple[str, str], ...] = ()
    # Which named environment `conda` constitutes. This is what the rule's
    # `conda:` directive points at, so it is also the count the user pays for:
    # six names means six solves and six copies on disk. A name used twice must
    # carry the same packages both times, and a test enforces that — otherwise
    # one file would be written twice with different content and whichever rule
    # rendered last would silently decide what the other one ran in.
    #
    # **The default names an environment that no longer exists**, and is kept
    # only because the field follows defaulted ones and cannot be made required
    # without reordering the dataclass. Every spec in `catalogue.py` sets it, and
    # a test enforces the six names; a new spec that forgets renders a lone
    # `main.yaml` rather than failing, which is the trap to watch for.
    environment: str = "main"
    # Some tools write their result to stdout rather than taking an -o flag.
    # Commands stay as argument lists — never hand-built shell strings — so the
    # redirect is declared here and added by whatever runs the command.
    stdout_to_output: bool = False
    # Input files this tool needs that are not another tool's output: a mapping
    # of path to content, rendered from the Context. `prepare()` writes them and
    # the generated rule declares them as inputs, so they are part of the DAG
    # rather than something a shell step has to remember to create.
    #
    # GTDB-Tk is the only user: once inputs are canonicalised each genome sits
    # in its own directory, so `--genome_dir` cannot be used and it takes a
    # two-column `--batchfile` instead. Writing that from the Context is exact —
    # the sample list is already known before anything runs.
    files: Callable[[Context], Mapping[Path, str]] | None = None
    # Steps to run after the command, each an argument list, same discipline as
    # `Database.fetch`. For turning what a tool actually writes into what the
    # spec declared — GTDB-Tk emits `bac120` and `ar53` summaries separately and
    # the pipeline declares one table.
    #
    # This is not a licence for arbitrary shell work: a tool needing several of
    # these is a tool whose spec is lying about what it does.
    post: Callable[[Context], Sequence[Sequence[str]]] | None = None
    # Steps to run before the command, same discipline. For state a tool leaves
    # behind that stops its own next run: panaroo 1.8.0 refuses to start while
    # its previous alignment's resume manifest is in the output directory, and
    # Snakemake removes only the declared outputs before re-running a rule.
    pre: Callable[[Context], Sequence[Sequence[str]]] | None = None
    # Environment variables the tool needs, given its Context. Some tools take
    # their database location only this way: GTDB-Tk reads GTDBTK_DATA_PATH and
    # has no equivalent flag, so without this its `--databases` value would be
    # silently ignored. Also the route to FastTreeMP, which takes its thread
    # count from OMP_NUM_THREADS rather than an argument.
    env: Callable[[Context], Sequence[tuple[str, str]]] | None = None

    def __post_init__(self) -> None:
        if not self.summary:
            raise ValueError(f"{self.name}: summary is required — it is what the report shows")


@dataclass(frozen=True)
class View:
    """A report section read from other tools' declared outputs.

    Not a tool. It has no command, environment, database or outputs, so no
    rule is generated for it and adding one re-runs nothing; `--report-only`
    renders it over a run made before it existed. What it does have is a name
    that `--until` accepts: naming a view selects its `needs`, which is the
    whole of what a pseudo rule does. `Registry.closure()` makes that true for
    every caller at once.

    Kept apart from `Tool` rather than as a tool with no command, because
    everything that iterates the catalogue — rules, environments, docs, the
    TUI's rows — would otherwise need to learn to skip one.
    """

    name: str
    summary: str  # one line, above the report section, as for a tool
    # Tool names, never another view's: one level, so selecting a view can be
    # explained in a sentence.
    needs: tuple[str, ...]

    def __post_init__(self) -> None:
        if not self.summary:
            raise ValueError(f"{self.name}: summary is required — it is what the report shows")
        if not self.needs:
            raise ValueError(f"{self.name}: a view reads at least one tool's output")


class UnknownName(KeyError):
    """A name `--until` cannot resolve to a tool or a view.

    A `KeyError`, which is what `closure()` has always raised, with a message
    that lists what would have worked. Until 2026-12-14 a mistyped `--until`
    reached the user as a traceback.
    """

    def __init__(self, name: str, tools: Sequence[str], views: Sequence[str]) -> None:
        message = f"not a tool or view: {name}. Tools: {', '.join(tools)}"
        if views:
            message += f". Views: {', '.join(views)}"
        super().__init__(message)
        self.name = name

    def __str__(self) -> str:
        # KeyError's own str() quotes its argument, as for a dict key.
        return str(self.args[0])


def contexts(tool: Tool, workdir: Path, databases: Path,
             samples: Sequence[str]) -> list[Context]:
    """Every unit of work one run of `tool` covers.

    One Context per sample for `Scope.GENOME`, one for the whole set otherwise.
    That distinction was written out by hand in three places before this
    existed, and each spelling drifted.
    """
    samples = tuple(samples)
    if tool.scope is Scope.GENOME:
        return [Context(workdir, databases, tool.threads, samples, s) for s in samples]
    return [Context(workdir, databases, tool.threads, samples, None)]


@dataclass(frozen=True)
class Completion:
    """What a tool has already left in an output directory.

    Counted per unit of work — per sample for a genome-scope tool — because the
    three callers ask three different questions of the same files and each one
    needs a different count:

    - the TUI opens on a directory and must say which analyses are *done*, so it
      wants `units == complete`;
    - `cli.any_outputs_exist` decides whether a failed run still has something
      to report, so one finished genome is enough: `complete > 0`;
    - the report renders a section whenever anything at all is there, partial
      runs included: `started > 0`.

    Read from the declared outputs rather than from a stamp or an exit code.
    Snakemake's own resumability is decided the same way, so this agrees with
    what a re-run will actually skip.
    """

    units: int  # samples, or 1 for a set-scope tool
    complete: int  # units with every declared output present
    started: int  # units with at least one declared output present

    @property
    def done(self) -> bool:
        """Every unit finished. What "already run" means in the TUI."""
        return self.units > 0 and self.complete == self.units

    @property
    def partial(self) -> bool:
        """Something is there, but not all of it — an interrupted run."""
        return self.started > 0 and not self.done


def completion(tool: Tool, workdir: Path, databases: Path,
               samples: Sequence[str]) -> Completion:
    """How much of `tool`'s declared output is already in `workdir`."""
    complete = started = 0
    units = contexts(tool, workdir, databases, samples)
    for ctx in units:
        outputs = [Path(o) for o in tool.outputs(ctx)]
        present = [o for o in outputs if o.exists()]
        if not outputs:
            continue
        if len(present) == len(outputs):
            complete += 1
        if present:
            started += 1
    return Completion(units=len(units), complete=complete, started=started)


class Registry:
    """The tools available to a run, and the views over them.

    Iterating a registry, its `len()` and `in` all mean *tools*, deliberately:
    rules, environments, the docs and the TUI's rows are all built by
    iterating it, and a view has none of those. A view is reached by name,
    through `expand()`, `closure()` and `views_for()`.
    """

    def __init__(self, tools: Sequence[Tool] = (), views: Sequence[View] = ()) -> None:
        self._tools: dict[str, Tool] = {}
        self._views: dict[str, View] = {}
        for tool in tools:
            self.add(tool)
        for view in views:
            self.add_view(view)

    def add(self, tool: Tool) -> Tool:
        if tool.name in self._tools or tool.name in self._views:
            raise ValueError(f"duplicate tool name: {tool.name}")
        self._tools[tool.name] = tool
        return tool

    def add_view(self, view: View) -> View:
        """Register a view over tools already in the registry.

        Its name shares one namespace with the tools, because `--until` takes
        both. A need that is not a tool — a typo, or another view — fails here,
        when the catalogue is built, rather than when a user selects it.
        """
        if view.name in self._tools or view.name in self._views:
            raise ValueError(f"duplicate tool or view name: {view.name}")
        strays = [n for n in view.needs if n not in self._tools]
        if strays:
            raise ValueError(f"view {view.name} needs {', '.join(strays)}, "
                             "which is not a tool in this registry")
        self._views[view.name] = view
        return view

    @property
    def views(self) -> tuple[View, ...]:
        return tuple(self._views.values())

    def expand(self, selected: Sequence[str] | None) -> list[str] | None:
        """`selected` with each view swapped for the tools it reads.

        Order is kept and repeats dropped, so `["mimag", "checkm2"]` is
        `["checkm2", "bakta"]`. `None` stays `None`, which means everything.
        Raises `UnknownName` for a name that is neither.
        """
        if selected is None:
            return None
        out: list[str] = []
        for name in selected:
            if name in self._views:
                members: Sequence[str] = self._views[name].needs
            elif name in self._tools:
                members = (name,)
            else:
                raise UnknownName(name, list(self._tools), list(self._views))
            out += [m for m in members if m not in out]
        return out

    def views_for(self, selected: Sequence[str] | None = None) -> list[View]:
        """The views whose every need is in `closure(selected)`.

        Not only the views named in `selected`: `--until checkm2 bakta` reads
        everything the `mimag` view needs, so the report shows it, and so does
        a plain run over the whole catalogue.
        """
        present = {t.name for t in self.closure(selected)}
        return [v for v in self._views.values() if set(v.needs) <= present]

    def __contains__(self, name: object) -> bool:
        return name in self._tools

    def __getitem__(self, name: str) -> Tool:
        return self._tools[name]

    def __iter__(self):
        return iter(self._tools.values())

    def __len__(self) -> int:
        return len(self._tools)

    def databases(self, selected: Sequence[str] | None = None) -> list[Database]:
        """Distinct databases needed by `selected` and its dependencies."""
        seen: dict[str, Database] = {}
        for tool in self.closure(selected):
            if tool.database is not None:
                seen.setdefault(tool.database.name, tool.database)
        return list(seen.values())

    def install_size(self, selected: Sequence[str] | None = None) -> int:
        """Total known bytes to download before `selected` can run.

        Databases whose size has not been measured contribute nothing here, so
        this is a lower bound. Call `unmeasured()` alongside it and say so —
        a total that silently omits an unknown is worse than no total.
        """
        return sum(db.size for db in self.databases(selected) if db.size is not None)

    def unmeasured(self, selected: Sequence[str] | None = None) -> list[Database]:
        """Databases in `selected` whose download size is not yet known."""
        return [db for db in self.databases(selected) if db.size is None]

    def closure(self, selected: Sequence[str] | None = None) -> list[Tool]:
        """`selected` plus everything it depends on, in declaration order.

        Ordering the work is Snakemake's job, not ours. This exists so the CLI
        and TUI can answer "what will actually run, and how much do I have to
        download first" before anything is downloaded or submitted.

        A view in `selected` stands for the tools it reads. That one line is
        what makes `--until mimag` work everywhere: the CLI, the Snakefile, the
        environment files, the database total, the report and the TUI all ask
        this method, and none of them had to change.
        """
        wanted = list(self._tools) if selected is None else self.expand(selected)
        needed: set[str] = set()
        stack = list(wanted)
        while stack:
            name = stack.pop()
            if name in needed:
                continue
            if name not in self._tools:
                raise UnknownName(name, list(self._tools), list(self._views))
            needed.add(name)
            stack.extend(self._tools[name].needs)
        return [t for t in self if t.name in needed]


def completions(registry: Registry, selected: Sequence[str] | None,
                workdir: Path, databases: Path,
                samples: Sequence[str]) -> dict[str, Completion]:
    """`completion` for every tool in `selected`'s closure, keyed by name.

    One walk of the output tree for all three callers. The end of a run asked
    the same question three times — the TUI's `scan`, `cli.any_outputs_exist`
    and `render_report`, one `stat` per declared output each — and the first of
    them on the UI thread, which on a few hundred genomes over a network
    filesystem froze the spinner at the moment it is meant to say "reporting".
    Nothing writes to the directory between those three reads, so computing the
    map once and handing it to each gives the same answers.
    """
    return {tool.name: completion(tool, workdir, databases, samples)
            for tool in registry.closure(selected)}
