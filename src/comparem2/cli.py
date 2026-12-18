"""Command-line entry point.

Canonicalises inputs, generates the workflow, hands off to Snakemake, and
renders the report. `--tui` hands the same arguments to the TUI, which shares
`snakefile.prepare()` with this path rather than building the workflow itself.
"""

from __future__ import annotations

import argparse
import os
import platform
import re
import shlex
import shutil
import signal
import subprocess
import sys
import tempfile
from collections.abc import Callable, Mapping
from pathlib import Path

from . import __version__
from . import demo
from .catalogue import CATALOGUE, KNOWN_BROKEN
from .report import render_report
from .runner import queue_retries_flag
from .snakefile import prepare, render_envs
from .tools import Completion, UnknownName, completions, counted

# Cores when the user names no number and no profile. Small on purpose: this is
# a laptop-safe default, and the machines where a bigger one would help are the
# ones where `-t` or a profile gets typed anyway.
DEFAULT_CORES = 4

# Where results go when `-o` is not given. Named rather than inlined because
# `run_settings()` has to recognise the value it produced.
DEFAULT_OUTPUT = Path("results_comparem2")

# What a command that named no assemblies runs on — v2's `config.yaml` default
# for `input_genomes`, the same four extensions in the same order. Compressed
# FASTA is deliberately not here: `canonicalise()` links every input to
# `<sample>.fna` and each tool reads that path as plain text, so a `.fna.gz`
# picked up by a bare invocation would fail inside the first rule instead of on
# the command line.
ASSEMBLY_SUFFIXES = (".fna", ".fa", ".fasta", ".fas")


def _invocation() -> str:
    """The command that produced this run, for the report's provenance line.

    Quoted, so a path with a space round-trips into something a reader can
    paste back. `sys.argv[0]` is an absolute interpreter path under pixi and
    tells the reader nothing, so it is reduced to the program name.
    """
    return shlex.join([Path(sys.argv[0]).name, *sys.argv[1:]])


def default_databases() -> Path:
    """Where databases go when `-d` is not given.

    Home-relative, so it is the same location for every run, and outside any
    checkout so deleting a checkout does not cost a re-download. The default
    used to be `./databases`, which meant the same command run from two
    directories silently fetched a second copy of up to 143 GB.

    `$COMPAREM2_DATABASES` exists because home is the wrong place for GTDB on a
    cluster with a home quota, and it is the only way to move the location
    once for every run — `-d` has to be retyped on each invocation.
    """
    override = os.environ.get("COMPAREM2_DATABASES")
    if override:
        return Path(override).expanduser()
    return Path.home() / ".comparem2" / "databases"


def default_conda_prefix() -> Path:
    """Where Snakemake deploys the tools' environments.

    Shared and home-relative, for the same reason the database default is:
    solved environments outlive any one run, and a per-run default would
    re-solve and re-download them for every set of genomes.

    It is more load-bearing than it looks. Snakemake addresses a deployed
    environment by md5(realpath(envs_dir) + env file content), so moving this
    directory invalidates every environment. (Until 2026-11-07 it took
    AMRFinder's database with them, which lived inside its environment; it is
    under `--databases` now.)
    """
    override = os.environ.get("COMPAREM2_CONDA_PREFIX")
    if override:
        return Path(override).expanduser()
    return Path.home() / ".comparem2" / "envs"


def default_on_report() -> str | None:
    """A command to run once the report has been written, or None.

    `$COMPAREM2_ON_REPORT` exists for the reason the two path variables do: it
    is set once in a shell profile and then means *every* run, and `--on-report`
    has to be retyped. The run worth mailing is the queue run nobody is
    watching, and that one is submitted by a script whose command line was
    written before anyone wanted a hook.

    Empty is the same as unset, so `COMPAREM2_ON_REPORT=` disarms it for one
    shell without unsetting it.
    """
    return os.environ.get("COMPAREM2_ON_REPORT") or None


def run_hook(command: str | None, report: Path, workdir: Path,
             base: Path | None = None, capture: bool = False,
             ) -> tuple[int, str]:
    """Run `--on-report`, with the report's location in its environment.

    Through the environment rather than by substituting into the string, so
    the hook's own shell does the quoting and the path is never parsed as
    part of the command.

    `shell=True`, and the only place in this package where a command is a
    string rather than an argument list. The rule that says otherwise governs
    the command lines *we* generate from `catalogue.py`, where a shell is an
    injection surface over data we assembled; this one is the user's own, and a
    hook that could not hold a pipe or a redirect could not express the thing
    it exists for.

    The hook's exit status is returned and reported, never folded into the
    run's. Whether the analyses succeeded is a different question from whether
    the mail was sent, and a mail server refusing a 40 MB attachment must not
    make a finished run look failed.

    **Stdin is `/dev/null`, and that is not a guard but the simpler
    behaviour.** Inherited, the hook did four different things depending on how
    the run was launched: with stdin `/dev/null` it returned in 0.07 s, on an
    open pipe nobody closes — what an idle terminal looks like to a reader — it
    was still running after 15 s, `sbatch` was safe because SLURM hands a job
    `/dev/null`, and under `--tui` the child would have been reading a terminal
    Textual holds in raw mode. That hang came *after* the report was written,
    with nothing on screen to say what it was waiting for, and it reached the
    documented example: `mutt -s X -a file -- addr` takes the message body from
    stdin. Measured 2026-09-22, before release, which is why it could be
    changed at all.

    It removes no capability. A hook that genuinely wants the user reads
    `< /dev/tty`, which reopens the controlling terminal whatever stdin is, and
    fails cleanly under a queue where there is nobody to prompt. Interaction
    becomes something asked for rather than something inherited by accident.

    Returns `(returncode, output)`; `output` is empty unless `capture`, which
    the TUI needs because a subprocess writing to an inherited stdout would
    scribble over a full-screen interface.
    """
    if not command:
        return 0, ""
    env = {**os.environ,
           "COMPAREM2_REPORT": str(report),
           "COMPAREM2_OUTPUT": str(workdir)}
    # Removed from the child, so a hook that itself runs comparem2 — a
    # re-render, a second output directory — does not inherit the variable that
    # started it and recurse without a bound.
    env.pop("COMPAREM2_ON_REPORT", None)
    # The hook's relative paths mean what they looked like they meant, for
    # invocation_dir()'s reason: under `pixi run` the cwd is the manifest root.
    base = base if base is not None else invocation_dir()
    result = subprocess.run(command, shell=True, cwd=str(base), env=env,
                            stdin=subprocess.DEVNULL,
                            capture_output=capture, text=capture)
    output = ((result.stdout or "") + (result.stderr or "")) if capture else ""
    return result.returncode, output


def _same(a: Path, b: Path) -> bool:
    """Two paths naming the same place, whether or not either exists."""
    return a.expanduser().resolve() == b.expanduser().resolve()


def _origin(value: Path, var: str | None, default: Callable[[], Path]) -> str:
    """Where `value` came from: the environment, the command line, or neither.

    The case worth naming is the third one. `$COMPAREM2_DATABASES` set *and*
    overridden by `-d` looks identical to the variable never having been set,
    and a user who exported it in `.bashrc` months ago has no way to tell those
    apart from inside a run.

    `default()` reads the variable itself, so it is only consulted when the
    variable is unset — where it returns the built-in default by construction.
    `var` is None for a setting no environment variable reaches.
    """
    env = os.environ.get(var) if var else None
    if env:
        return f"${var}" if _same(value, Path(env)) else f"given, overriding ${var}"
    return "default" if _same(value, default()) else "given"


def run_settings(workdir: Path, databases: Path, conda_prefix: Path | None,
                 profile: str | None, base: Path | None = None,
                 ) -> list[tuple[str, str, str]]:
    """The four locations a run depends on, each with where its value came from.

    `(what, where, origin)` triples, for the TUI's header. Three of these are
    settable by environment variable, and each one decides something a run
    cannot report on its own: a `$COMPAREM2_DATABASES` pointing somewhere
    unexpected re-downloads up to 62.5 GB, a `$COMPAREM2_CONDA_PREFIX` that
    moved means every tool environment solves again — Snakemake keys a deployed
    environment on the prefix's realpath — and `$SNAKEMAKE_PROFILE` decides
    whether this is a queue run at all. None of the three is visible anywhere
    in the interface otherwise, and all are typically set once in a shell
    profile and then forgotten.
    """
    base = base if base is not None else invocation_dir()
    # None reaches here only from a caller that built the run itself; `main()`
    # always resolves one. Saying so beats printing "None" as if it were a path.
    envs = ((str(conda_prefix),
             _origin(conda_prefix, "COMPAREM2_CONDA_PREFIX", default_conda_prefix))
            if conda_prefix is not None else
            ("<snakemake's own>", "unset"))
    return [
        ("output", str(workdir),
         _origin(workdir, None, lambda: resolve(DEFAULT_OUTPUT, base))),
        ("databases", str(databases),
         _origin(databases, "COMPAREM2_DATABASES", default_databases)),
        ("tool envs", *envs),
        ("execution", profile or "local", profile_origin(profile, base)),
    ]


def host_platform() -> str:
    """Where this is running, as the user would name it: "Linux", "Linux on
    arm", "macOS", "Windows", or `sys.platform` for anything else."""
    if sys.platform.startswith("linux"):
        return ("Linux on arm" if platform.machine() in ("aarch64", "arm64")
                else "Linux")
    return {"darwin": "macOS", "win32": "Windows"}.get(sys.platform, sys.platform)


def unsupported_platform() -> str | None:
    """The platform's name if the pipeline is refused on it, else None.

    Refused only where tools cannot even be installed: on Windows five have
    no build at all. macOS and Linux on arm run, with a warning
    (`platform_warning`). Both used to be weighed the other way. On macOS,
    `--demo` once got 14 s into a conda solve and died on an "unsatisfiable"
    naming panaroo and prokka (2026-10-12), and the refusal that followed
    blocked every tool for one that fails, so `--until seqkit` was refused
    too. Since GTDB-Tk 2.9.0 all six environments install there, and the one
    failure through the pipeline is checkm2 (DECISIONS.md, 2026-12-18).
    """
    name = host_platform()
    return None if name in ("Linux", "Linux on arm", "macOS") else name


def platform_warning(selected: list[str] | None, keep_going: bool) -> str | None:
    """What to say before a run on a platform that runs but is not supported.

    Names only what this run would reach: the tool in `KNOWN_BROKEN`, then
    every tool and view that reads its output, which Snakemake never starts
    once it has failed. None on x86-64 Linux.
    """
    name = host_platform()
    if name == "Linux":
        return None
    tools = CATALOGUE.closure(selected)
    present = {t.name for t in tools}
    failures = []
    for tool, why in KNOWN_BROKEN.get(name, {}).items():
        if tool not in present:
            continue
        downstream = [t.name for t in tools if t.name != tool
                      and tool in {d.name for d in CATALOGUE.closure([t.name])}]
        downstream += [f"the {v.name} view" for v in CATALOGUE.views_for(selected)
                       if tool in v.needs]
        with_it = (", ".join(downstream[:-1]) + " and " + downstream[-1]
                   if len(downstream) > 1 else "".join(downstream))
        failures.append(f"{tool} ({why})"
                        + (f", and with it {with_it}" if downstream else ""))
    lines = [f"warning: CompareM2 is not supported on {name} yet."]
    if failures:
        lines += ["Known to fail here: " + "; ".join(failures) + "."]
        if not keep_going:
            lines += ["Add --keep-going to finish the other tools; without it "
                      "the run stops at the first failure."]
    return "\n".join(lines)


def missing_conda() -> str | None:
    """The one preflight left, and the one that actually fires.

    Snakemake deploys every tool, so nothing checks for tools on PATH any more
    — but that hands the whole job to `conda`, which Snakemake looks up by name
    and reports as `Error running conda info` from inside DAG construction,
    naming neither PATH nor what the caller should do. Cost a failed run on
    2026-09-03, where conda existed but was a pixi global outside the
    environment's PATH.

    Strictly `conda`, not mamba or micromamba: Snakemake shells out to
    `conda info --json` regardless of which one solves, so accepting a
    micromamba-only machine here would pass the check and fail the run.
    """
    return None if shutil.which("conda") else "conda"


def lock_files(workdir: Path) -> list[Path]:
    """Lock files a Snakemake run left on `workdir`.

    Snakemake locks its working directory by writing
    `.snakemake/locks/<n>.{input,output}.lock`, and removes the whole directory
    when the run ends cleanly. Files still there therefore mean one of two
    things, and *nothing in them says which*: a run is going on right now, or
    one was killed and never got to clean up. A lock file holds a list of paths,
    not a PID.

    Snakemake's own `Persistence.locked` is narrower — it asks whether the locked
    paths intersect *this* DAG's inputs and outputs, which needs a built DAG.
    Here every run in a directory is the same workflow over the same outputs, so
    presence is the answer, and it can be had before Snakemake is started.
    """
    lockdir = workdir / ".snakemake" / "locks"
    return sorted(lockdir.glob("*.lock")) if lockdir.is_dir() else []


def unlock(workdir: Path) -> str | None:
    """Release a lock on `workdir`. Returns None on success, else what went wrong.

    Snakemake's own `--unlock` against the Snakefile the run left behind, which
    is the only thing that clears the lock in a way Snakemake will believe.

    Shared by `--unlock` and the TUI's `u`, so the two cannot disagree about
    where the Snakefile is or what a failure means. Output is captured rather
    than inherited: under the TUI anything written to stderr scribbles over the
    display, and the CLI reprints what it got.
    """
    snakefile = workdir / ".comparem2" / "Snakefile"
    if not snakefile.is_file():
        # No generated Snakefile means no run ever started here, so there is no
        # lock either. Say where we looked: the likely mistake is a missing
        # --output, and the default is not in sight of the cwd.
        return (f"nothing to unlock: no run in {workdir}\n"
                "A run leaves its Snakefile in <output>/.comparem2/. Pass "
                "--output if this one wrote somewhere else.")
    result = subprocess.run([sys.executable, "-m", "snakemake",
                             "--snakefile", str(snakefile),
                             "--directory", str(workdir), "--unlock",
                             # Clearing a lock is local bookkeeping, and it must
                             # stay that way whether or not $SNAKEMAKE_PROFILE
                             # is exported — see profile_flag().
                             *profile_flag(None)],
                            capture_output=True, text=True)
    if result.returncode:
        tail = (result.stderr or result.stdout or "").strip().splitlines()
        return "snakemake --unlock failed: " + (tail[-1] if tail else
                                                f"exit {result.returncode}")
    return None


def locked_message(workdir: Path) -> str:
    """A lock is either a live run or a dead one, and nothing says which."""
    return (f"{workdir} is locked: another run is writing there, or one was "
            "stopped before it could clean up. If nothing else is running on it: "
            f"comparem2 --unlock --output {shlex.quote(str(workdir))}")


def _signalled_with_child() -> bool:
    """Did the SIGINT we just took reach Snakemake as well?

    Yes when it came from the terminal: Ctrl-C goes to the whole foreground
    process group, which is ours and the child's. Not when someone signalled
    this process alone (`kill -INT`, `timeout -s INT`), and then it has to be
    passed on. Sending it twice is not harmless — a second SIGINT can cut
    Snakemake's own cleanup short, which is the thing being waited for.
    """
    try:
        tty = os.open("/dev/tty", os.O_RDONLY)
    except OSError:
        return False
    try:
        return os.tcgetpgrp(tty) == os.getpgrp()
    except OSError:
        return False
    finally:
        os.close(tty)


def run_snakemake(cmd: list[str]) -> int | None:
    """Run Snakemake to the end. None means the user stopped it.

    Not `subprocess.run`, because of what that does on Ctrl-C: it gives the
    child 0.25 s and then SIGKILLs it. Snakemake takes the same SIGINT and
    starts cancelling — `scancel` for a queue, its job processes locally — and
    is killed partway, so the lock stays behind and the next run refuses to
    start. Measured on GenomeDK on 2026-10-12: all 13 jobs cancelled, the lock
    left, and the re-run dying on `LockException`. So this waits, however long
    the cancelling takes, and leaves further Ctrl-Cs to Snakemake.
    """
    child = subprocess.Popen(cmd)
    try:
        return child.wait()
    except KeyboardInterrupt:
        pass
    print("stopping: Snakemake is cancelling its jobs and releasing the lock",
          file=sys.stderr)
    if not _signalled_with_child():
        child.send_signal(signal.SIGINT)
    previous = signal.signal(signal.SIGINT, signal.SIG_IGN)
    try:
        child.wait()
    finally:
        signal.signal(signal.SIGINT, previous)
    return None


def any_outputs_exist(selected: list[str] | None, workdir: Path,
                      databases: Path, samples: tuple[str, ...],
                      found: Mapping[str, Completion] | None = None) -> bool:
    """Did any selected tool leave a complete set of declared outputs?

    The question behind "is there anything to report". Asked of the declared
    outputs rather than of the exit code, because a run can fail one tool and
    finish twelve.

    One finished unit of work is enough — a single genome's annotation is worth
    reporting — which is why this reads `complete > 0` and not `Completion.done`.

    `found` is a `completions()` map already read from the same directory, so a
    caller that is about to render the report walks the tree once, not twice.
    """
    if found is None:
        found = completions(CATALOGUE, selected, workdir, databases, samples)
    return any(found[tool.name].complete
               for tool in CATALOGUE.closure(selected))


def invocation_dir() -> Path:
    """The directory the command was typed in, which is not always the cwd.

    `pixi run comparem2 ...` executes the task from the workspace manifest
    root, not from the shell's directory, so `pixi run comparem2 *.fna` in a
    subdirectory arrives as relative paths that resolve against the wrong
    place: every input is reported missing, including ones plainly listed by
    `ls` in that same shell. Pixi sets `$INIT_CWD` to the directory the task
    was launched from (verified against pixi 0.78.0), and honouring it makes a
    relative path mean what it looked like it meant.

    Outside pixi the variable is unset and the cwd is already right.
    """
    init = os.environ.get("INIT_CWD")
    if init and Path(init).is_dir():
        return Path(init)
    return Path.cwd()


def resolve(path: Path, base: Path) -> Path:
    """A user-supplied path made absolute, relative to `base`.

    `base / path` leaves an already-absolute path untouched, so this changes
    nothing except the relative case it exists for.
    """
    return (base / path.expanduser()).resolve()


# The characters a path may hold: what a tool's own shell can take unquoted.
# Not only our Snakefile's problem, which quoting solved: three tools pass
# paths to a shell themselves. With `--output 'efm fixed'` on 2026-09-24,
# GTDB-Tk refused the genome paths outright ("contains a space, this is
# unsupported by downstream applications"), CheckM2's prodigal call ran
# `sh: cannot create /…/efm`, and Panaroo's cd-hit call (`shell=True`) split
# the path. So a space, a quote, `$` or any other shell metacharacter cannot be
# made to work from here, and `{`/`}` also fail DAG construction. Unicode
# letters are fine — no shell treats them specially.
#
# Narrower than "what a shell can take": Panaroo refuses a `,` in a GFF path
# (it writes paths into `gene_data.csv`), found on 2026-09-25 with
# `--output 'kørsel+a=b,c:d@e%f'`, 27 of 31 steps. `+ = : @ %` never reached
# Panaroo, snp-dists or FastTree in that run, so they are out too. What is left
# is what has run end to end: `kørsel-2026.09_x`, 31 of 31.
_UNSAFE_IN_PATH = re.compile(r"[^\w./-]")


def refuse_unsafe(path: Path, flag: str) -> None:
    """Stop before anything is written, rather than minutes into a run."""
    bad = sorted(set(_UNSAFE_IN_PATH.findall(str(path))))
    if bad:
        shown = " ".join("a space" if c == " " else repr(c) for c in bad)
        raise SystemExit(
            f"{flag} {str(path)!r}: CompareM2 cannot use a path containing "
            f"{shown}. Some of its tools pass paths through a shell unquoted, so "
            "use only letters, digits and _ . / - in this path.")


def resolve_profile(profile: Path | None, base: Path) -> str | None:
    """The one answer to "is this run going to a queue, and under which profile".

    `--profile` wins; with no flag, **`$SNAKEMAKE_PROFILE`** decides. That is
    Snakemake's own variable, not one of ours: its `--profile` is declared with
    `env_var="SNAKEMAKE_PROFILE"` and its parser subclasses
    `configargparse.ArgumentParser`, so `parse_args()` reads the variable and
    then reparses with that profile's `config.yaml` as defaults (read in 9.16.3,
    the pinned version).

    Which means the variable was already half-honoured, in the worst available
    way. The CLI path shells out to Snakemake, so an exported variable *did*
    submit the run — while `run_settings()` reported `execution: local` and a
    `--cores 4` nobody typed was appended, because the gate for that tested the
    flag rather than the effective profile. The TUI path uses Snakemake's API,
    which has no notion of a profile, so the same variable submitted nothing.
    Reading it here is what makes one exported variable mean one thing on both
    paths. v2 spelled this `$COMPAREM2_PROFILE`; a second name for Snakemake's
    own setting would buy nothing and need a precedence rule.

    `none` is Snakemake's spelling of "no profile at all", and it is how one run
    escapes an exported variable. It arrives path-shaped and leaves as None, so
    everything downstream treats it as the local run it is — `profile_flag()`
    is what stops Snakemake from reading the variable back.

    Snakemake accepts two other forms: a path to a directory holding
    `config.yaml`, and a bare *name* it looks up in `~/.config/snakemake` and
    the system config directory (`appdirs.AppDirs("snakemake", "snakemake")`,
    so XDG on Linux). Both have to keep working, and they need opposite
    treatment — a relative path has to be made absolute against the directory
    the user typed in, for `invocation_dir()`'s reason, while a bare name must
    be passed through untouched or Snakemake's lookup never happens.

    So: resolve it, and keep the resolved form only if that is a directory that
    exists. Otherwise hand the string back unchanged and let Snakemake's own
    profile search produce the error, which names the places it looked.
    """
    named = str(profile) if profile is not None \
        else os.environ.get("SNAKEMAKE_PROFILE")
    if not named or named == "none":
        return None
    resolved = resolve(Path(named), base)
    return str(resolved) if resolved.is_dir() else named


def profile_flag(profile: str | None) -> list[str]:
    """`--profile` for a Snakemake command line, always said out loud.

    `none` rather than nothing when there is no profile, because Snakemake
    reads `$SNAKEMAKE_PROFILE` itself. Omitting the flag would leave an
    exported variable free to submit a run this program had just described as
    local, and would make `--profile none` mean nothing at all. So every
    Snakemake launched from here names its profile, and what the header says is
    what runs.
    """
    return ["--profile", profile if profile is not None else "none"]


def profile_origin(profile: str | None, base: Path) -> str:
    """Where the execution setting came from: the flag, the variable, or neither.

    `_origin()`'s job for `$SNAKEMAKE_PROFILE`, and it cannot borrow it: a
    profile is a name *or* a directory, so "the value the variable holds" means
    whatever `resolve_profile()` makes of it rather than a path comparison.

    The case worth the code is the last one — a variable exported months ago
    and overridden by `--profile none` for this run looks exactly like no
    variable at all.
    """
    from_env = resolve_profile(None, base)
    if from_env is None:
        return "--profile" if profile else "default"
    if profile == from_env:
        return "$SNAKEMAKE_PROFILE"
    return ("--profile, overriding $SNAKEMAKE_PROFILE" if profile else
            "--profile none, overriding $SNAKEMAKE_PROFILE")


def slug(stem: str) -> str:
    """A sample name safe to use as a Snakemake wildcard and a path component.

    Spaces and shell metacharacters in filenames are normal in real data — v2's
    own test set contains `116_2 duplicate.fna` — and a wildcard containing a
    space silently produces a broken rule rather than an error.
    """
    cleaned = "".join(c if (c.isalnum() or c in "-_.") else "_" for c in stem)
    return cleaned.strip("_.") or "sample"


def parse_overrides(settings: list[str]) -> dict[str, tuple[tuple[str, str], ...]]:
    """Turn `--set tool--flag=value` into per-tool parameter tuples.

    Overrides are merged onto the tool's defaults: naming one flag replaces
    only that flag, which is what v2's config-file passthrough did. A flag with
    an empty value is passed bare.

    The flag keeps whatever dashes it was written with, so both `skani-c=125`
    and `treecluster--threshold=0.1` work. An earlier version split on the
    first `--` and prepended `--` to whatever followed, which could not express
    a single-dash flag at all: `skani-c=125` was rejected outright, and
    `skani--c=125` silently produced `-c 70 --c 125` — failing to replace the
    default *and* inventing a flag skani does not have.

    Tool names may themselves contain a dash (`snp-dists`), so the tool is
    matched against the catalogue longest-first rather than found by splitting.
    """
    known = sorted((t.name for t in CATALOGUE), key=len, reverse=True)
    merged: dict[str, dict[str, str]] = {}
    for setting in settings:
        tool = next((n for n in known if setting.startswith(n + "-")), None)
        if tool is None:
            raise SystemExit(
                f"--set needs TOOL-FLAG=VALUE with a known tool, got {setting!r}"
            )
        flag, sep, value = setting[len(tool):].partition("=")
        merged.setdefault(tool, dict(CATALOGUE[tool].params))[flag] = value if sep else ""

    return {
        tool: tuple(flags.items())
        for tool, flags in merged.items()
    }


def discover(directory: Path) -> list[Path]:
    """The assemblies in `directory`, for a command that named none.

    v2 shipped `input_genomes: "*.fna *.fa *.fasta *.fas"` in `config.yaml` and
    let Snakemake glob it, so a bare `comparem2` analysed the directory it was
    typed in. That is the shortest useful thing to type, and it survived the
    rewrite only as the error message telling you to type more.

    Not the shell's glob, so three things it gets for free have to be done here
    — all three measured rather than assumed:

    - **Hidden files are skipped.** `Path.glob` is not `glob.glob` and not the
      shell: it matches a leading dot, so `._116_2.fna` — the AppleDouble file
      a mac leaves on a shared volume — would arrive as a sample of its own.
    - **Directories are skipped.** `batch.fna/` matches the pattern and
      `stat()` on it succeeds, which is how a directory once showed up as a
      4.1 kB plasmid in the TUI's sample list.
    - **The order is fixed.** Sorted, because a directory listing is not, and
      two runs over the same directory should produce the same sample order.

    It looks in the directory the command was *typed* in rather than the cwd
    (see `invocation_dir()`), and it does not recurse: a results directory from
    an earlier run in the same place cannot feed the next one, and `-o` is not
    consulted to arrange that.
    """
    found = [path
             for suffix in ASSEMBLY_SUFFIXES
             for path in directory.glob(f"*{suffix}")
             if path.is_file() and not path.name.startswith(".")]
    return sorted(found)


def canonicalise(inputs: list[Path], workdir: Path) -> tuple[str, ...]:
    """Link each input to <workdir>/samples/<sample>/<sample>.fna.

    Everything downstream reads from this layout, so tools never see the user's
    directory structure and sample names come from exactly one place.
    """
    samples: list[str] = []
    for path in inputs:
        sample = slug(path.stem)
        if sample != path.stem:
            print(f"note: {path.name!r} -> sample {sample!r}", file=sys.stderr)
        if sample in samples:
            raise SystemExit(
                f"duplicate sample name {sample!r} from {path} — "
                "rename the input, sample names must be unique"
            )
        target = workdir / "samples" / sample / f"{sample}.fna"
        target.parent.mkdir(parents=True, exist_ok=True)
        # A stale link is not the same as a missing one: `exists()` follows the
        # link and reports False when it dangles, so a plain `symlink_to` would
        # then raise FileExistsError. This happens whenever a results directory
        # outlives a move of the inputs.
        if target.is_symlink() and target.resolve() != path.resolve():
            target.unlink()
        if not target.exists():
            if target.is_symlink():
                target.unlink()
            target.symlink_to(path.resolve())
        samples.append(sample)
    return tuple(samples)


def setup_environments(selected: list[str] | None, databases: Path,
                       conda_prefix: Path) -> int:
    """Deploy the tool environments now, so the first real run does not.

    Snakemake builds a missing environment during DAG construction, before the
    first job — so a first run sits silent for as long as the solves take, and
    on a cluster that is the point at which someone kills it. This is the same
    work, asked for on purpose.

    `--conda-create-envs-only` is Snakemake's own mode, so this creates exactly
    what a run would and nothing else. Two things make it usable as a *setup*
    step, both measured 2026-09-03:

    - **It needs no real data.** A DAG has to be constructible, which means the
      per-sample FASTA at the bottom of it must exist — so a 26-byte stub is
      written and thrown away. Nothing reads it, because nothing runs.
    - **It needs no databases.** Every database path in the DAG is some rule's
      output, so the graph closes with `--databases` pointing at a directory
      that does not exist. Setup therefore works before any of the 62.5 GB
      has been fetched.

    The workdir is temporary and that is safe, because Snakemake hashes a
    deployed environment from the **conda prefix** and the env file's content,
    not from where the env file sits: verified by pointing two runs with
    different `--output` at one prefix and watching the second build nothing.
    `--conda-prefix` is the one argument here that has to match what later runs
    use, since its realpath *is* in the hash.
    """
    envs = render_envs(CATALOGUE, selected)
    print(f"deploying {len(envs)} tool environments in {conda_prefix}",
          file=sys.stderr)

    scratch = Path(tempfile.mkdtemp(prefix="comparem2-setup-"))
    try:
        stub = scratch / "stub.fna"
        stub.write_text(">c1\nACGTACGTACGTACGTACGTAAGCTT\n")
        workdir = scratch / "workdir"
        workdir.mkdir()
        samples = canonicalise([stub], workdir)
        snakefile = prepare(CATALOGUE, selected, workdir, databases, samples)
        return subprocess.run([
            sys.executable, "-m", "snakemake",
            "--snakefile", str(snakefile),
            "--directory", str(workdir),
            "--cores", "1",
            "--software-deployment-method", "conda",
            "--conda-prefix", str(conda_prefix),
            "--conda-create-envs-only",
            # Setup is a frontend job by definition — it solves and unpacks
            # environments and executes no rule — so it says so rather than
            # inheriting `$SNAKEMAKE_PROFILE`. Nothing would have been
            # submitted either way: `--conda-create-envs-only` reaches
            # `dag_api.conda_create_envs()` in the same elif chain that
            # `execute_workflow()` sits at the end of (read in 9.16.3). The
            # point is that a profile's `default-resources`, `latency-wait` and
            # the rest arrive as argparse defaults, and `--setup` should build
            # the same environments on any machine.
            *profile_flag(None),
        ]).returncode
    finally:
        shutil.rmtree(scratch, ignore_errors=True)


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(prog="comparem2", description="A wide view of a set of assemblies.")
    # `*` rather than `+` because --setup takes none, and because naming none
    # is an invocation in its own right: see discover().
    p.add_argument("inputs", nargs="*", type=Path,
                   help="assembly FASTA files (default: the "
                        + ", ".join(f"*{suffix}" for suffix in ASSEMBLY_SUFFIXES)
                        + " files in the directory you are in)")
    p.add_argument("-o", "--output", type=Path, default=DEFAULT_OUTPUT,
                   help="output directory; letters, digits and _ . / - "
                        "only, because some tools pass it through a shell unquoted "
                        f"(default: {DEFAULT_OUTPUT})")
    p.add_argument("-d", "--databases", type=Path, default=None,
                   help="where databases live; shared across runs; letters, "
                        "digits and _ . / - only, as for --output (default: "
                        f"{default_databases()}, overridden for every run by "
                        "$COMPAREM2_DATABASES)")
    # Defaulted below rather than here, because with `--profile` it matters
    # whether the user *said* a number: a profile carries its own `cores:` and
    # `jobs:`, and an unasked-for `--cores 4` on the command line would beat
    # them — the profile's values arrive as argparse defaults, so anything
    # explicit wins. See DEFAULT_CORES.
    p.add_argument("-t", "--cores", type=int, default=None,
                   help=f"cores for Snakemake (default: {DEFAULT_CORES}; under "
                        "a profile, left to the profile unless given)")
    p.add_argument("--until", nargs="*", default=None, metavar="TOOL",
                   help="run only these tools and their dependencies; a view, "
                        "such as mimag, runs the tools it reads")
    # `TOOL-FLAG`, not `TOOL--FLAG`: the flag keeps whatever dashes the tool
    # spells it with, so `skani-c=125` and `treecluster--threshold=0.1` are
    # both well-formed. Matches the error `parse_overrides` raises.
    p.add_argument("--set", action="append", default=[], metavar="TOOL-FLAG=VALUE",
                   help="override a tool argument, e.g. "
                        "--set treecluster--threshold=0.1")
    p.add_argument("--tui", action="store_true",
                   help="interactive keyboard interface; opens with nothing "
                        "selected, seeded by --until when given")
    p.add_argument("--version", action="version", version=f"CompareM2 {__version__}")
    p.add_argument("--conda-prefix", type=Path, default=None,
                   help="where the tools' environments are deployed; shared "
                        f"across runs (default: {default_conda_prefix()}, "
                        "overridden for every run by $COMPAREM2_CONDA_PREFIX)")
    p.add_argument("--setup", action="store_true",
                   help="deploy the tool environments and exit, so the first "
                        "real run does not pay for them; takes no assemblies, "
                        "and needs no databases")
    p.add_argument("--demo", action="store_true",
                   help="run the four database-free analyses over six bundled "
                        "Enterococcus faecium plasmids; takes no assemblies, "
                        "and needs no databases")
    # A Snakemake profile directory or name, handed straight through. Cluster
    # submission is Snakemake's, not CompareM2's: the profile names the
    # executor (`slurm`, `cluster-generic`) and carries the account, partition
    # and default resources, and both plugins are already dependencies. v2
    # spelled this `$COMPAREM2_PROFILE` and shipped fourteen profiles in-tree;
    # two of the four it advertised as cluster-specific were unedited copies of
    # the templates, so this ships none and documents one.
    #
    # Defaulted from Snakemake's own variable rather than from None, so both
    # execution paths see the same value — see resolve_profile().
    p.add_argument("--profile", type=Path, default=None, metavar="DIR|NAME",
                   help="Snakemake profile for submitting to a cluster queue "
                        "(SLURM, PBS, SGE, LSF): a directory holding "
                        "config.yaml, or a name under ~/.config/snakemake. "
                        "Defaults to $SNAKEMAKE_PROFILE; --profile none runs "
                        "locally despite it. A failed job is retried once "
                        "unless the profile sets retries")
    p.add_argument("--keep-going", action="store_true",
                   help="keep running independent tools after one fails")
    p.add_argument("--dry-run", action="store_true",
                   help="list the jobs a run would execute, and why, without "
                        "running any")
    p.add_argument("--unlock", action="store_true",
                   help="release a stale lock left by a killed run on --output, "
                        "then exit; needs no assemblies")
    p.add_argument("--report-only", action="store_true",
                   help="re-render the report from existing outputs")
    # A shell string, unlike every other command this package builds — see
    # run_hook(). Defaulted below rather than here, so that --help does not
    # print whatever the user happens to have exported.
    p.add_argument("--on-report", metavar="COMMAND", default=None,
                   help="shell command to run once the report is written, with "
                        "$COMPAREM2_REPORT and $COMPAREM2_OUTPUT naming the "
                        "report and the output directory; does not run when no "
                        "report was written (default: $COMPAREM2_ON_REPORT)")
    args = p.parse_args(argv)

    # Before anything else reads it, because everything else does: `--setup`,
    # the Snakefile, the database total, the report. A name that is neither a
    # tool nor a view reached the user as a `KeyError` traceback until
    # 2026-12-14, raised from inside `closure()` halfway through the run setup.
    try:
        CATALOGUE.expand(args.until)
    except UnknownName as error:
        raise SystemExit(f"--until: {error}") from None

    # Every path the user typed is relative to where they typed it, which under
    # `pixi run` is not the cwd — see invocation_dir().
    base = invocation_dir()

    # Before any branch writes anything: `--demo` unpacks into the output
    # directory and `--setup` renders a Snakefile holding the database root.
    # The conda prefix is not written into a Snakefile, so it is not checked,
    # and neither is `--output` under `--setup`, which builds in a temporary
    # directory and never touches it — the default output sits in the current
    # directory, so checking it refused `--setup` run from a spaced path.
    if not args.setup:
        refuse_unsafe(resolve(args.output, base), "--output")
    refuse_unsafe(resolve(args.databases or default_databases(), base), "--databases")

    # Before `--demo` unpacks anything. A dry run and a report only read; they
    # deploy nothing, and both work here. macOS and Linux on arm are not
    # refused but warned, below, once the run's tools are known.
    unsupported = unsupported_platform()
    if unsupported and not (args.dry_run or args.report_only or args.unlock):
        raise SystemExit(
            f"CompareM2 does not run on {unsupported} yet: not all of its tools "
            "can be installed there. --dry-run and --report-only work here; "
            "run the analysis itself on a Linux machine.")

    if args.setup:
        # Rejected rather than ignored: a command naming genomes that are never
        # read should not look like it analysed them.
        if args.inputs:
            raise SystemExit("--setup takes no assemblies: it deploys the tool "
                             "environments and exits")
        if args.dry_run or args.tui or args.report_only or args.unlock:
            raise SystemExit("--setup does not combine with --dry-run, --tui, "
                             "--report-only or --unlock")
        if missing_conda():
            raise SystemExit(
                "not on PATH: conda\n"
                "--setup deploys the tool environments with conda, so conda "
                "has to be available. Install it, or add its directory to "
                "PATH — a pixi global lives in ~/.pixi/bin.")
        return setup_environments(
            args.until,
            resolve(args.databases or default_databases(), base),
            resolve(args.conda_prefix or default_conda_prefix(), base))

    if args.unlock:
        # Snakemake locks the output directory, and a run that died without
        # releasing it — SIGKILL, a lost node, a power cut — leaves the next
        # one refusing to start. Snakemake's own message names `--unlock`, but
        # it was not a flag CompareM2 had, so the only way out was to know that
        # a Snakefile sits in `<output>/.comparem2/` and to invoke Snakemake
        # against it by hand. Found by killing a 60.8 GB download.
        #
        # A lock belongs to an output directory and to nothing else, so this
        # takes `--output` and no assemblies. It used to fall through the whole
        # input path instead: `--unlock` on its own died on "no assemblies
        # given", which is a demand for something clearing a lock never reads,
        # and `*.fna --unlock` copied every genome into the workdir and
        # re-rendered the Snakefile before clearing anything. Assemblies are
        # accepted and ignored here, because adding --unlock to the command
        # that just died is how anyone would reach for it.
        workdir = resolve(args.output, base)
        problem = unlock(workdir)
        if problem:
            raise SystemExit(problem)
        print(f"unlocked {workdir}", file=sys.stderr)
        return 0

    if args.demo:
        # Rejected rather than merged, for --setup's reason: a command naming
        # genomes that are never analysed should not look like it analysed them.
        if args.inputs:
            raise SystemExit("--demo takes no assemblies: it runs the bundled "
                             "ones. Drop --demo to analyse your own.")
        # The assemblies land under the output directory, so `--demo` leaves
        # everything it made in one place a reader can inspect and delete.
        args.inputs = demo.extract(resolve(args.output, base) / "demo_assemblies")
        # Fixed rather than defaulted: the bundled inputs are plasmids, and
        # CheckM2 would report a correct and useless completeness near zero on
        # them. An explicit --until is still honoured, because someone asking
        # for a specific tool on known inputs has a reason.
        if args.until is None:
            args.until = list(demo.TOOLS)
        print(f"demo: {len(args.inputs)} bundled plasmids -> "
              f"{resolve(args.output, base)}\n"
              f"      '{demo.DUPLICATE_AS}' is '{demo.DUPLICATE_OF}' again, so "
              "the two should come out identical", file=sys.stderr)

    if not args.inputs:
        # v2's behaviour, restored: a bare `comparem2` runs on the directory it
        # was typed in. Announced rather than silent, and with the directory
        # named, because the failure this can produce is running on the wrong
        # set of genomes — which a count against a path catches immediately and
        # a count alone does not. `--setup`, `--demo` and `--unlock` never get
        # here; each returns or fills `inputs` above.
        args.inputs = discover(base)
        if args.inputs:
            print(f"no assemblies named, so using the "
                  f"{counted(len(args.inputs), 'assembly', 'assemblies')} "
                  f"in {base}", file=sys.stderr)

    if not args.inputs:
        patterns = ", ".join(f"*{suffix}" for suffix in ASSEMBLY_SUFFIXES)
        raise SystemExit(f"no assemblies given, and none found in {base} "
                         f"({patterns}) — name one or more FASTA files, "
                         "--demo to run the bundled ones, or --setup to deploy "
                         "the tool environments")

    inputs = [resolve(i, base) for i in args.inputs]

    # Report the resolved path, not what was typed: "no such file: 116_2.fna"
    # is unhelpful precisely when the file is sitting there in the directory
    # the user is looking at, and the absolute form says where we did look.
    missing = [str(i) for i in inputs if not i.exists()]
    if missing:
        raise SystemExit(f"no such file: {', '.join(missing)}")
    # A directory passes `exists()`, and was linked in as a genome that every
    # tool then failed on. Naming one is the natural slip now that a bare
    # `comparem2` reads the directory it is typed in — `discover()` already
    # skips them; this is the same rule for a path that was typed.
    folders = [str(i) for i in inputs if i.is_dir()]
    if folders:
        raise SystemExit(f"a directory, not an assembly: {', '.join(folders)} — "
                         "name the FASTA files in it (e.g. dir/*.fna), or run "
                         "comparem2 from inside it with no assemblies named")

    # Absolute, because Snakemake is given this as its working directory (see
    # below) and every generated path has to survive that.
    workdir: Path = resolve(args.output, base)
    databases: Path = resolve(args.databases or default_databases(), base)
    workdir.mkdir(parents=True, exist_ok=True)
    cores: int = args.cores if args.cores is not None else DEFAULT_CORES
    profile: str | None = resolve_profile(args.profile, base)
    conda_prefix: Path = resolve(args.conda_prefix or default_conda_prefix(), base)
    on_report: str | None = args.on_report or default_on_report()
    samples = canonicalise(inputs, workdir)

    tools = CATALOGUE.closure(args.until)
    print(f"{counted(len(samples), 'assembly', 'assemblies')}, "
          f"{counted(len(tools), 'tool', 'tools')}", file=sys.stderr)

    # After the count, so it is read against what this run will do: `--demo`
    # reaches no tool known to fail on macOS, a full run does.
    if not args.report_only and (warning := platform_warning(
            args.until, args.keep_going)):
        print(warning, file=sys.stderr)

    # The rule a failed run already follows: a report describing no results is
    # worse than no report. Here it was also announced with a download nobody
    # was going to make and handed to `--on-report` as if it were a product.
    if args.report_only and not any_outputs_exist(args.until, workdir,
                                                  databases, samples):
        raise SystemExit(f"nothing to report: no tool has finished in {workdir} "
                         "yet. Run without --report-only to produce results.")

    # Say it now rather than from inside DAG construction. Skipped where nothing
    # will be deployed: --report-only reads output that already exists.
    # (--unlock never reaches here; it returns above.) A --dry-run *is* checked,
    # because Snakemake queries conda while building the DAG.
    if not args.report_only and missing_conda():
        raise SystemExit(
            "not on PATH: conda\n"
            "CompareM2 runs each tool in an environment Snakemake deploys, so "
            "conda has to be available. Install it, or add its directory to "
            "PATH — a pixi global lives in ~/.pixi/bin.")

    # Only report what is actually going to be fetched. Announcing a total that
    # includes databases already on disk is how "databases: 143.2 GB" came to
    # be printed before a run that downloaded nothing at all.
    # And nothing at all under --report-only, which fetches nothing.
    pending = [db for db in CATALOGUE.databases(args.until)
               if not args.report_only
               and not db.ready_path(databases).exists()]
    if pending:
        known = sum(db.size for db in pending if db.size is not None)
        unmeasured = [db for db in pending if db.size is None]
        size = f"{known / 1e9:.1f} GB" if known else ""
        if unmeasured:
            size += (" + " if size else "") + f"{len(unmeasured)} of unknown size"
        names = ", ".join(db.name for db in pending)
        # Say where, because the default is no longer in sight of the cwd and
        # this is the line that precedes a download of up to 62.5 GB.
        print(f"to download: {names} ({size}) -> {databases}", file=sys.stderr)

    # One file per environment, so this is the number Snakemake will build: six
    # for the full catalogue, fewer under `--until`. Worth saying because the
    # first run pays for every one of those solves and later runs pay for none.
    envs = len(render_envs(CATALOGUE, args.until))
    print(f"tool environments: {envs} in {conda_prefix}"
          + ("" if conda_prefix.exists() else " (none built yet)"),
          file=sys.stderr)

    # Announced before the run, not after it. The variable's whole point is
    # that it is exported once and then forgotten, and a run that is going to
    # mail someone at the end should say so while there is still time to stop
    # it. Silent when no hook is set, which is the unremarkable case.
    if on_report:
        print(f"on report: {on_report}", file=sys.stderr)

    overrides = parse_overrides(args.set)

    if args.tui:
        if args.dry_run:
            raise SystemExit(
                "--dry-run and --tui do not combine: the tool list is already "
                "the dry run, and it shows the download size too")
        # Refused here, not drawn: an interface that cannot see the jobs shows
        # a run that never started and ends it "Nothing ran". The recipe
        # allows any Snakemake 9, so this is a Snakemake a user can have.
        from .runner import events_unavailable

        if (why := events_unavailable()) is not None:
            raise SystemExit(why)
        from .tui import launch

        return launch(inputs, workdir, databases, samples,
                      # Same rule as the subprocess path: with a profile, a
                      # number nobody asked for would override the profile's.
                      cores if (args.cores is not None or profile is None)
                      else None,
                      selected=args.until, overrides=overrides,
                      keep_going=args.keep_going,
                      conda_prefix=conda_prefix, command=_invocation(),
                      profile=profile, on_report=on_report, base=base)

    snakefile = prepare(CATALOGUE, args.until, workdir, databases, samples,
                        overrides=overrides)

    if not args.report_only:
        # Said out loud, because a queue run and a local run look identical
        # from here and one of the two ways to ask for a queue is a variable
        # exported months ago. Printed only when a profile or the variable is
        # in play: "local, default" is the unremarkable case, and the TUI shows
        # the same thing in its header on every run.
        if profile is not None or os.environ.get("SNAKEMAKE_PROFILE"):
            print(f"execution: {profile or 'local'} "
                  f"({profile_origin(profile, base)})", file=sys.stderr)
        cmd = [
            # `sys.executable -m`, not a bare `snakemake`: Snakemake is this
            # package's own dependency, so the right one is the one installed
            # beside the interpreter that is running. Calling it by name found
            # nothing at all when a conda-installed `comparem2` was invoked by
            # absolute path without its environment activated — a
            # FileNotFoundError traceback out of subprocess, three lines after
            # announcing what it was about to do.
            sys.executable, "-m", "snakemake",
            "--snakefile", str(snakefile),
            "--rerun-incomplete",
            # Snakemake locks its working directory, not its output paths, so
            # without this every run in one checkout shares `./.snakemake` —
            # two runs collided even with different --output, and a killed run
            # left a lock the next could not clear. Pointing it at the output
            # directory makes the lock mean what it should: runs writing to
            # different places are independent, runs writing to the same place
            # correctly refuse to overlap. This is why workdir is resolved to
            # an absolute path above.
            "--directory", str(workdir),
            # `--software-deployment-method` is the Snakemake 8+ spelling;
            # `--use-conda` survives as a deprecated alias and is not used here.
            # Unconditional: this is the only way a tool arrives.
            "--software-deployment-method", "conda",
            "--conda-prefix", str(conda_prefix),
        ]
        # Cluster submission is Snakemake's job. The profile names the executor
        # and carries the account, partition and default resources; nothing
        # here needs to know which queue system it is. Unconditional, `none`
        # included, so an exported `$SNAKEMAKE_PROFILE` cannot mean something
        # different to the subprocess than it meant to the line above.
        cmd += profile_flag(profile)
        # With a profile, only an explicit `-t` is forwarded. Not because it
        # would throttle the queue — measured on GenomeDK 2026-09-07, three
        # jobs against `jobs: 20` all started at 2.2 s under `--cores 1`, so
        # `--cores` governs local scheduling and not submission. It is because
        # a profile may set `cores:` itself, and a profile's values arrive as
        # argparse *defaults*, so our unasked-for 4 would quietly replace it.
        #
        # Keyed on the *effective* profile, not on `args.profile`: with
        # `$SNAKEMAKE_PROFILE` exported and no flag, this gate used to be open
        # and the 4 went out anyway — over the profile of a run this program
        # did not know was a queue run.
        if args.cores is not None or profile is None:
            cmd += ["--cores", str(cores)]
        if profile is not None:
            cmd += queue_retries_flag(cmd[3:])
        if args.keep_going:
            cmd.append("--keep-going")
        if args.dry_run:
            cmd.append("--dry-run")
        # Asked here, not left to Snakemake, because Snakemake's answer is an
        # exit code like any failed tool's: the run then went on to render a
        # report over the old results and say "some tools failed" when none
        # had run. A dry run takes no lock, so it is not refused.
        elif lock_files(workdir):
            raise SystemExit(locked_message(workdir))
        returncode = run_snakemake(cmd)
        if returncode is None:
            # No report: Ctrl-C means stop, and the results are whatever the
            # last finished job left, which the next run picks up from.
            print("stopped; the same command picks up where this left off",
                  file=sys.stderr)
            if lock_files(workdir):
                print(locked_message(workdir), file=sys.stderr)
            return 130
        if args.dry_run:
            return returncode
        failure = returncode
    else:
        failure = 0

    # A partial run still has a product. `--keep-going` exists to finish the
    # tools that can finish, and returning here withheld the report from twelve
    # tools because a thirteenth failed — measured on a real thirteen-tool run
    # where amrfinder died and no report was written at all. The TUI already
    # behaved this way; the CLI did not.
    #
    # The one case that stays silent is a run that produced nothing: a report
    # describing no results is worse than no report, which is the rule the TUI
    # settled on.
    found = completions(CATALOGUE, args.until, workdir, databases, samples)
    if failure and not any_outputs_exist(args.until, workdir, databases, samples,
                                         found):
        print("nothing ran; no report written", file=sys.stderr)
        return failure

    report = render_report(CATALOGUE, args.until, workdir, databases, samples,
                           command=_invocation(), found=found)
    print(f"report: {report}", file=sys.stderr)
    # After the report exists and before the return, so it fires on a partial
    # run too. That is the case the shell cannot express: `comparem2 && mail`
    # skips the mail exactly when `--keep-going` has salvaged twelve tools out
    # of thirteen, and `comparem2; mail` cannot tell that report from the one a
    # previous run left behind.
    hook, _ = run_hook(on_report, report, workdir, base)
    if hook:
        print(f"the --on-report command exited {hook}; the report is at "
              f"{report}", file=sys.stderr)
    if failure:
        print("some tools failed — the report covers the ones that did not",
              file=sys.stderr)
        return failure
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
