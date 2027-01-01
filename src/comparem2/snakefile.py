"""Generate a Snakefile from `Tool` specs.

This is the load-bearing idea of v3: tools are declared once, and the workflow
is derived. Snakemake still owns everything it is good at — DAG resolution,
resumability, retries, SLURM submission — but no rule is written by hand, so
adding a tool cannot mean editing a workflow.

The trick that makes it work is that `Context` renders paths from a sample
name, so building one with `sample="{sample}"` yields Snakemake wildcards from
exactly the same code that yields real paths at report time.
"""

from __future__ import annotations

import os
import shlex
import sys
from collections.abc import Sequence
from pathlib import Path

from .tools import Context, Registry, Scope, Tool

WILDCARD = "{sample}"
THREADS = "{threads}"

# Every rule's shell block opens with these two lines, and they are 3.4.0's
# byte for byte. Snakemake re-runs a job whose shell text has changed — its
# `code` trigger compares `rule.shellcmd` — so editing them re-runs every
# completed job in every output directory a user upgrades into, downloads
# included. 3.5.0 quoted `{log}` and dropped the `mkdir`, and 3.5.1 put both
# back before 3.5.0 was published. The unquoted `{log}` is safe only because
# `cli.refuse_unsafe` refuses any path a shell would split.
LOG_LINES = (
    "        mkdir -p $(dirname {log})",
    "        exec > {log} 2>&1",
)

# How many more times a failed download is tried, before everything that needs
# the database is given up. `bakta_db` ends by refreshing its AMRFinderPlus data
# from NCBI, and on 2026-12-18 that one step failed after the 1.34 GB before it
# had been fetched and checked, then worked when run again by hand. A tool's
# rule gets no retry on a local run, because there a failure is the input's
# (`runner.QUEUE_RETRIES`); a download's failure is mostly somebody else's
# server. It is set on the rule, so under a profile it replaces the profile's
# own `retries:` for these four rules and no others.
DOWNLOAD_RETRIES = 2


def install_paths() -> dict[str, str]:
    """Where this CompareM2 is, as the variables a generated Snakefile defines.

    A rule that runs our own code has to name it by absolute path (steps.py says
    why). Written into the shell text, that path made the text differ between
    two installs of the same version, and Snakemake re-runs a job whose shell
    text changed: a new environment for a new release re-ran CarveMe, GTDB-Tk
    and Panaroo in every existing output directory, and all that reads them.
    Snakemake compares the text *before* it fills in `{...}`, so a variable
    keeps the text the same wherever CompareM2 is installed.

    What it gives up: a new version of `carve_scip.py` or `biosynthesis.py`
    does not re-run anything by itself. It never did after an in-place upgrade.
    A change there that should reach old results has to change the command too.
    """
    return {"COMPAREM2_PYTHON": sys.executable,
            "COMPAREM2_DIR": str(Path(__file__).parent)}


def _word(arg: str) -> str:
    """One argument, quoted for a shell block, with our own paths as variables."""
    paths = install_paths()
    if arg == paths["COMPAREM2_PYTHON"]:
        return "{COMPAREM2_PYTHON:q}"
    package = paths["COMPAREM2_DIR"] + os.sep
    if arg.startswith(package):
        return "{COMPAREM2_DIR:q}/" + shlex.quote(arg[len(package):])
    return shlex.quote(arg)


def _ctx(workdir: Path, databases: Path, samples: tuple[str, ...], tool: Tool,
         overrides: dict[str, tuple[tuple[str, str], ...]] | None = None) -> Context:
    """A Context that renders wildcard paths for per-genome tools."""
    overrides = overrides or {}
    return Context(
        workdir=workdir,
        databases=databases,
        threads=THREADS,
        samples=samples,
        sample=WILDCARD if tool.scope is Scope.GENOME else None,
        params=overrides.get(tool.name, tool.params),
    )


def _inputs(ctx: Context, tool: Tool, registry: Registry) -> list[str]:
    """Files this tool needs: its assembly, plus its dependencies' outputs.

    A per-genome tool depends on its own sample's copy of an upstream output.
    A set-scope tool that depends on a per-genome tool needs *every* sample's
    copy, so the wildcard is expanded here rather than left to Snakemake.

    A tool's database is an input too, which is what makes downloads part of
    the DAG rather than a separate phase: Snakemake fetches it once, in
    parallel with unrelated work, and skips it when it is already there.
    """
    files = [str(ctx.assembly)] if tool.scope is Scope.GENOME else [str(a) for a in ctx.assemblies]

    if tool.database is not None:
        files.append(str(tool.database.ready_path(ctx.databases)))

    # Files the tool declares and `prepare()` writes. Declaring them as inputs
    # is what stops a rule from depending on something invisible: GTDB-Tk's
    # batchfile was named on its command line by a rule that never created it.
    if tool.files is not None:
        files += [str(p) for p in tool.files(ctx)]

    for dep_name in tool.needs:
        dep = registry[dep_name]
        if dep.scope is Scope.GENOME and tool.scope is Scope.SET:
            for sample in ctx.samples:
                dep_ctx = Context(ctx.workdir, ctx.databases, dep.threads, ctx.samples, sample)
                files += [str(o) for o in dep.outputs(dep_ctx)]
        else:
            dep_ctx = Context(ctx.workdir, ctx.databases, dep.threads, ctx.samples, ctx.sample)
            files += [str(o) for o in dep.outputs(dep_ctx)]
    return files


def _rule(tool: Tool, workdir: Path, databases: Path, samples: tuple[str, ...],
          registry: Registry,
          overrides: dict[str, tuple[tuple[str, str], ...]] | None = None) -> str:
    ctx = _ctx(workdir, databases, samples, tool, overrides)
    outputs = [str(o) for o in tool.outputs(ctx)]

    command = " ".join(_word(a) for a in tool.command(ctx))
    if tool.stdout_to_output:
        if len(outputs) != 1:
            raise ValueError(
                f"{tool.name}: stdout_to_output needs exactly one output, got {len(outputs)}"
            )
        command += f" > {shlex.quote(outputs[0])}"

    # Steps that run after the tool, to turn what it writes into what the spec
    # declared. Quoted the same way, so a glob reaches the step as a literal
    # rather than being expanded by the rule's shell against the pre-run
    # directory — which is empty of the files it is meant to match.
    post = [" ".join(_word(a) for a in step)
            for step in (tool.post(ctx) if tool.post else ())]
    pre = [" ".join(_word(a) for a in step)
           for step in (tool.pre(ctx) if tool.pre else ())]

    # shlex.quote escapes the braces of {sample}; unescape so Snakemake sees it.
    for token in (WILDCARD, THREADS):
        command = command.replace(f"'{token}'", token)
        post = [p.replace(f"'{token}'", token) for p in post]
        pre = [p.replace(f"'{token}'", token) for p in pre]

    log = str(ctx.out("logs", f"{tool.name}.log"))

    # Inside a shell block Snakemake exposes wildcards as `wildcards.sample`,
    # not bare `sample` — bare braces are only resolved in input/output paths.
    def shellify(text: str) -> str:
        return text.replace(WILDCARD, "{wildcards.sample}")

    lines = [
        f"rule {tool.name.replace('-', '_')}:",
        "    input:",
        *[f"        {_q(f)}," for f in _inputs(ctx, tool, registry)],
        "    output:",
        *[f"        {_q(o)}," for o in outputs],
        f"    log: {_q(log)}",
        f"    threads: {tool.threads}",
        # Unconditional: Snakemake deploying the tool is the only way a tool
        # arrives. There is no mode in which the pipeline expects one on PATH.
        # Named by *environment*, not by tool — several rules point at the same
        # file, which is what makes them one environment on disk. Eighteen rules
        # across six files; `basic` alone is named by seven of them.
        f"    conda: {_q('envs/' + tool.environment + '.yaml')}",
        "    shell:",
        f'        """',
        *LOG_LINES,
        *[f"        export {name}={shlex.quote(value)}"
          for name, value in (tool.env(ctx) if tool.env else ())],
        f"        mkdir -p {shellify(' '.join(_dirnames(outputs)))}",
        *[f"        {shellify(step)}" for step in pre],
        f"        {shellify(command)}",
        *[f"        {shellify(step)}" for step in post],
        f'        """',
        "",
    ]
    return "\n".join(lines)


def _download_rule(db, databases: Path) -> str:
    """One rule per database, whose output is the file that proves it arrived.

    Downloads are rules rather than a separate `--download` phase so that they
    inherit what Snakemake already does well: a half-finished database is
    redone, a failed fetch is tried again (`DOWNLOAD_RETRIES`), and fetching
    runs alongside work that does not depend on it. A database that is present
    gets no rule at all (`render`).

    Being a rule has a second consequence: a download needs an environment of
    its own, because two of these fetches run a tool binary (`bakta_db`,
    `amrfinder_update`) that the pipeline's own environment does not contain, and
    the other two need curl and tar, which nothing guarantees either.
    """
    ready = str(db.ready_path(databases))
    steps = db.fetch(databases) if db.fetch else []
    if not steps:
        raise ValueError(f"database {db.name} declares no fetch")
    if not db.conda:
        raise ValueError(
            f"database {db.name} declares no conda packages, so its download "
            "rule cannot be given an environment")
    return "\n".join([
        f"rule {db.rule}:",
        "    output:",
        f"        {_q(ready)},",
        f"    log: {_q(str(databases / 'logs' / ('download_' + db.name + '.log')))}",
        "    threads: 1",
        f"    retries: {DOWNLOAD_RETRIES}",
        f"    conda: {_q('envs/' + db.environment + '.yaml')}",
        "    shell:",
        '        """',
        *LOG_LINES,
        *[f"        {' '.join(shlex.quote(a) for a in step)}" for step in steps],
        '        """',
        "",
    ])


def _q(path: str) -> str:
    """Quote a path for a Snakefile, leaving {sample} as a live wildcard."""
    return '"' + path + '"'


def _dirnames(outputs: list[str]) -> list[str]:
    seen: dict[str, None] = {}
    for o in outputs:
        seen.setdefault(str(Path(o).parent), None)
    return [shlex.quote(d).replace(f"'{WILDCARD}'", WILDCARD) for d in seen]


def render(registry: Registry, selected: list[str] | None, workdir: Path,
           databases: Path, samples: tuple[str, ...],
           overrides: dict[str, tuple[tuple[str, str], ...]] | None = None) -> str:
    """The whole Snakefile, as text."""
    tools = registry.closure(selected)

    targets: list[str] = []
    for tool in tools:
        ctx = _ctx(workdir, databases, samples, tool, overrides)
        if tool.scope is Scope.GENOME:
            for sample in samples:
                s_ctx = Context(workdir, databases, tool.threads, samples, sample)
                targets += [str(o) for o in tool.outputs(s_ctx)]
        else:
            targets += [str(o) for o in tool.outputs(ctx)]

    # Downloads run wherever Snakemake is, not wherever the jobs go. Under a
    # cluster profile every rule is submitted by default, and a compute node is
    # the one machine that may have no outbound network: on GenomeDK a fetch
    # from a node dies with `CondaHTTPError: HTTP 000 CONNECTION FAILED`, and
    # it would take the 60.8 GB GTDB rule with it. The login node has the
    # network, and a download is I/O rather than compute, so it belongs there
    # whatever the executor. With no profile this changes nothing.
    #
    # Only a database that has not arrived gets a rule. Once its ready path
    # exists, it is an input like a genome: nothing produces it, so nothing can
    # re-run it. With a rule, Snakemake re-ran the download whenever the rule's
    # environment file changed, in the one output directory whose metadata
    # recorded the fetch, so 3.6.0's Python floor in `basic` would have fetched
    # GTDB's 60.8 GB again there and re-run GTDB-Tk after it (DECISIONS.md,
    # 2026-12-18). `cli.py` says "to download" by the same test.
    pending = [db for db in registry.databases(selected)
               if not db.ready_path(databases).exists()]
    downloads = [db.rule for db in pending]

    header = [
        "# Generated by comparem2 — do not edit.",
        "# Every rule below is derived from src/comparem2/catalogue.py.",
        "",
        # Defined here, not written into the rules: see `install_paths`.
        *[f"{name} = {value!r}" for name, value in install_paths().items()],
        "",
        *([f"localrules: {', '.join(downloads)}", ""] if downloads else []),
        "rule all:",
        "    input:",
        *[f"        {_q(t)}," for t in targets],
        "",
    ]
    body = [_download_rule(db, databases) for db in pending]
    body += [_rule(t, workdir, databases, samples, registry, overrides)
             for t in tools]
    return "\n".join(header) + "\n" + "\n".join(body)


def declared_files(registry: Registry, selected: list[str] | None, workdir: Path,
                   databases: Path, samples: tuple[str, ...]) -> dict[Path, str]:
    """Every `Tool.files` entry, with real paths rather than wildcards.

    The rule's `input:` gets these as `{sample}` templates from the same
    callable; this is the concrete side of that, one entry per sample for a
    per-genome tool.
    """
    out: dict[Path, str] = {}
    for tool in registry.closure(selected):
        if tool.files is None:
            continue
        contexts = ([Context(workdir, databases, tool.threads, samples, s)
                     for s in samples]
                    if tool.scope is Scope.GENOME else
                    [Context(workdir, databases, tool.threads, samples, None)])
        for ctx in contexts:
            out.update(tool.files(ctx))
    return out


def _env_file(packages: Sequence[str]) -> str:
    """A conda environment file, as text.

    Byte-for-byte stability matters beyond tidiness: Snakemake addresses a
    deployed environment by md5(realpath(envs_dir) + this content), so two rules
    whose env files are identical share one environment on disk — which is how
    amrfinder's download rule and its analysis rules end up looking at the same
    $CONDA_PREFIX, and how the same environment is reused across runs.
    """
    return ("channels:\n  - conda-forge\n  - bioconda\ndependencies:\n"
            + "\n".join(f"  - {p}" for p in packages) + "\n")


def render_envs(registry: Registry, selected: list[str] | None) -> dict[str, str]:
    """One conda environment file per *environment*, not per rule.

    So `len()` of this is the number of environments the user pays for — six for
    the full catalogue — rather than the number of rules that need one, which is
    eighteen. Content addressing would deduplicate identical files anyway; naming
    them by environment means the count is visible in the directory rather than
    inferred from md5s.

    A name carrying two different package lists is a bug, not a merge: one file
    would be written twice and whichever rule rendered last would silently
    decide what the other one ran in. Raised here rather than tested for,
    because this is the only place that could notice.
    """
    envs: dict[str, str] = {}

    def add(name: str, packages: Sequence[str], owner: str) -> None:
        text = _env_file(packages)
        if name in envs and envs[name] != text:
            raise ValueError(
                f"environment {name!r} is declared with two different package "
                f"lists; {owner} disagrees with an earlier rule")
        envs[name] = text

    for tool in registry.closure(selected):
        add(f"{tool.environment}.yaml", tool.conda, tool.name)
    for db in registry.databases(selected):
        if db.conda:
            add(f"{db.environment}.yaml", db.conda, f"database {db.name}")
    return envs


def prepare(registry: Registry, selected: list[str] | None, workdir: Path,
            databases: Path, samples: tuple[str, ...],
            overrides: dict[str, tuple[tuple[str, str], ...]] | None = None) -> Path:
    """Write the Snakefile and its env files; return the Snakefile path.

    Every entry point goes through here. They did not once: the TUI wrote the
    Snakefile itself and skipped the env files, so the `conda:` directive on
    checkm2's rule pointed at a file that did not exist. Snakemake ran the job,
    then failed *recording metadata* for it with a WorkflowError — which aborts
    the workflow rather than the job, so twelve tools with no relation to
    checkm2 never started. A missing 200-byte file killed a 13-tool run.
    """
    for path, text in declared_files(registry, selected, workdir, databases,
                                     samples).items():
        path.parent.mkdir(parents=True, exist_ok=True)
        # Only when it changed. These are rule *inputs*, so rewriting an
        # identical file would move its mtime and re-run the tool that reads it
        # on every invocation — for GTDB-Tk, a re-run measured in hours because
        # a four-line file was touched.
        if not path.exists() or path.read_text() != text:
            path.write_text(text)

    build = workdir / ".comparem2"
    (build / "envs").mkdir(parents=True, exist_ok=True)
    snakefile = build / "Snakefile"
    snakefile.write_text(render(registry, selected, workdir, databases, samples,
                                overrides=overrides))
    for name, text in render_envs(registry, selected).items():
        (build / "envs" / name).write_text(text)
    return snakefile
