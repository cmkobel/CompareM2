"""Unit tests for the v3 core.

v2 had no unit tests — everything was validated by running the pipeline in CI.
The generator is the wrong place to repeat that: a wrong wildcard produces a
Snakefile that parses fine and builds the wrong DAG, which an end-to-end run
catches slowly and expensively if at all.

Run with: pixi run pytest tests/unit -q
"""

from __future__ import annotations

import html
import importlib.util
import os
import re
import subprocess
import sys
from dataclasses import replace
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from comparem2.catalogue import CATALOGUE  # noqa: E402
from comparem2 import cli as cli_mod  # noqa: E402
from comparem2.cli import default_databases, parse_overrides, slug  # noqa: E402
from comparem2.guidance import GUIDANCE, citations  # noqa: E402
from comparem2.report import (  # noqa: E402
    _PARTITION_VOCABULARY_MINIMUM,
    render_report,
)
from comparem2.snakefile import render, render_envs  # noqa: E402
from comparem2.tools import Context, Registry, Scope, Tool  # noqa: E402

SAMPLES = ("A", "B", "C")

# Snakemake's CLI loads its executor plugins on first import, and the SLURM
# plugin runs `scontrol show config` while it does. Many tests below replace
# `subprocess.run` process-wide, so whichever test first reached that import
# did so under a fake: on GenomeDK, where `scontrol` exists, the plugin
# crashed on the fake's `stdout=None` and left a half-built registry that
# failed later tests (8 of 384 on 2026-10-12). So it is imported here, once,
# for real.
try:
    import snakemake.cli  # noqa: E402, F401
except ImportError:  # the suite also runs without Snakemake
    pass


@pytest.fixture(autouse=True)
def _as_on_linux(monkeypatch):
    """`main()` refuses Windows and warns on macOS and Linux on arm, and these
    tests run on a laptop too. Both are tested with this lifted."""
    monkeypatch.setattr(cli_mod, "host_platform", lambda: "Linux", raising=False)


@pytest.fixture(autouse=True)
def _no_profile_from_the_shell(monkeypatch):
    """A cluster user's exported `$SNAKEMAKE_PROFILE` turns every CLI test into
    a queue run, with a retry flag nobody expected: 23 of 384 failed that way
    on GenomeDK on 2026-10-12. A test that wants one sets it itself."""
    monkeypatch.delenv("SNAKEMAKE_PROFILE", raising=False)


# --- sample names --------------------------------------------------

@pytest.mark.parametrize("stem,expected", [
    ("116_2 duplicate", "116_2_duplicate"),  # v2's own test data
    ("GCF_000009205.2", "GCF_000009205.2"),
    ("weird;name&here", "weird_name_here"),
    ("...", "sample"),
    ("", "sample"),
])
def test_slug(stem, expected):
    assert slug(stem) == expected


def test_slug_output_is_wildcard_safe():
    for bad in ["a b", "a;b", "a/b", "a*b", "a{b}"]:
        assert not (set(slug(bad)) & set(" ;/*{}"))


# --- the contract --------------------------------------------------

def test_catalogue_is_the_agreed_set():
    assert len(CATALOGUE) == 14
    assert "antismash" not in CATALOGUE  # dropped: breaks the single env
    assert "gapseq" not in CATALOGUE  # dropped in favour of carveme
    assert "carveme" in CATALOGUE  # the one capability no competitor has
    # The fourteenth, added 2026-09-03: a model is not a result, so this reads
    # a phenotype off it. The only tool here whose program is ours.
    assert "biosynthesis" in CATALOGUE
    assert CATALOGUE["biosynthesis"].needs == ("carveme",)
    # One view, added 2026-12-14. Not a tool, so not among the fourteen.
    assert [(v.name, v.needs) for v in CATALOGUE.views] == [("mimag", ("checkm2", "bakta"))]
    assert "mimag" not in CATALOGUE
    # Removed 2026-09-02: a read-based metagenome profiler cannot take
    # assemblies, so its command could never have produced output.
    assert "sylph" not in CATALOGUE


@pytest.mark.parametrize("setting,tool,expected", [
    # A single-dash flag has to work: skani's compression factor is `-c`, and
    # an earlier parser prepended "--" to whatever followed the first "--",
    # which rejected `skani-c=125` and turned `skani--c=125` into
    # `-c 70 --c 125` — neither replacing the default nor naming a real flag.
    ("skani-c=125", "skani", ("-c", "125")),
    ("treecluster--threshold=0.1", "treecluster", ("--threshold", "0.1")),
    # A tool name containing a dash must not be split on it.
    ("snp-dists--x=1", "snp-dists", ("--x", "1")),
    # An empty value is passed as a bare flag.
    ("bakta--force=", "bakta", ("--force", "")),
])
def test_overrides_keep_the_flag_spelling(setting, tool, expected):
    result = parse_overrides([setting])
    assert tool in result
    assert expected in result[tool]


def test_override_replaces_rather_than_appends():
    """Naming a flag replaces that flag and leaves the tool's others alone."""
    before = dict(CATALOGUE["mashtree"].params)
    after = dict(parse_overrides(["mashtree--kmerlength=17"])["mashtree"])
    assert after["--kmerlength"] == "17"
    assert before["--kmerlength"] != "17"
    # every other default survives, and no flag is duplicated
    assert set(after) == set(before)
    assert after["--genomesize"] == before["--genomesize"]


def test_override_rejects_unknown_tool_and_malformed_input():
    for bad in ["nope--x=1", "skani", "--threshold=1", ""]:
        with pytest.raises(SystemExit):
            parse_overrides([bad])


def test_closure_pulls_dependencies():
    assert [t.name for t in CATALOGUE.closure(["fasttree"])] == ["bakta", "panaroo", "fasttree"]
    assert [t.name for t in CATALOGUE.closure(["seqkit"])] == ["seqkit"]


def test_closure_rejects_unknown_tool():
    with pytest.raises(KeyError):
        CATALOGUE.closure(["not-a-tool"])


# --- views: a name that selects tools and adds a section, but no rule -----

def _viewed_registry(needs=("checkm2", "bakta")):
    """Four real tools and one view over two of them."""
    from comparem2.tools import View
    tools = [CATALOGUE[n] for n in ("seqkit", "checkm2", "bakta", "panaroo")]
    return Registry(tools, views=[View("both", "Reads two tools.", needs)])


def test_a_view_stands_for_the_tools_it_reads():
    reg = _viewed_registry(needs=("panaroo", "checkm2"))
    # Expanded in the order named, repeats dropped.
    assert reg.expand(["both"]) == ["panaroo", "checkm2"]
    assert reg.expand(["checkm2", "both", "seqkit"]) == ["checkm2", "panaroo", "seqkit"]
    assert reg.expand(None) is None
    # And closed over dependencies like any selection: panaroo needs bakta.
    assert [t.name for t in reg.closure(["both"])] == ["checkm2", "bakta", "panaroo"]


def test_a_registry_iterates_tools_only():
    """Rules, environments, the docs and the TUI's rows are all built by
    iterating the registry, and a view has none of them."""
    reg = _viewed_registry()
    assert len(reg) == 4
    assert [t.name for t in reg] == ["seqkit", "checkm2", "bakta", "panaroo"]
    assert "both" not in reg
    assert [v.name for v in reg.views] == ["both"]


def test_a_view_is_checked_when_the_registry_is_built():
    from comparem2.tools import View
    tools = [CATALOGUE["seqkit"], CATALOGUE["checkm2"]]
    with pytest.raises(ValueError, match="duplicate"):
        Registry(tools, views=[View("seqkit", "Shadows a tool.", ("checkm2",))])
    with pytest.raises(ValueError, match="not a tool"):
        Registry(tools, views=[View("v", "Needs a typo.", ("chekm2",))])
    # A view over a view: one level only, so selecting one stays a sentence.
    with pytest.raises(ValueError, match="not a tool"):
        Registry(tools, views=[View("v", "First.", ("seqkit",)),
                               View("w", "Over a view.", ("v",))])
    with pytest.raises(ValueError, match="duplicate"):
        Registry(tools, views=[View("v", "One.", ("seqkit",)),
                               View("v", "Two.", ("checkm2",))])
    with pytest.raises(ValueError):
        View("v", "Reads nothing.", ())
    with pytest.raises(ValueError):
        View("v", "", ("seqkit",))
    # A tool added after a view may not take its name either.
    reg = Registry(tools, views=[View("v", "One.", ("seqkit",))])
    with pytest.raises(ValueError, match="duplicate"):
        reg.add(replace(CATALOGUE["bakta"], name="v"))


def test_views_for_is_every_view_whose_tools_are_all_selected():
    reg = _viewed_registry()
    assert [v.name for v in reg.views_for(None)] == ["both"]
    assert [v.name for v in reg.views_for(["both"])] == ["both"]
    assert [v.name for v in reg.views_for(["checkm2", "bakta"])] == ["both"]
    # panaroo pulls bakta in, so with checkm2 the view's tools are all there.
    assert [v.name for v in reg.views_for(["checkm2", "panaroo"])] == ["both"]
    assert reg.views_for(["checkm2"]) == []
    assert reg.views_for(["seqkit", "bakta"]) == []


def test_unknown_names_list_the_tools_and_views_that_would_work():
    from comparem2.tools import UnknownName
    reg = _viewed_registry()
    with pytest.raises(UnknownName) as caught:
        reg.closure(["bogus"])
    assert isinstance(caught.value, KeyError)
    message = str(caught.value)
    assert message.startswith("not a tool or view: bogus")
    assert "seqkit, checkm2, bakta, panaroo" in message
    assert message.endswith("Views: both")


def test_a_view_generates_no_rule_and_selects_only_its_tools():
    reg = _viewed_registry()
    text = render(reg, ["both"], Path("/res"), Path("/db"), SAMPLES)
    assert "rule both" not in text
    assert {m for m in re.findall(r"^rule (\w+):", text, re.M)} == {
        "all", "checkm2", "bakta", "download_checkm2", "download_bakta_light"}
    targets = text.split("rule all:")[1].split("\nrule ")[0]
    assert '"/res/checkm2/quality_report.tsv",' in targets
    for s in SAMPLES:
        assert f'"/res/samples/{s}/bakta/{s}.gff3",' in targets
    # The two tools' environments, plus `basic` for curl, which fetches
    # CheckM2's database; bakta's is fetched by `bakta_db`, in `annotation`.
    assert set(render_envs(reg, ["both"])) == {
        "checkm2.yaml", "annotation.yaml", "basic.yaml"}
    assert [d.name for d in reg.databases(["both"])] == ["checkm2", "bakta-light"]


def test_until_with_an_unknown_name_says_so_without_a_traceback(tmp_path, monkeypatch):
    """`--until bogus` ended in a KeyError traceback from inside `closure()`."""
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit) as caught:
        cli_mod.main(["--until", "seqkit", "bogus", "--dry-run"])
    message = str(caught.value.code)
    assert message.startswith("--until: not a tool or view: bogus. Tools: seqkit,")
    assert "biosynthesis" in message
    # Refused before anything was written.
    assert list(tmp_path.iterdir()) == []


def test_a_view_renders_first_and_only_when_its_tools_have_output(tmp_path, monkeypatch):
    from comparem2 import report as report_mod
    reg = _viewed_registry()
    seen = []

    def toy(view, ctx, workdir):
        seen.append((view.name, ctx.sample, ctx.samples))
        return '<p class="toy">the view body</p>'

    monkeypatch.setitem(report_mod.SECTIONS, "both", toy)
    (tmp_path / "checkm2").mkdir()
    (tmp_path / "checkm2" / "quality_report.tsv").write_text(
        "Name\tCompleteness\tContamination\nA\t99.0\t0.5\n")

    # bakta has produced nothing: no view.
    body = report_mod.render_report(reg, ["both"], tmp_path, Path("db"), ("A",)).read_text()
    assert "the view body" not in body and seen == []

    # One genome's annotation is enough, as one genome's output is for a tool.
    (tmp_path / "samples" / "A" / "bakta").mkdir(parents=True)
    (tmp_path / "samples" / "A" / "bakta" / "A.gff3").write_text("##gff-version 3\n")
    body = report_mod.render_report(reg, ["both"], tmp_path, Path("db"), ("A",)).read_text()
    assert seen == [("both", None, ("A",))]
    assert body.index('<h2 id="both">') < body.index('<h2 id="checkm2">')
    toc = body.split('<nav class="toc">')[1].split("</nav>")[0]
    assert toc.index("#both") < toc.index("#checkm2")
    assert "Reads two tools." in body
    # Tools are still what the count above the report counts.
    assert "2 of 2 tools produced output" in body


# --- the mimag view ------------------------------------------------------

def _full_rnas():
    from comparem2.mimag import RNAs, RRNA, STANDARD_AMINO_ACIDS
    return RNAs(rrna=frozenset(RRNA), amino_acids=STANDARD_AMINO_ACIDS)


@pytest.mark.parametrize("completeness, contamination, tier", [
    (100.0, 0.0, "HIGH"),
    (90.01, 4.99, "HIGH"),
    (90.0, 1.0, "MEDIUM"),     # ">90%": strict
    (95.0, 5.0, "MEDIUM"),     # "<5%": strict
    (50.0, 9.99, "MEDIUM"),    # "≥50%": inclusive
    (49.99, 9.99, "LOW"),
    (0.0, 0.0, "LOW"),
    (99.0, 10.0, "NONE"),      # "<10%" bounds every tier
    (30.0, 35.0, "NONE"),
])
def test_classify_puts_each_boundary_where_table_1_does(completeness, contamination, tier):
    from comparem2.mimag import Tier, classify
    verdict = classify(completeness, contamination, _full_rnas())
    assert verdict.tier is Tier[tier]
    # Short of high is empty exactly when the tier is high.
    assert (verdict.short_of_high == ()) == (verdict.tier is Tier.HIGH)


def test_classify_says_what_keeps_a_genome_from_high_quality():
    from comparem2.mimag import RNAs, STANDARD_AMINO_ACIDS, Tier, classify
    seventeen = frozenset(sorted(STANDARD_AMINO_ACIDS)[:17])
    draft = RNAs(rrna=frozenset({"5S"}), partial_rrna=frozenset({"16S"}),
                 amino_acids=seventeen)
    verdict = classify(97.31, 0.42, draft)
    assert verdict.tier is Tier.MEDIUM
    assert verdict.short_of_high == (
        "no 23S", "16S partial", "tRNAs for 17 of 20 amino acids, not 18")

    eighteen = RNAs(rrna=frozenset({"23S", "16S", "5S"}),
                    amino_acids=frozenset(sorted(STANDARD_AMINO_ACIDS)[:18]))
    assert classify(97.31, 0.42, eighteen).tier is Tier.HIGH

    # Every miss is listed, in reading order, each with the bound it misses.
    worst = classify(88.0, 12.5, RNAs())
    assert worst.tier is Tier.NONE
    assert worst.short_of_high == (
        "completeness 88.00%, not >90%", "contamination 12.50%, not <5%",
        "no 23S", "no 16S", "no 5S", "tRNAs for 0 of 20 amino acids, not 18")


def _mimag_run(tmp_path, quality: dict, gffs: dict) -> Path:
    """A results tree with CheckM2's table and some genomes' Bakta GFF3s."""
    (tmp_path / "checkm2").mkdir(parents=True, exist_ok=True)
    (tmp_path / "checkm2" / "quality_report.tsv").write_text(
        "Name\tCompleteness\tContamination\n"
        + "".join(f"{n}\t{a}\t{b}\n" for n, (a, b) in quality.items()))
    for sample, text in gffs.items():
        d = tmp_path / "samples" / sample / "bakta"
        d.mkdir(parents=True, exist_ok=True)
        (d / f"{sample}.gff3").write_text(text)
    return tmp_path


def _complete_gff3() -> str:
    """The draft's lines plus a full 16S and 23S, and tRNAs for all 20."""
    from comparem2.mimag import STANDARD_AMINO_ACIDS
    head, fasta = BAKTA_DRAFT_GFF3.split("##FASTA\n")
    trnas = "".join(
        f"contig_1\ttRNAscan-SE\ttRNA\t{i}\t{i + 70}\t.\t+\t.\tID=X_{i};"
        f"Name=tRNA-{a}(nnn);product=tRNA-{a}(nnn);anti_codon=nnn;amino_acid={a}\n"
        for i, a in enumerate(sorted(STANDARD_AMINO_ACIDS), start=1000))
    return head + BAKTA_FULL_16S_23S + trnas + "##FASTA\n" + fasta


def _mimag_rows(body: str) -> dict[str, list[str]]:
    table = body.split('<h2 id="mimag">')[1].split("<h2 ")[0]
    rows = {}
    for row in re.findall(r"<tr>(.*?)</tr>", table.split("<tbody>")[1]):
        cells = [re.sub(r"<[^>]+>", "", c) for c in re.findall(r"<td[^>]*>(.*?)</td>", row)]
        rows[html.unescape(cells[0])] = [html.unescape(c) for c in cells[1:]]
    return rows


def test_mimag_table_gives_every_genome_its_tier_and_the_reason(tmp_path):
    complete = _complete_gff3()
    run = _mimag_run(
        tmp_path,
        {"iso": (99.12, 0.31), "draft": (97.31, 0.42), "dirty": (98.0, 11.2),
         "half": (55.0, 2.0), "noannot": (99.0, 0.1)},
        {"iso": complete, "draft": BAKTA_DRAFT_GFF3, "dirty": complete,
         "half": complete})
    samples = ("draft", "iso", "dirty", "half", "noannot", "nocheck")
    # Annotated, but absent from CheckM2's table.
    (tmp_path / "samples" / "nocheck" / "bakta").mkdir(parents=True)
    (tmp_path / "samples" / "nocheck" / "bakta" / "nocheck.gff3").write_text(complete)

    body = render_report(CATALOGUE, ["mimag"], run, Path("db"), samples).read_text()
    rows = _mimag_rows(body)
    # Input order, every genome, the two without both inputs marked.
    assert list(rows) == list(samples)
    assert rows["iso"] == ["high", "yes", "yes", "yes", "20 of 20", ""]
    assert rows["draft"] == ["medium", "absent", "partial", "yes", "2 of 20",
                             "no 23S; 16S partial; tRNAs for 2 of 20 amino acids, not 18"]
    assert rows["dirty"] == ["no tier", "yes", "yes", "yes", "20 of 20",
                             "contamination 11.20%, not <5%"]
    assert rows["half"] == ["medium", "yes", "yes", "yes", "20 of 20",
                            "completeness 55.00%, not >90%"]
    assert rows["noannot"] == ["—"] * 6
    assert rows["nocheck"] == ["—"] * 6
    assert "2 of 6 genomes lack a CheckM2 estimate or a Bakta annotation" in body
    assert ("1 high-quality draft, 2 medium-quality drafts, 1 with no tier. "
            "A high-quality draft is &gt;90% complete") in body
    # The view is first, and the standard is cited because the table rendered.
    assert body.index('<h2 id="mimag">') < body.index('<h2 id="checkm2">')
    assert "doi:10.1038/nbt.3893" in body.split('<h2 id="methods">')[1]


def test_mimag_is_absent_without_bakta_and_so_is_its_citation(tmp_path):
    run = _mimag_run(tmp_path, {"A": (99.0, 0.5)}, {})
    body = render_report(CATALOGUE, ["checkm2"], run, Path("db"), ("A",)).read_text()
    assert 'id="mimag"' not in body
    assert "10.1038/nbt.3893" not in body
    # Not even with mimag asked for: bakta has produced nothing.
    body = render_report(CATALOGUE, ["mimag"], run, Path("db"), ("A",)).read_text()
    assert 'id="mimag"' not in body


def test_a_full_run_shows_mimag_without_being_asked(tmp_path):
    """A view renders whenever its tools ran, so `--until` naming it is one way
    to get it, not the only one; a plain run, `selected=None`, gets it too."""
    run = _mimag_run(tmp_path, {"A": (99.0, 0.5)}, {"A": _complete_gff3()})
    for selected in (None, ["checkm2", "bakta"], ["mimag"], ["checkm2", "panaroo"]):
        body = render_report(CATALOGUE, selected, run, Path("db"), ("A",)).read_text()
        assert _mimag_rows(body)["A"][0] == "high", selected


def test_the_duplicate_pair_gets_identical_mimag_rows(tmp_path):
    """The standing cross-check: the same genome twice, one name with a space
    canonicalised away, must read identically in every section."""
    gff = _complete_gff3()
    run = _mimag_run(tmp_path, {"116_2": (99.98, 0.21), "116_2_duplicate": (99.98, 0.21)},
                     {"116_2": gff, "116_2_duplicate": gff})
    rows = _mimag_rows(render_report(CATALOGUE, ["mimag"], run, Path("db"),
                                     ("116_2", "116_2_duplicate")).read_text())
    assert rows["116_2"] == rows["116_2_duplicate"]


def test_mimag_reads_the_numbers_the_checkm2_section_shows(tmp_path):
    """One reader for both, so a genome cannot be 90.0% in one table and
    something else in the other; and the band colour is the same object."""
    run = _mimag_run(tmp_path, {"A": (90.0, 4.99)}, {"A": _complete_gff3()})
    body = render_report(CATALOGUE, ["mimag"], run, Path("db"), ("A",)).read_text()
    assert _mimag_rows(body)["A"] == [
        "medium", "yes", "yes", "yes", "20 of 20", "completeness 90.00%, not >90%"]
    mimag_part = body.split('<h2 id="mimag">')[1].split('<h2 id="checkm2">')[0]
    checkm2_part = body.split('<h2 id="checkm2">')[1].split("<h2 ")[0]
    amber = "#b7791f"
    assert f"background:{amber}" in mimag_part      # the tier swatch
    assert f"background:{amber}" in checkm2_part    # the completeness bar


def test_mimag_says_so_when_checkm2_has_no_columns_to_read(tmp_path):
    (tmp_path / "checkm2").mkdir()
    (tmp_path / "checkm2" / "quality_report.tsv").write_text("Bin\tScore\nA\t1\n")
    d = tmp_path / "samples" / "A" / "bakta"
    d.mkdir(parents=True)
    (d / "A.gff3").write_text(_complete_gff3())
    body = render_report(CATALOGUE, ["mimag"], tmp_path, Path("db"), ("A",)).read_text()
    assert "no Completeness and Contamination columns" in body


def test_every_view_has_a_renderer():
    """A tool without a renderer falls back to a table of its output; a view
    has no output of its own to fall back to."""
    from comparem2.report import SECTIONS
    for view in CATALOGUE.views:
        assert view.name in SECTIONS, view.name


def test_until_mimag_runs_checkm2_and_bakta_and_nothing_else(monkeypatch, tmp_path, capsys):
    monkeypatch.delenv("INIT_CWD", raising=False)
    monkeypatch.setattr(cli_mod, "missing_conda", lambda: None)
    ran: list[list[str]] = []
    monkeypatch.setattr(cli_mod, "run_snakemake", lambda cmd: ran.append(cmd) or 0)
    (tmp_path / "a.fna").write_text(">c\nACGT\n")
    out, db = tmp_path / "out", tmp_path / "db"
    cli_mod.main([str(tmp_path / "a.fna"), "-o", str(out), "-d", str(db),
                  "--until", "mimag", "--dry-run"])
    err = capsys.readouterr().err
    assert "1 assembly, 2 tools" in err
    assert "to download: checkm2, bakta-light" in err
    snakefile = (out / ".comparem2" / "Snakefile").read_text()
    assert {m for m in re.findall(r"^rule (\w+):", snakefile, re.M)} == {
        "all", "checkm2", "bakta", "download_checkm2", "download_bakta_light"}
    assert sorted(p.name for p in (out / ".comparem2" / "envs").iterdir()) == [
        "annotation.yaml", "basic.yaml", "checkm2.yaml"]
    assert len(ran) == 1


@pytest.mark.asyncio
async def test_tui_seeds_a_views_tools_not_its_name():
    """A view has no row, so a seeded name could never be unticked."""
    pytest.importorskip("textual")
    from comparem2.tui import ComparemTUI

    app = ComparemTUI([], Path("results"), Path("databases"), SAMPLES, 4,
                      selected=["mimag"])
    async with app.run_test():
        assert app.selected == {"checkm2", "bakta"}
        assert "2 tools selected" in app.cost_text


def test_every_tool_renders():
    for tool in CATALOGUE:
        ctx = Context(Path("out"), Path("db"), 4, SAMPLES,
                      sample="A" if tool.scope is Scope.GENOME else None)
        assert all(isinstance(a, str) for a in tool.command(ctx))
        assert list(tool.outputs(ctx)), f"{tool.name} declares no outputs"


def test_stdout_tools_declare_exactly_one_output():
    for tool in CATALOGUE:
        if tool.stdout_to_output:
            ctx = Context(Path("out"), Path("db"), 4, SAMPLES,
                          sample="A" if tool.scope is Scope.GENOME else None)
            assert len(list(tool.outputs(ctx))) == 1, tool.name


def test_install_size_excludes_unmeasured():
    reg = Registry([CATALOGUE["checkm2"]])
    assert reg.install_size() == 1_735_095_710
    assert reg.unmeasured() == []
    assert [d.name for d in CATALOGUE.unmeasured(["bakta"])] == ["bakta-light"]


def test_dependency_cycles_are_impossible_in_catalogue():
    # closure() terminates; a cycle would hang or repeat.
    for tool in CATALOGUE:
        names = [t.name for t in CATALOGUE.closure([tool.name])]
        assert len(names) == len(set(names))


# --- rule generation -----------------------------------------------

def test_genome_rules_use_wildcards_set_rules_do_not():
    text = render(CATALOGUE, ["seqkit", "mashtree"], Path("res"), Path("db"), SAMPLES)
    assert '"res/samples/{sample}/seqkit/contigs.tsv"' in text
    assert '"res/mashtree/mashtree.newick"' in text
    assert "{sample}" not in text.split("rule mashtree:")[1]


def test_threads_are_substituted_by_snakemake():
    text = render(CATALOGUE, ["mashtree"], Path("res"), Path("db"), SAMPLES)
    assert "--numcpus {threads}" in text
    assert "--numcpus 8" not in text


def test_overrides_reach_the_rendered_command():
    """The parse tests above stop at the returned dict; this is the rest.

    `--set` was asserted only at `parse_overrides`, so nothing checked that
    the dict survives `render()` into the command line a rule actually runs —
    which is where the single-dash defect above was visible. Confirmed live on
    thylakoid 2026-09-09: skani's own log echoed `-c 125`.
    """
    overrides = parse_overrides(["skani-c=125", "mashtree--kmerlength=17"])
    text = render(CATALOGUE, ["skani", "mashtree"], Path("res"), Path("db"),
                  SAMPLES, overrides=overrides)

    skani = text.split("rule skani:")[1].split("\nrule ")[0]
    assert "-c 125" in skani
    assert "-c 70" not in skani  # replaced, not appended alongside

    mashtree = text.split("rule mashtree:")[1].split("\nrule ")[0]
    assert "--kmerlength 17" in mashtree
    assert "--genomesize 5000000" in mashtree  # a flag not named keeps its default

    # and the same rule rendered without overrides still carries the catalogue's
    assert "-c 70" in render(CATALOGUE, ["skani"], Path("res"), Path("db"), SAMPLES)


@pytest.mark.parametrize("tool", [t.name for t in CATALOGUE.closure(None)])
def test_every_command_carries_its_params(tool):
    """`--set` reaches every tool, as the docs promise. Until 2026-10-09 seven
    command lambdas never spliced `c.args()`, so `parse_overrides` accepted a
    setting for seqkit, checkm2, gtdbtk, mlst, panaroo, snp-dists or fasttree
    and the run silently ignored it. That left issue #156 with no workaround
    for panaroo."""
    spec = CATALOGUE[tool]
    ctx = Context(Path("out"), Path("db"), 4, SAMPLES,
                  sample=SAMPLES[0] if spec.scope is Scope.GENOME else None,
                  params=(("--PROBE", "x"),))
    argv = list(spec.command(ctx))
    i = argv.index("--PROBE")
    assert argv[i + 1] == "x"


def test_panaroo_drops_invalid_genes_rather_than_aborting():
    """Bakta's selenoprotein CDS (read through a TGA) is invalid to panaroo,
    which aborts the whole run on it without this flag. Issue #156."""
    assert ("--remove-invalid-genes", "") in CATALOGUE["panaroo"].params
    text = render(CATALOGUE, ["panaroo"], Path("res"), Path("db"), SAMPLES)
    panaroo = text.split("rule panaroo:")[1].split("\nrule ")[0]
    assert "--remove-invalid-genes" in panaroo


def test_shell_block_uses_wildcards_prefix():
    """Regression: bare {sample} in a shell block is a NameError at runtime.

    Snakemake resolves bare wildcards in input/output paths only; inside shell
    it exposes them as `wildcards.sample`. The generated Snakefile parsed fine
    and failed at execution, which is exactly the class of bug the end-to-end
    run is too slow to be the only guard against.
    """
    text = render(CATALOGUE, ["seqkit"], Path("res"), Path("db"), SAMPLES)
    shell = text.split("    shell:")[1]
    assert "{wildcards.sample}" in shell
    assert "{sample}" not in shell.replace("{wildcards.sample}", "")


def test_stdout_redirect_is_emitted():
    text = render(CATALOGUE, ["mashtree"], Path("res"), Path("db"), SAMPLES)
    assert "> res/mashtree/mashtree.newick" in text


def test_set_tool_depending_on_genome_tool_expands_all_samples():
    text = render(CATALOGUE, ["panaroo"], Path("res"), Path("db"), SAMPLES)
    for sample in SAMPLES:
        assert f'"res/samples/{sample}/bakta/{sample}.gff3"' in text
    # panaroo's own rule must not carry an unresolved wildcard
    assert "{sample}" not in text.split("rule panaroo:")[1]


def test_all_targets_cover_every_sample():
    text = render(CATALOGUE, ["seqkit"], Path("res"), Path("db"), SAMPLES)
    head = text.split("rule seqkit:")[0]
    for sample in SAMPLES:
        assert f'"res/samples/{sample}/seqkit/contigs.tsv"' in head


def test_every_rule_gets_an_environment():
    """Every rule, including the downloads — which is not a detail.

    The pipeline's own environment holds no tools at all, and two database
    fetches *are* tools: `bakta_db download` and `amrfinder -u`. A download
    rule without an environment fails with `command not found`.
    """
    text = render(CATALOGUE, None, Path("res"), Path("db"), SAMPLES)
    assert text.count("conda:") == len(CATALOGUE) + len(CATALOGUE.databases()) == 18
    downloads = text.split("rule all:")[1].split("rule seqkit:")[0]
    assert downloads.count("conda:") == len(CATALOGUE.databases())


def test_eighteen_rules_share_six_environments():
    """The count the user pays for is environments, not rules.

    Six, grouped by dependency ecosystem. This was two until 2026-09-07, when
    the thirteen-way co-solve stopped solving at all: any one ecosystem going
    bad upstream took the other twelve with it, and the Perl stack did. An
    environment per *tool* would still be wrong — v2's 25 in another form.
    """
    envs = render_envs(CATALOGUE, None)
    assert sorted(envs) == ["annotation.yaml", "basic.yaml", "carveme.yaml",
                            "checkm2.yaml", "gtdbtk.yaml", "perl.yaml"]

    text = render(CATALOGUE, None, Path("res"), Path("db"), SAMPLES)
    checkm2 = text.split("rule checkm2:")[1].split("rule ")[0]
    bakta = text.split("rule bakta:")[1].split("rule ")[0]
    assert 'conda: "envs/checkm2.yaml"' in checkm2
    assert 'conda: "envs/annotation.yaml"' in bakta
    # The DIAMOND conflict that made checkm2 separate in the first place.
    assert "bakta" not in envs["checkm2.yaml"]
    # The Perl stack is the fault line, so nothing else may share its file.
    perl = envs["perl.yaml"]
    assert all(t in perl for t in ("mashtree", "mlst", "panaroo"))
    for other in ("annotation.yaml", "basic.yaml", "carveme.yaml",
                  "checkm2.yaml", "gtdbtk.yaml"):
        for tool in ("mashtree", "mlst", "panaroo"):
            assert tool not in envs[other], (other, tool)


def test_the_weekly_check_exercises_every_environment():
    """`tests/environments/check.py` runs each environment's tools once a week.
    An environment it has no entry for would be built and never exercised,
    which is how a carveme with no solver passes a solve-only check."""
    spec = importlib.util.spec_from_file_location(
        "env_check", Path(__file__).parents[1] / "environments" / "check.py")
    check = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(check)
    names = {name.removesuffix(".yaml") for name in render_envs(CATALOGUE, None)}
    assert set(check.VERSIONS) == names
    assert set(check.environment_files()) == names
    assert set(check.EXERCISES) <= names


def test_environment_names_are_unambiguous():
    """One name, one package list. Otherwise the file is written twice and
    whichever rule rendered last decides what the other one ran in."""
    from comparem2.tools import Registry

    # Same environment name, two package lists: `skani` shares `basic` with
    # `seqkit`, so re-specifying one of them is the collision this catches.
    a = replace(CATALOGUE["seqkit"], conda=("bioconda::seqkit",))
    with pytest.raises(ValueError, match="two different package lists"):
        render_envs(Registry([a, CATALOGUE["skani"]]), None)


def test_every_tool_carries_a_minimum_version():
    """Unpinned bioconda solves silently select years-old broken builds, and a
    thirteen-way co-solve exposes all thirteen to that at once.

    Both instances found so far installed cleanly and crashed on first use:
    bakta 1.8.1 calls the pyrodigal 3.x-renamed `OrfFinder`, panaroo 1.1.2
    imports the Biopython-1.78-removed `Bio.Alphabet`.
    """
    for tool in CATALOGUE:
        for spec in tool.conda:
            # curl and tar are the exception: they are ubiquitous, versionless
            # in practice, and needed only to fetch a URL.
            if spec.startswith("conda-forge::"):
                continue
            assert ">=" in spec, f"{tool.name}: {spec} has no minimum version"


def test_basic_floors_python_at_3():
    """treecluster and treeswift depend on a bare `python`, and conda-forge
    still serves `python-1.6-0`, which has no dependencies of its own. On
    2026-12-07 a curl build linking OpenSSL 4 left no Python 3 that fit, the
    linux-64 solve took 1.6, and `TreeCluster.py` failed with a SyntaxError.
    With the floor alone, conda 26.9.4 took GraalPy 23.0.0's Python 3.10.8
    instead, so CPython is required as well.
    """
    conda = next(t for t in CATALOGUE if t.name == "treecluster").conda
    floors = [re.fullmatch(r"conda-forge::python>=(\d+)(\.\d+)*", s)
              for s in conda]
    assert any(m and int(m.group(1)) >= 3 for m in floors), conda
    assert "conda-forge::python_abi=*=*_cp*" in conda, conda


# --- database downloads -------------------------------------------

def test_every_database_declares_how_to_fetch_itself():
    """A declared size with no fetch is the bug this replaced: cm2 announced
    143.2 GB and then downloaded nothing, failing later inside a tool."""
    for db in CATALOGUE.databases():
        assert db.fetch is not None, f"{db.name} declares no fetch"
        steps = db.fetch(Path("/db"))
        assert steps, db.name
        for step in steps:
            assert all(isinstance(a, str) for a in step), db.name


def test_every_database_declares_its_fetch_environment():
    """`--use-conda` gives a rule the environment it asks for and nothing else,
    so a fetch that asks for nothing gets an empty environment."""
    for db in CATALOGUE.databases():
        assert db.conda, f"{db.name} declares no packages for its fetch"


def test_tool_run_fetches_pin_the_same_spec_as_the_tool():
    """A fetch that runs the tool's own binary must resolve to the tool's own
    build. Bakta is why: db 6.x is required by 1.12.x and refused by 5.1, so a
    pin that drifted here would fetch a database the tool then rejects."""
    for tool in ("bakta", "amrfinder"):
        assert CATALOGUE[tool].database.conda == CATALOGUE[tool].conda, tool


def test_amrfinder_download_and_analysis_share_one_environment():
    """Its database lives in $CONDA_PREFIX, so the download rule and the
    analysis rules have to land in the same deployed environment.

    Snakemake addresses one by md5(realpath(envs_dir) + env file content), so
    "the same environment" means the two files are byte-identical — not merely
    equivalent. Read from snakemake 9.26.1's conda.py.
    """
    assert CATALOGUE["amrfinder"].database.environment == \
        CATALOGUE["amrfinder"].environment == "annotation"
    # One name, one file, so they cannot differ — but the packages have to
    # agree too, or `render_envs` would refuse to name them the same thing.
    assert CATALOGUE["amrfinder"].database.conda == CATALOGUE["amrfinder"].conda
    assert list(render_envs(CATALOGUE, ["amrfinder"])) == ["annotation.yaml"]


def test_biosynthesis_shares_carvemes_environment():
    """Byte-identical env files, because that is the whole mechanism: Snakemake
    addresses a deployed environment by md5 of the file's content, so a drifted
    spec string would solve and build CarveMe twice for no benefit."""
    assert CATALOGUE["biosynthesis"].environment == \
        CATALOGUE["carveme"].environment == "carveme"
    # And it is CarveMe that is asked for, because ReFramed is what the wrapper
    # imports and it arrives with CarveMe rather than on its own.
    assert "carveme" in render_envs(CATALOGUE, ["biosynthesis"])["carveme.yaml"]


def test_database_ready_paths_are_distinct_and_under_the_root():
    paths = [db.ready_path(Path("/db")) for db in CATALOGUE.databases()]
    assert len(paths) == len(set(paths))
    for p in paths:
        assert str(p).startswith("/db/")


def test_download_rules_are_generated_and_wired_as_inputs():
    text = render(CATALOGUE, ["checkm2"], Path("/res"), Path("/db"), SAMPLES)
    assert "rule download_checkm2:" in text
    # the tool waits on the database, which is what puts fetching in the DAG
    checkm2 = text.split("rule checkm2:")[1]
    assert '"/db/checkm2/checkm2.dmnd",' in checkm2.split("output:")[0]


def test_download_rule_has_no_inputs_and_one_output():
    text = render(CATALOGUE, ["checkm2"], Path("/res"), Path("/db"), SAMPLES)
    block = text.split("rule download_checkm2:")[1].split("\nrule ")[0]
    assert "input:" not in block
    assert block.count('"/db/checkm2/checkm2.dmnd",') == 1


def test_only_selected_databases_get_download_rules():
    """--until seqkit needs nothing, so nothing should be fetched."""
    text = render(CATALOGUE, ["seqkit"], Path("/res"), Path("/db"), SAMPLES)
    assert "download_" not in text
    text = render(CATALOGUE, ["mashtree", "skani"], Path("/res"), Path("/db"), SAMPLES)
    assert "download_" not in text


def test_a_fetched_database_gets_no_download_rule(tmp_path):
    """A download rule re-runs when its environment file changes, and 3.6.0's
    Python floor changed `basic`, where GTDB's rule runs: in the output
    directory that first fetched it, an upgrade would have fetched 60.8 GB
    again. With no rule, the stamp is a plain input that nothing can re-run.
    The tool still waits on it, and a database without a stamp keeps its rule.
    """
    db = tmp_path / "db"
    gtdb = CATALOGUE["gtdbtk"].database.ready_path(db)
    gtdb.parent.mkdir(parents=True)
    gtdb.touch()

    text = render(CATALOGUE, None, tmp_path / "res", db, SAMPLES)
    assert "rule download_gtdb:" not in text
    assert "download_gtdb" not in text.split("rule all:")[0]
    assert f'"{gtdb}",' in text.split("rule gtdbtk:")[1].split("output:")[0]
    for other in ("checkm2", "gtdb", "bakta_light", "amrfinder"):
        if other != "gtdb":
            assert f"rule download_{other}:" in text
            assert f"download_{other}" in text.split("rule all:")[0]


def test_amrfinder_database_lives_under_databases():
    """Fetched by `amrfinder_update -d`, read by `amrfinder -d <dir>/latest`.

    Until 2026-11-07 it was `amrfinder -u`, which refuses `-d`, so the data sat
    in the conda prefix and was refetched whenever the environment was rebuilt.
    `amrfinder -u` must not come back: it would write where the tool, now
    pointed at `--databases`, no longer looks.
    """
    db = CATALOGUE["amrfinder"].database
    assert db.ready_path(Path("/db")) == Path("/db/amrfinder/.fetched")

    text = render(CATALOGUE, ["amrfinder"], Path("/res"), Path("/db"), SAMPLES)
    block = text.split("rule download_amrfinder:")[1].split("\nrule ")[0]
    assert "amrfinder_update -d /db/amrfinder\n" in block
    assert "amrfinder -u" not in text
    # The stamp comes after the update, so an interrupted fetch is redone.
    assert block.index("amrfinder_update") < block.index("touch /db/amrfinder/.fetched")
    assert "/res" not in block

    rule = text.split("rule amrfinder:")[1].split("\nrule ")[0]
    assert '"/db/amrfinder/.fetched",' in rule.split("output:")[0]
    assert "-d /db/amrfinder/latest" in rule


# --- steps around a command (GTDB-Tk) ------------------------------

def test_gtdbtk_batchfile_is_a_declared_input_that_prepare_writes(tmp_path):
    """The rule named a batchfile that nothing created.

    `--batchfile` pointed at a path no rule wrote, so the command would have
    failed on its first line. It had never been executed, so nothing said so.
    """
    from comparem2.snakefile import declared_files, prepare

    batchfile = tmp_path / ".comparem2" / "gtdbtk_batchfile.tsv"
    files = declared_files(CATALOGUE, ["gtdbtk"], tmp_path, tmp_path / "db", SAMPLES)
    assert list(files) == [batchfile]

    # Two columns, tab separated, no header — GTDB-Tk's documented format.
    lines = files[batchfile].splitlines()
    assert len(lines) == len(SAMPLES)
    for line, sample in zip(lines, SAMPLES):
        path, name = line.split("\t")
        assert name == sample
        assert path == str(tmp_path / "samples" / sample / f"{sample}.fna")
        assert "\t" not in name

    prepare(CATALOGUE, ["gtdbtk"], tmp_path, tmp_path / "db", SAMPLES)
    assert batchfile.read_text() == files[batchfile]

    text = render(CATALOGUE, ["gtdbtk"], tmp_path, tmp_path / "db", SAMPLES)
    rule = text.split("rule gtdbtk:")[1]
    assert f'"{batchfile}",' in rule.split("output:")[0]


def test_prepare_leaves_an_unchanged_declared_file_alone(tmp_path):
    """Rewriting it would move its mtime, and it is an input to a tool that
    takes hours. An identical file must not re-trigger the DAG.

    The mtime is backdated rather than compared between two calls: Linux
    timestamps a write from a coarse clock, so three `prepare()` calls inside a
    millisecond share an mtime and the naive version of this test passed on
    macOS and failed on thylakoid for reasons that had nothing to do with the
    behaviour under test.
    """
    import os

    from comparem2.snakefile import prepare

    batchfile = tmp_path / ".comparem2" / "gtdbtk_batchfile.tsv"
    prepare(CATALOGUE, ["gtdbtk"], tmp_path, tmp_path / "db", SAMPLES)

    os.utime(batchfile, (0, 0))
    prepare(CATALOGUE, ["gtdbtk"], tmp_path, tmp_path / "db", SAMPLES)
    assert batchfile.stat().st_mtime_ns == 0, "identical content was rewritten"

    # A different sample set is a different file, and must be written.
    prepare(CATALOGUE, ["gtdbtk"], tmp_path, tmp_path / "db", ("A", "B"))
    assert batchfile.stat().st_mtime_ns != 0
    assert len(batchfile.read_text().splitlines()) == 2


def test_gtdbtk_merges_its_two_domain_summaries(tmp_path):
    """It writes bac120 and ar53 separately and the spec declares one table.

    The comment claimed the rule concatenated them; no step did, so the
    declared output could never have appeared and the job would have failed on
    a missing output even with a working command.
    """
    text = render(CATALOGUE, ["gtdbtk"], Path("/res"), Path("/db"), SAMPLES)
    shell = text.split("rule gtdbtk:")[1].split('shell:')[1]
    lines = [ln.strip() for ln in shell.splitlines() if ln.strip()]

    # After the tool, not before it.
    tool_at = next(i for i, ln in enumerate(lines) if ln.startswith("gtdbtk "))
    merge_at = next(i for i, ln in enumerate(lines) if "merge-tsv" in ln)
    assert tool_at < merge_at

    step = lines[merge_at]
    assert "merge-tsv --out /res/gtdbtk/gtdbtk.summary.tsv" in step
    # Quoted, so the glob reaches the step instead of being expanded by the
    # rule's shell against a directory that is still empty.
    assert "'/res/gtdbtk/*.bac120.summary.tsv'" in step
    assert "'/res/gtdbtk/classify/*.ar53.summary.tsv'" in step
    # Never a bare `python`: under a conda deployment that is the tool's
    # interpreter, which does not have comparem2 installed. And never `-m`:
    # that needs the package importable, which under pixi means a relative
    # PYTHONPATH that does not survive a rule's working directory. A real run
    # died here with ModuleNotFoundError after a 60.8 GB download.
    # Both are variables the Snakefile defines, so that where CompareM2 is
    # installed stays out of the shell text (`install_paths`).
    assert step.startswith("{COMPAREM2_PYTHON:q} {COMPAREM2_DIR:q}/steps.py merge-tsv")
    assert " -m " not in step
    from comparem2 import steps as steps_mod
    assert f"\nCOMPAREM2_PYTHON = {sys.executable!r}\n" in text
    assert f"\nCOMPAREM2_DIR = {str(Path(steps_mod.__file__).parent)!r}\n" in text
    assert Path(steps_mod.__file__).is_absolute()


def test_gtdbtk_limits_its_placement_and_requires_a_version_that_can():
    """Unlimited, GTDB-Tk 2.9 asks for 304 GB to place one bacterium, and the
    whole set loses its taxonomy (thylakoid, 2026-12-28). The flag and the floor
    go together: an environment built for 3.6.1 may hold 2.7 or 2.8, which stop
    on the argument, and only a changed spec makes Snakemake build another."""
    text = render(CATALOGUE, ["gtdbtk"], Path("/r"), Path("/d"), SAMPLES)
    assert " --gplace_max_memory 16G\n" in text
    assert "bioconda::gtdbtk>=2.9" in render_envs(CATALOGUE, ["gtdbtk"])["gtdbtk.yaml"]

    # And a user with more memory, or less, can say so.
    text = render(CATALOGUE, ["gtdbtk"], Path("/r"), Path("/d"), SAMPLES,
                  overrides=parse_overrides(["gtdbtk--gplace_max_memory=64G"]))
    assert " --gplace_max_memory 64G\n" in text and "16G" not in text


def test_merge_tsv_keeps_one_header_and_tolerates_a_missing_domain(tmp_path):
    """An all-bacterial set produces no ar53 file at all."""
    from comparem2.steps import merge_tsv

    header = "user_genome\tclassification\n"
    (tmp_path / "gtdbtk.bac120.summary.tsv").write_text(
        header + "A\td__Bacteria;p__Bacillota\nB\td__Bacteria;p__Bacillota\n")
    (tmp_path / "gtdbtk.ar53.summary.tsv").write_text(header)  # header only

    out = tmp_path / "gtdbtk.summary.tsv"
    merge_tsv(out, [str(tmp_path / "*.bac120.summary.tsv"),
                    str(tmp_path / "*.ar53.summary.tsv"),
                    str(tmp_path / "nowhere" / "*.summary.tsv")])

    lines = out.read_text().splitlines()
    assert lines[0] == header.strip()
    assert len(lines) == 3
    assert [ln.split("\t")[0] for ln in lines[1:]] == ["A", "B"]


def test_merge_tsv_combines_both_domains_and_refuses_nothing(tmp_path):
    from comparem2.steps import merge_tsv

    header = "user_genome\tclassification\n"
    (tmp_path / "x.bac120.summary.tsv").write_text(header + "A\td__Bacteria\n")
    (tmp_path / "x.ar53.summary.tsv").write_text(header + "M\td__Archaea\n")
    out = tmp_path / "merged.tsv"
    merge_tsv(out, [str(tmp_path / "*.summary.tsv")])
    # ar53 sorts before bac120, so archaea come first — order is deterministic,
    # which is what matters for a file the report reads.
    assert [ln.split("\t")[0] for ln in out.read_text().splitlines()] == [
        "user_genome", "M", "A"]

    with pytest.raises(SystemExit) as excinfo:
        merge_tsv(out, [str(tmp_path / "no-such-*.tsv")])
    assert "no input matched" in str(excinfo.value)


def test_merge_tsv_treats_the_patterns_as_one_file_in_two_places(tmp_path):
    """classify_wf writes the same summary into `--out_dir` *and*
    `--out_dir/classify`, verified on a real run 2026-09-02.

    Both are passed because the documentation does not say which one it uses,
    so unioning the matches merged four genomes into an eight-row table. The
    patterns are candidate locations for one file, not a set of files.
    """
    from comparem2.steps import merge_tsv

    header = "user_genome\tclassification\n"
    both = header + "A\td__Bacteria\nB\td__Bacteria\n"
    (tmp_path / "gtdbtk.bac120.summary.tsv").write_text(both)
    (tmp_path / "classify").mkdir()
    (tmp_path / "classify" / "gtdbtk.bac120.summary.tsv").write_text(both)

    out = tmp_path / "merged.tsv"
    merge_tsv(out, [str(tmp_path / "*.bac120.summary.tsv"),
                    str(tmp_path / "classify" / "*.bac120.summary.tsv")])
    assert [ln.split("\t")[0] for ln in out.read_text().splitlines()] == [
        "user_genome", "A", "B"]


def test_steps_runs_as_a_plain_script(tmp_path):
    """It is invoked by absolute path, not `-m`, so it must not need its own
    package importable — under pixi that means a relative `PYTHONPATH=src`
    which does not resolve from a rule's working directory."""
    import subprocess as sp
    from comparem2 import steps as steps_mod

    source = Path(steps_mod.__file__).read_text()
    assert "from ." not in source and "import comparem2" not in source

    (tmp_path / "x.bac120.summary.tsv").write_text("a\tb\n1\t2\n")
    out = tmp_path / "merged.tsv"
    # No PYTHONPATH, and a working directory with no `src` in sight: exactly
    # the conditions the real failure happened under.
    done = sp.run([sys.executable, steps_mod.__file__, "merge-tsv",
                   "--out", str(out), str(tmp_path / "*.summary.tsv")],
                  cwd=tmp_path, env={"PATH": os.environ.get("PATH", "")},
                  capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert out.read_text() == "a\tb\n1\t2\n"


def test_remove_deletes_what_exists_and_skips_the_rest(tmp_path):
    """As a script, like the rule runs it: a manifest file, a populated
    directory, and a path that is not there (every first run)."""
    import subprocess as sp
    from comparem2 import steps as steps_mod

    (tmp_path / "state.json").write_text("{}")
    (tmp_path / "aligned" / "deep").mkdir(parents=True)
    (tmp_path / "aligned" / "deep" / "g.fas").write_text(">a\nAC\n")
    (tmp_path / "keep.txt").write_text("x")
    done = sp.run([sys.executable, steps_mod.__file__, "remove",
                   str(tmp_path / "state.json"), str(tmp_path / "aligned"),
                   str(tmp_path / "never_made")],
                  capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert sorted(p.name for p in tmp_path.iterdir()) == ["keep.txt"]


def test_panaroo_clears_its_previous_alignment_state_first():
    """Panaroo 1.8.0 refuses to start while `alignment_resume_state.json` is in
    its output directory, and leaves it there after every run, so a re-run
    into an existing directory failed until 2026-10-09 (GenomeDK showcase)."""
    text = render(CATALOGUE, ["panaroo"], Path("res"), Path("db"), SAMPLES)
    rule = text.split("rule panaroo:")[1].split("\nrule ")[0]
    shell = [line.strip() for line in rule.split('"""')[1].splitlines() if line.strip()]
    step = next(i for i, line in enumerate(shell) if " remove " in line)
    run = next(i for i, line in enumerate(shell) if line.startswith("panaroo "))
    assert step < run
    for name in ("alignment_resume_state.json", "aligned_gene_sequences",
                 "aligned_protein_sequences", "unaligned_dna_sequences"):
        assert f"res/panaroo/{name}" in shell[step]


def test_gtdbtk_starts_from_an_empty_directory():
    """GTDB-Tk resumes its ANI screen from a previous run's files, so a genome
    added to a finished run was never screened and went to pplacer instead,
    which asked for 132 GB on thylakoid on 2026-10-12. Everything in `gtdbtk/`
    goes first; the batchfile and the log, which must survive, live elsewhere."""
    text = render(CATALOGUE, ["gtdbtk"], Path("/res"), Path("/db"), SAMPLES)
    rule = text.split("rule gtdbtk:")[1].split("\nrule ")[0]
    shell = [line.strip() for line in rule.split('"""')[1].splitlines() if line.strip()]
    step = next(i for i, line in enumerate(shell) if " remove " in line)
    run = next(i for i, line in enumerate(shell) if line.startswith("gtdbtk "))
    assert step < run
    assert shell[step].endswith(" remove /res/gtdbtk")
    batchfile = shell[run].split("--batchfile ")[1].split()[0]
    log = next(line for line in rule.splitlines() if line.strip().startswith("log:"))
    for kept in (batchfile, log):
        assert "/res/gtdbtk/" not in kept


def test_checkm2_may_write_into_a_directory_it_has_written_before():
    """CheckM2 refuses an output directory that is not empty, and Snakemake
    deletes only the declared report before a re-run. So adding a genome to a
    finished run failed checkm2 in every release up to 3.5.0 (thylakoid,
    2026-10-12). `--force` empties that directory, which holds nothing else."""
    text = render(CATALOGUE, ["checkm2"], Path("/res"), Path("/db"), SAMPLES)
    rule = text.split("rule checkm2:")[1].split("\nrule ")[0]
    command = next(line.split() for line in rule.splitlines()
                   if line.strip().startswith("checkm2 predict"))
    assert "--force" in command
    assert command[command.index("--output-directory") + 1] == "/res/checkm2"
    log = next(line for line in rule.splitlines() if line.strip().startswith("log:"))
    assert "/res/checkm2/" not in log


def test_merge_tsv_refuses_mismatched_headers(tmp_path):
    """Two files with different columns are not one table."""
    from comparem2.steps import merge_tsv

    (tmp_path / "a.summary.tsv").write_text("user_genome\tclassification\nA\tx\n")
    (tmp_path / "b.summary.tsv").write_text("genome\ttaxonomy\nB\ty\n")
    with pytest.raises(SystemExit) as excinfo:
        merge_tsv(tmp_path / "out.tsv", [str(tmp_path / "*.summary.tsv")])
    assert "different header" in str(excinfo.value)


def test_only_gtdbtk_and_panaroo_need_steps_around_their_commands():
    """`files`, `pre` and `post` are an exception, not a pattern to spread.

    Both `pre` steps clear state a tool resumes from on its own and refuses
    or misreads on a re-run; checkm2 has a flag for that and needs none."""
    assert [t.name for t in CATALOGUE if t.files] == ["gtdbtk"]
    assert [t.name for t in CATALOGUE if t.post] == ["gtdbtk"]
    assert [t.name for t in CATALOGUE if t.pre] == ["gtdbtk", "panaroo"]
    text = render(CATALOGUE, None, Path("/res"), Path("/db"), SAMPLES)
    assert text.count("merge-tsv") == 1


def test_gtdbtk_gets_its_database_through_the_environment():
    """GTDB-Tk has no flag for its database — without the env var, --databases
    was silently ignored for the largest database in the pipeline."""
    text = render(CATALOGUE, ["gtdbtk"], Path("/res"), Path("/db"), SAMPLES)
    assert "export GTDBTK_DATA_PATH=/db/gtdb" in text
    # and no other tool exports anything it should not
    assert text.count("export ") == 1


def test_default_database_location_is_shared_not_cwd_relative(monkeypatch):
    """The default used to be `./databases`, so running the same command from
    two directories fetched a second copy of up to 143 GB."""
    monkeypatch.delenv("COMPAREM2_DATABASES", raising=False)
    default = default_databases()
    assert default == Path.home() / ".comparem2" / "databases"
    assert default.is_absolute()


def test_comparem2_databases_env_var_moves_the_default(monkeypatch):
    """A home quota makes home the wrong place for 143 GB on a cluster, and
    `-d` cannot be set once for every run."""
    monkeypatch.setenv("COMPAREM2_DATABASES", "/evo/postdoc/cm2-databases")
    assert default_databases() == Path("/evo/postdoc/cm2-databases")
    monkeypatch.setenv("COMPAREM2_DATABASES", "~/scratch/db")
    assert default_databases() == Path.home() / "scratch" / "db"


def _databases_main_used(monkeypatch, tmp_path, argv: list[str]) -> Path:
    """Run `main` far enough to see which database root it settled on.

    `--report-only` skips Snakemake entirely, so stubbing the two calls that
    receive the path is enough — and it catches the mismatch that was here
    before, where `render_report` got the unresolved `args.databases` while
    everything else got the resolved one.
    """
    seen: dict[str, Path] = {}

    def fake_prepare(registry, selected, workdir, databases, *a, **k):
        seen["prepare"] = databases
        return tmp_path / "Snakefile"

    def fake_report(registry, selected, workdir, databases, *a, **k):
        seen["report"] = databases
        return tmp_path / "report.html"

    monkeypatch.setattr(cli_mod, "prepare", fake_prepare)
    monkeypatch.setattr(cli_mod, "render_report", fake_report)
    monkeypatch.setattr(cli_mod, "any_outputs_exist", lambda *a: True)
    # These cases are about the cwd, so pin the other end of the resolution.
    monkeypatch.delenv("INIT_CWD", raising=False)
    (tmp_path / "a.fna").write_text(">c\nACGT\n")
    assert cli_mod.main([str(tmp_path / "a.fna"), "-o", str(tmp_path / "out"),
                         "--until", "seqkit", "--report-only", *argv]) == 0
    assert seen["prepare"] == seen["report"], "the two paths must agree"
    return seen["report"]


def test_explicit_flag_beats_the_env_var(monkeypatch, tmp_path):
    """Precedence is -d, then $COMPAREM2_DATABASES, then home."""
    monkeypatch.setenv("COMPAREM2_DATABASES", str(tmp_path / "from-env"))
    chosen = tmp_path / "from-flag"
    assert _databases_main_used(monkeypatch, tmp_path,
                                ["-d", str(chosen)]) == chosen


def test_env_var_is_used_when_the_flag_is_absent(monkeypatch, tmp_path):
    monkeypatch.setenv("COMPAREM2_DATABASES", str(tmp_path / "from-env"))
    assert _databases_main_used(monkeypatch, tmp_path, []) == tmp_path / "from-env"


def test_relative_database_path_is_resolved_absolute(monkeypatch, tmp_path):
    """Snakemake is handed `--directory <output>`, so a relative database path
    would resolve against the wrong directory once the run starts."""
    monkeypatch.chdir(tmp_path)
    used = _databases_main_used(monkeypatch, tmp_path, ["-d", "rel-db"])
    assert used.is_absolute()
    assert used == (tmp_path / "rel-db").resolve()


def test_init_cwd_is_where_relative_paths_resolve(monkeypatch, tmp_path):
    """`pixi run` executes a task from the manifest root, so
    `pixi run comparem2 *.fna` in a subdirectory handed the CLI four names that
    existed and none that resolved — every one reported missing. Pixi sets
    $INIT_CWD to the directory the task was launched from."""
    typed_in = tmp_path / "E._faecium"
    typed_in.mkdir()
    monkeypatch.chdir(tmp_path)  # stand-in for the manifest root
    monkeypatch.setenv("INIT_CWD", str(typed_in))
    assert cli_mod.invocation_dir() == typed_in
    assert cli_mod.resolve(Path("116_2.fna"), cli_mod.invocation_dir()) \
        == (typed_in / "116_2.fna").resolve()


def test_invocation_dir_falls_back_to_the_cwd(monkeypatch, tmp_path):
    """Unset outside pixi, and a stale value pointing at a deleted directory
    must not win over a cwd that is right."""
    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("INIT_CWD", raising=False)
    assert cli_mod.invocation_dir() == Path.cwd()
    monkeypatch.setenv("INIT_CWD", str(tmp_path / "gone"))
    assert cli_mod.invocation_dir() == Path.cwd()


def test_absolute_paths_ignore_init_cwd(monkeypatch, tmp_path):
    """Resolution must be a no-op for anything already absolute."""
    monkeypatch.setenv("INIT_CWD", str(tmp_path / "elsewhere"))
    assert cli_mod.resolve(Path("/data/g.fna"), tmp_path) == Path("/data/g.fna")


def test_inputs_and_output_resolve_against_init_cwd(monkeypatch, tmp_path):
    """The whole point, end to end: the run finds the genome and writes the
    results next to it, not next to the pixi manifest."""
    typed_in = tmp_path / "E._faecium"
    typed_in.mkdir()
    (typed_in / "116_2.fna").write_text(">c\nACGT\n")
    manifest_root = tmp_path / "comparem2"
    manifest_root.mkdir()
    monkeypatch.chdir(manifest_root)
    monkeypatch.setenv("INIT_CWD", str(typed_in))

    seen: dict[str, Path] = {}
    monkeypatch.setattr(cli_mod, "prepare", lambda r, s, w, d, *a, **k: seen.setdefault("workdir", w))
    monkeypatch.setattr(cli_mod, "render_report",
                        lambda r, s, w, d, *a, **k: w / "report.html")
    monkeypatch.setattr(cli_mod, "any_outputs_exist", lambda *a: True)

    assert cli_mod.main(["116_2.fna", "--until", "seqkit", "--report-only"]) == 0
    assert seen["workdir"] == (typed_in / "results_comparem2").resolve()
    link = seen["workdir"] / "samples" / "116_2" / "116_2.fna"
    assert link.resolve() == (typed_in / "116_2.fna").resolve()
    assert not (manifest_root / "results_comparem2").exists()



def test_report_only_over_nothing_says_so(monkeypatch, tmp_path, capsys):
    """It wrote an empty report, handed it to `--on-report`, and announced
    "to download: ... (62.5 GB)" for a command that downloads nothing."""
    monkeypatch.delenv("INIT_CWD", raising=False)
    monkeypatch.delenv("COMPAREM2_ON_REPORT", raising=False)
    monkeypatch.setattr(cli_mod, "prepare", lambda *a, **k: tmp_path / "Snakefile")
    rendered: list[Path] = []
    monkeypatch.setattr(cli_mod, "render_report",
                        lambda *a, **k: rendered.append(tmp_path / "r.html") or rendered[-1])
    monkeypatch.setattr(cli_mod, "run_hook", lambda *a, **k: pytest.fail("no hook"))
    (tmp_path / "a.fna").write_text(">c\nACGT\n")
    out = tmp_path / "out"
    argv = [str(tmp_path / "a.fna"), "-o", str(out), "-d", str(tmp_path / "db"),
            "--report-only", "--on-report", "true"]

    with pytest.raises(SystemExit, match="nothing to report"):
        cli_mod.main(argv)
    assert rendered == []
    assert "to download" not in capsys.readouterr().err

    # With one tool's results present it renders, still without the download
    # line: --report-only fetches nothing, whatever is missing.
    seqkit = out / "samples" / "a" / "seqkit"
    seqkit.mkdir(parents=True)
    (seqkit / "contigs.tsv").write_text("c1\t4\t50.0\n")
    monkeypatch.setattr(cli_mod, "run_hook", lambda *a, **k: (0, ""))
    assert cli_mod.main(argv) == 0
    assert len(rendered) == 1
    assert "to download" not in capsys.readouterr().err


def test_every_flag_says_what_it_does(capsys):
    """`--dry-run` had no help line at all, and `-d` did not say that it is
    held to the same characters as `--output`."""
    with pytest.raises(SystemExit):
        cli_mod.main(["--help"])
    text = " ".join(capsys.readouterr().out.split())
    flags = re.findall(r"(--[a-z-]+)(?: [A-Z_|]+)? (?=--|$)", text)
    assert flags == [], f"no help text: {flags}"
    databases = text.split("--databases DATABASES")[1].split(" -t ")[0]
    assert "letters, digits and _ . / - only" in databases


def _deploys_nothing(monkeypatch, tmp_path) -> list[list[str]]:
    """`main()` as far as handing a command to Snakemake, recording it."""
    monkeypatch.delenv("INIT_CWD", raising=False)
    monkeypatch.setattr(cli_mod, "missing_conda", lambda: None)
    monkeypatch.setattr(cli_mod, "prepare", lambda *a, **k: tmp_path / "Snakefile")
    ran: list[list[str]] = []
    monkeypatch.setattr(cli_mod, "run_snakemake", lambda cmd: ran.append(cmd) or 0,
                        raising=False)
    monkeypatch.setattr(cli_mod.subprocess, "run",
                        lambda cmd, *a, **k: ran.append(cmd) or
                        subprocess.CompletedProcess(cmd, 0))
    monkeypatch.setattr(cli_mod, "render_report", lambda *a, **k: tmp_path / "r.html",
                        raising=False)
    (tmp_path / "a.fna").write_text(">c\nACGT\n")
    return ran


def test_no_tool_is_deployed_on_windows(monkeypatch, tmp_path):
    """Five tools have no Windows build at all. A dry run and a report only
    read, so they go ahead."""
    monkeypatch.setattr(cli_mod, "host_platform", lambda: "Windows")
    ran = _deploys_nothing(monkeypatch, tmp_path)
    out = tmp_path / "out"

    for argv in (["--demo", "-o", str(out)], ["--setup"],
                 [str(tmp_path / "a.fna"), "-o", str(out)]):
        with pytest.raises(SystemExit, match="does not run on Windows yet"):
            cli_mod.main(argv)
    assert ran == [] and not out.exists()

    cli_mod.main([str(tmp_path / "a.fna"), "-o", str(out), "--dry-run"])
    assert len(ran) == 1


@pytest.mark.parametrize("platform, machine, name", [
    ("darwin", "arm64", "macOS"), ("linux", "aarch64", "Linux on arm"),
    ("linux", "x86_64", "Linux"), ("win32", "AMD64", "Windows")])
def test_host_platform_names_the_machine(monkeypatch, platform, machine, name):
    monkeypatch.undo()
    monkeypatch.setattr(cli_mod.sys, "platform", platform)
    monkeypatch.setattr(cli_mod.platform, "machine", lambda: machine)
    assert cli_mod.host_platform() == name
    assert (cli_mod.unsupported_platform() is None) == (name != "Windows")


def test_macos_runs_and_says_what_will_fail(monkeypatch, tmp_path, capsys):
    """The refusal blocked every tool for one that fails, so `--until seqkit`
    was refused on macOS while the same run had passed there (2026-12-18).
    Now the run goes ahead, and the warning names checkm2 and what reads it."""
    monkeypatch.setattr(cli_mod, "host_platform", lambda: "macOS")
    ran = _deploys_nothing(monkeypatch, tmp_path)
    fna = str(tmp_path / "a.fna")

    cli_mod.main([fna, "-o", str(tmp_path / "full")])
    err = capsys.readouterr().err
    assert len(ran) == 1
    assert "not supported on macOS yet" in err
    assert "checkm2 (its workers die" in err and "the mimag view" in err
    assert "--keep-going" in err

    cli_mod.main([fna, "-o", str(tmp_path / "seqkit"), "--until", "seqkit"])
    err = capsys.readouterr().err
    assert len(ran) == 2
    assert "not supported on macOS yet" in err and "checkm2" not in err


def test_arm_warning_follows_needs_and_keep_going(monkeypatch):
    """bakta's failure takes everything that reads its annotation with it,
    and the warning works that out from `needs` rather than listing it."""
    monkeypatch.setattr(cli_mod, "host_platform", lambda: "Linux on arm")
    warning = cli_mod.platform_warning(None, keep_going=False)
    readers = [t.name for t in CATALOGUE if "bakta" in
               {d.name for d in CATALOGUE.closure([t.name])} and t.name != "bakta"]
    assert readers and all(name in warning for name in readers)
    assert "the mimag view" in warning and "--keep-going" in warning
    assert "--keep-going" not in cli_mod.platform_warning(None, keep_going=True)
    assert "bakta" not in cli_mod.platform_warning(["skani"], keep_going=False)

    monkeypatch.setattr(cli_mod, "host_platform", lambda: "Linux")
    assert cli_mod.platform_warning(None, keep_going=False) is None


def test_known_broken_names_catalogue_tools():
    from comparem2.catalogue import KNOWN_BROKEN
    for platform, broken in KNOWN_BROKEN.items():
        assert platform in ("macOS", "Linux on arm"), platform
        assert broken and all(name in CATALOGUE for name in broken), broken


def test_missing_input_names_the_directory_it_looked_in(monkeypatch, tmp_path):
    """"no such file: 116_2.fna" is least helpful exactly when the file is
    sitting in the directory the user is looking at."""
    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("INIT_CWD", raising=False)
    with pytest.raises(SystemExit) as excinfo:
        cli_mod.main(["116_2.fna"])
    assert str(tmp_path.resolve() / "116_2.fna") in str(excinfo.value)


# --- conda deployment (the bioconda path) --------------------------

def test_conda_prefix_default_is_shared_not_per_run(monkeypatch):
    """Thirteen solved environments outlive a run, exactly as databases do.

    Moving this directory is not free either: Snakemake includes its realpath
    in the environment hash, so a per-run prefix would re-solve everything and
    re-fetch AMRFinder's database, which lives inside its environment.
    """
    monkeypatch.delenv("COMPAREM2_CONDA_PREFIX", raising=False)
    default = cli_mod.default_conda_prefix()
    assert default == Path.home() / ".comparem2" / "envs"
    assert default.is_absolute()
    monkeypatch.setenv("COMPAREM2_CONDA_PREFIX", "~/scratch/envs")
    assert cli_mod.default_conda_prefix() == Path.home() / "scratch" / "envs"


def test_deployment_flags_go_to_snakemake_unconditionally(monkeypatch, tmp_path):
    """What makes CompareM2 able to run anything at all.

    No flag turns this on. It used to need `--use-conda`, which meant every
    conda-installed user hit `not on PATH: seqkit ...` on their first run and
    then had to remember an incantation forever.
    """
    monkeypatch.delenv("INIT_CWD", raising=False)
    monkeypatch.delenv("COMPAREM2_CONDA_PREFIX", raising=False)
    monkeypatch.setattr(cli_mod, "missing_conda", lambda: None)
    (tmp_path / "a.fna").write_text(">c\nACGT\n")

    seen: dict[str, object] = {}

    def fake_run(cmd, *a, **k):
        seen["cmd"] = cmd
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(cli_mod, "prepare", lambda *a, **k: tmp_path / "Snakefile")
    monkeypatch.setattr(cli_mod, "render_report", lambda *a, **k: tmp_path / "r.html")
    monkeypatch.setattr(cli_mod.subprocess, "run", fake_run)
    monkeypatch.setattr(cli_mod, "run_snakemake", lambda cmd: fake_run(cmd).returncode)

    prefix = tmp_path / "envs"
    assert cli_mod.main([str(tmp_path / "a.fna"), "-o", str(tmp_path / "out"),
                         "--until", "seqkit",
                         "--conda-prefix", str(prefix)]) == 0

    cmd = seen["cmd"]
    assert "--software-deployment-method" in cmd
    assert cmd[cmd.index("--software-deployment-method") + 1] == "conda"
    assert cmd[cmd.index("--conda-prefix") + 1] == str(prefix)


def test_downloads_are_localrules():
    """Under a cluster profile Snakemake submits every rule by default, and a
    compute node is the one machine that may have no outbound network — on
    GenomeDK a fetch from a node dies with `CondaHTTPError: HTTP 000
    CONNECTION FAILED`, which would take the 60.8 GB GTDB rule with it."""
    text = render(CATALOGUE, None, Path("/res"), Path("/db"), SAMPLES)
    line = next(ln for ln in text.splitlines() if ln.startswith("localrules:"))
    named = {n.strip() for n in line.removeprefix("localrules:").split(",")}
    assert named == {"download_checkm2", "download_gtdb",
                     "download_bakta_light", "download_amrfinder"}
    # Every name has to be a rule that exists, or Snakemake refuses the file.
    for name in named:
        assert f"rule {name}:" in text


def test_no_localrules_line_without_databases():
    """A bare `localrules:` is a syntax error, so the subset that needs no
    database must not emit the directive at all."""
    text = render(CATALOGUE, ["seqkit", "skani"], Path("/res"), Path("/db"), SAMPLES)
    assert "localrules" not in text


def _snakemake_cmd(monkeypatch, tmp_path, extra: list[str],
                   profile_env: str | None = None) -> list[str]:
    """Run the CLI with subprocess stubbed, and give back the command it built.

    `$SNAKEMAKE_PROFILE` is set or cleared here rather than left alone,
    because the CLI now reads it: a developer with it exported would otherwise
    get different answers from these tests than CI does.
    """
    monkeypatch.delenv("INIT_CWD", raising=False)
    monkeypatch.delenv("COMPAREM2_CONDA_PREFIX", raising=False)
    if profile_env is None:
        monkeypatch.delenv("SNAKEMAKE_PROFILE", raising=False)
    else:
        monkeypatch.setenv("SNAKEMAKE_PROFILE", profile_env)
    monkeypatch.setattr(cli_mod, "missing_conda", lambda: None)
    (tmp_path / "a.fna").write_text(">c\nACGT\n")

    seen: dict[str, list[str]] = {}

    def fake_run(cmd, *a, **k):
        seen["cmd"] = cmd
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(cli_mod, "prepare", lambda *a, **k: tmp_path / "Snakefile")
    monkeypatch.setattr(cli_mod, "render_report", lambda *a, **k: tmp_path / "r.html")
    monkeypatch.setattr(cli_mod.subprocess, "run", fake_run)
    monkeypatch.setattr(cli_mod, "run_snakemake", lambda cmd: fake_run(cmd).returncode)

    assert cli_mod.main([str(tmp_path / "a.fna"), "-o", str(tmp_path / "out"),
                         "--until", "seqkit", *extra]) == 0
    return seen["cmd"]


def test_profile_is_handed_to_snakemake(monkeypatch, tmp_path):
    """Cluster submission is Snakemake's, so `--profile` is a passthrough.

    v2 spelled this `$COMPAREM2_PROFILE` and the launcher put it on the
    Snakemake command line; the only thing that changed is that it is a flag.
    """
    prof = tmp_path / "slurm"
    prof.mkdir()
    (prof / "config.yaml").write_text("executor: slurm\n")

    cmd = _snakemake_cmd(monkeypatch, tmp_path, ["--profile", str(prof)])
    assert cmd[cmd.index("--profile") + 1] == str(prof)


def test_profile_directory_is_made_absolute(monkeypatch, tmp_path):
    """A relative profile path is resolved against where the user typed it, for
    `invocation_dir()`'s reason: under `pixi run` the cwd is the manifest root,
    so `--profile ./slurm` would otherwise be looked up in the wrong place."""
    prof = tmp_path / "slurm"
    prof.mkdir()
    (prof / "config.yaml").write_text("executor: slurm\n")
    monkeypatch.setenv("INIT_CWD", str(tmp_path))

    assert cli_mod.resolve_profile(Path("slurm"), tmp_path) == str(prof)


def test_a_bare_profile_name_is_passed_through_untouched(tmp_path):
    """Snakemake also takes a *name* it looks up under ~/.config/snakemake.
    Resolving that to a non-existent absolute path would defeat the lookup and
    replace Snakemake's error — which names every directory it searched — with
    a worse one."""
    assert cli_mod.resolve_profile(Path("slurm-genomedk"), tmp_path) \
        == "slurm-genomedk"


def test_profile_suppresses_the_default_cores(monkeypatch, tmp_path):
    """Snakemake reads a profile as argparse *defaults*, so anything explicit
    on the command line beats it — and a profile that sets `cores:` should not
    be overruled by a number nobody typed.

    Not a throttling fix: measured on GenomeDK 2026-09-07, three jobs against
    `jobs: 20` all started at 2.2 s under `--cores 1`, so `--cores` governs
    local scheduling rather than how many jobs reach the queue."""
    prof = tmp_path / "slurm"
    prof.mkdir()
    (prof / "config.yaml").write_text("executor: slurm\njobs: 200\n")

    cmd = _snakemake_cmd(monkeypatch, tmp_path, ["--profile", str(prof)])
    assert "--cores" not in cmd


def test_explicit_cores_survives_a_profile(monkeypatch, tmp_path):
    """Suppressing the *default* must not suppress a number the user typed."""
    prof = tmp_path / "slurm"
    prof.mkdir()
    (prof / "config.yaml").write_text("executor: slurm\n")

    cmd = _snakemake_cmd(monkeypatch, tmp_path,
                         ["--profile", str(prof), "-t", "16"])
    assert cmd[cmd.index("--cores") + 1] == "16"


def test_cores_defaults_without_a_profile(monkeypatch, tmp_path):
    """The laptop case is unchanged: no profile, no `-t`, still four cores."""
    cmd = _snakemake_cmd(monkeypatch, tmp_path, [])
    assert cmd[cmd.index("--cores") + 1] == str(cli_mod.DEFAULT_CORES)


def test_snakemake_profile_variable_is_picked_up(monkeypatch, tmp_path):
    """`$SNAKEMAKE_PROFILE` is Snakemake's own variable, and honouring it here
    is what makes it mean one thing on both execution paths.

    Its `--profile` is declared `env_var="SNAKEMAKE_PROFILE"` on a parser that
    subclasses configargparse (read in 9.16.3, the pinned version), so the
    subprocess path already submitted under it — while `run_settings()` said
    `execution: local` and a `--cores 4` nobody typed went out over the
    profile's own, and the TUI's API branch ignored the variable entirely.
    """
    prof = tmp_path / ".config" / "snakemake" / "slurm"
    prof.mkdir(parents=True)
    (prof / "config.yaml").write_text("executor: slurm\ncores: 32\n")

    cmd = _snakemake_cmd(monkeypatch, tmp_path, [], profile_env=str(prof))
    assert cmd[cmd.index("--profile") + 1] == str(prof)
    assert "--cores" not in cmd, "the variable is a profile, so it keeps cores:"


def test_the_profile_flag_beats_the_variable(monkeypatch, tmp_path):
    """One run's choice overrides a variable exported months ago."""
    for name in ("exported", "typed"):
        (tmp_path / name).mkdir()
        (tmp_path / name / "config.yaml").write_text("executor: slurm\n")

    cmd = _snakemake_cmd(monkeypatch, tmp_path,
                         ["--profile", str(tmp_path / "typed")],
                         profile_env=str(tmp_path / "exported"))
    assert cmd[cmd.index("--profile") + 1] == str(tmp_path / "typed")


def test_profile_none_escapes_the_variable(monkeypatch, tmp_path):
    """`none` is Snakemake's spelling of "no profile", and it is the way out of
    an exported variable for one run.

    Two things have to happen: this run is local, so the default `--cores`
    comes back, and Snakemake has to be *told* `none` — omitting the flag would
    leave it free to read the variable itself and submit anyway.
    """
    prof = tmp_path / "slurm"
    prof.mkdir()
    (prof / "config.yaml").write_text("executor: slurm\n")

    cmd = _snakemake_cmd(monkeypatch, tmp_path, ["--profile", "none"],
                         profile_env=str(prof))
    assert cmd[cmd.index("--profile") + 1] == "none"
    assert cmd[cmd.index("--cores") + 1] == str(cli_mod.DEFAULT_CORES)


def test_a_local_run_says_none_rather_than_nothing(monkeypatch, tmp_path):
    """Every Snakemake launched from here names its profile.

    Snakemake reads `$SNAKEMAKE_PROFILE` in its own parser, so a command that
    simply omits `--profile` is not a local run — it is whatever the
    environment says, which is the divergence this whole change is about.
    """
    cmd = _snakemake_cmd(monkeypatch, tmp_path, [])
    assert cmd[cmd.index("--profile") + 1] == "none"
    assert cmd[cmd.index("--cores") + 1] == str(cli_mod.DEFAULT_CORES)


def test_the_cli_says_when_a_variable_sent_the_run_to_a_queue(
        monkeypatch, tmp_path, capsys):
    """The CLI has no header, so this line is the only place a queue run is
    distinguishable from a local one — and the variable that caused it may have
    been exported months ago in a shell profile."""
    prof = tmp_path / "slurm"
    prof.mkdir()
    (prof / "config.yaml").write_text("executor: slurm\n")

    _snakemake_cmd(monkeypatch, tmp_path, [], profile_env=str(prof))
    assert f"execution: {prof} ($SNAKEMAKE_PROFILE)" in capsys.readouterr().err

    # And the overridden case, which otherwise reads as a plain local run.
    _snakemake_cmd(monkeypatch, tmp_path, ["--profile", "none"],
                   profile_env=str(prof))
    assert "execution: local (--profile none, overriding $SNAKEMAKE_PROFILE)" \
        in capsys.readouterr().err

    # Nothing exported, nothing said: "local, default" is not news.
    _snakemake_cmd(monkeypatch, tmp_path, [])
    assert "execution:" not in capsys.readouterr().err


def test_setup_and_unlock_pin_the_profile_too(monkeypatch, tmp_path):
    """Both are frontend bookkeeping — an environment build and a lock file —
    and neither should change because a variable is exported.

    Nothing would have been submitted either way: `--conda-create-envs-only`
    and `--unlock` both sit in the elif chain ahead of `execute_workflow()`
    (read in 9.16.3). What a profile would have changed is the defaults they
    run under.
    """
    monkeypatch.delenv("INIT_CWD", raising=False)
    monkeypatch.setenv("SNAKEMAKE_PROFILE", "slurm")
    monkeypatch.setattr(cli_mod, "missing_conda", lambda: None)

    seen: list[list[str]] = []
    monkeypatch.setattr(cli_mod.subprocess, "run",
                        lambda cmd, *a, **k: (seen.append(cmd),
                                              subprocess.CompletedProcess(
                                                  cmd, 0, "", ""))[1])

    assert cli_mod.main(["--setup", "--conda-prefix", str(tmp_path / "envs")]) == 0
    _locked(tmp_path / "out")
    assert cli_mod.unlock(tmp_path / "out") is None

    for cmd in seen:
        assert cmd[cmd.index("--profile") + 1] == "none"


def test_profile_argv_carries_the_run_settings(tmp_path):
    """The TUI's profile branch goes through Snakemake's own CLI parser, so
    what it builds is an argv rather than settings objects. Asserted here
    because it cannot be exercised on a machine without the tools."""
    from comparem2.runner import _profile_argv

    argv = _profile_argv(tmp_path / "Snakefile", "slurm", None,
                         tmp_path / "out", False, True, True,
                         tmp_path / "envs")
    assert argv[argv.index("--profile") + 1] == "slurm"
    assert argv[argv.index("--directory") + 1] == str(tmp_path / "out")
    assert argv[argv.index("--conda-prefix") + 1] == str(tmp_path / "envs")
    assert argv[argv.index("--software-deployment-method") + 1] == "conda"
    # Under a TUI, Snakemake printing to stderr corrupts the display.
    assert argv[argv.index("--quiet") + 1] == "all"
    assert "--keep-going" in argv
    assert "--rerun-incomplete" in argv
    assert "--cores" not in argv
    assert "--dry-run" not in argv


def test_profile_argv_deploys_whether_or_not_a_prefix_is_set(tmp_path):
    """Deploying and where to deploy are two settings, as in the API branch.

    Until 2026-09-24 the caller passed `conda_prefix if deploy else None`, so a
    missing prefix read as "do not deploy" and the profile branch dropped
    `--software-deployment-method` where the API branch kept it.
    """
    from comparem2.runner import _profile_argv

    def argv(prefix, deploy):
        return _profile_argv(tmp_path / "Snakefile", "slurm", None, tmp_path,
                             False, False, True, prefix, deploy)

    bare = argv(None, True)
    assert bare[bare.index("--software-deployment-method") + 1] == "conda"
    assert "--conda-prefix" not in bare
    assert "--software-deployment-method" not in argv(tmp_path / "envs", False)


@pytest.mark.parametrize("config, expected", [
    ("executor: local\n", 1),                # silent profile: one retry
    ("executor: local\nretries: 3\n", 3),    # the profile's own setting stands
])
def test_a_queued_run_retries_once_unless_its_profile_says(tmp_path, config, expected):
    """Through Snakemake's own parser, which is what reads the profile, so this
    checks the order that matters: profile first, our default after."""
    pytest.importorskip("snakemake")
    from snakemake.cli import parse_args
    from comparem2.runner import _profile_argv, queue_retries

    profile = tmp_path / "profile"
    profile.mkdir()
    (profile / "config.yaml").write_text(config)
    (tmp_path / "Snakefile").write_text("")
    _, parsed = parse_args(_profile_argv(tmp_path / "Snakefile", str(profile), None,
                                         tmp_path, False, False, True, None))
    queue_retries(parsed)
    assert parsed.retries == expected


@pytest.mark.parametrize("config, expected", [
    ("executor: local\n", ["--retries", "1"]),
    ("executor: local\nretries: 2\n", []),   # the profile's own, left to it
])
def test_the_plain_cli_retries_a_queued_job_too(monkeypatch, tmp_path, config, expected):
    """The CLI hands Snakemake a command line, not a parsed namespace, so
    `queue_retries()` never reached it: on GenomeDK on 2026-10-12 a failing
    SLURM job under a plain `comparem2 --profile slurm` was not restarted,
    while `--help` said it would be."""
    pytest.importorskip("snakemake")
    profile = tmp_path / "profile"
    profile.mkdir()
    (profile / "config.yaml").write_text(config)

    cmd = _snakemake_cmd(monkeypatch, tmp_path, ["--profile", str(profile)])
    tail = cmd[cmd.index("--retries"):cmd.index("--retries") + 2] \
        if "--retries" in cmd else []
    assert tail == expected


def test_a_local_run_is_not_retried(monkeypatch, tmp_path):
    cmd = _snakemake_cmd(monkeypatch, tmp_path, ["--profile", "none"])
    assert "--retries" not in cmd


@pytest.mark.parametrize("name", ["out", "out dir"])
def test_a_generated_snakefile_builds_its_whole_dag(tmp_path, name):
    """The instrument for the failure this codebase is most exposed to: a
    Snakefile that parses and builds the wrong DAG, or none. Every other test
    reads the rendered text; this one hands it to Snakemake.

    `prepare()`, not `render()`: the GTDB-Tk batchfile it writes is a declared
    input, so the DAG does not close without it. No tools and no databases are
    needed, and it takes about a second.

    With a space in the output directory and the database root, too. The CLI
    refuses such a path, because three tools cannot take one, but the Snakefile
    still quotes every path it writes except the log's: its two lines are
    frozen at 3.4.0's text (see `LOG_LINES`), unquoted `{log}` and all. So
    every other shell word naming one of these paths must name all of it.
    """
    pytest.importorskip("snakemake")
    from collections import Counter
    import shlex
    from comparem2.snakefile import prepare

    samples = ("A", "B")
    workdir, databases = tmp_path / name, tmp_path / name.replace("out", "db")
    for s in samples:
        (workdir / "samples" / s).mkdir(parents=True)
        (workdir / "samples" / s / f"{s}.fna").write_text(">c\nACGT\n")
    snakefile = prepare(CATALOGUE, None, workdir, databases, samples)

    run = subprocess.run(
        [sys.executable, "-m", "snakemake", "-s", str(snakefile), "-d", str(workdir),
         "--dry-run", "--cores", "1", "--printshellcmds"],
        capture_output=True, text=True)
    out = run.stdout + run.stderr
    assert run.returncode == 0, out[-2000:]

    jobs = Counter(re.findall(r"^(?:local)?rule (\w+):", out, re.M))
    expected = Counter({t.name.replace("-", "_"): len(samples) if t.scope is Scope.GENOME else 1
                        for t in CATALOGUE.closure(None)})
    expected.update({db.rule: 1 for db in CATALOGUE.databases(None)})
    expected["all"] = 1
    assert jobs == expected

    shell = [line.strip() for line in out.splitlines()
             if line.startswith("        ") and str(tmp_path) in line]
    redirects = [line for line in shell if line.startswith("exec >")]
    assert len(redirects) == sum(expected.values()) - 1        # all but `all`
    shell = [line for line in shell
             if not line.startswith(("exec >", "mkdir -p $(dirname"))]
    for line in shell:
        for word in shlex.split(line):
            if word.startswith(str(tmp_path)):
                assert word.startswith((str(workdir), str(databases))), line


def test_every_rule_opens_with_the_two_lines_3_4_0_wrote():
    """Spelled out here rather than imported, so that editing `LOG_LINES` fails.

    Snakemake re-runs a job whose shell text changed. 3.5.0 rewrote these two
    lines in all eighteen rules, which would have re-run every completed job in
    a 3.4.0 output directory, and fetched GTDB again where that directory had
    downloaded it. If they must change one day, that is a release note saying
    so, not a tidy-up."""
    text = render(CATALOGUE, None, Path("/r"), Path("/d"), SAMPLES)
    rules = text.count("\nrule ") + text.startswith("rule ") - 1   # not `all`
    opening = '    shell:\n        """\n        mkdir -p $(dirname {log})\n        exec > {log} 2>&1\n'
    assert text.count(opening) == rules == 18


def _shell_blocks(text):
    return re.findall(r'    shell:\n        """\n(.*?)        """', text, re.S)


def test_no_rule_names_where_comparem2_is_installed():
    """Snakemake re-runs a job whose shell text changed, and CarveMe, GTDB-Tk,
    Panaroo and biosynthesis ran our own scripts by absolute path. So the same
    version installed into a new environment re-ran all four, and what reads
    them, in every existing output directory (release check, 2026-12-18)."""
    from comparem2.snakefile import install_paths

    blocks = _shell_blocks(render(CATALOGUE, None, Path("/r"), Path("/d"), SAMPLES))
    assert len(blocks) == 18
    for path in install_paths().values():
        assert not any(path in block for block in blocks), path
    # Four rules run our code: gtdbtk and panaroo around the tool, carveme and
    # biosynthesis as the tool.
    assert sum("{COMPAREM2_DIR:q}/" in block for block in blocks) == 4


def _snakemake(snakefile, workdir, *args):
    run = subprocess.run(
        [sys.executable, "-m", "snakemake", "-s", str(snakefile), "-d", str(workdir),
         "--cores", "1", *args], capture_output=True, text=True)
    return run.returncode, run.stdout + run.stderr


def test_a_moved_install_re_runs_nothing(monkeypatch, tmp_path):
    """The same run, finished, then asked for again by a CompareM2 that lives
    somewhere else, run by a Python that does too. Real Snakemake both times,
    and both homes have a space in them, which is what `:q` is for."""
    pytest.importorskip("snakemake")
    import shutil
    from comparem2 import snakefile as snakefile_mod
    from comparem2 import steps

    tool = Tool(
        name="probe", summary="A probe.", scope=Scope.SET, conda=("x>=1",), environment="basic",
        pre=lambda c: [[sys.executable, steps.__file__, "remove", str(c.out("probe", "old"))]],
        command=lambda c: ["touch", str(c.out("probe", "new"))],
        outputs=lambda c: [c.out("probe", "new")])
    workdir = tmp_path / "out"
    (workdir / "samples" / "A").mkdir(parents=True)
    (workdir / "samples" / "A" / "A.fna").write_text(">c\nACGT\n")
    (workdir / "probe").mkdir()
    (workdir / "probe" / "old").touch()

    python, package = sys.executable, Path(steps.__file__).parent

    def installed_at(home):
        home.mkdir()
        shutil.copy(package / "steps.py", home / "steps.py")
        (home / "python").symlink_to(python)
        monkeypatch.setattr(steps, "__file__", str(home / "steps.py"))
        monkeypatch.setattr(snakefile_mod, "__file__", str(home / "snakefile.py"))
        with monkeypatch.context() as m:
            m.setattr(sys, "executable", str(home / "python"))
            made = snakefile_mod.prepare(Registry([tool]), None, workdir,
                                         tmp_path / "db", ("A",))
        assert str(home) in made.read_text()
        return made

    code, out = _snakemake(installed_at(tmp_path / "first home"), workdir)
    assert code == 0, out[-2000:]
    assert (workdir / "probe" / "new").exists()
    assert not (workdir / "probe" / "old").exists(), "our own step did not run"

    code, out = _snakemake(installed_at(tmp_path / "second home"), workdir)
    assert code == 0 and "Nothing to be done" in out, out[-2000:]


def test_a_failed_download_is_tried_again(tmp_path):
    """`bakta_db` fetched 1.34 GB and then failed on its last step, a refresh
    from NCBI, and nothing tried again: Bakta and all that reads it were lost
    to one bad moment (release check, 2026-12-18). Real Snakemake, over a fetch
    that fails the first time it is called."""
    pytest.importorskip("snakemake")
    from comparem2.snakefile import DOWNLOAD_RETRIES, prepare
    from comparem2.tools import Database

    calls = tmp_path / "calls"

    def fetch(fails):
        script = (f"import pathlib, sys; c = pathlib.Path({str(calls)!r}); "
                  "n = len(c.read_text()) if c.exists() else 0; "
                  f"c.write_text('x' * (n + 1)); sys.exit(n < {fails})")
        return lambda db: [["mkdir", "-p", str(db / "probe")],
                           [sys.executable, "-c", script],
                           ["touch", str(db / "probe" / ".fetched")]]

    def attempt(name, fails):
        calls.unlink(missing_ok=True)
        workdir = tmp_path / name
        (workdir / "samples" / "A").mkdir(parents=True)
        (workdir / "samples" / "A" / "A.fna").write_text(">c\nACGT\n")
        tool = Tool(
            name="probe", summary="A probe.", scope=Scope.SET, conda=("x>=1",), environment="basic",
            database=Database(name="probe", url="x", fetch=fetch(fails),
                              conda=("x>=1",), environment="basic"),
            command=lambda c: ["touch", str(c.out("probe", "new"))],
            outputs=lambda c: [c.out("probe", "new")])
        made = prepare(Registry([tool]), None, workdir, workdir / "db", ("A",))
        code, out = _snakemake(made, workdir)
        return code, out, (workdir / "probe" / "new").exists(), len(calls.read_text())

    code, out, ran, tries = attempt("hiccup", 1)
    assert (code, ran, tries) == (0, True, 2), out[-2000:]
    # And it does give up, rather than fetch 60.8 GB for ever.
    code, out, ran, tries = attempt("down", 99)
    assert code != 0 and not ran and tries == DOWNLOAD_RETRIES + 1, out[-2000:]

    # Downloads only: a tool that fails locally has failed on its input.
    for rule in render(CATALOGUE, None, Path("/r"), Path("/d"), SAMPLES).split("\nrule ")[1:]:
        assert ("    retries: " in rule) == rule.startswith("download_"), rule


@pytest.mark.parametrize("name", ["a b", "a'b", 'a"b', "a$b", "a{b}", "a\\b", "a(b)",
                                  "a,b", "a+b=c", "a:b", "a@b%c"])
def test_an_output_path_a_tool_cannot_take_is_refused(tmp_path, name):
    """Refused before anything is created, not minutes into a run.

    A space was the case that found it. With the Snakefile's own quoting fixed,
    `--output 'efm fixed'` on thylakoid still failed three tools on 2026-09-24,
    because GTDB-Tk rejects a space in a genome path and CheckM2 and Panaroo
    hand paths to a shell unquoted. Braces also fail DAG construction. A comma
    is Panaroo's own refusal (2026-09-25); `+ = : @ %` were never run past it.
    """
    (tmp_path / "a.fna").write_text(">c\nACGT\n")
    with pytest.raises(SystemExit) as excinfo:
        cli_mod.main([str(tmp_path / "a.fna"), "--output", str(tmp_path / name),
                      "--dry-run"])
    assert "cannot use a path containing" in str(excinfo.value.code)
    assert not (tmp_path / name).exists()

    # `--demo` unpacks into the output directory, so it is checked first:
    # on thylakoid the refusal fired after `a{b}/demo_assemblies` was made.
    with pytest.raises(SystemExit) as excinfo:
        cli_mod.main(["--demo", "--output", str(tmp_path / name), "--dry-run"])
    assert "cannot use a path containing" in str(excinfo.value.code)
    assert not (tmp_path / name).exists()

    # The message, not just the exit: without conda on PATH, `--setup` exits
    # anyway, and would pass here for the wrong reason.
    with pytest.raises(SystemExit) as excinfo:
        cli_mod.main(["--setup", "--databases", str(tmp_path / name)])
    assert "cannot use a path containing" in str(excinfo.value.code)
    assert not (tmp_path / name).exists()


def test_setup_does_not_check_an_output_it_never_uses(tmp_path, monkeypatch):
    """`--setup` builds in a temporary directory, so the default `--output` —
    which sits in the current directory — must not refuse it from a spaced
    path. It gets as far as the conda check, which is the next thing it does."""
    monkeypatch.setattr(cli_mod, "invocation_dir", lambda: tmp_path / "a b")
    monkeypatch.setattr(cli_mod, "missing_conda", lambda: True)
    with pytest.raises(SystemExit) as excinfo:
        cli_mod.main(["--setup", "--databases", str(tmp_path / "db")])
    assert "not on PATH: conda" in str(excinfo.value.code)


def test_a_path_of_letters_digits_and_four_punctuation_marks_is_allowed():
    """Unicode letters included: no shell treats them specially, and this is
    written from a machine whose user writes Danish."""
    for path in ("/home/me/results_2026-09-24", "/home/me/kørsel.v2", "/data/kørsel-2026.09_x"):
        cli_mod.refuse_unsafe(Path(path), "--output")


def test_carveme_pins_the_scip_minor_its_pyscipopt_links():
    """conda-forge's pyscipopt 6.2.1 links `libscip.so.10.0` but accepts scip
    10.1. A fresh solve on 2026-09-24 took 10.1.0 and every carveme job died on
    "No solver available." The ceiling goes when a new minor has been run."""
    scip = [s for s in CATALOGUE["carveme"].conda if s.split("::")[-1].startswith("scip")]
    assert scip == ["conda-forge::scip>=10.0.3,<10.1"]
    assert CATALOGUE["biosynthesis"].conda == CATALOGUE["carveme"].conda


def test_checkm2_keeps_tensorflow_below_the_executable_stack_builds():
    """conda-forge's x86-64 TensorFlow 2.19.x asks for an executable stack, and
    glibc 2.41 and later refuse to load it: checkm2 died on import on the
    ubuntu-26.04 runner on 2026-10-26. The ceiling goes when checkm2 admits a
    clean release above 2.19 and a real run has used it."""
    tf = [s for s in CATALOGUE["checkm2"].conda if s.split("::")[-1].startswith("tensorflow")]
    assert tf == ["conda-forge::tensorflow>=2.17,<2.19"]


def test_snp_dists_and_fasttree_read_the_filtered_core_alignment(tmp_path):
    """The file Panaroo's documentation recommends for core-genome
    phylogenies, and the same one for both, so the SNP matrix and the tree
    describe one alignment. Until 3.4.0 both read the unfiltered file."""
    ctx = Context(tmp_path, tmp_path / "db", 1, SAMPLES)
    filtered = str(ctx.out("panaroo", "core_gene_alignment_filtered.aln"))
    assert filtered in [str(o) for o in CATALOGUE["panaroo"].outputs(ctx)]
    for name in ("snp-dists", "fasttree"):
        command = CATALOGUE[name].command(ctx)
        assert filtered in command, name
        assert not any(a.endswith("core_gene_alignment.aln") for a in command), name


def test_use_conda_and_isolated_launcher_are_gone(tmp_path):
    """Both flags described a choice that should not exist. Accepting them
    silently would let an old command line look like it still worked."""
    (tmp_path / "a.fna").write_text(">c\nACGT\n")
    for flag in ("--use-conda", "--isolated-launcher"):
        with pytest.raises(SystemExit) as excinfo:
            cli_mod.main([str(tmp_path / "a.fna"), flag])
        assert excinfo.value.code == 2, flag


_FAKE_SNAKEMAKE = '''
import pathlib, signal, sys, time
out = pathlib.Path(sys.argv[sys.argv.index("--directory") + 1])
def stop(*_):
    time.sleep(0.5)                      # cancelling jobs, releasing the lock
    (out / "cleaned-up").write_text("")
    sys.exit(1)
signal.signal(signal.SIGINT, stop)
(out / "started").write_text("")
time.sleep(30)
'''


def test_ctrl_c_waits_for_snakemake_to_clean_up(monkeypatch, tmp_path, capsys):
    """CPython's `subprocess.run` SIGKILLs its child 0.25 s after a Ctrl-C, so
    Snakemake was killed while cancelling and left its lock. On GenomeDK on
    2026-10-12 the next run then died on `LockException`. A stand-in for
    Snakemake that takes 0.5 s to clean up must get to finish."""
    import signal
    import threading
    import time

    fake = tmp_path / "fake" / "snakemake"
    fake.mkdir(parents=True)
    (fake / "__main__.py").write_text(_FAKE_SNAKEMAKE)
    (fake / "__init__.py").write_text("")
    monkeypatch.setenv("PYTHONPATH", str(tmp_path / "fake"))
    monkeypatch.delenv("INIT_CWD", raising=False)
    monkeypatch.delenv("SNAKEMAKE_PROFILE", raising=False)
    monkeypatch.setattr(cli_mod, "missing_conda", lambda: None)
    monkeypatch.setattr(cli_mod, "prepare", lambda *a, **k: tmp_path / "Snakefile")
    monkeypatch.setattr(cli_mod, "render_report",
                        lambda *a, **k: pytest.fail("Ctrl-C writes no report"))
    # Signalled below as this process alone, so the CLI has to pass it on.
    monkeypatch.setattr(cli_mod, "_signalled_with_child", lambda: False, raising=False)
    (tmp_path / "a.fna").write_text(">c\nACGT\n")
    out = tmp_path / "out"

    def interrupt() -> None:
        for _ in range(200):
            if (out / "started").exists():
                os.kill(os.getpid(), signal.SIGINT)
                return
            time.sleep(0.05)

    threading.Thread(target=interrupt, daemon=True).start()
    assert cli_mod.main([str(tmp_path / "a.fna"), "-o", str(out),
                         "--until", "seqkit"]) == 130
    assert (out / "cleaned-up").exists()
    assert "Traceback" not in capsys.readouterr().err


def test_a_locked_directory_is_refused_before_anything_runs(monkeypatch, tmp_path):
    """Snakemake's `LockException` came back as an exit code like any failed
    tool's, so the run rendered a report over the old results and said "some
    tools failed" when nothing had run."""
    monkeypatch.delenv("INIT_CWD", raising=False)
    monkeypatch.delenv("SNAKEMAKE_PROFILE", raising=False)
    monkeypatch.setattr(cli_mod, "missing_conda", lambda: None)
    monkeypatch.setattr(cli_mod, "prepare", lambda *a, **k: tmp_path / "Snakefile")
    ran: list[str] = []
    monkeypatch.setattr(cli_mod, "run_snakemake",
                        lambda cmd: ran.append("dry" if "--dry-run" in cmd else "run") or 1,
                        raising=False)
    monkeypatch.setattr(cli_mod.subprocess, "run",
                        lambda cmd, *a, **k: ran.append("run") or
                        subprocess.CompletedProcess(cmd, 1))
    monkeypatch.setattr(cli_mod, "render_report",
                        lambda *a, **k: pytest.fail("a locked run reports nothing"))
    (tmp_path / "a.fna").write_text(">c\nACGT\n")
    out = tmp_path / "out"
    (out / ".snakemake" / "locks").mkdir(parents=True)
    (out / ".snakemake" / "locks" / "0.input.lock").write_text("")
    argv = [str(tmp_path / "a.fna"), "-o", str(out), "--until", "seqkit"]

    with pytest.raises(SystemExit, match="is locked.*--unlock --output"):
        cli_mod.main(argv)
    assert ran == []
    # A dry run takes no lock, so it still goes ahead.
    cli_mod.main(argv + ["--dry-run"])
    assert ran == ["dry"]


def test_a_partial_run_still_renders_its_report(monkeypatch, tmp_path):
    """`--keep-going` finishes the tools that can finish, and the report is the
    product. Withholding it because one tool failed is not what it promises.

    A real thirteen-tool run wrote no report at all after amrfinder failed,
    while twelve tools had produced output. The TUI already got this right.
    """
    monkeypatch.delenv("INIT_CWD", raising=False)
    monkeypatch.setattr(cli_mod.shutil, "which", lambda exe: "/usr/bin/seqkit")
    (tmp_path / "a.fna").write_text(">c\nACGT\n")
    out = tmp_path / "out"

    seen: dict[str, object] = {}
    monkeypatch.setattr(cli_mod, "prepare", lambda *a, **k: tmp_path / "Snakefile")
    monkeypatch.setattr(cli_mod, "render_report",
                        lambda *a, **k: seen.setdefault("report", out / "r.html"))
    # Snakemake fails, as it does when one rule of many fails.
    monkeypatch.setattr(cli_mod.subprocess, "run",
                        lambda cmd, *a, **k: subprocess.CompletedProcess(cmd, 1))
    monkeypatch.setattr(cli_mod, "run_snakemake", lambda cmd: 1)

    argv = [str(tmp_path / "a.fna"), "-o", str(out), "--until", "seqkit",
            "--keep-going"]

    # Nothing produced: no report, and the failure is returned.
    assert cli_mod.main(argv) == 1
    assert "report" not in seen

    # One tool's declared outputs present: the report is rendered anyway, and
    # the exit code still says the run failed.
    seqkit = out / "samples" / "a" / "seqkit"
    seqkit.mkdir(parents=True)
    (seqkit / "contigs.tsv").write_text("c1\t4\t50.0\n")
    assert cli_mod.main(argv) == 1
    assert "report" in seen


def test_unlock_needs_only_the_output_directory(monkeypatch, tmp_path):
    """A run killed mid-flight leaves a lock the next one refuses to start on.

    Snakemake's message names `--unlock`, but CompareM2 had no such flag, so
    the only way out was knowing that a generated Snakefile sits in
    `<output>/.comparem2/`. Found by killing a 60.8 GB download.

    A lock belongs to an output directory, so clearing one reads no assemblies:
    `--unlock` alone used to die on "no assemblies given", and with assemblies
    it canonicalised every one of them into the workdir first.
    """
    monkeypatch.delenv("INIT_CWD", raising=False)
    # Tools are irrelevant to clearing a lock, so the preflight must not fire.
    monkeypatch.setattr(cli_mod.shutil, "which", lambda exe: None)
    (tmp_path / "a.fna").write_text(">c\nACGT\n")
    out = tmp_path / "out"

    seen: dict[str, object] = {}

    def fake_run(cmd, *a, **k):
        seen["cmd"] = cmd
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(cli_mod.subprocess, "run", fake_run)
    monkeypatch.setattr(cli_mod, "render_report",
                        lambda *a, **k: seen.setdefault("report", True))

    # Nothing ran there, so there is no lock, and saying so beats a Snakemake
    # traceback about a missing Snakefile.
    with pytest.raises(SystemExit) as excinfo:
        cli_mod.main(["-o", str(out), "--unlock"])
    assert "nothing to unlock" in str(excinfo.value)
    assert "cmd" not in seen

    # What a run leaves behind is the Snakefile this needs.
    (out / ".comparem2").mkdir(parents=True)
    (out / ".comparem2" / "Snakefile").write_text("rule all:\n    input: []\n")

    assert cli_mod.main(["-o", str(out), "--unlock"]) == 0
    cmd = seen["cmd"]
    assert "--unlock" in cmd and cmd[:3] == [sys.executable, "-m", "snakemake"]
    assert "--cores" not in cmd, "unlocking is not a run"
    assert "report" not in seen, "unlocking must not render a report"
    assert not (out / "samples").exists(), "unlocking must not touch the inputs"

    # Adding --unlock to the command that just died is how anyone reaches for
    # it, so the assemblies are accepted — and still not read.
    seen.clear()
    assert cli_mod.main([str(tmp_path / "a.fna"), "-o", str(out),
                         "--until", "seqkit", "--unlock"]) == 0
    assert "--unlock" in seen["cmd"]
    assert not (out / "samples").exists(), "unlocking must not touch the inputs"


def test_setup_deploys_the_environments_and_runs_nothing(monkeypatch, tmp_path):
    """`--setup` is the first run's environment build, asked for on purpose.

    Snakemake builds a missing environment during DAG construction, before the
    first job, so a first run sits silent for as long as the solves take.
    Measured 2026-09-03: 67 s for both from cold, 1.76 s when they exist.
    """
    monkeypatch.delenv("INIT_CWD", raising=False)
    monkeypatch.setattr(cli_mod, "missing_conda", lambda: None)

    seen: dict[str, object] = {}

    def fake_run(cmd, *a, **k):
        seen["cmd"] = cmd
        # The scratch workdir has to still exist while Snakemake would run.
        i = cmd.index("--directory")
        seen["workdir_exists"] = Path(cmd[i + 1]).is_dir()
        seen["snakefile_exists"] = Path(cmd[cmd.index("--snakefile") + 1]).is_file()
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(cli_mod.subprocess, "run", fake_run)

    prefix = tmp_path / "envs"
    assert cli_mod.main(["--setup", "--conda-prefix", str(prefix)]) == 0

    cmd = seen["cmd"]
    assert "--conda-create-envs-only" in cmd, "setup must not execute any tool"
    assert cmd[cmd.index("--conda-prefix") + 1] == str(prefix)
    assert cmd[cmd.index("--software-deployment-method") + 1] == "conda"
    assert seen["workdir_exists"] and seen["snakefile_exists"]

    # And the scratch directory does not outlive the call.
    assert not Path(cmd[cmd.index("--directory") + 1]).exists()


def test_setup_needs_neither_assemblies_nor_databases(monkeypatch, tmp_path):
    """Both measured 2026-09-03: a 26-byte stub closes the DAG, and every
    database path in it is some rule's output, so `--databases` may point at a
    directory that does not exist."""
    monkeypatch.delenv("INIT_CWD", raising=False)
    monkeypatch.setattr(cli_mod, "missing_conda", lambda: None)
    monkeypatch.setattr(cli_mod.subprocess, "run",
                        lambda cmd, *a, **k: subprocess.CompletedProcess(cmd, 0))

    absent = tmp_path / "no-such-databases"
    assert cli_mod.main(["--setup", "-d", str(absent),
                         "--conda-prefix", str(tmp_path / "envs")]) == 0
    assert not absent.exists(), "setup must not create the database root"


def test_setup_refuses_assemblies_and_the_run_modes(tmp_path):
    """A command naming genomes it never reads should not look like it analysed
    them, and the other four modes each assume a real run."""
    (tmp_path / "a.fna").write_text(">c\nACGT\n")
    with pytest.raises(SystemExit) as excinfo:
        cli_mod.main(["--setup", str(tmp_path / "a.fna")])
    assert "takes no assemblies" in str(excinfo.value)

    for flag in ("--dry-run", "--tui", "--report-only", "--unlock"):
        with pytest.raises(SystemExit) as excinfo:
            cli_mod.main(["--setup", flag])
        assert "does not combine" in str(excinfo.value), flag


def test_a_bare_invocation_runs_on_the_directory_it_was_typed_in(
        monkeypatch, tmp_path, capsys):
    """v2 shipped `input_genomes: "*.fna *.fa *.fasta *.fas"` in `config.yaml`,
    so a bare `comparem2` analysed the directory you were standing in. v3
    answered that with an error message until 2026-09-22."""
    monkeypatch.delenv("INIT_CWD", raising=False)
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(cli_mod.shutil, "which", lambda exe: "/usr/bin/conda")
    monkeypatch.setattr(cli_mod, "prepare", lambda *a, **k: tmp_path / "Snakefile")
    monkeypatch.setattr(cli_mod, "render_report", lambda *a, **k: None)
    monkeypatch.setattr(cli_mod.subprocess, "run",
                        lambda cmd, *a, **k: subprocess.CompletedProcess(cmd, 0))
    monkeypatch.setattr(cli_mod, "run_snakemake", lambda cmd: 0)

    # All four extensions, because all four are what v2 globbed.
    for name in ("b.fna", "a.fasta", "c.fas", "d.fa"):
        (tmp_path / name).write_text(">c\nACGT\n")
    (tmp_path / "notes.txt").write_text("not an assembly\n")
    out = tmp_path / "out"

    assert cli_mod.main(["-o", str(out), "--until", "seqkit"]) == 0
    assert sorted(p.name for p in (out / "samples").iterdir()) == \
        ["a", "b", "c", "d"]

    # Announced, and with the directory named: analysing the wrong set of
    # genomes is what this can get wrong, and a count on its own would not
    # show it — the count plus the path does.
    err = capsys.readouterr().err
    assert "4 assemblies" in err and str(tmp_path.resolve()) in err


def test_discovery_takes_what_a_shell_glob_would_and_sorts_it(tmp_path):
    """`Path.glob` is neither the shell nor `glob.glob`, so three of the
    shell's habits have to be reimplemented — and each was checked rather than
    assumed. It matches a leading dot, which would make the AppleDouble file a
    mac leaves on a shared volume into a sample. It matches a *directory*
    named `batch.fna`, and `stat()` on one succeeds — that is how a directory
    once showed up as a 4.1 kB plasmid in the TUI's sample list. And it returns
    a directory listing's arbitrary order."""
    for name in ("m.fna", "a.fasta", "z.fa"):
        (tmp_path / name).write_text(">c\nACGT\n")
    (tmp_path / "._m.fna").write_text("AppleDouble\n")
    (tmp_path / ".hidden.fna").write_text(">c\nACGT\n")
    (tmp_path / "batch.fna").mkdir()
    # `.fastq` is the trap a prefix match would fall into, and gzipped FASTA is
    # excluded on purpose: canonicalise() links every input to `<sample>.fna`.
    (tmp_path / "reads.fastq").write_text("@r\nACGT\n+\n!!!!\n")
    (tmp_path / "genome.fna.gz").write_bytes(b"\x1f\x8b")
    (tmp_path / "deeper").mkdir()
    (tmp_path / "deeper" / "nested.fna").write_text(">c\nACGT\n")
    # A symlink to a genome is a genome; a dangling one is skipped rather than
    # failing the run, and the announced count is what shows it went.
    (tmp_path / "linked.fa").symlink_to(tmp_path / "m.fna")
    (tmp_path / "dangling.fna").symlink_to(tmp_path / "gone.fna")

    assert [p.name for p in cli_mod.discover(tmp_path)] == \
        ["a.fasta", "linked.fa", "m.fna", "z.fa"]


def test_discovery_looks_where_the_command_was_typed(monkeypatch, tmp_path):
    """Under `pixi run` the cwd is the workspace manifest root, so globbing the
    cwd would analyse the checkout — or, more often, find nothing — instead of
    the genomes in the shell's directory. Same reason relative paths resolve
    against `$INIT_CWD`; see invocation_dir()."""
    typed_in = tmp_path / "genomes"
    typed_in.mkdir()
    (typed_in / "right.fna").write_text(">c\nACGT\n")
    manifest_root = tmp_path / "workspace"
    manifest_root.mkdir()
    (manifest_root / "wrong.fna").write_text(">c\nACGT\n")

    monkeypatch.chdir(manifest_root)
    monkeypatch.setenv("INIT_CWD", str(typed_in))
    monkeypatch.setattr(cli_mod.shutil, "which", lambda exe: "/usr/bin/conda")
    monkeypatch.setattr(cli_mod, "prepare", lambda *a, **k: tmp_path / "Snakefile")
    monkeypatch.setattr(cli_mod, "render_report", lambda *a, **k: None)
    monkeypatch.setattr(cli_mod.subprocess, "run",
                        lambda cmd, *a, **k: subprocess.CompletedProcess(cmd, 0))
    monkeypatch.setattr(cli_mod, "run_snakemake", lambda cmd: 0)

    out = tmp_path / "out"
    assert cli_mod.main(["-o", str(out), "--until", "seqkit"]) == 0
    assert [p.name for p in (out / "samples").iterdir()] == ["right"]


def test_naming_assemblies_beats_the_directory(monkeypatch, tmp_path):
    """Discovery is what happens when nothing was named, and nothing more: a
    glob the shell expanded to one file must not quietly gain two."""
    monkeypatch.delenv("INIT_CWD", raising=False)
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(cli_mod.shutil, "which", lambda exe: "/usr/bin/conda")
    monkeypatch.setattr(cli_mod, "prepare", lambda *a, **k: tmp_path / "Snakefile")
    monkeypatch.setattr(cli_mod, "render_report", lambda *a, **k: None)
    monkeypatch.setattr(cli_mod.subprocess, "run",
                        lambda cmd, *a, **k: subprocess.CompletedProcess(cmd, 0))
    monkeypatch.setattr(cli_mod, "run_snakemake", lambda cmd: 0)

    for name in ("a.fna", "b.fna", "c.fna"):
        (tmp_path / name).write_text(">c\nACGT\n")
    out = tmp_path / "out"

    assert cli_mod.main(["a.fna", "-o", str(out), "--until", "seqkit"]) == 0
    assert [p.name for p in (out / "samples").iterdir()] == ["a"]


def test_the_modes_that_take_no_assemblies_still_take_none(monkeypatch, tmp_path):
    """Discovery sits after the three early returns, and has to stay there:
    standing in a directory full of genomes must not turn `--setup` or
    `--demo` into "takes no assemblies", and must not give `--unlock` a
    workdir full of symlinks to canonicalise."""
    monkeypatch.delenv("INIT_CWD", raising=False)
    monkeypatch.chdir(tmp_path)
    (tmp_path / "a.fna").write_text(">c\nACGT\n")
    (tmp_path / "b.fna").write_text(">c\nACGT\n")
    monkeypatch.setattr(cli_mod, "missing_conda", lambda: None)
    monkeypatch.setattr(cli_mod, "prepare", lambda *a, **k: tmp_path / "Snakefile")
    monkeypatch.setattr(cli_mod, "render_report", lambda *a, **k: None)
    monkeypatch.setattr(cli_mod.subprocess, "run",
                        lambda cmd, *a, **k: subprocess.CompletedProcess(cmd, 0))
    monkeypatch.setattr(cli_mod, "run_snakemake", lambda cmd: 0)

    assert cli_mod.main(["--setup", "--conda-prefix", str(tmp_path / "envs")]) == 0

    # --demo runs the bundled plasmids, not whatever is lying around.
    demo_out = tmp_path / "demo_out"
    assert cli_mod.main(["--demo", "-o", str(demo_out)]) == 0
    assert sorted(p.name for p in (demo_out / "samples").iterdir()) != ["a", "b"]

    # A lock belongs to an output directory and reads no assemblies at all.
    locked = tmp_path / "out"
    (locked / ".comparem2").mkdir(parents=True)
    (locked / ".comparem2" / "Snakefile").write_text("rule all:\n    input: []\n")
    assert cli_mod.main(["-o", str(locked), "--unlock"]) == 0
    assert not (locked / "samples").exists()


def test_a_bare_invocation_in_an_empty_directory_says_where_it_looked(
        monkeypatch, tmp_path):
    """`inputs` is nargs="*" so --setup can take none, which means argparse
    never catches an empty command line. The message names the directory
    because the reader is usually one directory above their genomes, and it
    names the four patterns because `.fastq` and `.fna.gz` are not among
    them."""
    monkeypatch.delenv("INIT_CWD", raising=False)
    monkeypatch.chdir(tmp_path)
    (tmp_path / "reads.fastq").write_text("@r\nACGT\n+\n!!!!\n")

    with pytest.raises(SystemExit) as excinfo:
        cli_mod.main([])
    message = str(excinfo.value)
    assert str(tmp_path.resolve()) in message
    assert "*.fna" in message and "*.fas" in message
    assert "--demo" in message and "--setup" in message


def test_a_tool_subset_shares_the_environments_of_a_full_run(tmp_path):
    """`--until seqkit` renders the same `main.yaml` as everything, because
    `Tool.conda` is the environment's package list rather than the tool's own
    package. So `--setup --until <subset>` is not a cheaper subset — it builds
    the whole environment, which is the cost side of having only two."""
    full = render_envs(CATALOGUE, None)
    subset = render_envs(CATALOGUE, ["seqkit"])
    assert list(subset) == ["basic.yaml"]
    assert subset["basic.yaml"] == full["basic.yaml"]


def test_preflight_refuses_a_run_with_no_conda(monkeypatch, tmp_path):
    """The only preflight left, and the one that actually fires.

    Snakemake reports a missing conda as `Error running conda info` from inside
    DAG construction, naming neither PATH nor what to do about it. It cost a
    failed run on 2026-09-03, where conda existed but was a pixi global outside
    the environment's PATH.
    """
    monkeypatch.delenv("INIT_CWD", raising=False)
    monkeypatch.setattr(cli_mod.shutil, "which", lambda exe: None)
    (tmp_path / "a.fna").write_text(">c\nACGT\n")

    with pytest.raises(SystemExit) as excinfo:
        cli_mod.main([str(tmp_path / "a.fna"), "-o", str(tmp_path / "out"),
                      "--until", "seqkit"])
    assert "not on PATH: conda" in str(excinfo.value)


def test_conda_preflight_accepts_only_conda(monkeypatch):
    """Not mamba, not micromamba: Snakemake shells out to `conda info --json`
    whichever one solves, so accepting either would pass and then fail."""
    for present, expected in (("conda", None), ("mamba", "conda"),
                              ("micromamba", "conda")):
        monkeypatch.setattr(cli_mod.shutil, "which",
                            lambda exe, p=present: "/usr/bin/" + exe if exe == p else None)
        assert cli_mod.missing_conda() == expected, present


def test_conda_preflight_is_skipped_where_nothing_deploys(monkeypatch, tmp_path):
    """--report-only reads output that already exists and --unlock clears a
    lock. A --dry-run is *not* skipped: Snakemake queries conda to build the
    DAG, so it fails there too."""
    monkeypatch.delenv("INIT_CWD", raising=False)
    monkeypatch.setattr(cli_mod.shutil, "which", lambda exe: None)
    monkeypatch.setattr(cli_mod, "prepare", lambda *a, **k: tmp_path / "Snakefile")
    monkeypatch.setattr(cli_mod, "render_report", lambda *a, **k: tmp_path / "r.html")
    monkeypatch.setattr(cli_mod.subprocess, "run",
                        lambda cmd, *a, **k: subprocess.CompletedProcess(cmd, 0))
    monkeypatch.setattr(cli_mod, "run_snakemake", lambda cmd: 0)
    monkeypatch.setattr(cli_mod, "any_outputs_exist", lambda *a: True)
    (tmp_path / "a.fna").write_text(">c\nACGT\n")
    base = [str(tmp_path / "a.fna"), "-o", str(tmp_path / "out"), "--until", "seqkit"]

    assert cli_mod.main(base + ["--report-only"]) == 0
    with pytest.raises(SystemExit):
        cli_mod.main(base + ["--dry-run"])


def test_the_version_is_declared_in_exactly_one_place():
    """`__init__.py` is it. A release that bumped one of the three and not the
    others is the classic way to ship a package whose --version lies."""
    import tomllib

    from comparem2 import __version__

    root = Path(__file__).resolve().parents[2]
    pyproject = tomllib.loads((root / "pyproject.toml").read_text())
    assert pyproject["tool"]["setuptools"]["dynamic"]["version"] == {
        "attr": "comparem2.__version__"}
    assert pyproject["project"]["scripts"] == {
        "comparem2": "comparem2.cli:main", "cm2": "comparem2.cli:main"}

    pixi = tomllib.loads((root / "pixi.toml").read_text())
    assert pixi["workspace"]["version"] == __version__


def test_version_flag_reports_the_name_the_paper_uses():
    """CompareM2 v3.x reads oddly and is correct — the 2 is not a version."""
    from comparem2 import __version__

    with pytest.raises(SystemExit) as excinfo:
        cli_mod.main(["--version"])
    assert excinfo.value.code == 0
    # argparse writes to stdout and exits; the string is what matters here.
    assert __version__.startswith("3.")


def test_tools_without_env_export_nothing():
    text = render(CATALOGUE, ["seqkit", "mashtree"], Path("/res"), Path("/db"), SAMPLES)
    assert "export " not in text


def test_generated_snakefile_parses_as_python_free_text():
    """Directives appear in order in every rule.

    Download rules have no `input:` — a fetch depends on nothing — so only the
    directives a rule actually declares are ordered.
    """
    text = render(CATALOGUE, None, Path("res"), Path("db"), SAMPLES)
    for block in text.split("\nrule ")[2:]:
        name = block.split(":")[0]
        present = [d for d in ("input:", "output:", "shell:") if d in block]
        if name.startswith("download_"):
            assert "input:" not in block, name
            assert present == ["output:", "shell:"], name
        else:
            assert present == ["input:", "output:", "shell:"], name
        assert [block.index(d) for d in present] == sorted(block.index(d) for d in present)


# --- report --------------------------------------------------------

def test_report_only_shows_tools_with_output(tmp_path):
    for sample in SAMPLES:
        d = tmp_path / "samples" / sample / "seqkit"
        d.mkdir(parents=True)
        (d / "contigs.tsv").write_text("c1\t1000\t50.0\nc2\t500\t40.0\n")
    path = render_report(CATALOGUE, ["seqkit", "mashtree"], tmp_path, Path("db"), SAMPLES)
    body = path.read_text()
    assert "seqkit" in body
    assert "mashtree" not in body.split("<footer>")[0]
    assert "1 of 2 tools produced output" in body


def test_report_computes_n50(tmp_path):
    d = tmp_path / "samples" / "A" / "seqkit"
    d.mkdir(parents=True)
    # 100 + 200 + 300 = 600; half is 300; sorted desc 300,200,100 -> N50 = 300
    (d / "contigs.tsv").write_text("c1\t100\t50.0\nc2\t300\t50.0\nc3\t200\t50.0\n")
    path = render_report(CATALOGUE, ["seqkit"], tmp_path, Path("db"), ("A",))
    body = path.read_text()
    assert "600" in body and "300" in body


def test_report_is_self_contained(tmp_path):
    """No fetched subresources, so the file works offline.

    Narrowed from "no href starting with http": citations link out to doi.org,
    and a hyperlink the reader may click is not an external asset. What must not
    appear is anything the browser fetches to render the page.

    Narrowed a second time, for the same reason, when the favicon arrived: a
    `<link rel="icon">` holding a `data:` URI is a subresource the browser
    already has. So the rule is on the href, not on the tag — a `<link>` to
    anything but a data URI still fails.
    """
    d = tmp_path / "samples" / "A" / "seqkit"
    d.mkdir(parents=True)
    (d / "contigs.tsv").write_text("c1\t100\t50.0\n")
    body = render_report(CATALOGUE, ["seqkit"], tmp_path, Path("db"), ("A",)).read_text()
    assert "<script" not in body
    assert "<img" not in body
    assert "url(http" not in body  # no webfonts or background images via CSS
    assert "@import" not in body
    links = re.findall(r"<link[^>]*>", body)
    assert links, "the favicon link went missing"
    assert all(re.search(r'href="data:', link) for link in links), links


def test_report_mark_follows_the_colour_scheme(tmp_path):
    """The heading's mark is inline SVG painted from custom properties.

    An <img> or a background-image cannot see `--accent`, so the mark would be
    stuck in light-mode blue on a dark page. That is the whole reason it is
    drawn in Python instead of shipped as a file, and the favicon — which *is*
    a separate document, and so carries literal colours — is the counter-case.
    """
    from comparem2 import report as report_mod

    body = render_report(CATALOGUE, ["seqkit"], tmp_path, Path("db"), ("A",)).read_text()
    h1 = re.search(r"<h1>(.*?)</h1>", body, re.DOTALL).group(1)
    assert 'class="mark"' in h1
    assert "var(--accent)" in h1 and "var(--tint)" in h1
    assert h1.count("<path") == len(report_mod.MARK_ARCS)
    assert 'href="data:image/svg+xml,' in body
    assert "var(" not in report_mod.FAVICON


def test_report_survives_no_results(tmp_path):
    body = render_report(CATALOGUE, ["seqkit"], tmp_path, Path("db"), ("A",)).read_text()
    assert "No results yet." in body


# --- guidance ------------------------------------------------------

def test_every_tool_has_guidance():
    """The invariant that lets guidance live outside catalogue.py.

    Without this, adding a tool silently ships a section nobody can interpret,
    which is the failure this whole module exists to prevent. A view is held
    to the same rule: it renders a section, so it explains one.
    """
    assert set(GUIDANCE) == ({t.name for t in CATALOGUE}
                             | {v.name for v in CATALOGUE.views})


def test_guidance_is_complete_and_attributed():
    for name, entry in GUIDANCE.items():
        assert entry.blurb and entry.method, name
        assert entry.reading, f"{name} explains no column"
        assert entry.caveats, f"{name} claims no limitations"
        for citation in (entry.citation, *entry.also):
            assert citation.doi and "/" in citation.doi, (name, citation.doi)
            assert citation.text, name


def test_every_declared_output_is_described():
    """docs/22 output files.md is generated from `Guidance.files`, so an output
    missing there is a result the documentation never mentions."""
    for tool in CATALOGUE:
        ctx = Context(Path("out"), Path("db"), 4, SAMPLES,
                      sample="{sample}" if tool.scope is Scope.GENOME else None)
        home = ctx.out(tool.name)
        declared = {str(p.relative_to(home)) for p in tool.outputs(ctx)}
        described = dict(GUIDANCE[tool.name].files)
        assert declared <= set(described), (tool.name, declared - set(described))
        assert all(described.values()), tool.name


def test_guidance_carries_no_markup():
    """Guidance is escaped on render, so it must not contain pre-escaped HTML.

    A stray `&lt;` in the source would reach the page as a literal "&lt;".
    """
    for name, entry in GUIDANCE.items():
        blob = " ".join([entry.blurb, entry.method,
                         *(t for pair in entry.reading for t in pair),
                         *entry.caveats])
        for token in ("&lt;", "&gt;", "&amp;", "<p>", "<em>", "<br"):
            assert token not in blob, f"{name} contains {token!r}"


def test_report_includes_guidance_and_citations(tmp_path):
    d = tmp_path / "samples" / "A" / "seqkit"
    d.mkdir(parents=True)
    (d / "contigs.tsv").write_text("c1\t100\t50.0\n")
    body = render_report(CATALOGUE, ["seqkit"], tmp_path, Path("db"), ("A",)).read_text()
    assert "What this is, and how to read it" in body
    assert "Reading this section" in body
    assert "What this cannot tell you" in body
    # SeqKit's own DOI, and the methods list at the end.
    assert "10.1002/imt2.191" in body
    assert "Methods and citations" in body


def test_methods_lists_only_tools_that_ran(tmp_path):
    """The citation list is for pasting into a manuscript, so a tool that
    produced nothing must not appear in it."""
    d = tmp_path / "samples" / "A" / "seqkit"
    d.mkdir(parents=True)
    (d / "contigs.tsv").write_text("c1\t100\t50.0\n")
    body = render_report(CATALOGUE, ["seqkit", "carveme"], tmp_path,
                         Path("db"), ("A",)).read_text()
    refs = body.split('<ol class="refs">')[1]
    assert "10.1002/imt2.191" in refs  # seqkit ran
    assert "10.1093/nar/gky537" not in refs  # carveme did not


def test_citations_deduplicate_shared_methods():
    """DIAMOND is cited by checkm2, bakta and carveme; it should appear once."""
    papers = citations(["checkm2", "bakta", "carveme"])
    dois = [c.doi for c in papers]
    assert len(dois) == len(set(dois))
    assert dois.count("10.1038/s41592-021-01101-x") == 1


def _skani_report(tmp_path, with_af: bool):
    d = tmp_path / "skani"
    d.mkdir(parents=True)
    # Real shape, taken from a run on thylakoid: 116_2 and its duplicate are
    # identical, and the AF matrix is asymmetric.
    (d / "ani.tsv").write_text(
        "3\nA\t100.00\t100.00\t99.14\nB\t100.00\t100.00\t99.14\n"
        "C\t99.14\t99.14\t100.00\n")
    if with_af:
        (d / "ani.tsv.af").write_text(
            "3\nA\t100.00\t100.00\t89.86\nB\t100.00\t100.00\t89.86\n"
            "C\t74.39\t74.39\t100.00\n")
    return render_report(CATALOGUE, ["skani"], tmp_path, Path("db"),
                         ("A", "B", "C")).read_text()


def test_skani_renders_aligned_fraction_alongside_ani(tmp_path):
    """ANI alone is half the answer: skani emits an identity once alignment
    covers ~15% of a genome, so the coverage has to be on screen too."""
    body = _skani_report(tmp_path, with_af=True)
    assert "Average nucleotide identity" in body
    assert "Aligned fraction" in body
    assert "99.14" in body  # from the ANI matrix
    assert "74.39" in body  # only in the AF matrix
    assert "not symmetric" in body
    # each matrix shades against its own floor, not a shared one
    assert "shaded from 99.14% to 100%" in body.lower()
    assert "shaded from 74.39% to 100%" in body.lower()


def test_skani_section_survives_a_missing_af_file(tmp_path):
    """The .af sidecar is skani's, not ours — an older skani, or a partial run,
    must degrade to the ANI matrix rather than losing the section."""
    body = _skani_report(tmp_path, with_af=False)
    assert "Average nucleotide identity" in body
    assert "99.14" in body
    assert "Aligned fraction" not in body


def test_skani_declares_both_matrices_as_outputs():
    ctx = Context(Path("res"), Path("db"), 8, ("A", "B"))
    names = [p.name for p in CATALOGUE["skani"].outputs(ctx)]
    assert names == ["ani.tsv", "ani.tsv.af"]


def _panaroo_report(tmp_path, n, present):
    samples = tuple(f"g{i}" for i in range(n))
    d = tmp_path / "panaroo"
    d.mkdir(parents=True)
    pattern = ["1"] * present + ["0"] * (n - present)
    (d / "gene_presence_absence.Rtab").write_text(
        "Gene\t" + "\t".join(samples) + "\n" + "x\t" + "\t".join(pattern) + "\n")
    body = render_report(CATALOGUE, ["panaroo"], tmp_path, Path("db"), samples).read_text()
    # Scope to the partitions table: the report has three tables in this
    # section and a looser pattern picks up the per-genome one too.
    table = body.split("Pangenome partitions</h3>")[1].split("</table>")[0]
    rows = {html.unescape(k): v for k, v in
            re.findall(r"<td>([^<]+)</td><td[^>]*>([\d,]+)</td>", table)}
    return body, rows


@pytest.mark.parametrize("n,present,expected", [
    # Below 20 genomes the table reports exact counts, so every cluster lands in
    # a row that says precisely what it is rather than in a fraction-bin that
    # may be unreachable.
    (4, 4, "All 4 genomes (core)"),
    (4, 3, "3 of 4 genomes"),
    (4, 1, "1 genome only"),
    (7, 1, "1 genome only"),
    (19, 18, "18 of 19 genomes"),
])
def test_small_pangenomes_report_exact_counts(tmp_path, n, present, expected):
    body, rows = _panaroo_report(tmp_path, n, present)
    assert rows.get(expected) == "1", (expected, rows)
    assert [k for k, v in rows.items() if v == "1" and k != "Total"] == [expected]
    # The unreachable bins must not appear as table rows. They are still
    # explained in the guidance prose, which is why this checks the rows and
    # not the whole document.
    assert not [k for k in rows if "Soft core" in k or "Cloud" in k]


@pytest.mark.parametrize("present,expected", [
    (20, "Core (≥99%)"),
    (19, "Soft core (95–99%)"),  # 0.95 — reachable exactly at n = 20
    (10, "Shell (15–95%)"),
    (2, "Cloud (<15%)"),  # 0.10
])
def test_large_pangenomes_use_the_conventional_bins(tmp_path, present, expected):
    body, rows = _panaroo_report(tmp_path, 20, present)
    assert rows.get(expected) == "1", (expected, rows)
    assert [k for k, v in rows.items() if v == "1" and k != "Total"] == [expected]


def test_partition_switch_over_is_where_all_four_bins_are_reachable():
    """The threshold is not arbitrary: it is the smallest N at which every one
    of the four conventional bins can hold a cluster."""
    n = _PARTITION_VOCABULARY_MINIMUM
    assert (n - 1) / n >= 0.95  # Soft core reachable
    assert 1 / n < 0.15  # Cloud reachable
    assert (n - 2) / n < 0.95  # and Shell still has room below Soft core
    # one genome fewer and Soft core collapses
    assert (n - 2) / (n - 1) < 0.95


def test_guidance_escapes_angle_brackets_into_entities(tmp_path):
    """CheckM2's thresholds are written with bare '<', which must survive as an
    entity rather than being swallowed as a tag."""
    d = tmp_path / "checkm2"
    d.mkdir(parents=True)
    (d / "quality_report.tsv").write_text(
        "Name\tCompleteness\tContamination\nA\t99.1\t0.4\n")
    body = render_report(CATALOGUE, ["checkm2"], tmp_path, Path("db"), ("A",)).read_text()
    assert "&lt;5%" in body
    assert "<5%" not in body


def test_mimag_bands_carry_the_comparators_table_1_prints():
    """Bowers 2017, Table 1: ">90%" and "<5%" for high, "≥50%" and "<10%" for
    medium. The first, second and fourth are strict and the third is not, so
    each boundary value falls on exactly one side."""
    from comparem2.mimag import Tier, completeness_band, contamination_band

    assert completeness_band(100.0) is Tier.HIGH
    assert completeness_band(90.01) is Tier.HIGH
    assert completeness_band(90.0) is Tier.MEDIUM
    assert completeness_band(50.0) is Tier.MEDIUM
    assert completeness_band(49.99) is Tier.LOW
    assert completeness_band(0.0) is Tier.LOW

    assert contamination_band(0.0) is Tier.HIGH
    assert contamination_band(4.99) is Tier.HIGH
    assert contamination_band(5.0) is Tier.MEDIUM
    assert contamination_band(9.99) is Tier.MEDIUM
    assert contamination_band(10.0) is Tier.NONE
    assert contamination_band(35.0) is Tier.NONE


def _checkm2_colours(tmp_path, rows: list[tuple[str, float, float]]
                     ) -> dict[str, tuple[str, str]]:
    """Each genome's (completeness, contamination) bar colours, as rendered."""
    from comparem2.report import _section_checkm2

    d = tmp_path / "checkm2"
    d.mkdir(parents=True, exist_ok=True)
    (d / "quality_report.tsv").write_text(
        "Name\tCompleteness\tContamination\n"
        + "".join(f"{n}\t{a}\t{b}\n" for n, a, b in rows))
    samples = tuple(n for n, _, _ in rows)
    body = _section_checkm2(CATALOGUE["checkm2"],
                            Context(tmp_path, Path("db"), 1, samples), tmp_path)
    found = {}
    for row in re.findall(r"<tr>(.*?)</tr>", body.split("<tbody>")[1]):
        name = re.search(r"<td>([^<]+)</td>", row).group(1)
        comp, cont = re.findall(r"background:(#[0-9a-f]{6})", row)
        found[name] = (comp, cont)
    return found


def test_checkm2_colours_a_genome_at_exactly_90_percent_amber(tmp_path):
    """Regression: completeness was green at `>= 90` while the sentence above
    the table, and MIMAG, say ">90%". A genome at 90.0% looked high quality and
    was not. The colours now come from `mimag.py`, which the tier will use too.
    """
    green, amber, red = "#2f855a", "#b7791f", "#9b2c2c"
    colours = _checkm2_colours(tmp_path, [
        ("at90", 90.0, 4.99), ("over90", 90.01, 5.0),
        ("at50", 50.0, 9.99), ("under50", 49.99, 10.0),
    ])
    assert colours["at90"] == (amber, green)
    assert colours["over90"] == (green, amber)
    assert colours["at50"] == (amber, amber)
    assert colours["under50"] == (red, red)


# Real lines from Bakta 1.12.1 (light database) output on thylakoid, trimmed:
# a 266-contig draft S. aureus (GCF_026920295.1) whose only 16S is partial and
# which has no 23S at all, plus the selenocysteine and undetermined tRNAs from an
# E. coli K-12 run. Each marker the reader depends on is here as Bakta wrote it.
BAKTA_DRAFT_GFF3 = """\
##gff-version 3
##feature-ontology https://github.com/The-Sequence-Ontology/SO-Ontologies/blob/v3.1/so.obo
# Annotated with Bakta
# Software: v1.12.1
# Database: v6.0, light
# DOI: 10.1099/mgen.0.000685
# URL: github.com/oschwengers/bakta
##sequence-region contig_1 1 84564
contig_1\tBakta\tregion\t1\t84564\t.\t+\t.\tID=contig_1;Name=contig_1
contig_1\tPyrodigal\tCDS\t654\t1892\t.\t+\t0\tID=BIDJBK_00001;Name=N-acetylglucosaminyltransferase%2C involved in polysaccharide intercellular adhesin(PIA) synthesis;locus_tag=BIDJBK_00001;product=N-acetylglucosaminyltransferase%2C involved in polysaccharide intercellular adhesin(PIA) synthesis;Dbxref=SO:0001217,UniRef:UniRef50_Q5HKQ0,VFDB:VFC0271,VFDB:VFG001285;gene=icaA
contig_2\tInfernal\trRNA\t70707\t70821\t5.8e-14\t-\t.\tID=BIDJBK_00152;Name=5S ribosomal RNA;locus_tag=BIDJBK_00152;gene=rrf;product=5S ribosomal RNA;Dbxref=GO:0005840,GO:0003735,RFAM:RF00001,KEGG:K01985,SO:0000652
contig_15\tInfernal\trRNA\t36427\t37435\t2.3e-32\t+\t.\tID=BIDJBK_00744;Name=16S ribosomal RNA;locus_tag=BIDJBK_00744;gene=rrs;product=16S ribosomal RNA;Dbxref=GO:0005840,GO:0003735,RFAM:RF00177,KEGG:K01977,SO:0001000;pseudo=True
contig_52\ttRNAscan-SE\ttRNA\t1939\t2012\t.\t-\t.\tID=BIDJBK_01626;Name=tRNA-fMet(cat);locus_tag=BIDJBK_01626;product=tRNA-fMet(cat);Dbxref=SO:0000266;gene=trnfM;anti_codon=cat;amino_acid=fMet
contig_85\ttRNAscan-SE\ttRNA\t7017\t7088\t.\t-\t.\tID=BIDJBK_02111;Name=tRNA-Arg(ccg);locus_tag=BIDJBK_02111;product=tRNA-Arg(ccg);Dbxref=SO:0001036;gene=trnR;pseudogene=unknown;anti_codon=ccg;amino_acid=Arg
contig_215\ttRNAscan-SE\ttRNA\t912\t985\t.\t+\t.\tID=BIDJBK_02696;Name=tRNA-Ile2(cat);locus_tag=BIDJBK_02696;product=tRNA-Ile2(cat);Dbxref=SO:0000263;gene=trnI;anti_codon=cat;amino_acid=Ile2
contig_1\ttRNAscan-SE\ttRNA\t586007\t586101\t.\t+\t.\tID=KOIAIB_00608;Name=tRNA-Xxx;locus_tag=KOIAIB_00608;product=tRNA-Xxx;pseudogene=unknown
contig_1\ttRNAscan-SE\ttRNA\t3836222\t3836316\t.\t+\t.\tID=KOIAIB_03842;Name=tRNA-SeC(tca);locus_tag=KOIAIB_03842;product=tRNA-SeC(tca);Dbxref=SO:0005857;gene=trnU;anti_codon=tca;amino_acid=SeC
##FASTA
>contig_1
CTCCAAATTTTTGCGAAAAGGATGCTTTCAAATACCAACTTTCAAGAAATAGCAATATTA
"""

# The two full-length genes the draft lacks, from 116_2's own GFF3 (Bakta 1.12.2).
BAKTA_FULL_16S_23S = """\
contig_1\tInfernal\trRNA\t481124\t484036\t1.8e-06\t-\t.\tID=FIKOOB_00476;Name=23S ribosomal RNA;locus_tag=FIKOOB_00476;gene=rrl;product=23S ribosomal RNA;Dbxref=GO:0005840,GO:0003735,RFAM:RF02541,KEGG:K01980,SO:0001001
contig_1\tInfernal\trRNA\t484381\t485937\t1.6e-49\t-\t.\tID=FIKOOB_00477;Name=16S ribosomal RNA;locus_tag=FIKOOB_00477;gene=rrs;product=16S ribosomal RNA;Dbxref=GO:0005840,GO:0003735,RFAM:RF00177,KEGG:K01977,SO:0001000
"""


def test_bakta_reader_finds_what_the_rna_criteria_count(tmp_path):
    """A partial 16S is not a 16S, a pseudo-tRNA keeps its amino acid but does
    not count, and SeC and an undetermined tRNA are not among the 20."""
    from comparem2.report import _read_bakta

    gff = tmp_path / "draft.gff3"
    gff.write_text(BAKTA_DRAFT_GFF3)
    annotation = _read_bakta(gff)
    assert annotation.rnas.rrna == {"5S"}
    assert annotation.rnas.partial_rrna == {"16S"}
    # fMet is Met and Ile2 is Ile. The pseudo Arg, the SeC and the Xxx are not.
    assert annotation.rnas.amino_acids == {"Met", "Ile"}
    # The counts the bakta section shows, unchanged, and nothing after ##FASTA.
    assert annotation.counts == {"region": 1, "CDS": 1, "rRNA": 2, "tRNA": 5}


def test_one_full_length_rrna_settles_a_subunit_its_fragments_do_not(tmp_path):
    from comparem2.report import _read_bakta

    head, fasta = BAKTA_DRAFT_GFF3.split("##FASTA\n")
    gff = tmp_path / "complete.gff3"
    gff.write_text(head + BAKTA_FULL_16S_23S + "##FASTA\n" + fasta)
    rnas = _read_bakta(gff).rnas
    assert rnas.rrna == {"5S", "16S", "23S"}
    assert rnas.partial_rrna == frozenset()


def test_standard_amino_acid_reads_trnascan_names():
    from comparem2.mimag import STANDARD_AMINO_ACIDS, standard_amino_acid

    assert len(STANDARD_AMINO_ACIDS) == 20
    assert standard_amino_acid("fMet") == "Met"
    assert standard_amino_acid("Ile2") == "Ile"
    assert standard_amino_acid("ALA") == "Ala"
    assert standard_amino_acid(" gly ") == "Gly"
    for name in ("SeC", "Pyl", "Xxx", "Undet", "Sup", "iMet", ""):
        assert standard_amino_acid(name) is None, name


def test_checkm2_reader_leaves_out_rows_it_cannot_read():
    """A number that does not parse was drawn as 0.0%, which a tier would read
    as a low-quality draft. It is now a genome with no result."""
    from comparem2.report import _checkm2_quality

    rows = [["Name", "Completeness", "Contamination"],
            ["A", "97.5", "1.25"], ["B", "n/a", "0.5"], ["C", "nan", "0.1"],
            ["D", "88.0"], ["E", "100", "inf"]]
    assert _checkm2_quality(rows, ("A", "B", "C", "D", "E")) == {"A": (97.5, 1.25)}
    assert _checkm2_quality([["Bin", "Completeness"]], ("A",)) is None


def test_checkm2_prose_states_the_bound_its_colours_use(tmp_path):
    """The guidance said "≥90%" and the page said ">90%" over one table."""
    from comparem2.mimag import HIGH_COMPLETENESS, HIGH_CONTAMINATION

    reading = dict(GUIDANCE["checkm2"].reading)["Completeness"]
    assert f">{HIGH_COMPLETENESS:g}%" in reading
    assert "≥90" not in reading and ">=90" not in reading

    d = tmp_path / "checkm2"
    d.mkdir(parents=True)
    (d / "quality_report.tsv").write_text(
        "Name\tCompleteness\tContamination\nA\t99.1\t0.4\n")
    body = render_report(CATALOGUE, ["checkm2"], tmp_path, Path("db"), ("A",)).read_text()
    assert (f"&gt;{HIGH_COMPLETENESS:g}% complete, "
            f"&lt;{HIGH_CONTAMINATION:g}% contaminated") in body


# --- TUI -----------------------------------------------------------

@pytest.mark.asyncio
async def test_tui_lists_tools_and_shows_install_cost():
    pytest.importorskip("textual")
    from comparem2.tui import ComparemTUI
    from textual.widgets import DataTable

    app = ComparemTUI([], Path("results"), Path("databases"), SAMPLES, 4)
    async with app.run_test() as pilot:
        # Fourteen tools and the four databases. The databases have rows of
        # their own because they are rules Snakemake reports on, and every
        # place that counted `CATALOGUE` was blind to a running download.
        assert app.query_one(DataTable).row_count == len(CATALOGUE) + 4
        # Nothing is selected until the user says so, so nothing is to be
        # downloaded either.
        assert "0 tools selected" in app.cost_text
        assert "no databases" in app.cost_text

        # The whole point of the cost line: the download is visible before
        # running. 62.5 GB is GTDB's 60.8 plus CheckM2's 1.7, both measured;
        # it read 143.2 GB until the database moved from r226 to the r232 that
        # GTDB-Tk 2.7 actually accepts.
        await pilot.press("a")
        assert f"{len(CATALOGUE)} tools selected" in app.cost_text
        assert "62.5 GB" in app.cost_text
        assert "unknown size" in app.cost_text

        await pilot.press("n")
        assert "0 tools selected" in app.cost_text


@pytest.mark.asyncio
async def test_tui_opens_with_nothing_selected_and_r_says_so():
    """The opening state is empty, and `r` on it explains itself.

    Selecting all fourteen by default put gtdbtk's 60.8 GB one keypress away.
    Empty is only usable if the key that runs things does not silently do
    nothing, which is what it did before.
    """
    pytest.importorskip("textual")
    from textual.widgets import DataTable, RichLog

    from comparem2.tui import MARK_OFF, ComparemTUI

    app = ComparemTUI([], Path("results"), Path("databases"), SAMPLES, 4)
    async with app.run_test() as pilot:
        assert app.selected == set()
        table = app.query_one(DataTable)
        for tool in CATALOGUE:
            assert table.get_cell(tool.name, "sel") == MARK_OFF

        await pilot.press("r")
        assert not app.running
        written = "".join(str(line) for line in app.query_one(RichLog).lines)
        assert "Nothing selected" in written


def test_sample_summary_fits_one_line_and_counts_the_rest():
    """The header's samples row is one line whatever the sample count is."""
    pytest.importorskip("textual")
    from comparem2.tui import SUMMARY_BUDGET, sample_summary

    assert sample_summary(()) == "none"
    assert sample_summary(("A", "B", "C")) == "A, B, C"

    # Budgeted by width, not by a count of names: a set of accession-style
    # names busts a terminal at three, and a set of short ones does not at ten.
    long = tuple(f"GCF_00000584{i}_2_ASM584v2_genomic" for i in range(6))
    line = sample_summary(long)
    assert line.startswith(long[0]) and line.endswith(" more")
    assert len(line) <= SUMMARY_BUDGET + len(" +9 more")
    short = tuple("ABCDEFGHIJ")
    assert sample_summary(short) == ", ".join(short)

    # One name that alone busts the budget is still shown. A row saying only
    # `+6 more` answers nothing at all; the CSS clips what does not fit.
    huge = ("x" * 80, "y")
    assert sample_summary(huge) == "x" * 80 + " +1 more"


def test_sample_rows_pair_by_index_and_refuse_to_guess(tmp_path):
    """Names against files, or names against nothing — never mispaired."""
    pytest.importorskip("textual")
    from comparem2.tui import renamed, sample_rows

    one = tmp_path / "116_2.fna"
    one.write_text(">c\n" + "A" * 4096 + "\n")
    two = tmp_path / "116_2 duplicate.fna"
    two.write_text(">c\n" + "A" * 4096 + "\n")
    samples = ("116_2", "116_2_duplicate")

    rows = sample_rows(samples, [one, two])
    assert [name for name, _, _ in rows] == list(samples)
    assert [source for _, source, _ in rows] == ["116_2.fna",
                                                 "116_2 duplicate.fna"]
    assert all(size.endswith(" kB") for _, _, size in rows)

    # The rename is the thing `canonicalise` prints to stderr and the alternate
    # screen then wipes, so the list is where it has to be visible.
    assert renamed(samples, [one, two]) == 1

    # A length mismatch drops the pairing rather than sliding it: the TUI is
    # constructed with no inputs in several paths, and a sample shown against
    # the wrong genome is worse than one shown against none.
    assert sample_rows(samples, []) == [("116_2", "", ""),
                                        ("116_2_duplicate", "", "")]
    assert renamed(samples, []) == 0

    # An input that has moved since the run started. Its symlink dangles, and
    # saying so here beats finding out from inside a tool.
    one.unlink()
    assert sample_rows(samples, [one, two])[0][2] == "missing"


def test_a_directory_named_as_an_assembly_is_refused(monkeypatch, tmp_path):
    """A folder globbed instead of its contents passed `exists()`, was linked
    in as `samples/batch/batch.fna`, and failed inside every tool. The TUI
    showed it as `4.1 kB`, a plausible size for a plasmid."""
    monkeypatch.delenv("INIT_CWD", raising=False)
    monkeypatch.setattr(cli_mod, "missing_conda", lambda: None)
    monkeypatch.setattr(cli_mod, "run_snakemake",
                        lambda cmd: pytest.fail("nothing should run"), raising=False)
    monkeypatch.setattr(cli_mod.subprocess, "run",
                        lambda *a, **k: pytest.fail("nothing should run"))
    (tmp_path / "batch").mkdir()
    (tmp_path / "a.fna").write_text(">c\nACGT\n")
    out = tmp_path / "out"
    with pytest.raises(SystemExit, match="a directory, not an assembly: .*batch"):
        cli_mod.main([str(tmp_path / "a.fna"), str(tmp_path / "batch"), "-o", str(out)])
    assert not (out / "samples" / "batch").exists()


@pytest.mark.asyncio
async def test_tui_names_the_samples_in_the_header_and_lists_them_on_s(tmp_path):
    """Which genomes this is over: a line always, the full list behind `s`."""
    pytest.importorskip("textual")
    from textual.widgets import DataTable, Static

    from comparem2.tui import ComparemTUI, SampleList

    paths = []
    for name in ("116_2.fna", "116_2 duplicate.fna", "ecoli.fna"):
        path = tmp_path / name
        path.write_text(">c\nACGT\n")
        paths.append(path)
    samples = ("116_2", "116_2_duplicate", "ecoli")

    app = ComparemTUI(paths, tmp_path, tmp_path / "db", samples, 4)
    async with app.run_test() as pilot:
        header = str(app.query_one("#where", Static).content)
        assert "samples" in header
        assert "116_2, 116_2_duplicate, ecoli" in header
        # The origin column, same slot and same question as the other rows: a
        # glob that matched the wrong directory is silent otherwise.
        assert str(tmp_path.resolve()) in header
        # One line per row and no more — the table below it already scrolls.
        assert len(header.splitlines()) == 5

        await pilot.press("s")
        assert isinstance(app.screen, SampleList)
        table = app.screen.query_one(DataTable)
        assert table.row_count == len(samples)
        assert table.get_cell("116_2_duplicate", "file") == "116_2 duplicate.fna"
        heading = str(app.screen.query_one("#samples-heading", Static).content)
        assert "3 assemblies" in heading
        assert "1 name was changed" in heading

        # Nothing is decided here, so every key leaves — including `q`, which
        # closes the list rather than reaching the app's quit.
        await pilot.press("q")
        await pilot.pause()
        assert not isinstance(app.screen, SampleList)
        assert app.is_running


@pytest.mark.asyncio
@pytest.mark.parametrize("size", [(80, 24), (100, 31), (100, 40), (200, 60),
                                  (60, 20), (40, 12)])
async def test_sample_list_scrolls_rather_than_clipping_at_any_size(size, tmp_path):
    """300 assemblies, at every terminal height that has broken it.

    A table taller than the dialog is not cut off at the bottom — the widget
    believes those rows are visible, so the cursor walks into rows that are not
    drawn and the table never scrolls to bring them back. It broke at both ends
    and for opposite reasons: a CSS `max-height: 20` was six rows too many at
    24, and then `fit()` sizing from the raw screen height was too many for a
    dialog capped at `max-height: 90%`, which cost two of 250 samples at 100x60
    and the closing hint at anything above 30 rows. Measured on thylakoid.

    So the fixture is geometry, not a constant: the dialog fits on the screen,
    the table fits in the dialog with the hint line under it, and the cursor
    stays on a row the table is drawing.
    """
    pytest.importorskip("textual")
    from textual.widgets import DataTable

    from comparem2.tui import ComparemTUI, SampleList

    # Real inputs under a long path, because the modal heading names the source
    # directory and wraps to four lines when it is long — which is exactly the
    # chrome that used to be counted wrong. An empty `inputs` hides the bug.
    inputs = []
    for i in range(300):
        path = tmp_path / f"genome_{i:03d}.fna"
        path.write_text(">c\nACGT\n")
        inputs.append(path)
    samples = tuple(f"genome_{i:03d}" for i in range(300))
    app = ComparemTUI(inputs, tmp_path, tmp_path / "db", samples, 4)
    async with app.run_test(size=size) as pilot:
        await pilot.press("s")
        await pilot.pause()
        await pilot.pause()
        table = app.screen.query_one(DataTable)
        dialog = app.screen.query_one("#samples")
        assert dialog.region.y >= 0
        assert dialog.region.bottom <= size[1]
        # Strictly shorter, because the heading is above it: a table that fills
        # the dialog is one that has pushed everything else off the screen.
        assert 0 < table.size.height < dialog.size.height
        # The way out is drawn in the border, so it cannot be squeezed out.
        assert dialog.border_subtitle == SampleList.HINT

        # Past the bottom of the viewport, whatever the viewport is here.
        for _ in range(table.size.height + 10):
            await pilot.press("down")
        await pilot.pause()
        top = table.scroll_offset.y
        assert top > 0
        assert top <= table.cursor_row < top + table.size.height


@pytest.mark.asyncio
async def test_sample_list_survives_a_resize_under_it():
    """The cap is recomputed on resize, including when the heading rewraps."""
    pytest.importorskip("textual")
    from textual.widgets import DataTable

    from comparem2.tui import ComparemTUI

    samples = tuple(f"genome_{i:03d}" for i in range(120))
    app = ComparemTUI([], Path("results"), Path("databases"), samples, 4)
    async with app.run_test(size=(200, 60)) as pilot:
        await pilot.press("s")
        await pilot.pause()
        for size in [(80, 24), (200, 60), (60, 20)]:
            await pilot.resize_terminal(*size)
            await pilot.pause()
            await pilot.pause()
            table = app.screen.query_one(DataTable)
            dialog = app.screen.query_one("#samples")
            assert dialog.size.height <= size[1], size
            assert 0 < table.size.height < dialog.size.height, size


def test_counted_says_one_assembly_not_one_assemblies():
    """The title said `1 assemblies` while the sample list said `1 assembly`."""
    from comparem2.tools import counted

    assert counted(1, "assembly", "assemblies") == "1 assembly"
    assert counted(7, "assembly", "assemblies") == "7 assemblies"
    assert counted(0, "tool", "tools") == "0 tools"
    assert counted(1, "tool", "tools") == "1 tool"


def test_sample_summary_budgets_by_width_not_by_character_count():
    """A CJK name is one character and two cells.

    Six of them cost 40 of the 48-character budget by `len()` and 70 cells on
    the screen, so the row overran and the ellipsis ate the source directory —
    the column that is there to catch a glob pointing at the wrong place.
    """
    pytest.importorskip("textual")
    from rich.cells import cell_len

    from comparem2.tui import SUMMARY_BUDGET, sample_summary

    wide = tuple(f"{n}菌三株" for n in "乳大放枯藍酵")
    line = sample_summary(wide)
    assert line.endswith(" more")
    assert cell_len(line.split(" +")[0]) <= SUMMARY_BUDGET
    # The same names in ASCII of the same *character* count are not truncated
    # as hard — which is the whole point: the budget is about the screen.
    narrow = tuple(f"{c}abc" for c in "abcdef")
    assert sample_summary(narrow) == ", ".join(narrow)


def test_one_line_keeps_a_path_with_a_newline_in_one_row(tmp_path):
    """A newline in a directory name stole a row from the tool table.

    `text-wrap: nowrap` cannot help: the break is in the content, not the
    layout. In a table cell it was worse — everything after it was dropped, so
    the File column showed a directory and no filename.
    """
    pytest.importorskip("textual")
    from comparem2.tui import one_line, sample_rows

    assert one_line("weird\ndir") == "weird dir"
    assert one_line("/a/b") == "/a/b"

    odd = tmp_path / "weird\ndir"
    odd.mkdir()
    one, two = odd / "a.fna", tmp_path / "plain" / "b.fna"
    two.parent.mkdir()
    for path in (one, two):
        path.write_text(">c\nACGT\n")
    rows = sample_rows(("a", "b"), [one, two])
    assert all("\n" not in source for _, source, _ in rows)
    assert rows[0][1].endswith("a.fna")


def test_sample_rows_fall_back_to_the_full_path_when_parent_names_collide(tmp_path):
    """`a/batch` and `b/batch` both prefix `batch/`, disambiguating nothing.

    The header row asserts `2 directories` over rows that then appear to come
    from one, and nothing on screen says which is which.
    """
    pytest.importorskip("textual")
    from comparem2.tui import sample_rows

    one, two = tmp_path / "a" / "batch" / "x.fna", tmp_path / "b" / "batch" / "y.fna"
    for path in (one, two):
        path.parent.mkdir(parents=True)
        path.write_text(">c\nACGT\n")
    sources = [source for _, source, _ in sample_rows(("x", "y"), [one, two])]
    assert sources[0] != sources[1]
    assert str(tmp_path / "a" / "batch") in sources[0]

    # Distinct parent names still get the short form — the long one is for the
    # case that needs it, not for every spread input.
    three = tmp_path / "c" / "other" / "z.fna"
    three.parent.mkdir(parents=True)
    three.write_text(">c\nACGT\n")
    short = sample_rows(("x", "z"), [one, three])
    assert [source for _, source, _ in short] == ["batch/x.fna", "other/z.fna"]


def _locked(workdir: Path) -> Path:
    """A directory holding a lock of the shape Snakemake leaves behind."""
    lock = workdir / ".snakemake" / "locks" / "0.output.lock"
    lock.parent.mkdir(parents=True, exist_ok=True)
    lock.write_text(f"{workdir}/samples/A/seqkit/contigs.tsv\n")
    (workdir / ".comparem2").mkdir(parents=True, exist_ok=True)
    (workdir / ".comparem2" / "Snakefile").write_text("rule all:\n    input: []\n")
    return lock


def test_lock_files_reads_what_snakemake_left(tmp_path):
    """A lock is files under `.snakemake/locks`, and nothing else says so.

    Asked before Snakemake starts, so it cannot be Snakemake's own
    `Persistence.locked` — that needs a built DAG to intersect against.
    """
    assert cli_mod.lock_files(tmp_path) == []
    (tmp_path / ".snakemake" / "locks").mkdir(parents=True)
    # The directory exists during a clean run too; it is the files that lock.
    assert cli_mod.lock_files(tmp_path) == []
    lock = _locked(tmp_path)
    assert cli_mod.lock_files(tmp_path) == [lock]


def test_unlock_reports_instead_of_exiting(tmp_path, monkeypatch):
    """The TUI cannot take a SystemExit, so the shared function returns text.

    `--unlock` turns the same message into one; both paths call this, so they
    cannot disagree about where the Snakefile is or what failure means.
    """
    assert "nothing to unlock" in (cli_mod.unlock(tmp_path) or "")

    _locked(tmp_path)
    seen: dict[str, object] = {}

    def fake_run(cmd, *a, **k):
        seen["cmd"] = cmd
        seen["captured"] = k.get("capture_output")
        return subprocess.CompletedProcess(cmd, 0, "", "")

    monkeypatch.setattr(cli_mod.subprocess, "run", fake_run)
    assert cli_mod.unlock(tmp_path) is None
    assert "--unlock" in seen["cmd"]
    # Inherited stderr scribbles over the Textual display.
    assert seen["captured"] is True

    def failing(cmd, *a, **k):
        return subprocess.CompletedProcess(cmd, 1, "", "IOError: read-only\n")

    monkeypatch.setattr(cli_mod.subprocess, "run", failing)
    assert "read-only" in (cli_mod.unlock(tmp_path) or "")


@pytest.mark.asyncio
async def test_tui_offers_to_unlock_a_locked_directory(tmp_path, monkeypatch):
    """A killed run leaves a lock, and Snakemake then refuses to start.

    The way out was to quit, remember the right `--output` and type a second
    command. It is a keypress now — behind a confirmation, because a lock file
    lists paths and no pid, so nothing here can tell a dead run's lock from a
    live one's.
    """
    pytest.importorskip("textual")
    from textual.widgets import RichLog

    from comparem2 import tui as tui_mod
    from comparem2.tui import ComparemTUI, ConfirmUnlock

    lock = _locked(tmp_path)
    cleared: list[Path] = []

    def fake_unlock(workdir: Path) -> str | None:
        cleared.append(workdir)
        lock.unlink()
        return None

    monkeypatch.setattr(tui_mod, "unlock", fake_unlock)

    app = ComparemTUI([], tmp_path, tmp_path / "db", SAMPLES, 4,
                      selected=["seqkit"])
    async with app.run_test() as pilot:
        log = app.query_one(RichLog)
        assert "locked" in "".join(str(line) for line in log.lines)

        # Refused here rather than several seconds into a run that has already
        # said it is starting up.
        await pilot.press("r")
        assert not app.running
        assert "Not started" in "".join(str(line) for line in log.lines)

        # Cancelling leaves the lock alone.
        await pilot.press("u")
        assert isinstance(app.screen, ConfirmUnlock)
        await pilot.press("n")
        await pilot.pause()
        assert cleared == [] and lock.exists()

        await pilot.press("u")
        assert isinstance(app.screen, ConfirmUnlock)
        await pilot.press("y")
        await pilot.pause()
        # The worker is a thread; wait for it to have done its one subprocess.
        for _ in range(50):
            if cleared:
                break
            await pilot.pause(0.05)
        assert cleared == [tmp_path]
        assert not lock.exists()
        assert not cli_mod.lock_files(tmp_path)


@pytest.mark.asyncio
async def test_tui_toggle_and_dependency_marking():
    pytest.importorskip("textual")
    from comparem2.tui import ComparemTUI

    app = ComparemTUI([], Path("results"), Path("databases"), SAMPLES, 4)
    async with app.run_test() as pilot:
        await pilot.press("n")
        assert app.selected == set()
        await pilot.press("a")
        await pilot.press("space")  # toggle the row under the cursor off
        assert len(app.selected) == len(CATALOGUE) - 1


def test_tui_does_not_override_textual_reserved_names():
    """Regression: `on_event` is Textual's internal dispatch.

    Overriding it swallowed every framework message and the app died with
    ScreenStackError on the first keypress.
    """
    pytest.importorskip("textual")
    from textual.app import App

    from comparem2.tui import ComparemTUI

    for name in ("on_event", "on_mount", "compose"):
        overridden = ComparemTUI.__dict__.get(name)
        if overridden is not None:
            assert name != "on_event", "on_event is reserved by Textual"
        assert hasattr(App, "on_event")


def test_tui_selection_marks_are_not_rich_markup():
    """Regression: the marks were `[x]`, `[+]` and `[ ]`, and drew as nothing.

    A DataTable cell given a `str` is parsed as Rich markup, and `[x]` is a tag
    rather than text. The selection column was blank — in an interface whose
    whole job is showing what is selected.
    """
    from comparem2.tui import MARK_DEP, MARK_OFF, MARK_ON

    marks = (MARK_ON, MARK_DEP, MARK_OFF)
    for mark in marks:
        assert "[" not in mark and "]" not in mark, f"{mark!r} parses as markup"
    assert len(set(marks)) == 3, "the three states must be distinguishable"


def test_tui_states_are_distinct_symbols():
    """The state symbols are dict keys. Two states spelled the same glyph would
    merge silently — `already run` and `done` are the pair that invites it."""
    from comparem2 import tui as tui_mod

    states = (tui_mod.PENDING, tui_mod.RUNNING, tui_mod.DONE, tui_mod.FAILED,
              tui_mod.SKIPPED, tui_mod.NOT_RUN, tui_mod.EXISTS, tui_mod.PARTIAL)
    assert len(set(states)) == len(states)
    assert set(tui_mod.LABEL) == set(states), "every state needs a label"
    assert len(set(tui_mod.LABEL.values())) == len(states)


@pytest.mark.asyncio
async def test_tui_rows_reflect_the_seeded_selection_at_startup():
    """`on_mount` refreshed the cost line but not the rows.

    With the selection seeded from `--until`, eleven rows claimed to be
    `pending` when they were not selected at all.
    """
    pytest.importorskip("textual")
    from textual.widgets import DataTable

    from comparem2.tui import MARK_OFF, MARK_ON, ComparemTUI

    app = ComparemTUI([], Path("results"), Path("databases"), SAMPLES, 4,
                      selected=["mashtree"])
    async with app.run_test():
        table = app.query_one(DataTable)
        assert table.get_cell("mashtree", "sel") == MARK_ON
        assert table.get_cell("gtdbtk", "sel") == MARK_OFF
        assert table.get_cell("gtdbtk", "status") == "not selected"


def test_prepare_writes_the_snakefile_and_every_env_file(tmp_path):
    """One entry point for both the CLI and the TUI.

    Writing the Snakefile without the env files is a silent failure: the
    Snakefile parses, the DAG builds, the job runs, and Snakemake dies
    afterwards inside its metadata bookkeeping.
    """
    from comparem2.snakefile import prepare, render_envs

    snakefile = prepare(CATALOGUE, ["checkm2"], tmp_path, tmp_path / "db", SAMPLES)

    assert snakefile == tmp_path / ".comparem2" / "Snakefile"
    assert "rule checkm2:" in snakefile.read_text()
    written = {p.name for p in (tmp_path / ".comparem2" / "envs").iterdir()}
    assert written == set(render_envs(CATALOGUE, ["checkm2"]))
    # checkm2 is the one isolated tool, so its rule carries a `conda:`
    # directive and this file is not optional.
    assert "checkm2.yaml" in written


@pytest.mark.asyncio
async def test_tui_writes_envs_and_withholds_the_report_when_nothing_ran(
        tmp_path, monkeypatch):
    """Regression, found on thylakoid: two defects in one run.

    The TUI built the Snakefile itself instead of calling prepare(), so no env
    file was written and checkm2's `conda:` directive pointed at nothing —
    Snakemake aborted the whole workflow, not the job. It then printed a green
    "Report:" line for a run that had produced no output at all.
    """
    pytest.importorskip("textual")
    from comparem2 import tui as tui_mod

    reports: list[object] = []
    monkeypatch.setattr(tui_mod, "run", lambda *a, **k: iter(
        [tui_mod.Event("job_error", rule="checkm2", message="boom")]))
    monkeypatch.setattr(tui_mod, "render_report",
                        lambda *a, **k: reports.append(a) or Path("report.html"))

    app = tui_mod.ComparemTUI([], tmp_path, tmp_path / "db", SAMPLES, 4,
                              selected=["checkm2"])
    async with app.run_test() as pilot:
        await pilot.press("r")
        await app.workers.wait_for_complete()
        await pilot.pause()
        assert app.state["checkm2"] == tui_mod.FAILED

    assert (tmp_path / ".comparem2" / "envs" / "checkm2.yaml").exists()
    assert reports == [], "a run that produced nothing must not claim a report"


@pytest.mark.asyncio
async def test_tui_quit_mid_run_does_not_wait_for_the_next_event(tmp_path, monkeypatch):
    """`y` and `s` act on the keypress, not on Snakemake's next event.

    On thylakoid on 2026-10-12 the worker sat in the event stream until the
    running bakta finished: 58 s to stop under `s`, nearly four minutes of a
    held terminal under `y`, and a new job started under both. Quitting now
    tells Snakemake to schedule nothing further and ends the stream at once.
    """
    pytest.importorskip("textual")
    import asyncio
    import time

    from comparem2 import tui as tui_mod

    told = []
    monkeypatch.setattr(tui_mod, "stop_scheduling", lambda: told.append(True) or True)

    def quiet_run(*a, stop=None, **k):
        yield tui_mod.Event("job_started", rule="bakta")
        # A job that runs for minutes says nothing until it ends.
        for _ in range(100):
            if stop is not None and stop.is_set():
                return
            time.sleep(0.05)
        yield tui_mod.Event("job_finished", rule="bakta")

    monkeypatch.setattr(tui_mod, "run", quiet_run)
    app = tui_mod.ComparemTUI([], tmp_path, tmp_path / "db", SAMPLES, 4,
                              selected=["bakta"])
    async with app.run_test() as pilot:
        await pilot.press("r")
        for _ in range(100):
            if app.state["bakta"] == tui_mod.RUNNING:
                break
            await pilot.pause(0.02)
        await pilot.press("q")
        await pilot.press("y")
        await asyncio.wait_for(app.workers.wait_for_complete(), 1.5)

    assert app.left_mid_run and not app.stop_requested
    assert told == [True]


@pytest.mark.asyncio
async def test_tui_remembers_whether_its_last_run_failed(tmp_path, monkeypatch):
    """The exit status comes from here, so a failed run cannot exit 0.

    `--until seqkit --set seqkit--bogus-flag=1` under `--tui` on 2026-10-12
    said "Nothing ran. Failed: seqkit." and then exited 0, where the same
    command without `--tui` exits 1.
    """
    pytest.importorskip("textual")
    from comparem2 import tui as tui_mod

    monkeypatch.setattr(tui_mod, "render_report", lambda *a, **k: Path("report.html"))
    outcomes = {}
    for name, events in (("failed", [tui_mod.Event("job_error", rule="seqkit",
                                                   message="unknown flag")]),
                         ("done", [tui_mod.Event("job_finished", rule="seqkit")])):
        monkeypatch.setattr(tui_mod, "run", lambda *a, _e=events, **k: iter(_e))
        app = tui_mod.ComparemTUI([], tmp_path, tmp_path / "db", SAMPLES, 4,
                                  selected=["seqkit"])
        async with app.run_test() as pilot:
            await pilot.press("r")
            await app.workers.wait_for_complete()
            await pilot.pause()
        outcomes[name] = app.failed

    assert outcomes == {"failed": True, "done": False}


def test_tui_exit_status_says_how_the_session_ended():
    """1 for a failed run, as the command line gives; 130 for leaving one
    mid-run, which is what an interrupted command-line run returns."""
    pytest.importorskip("textual")
    from comparem2.tui import exit_status

    assert exit_status(left_mid_run=False, failed=False, return_code=0) == 0
    assert exit_status(left_mid_run=False, failed=True, return_code=0) == 1
    assert exit_status(left_mid_run=True, failed=False, return_code=0) == 130
    # Textual's own code for a crashed app wins over the run's.
    assert exit_status(left_mid_run=False, failed=False, return_code=1) == 1


def test_cli_returns_the_interfaces_exit_status(monkeypatch, tmp_path):
    pytest.importorskip("textual")
    from comparem2 import tui as tui_mod

    monkeypatch.setattr(cli_mod.shutil, "which", lambda exe: "/usr/bin/conda")
    monkeypatch.setattr(tui_mod, "launch", lambda *a, **k: 1)
    (tmp_path / "a.fna").write_text(">c\nACGT\n")
    assert cli_mod.main([str(tmp_path / "a.fna"), "-o", str(tmp_path / "out"),
                         "--tui"]) == 1


def test_tui_refuses_a_snakemake_too_old_to_follow_a_run(monkeypatch, tmp_path):
    """Before 9.14.0 a log record does not say which event it is.

    `snakemake.logging.get_event` arrived in 9.14.0 (9.13.7 has none), and
    without it the runner drops every record: on 9.0–9.13 a run under `--tui`
    showed no job at all and ended "Nothing ran". The recipe allows `>=9`, so
    the interface says so instead of drawing an empty run. The command line is
    unaffected and still runs.
    """
    pytest.importorskip("snakemake")
    pytest.importorskip("textual")
    import importlib.metadata

    import snakemake.logging

    from comparem2 import tui as tui_mod

    monkeypatch.delattr(snakemake.logging, "get_event")
    monkeypatch.setattr(cli_mod.shutil, "which", lambda exe: "/usr/bin/conda")
    launched = []
    monkeypatch.setattr(tui_mod, "launch", lambda *a, **k: launched.append(a) or 0)
    (tmp_path / "a.fna").write_text(">c\nACGT\n")

    with pytest.raises(SystemExit) as excinfo:
        cli_mod.main([str(tmp_path / "a.fna"), "-o", str(tmp_path / "out"), "--tui"])
    said = str(excinfo.value)
    assert "9.14.0" in said and importlib.metadata.version("snakemake") in said
    assert launched == []


@pytest.mark.asyncio
async def test_tui_settles_every_tool_to_a_terminal_state(tmp_path, monkeypatch):
    """A tool that never started is `not run`, not `pending` for ever.

    Twelve rows reading `pending` after the workflow had already aborted made
    total failure look like a run still in progress.
    """
    pytest.importorskip("textual")
    from comparem2 import tui as tui_mod

    monkeypatch.setattr(tui_mod, "run", lambda *a, **k: iter(
        [tui_mod.Event("job_finished", rule="mashtree")]))
    monkeypatch.setattr(tui_mod, "render_report", lambda *a, **k: Path("report.html"))

    app = tui_mod.ComparemTUI([], tmp_path, tmp_path / "db", SAMPLES, 4,
                              selected=["mashtree", "treecluster"])
    async with app.run_test() as pilot:
        await pilot.press("r")
        await app.workers.wait_for_complete()
        await pilot.pause()
        assert app.state["mashtree"] == tui_mod.DONE
        assert app.state["treecluster"] == tui_mod.NOT_RUN


@pytest.mark.asyncio
async def test_tui_end_of_run_walks_the_outputs_once_off_the_ui_thread(
        tmp_path, monkeypatch):
    """`settle`, `any_outputs_exist` and `render_report` share one walk.

    Each used to read every declared output for itself, three walks in a row,
    and `settle`'s on the UI thread — which on a few hundred genomes over a
    network filesystem is the case where the spinner freezes.
    """
    pytest.importorskip("textual")
    import threading
    from comparem2 import tools as tools_mod
    from comparem2 import tui as tui_mod

    # Something on disk, so the run has a report to render.
    tool = CATALOGUE["mashtree"]
    for out in tool.outputs(Context(tmp_path, tmp_path / "db", 1, SAMPLES)):
        Path(out).parent.mkdir(parents=True, exist_ok=True)
        Path(out).write_text("")

    walked: list[str] = []
    real = tools_mod.completion

    def counting(tool, *a, **k):
        if threading.current_thread() is not threading.main_thread():
            walked.append(tool.name)
        return real(tool, *a, **k)

    monkeypatch.setattr(tools_mod, "completion", counting)
    reports: list[dict] = []
    monkeypatch.setattr(tui_mod, "run", lambda *a, **k: iter(
        [tui_mod.Event("job_finished", rule="mashtree")]))
    monkeypatch.setattr(tui_mod, "render_report",
                        lambda *a, **k: reports.append(k) or Path("report.html"))

    app = tui_mod.ComparemTUI([], tmp_path, tmp_path / "db", SAMPLES, 4,
                              selected=["mashtree"])
    async with app.run_test() as pilot:
        walked.clear()   # the opening scan and the one on `r` are not the end
        await pilot.press("r")
        await app.workers.wait_for_complete()
        await pilot.pause()

    assert sorted(walked) == sorted(t.name for t in CATALOGUE), \
        "one walk of every tool, in the worker"
    assert len(reports) == 1 and set(reports[0]["found"]) >= {"mashtree"}


def test_report_and_any_outputs_exist_take_a_walk_already_made(tmp_path, monkeypatch):
    """Handed a `completions()` map, neither reads the directory again."""
    from comparem2 import tools as tools_mod
    from comparem2.cli import any_outputs_exist
    from comparem2.tools import completions

    found = completions(CATALOGUE, ["seqkit"], tmp_path, Path("db"), SAMPLES)

    def refuse(*a, **k):
        raise AssertionError("walked the output tree a second time")

    monkeypatch.setattr(tools_mod, "completion", refuse)
    assert not any_outputs_exist(["seqkit"], tmp_path, Path("db"), SAMPLES, found)
    assert render_report(CATALOGUE, ["seqkit"], tmp_path, Path("db"), SAMPLES,
                         found=found).exists()


@pytest.mark.asyncio
async def test_tui_seeds_its_selection_from_until():
    """`--tui --until mashtree` must not open with gtdbtk's 60.8 GB armed.

    The TUI ignored `--until` and selected the whole catalogue, which put a
    141.4 GB download — the r226 figure at the time — one keypress away for a
    user who had asked for one tool.
    """
    pytest.importorskip("textual")
    from comparem2.tui import ComparemTUI

    app = ComparemTUI([], Path("results"), Path("databases"), SAMPLES, 4,
                      selected=["mashtree"])
    async with app.run_test():
        assert app.selected == {"mashtree"}
        assert "1 tool selected" in app.cost_text
        assert "no databases" in app.cost_text


@pytest.mark.asyncio
async def test_tui_cursor_is_visible_on_an_eight_colour_terminal():
    """Regression: the selected command in the palette could not be seen.

    tmux ships `default-terminal screen`, an eight-colour TERM, so a run inside
    tmux over SSH is the normal case. Textual's blurred cursor is $primary at
    30% alpha: #0178D44C over #1E1E1E is #153854, which downgrades to ANSI 8
    against a surface on ANSI 0, and `block-cursor-blurred-text-style` is
    `none` — nothing left to tell them apart. The command palette is where it
    showed, because its list is `can_focus=False` and therefore always drawn
    blurred.

    Two properties are asserted, and the first is the one that generalises: an
    opaque pair cannot blend into what is behind it, and `reverse` is an SGR
    attribute rather than a colour, so it survives a colour system that has
    thrown the colours away.
    """
    pytest.importorskip("textual")
    from rich.color import Color
    from textual.widgets import DataTable

    from comparem2.tui import ComparemTUI

    def visible(widget, component: str) -> None:
        opaque = widget.get_component_styles(component).background.a
        assert opaque == 1, f"{component} is translucent: it blends into the surface"
        style = widget.get_component_rich_style(component)
        assert style.reverse, f"{component} needs an attribute, not only a colour"
        assert style.color is not None and style.bgcolor is not None
        slots = {Color.parse(style.color.name).downgrade(1).number,
                 Color.parse(style.bgcolor.name).downgrade(1).number}
        assert len(slots) == 2, f"{component} is one ANSI slot at eight colours"

    app = ComparemTUI([], Path("results"), Path("databases"), SAMPLES, 4)
    async with app.run_test() as pilot:
        await pilot.pause()
        visible(app.query_one(DataTable), "datatable--cursor")

        app.action_command_palette()
        for _ in range(8):
            await pilot.pause()
        lists = list(app.screen.query("OptionList"))
        assert lists, "the palette should be showing a command list"
        for widget in lists:
            visible(widget, "option-list--option-highlighted")
        app.pop_screen()
        await pilot.pause()


def test_quit_dialog_says_what_happens_to_the_jobs():
    """The question on the way out is not "are you sure" but "what happens to
    the run" — and the answer differs by where the jobs are."""
    pytest.importorskip("textual")
    from comparem2.tui import ConfirmQuit

    idle = ConfirmQuit(False, 0, None).text()
    assert "Nothing is running" in idle
    assert "keep running" not in idle, "nothing to warn about when nothing runs"

    local = ConfirmQuit(True, 2, None).text()
    assert "2 jobs running" in local
    assert "not killed on the way out" in local
    assert "No report is written" in local
    assert "leaves the output directory locked" in local, "y: the lock outlives the process"
    assert "releases it" in local, "s: and departure() releases it"

    queued = ConfirmQuit(True, 2, "slurm").text()
    assert "profile slurm" in queued
    assert "2 jobs started" in queued, "a queue holds more than it has started"
    assert "keep running" in queued
    assert "queued jobs" in queued

    # A first run solves six conda environments before anything starts, and
    # "0 jobs running" would read as nothing to lose at exactly that moment.
    early = ConfirmQuit(True, 0, None).text()
    assert "no job has started yet" in early


@pytest.mark.asyncio
async def test_quit_dialog_counts_jobs_not_rows(tmp_path):
    """Four bakta jobs are one row and four jobs.

    On GenomeDK on 2026-11-08, with four bakta jobs running through SLURM, the
    dialog deciding whether to cancel them said "1 job started": it counted
    rows in the `running` state.
    """
    pytest.importorskip("textual")
    from comparem2 import tui as tui_mod

    app = tui_mod.ComparemTUI([], tmp_path, tmp_path / "db", SAMPLES, 4,
                              selected=["bakta"], profile="slurm")
    async with app.run_test() as pilot:
        app.running = True
        for jobid in (1, 2, 3, 4):
            app.apply_event(tui_mod.Event("job_started", rule="bakta", jobid=jobid))
        app.apply_event(tui_mod.Event("job_finished", rule="bakta", jobid=2))
        await app.action_quit()
        await pilot.pause()
        assert "3 jobs started" in app.screen.text()


def test_quit_dialog_names_a_running_download():
    """A fetch is the one job the queue sentence is false of.

    Under a profile the dialog tells the user their jobs survive because they
    are in a queue. The four `download_*` rules are `localrules`, so they run
    on the machine the interface is on — which is why `departure()` calls
    `stop_local()` under a profile too, and why `s` is the key that acts on
    them.
    """
    pytest.importorskip("textual")
    from comparem2.tui import ConfirmQuit

    queued = ConfirmQuit(True, 3, "slurm", downloads=1).text()
    assert "A database download is in progress" in queued
    assert "rather than in the queue" in queued

    local = ConfirmQuit(True, 2, None, downloads=2).text()
    assert "2 database downloads are in progress" in local
    # No queue to contrast with, so the sentence about one is not offered.
    assert "rather than in the queue" not in local

    # And it stays out of the way when there is no download to mention.
    assert "database download" not in ConfirmQuit(True, 2, "slurm").text()


def test_database_rule_name_has_one_definition():
    """`Database.rule` is the string a download event carries back.

    The generator and the interface have to agree on it, and a drift is
    invisible from either side: the Snakefile still runs, and the TUI just
    stops finding the row — which is exactly the bug this fixes, in a second
    form.
    """
    assert {db.rule for db in CATALOGUE.databases(None)} == {
        "download_checkm2", "download_gtdb", "download_bakta_light",
        "download_amrfinder"}
    text = render(CATALOGUE, None, Path("/res"), Path("/db"), SAMPLES)
    for db in CATALOGUE.databases(None):
        assert f"rule {db.rule}:" in text


@pytest.mark.asyncio
async def test_tui_shows_a_running_database_download(tmp_path):
    """Regression: a 60.8 GB GTDB fetch was invisible in three places.

    `self.state` was keyed by the fourteen tools, so `mark()` looked up
    `download_gtdb`, missed on both its lookups and returned silently. The
    table had no row to update, the activity line said "no job running —
    waiting on Snakemake", and the quit dialog counted zero jobs and offered
    "no job has started yet" over the longest job the pipeline has.
    """
    pytest.importorskip("textual")
    from textual.widgets import DataTable

    from comparem2 import tui as tui_mod

    app = tui_mod.ComparemTUI([], tmp_path, tmp_path / "db", SAMPLES, 4,
                              selected=["gtdbtk"])
    async with app.run_test():
        table = app.query_one(DataTable)
        app.started_at = tui_mod.monotonic()
        app.running = True

        app.apply_event(tui_mod.Event("job_started", rule="download_gtdb"))
        assert app.state["download_gtdb"] == tui_mod.RUNNING
        assert table.get_cell("download_gtdb", "status") == "downloading"
        # The line the complaint was about.
        assert "download_gtdb" in app.activity_text()
        assert tui_mod.WAITING not in app.activity_text()
        # And the count the quit dialog is built from.
        assert sum(1 for n in app.row_order
                   if app.state.get(n) == tui_mod.RUNNING) == 1

        app.apply_event(tui_mod.Event("job_finished", rule="download_gtdb"))
        assert table.get_cell("download_gtdb", "status") == "downloaded"
        assert tui_mod.WAITING in app.activity_text()


@pytest.mark.asyncio
async def test_tui_cost_line_ignores_databases_already_here(tmp_path):
    """Announcing 62.5 GB before a run that downloads nothing.

    `cli.py` fixed this once — "how 'databases: 143.2 GB' came to be printed
    before a run that downloaded nothing at all" — and the TUI's own cost line
    kept totalling every database the selection needs. The arbiter is the same
    `ready_path` the download rule declares as its output.
    """
    pytest.importorskip("textual")
    from comparem2 import tui as tui_mod

    db = tmp_path / "db"
    app = tui_mod.ComparemTUI([], tmp_path, db, SAMPLES, 4, selected=["gtdbtk"])
    async with app.run_test():
        assert "60.8 GB" in app.cost_text

    # Now put it on disk, at the path the rule would have written.
    ready = CATALOGUE["gtdbtk"].database.ready_path(db)
    ready.parent.mkdir(parents=True)
    ready.touch()
    app = tui_mod.ComparemTUI([], tmp_path, db, SAMPLES, 4, selected=["gtdbtk"])
    async with app.run_test():
        assert "60.8 GB" not in app.cost_text
        # Not the same statement as "this selection needs no databases".
        assert "none — all present" in app.cost_text
        assert "no databases" not in app.cost_text


@pytest.mark.asyncio
async def test_tui_database_row_says_whether_the_selection_needs_it(tmp_path):
    """A database no selected tool needs must not read `to download`.

    That is a promise nothing in the DAG keeps, and the tool rows already say
    `not selected` from the same position. What is on disk is still reported
    either way, for the reason the tool rows are: `not needed` over a database
    that is sitting right there reads as missing.
    """
    pytest.importorskip("textual")
    from textual.widgets import DataTable

    from comparem2 import tui as tui_mod

    db = tmp_path / "db"
    have = [d for d in CATALOGUE.databases(None) if d.name == "bakta-light"][0]
    have.ready_path(db).parent.mkdir(parents=True)
    have.ready_path(db).touch()

    app = tui_mod.ComparemTUI([], tmp_path, db, SAMPLES, 4, selected=["gtdbtk"])
    async with app.run_test():
        table = app.query_one(DataTable)
        assert table.get_cell("download_gtdb", "status") == "to download"
        assert table.get_cell("download_gtdb", "sel") == tui_mod.MARK_DEP
        # Wanted by nothing selected, and not here.
        assert table.get_cell("download_checkm2", "status") == "not needed"
        assert table.get_cell("download_checkm2", "sel") == tui_mod.MARK_NONE
        # Wanted by nothing selected, but here — the disk still gets reported.
        assert table.get_cell("download_bakta_light", "status") == "present"


@pytest.mark.asyncio
async def test_tui_cost_line_moves_when_a_run_fetches_a_database(tmp_path):
    """`refresh_cost` hangs off `sync_table`, which only the selection keys
    reach — so the line sat at 60.8 GB after the session that downloaded it."""
    pytest.importorskip("textual")
    from comparem2 import tui as tui_mod

    db = tmp_path / "db"
    app = tui_mod.ComparemTUI([], tmp_path, db, SAMPLES, 4, selected=["gtdbtk"])
    async with app.run_test():
        assert "60.8 GB" in app.cost_text
        # What the download rule writes.
        ready = CATALOGUE["gtdbtk"].database.ready_path(db)
        ready.parent.mkdir(parents=True)
        ready.touch()
        app.settle(["gtdbtk"])
        assert "60.8 GB" not in app.cost_text
        assert "none — all present" in app.cost_text
        # And the end of a run must not re-label a database it never touched.
        # Seen in a real terminal: checkm2's row flipped from `not needed` to
        # `to download` the moment the run finished.
        table = app.query_one(tui_mod.DataTable)
        assert table.get_cell("download_checkm2", "status") == "not needed"


@pytest.mark.asyncio
async def test_tui_database_rows_are_not_selectable(tmp_path):
    """Nothing chooses to download GTDB; gtdbtk chooses it by needing it.

    And the row must not fall through into `self.selected`: an unknown name
    there makes the next `closure()` raise `KeyError: unknown tool`, which in
    a Textual worker is a traceback over the interface.
    """
    pytest.importorskip("textual")
    from textual.widgets import DataTable

    from comparem2 import tui as tui_mod

    app = tui_mod.ComparemTUI([], tmp_path, tmp_path / "db", SAMPLES, 4)
    async with app.run_test() as pilot:
        table = app.query_one(DataTable)
        # `a` selects the tools, and stops there.
        await pilot.press("a")
        assert app.selected == {t.name for t in CATALOGUE}

        table.cursor_coordinate = table.cursor_coordinate.__class__(
            len(CATALOGUE) + 1, 0)   # a database row
        assert app._row_key().startswith("download_")
        await pilot.press("space")
        assert app.selected == {t.name for t in CATALOGUE}, \
            "a database must not land in the selection"

        # The tool rows still toggle — the guard is not a blanket refusal.
        table.cursor_coordinate = table.cursor_coordinate.__class__(0, 0)
        first = CATALOGUE[[t.name for t in CATALOGUE][0]].name
        await pilot.press("space")
        assert first not in app.selected

        # `checkm2` names both a tool and a database, which is why the cursor
        # reads the row key rather than the text in the Tool column.
        keys = [r.key.value for r in table.ordered_rows]
        assert len(keys) == len(set(keys))
        assert "checkm2" in keys and "download_checkm2" in keys


@pytest.mark.asyncio
async def test_tui_asks_before_quitting_and_staying_keeps_it_open():
    """`q` used to exit without a word, leaving a queue nobody would collect."""
    pytest.importorskip("textual")
    from comparem2.tui import ComparemTUI, ConfirmQuit

    app = ComparemTUI([], Path("results"), Path("databases"), SAMPLES, 4)
    async with app.run_test() as pilot:
        await pilot.press("q")
        await pilot.pause()
        assert isinstance(app.screen, ConfirmQuit)
        await pilot.press("n")
        await pilot.pause()
        assert not isinstance(app.screen, ConfirmQuit)
        assert not app.left_mid_run and not app.stop_requested
        # `s` with nothing running gets out without asking anyone to go
        # looking for processes that were never there.
        await pilot.press("q")
        await pilot.pause()
        await pilot.press("s")
        await pilot.pause()
    assert not app.left_mid_run and not app.stop_requested


@pytest.mark.asyncio
async def test_tui_records_a_request_to_stop_the_jobs():
    """The decision is recorded, not acted on: `self.running` is cleared by the
    worker thread as the app comes down, so reading it afterwards is a race."""
    pytest.importorskip("textual")
    from comparem2.tui import ComparemTUI

    app = ComparemTUI([], Path("results"), Path("databases"), SAMPLES, 4,
                      profile="slurm")
    async with app.run_test() as pilot:
        app.running = True
        await pilot.press("q")
        await pilot.pause()
        assert "keep running" in app.screen.text()
        await pilot.press("s")
        await pilot.pause()
    assert app.left_mid_run and app.stop_requested


def test_departure_is_silent_unless_a_run_was_going():
    from comparem2.tui import departure

    assert departure(False, False, None, None, Path("out")) == []
    assert departure(False, True, "slurm", "abc-123", Path("out")) == []


def test_departure_hands_over_the_handle_on_a_queue_it_leaves_running():
    """A frontend that walked away from a queue is the case this interface
    cannot help with later, so the two commands that can go on screen."""
    from comparem2.tui import departure

    text = "\n".join(departure(True, False, "slurm", "abc-123", Path("out")))
    assert "stay in the queue" in text
    assert "squeue --name abc-123" in text
    assert "scancel --name abc-123" in text
    assert "--unlock --output out" in text

    local = "\n".join(departure(True, False, None, None, Path("out")))
    assert "keep running unattended" in local
    assert "scancel" not in local


def test_departure_cancels_the_queue_and_the_local_tree(monkeypatch):
    """Both, under a profile: the analyses are jobs, but the four database
    downloads are localrules and run on the login node as children of this
    process — a 60.8 GB GTDB fetch among them."""
    from comparem2 import cancel as cancel_mod
    from comparem2.tui import departure

    calls = {}

    def fake_slurm(run_uuid, user=None):
        calls["slurm"] = run_uuid
        return "cancelled the queue"

    def fake_local(pid=None, grace=3.0):
        calls["local"] = True
        return "stopped the tree"

    monkeypatch.setattr(cancel_mod, "stop_slurm", fake_slurm)
    monkeypatch.setattr(cancel_mod, "stop_local", fake_local)

    text = "\n".join(departure(True, True, "slurm", "abc-123", Path("out")))
    assert calls == {"slurm": "abc-123", "local": True}
    assert "cancelled the queue" in text and "stopped the tree" in text

    calls.clear()
    text = "\n".join(departure(True, True, None, None, Path("out")))
    assert calls == {"local": True}, "no profile, no queue to cancel"


def test_departure_only_claims_a_lock_it_can_see(monkeypatch, tmp_path):
    """Stopping the tree usually takes the lock with it, and then the line is
    false — measured 3 of 3 on thylakoid, quitting a 250-assembly run with `s`,
    which printed `still locked` over a directory holding no lock files. The
    `y` branch keeps saying it unconditionally, because that run is still alive
    and still holding one."""
    from comparem2 import cancel as cancel_mod
    from comparem2.tui import departure

    monkeypatch.setattr(cancel_mod, "stop_local", lambda *a, **k: "stopped the tree")

    stopped = "\n".join(departure(True, True, None, None, tmp_path))
    assert "stopped the tree" in stopped
    assert "still locked" not in stopped

    # Left going, so the lock is genuinely held whatever the disk says now.
    _locked(tmp_path)
    assert "still locked" in "\n".join(departure(True, False, None, None, tmp_path))


def test_departure_releases_the_lock_a_stop_leaves_behind(monkeypatch, tmp_path):
    """Under `s` a surviving lock is stale, so it is released, not reported.

    On GenomeDK on 2026-11-08 every `s` under SLURM left the lock: Snakemake
    learns its jobs are gone at its next queue poll, after `SETTLE`, and the
    process then exits. Only if releasing it fails is the user sent to
    `--unlock`.
    """
    from comparem2 import cancel as cancel_mod
    from comparem2 import tui as tui_mod
    from comparem2.tui import departure

    monkeypatch.setattr(cancel_mod, "stop_local", lambda *a, **k: "stopped the tree")
    monkeypatch.setattr(cancel_mod, "stop_slurm", lambda *a, **k: "cancelled the queue")
    monkeypatch.setattr(tui_mod, "snakemake_alive", lambda wait=0: False)

    def release(workdir):
        for lock in tui_mod.lock_files(workdir):
            lock.unlink()

    _locked(tmp_path)
    monkeypatch.setattr(tui_mod, "unlock", release)
    text = "\n".join(departure(True, True, "slurm", "abc-123", tmp_path))
    assert "Released the output directory's lock." in text
    assert "still locked" not in text
    assert not tui_mod.lock_files(tmp_path)

    _locked(tmp_path)
    monkeypatch.setattr(tui_mod, "unlock", lambda workdir: "snakemake said no")
    text = "\n".join(departure(True, True, "slurm", "abc-123", tmp_path))
    assert "still locked" in text and "--unlock" in text


def test_departure_will_not_guess_at_job_ids(monkeypatch):
    """No run id means nothing was submitted yet, or the executor is
    cluster-generic and has no equivalent handle. Either way, saying so beats
    cancelling something else."""
    from comparem2 import cancel as cancel_mod
    from comparem2.tui import departure

    monkeypatch.setattr(cancel_mod, "stop_local",
                        lambda pid=None, grace=3.0: "stopped the tree")
    monkeypatch.setattr(cancel_mod, "stop_slurm",
                        lambda *a, **k: pytest.fail("cancelled without an id"))

    text = "\n".join(departure(True, True, "slurm", None, Path("out")))
    assert "No SLURM run id" in text
    assert "squeue -u $USER" in text


def test_runner_learns_the_name_a_queue_can_be_cancelled_by():
    """The SLURM plugin submits every job as `--job-name <run_uuid>` in order
    to make `--name`-based cancellation possible, and announces the id in a
    plain info line with no structured event attached to it."""
    import logging

    from comparem2.runner import SLURM_RUN_ID, _Capture

    seen = []
    capture = _Capture(seen.append)
    for message in (f"{SLURM_RUN_ID} 4f1c9a02-dead-beef", "Nothing to do."):
        capture.emit(logging.LogRecord("snakemake.logging", logging.INFO, "", 0,
                                       message, None, None))
    assert [event.kind for event in seen] == ["slurm_run_id"]
    assert seen[0].message == "4f1c9a02-dead-beef"


def test_stop_local_says_so_when_the_process_table_cannot_be_read(monkeypatch):
    """A `ps` that exits non-zero is not an empty machine. `subprocess.run`
    does not raise on a non-zero exit, so without the returncode check this
    read as "no job processes were running" — told to a user who had just
    asked to stop them, with every tool still going."""
    from comparem2 import cancel as cancel_mod

    class Refused:
        returncode = 1
        stdout = ""

    monkeypatch.setattr(cancel_mod.subprocess, "run", lambda *a, **k: Refused())
    assert cancel_mod.descendants(1) is None
    note = cancel_mod.stop_local(pid=1, grace=0)
    assert "could not be read" in note
    assert "No job processes were running" not in note


def test_stop_local_counts_the_union_of_both_scans(monkeypatch):
    """The SIGTERM pass and the SIGKILL re-scan see different sets: a job
    Snakemake starts during the grace period is in the second only. Counting
    the first alone reported "Stopped 0 job processes (2 needed SIGKILL)",
    which says two contradictory things about one run."""
    import signal as signal_mod

    from comparem2 import cancel as cancel_mod

    scans = iter([[11, 12], [21, 22]])
    monkeypatch.setattr(cancel_mod, "descendants", lambda pid: next(scans))

    def gone_then_killed(pid, sig):
        if sig == signal_mod.SIGTERM:
            raise ProcessLookupError  # exited between listing and signalling
    monkeypatch.setattr(cancel_mod.os, "kill", gone_then_killed)

    note = cancel_mod.stop_local(pid=1, grace=0)
    assert note == "Stopped 2 job processes (2 needed SIGKILL)."


def test_stop_local_signals_the_tree_and_not_its_root():
    """A tool runs under a `conda run` wrapper under a spawned Snakemake, so
    the descendants are what has to be signalled — and only they. Killing the
    process it was handed would, here, be killing the test runner."""
    import time

    from comparem2.cancel import descendants, stop_local

    parent = subprocess.Popen(
        [sys.executable, "-c",
         "import subprocess, sys, time; "
         "subprocess.Popen([sys.executable, '-c', 'import time; time.sleep(30)']); "
         "time.sleep(30)"])
    try:
        deadline = time.monotonic() + 10
        found = []
        while time.monotonic() < deadline:
            found = descendants(parent.pid)
            if found:
                break
            time.sleep(0.05)
        assert found, "the grandchild never appeared"

        note = stop_local(pid=parent.pid, grace=0.3)
        assert "Stopped 1 job process" in note
        assert parent.poll() is None, "the root of the tree must survive"
        assert not descendants(parent.pid)
    finally:
        parent.kill()
        parent.wait(timeout=5)


def test_descendants_omits_a_process_that_exited_but_was_not_reaped():
    """A process that has exited keeps its place in the process table until its
    parent collects it, and here the parent is asleep and never will. Nothing
    can be done to a zombie — SIGKILL at one returns successfully and changes
    nothing — so it is not a job process to stop, and counting it made a
    cancelled run claim a SIGTERM that had worked "needed SIGKILL".

    This is the shape that turned CI red on 2026-09-07 while the suite passed
    on macOS: the walk read `pgrep -P`, which lists a zombie on Linux and not
    on macOS. `ps` lists it on both, so this now bites on both."""
    import signal
    import time

    from comparem2.cancel import descendants

    parent = subprocess.Popen(
        [sys.executable, "-c",
         "import subprocess, sys, time; "
         "child = subprocess.Popen([sys.executable, '-c', 'import time; time.sleep(30)']); "
         "print(child.pid, flush=True); "
         "time.sleep(30)"],
        stdout=subprocess.PIPE, text=True)
    try:
        child = int(parent.stdout.readline())
        deadline = time.monotonic() + 10
        while time.monotonic() < deadline and child not in descendants(parent.pid):
            time.sleep(0.05)
        assert child in descendants(parent.pid), "the child never appeared"

        os.kill(child, signal.SIGTERM)
        deadline = time.monotonic() + 10
        while time.monotonic() < deadline and descendants(parent.pid):
            time.sleep(0.05)
        assert not descendants(parent.pid), "the exited child is still counted"
        # And it really is the unreaped case rather than a table that moved on:
        # the pid is still there, held by a parent that has not waited on it.
        listing = subprocess.run(["ps", "-o", "stat=", "-p", str(child)],
                                 capture_output=True, text=True)
        assert listing.stdout.strip().startswith("Z"), listing.stdout
    finally:
        parent.kill()
        parent.wait(timeout=5)


# --- what already ran ----------------------------------------------

def _wrote(root: Path, *parts: str) -> Path:
    """A tool output sitting on disk, as a finished run leaves it."""
    path = root.joinpath(*parts)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("x")
    return path


def test_completion_counts_per_genome(tmp_path):
    """The shared primitive behind three different questions.

    `complete` is per unit of work, so one finished genome out of three is
    `complete == 1` and not `done` — the CLI reports on the first, the TUI
    displays the second.
    """
    from comparem2.tools import completion

    seqkit = CATALOGUE["seqkit"]
    empty = completion(seqkit, tmp_path, tmp_path / "db", SAMPLES)
    assert (empty.units, empty.complete, empty.started) == (3, 0, 0)
    assert not empty.done and not empty.partial

    _wrote(tmp_path, "samples", "A", "seqkit", "contigs.tsv")
    one = completion(seqkit, tmp_path, tmp_path / "db", SAMPLES)
    assert (one.complete, one.started) == (1, 1)
    assert one.partial and not one.done

    for s in ("B", "C"):
        _wrote(tmp_path, "samples", s, "seqkit", "contigs.tsv")
    assert completion(seqkit, tmp_path, tmp_path / "db", SAMPLES).done


def test_completion_needs_every_declared_output(tmp_path):
    """bakta declares a .gff3 *and* a .faa; panaroo reads the second one.

    A genome with only the first is a half-finished job, not a finished one.
    """
    from comparem2.tools import completion

    for s in SAMPLES:
        _wrote(tmp_path, "samples", s, "bakta", f"{s}.gff3")
    half = completion(CATALOGUE["bakta"], tmp_path, tmp_path / "db", SAMPLES)
    assert half.started == 3 and half.complete == 0
    assert half.partial and not half.done

    for s in SAMPLES:
        _wrote(tmp_path, "samples", s, "bakta", f"{s}.faa")
    assert completion(CATALOGUE["bakta"], tmp_path, tmp_path / "db", SAMPLES).done


@pytest.mark.asyncio
async def test_tui_opens_showing_which_tools_already_ran(tmp_path):
    """Regression: the TUI never looked at the output directory.

    Every tool was seeded `pending`, so opening the interface where analyses
    had already been run said nothing about them, and the only way to find out
    what was done was to run it again and watch Snakemake skip things.
    """
    pytest.importorskip("textual")
    from textual.widgets import DataTable

    from comparem2.tui import EXISTS, PARTIAL, PENDING, ComparemTUI

    for s in SAMPLES:
        _wrote(tmp_path, "samples", s, "seqkit", "contigs.tsv")
    _wrote(tmp_path, "mashtree", "mashtree.newick")
    _wrote(tmp_path, "samples", "A", "bakta", "A.gff3")  # one genome, one file

    app = ComparemTUI([], tmp_path, tmp_path / "db", SAMPLES, 4)
    async with app.run_test() as pilot:
        table = app.query_one(DataTable)
        assert app.state["seqkit"] == EXISTS
        assert app.state["mashtree"] == EXISTS
        assert app.state["bakta"] == PARTIAL
        assert app.state["checkm2"] == PENDING
        # What is on disk is reported whether or not it is selected, and
        # nothing is selected when the interface opens.
        assert table.get_cell("seqkit", "status") == "already run"
        assert table.get_cell("bakta", "status") == "part-finished"
        assert table.get_cell("checkm2", "status") == "not selected"

        # Selected and with nothing on disk is what `pending` means.
        await pilot.press("a")
        assert table.get_cell("checkm2", "status") == "pending"
        assert table.get_cell("seqkit", "status") == "already run"


@pytest.mark.asyncio
async def test_tui_reports_results_of_a_tool_that_is_not_selected(tmp_path):
    """`--until mashtree` in a directory where seqkit ran must still say so.

    The mark column carries the selection; putting "not selected" in the status
    column over a finished analysis reads as "there is nothing there".
    """
    pytest.importorskip("textual")
    from textual.widgets import DataTable

    from comparem2.tui import ComparemTUI

    for s in SAMPLES:
        _wrote(tmp_path, "samples", s, "seqkit", "contigs.tsv")

    app = ComparemTUI([], tmp_path, tmp_path / "db", SAMPLES, 4,
                      selected=["mashtree"])
    async with app.run_test():
        table = app.query_one(DataTable)
        assert "seqkit" not in {t.name for t in CATALOGUE.closure(["mashtree"])}
        assert table.get_cell("seqkit", "status") == "already run"
        assert table.get_cell("checkm2", "status") == "not selected"


@pytest.mark.asyncio
async def test_tui_renders_the_report_when_everything_was_already_current(
        tmp_path, monkeypatch):
    """Snakemake emits no job events for a rule it skips.

    So a second run in a finished directory produced no `job_finished` at all,
    every row settled to `not run`, and the interface said "Nothing ran. No
    report written." with a complete set of outputs sitting next to it.
    """
    pytest.importorskip("textual")
    from comparem2 import tui as tui_mod

    _wrote(tmp_path, "mashtree", "mashtree.newick")
    monkeypatch.setattr(tui_mod, "run", lambda *a, **k: iter([tui_mod.Event("done")]))
    seen: dict[str, object] = {}
    monkeypatch.setattr(tui_mod, "render_report",
                        lambda *a, **k: seen.setdefault("report", Path("r.html")))

    app = tui_mod.ComparemTUI([], tmp_path, tmp_path / "db", SAMPLES, 4,
                              selected=["mashtree"])
    async with app.run_test() as pilot:
        await pilot.press("r")
        await pilot.pause()
        while app.running:
            await pilot.pause()
        assert app.state["mashtree"] == tui_mod.EXISTS, "results were on disk"
        assert "report" in seen


@pytest.mark.asyncio
async def test_tui_shows_where_the_databases_come_from(tmp_path, monkeypatch):
    """The two settings an environment variable reaches are the two most likely
    to be silently wrong, and neither appeared anywhere in the interface."""
    pytest.importorskip("textual")
    from textual.widgets import Static

    from comparem2.tui import ComparemTUI

    monkeypatch.setenv("COMPAREM2_DATABASES", str(tmp_path / "db"))
    monkeypatch.delenv("COMPAREM2_CONDA_PREFIX", raising=False)

    app = ComparemTUI([], tmp_path, tmp_path / "db", SAMPLES, 4,
                      conda_prefix=tmp_path / "envs", profile="slurm")
    async with app.run_test():
        text = str(app.query_one("#where", Static).content)
        assert str(tmp_path / "db") in text
        assert "$COMPAREM2_DATABASES" in text
        assert "slurm" in text and "--profile" in text


def test_elapsed_text_reads_as_a_duration():
    """Whole seconds under a minute: `0m 03s` for a three-second run is noise."""
    from comparem2.tui import elapsed_text

    assert elapsed_text(0) == "0s"
    assert elapsed_text(3.7) == "3s"
    assert elapsed_text(59.9) == "59s"
    assert elapsed_text(60) == "1m 00s"
    assert elapsed_text(252) == "4m 12s"


def test_tui_spinner_frames_do_not_collide_with_the_state_glyphs():
    """The spinner and the status column are read together.

    A frame that also means `part-finished` would make the activity line say
    something about a tool. And a frame containing '[' draws as nothing, which
    is how the selection marks were once invisible.
    """
    from comparem2.tui import LABEL, SPINNER

    assert len(SPINNER) > 1, "one frame is not an animation"
    assert not set(SPINNER) & set(LABEL), "a frame doubles as a status glyph"
    for frame in SPINNER:
        assert "[" not in frame and "]" not in frame


@pytest.mark.asyncio
async def test_tui_activity_line_moves_and_names_the_running_tools(tmp_path):
    """The complaint this answers: a started run looks identical to a hung one.

    Two things have to be true — the frame changes, and the line says what is
    being waited on. Driven directly rather than by wall clock, so the test
    does not depend on a timer firing.
    """
    pytest.importorskip("textual")
    from textual.widgets import Static

    from comparem2 import tui as tui_mod

    app = tui_mod.ComparemTUI([], tmp_path, tmp_path / "db", SAMPLES, 4,
                              selected=["mashtree"])
    async with app.run_test():
        app.started_at = tui_mod.monotonic() - 252
        app.state["mashtree"] = tui_mod.RUNNING
        first = app.activity_text()
        app.advance_activity()
        second = app.activity_text()

        assert first != second, "the frame never changed — a still spinner"
        assert "mashtree" in first
        assert "4m 12s" in first, "the elapsed clock is the half that survives a screenshot"
        assert str(app.query_one("#activity", Static).content) == second


@pytest.mark.asyncio
async def test_tui_activity_line_names_the_silent_phase(tmp_path):
    """Before the first job there is nothing to name, and that stretch — six
    conda environments solving — is the longest one there is. Saying only
    `running` there would leave the user with the same question."""
    pytest.importorskip("textual")
    from textual.widgets import DataTable

    from comparem2 import tui as tui_mod

    app = tui_mod.ComparemTUI([], tmp_path, tmp_path / "db", SAMPLES, 4,
                              selected=["mashtree"])
    async with app.run_test():
        app.started_at = tui_mod.monotonic()
        assert "environment" in app.activity_text()

        # Once a job has started, the wait is no longer the first solve, and
        # claiming otherwise during a queue wait would be a false statement.
        app.apply_event(tui_mod.Event("job_started", rule="mashtree"))
        app.mark(app.query_one(DataTable), "mashtree", tui_mod.DONE)
        assert "environment" not in app.activity_text()


@pytest.mark.asyncio
async def test_tui_stops_the_animation_when_the_run_ends(tmp_path, monkeypatch):
    """A spinner still turning after the run is a worse lie than no spinner.

    Same for the indeterminate progress bar, which animates for as long as it
    has no total. Both are claims that work is in progress, and the run is the
    only thing entitled to make them.
    """
    pytest.importorskip("textual")
    from textual.widgets import ProgressBar, Static

    from comparem2 import tui as tui_mod

    monkeypatch.setattr(tui_mod, "run", lambda *a, **k: iter(
        [tui_mod.Event("job_finished", rule="mashtree")]))
    monkeypatch.setattr(tui_mod, "render_report", lambda *a, **k: Path("r.html"))

    app = tui_mod.ComparemTUI([], tmp_path, tmp_path / "db", SAMPLES, 4,
                              selected=["mashtree"])
    async with app.run_test() as pilot:
        await pilot.press("r")
        await app.workers.wait_for_complete()
        await pilot.pause()

        assert app.activity_timer is None, "the animation outlived the run"
        text = str(app.query_one("#activity", Static).content)
        assert "not running" in text, "a still spinner reads as a freeze"
        assert not set(tui_mod.SPINNER) & set(text)
        # No progress event arrived, so the bar has to be put back to a total
        # it can draw rather than left pulsing.
        assert app.query_one(ProgressBar).total == 100


@pytest.mark.asyncio
async def test_tui_progress_bar_keeps_a_total_snakemake_reported(tmp_path, monkeypatch):
    """The other side of it: once there is a real total, the run's own numbers
    stand, and the end of the run must not overwrite them with 0 of 100."""
    pytest.importorskip("textual")
    from textual.widgets import ProgressBar

    from comparem2 import tui as tui_mod

    monkeypatch.setattr(tui_mod, "run", lambda *a, **k: iter([
        tui_mod.Event("progress", done=1, total=4),
        tui_mod.Event("job_error", rule="mashtree", message="boom"),
    ]))
    monkeypatch.setattr(tui_mod, "render_report", lambda *a, **k: Path("r.html"))

    app = tui_mod.ComparemTUI([], tmp_path, tmp_path / "db", SAMPLES, 4,
                              selected=["mashtree"])
    async with app.run_test() as pilot:
        await pilot.press("r")
        await app.workers.wait_for_complete()
        await pilot.pause()

        bar = app.query_one(ProgressBar)
        assert (bar.total, bar.progress) == (4, 1), "a partial run stays partial"


def test_run_settings_names_the_variable_a_flag_overrode(monkeypatch, tmp_path):
    """`$COMPAREM2_DATABASES` set and beaten by `-d` looks exactly like the
    variable never having been set. Which of the two it is decides whether the
    143 GB already on disk gets used."""
    monkeypatch.delenv("INIT_CWD", raising=False)
    monkeypatch.setenv("COMPAREM2_DATABASES", str(tmp_path / "exported"))
    monkeypatch.delenv("COMPAREM2_CONDA_PREFIX", raising=False)
    # The execution row asserted below reads this one — see
    # test_run_settings_attributes_the_execution_row.
    monkeypatch.delenv("SNAKEMAKE_PROFILE", raising=False)

    rows = dict((what, (where, origin)) for what, where, origin
                in cli_mod.run_settings(tmp_path / "out", tmp_path / "typed",
                                        cli_mod.default_conda_prefix(),
                                        None, base=tmp_path))
    assert rows["databases"] == (str(tmp_path / "typed"),
                                 "given, overriding $COMPAREM2_DATABASES")
    assert rows["tool envs"][1] == "default"
    assert rows["execution"] == ("local", "default")

    # The same value the variable holds is attributed to the variable.
    same = dict((what, origin) for what, _, origin
                in cli_mod.run_settings(tmp_path / "out", tmp_path / "exported",
                                        cli_mod.default_conda_prefix(), None,
                                        base=tmp_path))
    assert same["databases"] == "$COMPAREM2_DATABASES"
    assert same["output"] == "given"


def test_run_settings_attributes_the_execution_row(monkeypatch, tmp_path):
    """The header's job is to say *where the value came from*, and for
    execution there are three answers that look alike from inside a run.

    A profile exported months ago and overridden by `--profile none` today is
    the one worth the code: it renders as a plain local run otherwise, which is
    exactly the state someone would be trying to confirm.
    """
    monkeypatch.delenv("INIT_CWD", raising=False)
    prof = tmp_path / "slurm"
    prof.mkdir()
    (prof / "config.yaml").write_text("executor: slurm\n")

    monkeypatch.delenv("SNAKEMAKE_PROFILE", raising=False)
    assert cli_mod.profile_origin(None, tmp_path) == "default"
    assert cli_mod.profile_origin(str(prof), tmp_path) == "--profile"

    monkeypatch.setenv("SNAKEMAKE_PROFILE", "slurm")
    # A bare name is resolved the same way both times, so the variable is
    # recognised as the source of its own value rather than as an override.
    assert cli_mod.profile_origin(str(prof), tmp_path) == "$SNAKEMAKE_PROFILE"
    assert cli_mod.profile_origin(str(tmp_path / "other"), tmp_path) \
        == "--profile, overriding $SNAKEMAKE_PROFILE"
    assert cli_mod.profile_origin(None, tmp_path) \
        == "--profile none, overriding $SNAKEMAKE_PROFILE"

    rows = dict((what, (where, origin)) for what, where, origin
                in cli_mod.run_settings(tmp_path / "out", tmp_path / "db",
                                        None, str(prof), base=tmp_path))
    assert rows["execution"] == (str(prof), "$SNAKEMAKE_PROFILE")


def test_run_settings_recognises_the_default_output(monkeypatch, tmp_path):
    monkeypatch.delenv("INIT_CWD", raising=False)
    workdir = cli_mod.resolve(cli_mod.DEFAULT_OUTPUT, tmp_path)
    rows = dict((what, origin) for what, _, origin
                in cli_mod.run_settings(workdir, cli_mod.default_databases(),
                                        None, None, base=tmp_path))
    assert rows["output"] == "default"
    assert rows["tool envs"] == "unset", "None is not a path to print"


# --- --on-report ---------------------------------------------------


def _hook_main(monkeypatch, tmp_path, argv: list[str], out: Path) -> int:
    """Run `main` through to the hook, with Snakemake and the report stubbed.

    `--report-only` skips Snakemake, so the report is the only thing that has
    to be faked — and faking it is what lets the test name the exact path the
    hook is supposed to be handed.
    """
    out.mkdir(parents=True, exist_ok=True)
    report = out / "report.html"
    report.write_text("<html></html>")
    monkeypatch.setattr(cli_mod, "prepare", lambda *a, **k: tmp_path / "Snakefile")
    monkeypatch.setattr(cli_mod, "render_report", lambda *a, **k: report)
    monkeypatch.setattr(cli_mod, "any_outputs_exist", lambda *a: True)
    monkeypatch.delenv("INIT_CWD", raising=False)
    (tmp_path / "a.fna").write_text(">c\nACGT\n")
    return cli_mod.main([str(tmp_path / "a.fna"), "-o", str(out),
                         "--until", "seqkit", "--report-only", *argv])


def test_the_hook_is_handed_the_report_and_the_output_directory(monkeypatch, tmp_path):
    """Through the environment rather than by substitution, so the command
    is the user's own shell text and nothing of ours is spliced into it. (An
    output directory with a space was the original case; the CLI has refused
    one since 2026-09-24, because three tools cannot take it.)"""
    import shlex

    monkeypatch.delenv("COMPAREM2_ON_REPORT", raising=False)
    out = tmp_path / "out"
    witness = tmp_path / "witness"
    code = _hook_main(
        monkeypatch, tmp_path,
        ["--on-report",
         f'printf "%s\\n%s\\n" "$COMPAREM2_REPORT" "$COMPAREM2_OUTPUT" '
         f"> {shlex.quote(str(witness))}"],
        out)
    assert code == 0
    got = [Path(line).resolve() for line in witness.read_text().splitlines()]
    assert got == [(out / "report.html").resolve(), out.resolve()]


def test_the_hook_flag_beats_the_variable(monkeypatch, tmp_path):
    """Precedence is --on-report, then $COMPAREM2_ON_REPORT, then nothing."""
    import shlex

    witness = tmp_path / "witness"
    monkeypatch.setenv("COMPAREM2_ON_REPORT", f"echo env > {shlex.quote(str(witness))}")
    assert _hook_main(monkeypatch, tmp_path,
                      ["--on-report", f"echo flag > {shlex.quote(str(witness))}"],
                      tmp_path / "out") == 0
    assert witness.read_text().strip() == "flag"


def test_the_variable_runs_the_hook_with_no_flag(monkeypatch, tmp_path):
    import shlex

    witness = tmp_path / "witness"
    monkeypatch.setenv("COMPAREM2_ON_REPORT", f"echo env > {shlex.quote(str(witness))}")
    assert _hook_main(monkeypatch, tmp_path, [], tmp_path / "out") == 0
    assert witness.read_text().strip() == "env"


def test_an_empty_variable_is_the_same_as_an_unset_one(monkeypatch):
    """`COMPAREM2_ON_REPORT=` disarms it for one shell without unsetting it."""
    monkeypatch.setenv("COMPAREM2_ON_REPORT", "")
    assert cli_mod.default_on_report() is None
    monkeypatch.setenv("COMPAREM2_ON_REPORT", "true")
    assert cli_mod.default_on_report() == "true"


def test_the_hook_does_not_inherit_the_variable_that_started_it(monkeypatch, tmp_path):
    """A hook that itself runs comparem2 would otherwise recurse without a
    bound."""
    import shlex

    witness = tmp_path / "witness"
    monkeypatch.setenv("COMPAREM2_ON_REPORT", "echo should-not-be-seen")
    assert _hook_main(
        monkeypatch, tmp_path,
        ["--on-report",
         f'echo "[${{COMPAREM2_ON_REPORT-unset}}]" > {shlex.quote(str(witness))}'],
        tmp_path / "out") == 0
    assert witness.read_text().strip() == "[unset]"


def test_a_failing_hook_does_not_make_a_finished_run_look_failed(monkeypatch, tmp_path,
                                                                 capsys):
    """Whether the analyses succeeded is a different question from whether the
    mail was sent — a relay refusing a 40 MB attachment must not turn a
    complete run into a nonzero exit."""
    monkeypatch.delenv("COMPAREM2_ON_REPORT", raising=False)
    assert _hook_main(monkeypatch, tmp_path, ["--on-report", "exit 3"],
                      tmp_path / "out") == 0
    assert "exited 3" in capsys.readouterr().err


def test_a_run_that_produced_nothing_runs_no_hook(monkeypatch, tmp_path):
    """The one thing the shell cannot express. `comparem2 && mail` skips the
    mail on a partial run, and `comparem2; mail` cannot tell a report this run
    wrote from one a previous run left in the same directory — so the hook has
    to sit on the same side of the `nothing ran` branch the report does."""
    import shlex
    import types

    witness = tmp_path / "mailed"
    monkeypatch.delenv("COMPAREM2_ON_REPORT", raising=False)
    monkeypatch.delenv("INIT_CWD", raising=False)
    monkeypatch.setattr(cli_mod, "prepare", lambda *a, **k: tmp_path / "Snakefile")
    monkeypatch.setattr(cli_mod, "missing_conda", lambda: None)
    monkeypatch.setattr(cli_mod, "any_outputs_exist", lambda *a, **k: False)
    monkeypatch.setattr(cli_mod, "render_report",
                        lambda *a, **k: pytest.fail("no report was due"))
    # The Snakemake call, failing. Patched on the module cli.py imported, and
    # restored by monkeypatch.
    monkeypatch.setattr(cli_mod.subprocess, "run",
                        lambda *a, **k: types.SimpleNamespace(returncode=1))
    monkeypatch.setattr(cli_mod, "run_snakemake", lambda cmd: 1)
    (tmp_path / "a.fna").write_text(">c\nACGT\n")
    code = cli_mod.main([str(tmp_path / "a.fna"), "-o", str(tmp_path / "out"),
                         "--until", "seqkit", "--profile", "none",
                         "--on-report", f"touch {shlex.quote(str(witness))}"])
    assert code == 1
    assert not witness.exists(), "a run with no report must not fire the hook"


def test_the_hooks_relative_paths_mean_where_the_command_was_typed(monkeypatch,
                                                                   tmp_path):
    """`invocation_dir()`'s reason: under `pixi run` the cwd is the manifest
    root, not the directory the user typed in."""
    typed_in = tmp_path / "typed in"
    typed_in.mkdir()
    code, out = cli_mod.run_hook("pwd", tmp_path / "report.html", tmp_path,
                                 base=typed_in, capture=True)
    assert code == 0
    assert Path(out.strip()).resolve() == typed_in.resolve()


def test_the_hook_cannot_read_the_terminal(tmp_path):
    """Stdin is `/dev/null`, so a hook that reads it gets EOF at once.

    Inherited, it hung: measured 2026-09-22, a run whose stdin was an open pipe
    nobody closes — an idle terminal, to a reader — was still going 15 s after
    the report was written, with nothing on screen saying what it waited for.
    `mutt -s X -a file -- addr` reads its body from stdin, so the documented
    example was the case that hung.

    fd 0 is replaced with a pipe holding a line, rather than trusting whatever
    pytest left there: with the hook inheriting stdin this test reads that line
    back and fails, which is the point of writing it this way.
    """
    r, w = os.pipe()
    os.write(w, b"SHOULD-NOT-BE-READ\n")
    os.close(w)
    saved = os.dup(0)
    try:
        os.dup2(r, 0)
        code, out = cli_mod.run_hook("cat", tmp_path / "report.html", tmp_path,
                                     base=tmp_path, capture=True)
    finally:
        os.dup2(saved, 0)
        os.close(saved)
        os.close(r)
    assert code == 0
    assert out == "", "the hook read the parent's stdin"


def test_a_hook_that_wants_the_user_still_has_a_way(tmp_path):
    """`/dev/null` on stdin removes no capability: `< /dev/tty` reopens the
    controlling terminal whatever stdin is. Asserted only as far as CI allows —
    there is no terminal on a runner, so what is checked is that the hook fails
    rather than hangs, which is the behaviour a queue run wants."""
    code, out = cli_mod.run_hook("read x < /dev/tty", tmp_path / "report.html",
                                 tmp_path, base=tmp_path, capture=True)
    # A terminal, or none: either answer is fine and neither may block.
    assert code in (0, 1, 2), out


def test_no_hook_is_not_a_subprocess(monkeypatch, tmp_path):
    """`delete before guarding`: the unremarkable case runs nothing at all."""
    import types

    monkeypatch.setattr(cli_mod.subprocess, "run",
                        lambda *a, **k: pytest.fail("nothing should be run"))
    assert cli_mod.run_hook(None, tmp_path / "report.html", tmp_path) == (0, "")
    assert cli_mod.run_hook("", tmp_path / "report.html", tmp_path) == (0, "")
    del types


def test_the_tui_carries_the_hook_too(tmp_path):
    """Two call sites, one function — a report rendered by the interface is the
    same event as one rendered by the CLI."""
    from comparem2 import tui as tui_mod

    assert tui_mod.run_hook is cli_mod.run_hook
    app = tui_mod.ComparemTUI([], tmp_path, tmp_path / "db", SAMPLES, 4,
                              on_report="echo hi", base=tmp_path)
    assert app.on_report == "echo hi"
    assert app.base == tmp_path


def test_a_rejected_command_line_is_an_error_event(monkeypatch, tmp_path):
    """Snakemake refuses a command line by calling `exit()`, and SystemExit is
    not an Exception — so the runner's handler missed it and `threading`
    discarded it, leaving a stream with no `done` and no `error` at all.

    Measured with `--profile <a directory holding no config.yaml>`:
    `list(run(..., profile=...))` came back `[]`. The TUI read that as success.

    Faked rather than driven through Snakemake, and faked even where Snakemake
    is installed, so the test means the same thing on CI — which installs none.
    """
    import types

    fake = types.ModuleType("snakemake.cli")

    def parse_args(argv):  # what snakemake.cli does to a bad --profile
        raise SystemExit(1)

    fake.parse_args = parse_args
    fake.args_to_api = lambda *a: True
    monkeypatch.setitem(sys.modules, "snakemake", types.ModuleType("snakemake"))
    monkeypatch.setitem(sys.modules, "snakemake.cli", fake)

    from comparem2.runner import run

    events = list(run(tmp_path / "Snakefile", None, workdir=tmp_path,
                      deploy=False, profile="empty"))
    assert [e.kind for e in events] == ["error"]
    # Names the one part of that command line the user supplied.
    assert "--profile 'empty'" in events[0].message


@pytest.mark.asyncio
async def test_tui_does_not_call_a_rejected_run_up_to_date(tmp_path, monkeypatch):
    """The claim that made the silent SystemExit expensive.

    With outputs already on disk, `have` is true and no job event ever arrives,
    so the interface said *every selected tool's output was already up to date*
    and wrote a report — about a run Snakemake had refused to start. "No job
    events" has two causes and the table cannot tell them apart; an `error`
    event can.
    """
    pytest.importorskip("textual")
    from textual.widgets import RichLog

    from comparem2 import tui as tui_mod

    for s in SAMPLES:
        _wrote(tmp_path, "samples", s, "seqkit", "contigs.tsv")
    monkeypatch.setattr(tui_mod, "run", lambda *a, **k: iter(
        [tui_mod.Event("error", message="Snakemake rejected the command line")]))
    monkeypatch.setattr(tui_mod, "render_report",
                        lambda *a, **k: Path("report.html"))

    app = tui_mod.ComparemTUI([], tmp_path, tmp_path / "db", SAMPLES, 4,
                              selected=["seqkit"])
    async with app.run_test() as pilot:
        await pilot.press("r")
        await app.workers.wait_for_complete()
        await pilot.pause()
        written = "".join(str(line) for line in app.query_one(RichLog).lines)

    assert "already up to date" not in written
    assert "did not start" in written
    assert "rejected the command line" in written


def test_runner_returns_when_asked_to_stop_without_waiting_for_an_event(tmp_path):
    """Quitting must not wait for Snakemake's next word.

    The interface reads events on a thread that `App.run()` joins on the way
    out, and a job that runs for minutes says nothing for minutes. On thylakoid
    on 2026-10-12, `s` took 58 s to stop anything, because the reader sat in
    `events.get()` until the running bakta finished. Stopped from another
    thread while no event is coming, as a quit is, the stream ends within a
    poll.
    """
    pytest.importorskip("snakemake")
    import threading
    import time

    from comparem2.runner import run, snakemake_alive, stop_scheduling

    snakefile = tmp_path / "Snakefile"
    snakefile.write_text(
        'rule a:\n    output: "a.txt"\n    shell: "sleep 3 && touch {output}"\n')

    stop = threading.Event()
    kinds, asked = [], None
    try:
        for event in run(snakefile, 1, workdir=tmp_path, deploy=False, stop=stop):
            kinds.append(event.kind)
            if event.kind == "job_started":
                asked = time.monotonic() + 0.3
                threading.Timer(0.3, stop.set).start()
        returned = time.monotonic() - asked
    finally:
        stop_scheduling()
        snakemake_alive(wait=10)

    assert "job_started" in kinds and "job_finished" not in kinds, kinds
    assert returned < 1.0, f"{returned:.2f} s from the stop to the end of the stream"


def test_stop_scheduling_lets_the_running_job_finish_and_starts_no_other(tmp_path):
    """`y` and `s` both promise that nothing further starts.

    Snakemake has a way to say so — `JobScheduler.exit_gracefully`, its SIGTERM
    handler — which never gets installed, because the scheduler is not on the
    main thread (see `cancel.py`). Called directly it does what the signal
    would: the running job finishes, nothing else is started, and Snakemake
    takes its lock away with it. Without it, a new bakta started after both
    keys on thylakoid on 2026-10-12.
    """
    pytest.importorskip("snakemake")
    from comparem2.runner import run, snakemake_alive, stop_scheduling
    from comparem2.tui import lock_files

    snakefile = tmp_path / "Snakefile"
    snakefile.write_text(
        'rule all:\n    input: "b.txt"\n\n'
        'rule a:\n    output: "a.txt"\n    shell: "sleep 2 && touch {output}"\n\n'
        'rule b:\n    input: "a.txt"\n    output: "b.txt"\n    shell: "touch {output}"\n')

    told = False
    started = []
    for event in run(snakefile, 1, workdir=tmp_path, deploy=False):
        if event.kind == "job_started":
            started.append(event.rule)
            if event.rule == "a":
                told = stop_scheduling()

    assert told, "no running Snakemake scheduler was found"
    assert not snakemake_alive(wait=10)
    assert started == ["a"], started
    assert (tmp_path / "a.txt").exists() and not (tmp_path / "b.txt").exists()
    assert not lock_files(tmp_path)


def test_runner_names_the_rule_that_finished(tmp_path):
    """Regression: `job_finished` carries `job_id`, not `jobid`, and no rule.

    `job_info` is the only record carrying `rule_name`, so the runner has to
    remember the mapping. Without it every finish event arrived unattributable,
    the TUI dropped them all, and a workflow that completed 6 of 6 steps on
    thylakoid reported that nothing had run.

    This one needs real Snakemake: the defect was in the field names, which a
    fake event stream would simply have agreed with.
    """
    pytest.importorskip("snakemake")
    from comparem2.runner import run

    snakefile = tmp_path / "Snakefile"
    snakefile.write_text(
        'rule all:\n    input: "a.txt"\n\n'
        'rule a:\n    output: "a.txt"\n    shell: "touch {output}"\n')

    # deploy=False: this Snakefile has no `conda:` directives, and enabling
    # deployment would make Snakemake require conda, which CI has none of.
    events = list(run(snakefile, 1, workdir=tmp_path, deploy=False))

    finished = {e.rule for e in events if e.kind == "job_finished"}
    assert "a" in finished, f"unnamed job_finished among {[e.kind for e in events]}"
    assert (tmp_path / "a.txt").exists()


def test_runner_dry_run_selects_the_dryrun_executor(tmp_path):
    """`ExecutionSettings(dryrun=True)` raises TypeError — it is not a field.

    The broad `except Exception` in run() turned that into an `error` event, so
    a dry run reported itself as a failed workflow rather than as a bug.
    """
    pytest.importorskip("snakemake")
    from comparem2.runner import run

    target = tmp_path / "done.txt"
    snakefile = tmp_path / "Snakefile"
    snakefile.write_text(
        f'rule all:\n    output: "{target}"\n    shell: "touch {{output}}"\n')

    kinds = [e.kind for e in run(snakefile, 1, workdir=tmp_path, dry_run=True)]

    assert "done" in kinds and "error" not in kinds
    assert not target.exists(), "a dry run must not execute the rule"


# --- contig figure -------------------------------------------------

def test_viridis_endpoints_and_monotonic():
    from comparem2.report import viridis, VIRIDIS
    assert viridis(0.0) == VIRIDIS[0]
    assert viridis(1.0) == VIRIDIS[-1]
    assert viridis(-5) == VIRIDIS[0] and viridis(5) == VIRIDIS[-1]  # clamped
    assert all(viridis(i / 20).startswith("#") and len(viridis(i / 20)) == 7
               for i in range(21))


def test_axis_ticks_are_round_numbers():
    """Quartering the max produced labels like '819.114 kb'."""
    from comparem2.report import _ticks, _bp
    assert _ticks(3_276_455) == [0, 1_000_000, 2_000_000, 3_000_000]
    assert [_bp(t) for t in _ticks(3_276_455)] == ["0", "1 Mb", "2 Mb", "3 Mb"]
    assert _ticks(0) == [0.0]
    assert all(t <= 4200 for t in _ticks(4200))


def test_contig_figure_one_rect_per_record():
    from comparem2.report import draw_contigs
    svg = draw_contigs([
        ("A", 40.0, [(1000, 40.0), (500, 38.0)]),
        ("B", 35.0, [(1200, 35.0)]),
    ])
    # 3 contigs + legend swatch
    assert svg.count("<rect") == 4
    assert svg.count("<title>") == 3  # hover text per contig
    assert "A (40.0%)" in svg and "B (35.0%)" in svg


def test_contig_figure_widths_are_proportional():
    from comparem2.report import draw_contigs
    import re as _re
    svg = draw_contigs([("A", 40.0, [(1000, 40.0), (500, 40.0)])])
    widths = [float(w) for w in _re.findall(r'<rect[^>]*width="([0-9.]+)"', svg)]
    assert abs(widths[0] - 2 * widths[1]) < 0.01


def test_contig_figure_tiny_contig_stays_visible():
    from comparem2.report import draw_contigs
    import re as _re
    svg = draw_contigs([("A", 40.0, [(10_000_000, 40.0), (1, 40.0)])])
    widths = [float(w) for w in _re.findall(r'<rect[^>]*width="([0-9.]+)"', svg)]
    assert min(widths) >= 0.4


def test_seqkit_section_has_figure_and_table(tmp_path):
    for sample, recs in (("A", "c1\t1000\t40.0\nc2\t500\t38.0\n"),
                         ("B", "c1\t1200\t35.0\n")):
        d = tmp_path / "samples" / sample / "seqkit"
        d.mkdir(parents=True)
        (d / "contigs.tsv").write_text(recs)
    body = render_report(CATALOGUE, ["seqkit"], tmp_path, Path("db"), ("A", "B")).read_text()
    assert "contig sizes coloured by GC content" in body
    assert "<h3>Assembly statistics</h3>" in body
    # length-weighted mean GC for A: (1000*40 + 500*38)/1500 = 39.33
    assert "39.3" in body


# --- pangenome matrix ----------------------------------------------

def _write_rtab(tmp_path, genomes, rows):
    d = tmp_path / "panaroo"
    d.mkdir(parents=True, exist_ok=True)
    lines = ["Gene\t" + "\t".join(genomes)]
    for i, pattern in enumerate(rows):
        lines.append(f"gene{i}\t" + "\t".join("1" if p else "0" for p in pattern))
    (d / "gene_presence_absence.Rtab").write_text("\n".join(lines) + "\n")


def _subpath_widths(svg: str) -> list[float]:
    """The width of every filled block, read out of the row paths.

    A row is one `<path>` whose subpaths are that genome's maximal runs, so the
    horizontal move in each `M...h<w>` is the block width. Reading the `width`
    attribute instead would match the SVG element's own, which is why the
    earlier version of this helper passed against a figure drawing nothing.
    """
    return [float(w) for d in re.findall(r'<path d="([^"]+)"', svg)
            for w in re.findall(r"h([0-9.]+)", d)]


def test_pangenome_matrix_compresses_identical_patterns(tmp_path):
    """Genes with the same presence pattern collapse into one block.

    With N genomes there are at most 2**N - 1 patterns, so this is lossless and
    keeps the SVG small where a per-gene column would emit tens of thousands.
    """
    from comparem2.report import draw_pangenome
    genomes = ["A", "B", "C"]
    # 100 core, 10 shared by A+B, 1 unique to C
    patterns = [((True, True, True), 100), ((True, True, False), 10),
                ((False, False, True), 1)]
    svg = draw_pangenome(genomes, patterns)
    # One path per genome, not one rect per filled cell: at a hundred genomes
    # and ten thousand patterns the latter is a million elements.
    assert svg.count("<path") == len(genomes)
    # A and B are present in two adjacent patterns, so each is one merged run;
    # C is present in the core and again at the far right, so it is two.
    assert len(_subpath_widths(svg)) == 4
    assert svg.count("<text") == len(genomes) + 2  # labels + two axis captions


def test_pangenome_rare_patterns_stay_visible(tmp_path):
    from comparem2.report import draw_pangenome
    svg = draw_pangenome(["A", "B"], [((True, True), 100000), ((False, True), 1)])
    assert min(_subpath_widths(svg)) >= 0.5, \
        "a one-gene pattern must not collapse to zero width"


def test_pangenome_figure_stays_inside_its_viewbox(tmp_path):
    """Regression: blocks had a 0.6px floor and were laid end to end, so a set
    with thousands of patterns ran several times past the viewBox and every
    block after the first screenful was drawn where nothing could see it."""
    from comparem2.report import draw_pangenome, WIDTH
    n, patterns = 60, []
    for i in range(4000):  # far more patterns than pixels to draw them in
        pattern = tuple((j + i) % 7 == 0 for j in range(n))
        patterns.append((pattern, 1))
    svg = draw_pangenome([f"g{i}" for i in range(n)], patterns)
    ends = [float(x) + float(w) for d in re.findall(r'<path d="([^"]+)"', svg)
            for x, w in re.findall(r"M([0-9.]+),[0-9.]+h([0-9.]+)", d)]
    assert ends, "the figure drew nothing"
    assert max(ends) <= WIDTH + 0.01, f"drew out to {max(ends):.1f} of {WIDTH}"
    # And it stays small: one path per genome, run-merged along the row.
    assert len(svg) < 400_000, f"{len(svg):,} bytes for a 60-genome figure"


def test_pangenome_tooltip_describes_the_block_not_one_gene(tmp_path):
    """A block is a pattern, and on a real set the widest one is thousands of
    clusters — 2,169 of 3,558 on the seven-genome Staphylococcus run. So the
    tooltip has to say which genomes, how many clusters, and how many of the
    sampled names there were, or a handful of acronyms reads as the whole
    block."""
    from comparem2.report import draw_pangenome, _pattern_hint
    genomes = ["A", "B", "C"]
    patterns = [((True, True, True), 100), ((False, False, True), 40)]
    hints = [
        _pattern_hint(patterns[0][0], 100, 140, genomes, ["dnaA", "gyrB"], 30),
        _pattern_hint(patterns[1][0], 40, 140, genomes, [], 0),
    ]
    assert "All 3 genomes" in hints[0] and "100 clusters (71.4%)" in hints[0]
    assert "30 named: dnaA, gyrB, …" in hints[0], hints[0]
    assert "Only C" in hints[1] and "No cluster here carries a gene name" in hints[1]

    svg = draw_pangenome(genomes, patterns, hints=hints)
    # One hover target per pattern, over the whole column: a target per filled
    # cell is the million-element figure the row paths exist to avoid.
    assert svg.count("<title>") == len(patterns)
    assert svg.count("<path") == len(genomes)
    assert "All 3 genomes" in svg


def test_pangenome_tooltips_stay_bounded(tmp_path):
    """Hover targets cannot be run-merged the way the row paths are, so a set
    with more patterns than pixels must not turn each one into markup nobody
    can point at."""
    from comparem2.report import draw_pangenome
    n, patterns = 60, []
    for i in range(4000):
        patterns.append((tuple((j + i) % 7 == 0 for j in range(n)), 1))
    hints = [f"pattern {i} — 1 cluster" for i in range(len(patterns))]
    svg = draw_pangenome([f"g{i}" for i in range(n)], patterns, hints=hints)
    assert svg.count("<title>") == 0, \
        "every block is sub-pixel here, so none of them is a hover target"
    assert len(svg) < 400_000, f"{len(svg):,} bytes for a 60-genome figure"


@pytest.mark.parametrize("value,expected", [
    ("2,091", True),    # was left-aligned: float("2,091") raises
    ("116_2", False),   # was right-aligned: float("116_2") == 1162.0
    ("116_2_duplicate", False),
    ("55.3%", True),
    ("584", True),
    ("0", True),
    ("-3", True),
    ("E8202", False),
    ("", False),
])
def test_numeric_alignment_predicate(value, expected):
    """Regression: `float()` misclassified in both directions.

    It rejects thousands separators, so formatted numbers were left-aligned
    while unformatted ones in the same column were right-aligned. And Python
    accepts underscores in numeric literals, so the sample name `116_2` was
    right-aligned as though it were 1162.
    """
    from comparem2.report import _numeric
    assert _numeric(value) is expected


def test_raw_table_escapes_nothing_but_headers():
    from comparem2.report import _raw_table
    out = _raw_table([['<span>x</span>', "1"]], header=["A", "B"], numeric_columns={1})
    assert "<span>x</span>" in out          # markup preserved
    assert '<td class="n">1</td>' in out    # numeric column right-aligned


def test_panaroo_section_has_labelled_subsections(tmp_path):
    """Three unlabelled tables in a row read as one table. They need headings."""
    _write_rtab(tmp_path, ["A", "B"], [(True, True), (True, False)])
    body = render_report(CATALOGUE, ["panaroo"], tmp_path, Path("db"), ("A", "B")).read_text()
    for heading in ("Shared gene content", "Pangenome partitions", "Genes per genome"):
        assert f"<h3>{heading}</h3>" in body


def test_panaroo_overlap_uses_dot_patterns(tmp_path):
    _write_rtab(tmp_path, ["A", "B", "C"], [(True, True, True), (True, False, True)])
    body = render_report(CATALOGUE, ["panaroo"], tmp_path, Path("db"),
                         ("A", "B", "C")).read_text()
    assert "●●●" in body   # present in all three
    assert "●·●" in body   # present in A and C only
    assert "Reading order:" in body


def test_panaroo_section_reports_overlaps(tmp_path):
    genomes = ["A", "B", "C"]
    rows = ([(True, True, True)] * 5 + [(True, True, False)] * 3
            + [(False, False, True)] * 2)
    _write_rtab(tmp_path, genomes, rows)
    body = render_report(CATALOGUE, ["panaroo"], tmp_path, Path("db"),
                         tuple(genomes)).read_text()
    assert "10 gene clusters across 3 genomes" in body
    assert "3 distinct presence patterns" in body
    assert "all genomes" in body      # the 5 core genes
    assert "A, B" in body             # the 3 shared by A and B
    assert "pangenome presence matrix" in body


def test_panaroo_overlap_names_wrap_so_the_numbers_stay_in_view(tmp_path):
    """A pattern naming seven of eight genomes set the column width, and in the
    example report the share was the column hidden behind the scrollbar."""
    genomes = ["A", "B", "C"]
    _write_rtab(tmp_path, genomes, [(True, True, False)] * 3 + [(True,) * 3])
    body = render_report(CATALOGUE, ["panaroo"], tmp_path, Path("db"),
                         tuple(genomes)).read_text()
    assert '<span class="wrapcell">A, B</span>' in body
    assert '<span class="wrapcell">all genomes</span>' in body


def test_panaroo_overlap_table_absence_is_explained(tmp_path):
    """Above the cap the table is dropped, and the report has to say so (#156).

    It used to print nothing, and a user at 139 genomes read the missing table
    as a failure. Twelve still renders it; thirteen explains why it does not.
    """
    from comparem2.report import _OVERLAP_VOCABULARY_MAXIMUM as cap
    for n, shown in ((cap, True), (cap + 1, False)):
        d = tmp_path / str(n)
        genomes = [f"G{i}" for i in range(n)]
        _write_rtab(d, genomes, [(True,) * n, (True,) + (False,) * (n - 1)])
        body = render_report(CATALOGUE, ["panaroo"], d, Path("db"),
                             tuple(genomes)).read_text()
        assert "<h3>Shared gene content</h3>" in body
        assert ("Reading order:" in body) is shown
        assert (f"Not shown for {n} genomes" in body) is not shown
        assert "<h3>Pangenome partitions</h3>" in body


def test_panaroo_section_survives_single_genome(tmp_path):
    _write_rtab(tmp_path, ["A"], [(True,), (True,)])
    body = render_report(CATALOGUE, ["panaroo"], tmp_path, Path("db"), ("A",)).read_text()
    assert "2 gene clusters across 1 genomes" in body


# --- newick / tree drawing -----------------------------------------

def test_newick_parses_topology_and_lengths():
    """Regression: a delimiter set containing ':' truncated every label.

    The parser stopped at the branch-length separator, so `pos` was left on
    ':', the sibling loop broke after one child, and a four-leaf tree silently
    became a one-leaf chain. It drew without error — only the leaf count showed it.
    """
    from comparem2.report import parse_newick, _leaves
    root = parse_newick("((A:0.1,B:0.2):0.3,C:0.4,D:0.5);")
    assert len(root.children) == 3
    assert [leaf.name for leaf in _leaves(root)] == ["A", "B", "C", "D"]
    assert [leaf.length for leaf in _leaves(root)] == [0.1, 0.2, 0.4, 0.5]
    assert root.children[0].length == 0.3


def test_newick_handles_quotes_and_missing_lengths():
    from comparem2.report import parse_newick, _leaves
    assert [n.name for n in _leaves(parse_newick("('A b',C);"))] == ["A b", "C"]
    assert _leaves(parse_newick("(A,B);"))[0].length == 0.0


def test_draw_tree_labels_every_leaf():
    from comparem2.report import parse_newick, draw_tree, _leaves
    root = parse_newick("((A:0.1,B:0.2):0.3,C:0.4);")
    svg = draw_tree(root)
    assert svg.count("<text") == len(_leaves(root)) == 3
    assert svg.startswith("<svg")


def test_draw_tree_colours_by_cluster():
    from comparem2.report import parse_newick, draw_tree
    svg = draw_tree(parse_newick("(A:0.1,B:0.2,C:0.3);"),
                    {"A": "1", "B": "1", "C": "2"})
    import re
    assert len(set(re.findall(r'fill="(#[0-9a-f]{6})"', svg))) == 2


def test_malformed_newick_degrades_to_text(tmp_path):
    d = tmp_path / "mashtree"
    d.mkdir(parents=True)
    (d / "mashtree.newick").write_text("((((not a tree")
    body = render_report(CATALOGUE, ["mashtree"], tmp_path, Path("db"), ("A",)).read_text()
    assert "mashtree" in body  # section survives


# --- gtdbtk section ------------------------------------------------
# Written against GTDB-Tk's documented summary columns before the tool had ever
# been run here, so every one of these is about degrading rather than guessing.

_GTDB_HEADER = ("user_genome\tclassification\tclosest_genome_reference\t"
                "closest_genome_reference_radius\tclosest_genome_ani\t"
                "closest_genome_af\tclassification_method\n")
_FAECIUM = ("d__Bacteria;p__Bacillota;c__Bacilli;o__Lactobacillales;"
            "f__Enterococcaceae;g__Enterococcus;s__Enterococcus faecium")


def _gtdb_fixture(tmp_path, body: str, header: str = _GTDB_HEADER) -> None:
    out = tmp_path / "gtdbtk"
    out.mkdir(parents=True, exist_ok=True)
    (out / "gtdbtk.summary.tsv").write_text(header + body)


def _gtdb_html(tmp_path, samples) -> str:
    from comparem2.report import SECTIONS
    from comparem2.tools import Context

    ctx = Context(tmp_path, tmp_path / "db", 1, samples, None)
    return SECTIONS["gtdbtk"](CATALOGUE["gtdbtk"], ctx, tmp_path)


def test_gtdbtk_ranks_split_and_keep_an_empty_species():
    """A bare `s__` is GTDB-Tk declining to name a species, which the report
    has to be able to show. Dropping it would turn a result into a blank."""
    from comparem2.report import _gtdb_ranks

    assert _gtdb_ranks(_FAECIUM)[:2] == ["Bacteria", "Bacillota"]
    assert _gtdb_ranks(_FAECIUM)[-1] == "Enterococcus faecium"

    novel = _gtdb_ranks("d__Bacteria;p__Bacillota;c__;o__;f__;g__;s__")
    assert novel[0] == "Bacteria" and novel[-1] == ""

    # No prefixes at all is a value, not a lineage: GTDB-Tk writes this.
    assert _gtdb_ranks("Unclassified Bacteria") is None


def test_gtdbtk_states_the_shared_lineage_once(tmp_path):
    """Four genomes of one species should not repeat six identical ranks.

    The shared prefix is stated above the table and the columns start where the
    genomes diverge — with the species column always kept, or a single-species
    set would produce a table of no ranks at all.
    """
    samples = ("A", "B")
    _gtdb_fixture(tmp_path,
                  f"A\t{_FAECIUM}\tGCF_1\t95.0\t99.1\t0.94\tani_screen\n"
                  f"B\t{_FAECIUM}\tGCF_1\t95.0\t98.7\t0.91\tani_screen\n")
    html_out = _gtdb_html(tmp_path, samples)

    assert "share <strong>Bacteria › Bacillota › Bacilli › Lactobacillales › "\
        "Enterococcaceae › Enterococcus</strong>" in html_out
    assert ">Species<" in html_out
    assert ">Phylum<" not in html_out, "a shared rank became a column"
    assert html_out.count("Enterococcus faecium") == 2


def test_gtdbtk_shows_the_ranks_where_genomes_differ(tmp_path):
    """A set spanning two domains shares nothing, so every rank is a column."""
    samples = ("A", "M")
    _gtdb_fixture(tmp_path,
                  f"A\t{_FAECIUM}\tGCF_1\t95.0\t99.1\t0.94\tani_screen\n"
                  "M\td__Archaea;p__Methanobacteriota;c__Methanobacteria;"
                  "o__Methanobacteriales;f__Methanobacteriaceae;"
                  "g__Methanobrevibacter;s__\tGCA_2\t95.0\t89.4\t0.62\t"
                  "taxonomic_classification\n")
    html_out = _gtdb_html(tmp_path, samples)

    assert "share <strong>" not in html_out, "nothing is shared across domains"
    assert ">Domain<" in html_out and ">Species<" in html_out
    assert "Archaea" in html_out and "Bacteria" in html_out
    # The archaeon has no species name, which is a result and gets said.
    assert "1 genome carries no species name" in html_out


def test_gtdbtk_judges_ani_against_the_reference_radius(tmp_path):
    """Not against a global 95%. guidance.py is explicit that the radius is
    per-reference, so the colour has to come from the reported radius."""
    samples = ("clears", "under")
    _gtdb_fixture(tmp_path,
                  f"clears\t{_FAECIUM}\tGCF_1\t96.5\t97.0\t0.93\tani_screen\n"
                  f"under\t{_FAECIUM}\tGCF_1\t96.5\t95.4\t0.90\tani_screen\n")
    html_out = _gtdb_html(tmp_path, samples)

    assert 'title="species radius 96.50%"' in html_out
    assert "#2f855a" in html_out, "97.0 clears a 96.5 radius"
    assert "#b7791f" in html_out, "95.4 does not, even though it is above 95"


def test_gtdbtk_falls_back_when_the_columns_are_not_the_documented_ones(tmp_path):
    """This renderer was written before the tool had ever run here. If the file
    is not the summary it expects, it shows the file instead of guessing."""
    _gtdb_fixture(tmp_path, "A\td__Bacteria\n", header="genome\ttaxonomy\n")
    html_out = _gtdb_html(tmp_path, ("A",))

    assert "<table" in html_out and "taxonomy" in html_out
    assert "share <strong>" not in html_out
    assert "ANI is identity" not in html_out


def test_gtdbtk_marks_a_genome_it_classified_nothing_for(tmp_path):
    """A genome missing from the summary must still have a row: GTDB-Tk drops
    genomes that fail the marker threshold, and a silently shorter table is how
    a reader loses one."""
    _gtdb_fixture(tmp_path, f"A\t{_FAECIUM}\tGCF_1\t95.0\t99.1\t0.94\tani_screen\n")
    html_out = _gtdb_html(tmp_path, ("A", "B", "C"))

    assert ">B<" in html_out and ">C<" in html_out
    assert "2 of 3 genomes produced no output" in html_out


def test_gtdbtk_keeps_an_unparseable_classification_visible(tmp_path):
    """`Unclassified Bacteria` is not a lineage and must not be dropped."""
    _gtdb_fixture(tmp_path, "A\tUnclassified Bacteria\t\t\t\t\tANI\n")
    html_out = _gtdb_html(tmp_path, ("A",))
    assert "Unclassified Bacteria" in html_out


def test_gtdbtk_section_survives_an_absent_or_empty_file(tmp_path):
    (tmp_path / "gtdbtk").mkdir(parents=True)
    assert "No results" in _gtdb_html(tmp_path, ("A",))
    _gtdb_fixture(tmp_path, "")
    assert "No genomes classified" in _gtdb_html(tmp_path, ("A",))


def test_every_tool_has_a_renderer_or_fallback(tmp_path):
    # The fallback must cover anything without a specific section, so that no
    # tool can run and display nothing — v2's failure with 5 tools.
    from comparem2.report import SECTIONS, _fallback
    for tool in CATALOGUE:
        assert SECTIONS.get(tool.name, _fallback) is not None


# --- report layout and scale ---------------------------------------
# Everything below guards a defect found by rendering the report and measuring
# it in a browser, which is the only way most of them show up: each one
# produced valid HTML that simply read badly.


def _fixture(tmp_path, samples, *, skani=None, snp=None, amr=None,
             treecluster=None):
    """A minimal results tree. Each keyword turns on one tool's outputs."""
    for sample in samples:
        d = tmp_path / "samples" / sample / "seqkit"
        d.mkdir(parents=True)
        (d / "contigs.tsv").write_text("c1\t1000\t40.0\nc2\t400\t38.0\n")
    if skani is not None:
        d = tmp_path / "skani"
        d.mkdir(parents=True)
        (d / "ani.tsv").write_text(f"{len(skani)}\n" + "".join(
            f"{a}\t" + "\t".join("100.00" if a == b else "98.50" for b in skani)
            + "\n" for a in skani))
    if snp is not None:
        d = tmp_path / "snp-dists"
        d.mkdir(parents=True)
        (d / "snp-dists.tsv").write_text(
            "snp-dists 1.2.0\t" + "\t".join(snp) + "\n" + "".join(
                f"{a}\t" + "\t".join("0" if a == b else "412" for b in snp) + "\n"
                for a in snp))
    if amr is not None:
        for sample, classes in amr.items():
            d = tmp_path / "samples" / sample / "amrfinder"
            d.mkdir(parents=True)
            (d / "amrfinder.tsv").write_text(
                "Protein id\tClass\n" + "".join(f"p\t{c}\n" for c in classes))
    if treecluster is not None:
        d = tmp_path / "treecluster"
        d.mkdir(parents=True)
        (d / "treecluster.tsv").write_text(
            "SequenceName\tClusterNumber\n"
            + "".join(f"{k}\t{v}\n" for k, v in treecluster.items()))


def test_glyph_table_never_under_measures_a_label():
    """`_text_width` decides every gutter in every figure, so a low estimate
    clips a genome name rather than misaligning it slightly.

    Reference widths measured with `CanvasRenderingContext2D.measureText` at
    11px in the report's own font stack. The estimate must be at or above each,
    and not so far above that the gutters waste the column.
    """
    from comparem2.report import _text_width
    measured = {  # string: rendered px at 11px
        "GCF_900000000.1 (34.7%)": 143.1,
        "E1007_strain_1 (37.7%)": 119.7,
        "SRR12001982 (39.5%)": 118.8,
        "Lincosamide/Macrolide/Streptogramin": 199.2,
        "116_2_duplicate": 84.6,
        "WWWWWWWWWW": 107.1,
        "iiiiiiiiii": 27.8,
        "0000000000": 69.9,
        "abcdefghij": 55.0,
        "ABCDEFGHIJ": 69.2,
        "GC%": 26.5,
    }
    for text, actual in measured.items():
        estimate = _text_width(text, 11)
        assert estimate >= actual, f"{text!r}: {estimate:.1f} < {actual:.1f}"
        assert estimate <= actual * 1.25, f"{text!r}: {estimate:.1f} >> {actual:.1f}"


@pytest.mark.parametrize("n", [2, 40, 100])
def test_contig_figure_keeps_its_labels_inside_the_viewbox(n):
    """Regression: a constant gutter, then a gutter from an estimate that ran
    6% low, put the longest genome name two pixels off the left edge."""
    from comparem2.report import draw_contigs, _text_width, WIDTH
    rows = [(f"GCF_9{i:08d}.1", 38.0 + i % 5, [(3_000_000 - i, 38.0)])
            for i in range(n)]
    svg = draw_contigs(rows)
    size = float(re.search(r'font-size="(\d+)" fill="currentColor">[^<]*\(', svg).group(1))
    for x, text in re.findall(
            r'<text x="([0-9.]+)"[^>]*text-anchor="end"[^>]*>([^<]+)</text>', svg):
        assert float(x) - _text_width(text, size) >= 0, f"{text!r} runs off the left"
    for x in re.findall(r'<text x="([0-9.]+)"[^>]*fill-opacity="0.7">GC%', svg):
        assert float(x) + _text_width("GC%", 10) <= WIDTH, "the GC key runs off the right"


def test_tree_gutter_is_measured_not_reserved():
    """A constant 260-unit label gutter left 30% of a 944-unit tree blank for
    labels reading `116_2`, and would have clipped a long strain name."""
    from comparem2.report import draw_tree, parse_newick, WIDTH
    short = draw_tree(parse_newick("(A:0.1,B:0.2,C:0.3);"))
    long = draw_tree(parse_newick(
        "(Enterococcus_faecium_strain_AUS0004_chr:0.1,"
        "Enterococcus_faecium_strain_DO_chromosome:0.2);"))

    def rightmost_branch(svg):
        return max(float(x) for x in re.findall(r"H([0-9.]+)", svg))

    assert rightmost_branch(short) > rightmost_branch(long), \
        "short labels must leave more room for the tree"
    assert rightmost_branch(short) > WIDTH * 0.8, \
        "a tree of one-character names should use most of the width"


def test_every_section_lists_genomes_in_input_order(tmp_path):
    """Five different row orders across eleven tables meant no two sections
    could be read across. Tools emit what suits them; the report does not."""
    samples = ("zeta", "alpha", "mike")
    _fixture(tmp_path, samples,
             skani=["mike", "zeta", "alpha"],          # skani's own order
             snp=["alpha", "mike", "zeta"],            # snp-dists' own order
             amr={s: ["TETRACYCLINE"] for s in samples})
    body = render_report(CATALOGUE, ["seqkit", "skani", "snp-dists", "amrfinder"],
                         tmp_path, Path("db"), samples).read_text()
    for section in ("seqkit", "skani", "snp-dists", "amrfinder"):
        chunk = body.split(f'<h2 id="{section}">')[1].split("<h2 ")[0]
        seen = [m for m in re.findall(r"\b(zeta|alpha|mike)\b", chunk)]
        first = []
        for name in seen:  # first appearance of each
            if name not in first:
                first.append(name)
        assert first == list(samples), f"{section}: {first}"


def test_a_genome_a_tool_skipped_is_shown_rather_than_dropped(tmp_path):
    """It used to vanish, so a four-genome set silently showed three rows."""
    samples = ("A", "B", "C")
    _fixture(tmp_path, samples, amr={"A": ["MACROLIDE"], "C": ["MACROLIDE"]})
    body = render_report(CATALOGUE, ["seqkit", "amrfinder"], tmp_path,
                         Path("db"), samples).read_text()
    chunk = body.split('<h2 id="amrfinder">')[1]
    assert "1 of 3 genomes produced no output" in chunk
    assert ">B</text>" in chunk, "the skipped genome still needs its row"


def test_amrfinder_does_not_draw_a_class_called_na(tmp_path):
    """`--plus` reports virulence genes, which AMRFinderPlus writes with a
    literal `Class=NA`. Accepting any non-empty class gave them a column that
    sorted between Mercury and Quaternary Ammonium and drew as `Na`."""
    samples = ("A", "B")
    _fixture(tmp_path, samples, amr={
        # B's real burden is larger; A's row is mostly virulence.
        "A": ["NA"] * 9 + ["MACROLIDE"],
        "B": ["TETRACYCLINE", "MACROLIDE", "MERCURY", "NA"],
    })
    body = render_report(CATALOGUE, ["seqkit", "amrfinder"], tmp_path,
                         Path("db"), samples).read_text()
    chunk = body.split('<h2 id="amrfinder">')[1].split("<h2 ")[0]

    assert ">Na</text>" not in chunk and ">NA</text>" not in chunk
    assert "3 resistance classes" in chunk, "only the classed hits are classes"
    # The ramp is scaled to a real class now, not to a pile of virulence hits.
    assert "darkest at 1" in chunk
    # And the row-end totals no longer reverse the comparison. A's nine
    # virulence hits used to put it above B, which carries three real classes.
    notes = re.findall(r'<text x="163.0"[^>]*>(\d+)</text>', chunk)
    assert notes == ["1", "3"], notes
    assert "A further 10 hits carried no resistance class" in chunk
    assert "virulence" in chunk


def test_amrfinder_says_so_when_every_hit_was_unclassed(tmp_path):
    """The grid would be empty. Saying nothing was found is wrong when ten
    virulence genes were: the count has to survive into the summary."""
    samples = ("A",)
    _fixture(tmp_path, samples, amr={"A": ["NA"] * 10})
    body = render_report(CATALOGUE, ["seqkit", "amrfinder"], tmp_path,
                         Path("db"), samples).read_text()
    chunk = body.split('<h2 id="amrfinder">')[1].split("<h2 ")[0]
    assert "none carried a gene with a resistance class assigned" in chunk
    assert "A further 10 hits carried no resistance class" in chunk


def test_matrices_become_a_heatmap_before_they_stop_fitting(tmp_path):
    """A numeric cell needs ~70px, so a table of them stops fitting the column
    at about a dozen genomes. Past that the same data is drawn."""
    from comparem2.report import _NUMERIC_MATRIX_MAXIMUM as cap
    for n, expect_table in ((cap, True), (cap + 1, False)):
        samples = tuple(f"g{i:03d}" for i in range(n))
        d = tmp_path / str(n)
        _fixture(d, samples, skani=list(samples))
        body = render_report(CATALOGUE, ["seqkit", "skani"], d,
                             Path("db"), samples).read_text()
        chunk = body.split('<h2 id="skani">')[1]
        # Not a bare "98.50": the heatmap's shading key prints the same floor.
        assert (">98.50</td>" in chunk) is expect_table, f"n={n}"
        assert ('aria-label="average nucleotide identity"' in chunk) \
            is not expect_table, f"n={n}"


def test_snp_dists_is_shaded_and_loses_the_tool_version_header(tmp_path):
    """It arrived through the generic fallback, which took snp-dists' own
    version string out of the corner cell and made it a column heading."""
    samples = ("A", "B", "C")
    _fixture(tmp_path, samples, snp=list(samples))
    body = render_report(CATALOGUE, ["seqkit", "snp-dists"], tmp_path,
                         Path("db"), samples).read_text()
    chunk = body.split('<h2 id="snp-dists">')[1]
    assert "snp-dists 1.2.0" not in chunk
    assert "412" in chunk
    assert 'class="matrix" style="--rgb:' in chunk and 'class="n shade s' in chunk
    assert "shaded darkest at 0" in chunk


def test_treecluster_reports_cluster_sizes_not_a_raw_dump(tmp_path):
    samples = ("A", "B", "C", "D")
    _fixture(tmp_path, samples,
             treecluster={"C": "2", "A": "1", "D": "-1", "B": "1"})
    body = render_report(CATALOGUE, ["seqkit", "treecluster"], tmp_path,
                         Path("db"), samples).read_text()
    chunk = body.split('<h2 id="treecluster">')[1]
    assert "SequenceName" not in chunk, "the raw column names must not survive"
    assert "unclustered" in chunk, "TreeCluster's -1 is a result, not a cluster"
    assert "2 clusters across 4 genomes" in chunk
    assert "A, B" in chunk


def test_data_is_never_uppercased_by_a_stylesheet(tmp_path):
    """`th { text-transform: uppercase }` turned the row label `116_2_duplicate`
    into `116_2_DUPLICATE`, a name that no longer matched the same genome three
    sections earlier."""
    from comparem2.report import CSS
    head = CSS.split("thead th")[1].split("}")[0]
    assert "text-transform" not in head
    assert "text-transform" not in CSS.split("th, td")[1].split("}")[0]


def test_numeric_headers_sit_over_their_numbers(tmp_path):
    """`CONTIGS` was left-aligned 193px to the left of every value under it."""
    from comparem2.report import _table
    out = _table([["A", "1,000"], ["B", "20"]], header=["Genome", "Contigs"])
    assert '<th>Genome</th><th class="n">Contigs</th>' in out
    # and one absent row must not un-align the column
    out = _table([["A", "1,000"], ["B", "—"]], header=["Genome", "Contigs"])
    assert '<th class="n">Contigs</th>' in out


def test_report_has_a_table_of_contents_and_provenance(tmp_path):
    _fixture(tmp_path, ("A",))
    body = render_report(CATALOGUE, ["seqkit"], tmp_path, Path("db"), ("A",),
                         command="cm2 a.fna -o results").read_text()
    assert '<h2 id="seqkit">' in body
    assert '<a href="#seqkit">' in body
    assert '<a href="#methods">' in body
    assert "CompareM2 " in body.split("<nav")[0]
    assert "cm2 a.fna -o results" in body


def test_prose_is_capped_below_the_column_width(tmp_path):
    """The body was one 62rem block, which set every sentence at a median of
    105 characters. Tables and figures still need the whole column."""
    from comparem2.report import CSS
    # em, not rem: the cap has to resolve against each element's own font size
    # or the smallest text gets the longest lines.
    assert "--measure:40em" in CSS.replace(" ", "")
    assert "max-width: var(--measure)" in CSS.split("p, dl, ul, ol")[1].split("}")[0]


def test_tables_use_the_window_before_they_scroll():
    """The body was a centred 62rem block, so a wide table scrolled inside it
    with half a wide screen empty either side. Prose has its own measure and
    figures their drawn width, so the body itself is left-aligned and uncapped.
    """
    from comparem2.report import CSS, WIDTH
    body = CSS.split("\nbody {")[1].split("}")[0]
    assert "max-width" not in body
    assert "margin: 0;" in body          # not `0 auto`: centring wastes the left
    # What still stops at the figure width has to stop at the same one.
    assert f"--column:{WIDTH / 16:g}rem" in CSS.replace(" ", "")


def test_the_contents_line_can_wrap(tmp_path):
    """Links and separators with no whitespace between them are one word, and
    at fifteen sections it scrolled the whole page sideways on a phone."""
    _fixture(tmp_path, ("A",))
    body = render_report(CATALOGUE, ["seqkit", "mlst"], tmp_path, Path("db"),
                         ("A",)).read_text()
    nav = body.split('<nav class="toc">')[1].split("</nav>")[0]
    assert '<span class="sep">/</span> <a' in nav


def test_fallback_row_cap_grows_with_the_genome_set(tmp_path):
    """A fixed 50-row cap silently truncated any per-genome fallback table on
    a set larger than that."""
    from comparem2.report import _fallback
    samples = tuple(f"g{i}" for i in range(100))
    d = tmp_path / "gtdbtk"
    d.mkdir(parents=True)
    (d / "gtdbtk.summary.tsv").write_text(
        "user_genome\tclassification\n"
        + "".join(f"{s}\td__Bacteria\n" for s in samples))
    ctx = Context(tmp_path, Path("db"), 1, samples)
    out = _fallback(CATALOGUE["gtdbtk"], ctx, tmp_path, len(samples))
    assert out.count("<tr>") == len(samples) + 1
    assert "First" not in out


def test_the_first_column_is_never_right_aligned():
    """It holds an identifier in every table here — a genome, a partition, a
    cluster number — and one that parses as a number is still an identifier."""
    from comparem2.report import _table
    out = _table([["1", "4"], ["2", "9"]], header=["Cluster", "Genomes"])
    assert '<th>Cluster</th><th class="n">Genomes</th>' in out
    assert "<td>1</td>" in out and '<td class="n">4</td>' in out


def test_an_undesigned_table_clips_its_cells(tmp_path):
    """A tool without a renderer can emit anything. GTDB-Tk's summary is twenty
    columns, four of them a seven-rank taxonomy string, and one long cell set
    the column width for the whole table: 6,161px inside a 944px scroll strip.
    Clipping keeps the columns reachable; the value stays in the title."""
    from comparem2.report import _fallback, _UNDESIGNED_CELL_CHARS
    tax = "d__Bacteria;p__Bacillota;c__Bacilli;o__Lactobacillales;g__Enterococcus"
    assert len(tax) > _UNDESIGNED_CELL_CHARS
    d = tmp_path / "gtdbtk"
    d.mkdir(parents=True)
    (d / "gtdbtk.summary.tsv").write_text(
        f"user_genome\tclassification\nA\t{tax}\n")
    out = _fallback(CATALOGUE["gtdbtk"], Context(tmp_path, Path("db"), 1, ("A",)),
                    tmp_path, 1)
    assert '<table class="clip">' in out
    assert f'title="{tax}"' in out, "the whole value must survive in the title"
    assert "Long values are clipped" in out
    # a table the report did design is not clipped, and says nothing about it
    from comparem2.report import _table
    plain = _table([["A", tax]], header=["Genome", "Classification"])
    assert 'class="clip"' not in plain and "title=" not in plain


def _gtdbtk_fixture(tmp_path, classifications):
    """A gtdbtk summary with the columns the renderer reads."""
    cols = ["user_genome", "classification", "closest_genome_reference_radius",
            "closest_genome_ani", "closest_genome_af", "classification_method"]
    d = tmp_path / "gtdbtk"
    d.mkdir(parents=True, exist_ok=True)
    lines = ["\t".join(cols)]
    for name, classification in classifications.items():
        lines.append("\t".join([name, classification, "95.20", "97.10", "0.82",
                                "topology and ANI"]))
    (d / "gtdbtk.summary.tsv").write_text("\n".join(lines) + "\n")
    return tuple(classifications)


_EF = ("d__Bacteria;p__Bacillota;c__Bacilli;o__Lactobacillales;"
       "f__Enterococcaceae;g__Enterococcus;s__Enterococcus faecium")


def test_gtdbtk_does_not_dress_a_failure_as_a_species(tmp_path):
    """GTDB-Tk writes a bare `Unclassified Bacteria` in some failure modes.

    When every placed genome is one species the only rank column shown is
    Species, so that string landed under a `Species` heading in the same type
    as a real binomial and read as one. It has to be marked as not-a-rank.
    """
    samples = _gtdbtk_fixture(tmp_path, {
        "A": _EF, "B": _EF, "C": "Unclassified Bacteria"})
    body = render_report(CATALOGUE, ["gtdbtk"], tmp_path, Path("db"),
                         samples).read_text()
    chunk = body.split('<h2 id="gtdbtk">')[1]
    assert "<th>Species</th>" in chunk
    row = re.search(r"<tr><td>C</td>(.*?)</tr>", chunk).group(1)
    assert 'class="missing"' in row, "a failure string must not be set as a rank"
    assert "no parseable lineage" in row
    assert "came back with no parseable lineage" in chunk


def test_gtdbtk_counts_unnamed_and_unplaced_separately(tmp_path):
    """A genome GTDB-Tk placed but would not name, and one it did not place,
    are different results. Counting them together made the note account for
    half the empty-looking cells in the column."""
    samples = _gtdbtk_fixture(tmp_path, {
        "A": _EF,
        "B": _EF.rsplit(";", 1)[0] + ";s__",   # placed, unnamed
        "C": "Unclassified Bacteria",          # not placed
        "D": "Unclassified Bacteria",
    })
    body = render_report(CATALOGUE, ["gtdbtk"], tmp_path, Path("db"),
                         samples).read_text()
    chunk = body.split('<h2 id="gtdbtk">')[1]
    assert "1 genome carries no species name" in chunk
    assert "2 genomes came back with no parseable lineage" in chunk


def test_matrix_shading_is_a_class_so_dark_mode_can_differ(tmp_path):
    """An alpha that reads as a faint tint over white is nothing over #161616.

    Baked into each cell there was one ramp for both schemes, and the floor
    cell sat at a contrast ratio of 1.067 against the dark page — 1.0 being
    indistinguishable. The ramp is CSS now, so the media query owns it.
    """
    from comparem2.report import CSS, _SHADES, _numeric_matrix
    out = _numeric_matrix(["A", "B"], [[100.0, 95.0], [95.0, 100.0]],
                          "43,108,176", lambda v: f"{v:.2f}",
                          lambda v: (v - 95) / 5)
    assert 'style="--rgb:43,108,176"' in out
    assert f'class="n shade s{_SHADES}"' in out   # the 100.0 cells, full shade
    assert 'class="n shade s0"' in out            # the 95.0 cells, the floor
    assert "rgba(" not in out, "the ramp must not be baked back into the markup"

    # Every step the emitters can produce has to be defined, in both schemes.
    for i in range(_SHADES + 1):
        assert f".s{i}{{--shade:" in CSS.replace(" ", "")
    dark = CSS.split("prefers-color-scheme: dark")[2]
    assert "--shade-floor:.13" in dark.replace(" ", "")
    assert "--shade-span:.58" in dark.replace(" ", "")


def test_the_shading_legend_uses_the_same_steps_as_the_cells():
    """A key drawn from its own copy of the ramp drifts the moment one changes."""
    from comparem2.report import _ramp, _SHADES
    key = _ramp("43,108,176", "95%", "100%")
    for i in range(_SHADES + 1):
        assert f'class="shade s{i}"' in key
    assert "stop-opacity" not in key


# --- the bundled demo ----------------------------------------------

def test_demo_extracts_six_plasmids_and_one_duplicate(tmp_path):
    """The seventh input is the first one again. It costs no bytes and gives
    the report a pair that must come out at 0.00000 distance."""
    from comparem2 import demo

    paths = demo.extract(tmp_path / "demo_assemblies")
    assert [p.name for p in paths] == [*demo.PLASMIDS, demo.DUPLICATE_AS]
    assert all(p.exists() and p.stat().st_size > 0 for p in paths)

    original = (tmp_path / "demo_assemblies" / demo.DUPLICATE_OF).read_bytes()
    copy = (tmp_path / "demo_assemblies" / demo.DUPLICATE_AS).read_bytes()
    assert original == copy, "the pair is only a cross-check if it is identical"
    assert original.startswith(b">"), "and it has to be FASTA"

    # Re-extracting is what a second `--demo` does, and it must not inherit an
    # edited file from the first.
    (tmp_path / "demo_assemblies" / demo.PLASMIDS[0]).write_text(">edited\nAC\n")
    demo.extract(tmp_path / "demo_assemblies")
    assert (tmp_path / "demo_assemblies" / demo.PLASMIDS[0]).read_bytes() == original


def test_demo_runs_only_tools_that_need_no_database():
    """It must say hello without downloading 62.5 GB — and the inputs are
    plasmids, so CheckM2's completeness would be correct and useless."""
    from comparem2 import demo

    assert set(demo.TOOLS) <= {t.name for t in CATALOGUE}
    # The closure, not just the named four: a dependency would pull one in.
    for tool in CATALOGUE.closure(list(demo.TOOLS)):
        assert tool.database is None, \
            f"{tool.name} needs a database, so --demo would download one"


def test_demo_is_packaged_not_merely_present_in_the_checkout():
    """`plasmids.zip` is the only non-Python file in the package, so it needs a
    package-data declaration — without one it exists in a git checkout and
    vanishes from the installed wheel, which is the worst of both."""
    root = Path(__file__).resolve().parents[2]
    pyproject = (root / "pyproject.toml").read_text()
    assert '"comparem2.demo" = ["plasmids.zip"]' in pyproject
    assert (root / "src" / "comparem2" / "demo" / "plasmids.zip").exists()


def test_demo_takes_no_assemblies(tmp_path, capsys):
    """Rejected rather than merged: a command naming genomes that are never
    analysed should not look like it analysed them."""
    with pytest.raises(SystemExit) as excinfo:
        cli_mod.main(["--demo", "some_genome.fna", "-o", str(tmp_path / "out")])
    assert "takes no assemblies" in str(excinfo.value)


# --- carveme's solver wrapper --------------------------------------

def test_carve_scip_runs_as_a_plain_script():
    """It runs under the *tool's* interpreter, so its own package is not
    importable — the mirror of steps.py, which runs under ours."""
    from comparem2 import carve_scip

    source = Path(carve_scip.__file__).read_text()
    assert "from ." not in source and "import comparem2" not in source
    # carveme must not be imported at module level either: the catalogue
    # imports this file to name its path, and CompareM2's own environment is
    # not required to contain CarveMe.
    assert "import carveme" not in source.split("def main")[0]


def test_carveme_runs_the_wrapper_and_keeps_diamond_out_of_baktas_directory():
    """`carve` names its DIAMOND output after its input, so an input under
    bakta/ overwrote bakta/<sample>.tsv — the feature table — with BiGG hits."""
    from comparem2 import carve_scip

    ctx = Context(Path("res"), Path("db"), 1, ("A",), "A")
    argv = list(CATALOGUE["carveme"].command(ctx))
    assert argv[:2] == ["python", carve_scip.__file__]
    assert argv[argv.index("--faa") + 1] == str(Path("res/samples/A/bakta/A.faa"))
    assert argv[argv.index("--output") + 1] == str(Path("res/samples/A/carveme/A.xml"))
    assert "carve" not in argv, "carve is reached through the wrapper, not directly"

    # And the hits are declared, in carveme's directory rather than bakta's.
    outputs = CATALOGUE["carveme"].outputs(ctx)
    assert [str(p) for p in outputs] == [
        str(Path("res/samples/A/carveme/A.xml")),
        str(Path("res/samples/A/carveme/A.tsv")),
    ]


def test_link_input_points_into_the_output_directory(tmp_path):
    """The link is what moves the DIAMOND output; it has to be relative, so a
    results directory can be moved, and replaced, so a re-run cannot inherit a
    link to a genome that has gone away."""
    from comparem2.carve_scip import link_input

    faa = tmp_path / "samples" / "A" / "bakta" / "A.faa"
    faa.parent.mkdir(parents=True)
    faa.write_text(">g\nMK\n")
    model = tmp_path / "samples" / "A" / "carveme" / "A.xml"

    link = link_input(faa, model)
    assert link == model.parent / "A.faa"
    assert not link.readlink().is_absolute()
    assert link.resolve() == faa.resolve()
    # Where `carve` will put its hits, which is the point of the exercise.
    assert link.with_suffix(".tsv").parent == model.parent

    stale = link_input(faa, model)  # a second run must not fail on the link
    assert stale.resolve() == faa.resolve()


def test_link_input_does_not_eat_an_input_already_in_the_output_directory(tmp_path):
    """The link and the genome would be one path, so the unlink deletes the
    FASTA and leaves a symlink pointing at itself. Bakta's directory is never
    CarveMe's, so the pipeline cannot reach this — but the wrapper is runnable
    by hand, and it destroyed a proteome that way on 2026-09-10."""
    from comparem2.carve_scip import link_input

    faa = tmp_path / "A.faa"
    faa.write_text(">g\nMK\n")

    link = link_input(faa, tmp_path / "A.xml")
    assert link == faa
    assert not link.is_symlink()
    assert link.read_text() == ">g\nMK\n"


def test_patch_solver_disables_the_presolver_after_carveme_sets_its_limits(monkeypatch):
    """CarveMe sets limits/time and limits/gap immediately before solving, so a
    parameter set any earlier is one it overwrites."""
    from comparem2 import carve_scip

    calls = []

    class FakeProblem:
        def setParam(self, name, value):
            calls.append((name, value))

    class FakeSCIPSolver:
        def __init__(self):
            self.problem = FakeProblem()

        def solve(self, *args, **kwargs):
            calls.append(("solved", args))
            return "solution"

    module = type(sys)("reframed.solvers.scip_solver")
    module.SCIPSolver = FakeSCIPSolver
    monkeypatch.setitem(sys.modules, "reframed.solvers.scip_solver", module)

    assert carve_scip.patch_solver() == "presolving/milp/maxrounds=0"
    assert FakeSCIPSolver().solve() == "solution"
    assert calls == [("presolving/milp/maxrounds", 0), ("solved", ())]


def test_describe_solve_names_the_status_that_reframed_throws_away():
    """`timelimit` and `gaplimit` both reach CarveMe as Status.SUBOPTIMAL, and
    `allow_suboptimal=True` accepts either, so this line is the only place a
    truncated solve can be told from a converged one."""
    from comparem2.carve_scip import describe_solve

    class Truncated:
        getStatus = staticmethod(lambda: "timelimit")
        getGap = staticmethod(lambda: 0.0413)
        getPrimalbound = staticmethod(lambda: 913.5)
        getDualbound = staticmethod(lambda: 951.8)
        getSolvingTime = staticmethod(lambda: 600.4)
        getNSols = staticmethod(lambda: 3)

    line = describe_solve(Truncated())
    assert line == ("status=timelimit gap=0.0413 primal=913.5 dual=951.8 "
                    "seconds=600.4 solutions=3")
    # The distinction the whole line exists for.
    assert "status=timelimit" in line and "gaplimit" not in line


def test_describe_solve_survives_a_getter_that_is_missing_or_raises():
    """It runs after a solve that has already produced its model. A field it
    cannot fetch must cost that field only, never the reconstruction."""
    from comparem2.carve_scip import describe_solve

    class Awkward:
        getStatus = staticmethod(lambda: "optimal")

        @staticmethod
        def getGap():
            raise RuntimeError("no bound")

    line = describe_solve(Awkward())
    assert "status=optimal" in line
    assert "gap=unavailable(RuntimeError)" in line
    # getPrimalbound and the rest are absent entirely, not raising.
    assert "primal=unavailable(AttributeError)" in line
    assert len(line.split()) == 6


def test_patch_solver_logs_every_solve_it_wraps(monkeypatch, capsys):
    """The report has to come from inside the patch: CarveMe hands back a
    ReFramed Solution, by which point the SCIP status is gone."""
    from comparem2 import carve_scip

    class FakeProblem:
        def setParam(self, name, value):
            pass

        getStatus = staticmethod(lambda: "gaplimit")
        getSolvingTime = staticmethod(lambda: 43.2)

    class FakeSCIPSolver:
        def __init__(self):
            self.problem = FakeProblem()

        def solve(self, *args, **kwargs):
            return "solution"

    module = type(sys)("reframed.solvers.scip_solver")
    module.SCIPSolver = FakeSCIPSolver
    monkeypatch.setitem(sys.modules, "reframed.solvers.scip_solver", module)
    carve_scip.patch_solver()

    assert FakeSCIPSolver().solve() == "solution"
    err = capsys.readouterr().err
    assert "carve_scip: solve status=gaplimit" in err
    assert "seconds=43.2" in err


def test_patch_solver_tolerates_a_scip_that_has_no_papilo(monkeypatch, capsys):
    """`presolving/milp/maxrounds` exists only where PaPILO is linked, and the
    build without it is the one the docstring proposes as the alternative fix.
    Measured 2026-09-04: the PyPI wheel died at the first solve, exit 1, no
    model — this wrapper must never be why a working solver fails."""
    from comparem2 import carve_scip

    class NoPapilo:
        def setParam(self, name, value):
            raise KeyError("Not a valid parameter name")

        getStatus = staticmethod(lambda: "optimal")

    class FakeSCIPSolver:
        def __init__(self):
            self.problem = NoPapilo()

        def solve(self, *args, **kwargs):
            return "solution"

    module = type(sys)("reframed.solvers.scip_solver")
    module.SCIPSolver = FakeSCIPSolver
    monkeypatch.setitem(sys.modules, "reframed.solvers.scip_solver", module)
    carve_scip.patch_solver()

    assert FakeSCIPSolver().solve() == "solution", "the solve still has to happen"
    err = capsys.readouterr().err
    assert "not a parameter of this SCIP build" in err
    assert "PaPILO is not linked" in err
    # And the solve is still reported, so the two builds stay comparable.
    assert "carve_scip: solve status=optimal" in err


def test_patch_solver_reports_a_missing_backend_rather_than_failing(monkeypatch):
    """An installation solving with Gurobi or CPLEX has nothing here to patch.
    This wrapper is a speed fix and must not be why a working run fails."""
    from comparem2 import carve_scip

    monkeypatch.setitem(sys.modules, "reframed.solvers.scip_solver", None)
    assert "unavailable" in carve_scip.patch_solver()


def test_the_generated_docs_are_current():
    """The pages are derived from catalogue.py and guidance.py, so a caveat
    added to one of those leaves them stale.

    This existed only as `docs/generate.py --check` in CI, which meant a full
    green `pytest` said nothing about it: adding one sentence to mashtree's
    guidance passed 206 tests locally and turned CI red. Same comparison as
    `--check`, run where the change is made.
    """
    root = Path(__file__).resolve().parents[2]
    spec = importlib.util.spec_from_file_location(
        "cm2_docs_generate", root / "docs" / "generate.py")
    generate = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(generate)

    stale = [name for name, build in generate.PAGES.items()
             if (generate.DOCS / name).read_text() != build()]
    assert not stale, f"run python docs/generate.py: {', '.join(stale)}"


def test_hand_written_docs_name_real_tools_in_until_examples():
    """The prose pages are not generated, so their `--until` examples drift.

    All three copies of the "everything except the 60.8 GB GTDB download"
    command were wrong at once: every one omitted `biosynthesis` and two also
    omitted `carveme`, so a reader pasting it silently got fewer analyses than
    the sentence promised.
    """
    root = Path(__file__).resolve().parents[2]
    every = [t.name for t in CATALOGUE]
    without_gtdb = sorted(n for n in every if n != "gtdbtk")
    # A view is a name `--until` takes too, so naming one is not a typo.
    accepted = set(every) | {v.name for v in CATALOGUE.views}

    for page in sorted((root / "docs").glob("*.md")):
        text = page.read_text()
        if "Generated by docs/generate.py" in text:
            continue
        for block in re.findall(r"--until((?:[ \t]+[\w.-]+|[ \t]*\\\n)+)", text):
            # `--until TOOL...` in the options table is a metavariable, not a
            # tool; real tool names are lower-case.
            named = [w for w in block.replace("\\", "").split()
                     if w and w == w.lower()]
            unknown = [n for n in named if n not in accepted]
            assert not unknown, f"{page.name}: not tools: {unknown}"
            # A list this long is the "all but GTDB-Tk" example, and the whole
            # point of it is to be complete.
            if len(named) >= 10:
                assert sorted(named) == without_gtdb, (
                    f"{page.name}: missing {sorted(set(without_gtdb) - set(named))}")


def test_the_generated_docs_do_not_carry_an_absolute_path():
    """carveme's command names a file of ours, so it renders as an absolute
    path — right at runtime, and in a checked-in page it would be this
    laptop's directory layout and a `--check` failure anywhere else."""
    page = (Path(__file__).resolve().parents[2]
            / "docs" / "30 what analyses does it do.md").read_text()
    for script in ("carve_scip", "biosynthesis"):
        assert f"python src/comparem2/{script}.py" in page
        assert f"/src/comparem2/{script}.py" not in page


# --- biosynthesis --------------------------------------------------

def test_biosynthesis_runs_as_a_plain_script():
    """Same rule as carve_scip: the tool's interpreter, so its own package is
    not importable. And `reframed` stays out of the module level, because
    report.py imports the panel from here in a process with no solver."""
    from comparem2 import biosynthesis

    source = Path(biosynthesis.__file__).read_text()
    assert "from ." not in source and "import comparem2" not in source
    # Unindented import lines only — the docstring names reframed, and has to.
    top = [line for line in source.splitlines()
           if re.match(r"^(import|from)\s", line)]
    assert top and not any("reframed" in line for line in top), top


def test_biosynthesis_reads_the_model_and_writes_two_tables():
    from comparem2 import biosynthesis

    ctx = Context(Path("res"), Path("db"), 1, ("A",), "A")
    argv = list(CATALOGUE["biosynthesis"].command(ctx))
    assert argv[:2] == ["python", biosynthesis.__file__]
    assert argv[argv.index("--model") + 1] == str(Path("res/samples/A/carveme/A.xml"))
    # Its own directory, never carveme's: an undeclared file in another tool's
    # output directory is what overwrote Bakta's feature table once already.
    assert [str(p) for p in CATALOGUE["biosynthesis"].outputs(ctx)] == [
        str(Path("res/samples/A/biosynthesis/A.tsv")),
        str(Path("res/samples/A/biosynthesis/A.media.tsv")),
    ]


def test_the_panel_avoids_salvage_only_probe_targets():
    """Three targets were tried and rejected against a curated model, because
    the compound on the vitamin bottle is not the one the pathway ends at:
    free thiamine, folate and lipoate are salvage substrates. Probing `thm`
    called E. coli a thiamine auxotroph."""
    from comparem2.biosynthesis import PANEL

    ids = {c.bigg for c in PANEL}
    assert {"thm", "fol", "lipoate"}.isdisjoint(ids)
    assert {"thmpp", "thf"} <= ids


def test_the_panel_avoids_targets_that_are_the_same_answer_for_every_genome():
    """`btn` and `q8` were on the panel until 2026-09-10 and came out `none` or
    `absent` in 12 of 12 CarveMe drafts across 8 species, `de novo` only in the
    curated iML1515 — including drafts of four organisms that make biotin and
    two that use ubiquinone-8. Both routes are in the reaction database and
    carving does not keep them, so the columns were two false dependencies per
    genome. Menaquinone-8 stays: it is de novo in four S. aureus drafts and
    unreachable in every E. faecium one."""
    from comparem2.biosynthesis import PANEL

    ids = {c.bigg for c in PANEL}
    assert {"btn", "q8"}.isdisjoint(ids)
    assert "mqn8" in ids


@pytest.mark.parametrize("family", [
    {"thm", "thmmp", "thmpp"},                          # thiamine
    {"nac", "ncam", "nmn", "nad", "nadp", "nadh"},       # niacin and NAD
    {"fol", "dhf", "thf", "5mthf", "10fthf", "mlthf"},   # folate
    {"ribflv", "fmn", "fad"},                            # riboflavin
    {"pnto__R", "coa", "dpcoa", "pan4p"},                # pantothenate
    {"pydx", "pydxn", "pydam", "pydx5p", "pydxn5p"},     # B6
    {"cbl1", "cbl2", "cbi", "adocbl"},                   # cobalamin
    # Protoheme and siroheme are separate branch products of uroporphyrinogen
    # III, not forms of one nutrient, so both are on the panel. Checked rather
    # than argued: dropping either from the panel changes no verdict in any of
    # five models, and the leave-one-out result is in DECISIONS.md.
    {"pheme", "ppp9", "hemeO", "cpppg3"},                # protoheme branch
    {"sheme", "scl", "dscl"},                            # siroheme branch
])
def test_no_two_panel_members_come_from_one_nutrient_family(family):
    """Two members of one family rescue each other, so the pair would report a
    kinase rather than a pathway — the background for the second test is the
    minimal medium plus every *other* panel compound."""
    from comparem2.biosynthesis import PANEL

    shared = family & {c.bigg for c in PANEL}
    assert len(shared) <= 1, f"{shared} are interconvertible forms of one nutrient"


def test_the_panel_is_unique_and_fully_grouped():
    from comparem2.biosynthesis import (AMINO_ACID, COFACTOR, PANEL, QUINONE)

    ids = [c.bigg for c in PANEL]
    assert len(ids) == len(set(ids)) == 30
    assert sum(1 for c in PANEL if c.group == AMINO_ACID) == 20
    assert {c.group for c in PANEL} == {AMINO_ACID, COFACTOR, QUINONE}
    for compound in PANEL:
        assert compound.name and not compound.name.startswith("M_")


def test_the_anaerobic_media_are_derived_rather_than_repeated():
    """media_db defines them as the aerobic medium minus oxygen, so deriving
    them is both shorter and the only way they cannot drift apart."""
    from comparem2.biosynthesis import AEROBE, LB, M9

    for medium in (M9, LB):
        assert AEROBE in medium
        assert len(medium) == len(set(medium))
    assert "glc__D" in M9  # the carbon source; without it M9 is salts


# --- what the solver is actually asked ------------------------------
# `medium_constraints` is a pure function precisely so this can be checked
# without a solver: a medium that leaves one exchange open returns a plausible
# number and the wrong answer.

_BY_COMPOUND = {"glc__D": "R_EX_glc__D_e", "o2": "R_EX_o2_e", "trp__L": "R_EX_trp__L_e"}
_UPPER = {"R_EX_glc__D_e": 1000.0, "R_EX_o2_e": 1000.0, "R_EX_trp__L_e": 999.0}
_DRAIN_UB = {"R_CM2_DM_trp__L": None, "R_CM2_DM_gly": 1000.0}


def _constraints(compounds, open_drain=None):
    from comparem2.biosynthesis import medium_constraints

    return medium_constraints(_BY_COMPOUND, _UPPER, _DRAIN_UB, compounds,
                              max_uptake=10.0, open_drain=open_drain)


def test_medium_opens_only_the_named_compounds():
    c = _constraints(["glc__D"])
    assert c["R_EX_glc__D_e"] == (-10.0, 1000.0)
    assert c["R_EX_o2_e"] == (0.0, 1000.0)
    assert c["R_EX_trp__L_e"] == (0.0, 999.0)


def test_medium_keeps_each_reactions_own_upper_bound():
    """This decides what is available for uptake. Secretion is not ours to
    re-decide, and a hardcoded 1000 would silently widen a bound the model set."""
    c = _constraints(["trp__L"])
    assert c["R_EX_trp__L_e"] == (-10.0, 999.0)


def test_every_drain_is_pinned_shut_and_at_most_one_reopened():
    """A drain left open is a free sink, and a free sink can relieve a
    steady-state constraint elsewhere — which would let one compound's probe
    change another's answer, and let the media table report growth the model
    cannot achieve."""
    shut = _constraints(["glc__D"])
    assert shut["R_CM2_DM_trp__L"] == (0.0, 0.0)
    assert shut["R_CM2_DM_gly"] == (0.0, 0.0)

    one = _constraints(["glc__D"], open_drain="R_CM2_DM_trp__L")
    assert one["R_CM2_DM_trp__L"] == (0.0, None)  # its own bound, unbounded here
    assert one["R_CM2_DM_gly"] == (0.0, 0.0)


def test_a_medium_compound_the_model_cannot_transport_is_skipped():
    """18 of LB's 65 compounds have no exchange in the drafts measured. Asking
    for one must not raise, and must not silently open something else."""
    c = _constraints(["glc__D", "cbl1", "pydx"])
    assert c["R_EX_glc__D_e"] == (-10.0, 1000.0)
    assert set(c) == set(_UPPER) | set(_DRAIN_UB)


# --- the report section --------------------------------------------

def _biosynthesis_fixture(tmp_path, verdicts, media=None, rescues=None):
    """`verdicts` maps sample to {compound: verdict}; anything unnamed is de_novo.

    `rescues` maps sample to the compounds whose `rescues` flag is set.
    """
    from comparem2.biosynthesis import (DE_NOVO, MEDIA_HEADER, PANEL,
                                        PANEL_HEADER, write_tsv)

    rescues = rescues or {}
    for sample, overrides in verdicts.items():
        d = tmp_path / "samples" / sample / "biosynthesis"
        helps = set(rescues.get(sample, ()))
        write_tsv(d / f"{sample}.tsv", PANEL_HEADER,
                  [(c.bigg, c.name, c.group, overrides.get(c.bigg, DE_NOVO),
                    "yes" if c.bigg in helps else "")
                   for c in PANEL])
        if media is not None:
            # A value may be a bare growth figure, a
            # (growth, missing, unreachable) triple for the source diagnostic,
            # or that plus (precursors, blocked) for the biomass one. Padded
            # rather than required, so a test says only what it is about.
            def row(name, value):
                rest = value if isinstance(value, tuple) else (value,)
                return (name, "20", "18", *rest, *("",) * (5 - len(rest)))

            write_tsv(d / f"{sample}.media.tsv", MEDIA_HEADER,
                      [row(name, value) for name, value in media[sample].items()])


def test_biosynthesis_section_summarises_and_draws_the_grid(tmp_path):
    _biosynthesis_fixture(tmp_path, {
        "A": {"trp__L": "none", "val__L": "none", "met__L": "upstream",
              "adocbl": "absent"},
        "B": {"adocbl": "absent"},
    })
    body = render_report(CATALOGUE, ["biosynthesis"], tmp_path, Path("db"),
                         ("A", "B")).read_text()
    assert "building blocks each genome can make" in body  # the figure
    assert "<h3>Growth on the reference media</h3>" not in body  # no media file
    # A: 30 - 2 none - 1 upstream - 1 absent = 26 de novo.
    assert ">26</td>" in body and ">2</td>" in body
    # The differing columns are named while the list is short enough to read.
    assert "L-Tryptophan" in body and "L-Methionine" in body


def test_biosynthesis_section_reports_that_nothing_grows(tmp_path):
    """The check CarveMe's own guidance says to make. Every draft measured so
    far grows only on the complete medium, and a reader about to run FBA on one
    has to be told."""
    zero = dict.fromkeys(("M9", "M9[-O2]", "LB", "LB[-O2]"), "0.0000")
    _biosynthesis_fixture(
        tmp_path, {"A": {}, "B": {}},
        media={"A": {**zero, "complete": "18.1086"},
               "B": {**zero, "complete": "21.0601"}})
    body = render_report(CATALOGUE, ["biosynthesis"], tmp_path, Path("db"),
                         ("A", "B")).read_text()
    assert "0 of 2 genomes grow on any defined medium" in body
    assert "18.1086" in body
    assert "Not a growth rate to quote" in body


def test_biosynthesis_section_marks_a_genome_with_no_table(tmp_path):
    """A row that is simply absent from the grid reads as a genome that makes
    everything, which is the opposite of what happened."""
    _biosynthesis_fixture(tmp_path, {"A": {"trp__L": "none"}})
    body = render_report(CATALOGUE, ["biosynthesis"], tmp_path, Path("db"),
                         ("A", "B")).read_text()
    assert "1 of 2 genomes produced no output for this tool" in body
    assert "differ between these" not in body  # one genome has nothing to compare


def test_the_four_verdicts_are_four_distinguishable_cells():
    """"Makes it itself" and "was never in the network" are the last pair of
    meanings that may look alike, and `de_novo` at the shade floor was almost
    the unshaded blank that means absent. Every verdict is covered, in both
    channels."""
    from comparem2.biosynthesis import ABSENT, DE_NOVO, NO_ROUTE, UPSTREAM
    from comparem2.report import _GLYPH_BY_VERDICT, _SHADE_BY_VERDICT

    every = {DE_NOVO, UPSTREAM, NO_ROUTE, ABSENT}
    assert set(_GLYPH_BY_VERDICT) == every
    assert len(set(_GLYPH_BY_VERDICT.values())) == 4
    # Absent is the one with no shade at all, so it is the unshaded cell.
    assert set(_SHADE_BY_VERDICT) == every - {ABSENT}
    assert _SHADE_BY_VERDICT[DE_NOVO] > 0
    assert (_SHADE_BY_VERDICT[DE_NOVO] < _SHADE_BY_VERDICT[UPSTREAM]
            < _SHADE_BY_VERDICT[NO_ROUTE])
    # And one shade step apart at least, given _grid quantises to 8 buckets.
    steps = sorted(round(v * 8) for v in _SHADE_BY_VERDICT.values())
    assert all(b - a >= 2 for a, b in zip(steps, steps[1:])), steps


def test_a_model_that_cannot_reach_nitrogen_is_named_beside_its_de_novo_count():
    """Measured 2026-09-08: four of eight showcase models could not reach
    ammonium, M9's only nitrogen source, and every one of them reported 0 of 32
    de novo. Nothing in the report said so — the media table's `present` count
    read 17 of 20, which looks fine. The de_novo column is measured on M9, so
    the qualification belongs beside that column."""
    from comparem2.report import _starved_note

    body = _starved_note({"R6": ["nitrogen"], "T4": ["carbon", "nitrogen"]}, 8)
    assert "2 of 8 models cannot use the minimal medium" in body
    assert "R6 (no nitrogen)" in body
    assert "T4 (no carbon or nitrogen)" in body
    assert "says nothing about the genome" in body
    # It does not decide between the organism and the draft, because it
    # cannot: the Methanoflorens drafts do not live on glucose at all, and the
    # pneumococci lost a transporter.
    assert "the grid cannot say which" in body
    assert "not of the organism" not in body
    # Silent when every model can eat, so the sentence means something.
    assert _starved_note({}, 8) == ""


def test_a_model_with_no_solution_on_m9_is_named_with_the_starved_ones(tmp_path):
    """The curated iNF517 is infeasible on M9 — fixed fluxes the medium cannot
    meet — and read `no route` for every compound with nothing beside the count
    to say why. That is the same failure as an unreachable element: the column
    says nothing about the genome."""
    _biosynthesis_fixture(
        tmp_path, {"A": {}, "B": {}},
        # Every probe fails on an infeasible medium, the source check too, so
        # the elements it reports are not the reason and are not named.
        media={"A": {"M9": ("infeasible", "", "carbon nitrogen"),
                     "complete": "5.2018"},
               "B": {"M9": ("0.0000", "", "carbon"), "complete": "1.0000"}})
    body = render_report(CATALOGUE, ["biosynthesis"], tmp_path, Path("db"),
                         ("A", "B")).read_text()
    assert "2 of 2 models cannot use the minimal medium" in body
    assert "A (no solution on M9)" in body
    assert "B (no carbon)" in body


def test_the_summary_counts_only_panel_compounds(tmp_path):
    """The table is the breakdown of the sentence above it, so both have to be
    over the same compounds.

    A run's tables outlive the panel that wrote them: the docs showcase was
    rendered on 2026-09-08, when biotin and ubiquinone-8 were still on it, and
    re-rendering it put `30 building blocks per genome` above a table whose rows
    summed to 32. `--report-only` exists to re-render old runs, so this is the
    expected case rather than an odd one.
    """
    from comparem2.biosynthesis import (DE_NOVO, PANEL, PANEL_HEADER,
                                        write_tsv)

    d = tmp_path / "samples" / "A" / "biosynthesis"
    write_tsv(d / "A.tsv", PANEL_HEADER,
              [(c.bigg, c.name, c.group, DE_NOVO, "") for c in PANEL]
              # Two compounds this panel no longer has, as an older run would.
              + [("btn", "Biotin", "Vitamin or cofactor", "none", ""),
                 ("q8", "Ubiquinone-8", "Quinone", "none", "")])
    body = render_report(CATALOGUE, ["biosynthesis"], tmp_path, Path("db"),
                         ("A",)).read_text()
    assert f"{len(PANEL)} building blocks per genome" in body
    # Every panel compound is de novo, and the dropped pair is not counted as
    # two extra `no route`: the row is 30/0/0/0, not 30/0/2/0.
    assert (f'<tr><td>A</td><td class="n">{len(PANEL)}</td><td class="n">0</td>'
            '<td class="n">0</td><td class="n">0</td></tr>') in body


def test_every_ceiling_compound_is_on_the_panel():
    """A ceiling names a panel compound or it names nothing: the note is rendered
    by looking the ids up in PANEL, so a typo would silently render no note at
    all rather than fail."""
    from comparem2.biosynthesis import PANEL, UNIVERSE_CEILING

    assert set(UNIVERSE_CEILING) <= {c.bigg for c in PANEL}
    # Measured 2026-09-15 against carveme 1.6.6 with universe_ceiling.py:
    # `M_adocbl_c` is in universe_archaea and bigg_universe, and in none of
    # bacteria, gramneg, grampos or cyanobacteria. It is the only one of the 30.
    assert UNIVERSE_CEILING == ("adocbl",)


def test_the_ceiling_note_fires_only_where_the_compound_came_back_negative():
    """`adocbl` is not in the bacterial reaction database, so every draft scores
    it `absent` and the cell is the same for every organism. Without the note it
    reads as an ordinary `absent` — a finding about the genome — which is the one
    verdict a reader is most likely to take at face value."""
    from comparem2.report import _ceiling_note

    body = _ceiling_note(["A", "B"], {"A": {"adocbl": "absent"},
                                      "B": {"adocbl": "none"}})
    assert "Adenosylcobalamin" in body
    assert "no draft model can produce it whatever the genome" in body
    assert "carries no comparison" in body
    # Hedged on the universe, because the compound *is* in the archaeal one.
    assert "--set carveme--universe=archaea" in body
    # Silent when the models somehow carry it, so the sentence means something.
    assert _ceiling_note(["A"], {"A": {"adocbl": "de_novo"}}) == ""
    # And silent when *any* genome answered differently, because then the claim
    # it makes — the same answer for every organism, so no comparison — is
    # false. A set carved with `--universe archaea` can contain one that does.
    assert _ceiling_note(["A", "B"], {"A": {"adocbl": "absent"},
                                      "B": {"adocbl": "de_novo"}}) == ""


def test_the_ceiling_note_reaches_a_rendered_report(tmp_path):
    """Same wiring check as the starved note: rendered from PANEL rather than
    from the TSV, so it has to survive the section actually assembling."""
    _biosynthesis_fixture(tmp_path, {"A": {"adocbl": "absent"},
                                     "B": {"adocbl": "absent"}})
    body = render_report(CATALOGUE, ["biosynthesis"], tmp_path, Path("db"),
                         ("A", "B")).read_text()
    assert "no draft model can produce it whatever the genome" in body


def test_the_starved_note_reaches_a_rendered_report(tmp_path):
    """The units above are only worth having if the wiring holds: the column is
    read from the media table, which is written by a different program."""
    _biosynthesis_fixture(
        tmp_path, {"A": {}, "B": {}},
        media={"A": {"M9": ("0.0000", "na1 nh4 ni2", "nitrogen"),
                     "complete": "18.1086"},
               "B": {"M9": ("0.0000", "mobd na1 ni2", ""),
                     "complete": "21.0601"}})
    body = render_report(CATALOGUE, ["biosynthesis"], tmp_path, Path("db"),
                         ("A", "B")).read_text()
    assert "1 of 2 models cannot use the minimal medium" in body
    assert "A (no nitrogen)" in body
    assert "B (no" not in body  # B can eat; only A is named
    # And the compounds themselves, which is what a reader checks the medium
    # definition against.
    assert "nh4" in body and "mobd" in body


class _StubProbe:
    """Enough of `_Probe` to check `unreachable_sources` without a solver.

    `reach` is the set of metabolites the probe should report reachable, so a
    source can be given an exchange and still be unreachable — which is the
    case that matters.
    """

    def __init__(self, reach, exchanges):
        from comparem2.biosynthesis import SOURCES, cytoplasmic

        self.sources = [(s.element, [cytoplasmic(f) for f in s.forms])
                        for s in SOURCES]
        self.exchanges = exchanges
        self._reach = reach

    def reaches(self, met, compounds):
        return met in self._reach


def test_an_unbounded_solve_is_producible_and_not_a_zero():
    """`Unbounded` means the demand can carry arbitrary flux, so reading every
    non-optimal status as zero flips the verdict to `none`. Measured, not
    hypothetical: pointed at the BiGG universe, whose 25,348 reactions ship
    bounded at ±inf, this probe reported carbon *and* nitrogen unreachable and
    29 of 32 panel compounds `none` — every one an unbounded LP misread. With
    the bounds capped the same model answers 32 of 32."""
    from comparem2.biosynthesis import MIN_FLUX, flux_from

    assert flux_from("Unbounded", None) == float("inf")
    assert flux_from("Unbounded", 0.0) > MIN_FLUX
    # Everything else is a zero: Infeasible genuinely is one, and Unknown and
    # Suboptimal are not knowledge — under-reporting beats inventing a route.
    for status in ("Infeasible", "Unknown", "Suboptimal",
                   "Infeasible or Unbounded", "Error"):
        assert flux_from(status, 10.0) == 0.0, status
    assert flux_from("Optimal", 10.0) == 10.0
    assert flux_from("Optimal", None) == 0.0


def test_a_growth_cell_says_why_there_is_no_number():
    """`0.0000` for an infeasible LP answers a different question. The
    complete-medium row is the report's control that the model is solvable at
    all, and a zero there cannot say so."""
    from comparem2.biosynthesis import growth_cell

    assert growth_cell("Optimal", 0.53152) == "0.5315"
    assert growth_cell("Optimal", None) == "0.0000"
    assert growth_cell("Optimal", -1e-14) == "0.0000"  # never a negative rate
    assert growth_cell("Infeasible", None) == "infeasible"
    assert growth_cell("Unbounded", 1e30) == "unbounded"
    assert growth_cell("Error", None) == "error"


def test_a_solver_that_raises_is_a_status_and_a_fresh_solver():
    """SCIP gives up on an LP now and then — 18 of the curated iAF692's 818
    solves, every time — and pyscipopt raises a bare Exception. That used to end
    the rule. It is a zero now, counted and named like any status that is not
    Optimal, and the solver is rebuilt, because reframed restores its temporary
    bounds without a try/finally and the failed solve's are still applied."""
    from comparem2.biosynthesis import ERROR, OPTIMAL, _Probe

    probe = object.__new__(_Probe)  # no reframed here, so no __init__
    probe.statuses, probe.errors, built = {}, [], []
    outcomes = [RuntimeError("SCIP: error in LP solver!"), (OPTIMAL, 2.5)]

    def fba(objective, constraints):
        outcome = outcomes.pop(0)
        if isinstance(outcome, Exception):
            raise outcome
        return outcome

    probe._fba = fba
    probe._build_solver = lambda: built.append(True)

    assert probe._solve({"R_x": 1}, {}) == (ERROR, None)
    assert built == [True]
    assert probe.errors == ["SCIP: error in LP solver!"]
    assert probe._solve({"R_x": 1}, {}) == (OPTIMAL, 2.5)
    assert probe.statuses == {ERROR: 1, OPTIMAL: 1}


def test_the_unsolved_note_gives_the_cause_its_status_has():
    """"A maintenance reaction it cannot pay" explains `infeasible` and is
    false of `error`, which is the solver giving up."""
    from comparem2.report import _unsolved_note

    assert _unsolved_note({}, 3) == ""
    infeasible = _unsolved_note({"A": "infeasible"}, 3)
    assert "1 of 3 models could not be solved" in infeasible
    assert "maintenance reaction" in infeasible and "giving up" not in infeasible
    error = _unsolved_note({"A": "error"}, 3)
    assert "giving up" in error and "maintenance" not in error


def test_the_media_table_survives_a_status_where_a_number_goes(tmp_path):
    """The report has to keep rendering, count an unsolved medium as no growth,
    and say so where it matters — the complete medium."""
    _biosynthesis_fixture(
        tmp_path, {"A": {}, "B": {}},
        media={"A": {"M9": ("infeasible", "", ""), "complete": "infeasible"},
               "B": {"M9": ("0.0000", "", ""), "complete": "21.0601"}})
    body = render_report(CATALOGUE, ["biosynthesis"], tmp_path, Path("db"),
                         ("A", "B")).read_text()
    assert "infeasible" in body
    assert "1 of 2 models could not be solved even on the complete medium" in body
    assert "0 of 2 genomes grow on any defined medium" in body


class _RescueProbe:
    """Enough of `_Probe` to check `rescuers` without a solver.

    `restores` maps a supplied compound to the blocked compounds it unblocks.
    Every medium it is asked for is recorded, so the test can assert on which
    compounds were *not* tried — which is the point of the proof below.
    """

    def __init__(self, present, restores):
        from comparem2.biosynthesis import Compound

        self.present = [Compound(b, b, "g") for b in present]
        self._restores = restores
        self.asked = []

    def reaches(self, met, compounds):
        from comparem2.biosynthesis import M9

        # Everything the background adds on top of the minimal medium, which
        # for this search is exactly the one compound under test.
        supplied = [c for c in compounds if c not in M9]
        self.asked.append((tuple(supplied), met))
        target = met.removeprefix("M_").removesuffix("_c")
        return any(target in self._restores.get(s, ()) for s in supplied)


def test_rescuers_never_asks_whether_a_de_novo_compound_rescues_anything():
    """Not an optimisation but a proof: if X is reachable from M9 plus Y and Y
    is reachable from M9, then X is reachable from M9 and would not be
    `upstream`. Skipping them is what cuts the search from about 30 solves a
    blocked compound to about 17, and to none for a model with nothing
    blocked."""
    from comparem2.biosynthesis import (DE_NOVO, NO_ROUTE, UPSTREAM, rescuers)

    found = {"ala__L": DE_NOVO, "gly": UPSTREAM, "ser__L": UPSTREAM,
             "thr__L": NO_ROUTE, "leu__L": NO_ROUTE}
    probe = _RescueProbe(["ala__L", "gly", "ser__L", "thr__L", "leu__L"],
                         {"thr__L": ("gly", "ser__L"), "gly": ("ser__L",)})

    assert rescuers(probe, found) == {"thr__L", "gly"}
    tried = {supplied[0] for supplied, _ in probe.asked}
    assert "ala__L" not in tried  # de novo, so it cannot be the missing one
    assert tried == {"gly", "ser__L", "thr__L", "leu__L"}


def test_rescuers_stops_at_the_first_hit_and_skips_a_model_with_no_block():
    """It is a yes-or-no about the compound, so one blocked compound restored
    is enough. And a model with nothing `upstream` — which is most of them —
    must not pay for the search at all."""
    from comparem2.biosynthesis import DE_NOVO, NO_ROUTE, UPSTREAM, rescuers

    found = {"gly": UPSTREAM, "ser__L": UPSTREAM, "thr__L": NO_ROUTE}
    probe = _RescueProbe(["gly", "ser__L", "thr__L"],
                         {"thr__L": ("gly", "ser__L")})
    assert rescuers(probe, found) == {"thr__L"}
    # thr__L unblocks gly, the first blocked compound tried, so ser__L is not
    # asked about for it.
    assert sum(1 for supplied, _ in probe.asked if supplied[0] == "thr__L") == 1

    quiet = _RescueProbe(["gly"], {})
    assert rescuers(quiet, {"gly": DE_NOVO}) == set()
    assert quiet.asked == []


def test_the_report_names_what_would_unblock_the_upstream_compounds(tmp_path):
    """One set per genome, not one list per blocked compound: in the E. faecium
    drafts four of six and five of nine blocked compounds have the identical
    rescuer list, so the per-compound column repeats itself."""
    _biosynthesis_fixture(
        tmp_path, {"A": {"cys__L": "upstream", "gly": "upstream",
                         "thr__L": "none", "met__L": "none"},
                   "B": {}},
        rescues={"A": ["thr__L", "met__L"]})
    body = render_report(CATALOGUE, ["biosynthesis"], tmp_path, Path("db"),
                         ("A", "B")).read_text()
    # Panel order, not the order they were found in, so the sentence is stable.
    assert "A — L-Methionine, L-Threonine" in body
    assert "B —" not in body  # nothing blocked upstream, so nothing to say
    assert "the block is shared rather than resolved" in body


def test_the_rescuer_note_is_silent_when_nothing_is_blocked_upstream(tmp_path):
    """Matched on the note's own wording rather than on "would unblock", which
    the methods section also uses — an assertion broad enough to catch the
    guidance text is not testing this function."""
    _biosynthesis_fixture(tmp_path, {"A": {"trp__L": "none"}})
    body = render_report(CATALOGUE, ["biosynthesis"], tmp_path, Path("db"),
                         ("A",)).read_text()
    assert "if the genome were given it" not in body


def test_the_report_names_what_a_model_that_did_not_grow_was_short_of(tmp_path):
    """The medium with the fewest unreachable precursors is the one where the
    answer is a metabolite rather than a pathway. Measured on the real thing:
    `116_2` misses 26 of 53 on M9 and exactly one, menaquinol-8, on LB."""
    _biosynthesis_fixture(
        tmp_path, {"A": {}},
        media={"A": {"M9": ("0.0000", "", "", "27/53", "atp gtp nad thf mql8"),
                     "LB": ("0.0000", "", "", "52/53", "mql8"),
                     "complete": "18.1086"}})
    body = render_report(CATALOGUE, ["biosynthesis"], tmp_path, Path("db"),
                         ("A",)).read_text()
    assert "A reaches 52/53 on LB: mql8" in body
    assert "27/53" not in body  # M9 is not the closest, so it is not named
    # A medium that grew has no precursor cell, so it cannot win by having
    # nothing blocked.
    assert "on complete" not in body


def test_a_long_list_of_blocked_precursors_is_counted_and_not_named(tmp_path):
    """Past a handful the model is short of a pathway, and the list stops
    being a diagnosis."""
    _biosynthesis_fixture(
        tmp_path, {"A": {}},
        media={"A": {"M9": ("0.0000", "", "", "27/53",
                            "atp gtp nad thf mql8 coa fad")}})
    body = render_report(CATALOGUE, ["biosynthesis"], tmp_path, Path("db"),
                         ("A",)).read_text()
    assert "A reaches 27/53 on M9" in body
    assert "mql8" not in body


def test_a_model_that_grew_aerobically_is_not_a_model_that_did_not_grow(tmp_path):
    """The note used to take any model with a medium it failed on, under a
    sentence calling them models that did not grow. Rendered from real tables,
    it listed the 1.5.0 E. coli draft — 4.83 h⁻¹ on LB — for failing
    anaerobically, and five of six benchmark drafts with it. Any strict aerobe
    would be. Whether a model grew is one test, shared with the summary."""
    _biosynthesis_fixture(
        tmp_path, {"ecol": {}, "efm": {}},
        media={"ecol": {"M9": "0.6744",
                        "M9[-O2]": ("0.0000", "", "", "57/60", "pe161 pe161_p pydx5p"),
                        "LB": "4.8299",
                        "LB[-O2]": ("0.0000", "", "", "58/60", "pe161 pe161_p"),
                        "complete": "47.1264"},
               "efm": {"M9": ("0.0000", "", "", "27/53", "atp gtp nad thf mql8"),
                       "LB": ("0.0000", "", "", "52/53", "mql8"),
                       "complete": "18.1086"}})
    body = render_report(CATALOGUE, ["biosynthesis"], tmp_path, Path("db"),
                         ("ecol", "efm")).read_text()
    assert "1 of 2 genomes grow on any defined medium" in body
    assert "efm reaches 52/53 on LB: mql8" in body
    assert "ecol reaches" not in body


def test_the_media_columns_are_the_media_biosynthesis_writes():
    from comparem2.biosynthesis import COMPLETE, REFERENCE_MEDIA
    from comparem2.report import _MEDIA_COLUMNS

    assert [name for name, _ in _MEDIA_COLUMNS] == [
        *(name for name, _, _ in REFERENCE_MEDIA), COMPLETE]


def test_an_older_media_table_is_read_by_name(tmp_path):
    """A table from before the precursor columns has six, and one a rule is
    still writing may stop mid-row. Read by the file's own header, both simply
    lack the later fields."""
    from comparem2.report import _read_media

    path = tmp_path / "A.media.tsv"
    path.write_text("medium\tcompounds\tpresent\tgrowth\tmissing\tunreachable\n"
                    "M9\t20\t17\t0.0000\tna1 nh4 ni2\tnitrogen\n"
                    "LB\t65\t50\tinfeasible\n"
                    "complete\t225\n")
    rows = _read_media(path)
    assert set(rows) == {"M9", "LB"}  # no growth cell yet, so no row
    assert rows["M9"].unreachable == ["nitrogen"] and rows["M9"].reached == ""
    assert rows["M9"].growth == 0.0 and rows["M9"].present == 17
    assert rows["LB"].growth is None and rows["LB"].cell == "infeasible"
    assert rows["LB"].missing == [] and rows["LB"].blocked == []


def test_the_closest_note_is_silent_when_every_model_grew(tmp_path):
    """`precursors` is empty on a medium that grew — 53 solves is eight times
    the rest of the module, and there is nothing to explain."""
    _biosynthesis_fixture(
        tmp_path, {"A": {}},
        media={"A": {"M9": "0.7033", "LB": "5.2002", "complete": "51.2313"}})
    body = render_report(CATALOGUE, ["biosynthesis"], tmp_path, Path("db"),
                         ("A",)).read_text()
    assert "was short of" not in body


def test_a_source_with_an_exchange_can_still_be_unreachable():
    """The distinction is load-bearing and was measured. Of the four showcase
    models that could not reach ammonium, three carried no `EX_nh4_e` at all —
    but `Spn_ATCC700669` carried both `EX_nh4_e` and `NH4tex` and lacked the
    periplasm-to-cytoplasm `NH4tpp`. A membership test on `probe.exchanges`
    clears that model, which was the one that reached a certified optimum with
    the most reactions in the set."""
    from comparem2.biosynthesis import M9, unreachable_sources

    # ATCC700669's shape: ammonium is in the exchange set and does not reach
    # the cytoplasm. It must still be reported.
    probe = _StubProbe({"M_glc__D_c"},
                       {"glc__D": "R_EX_glc__D_e", "nh4": "R_EX_nh4_e"})
    assert unreachable_sources(probe, M9) == ["nitrogen"]

    # And the converse, so the check is not merely inverted: reaching the
    # cytoplasm is what counts, however it got there.
    probe = _StubProbe({"M_glc__D_c", "M_nh4_c"},
                       {"glc__D": "R_EX_glc__D_e"})
    assert unreachable_sources(probe, M9) == []


def test_glucose_that_arrives_phosphorylated_has_arrived():
    """The phosphotransferase system hands glucose to the cytoplasm as glucose
    6-phosphate, so a model whose only uptake is PTS never has free glucose
    there. Probing only `glc__D_c` reported the curated S. aureus iSB619 as
    having no carbon beside 25 of 30 compounds made de novo."""
    from comparem2.biosynthesis import M9, unreachable_sources

    pts = _StubProbe({"M_g6p_c", "M_nh4_c"},
                     {"glc__D": "R_EX_glc__D_e", "nh4": "R_EX_nh4_e"})
    assert unreachable_sources(pts, M9) == []
    neither = _StubProbe({"M_nh4_c"}, {"glc__D": "R_EX_glc__D_e"})
    assert unreachable_sources(neither, M9) == ["carbon"]


def test_the_source_elements_are_m9s_own_and_carry_their_element():
    """M9 has exactly one carbon source and one nitrogen source, which is what
    makes the claim checkable. LB gets no such claim — every amino acid in it
    carries nitrogen — and the code must not invent one."""
    from comparem2.biosynthesis import LB, M9, SOURCES

    assert {s.element: s.compound for s in SOURCES} == {
        "carbon": "glc__D", "nitrogen": "nh4"}
    for source in SOURCES:
        assert source.compound in M9, source
        # The compound itself always counts as arrival; anything else is the
        # form it takes on the way in, and must be justified in SOURCES.
        assert source.forms[0] == source.compound, source
    assert dict((s.element, s.forms) for s in SOURCES)["carbon"] == ("glc__D", "g6p")
    # The reason LB is excluded, stated as a fact about LB rather than a
    # comment: it carries many nitrogen sources beyond ammonium.
    assert len([c for c in LB if c.endswith("__L")]) > 1


class _DrainModel:
    """Enough of a reframed model for `add_drains`: metabolite and reaction
    ids, an objective, and `add_reaction_from_str` for a one-metabolite drain.
    `biomass` names what the objective consumes."""

    def __init__(self, metabolites, biomass=()):
        from types import SimpleNamespace

        self._ns = SimpleNamespace
        self.metabolites = dict.fromkeys(metabolites)
        self.reactions = {}
        self._objective = {}
        if biomass:
            self.reactions["R_Growth"] = SimpleNamespace(
                stoichiometry={**{m: -1.0 for m in biomass}, "M_adp_c": 1.0})
            self._objective = {"R_Growth": 1.0}

    def get_objective(self):
        return self._objective

    def add_reaction_from_str(self, spec):
        rid, _, rest = spec.partition(": ")
        self.reactions[rid] = self._ns(stoichiometry={rest.split()[0]: -1.0})


def test_a_source_compound_absent_from_the_model_gets_no_metabolite():
    """"The metabolite is not in the network" is one of the ways a source is
    unreachable, and dropping it would report the model as fine."""
    from comparem2.biosynthesis import add_drains

    out = add_drains(_DrainModel(["M_glc__D_c"]))  # no M_g6p_c, no M_nh4_c
    assert out.sources == [("carbon", ["M_glc__D_c"]), ("nitrogen", [])]
    assert "M_nh4_c" not in out.reactions


def test_a_metabolite_asked_about_twice_gets_one_drain():
    """The amino acids are panel compounds *and* biomass precursors, and used
    to get a drain for each role. Only one drain is ever open, so the duplicate
    never changed an answer — it was one more reaction to keep shut."""
    from comparem2.biosynthesis import add_drains

    model = _DrainModel(["M_trp__L_c", "M_atp_c", "M_glc__D_c", "M_nh4_c"],
                        biomass=["M_trp__L_c", "M_atp_c"])
    out = add_drains(model)
    assert [c.bigg for c in out.present] == ["trp__L"]
    assert out.precursors == ["M_trp__L_c", "M_atp_c"]
    assert out.reactions == {"M_trp__L_c": "R_CM2_DM_trp__L_c",
                             "M_glc__D_c": "R_CM2_DM_glc__D_c",
                             "M_nh4_c": "R_CM2_DM_nh4_c",
                             "M_atp_c": "R_CM2_DM_atp_c"}
    # Nothing was added to the model but those drains.
    assert set(model.reactions) == {"R_Growth", *out.reactions.values()}


def test_a_drain_that_would_overwrite_a_model_reaction_stops_the_run():
    from comparem2.biosynthesis import add_drains

    model = _DrainModel(["M_trp__L_c"])
    model.reactions["R_CM2_DM_trp__L_c"] = object()
    with pytest.raises(SystemExit):
        add_drains(model)


def test_verdicts_try_the_minimal_medium_then_the_rest_of_the_panel():
    """`upstream` is decided on M9 plus every *other* panel compound the model
    carries. Offering a compound to itself would make every compound with an
    exchange look reachable, so the background must never contain the target."""
    from comparem2.biosynthesis import (ABSENT, DE_NOVO, M9, NO_ROUTE, PANEL,
                                        UPSTREAM, Compound, verdicts)

    class Probe:
        present = [Compound(b, b, "g") for b in ("trp__L", "gly", "ser__L")]
        asked = []

        def reaches(self, met, compounds):
            extra = set(compounds) - set(M9)
            self.asked.append((met, extra))
            # trp from nothing, gly only given serine, serine only from itself.
            return {"M_trp__L_c": True, "M_gly_c": "ser__L" in extra,
                    "M_ser__L_c": "ser__L" in extra}[met]

    probe = Probe()
    found = verdicts(probe)
    assert list(found) == [c.bigg for c in PANEL]
    assert (found["trp__L"], found["gly"], found["ser__L"]) == (
        DE_NOVO, UPSTREAM, NO_ROUTE)
    assert {found[c.bigg] for c in PANEL[20:]} == {ABSENT}
    assert all("ser__L" not in extra
               for met, extra in probe.asked if met == "M_ser__L_c")


def test_biosynthesis_section_survives_a_half_written_media_table(tmp_path):
    """The report is meant to produce a readable document from a partial run,
    and these files can be read while a rule is writing them."""
    _biosynthesis_fixture(tmp_path, {"A": {}})
    d = tmp_path / "samples" / "A" / "biosynthesis"
    (d / "A.media.tsv").write_text("medium\tcompounds\tpresent\tgrowth\nM9\t20\t18\n")
    body = render_report(CATALOGUE, ["biosynthesis"], tmp_path, Path("db"),
                         ("A",)).read_text()
    assert "<h3>Growth on the reference media</h3>" in body
    assert "0 of 1 genomes grow on any defined medium" in body


def test_the_note_names_whichever_set_of_compounds_is_shorter():
    """Which columns to look at is the point of the sentence. Within one species
    most of the panel varies and the short list is the uniform one."""
    from comparem2.report import _BIOSYNTHESIS_NAME_BUDGET, _biosynthesis_naming
    from comparem2.biosynthesis import PANEL

    few = list(PANEL[:3])
    assert _biosynthesis_naming(few).startswith(": L-Alanine")

    many = list(PANEL[:len(PANEL) - 4])
    text = _biosynthesis_naming(many)
    assert "The same in every genome" in text
    assert text.count(",") == 3  # the four that did not vary

    half = list(PANEL[:_BIOSYNTHESIS_NAME_BUDGET + 1])
    assert _biosynthesis_naming(half) == "."  # neither set is short
    assert _biosynthesis_naming([]) == "."


def test_public_files_hold_nothing_meant_for_internal():
    """What is written for the team lives in the private repository cloned at
    internal/, and this one is public (CLAUDE.md). This is the mechanical half
    of that rule: email addresses, cluster project paths and paths to files in
    internal/; naming the directory itself is fine. Names, correspondence and
    judgements of people are not mechanical, and are on whoever writes the
    text. A placeholder passes:
    `you@example.org`, `/faststorage/project/x/`, `<project>/comparem2/`."""
    root = Path(__file__).resolve().parents[2]
    try:
        listed = subprocess.run(["git", "ls-files", "-z"], cwd=root,
                                capture_output=True, check=True).stdout
    except (OSError, subprocess.CalledProcessError):
        pytest.skip("not a git checkout")

    email = re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9-]+(?:\.[A-Za-z0-9-]+)*\.[A-Za-z]{2,}")
    placeholder = re.compile(r"@(example\.(org|com)|github\.com|users\.noreply\.github\.com)$")
    # Built in two halves so that this file's own source does not match it.
    cluster = re.compile("/faststorage" + r"/project/(?!x/)[^/\s`]+")
    into_internal = re.compile(r"(?<![A-Za-z0-9_.-])internal/[A-Za-z0-9_.-]")
    may_name_internal = {".gitignore", "CLAUDE.md", "tests/unit/test_v3.py"}

    found = []
    for name in filter(None, listed.decode().split("\0")):
        try:
            text = (root / name).read_text(encoding="utf-8")
        except (UnicodeDecodeError, OSError):
            continue  # binary (the zipped genomes), or deleted but not yet staged
        found += [f"{name}: email address {m.group()}" for m in email.finditer(text)
                  if not placeholder.search(m.group())]
        found += [f"{name}: cluster path {m.group()}" for m in cluster.finditer(text)]
        if name not in may_name_internal and into_internal.search(text):
            found.append(f"{name}: cites a file in internal/")
    assert not found, "\n".join(found)
