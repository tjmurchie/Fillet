"""The embedded manual: generated excerpts are in sync with the documents, free of development history, complete for every
topic the wizard refers to, and covered by the package-data globs. Also tests the Qt-free help logic (links, glossary linking,
stages, tool detection)."""
from __future__ import annotations

import hashlib
import importlib.util
import re
import shutil
import subprocess
import sys
from pathlib import Path, PurePath

import pytest

from fillet.wizard import _toml, helpcore
from fillet.wizard.catalogue import load_catalogue

REPO_ROOT = Path(__file__).resolve().parents[1]
HELP = REPO_ROOT / "src" / "fillet" / "data" / "help"
PACKAGE_DIR = REPO_ROOT / "src" / "fillet"

FORBIDDEN = [
    re.compile(r"\b(?:19|20)\d\d-\d\d-\d\d\b"),
    re.compile(r"\bPhase\s*\d"),
    re.compile(r"\bCluster\s*\d"),
    re.compile(r"(?<![_.])\baudit(?![_.])", re.I),       # the word; file names such as plausibility_audit.tsv are fine
    re.compile(r"\b(?:previous|older|earlier) (?:behaviour|behavior|results|defaults|output)\b", re.I),
    re.compile(r"\bbefore (?:the|this) (?:feature|floor|fix|change)\b", re.I),
    re.compile(r"\blegacy\b", re.I),
    re.compile(r"\b(?:as of|since) v\d", re.I),
    re.compile(r"\bFillet v\d", re.I),
    re.compile(r"\b(?:formerly|renamed|no longer)\b|\bused to (?:be|have|do|run|work|take|require|not|only)\b", re.I),
    re.compile(r"/mnt/|/home/"),
    re.compile(r"\bv0\.\d|\bv1\b"),
    re.compile(r"\b(?=[0-9a-f]*\d)(?=[0-9a-f]*[a-f])[0-9a-f]{7,40}\b"),
    re.compile(r"~line\s*\d+"),
    re.compile(r"\b(?:tyler|murchie|claude|anthropic)\b", re.I),
]
TOPICS = ("overview", "stage0", "stage1", "stage2", "stage3", "stage4", "stage5", "mode", "samples", "databases",
          "prepare_dbs", "simulation", "site", "plausibility", "key_decisions", "advanced", "compute", "review", "launch", "reports")


@pytest.fixture(scope="module")
def build_help():
    path = REPO_ROOT / "tools" / "wizard" / "build_help.py"
    spec = importlib.util.spec_from_file_location("build_help_under_test", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _body(text: str) -> str:
    """Excerpt text without the generated header comments."""
    return re.sub(r"<!--.*?-->", "", text, flags=re.S)


# ------------------------------------------------------------------------------------------------ the build step

def test_build_help_check_passes(build_help):
    assert build_help.check() == []


def test_build_help_check_cli_exits_zero():
    proc = subprocess.run([sys.executable, str(REPO_ROOT / "tools" / "wizard" / "build_help.py"), "--check"],
                          capture_output=True, text=True, timeout=120,
                          env={"PYTHONPATH": str(REPO_ROOT / "src"), "PYTHONDONTWRITEBYTECODE": "1", "PATH": "/usr/bin:/bin"})
    assert proc.returncode == 0, proc.stdout + proc.stderr


def test_build_is_deterministic(build_help):
    first = build_help.expected_outputs()
    second = build_help.expected_outputs()
    assert first == second


def test_check_detects_a_stale_file(build_help, tmp_path, monkeypatch):
    monkeypatch.setattr(build_help, "MANUAL_DIR", tmp_path)
    monkeypatch.setattr(build_help, "GLOSSARY_PATH", tmp_path / "glossary.toml")
    problems = build_help.check()
    assert problems and all(p.startswith("missing") or p.startswith("stale") for p in problems)


def test_slice_section_ignores_headings_inside_code_fences(build_help):
    lines = ["# Top", "intro", "```", "# not a heading", "```", "## Next", "after"]
    assert build_help.slice_section(lines, "Top") == ["intro", "```", "# not a heading", "```"]
    assert build_help.slice_section(lines, "Top", include_subsections=True)[-1] == "after"
    with pytest.raises(build_help.BuildError):
        build_help.slice_section(lines, "Missing")


def test_strip_history_drops_development_paragraphs(build_help):
    patterns = build_help.compile_patterns()
    body = ["Normal sentence.", "", "Changed on 2026-03-04 after a review.", "", "- keep this", "- Phase 3 notes", "",
            "| a | b |", "|---|---|", "| 1 | 2 |", "| audit | x |"]
    kept = build_help.strip_history(build_help.split_blocks(body), patterns)
    text = build_help.render_blocks(kept, {})
    assert "Normal sentence." in text and "keep this" in text and "| 1 | 2 |" in text
    for gone in ("2026-03-04", "Phase 3", "audit"):
        assert gone not in text


def test_a_dangling_lead_in_is_dropped_with_its_removed_block(build_help):
    patterns = build_help.compile_patterns()
    kept = build_help.strip_history(build_help.split_blocks(["These are set in:", "", "See the notes of 2026-01-02 for it.", "", "End."]), patterns)
    text = build_help.render_blocks(kept, {})
    assert "set in" not in text and "End." in text


def test_links_are_rewritten_or_dropped(build_help):
    index = {"stage-3-alignment-with-last": "stage3"}
    text = build_help.render_blocks(
        [("para", ["See [the stage](FILLET_MANUAL.md#stage-3-alignment-with-last), [other](docs/other.md), "
                   "[web](https://example.org/x) and ![pic](img.png)."])], index)
    assert "[the stage](fillet-help:stage3)" in text
    assert "[other]" not in text and "other" in text
    assert "[web](https://example.org/x)" in text
    assert "pic" not in text


def test_max_paragraphs_limits_prose(build_help):
    blocks = build_help.split_blocks(["One.", "", "Two.", "", "Three."])
    assert build_help.render_blocks(blocks, {}, max_paragraphs=2) == "One.\n\nTwo."


# ------------------------------------------------------------------------------------------------ excerpt content

@pytest.mark.parametrize("topic", TOPICS)
def test_every_mapped_topic_has_a_nonempty_excerpt(topic):
    text = helpcore.excerpt_markdown(topic)
    assert text is not None and len(_body(text).strip()) > 200, topic


@pytest.mark.parametrize("path", sorted((HELP / "manual").glob("*.md")), ids=lambda p: p.name)
def test_no_excerpt_contains_development_history(path):
    body = _body(path.read_text(encoding="utf-8"))
    # fenced code is part of the manual text too: scan everything
    for pattern in FORBIDDEN:
        match = pattern.search(body)
        assert match is None, "%s: %r matches %s" % (path.name, match.group(0), pattern.pattern)


def test_glossary_has_no_development_history():
    text = (HELP / "glossary.toml").read_text(encoding="utf-8")
    body = "\n".join(line for line in text.splitlines() if not line.startswith("#"))
    for pattern in FORBIDDEN:
        assert pattern.search(body) is None, pattern.pattern


@pytest.mark.parametrize("path", sorted((HELP / "manual").glob("*.md")), ids=lambda p: p.name)
def test_excerpt_header_names_its_sources_with_the_current_hash(path):
    text = path.read_text(encoding="utf-8")
    heads = re.findall(r'<!-- source: (\S+) sha256=([0-9a-f]{64}) section "(.+?)" -->', text)
    spec = _toml.loads((HELP / "help_map.toml").read_text(encoding="utf-8"))["topics"].get(path.stem, {})
    # a topic written in help_map.toml itself (an intro and no manual sections) has no source header
    assert heads or (spec.get("intro") and not spec.get("sections")), path.name
    for doc, sha, _section in heads:
        assert hashlib.sha256((REPO_ROOT / doc).read_bytes()).hexdigest() == sha, (path.name, doc)
    assert "generated by tools/wizard/build_help.py" in text.splitlines()[0]


def test_glossary_is_generated_and_complete():
    terms = helpcore.load_glossary()
    assert len(terms) >= 60
    keys = [t.key for t in terms]
    assert len(keys) == len(set(keys))
    additions = _toml.loads((HELP / "glossary_additions.toml").read_text(encoding="utf-8"))["term"]
    for item in additions:
        assert helpcore.find_term(item["term"]).definition == item["definition"].strip()
    assert helpcore.find_term("LCA") is not None


# ------------------------------------------------------------------------------------------------ topics referenced elsewhere

def test_every_catalogue_manual_topic_exists():
    wanted = {helpcore.excerpt_topic_of(r) for r in load_catalogue().records} - {""}
    assert wanted
    missing = sorted(t for t in wanted if helpcore.excerpt_markdown(t) is None)
    assert missing == []


def test_every_wizard_page_has_an_intro():
    window = (REPO_ROOT / "src" / "fillet" / "gui" / "launch_wizard" / "window.py").read_text(encoding="utf-8")
    keys = re.findall(r'^\s*\(\d+, "([a-z_-]+)"', window, flags=re.M)
    assert len(keys) == 16
    assert keys[0] == "tutorial"
    for key in keys:
        assert helpcore.page_markdown(key) is not None, key


def test_links_in_pages_and_excerpts_resolve():
    option_ids = {r.id for r in load_catalogue().records}
    texts = {p.name: p.read_text(encoding="utf-8") for p in list((HELP / "pages").glob("*.md")) + list((HELP / "manual").glob("*.md"))}
    for name, text in texts.items():
        for target in re.findall(r"\]\(fillet-help:([^)\s]+)\)", text):
            assert helpcore.has_topic(target), (name, target)
        for target in re.findall(r"\]\(fillet-option:([^)\s]+)\)", text):
            assert target in option_ids, (name, target)
        for target in re.findall(r"\]\(fillet-glossary:([^)\s]+)\)", text):
            assert helpcore.find_term(target) is not None, (name, target)


def test_help_map_topics_match_the_files(build_help):
    mapping = build_help.load_map()
    assert set(mapping["topics"]) == set(TOPICS)
    assert sorted(p.stem for p in (HELP / "manual").glob("*.md")) == sorted(TOPICS)
    for topic, spec in mapping["topics"].items():
        assert spec.get("sections") or spec.get("intro"), topic
        for sec in spec.get("sections", []):
            assert (REPO_ROOT / sec["doc"]).is_file()


def test_section_title_overrides_the_heading(build_help, tmp_path):
    doc = tmp_path / "doc.md"
    doc.write_text("# Top\n\n## 8.2 Step 1: Hit filtering\n\nBody text here.\n\n## Next\n\nmore\n", encoding="utf-8")
    docs = build_help.Docs(tmp_path)
    plain = build_help.build_topic("t", {"sections": [{"doc": "doc.md", "heading": "8.2 Step 1: Hit filtering"}]}, docs, {})
    named = build_help.build_topic("t", {"sections": [{"doc": "doc.md", "heading": "8.2 Step 1: Hit filtering", "title": "Hit filtering"}]},
                                   docs, {})
    assert "## Step 1: Hit filtering" in plain and "## Hit filtering\n" in named and "Step 1" not in _body(named)


def test_the_audit_pattern_keeps_file_names_but_drops_the_word(build_help):
    patterns = build_help.compile_patterns()
    kept = build_help.render_blocks(build_help.strip_history(
        build_help.split_blocks(["The table `x.plausibility_audit.tsv` lists taxa.", "", "A full audit of the code."]), patterns), {})
    assert "plausibility_audit.tsv" in kept and "full audit" not in kept


def test_stage4_is_one_numbered_walkthrough_without_manual_step_numbers():
    full = _body(helpcore.excerpt_markdown("stage4"))
    text = full.split("The sections below give the detail", 1)[0]
    assert [int(n) for n in re.findall(r"^(\d+)\. \*\*", text, flags=re.M)] == list(range(1, 11))
    assert not re.search(r"^#+ .*\bStep \d", full, flags=re.M)
    assert "A worked example." in text


def test_overview_ends_with_the_suite_paragraph_and_names_refking():
    text = _body(helpcore.excerpt_markdown("overview")).strip()
    assert "TackleBox" in text.split("\n\n")[-1]
    assert "RefKing" in text and "UniqWeight" in text


def test_reports_topic_shows_the_output_tree_and_stage_box_opens_it():
    text = _body(helpcore.excerpt_markdown("reports"))
    assert "Libraries/" in text and "taxon_summary.tsv" in text and "plausibility_audit.tsv" in text
    assert helpcore.stage_by_key("outputs").topic == "reports"


def test_compute_topic_points_to_the_reports_tree_and_the_run_log():
    text = _body(helpcore.excerpt_markdown("compute"))
    assert "fillet-help:reports" in text and "fillet_launch_console.log" in text
    assert "pipeline.log" not in text and "COMMAND.txt" not in text


def test_reports_and_manual_trees_name_only_files_the_code_writes():
    text = _body(helpcore.excerpt_markdown("reports")) + (REPO_ROOT / "FILLET_MANUAL.md").read_text(encoding="utf-8")
    for name in ("COMMAND.txt", "fillet_batch.log", "pipeline.log"):
        assert name not in text, name
    reports = _body(helpcore.excerpt_markdown("reports"))
    assert "pipeline_runtime.json           stage timings" in reports and "RunData/<library>/pipeline_runtime.json" not in reports


def test_the_four_concept_panels_have_no_internal_names_or_command_walkthroughs():
    for topic in ("databases", "prepare_dbs", "plausibility", "compute"):
        text = _body(helpcore.excerpt_markdown(topic))
        for forbidden in ("include_palaeo", "genus_only_neutral", "_merged_gbif", "--skip-taxonomy", "--no-date-subdir",
                          "export BLASTDB", "kraken2-build", "screen -S", "```bash"):
            assert forbidden not in text, (topic, forbidden)


def test_stage5_lists_all_seven_evidence_lines():
    text = _body(helpcore.excerpt_markdown("stage5"))
    block = text.split("evidence lines", 1)[1]
    assert len(re.findall(r"^\d+\. \*\*", block, flags=re.M)) >= 7


# ------------------------------------------------------------------------------------------------ packaging

def test_package_data_globs_cover_every_help_file():
    tree = _toml.loads((REPO_ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    globs = tree["tool"]["setuptools"]["package-data"]["fillet"]
    files = [p for p in (HELP).rglob("*") if p.is_file() and "__pycache__" not in p.parts]
    assert files
    uncovered = []
    for path in files:
        rel = PurePath(path.relative_to(PACKAGE_DIR).as_posix())
        if not any(len(PurePath(g).parts) == len(rel.parts) and rel.match(g) for g in globs):
            uncovered.append(str(rel))
    assert uncovered == []


# ------------------------------------------------------------------------------------------------ links

def test_parse_link_schemes():
    assert helpcore.parse_link("fillet-help:stage3") == ("fillet-help", "stage3")
    assert helpcore.parse_link("fillet-option:min-bitscore") == ("fillet-option", "min-bitscore")
    assert helpcore.parse_link("fillet-glossary:run-profile") == ("fillet-glossary", "run-profile")
    assert helpcore.parse_link("fillet-glossary:Run%20profile") == ("fillet-glossary", "Run profile")
    assert helpcore.parse_link("topic:samples") == ("fillet-help", "samples")
    assert helpcore.parse_link("option:bam") == ("fillet-option", "bam")
    assert helpcore.parse_link("https://example.org") == ("", "https://example.org")
    assert helpcore.normalise_topic("key-decisions") == "key_decisions"


def test_term_key_is_stable():
    assert helpcore.term_key("Run profile") == "run-profile"
    assert helpcore.term_key("False positive (FP)") == "false-positive-fp"


# ------------------------------------------------------------------------------------------------ glossary linking

TERMS = (helpcore.Term("Run profile", "A file."), helpcore.Term("KrakenUniq", "A tool."),
         helpcore.Term("LCA (Lowest Common Ancestor)", "The node."))


def test_glossary_links_first_occurrence_only():
    out = helpcore.link_glossary("A run profile is saved. Open the Run profile again. KrakenUniq runs; KrakenUniq ends.", TERMS)
    assert out.count("(fillet-glossary:run-profile)") == 1
    assert out.count("(fillet-glossary:krakenuniq)") == 1
    assert out.startswith("A [run profile](fillet-glossary:run-profile) is saved.")


def test_glossary_skips_code_links_headings_tables_and_fences():
    text = "\n".join([
        "## The run profile heading", "", "`run profile` inline code", "[run profile](fillet-help:welcome)", "| run profile | x |",
        "```", "run profile in code", "```", "", "KrakenUniq here."])
    out = helpcore.link_glossary(text, TERMS)
    assert "fillet-glossary:run-profile" not in out
    assert "[KrakenUniq](fillet-glossary:krakenuniq)" in out


def test_glossary_single_words_are_case_exact_and_acronyms_link_by_either_part():
    out = helpcore.link_glossary("krakenuniq is lower case. The LCA step, or lowest common ancestor.", TERMS)
    assert "(fillet-glossary:krakenuniq)" not in out
    assert out.count("(fillet-glossary:lca-lowest-common-ancestor)") == 1
    assert "[LCA](fillet-glossary:lca-lowest-common-ancestor)" in out


def test_glossary_skip_argument():
    out = helpcore.link_glossary("KrakenUniq and run profile.", TERMS, skip=["krakenuniq"])
    assert "krakenuniq)" not in out and "run-profile" in out


def test_real_glossary_links_a_stage_excerpt():
    linked = helpcore.link_glossary(helpcore.excerpt_markdown("stage1"))
    assert "(fillet-glossary:" in linked
    assert linked.count("(fillet-glossary:krakenuniq)") <= 1


# ------------------------------------------------------------------------------------------------ option cards

def test_option_card_has_the_expected_parts_and_hides_maintainer_fields():
    rec = load_catalogue().find("min-kraken-unique-kmers")
    card = helpcore.option_card_markdown(rec, default_text="default: 50 (built in)", recommended="50")
    assert card.startswith("## ")
    for part in ("**Default.** 50 (built in)", "**Status:**", "**Recommended.** 50", "**Why this default.**",
                 "**When to change it.**", "Read the manual section about this"):
        assert part in card, part
    assert "(fillet-help:" in card
    assert not rec.source or rec.source not in card
    assert not rec.draft or rec.draft not in card


def test_option_card_without_defaults_still_renders():
    rec = load_catalogue().find("bam")
    card = helpcore.option_card_markdown(rec)
    assert card.startswith("## ") and "**Default.**" not in card


# ------------------------------------------------------------------------------------------------ stages and tools

def test_stage_model():
    assert [s.key for s in helpcore.STAGES] == ["reads", "stage0", "stage1", "stage2", "stage3", "stage4", "stage5", "outputs"]
    assert all(s.sentence.endswith(".") and s.sentence.count(". ") == 0 for s in helpcore.STAGES)
    assert helpcore.stage_by_number(3).topic == "stage3" and helpcore.stage_by_number(None) is None
    assert helpcore.stage_by_number(2).title == "RefKing"
    assert not any("subset" in (s.title + s.subtitle + s.sentence).lower() for s in helpcore.STAGES)
    assert helpcore.stage_by_key("reads").topic == "overview"
    for stage in helpcore.STAGES:
        assert helpcore.has_topic(stage.topic)


@pytest.mark.parametrize("workflow,options,expected", [
    ("batch", {}, ["reads", "stage0", "stage1", "stage2", "stage3", "stage4", "stage5", "outputs"]),
    ("metagenome", {}, ["reads", "stage0", "stage1", "stage2", "stage3", "stage4", "stage5", "outputs"]),
    ("classify", {}, ["stage4", "stage5", "outputs"]),
    ("metagenome", {"from-stage": "classify"}, ["stage4", "stage5", "outputs"]),
    ("metagenome", {"from-stage": "align"}, ["stage3", "stage4", "stage5", "outputs"]),
    ("metagenome", {"from-stage": "screen"}, ["stage1", "stage2", "stage3", "stage4", "stage5", "outputs"]),
    ("prepare-databases", {}, []),
])
def test_active_stages_per_workflow(workflow, options, expected):
    assert helpcore.active_stage_keys(workflow, options) == expected


def test_detect_tools_uses_the_lookup_and_flags_required_ones():
    found = {"fastp": "/x/fastp", "lastal": "/x/lastal"}
    statuses = helpcore.detect_tools(found.get)
    by = {s.name: s for s in statuses}
    assert by["fastp"].found and not by["lastdb"].found and not by["lastdb"].required
    assert by["lastdb"].level_text == "needed unless an existing LAST database is reused"
    assert by["blastdbcmd"].level_text.startswith("needed to build the reference database")
    assert by["AdapterRemoval"].level_text == "optional" and by["lastal"].level_text == "needed"
    assert helpcore.missing_required(statuses) == []
    assert helpcore.missing_required(helpcore.detect_tools({}.get)) == ["fastp", "lastal"]


def test_detect_tools_default_lookup_is_shutil_which(monkeypatch):
    monkeypatch.setattr(helpcore, "extra_bin_dirs", lambda: [])
    monkeypatch.setattr(shutil, "which", lambda name: "/fake/" + name if name == "fastp" else None)
    by = {s.name: s for s in helpcore.detect_tools()}
    assert by["fastp"].path == "/fake/fastp" and by["lastal"].path is None


def test_tool_versions_take_the_first_output_line():
    class Proc:
        stdout = ""
        stderr = "\nfastp 0.23.4\nmore\n"

    calls = []

    def runner(cmd, **kwargs):
        calls.append(cmd)
        return Proc()

    statuses = helpcore.detect_tools({"fastp": "/x/fastp"}.get)
    assert helpcore.tool_versions(statuses, runner) == {"fastp": "fastp 0.23.4"}
    assert calls == [["/x/fastp", "--version"]]


def test_tool_versions_survive_a_failing_tool():
    def runner(cmd, **kwargs):
        raise OSError("no")

    statuses = helpcore.detect_tools({"fastp": "/x/fastp"}.get)
    assert helpcore.tool_versions(statuses, runner) == {"fastp": "version unknown"}


# ------------------------------------------------------------------------------------------------ the full manual

def test_full_manual_target_prefers_the_local_file(monkeypatch):
    assert helpcore.manual_path() is not None            # the test runs from a source checkout
    assert helpcore.full_manual_target().endswith("FILLET_MANUAL.md")
    monkeypatch.setattr(helpcore, "repository_root", lambda: None)
    assert helpcore.full_manual_target() == helpcore.repository_url()
    assert helpcore.repository_url().startswith("https://")
