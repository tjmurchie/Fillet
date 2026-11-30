"""Build the machine-owned wizard option catalogue.

Reads the live argparse tree (batch, metagenome, classify and the database
preparation commands), `default_config.toml` (live and commented opt-in keys with
their preceding comment block), the quick-LCA flag join (`QUICK_LCA_FLAGS`) and the
batch sheet definitions in `fillet.batchmeta`, and writes
`src/fillet/data/wizard/catalogue_generated.json` (deterministic, sorted).

Usage (from the repository root, with PYTHONPATH=src):
    python tools/wizard/build_catalogue.py            # (re)write the generated file
    python tools/wizard/build_catalogue.py --check    # exit 1 if the committed file is stale
    python tools/wizard/build_catalogue.py --seed-text PATH
        # write an initial hand-editable catalogue_text.toml (refuses to overwrite)

The generated file is never edited by hand. The text file is human-owned.
"""
from __future__ import annotations

import argparse
import hashlib
import inspect
import json
import re
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

REPO_ROOT = Path(__file__).resolve().parents[2]
GENERATED_PATH = REPO_ROOT / "src" / "fillet" / "data" / "wizard" / "catalogue_generated.json"
TEXT_PATH = REPO_ROOT / "src" / "fillet" / "data" / "wizard" / "catalogue_text.toml"

CATALOGUE_VERSION = "1.0"
WORKFLOWS = ["batch", "metagenome", "classify"]
PREPARE_COMMANDS = ["download-nt", "update-taxonomy", "build-nt-index", "build-kraken-db", "check-db",
                    "plausibility"]
# Preparation commands whose options belong to the site workflow (their ids start with "site.").
SITE_COMMANDS = ("plausibility",)
RUNTIME = "RUNTIME"
THREADS_MASK = "<DEFAULT_THREADS>"

LEVELS = ["key", "common", "advanced", "expert"]
STATUSES = ["validated-default", "opt-in", "experimental", "deprecated", "unwired", "provisional"]
PAGES = [
    "welcome", "mode", "samples", "databases", "prepare-dbs", "site", "plausibility",
    "key-decisions", "advanced", "compute", "review", "launch",
]
# (id, title, stage or None). Order = display order on the Advanced page.
GROUPS: List[Tuple[str, str, Optional[int]]] = [
    ("inputs", "Inputs", None),
    ("databases", "Databases and references", None),
    ("compute", "Compute and run control", None),
    ("preprocessing", "Preprocessing (Stage 0)", 0),
    ("screening", "Screening (Stage 1)", 1),
    ("reference-db", "Reference database build (Stage 2)", 2),
    ("alignment", "Alignment (Stage 3)", 3),
    ("hit-filters", "Hit filters", 4),
    ("scoring-weights", "Scoring weights", 4),
    ("assignment-em", "Assignment, EM and entropy", 4),
    ("authenticity", "Authenticity and composite gate (Stage 5)", 5),
    ("damage", "Damage (incl. recovery)", 4),
    ("stack-ses", "Stack and SES filters", 4),
    ("blanks-controls", "Blanks and controls", 4),
    ("plausibility", "Plausibility fine-tuning", 4),
    ("deconvolution", "Deconvolution and mini-DB", 4),
    ("outputs", "Outputs and viewer", None),
    ("read-ledger", "Read ledger", None),
    ("simulation-benchmark", "Simulation and benchmarking", None),
    ("sample-sheet", "Sample sheet columns", None),
    ("prepare", "Set up databases", None),
    ("site", "Set up a site", None),
    ("experimental", "Experimental", None),
]

# Per-row override columns of the batch sheet that are read by
# `fillet.batchmeta.load_batch_metadata` but are not part of the template headers.
HIDDEN_SHEET_COLUMNS: Dict[str, str] = {
    "bam_path": "Absolute path to a BAM file used instead of FASTQ R1/R2 for this library.",
    "from_stage": "Start this library at a later pipeline stage instead of Stage 0 (for resuming or reclassifying).",
    "maf_path": "Existing alignment (MAF) to classify for this library; used with from_stage.",
    "taxid_file": "Per-library file of taxids that replaces Stage 1 screening for this library.",
    "last_db_prefix": "Per-library prebuilt LAST database prefix that replaces the shared database for this library.",
    "skip_build_db": "TRUE/FALSE: reuse the LAST database named in last_db_prefix instead of building one.",
}
# Alternative column spellings accepted by the sheet reader: alias -> canonical column.
SHEET_ALIASES: Dict[str, str] = {
    "age_bp": "age_BP",
    "age_years_bp": "age_BP",
    "site_country": "country",
}

# Opt-in / experimental / unwired seeds for catalogue_text.toml (status only; the text
# file is the source of truth once seeded).
OPT_IN_PATTERNS = [
    r"^config\.damage\.recovery\.",
    r"entropy_ceiling", r"entropy_pullup", r"cap_at_order", r"cap_at_lca",
    r"skip_single_genus", r"walk_posterior_tolerance", r"cross_clade_tie",
    r"windows_capped_composite", r"composite_damage_weight_fungi",
    r"ancient_damage_threshold", r"outside_best_hit_floor_min_score_margin",
    r"blank_rate_ratio", r"ref_taxid_mode", r"genus_evidence_alpha",
    r"isolated_penalty_mode", r"unconfigured_rank_",
]
OPT_IN_IDS = {"cross-clade-graduated", "anchor-pull", "anchor-pull-max-per-seed",
              "anchor-pull-max-descendants", "composite-damage-weight-fungi"}
EXPERIMENTAL_IDS = {"dirichlet-alpha", "damage-weight", "taxon-damage-weight"}
EXPERIMENTAL_CONFIG_KEYS = {"taxon_damage_likelihood_weight"}
UNWIRED_NOTES = {
    "threads-per-sample": ("unwired", "No effect in `fillet batch`: samples run one at a time with all threads. "
                                       "Use `batch-metagenome` for concurrency."),
    "evalue": ("unwired", "Recorded only. This pipeline aligns with LAST: use --last-min-score."),
    "generate-template": ("unwired", "Not an option of a run: offered as a button on the Samples page."),
}

# Design 5.3: the 13 key records and the common list.
KEY_IDS = [
    "ref-mode", "ref-scope", "min-kraken-unique-kmers", "damage-mode",
    "min-composite-authenticity", "composite-version", "min-direct-reads",
    "per-sample-plausibility", "shared-db", "mode", "threads",
    "sheet.is_control", "sheet.udg_treatment",
]
COMMON_FLAGS = """
--preprocess-tool --min-length --no-dedup --no-adapter-check --track-dropped-reads --platform --poly-g-trim
--screener --max-kraken-dup-rate --taxid-file --nt-index --max-seqs-per-taxon --parallel-chunks --chunk-timeout
--custom-ref-fasta --custom-ref-taxid-map --skip-build-db --last-db-prefix --last-db-prefix-base --uniqweight
--uniqueness-index --last-train-file --resume --chunk-size --em-iterations --min-direct-reads
--min-composite-authenticity --composite-version --min-node-posterior --regional-prior-weight --fossil-table
--regional-taxa --plausible-taxa --never-implausible --captive-prone --gbif-palaeo-conflict --pollen-max-tier
--no-merge --comparison-name --no-viewer --no-sqlite-viewer --max-viewer-reads --no-supplementary-report
--no-damage-plots --read-ledger --log-file --benchmark --stop-on-error --yes
--simulation --simulation-nt-index --simulation-ground-truth-manifest --simulation-min-resolution-fraction
--simulation-metadata
""".split()
# Additional common records seeded because the key decisions and the run setup pages edit them.
EXTRA_COMMON_IDS = [
    "min-kraken-reads", "kraken-db", "last-m", "config.damage.ancient_damage_threshold",
    "config.assignment.outside_best_hit_floor", "config.assignment.outside_best_hit_floor_min_score_margin",
    "metadata", "outdir", "sample-id", "fastq-r1", "fastq-r2", "bam", "query", "input",
    "nodes", "names", "taxonomy-tsv", "blast-db-dir", "sample-sheet", "config",
]


# ---------------------------------------------------------------------------
# Import guard
# ---------------------------------------------------------------------------

def _import_fillet():
    import fillet  # noqa: WPS433

    pkg = Path(fillet.__file__).resolve().parent
    expected = (REPO_ROOT / "src" / "fillet").resolve()
    if pkg != expected:
        sys.stderr.write(
            "build_catalogue: imported fillet from %s but this tool lives in %s.\n"
            "Run with PYTHONPATH=%s\n" % (pkg, REPO_ROOT, REPO_ROOT / "src")
        )
        sys.exit(2)
    return pkg


# ---------------------------------------------------------------------------
# CLI introspection
# ---------------------------------------------------------------------------

def _norm_action(act) -> str:
    name = type(act).__name__.lstrip("_")
    table = {
        "StoreAction": "store", "StoreTrueAction": "store_true", "StoreFalseAction": "store_false",
        "AppendAction": "append", "StoreConstAction": "store_const", "CountAction": "count",
        "BooleanOptionalAction": "boolean_optional", "ExtendAction": "extend",
        # cli._EnvFlagAction: a store_true switch (nargs=0, default False) that also exports an environment variable.
        "EnvFlagAction": "store_true",
    }
    return table.get(name, name.lower())


def _json_default(value: Any, runtime_threads: Optional[int], is_threads: bool) -> Any:
    import argparse as ap

    if value is ap.SUPPRESS:
        return "<SUPPRESS>"
    if is_threads and runtime_threads is not None and value == runtime_threads and not isinstance(value, bool):
        return RUNTIME
    try:
        json.dumps(value)
    except TypeError:
        return repr(value)
    return value


def _help_text(act, runtime_threads: Optional[int], default_is_runtime: bool) -> str:
    import argparse as ap

    raw = act.help
    if raw is None or raw is ap.SUPPRESS:
        return ""
    params = dict(vars(act))
    if params.get("choices") is not None:
        params["choices"] = ", ".join(str(c) for c in params["choices"])
    try:
        text = raw % params
    except (KeyError, ValueError, TypeError):
        text = raw.replace("%%", "%")
    if default_is_runtime and runtime_threads is not None:
        text = re.sub(r"\b%d\b" % runtime_threads, THREADS_MASK, text)
    return " ".join(text.split())


def collect_cli_entries(parser) -> List[Dict[str, Any]]:
    """One entry per (command, argparse action) for the commands in scope."""
    import argparse as ap

    from fillet import cli as fcli

    runtime_threads = getattr(fcli, "_DEFAULT_THREADS", None)
    subs: Dict[str, Any] = {}
    for act in parser._actions:
        if isinstance(act, ap._SubParsersAction):
            for name, sp in act.choices.items():
                subs[name] = sp
    entries: List[Dict[str, Any]] = []
    for command in WORKFLOWS + PREPARE_COMMANDS:
        sp = subs[command]
        titles: Dict[int, str] = {}
        for grp in sp._action_groups:
            for a in grp._group_actions:
                titles[id(a)] = grp.title or ""
        for act in sp._actions:
            if isinstance(act, (ap._HelpAction, ap._SubParsersAction)):
                continue
            longs = [s for s in act.option_strings if s.startswith("--")]
            if not longs:
                raise SystemExit("build_catalogue: %s has an action without a long flag: %r"
                                 % (command, act.option_strings or act.dest))
            is_threads = "--threads" in act.option_strings
            default = _json_default(act.default, runtime_threads, is_threads)
            choices = None
            if act.choices is not None:
                choices = [c if isinstance(c, (int, float, str, bool)) else repr(c) for c in act.choices]
            typ = ""
            if act.type is not None:
                typ = getattr(act.type, "__name__", None) or str(act.type)
            entries.append({
                "command": command,
                "scope": "run" if command in WORKFLOWS else ("site" if command in SITE_COMMANDS else "prepare"),
                "option_strings": list(act.option_strings),
                "primary": longs[0],
                "dest": act.dest,
                "action": _norm_action(act),
                "nargs": act.nargs if act.nargs is None or isinstance(act.nargs, (int, str)) else repr(act.nargs),
                "type": typ,
                "choices": choices,
                "default": default,
                "required": bool(getattr(act, "required", False)),
                "group": titles.get(id(act), ""),
                "help": _help_text(act, runtime_threads, default == RUNTIME),
            })
    return entries


def _concept_of(primary: str) -> Tuple[str, bool]:
    name = primary[2:]
    if name.startswith("no-") and len(name) > 3:
        return name[3:], True
    return name, False


def build_cli_records(entries: List[Dict[str, Any]], quick: Dict[str, Tuple[str, str]]) -> List[Dict[str, Any]]:
    # Pass 1: detect `--no-X` entries whose positive partner (if any) has a different dest.
    by_cmd_concept: Dict[Tuple[str, str, str], Dict[str, set]] = {}
    for e in entries:
        concept, neg = _concept_of(e["primary"])
        e["concept"], e["negated"] = concept, neg
        slot = by_cmd_concept.setdefault((e["scope"], e["command"], concept), {"pos": set(), "neg": set()})
        slot["neg" if neg else "pos"].add(e["dest"])
    conflicted = set()
    for (scope, command, concept), slot in by_cmd_concept.items():
        if slot["pos"] and slot["neg"] and slot["pos"] != slot["neg"]:
            conflicted.add((scope, command, concept))
    for e in entries:
        keep_no = e["negated"] and (e["scope"], e["command"], e["concept"]) in conflicted
        base = e["primary"][2:] if keep_no else e["concept"]
        e["id"] = {"prepare": "prepare.", "site": "site."}.get(e["scope"], "") + base

    # Pass 2: group entries by id (preserving command order).
    groups: Dict[str, List[Dict[str, Any]]] = {}
    for e in entries:
        groups.setdefault(e["id"], []).append(e)

    records: List[Dict[str, Any]] = []
    claimed: Dict[Tuple[str, str], str] = {}
    for rid, ents in groups.items():
        first = ents[0]
        scope = first["scope"]
        commands: List[str] = []
        flags: List[str] = []
        per_command: Dict[str, Dict[str, Any]] = {}
        for e in ents:
            if e["command"] not in commands:
                commands.append(e["command"])
            for s in e["option_strings"]:
                if s not in flags:
                    flags.append(s)
                key = (e["command"], s)
                if key in claimed and claimed[key] != rid:
                    raise SystemExit("build_catalogue: flag %s of %s claimed by %s and %s"
                                     % (s, e["command"], claimed[key], rid))
                claimed[key] = rid
            pc = per_command.setdefault(e["command"], {"dest": e["dest"], "flags": [],
                                                       "argparse_default": e["default"], "group": e["group"]})
            for s in e["option_strings"]:
                if s not in pc["flags"]:
                    pc["flags"].append(s)
            if e["negated"]:
                pc["inverse_dest_default"] = e["default"]
        pos = [e for e in ents if not e["negated"]]
        neg = [e for e in ents if e["negated"]]
        primary_e = pos[0] if pos else neg[0]
        positive_flag = pos[0]["primary"] if pos else None
        inverse = neg[0]["primary"] if neg else None
        action = primary_e["action"]
        is_bool_action = {e["action"] for e in ents} <= {"store_true", "store_false"}
        is_boolean_optional = {e["action"] for e in ents} == {"boolean_optional"}
        if is_boolean_optional:
            # one argparse action owns both --X and --no-X (BooleanOptionalAction)
            opts = primary_e["option_strings"]
            positive_flag = next((s for s in opts if s.startswith("--") and not s.startswith("--no-")), positive_flag)
            inverse = next((s for s in opts if s.startswith("--no-")), inverse)
        bool_default = None
        if is_boolean_optional:
            d = primary_e["default"]
            bool_default = d if isinstance(d, bool) else None
        elif is_bool_action:
            ref = neg[0] if neg else pos[0]
            d = ref["default"]
            if isinstance(d, bool):
                if neg:
                    bool_default = d if ref["action"] == "store_false" else (not d)
                else:
                    bool_default = d
        # Which command-level attributes differ between commands?
        attrs_differ = sorted({
            name for name in ("default", "choices", "type", "nargs", "group", "dest", "help")
            for e in ents if e[name] != primary_e[name]
        })
        cli = {
            "flags": flags,
            "positive_flag": positive_flag,
            "inverse": inverse,
            "negative_only": bool(neg) and not pos,
            "dest": primary_e["dest"],
            "action": action,
            "nargs": primary_e["nargs"],
            "type": primary_e["type"],
            "choices": primary_e["choices"],
            "argparse_default": primary_e["default"],
            "bool_default": bool_default,
            "required": any(e["required"] for e in ents),
            "group": primary_e["group"],
            "per_command": per_command,
            "differs_between_commands": [a for a in attrs_differ],
        }
        if "help" in attrs_differ:
            cli["help_by_command"] = {e["command"]: e["help"] for e in ents}
        record: Dict[str, Any] = {
            "id": rid,
            "scope": scope,
            "cli": cli,
            "config": None,
            "commands": commands,
            "help": primary_e["help"],
        }
        long_primary = primary_e["primary"]
        if scope == "run" and long_primary in quick:
            section, key = quick[long_primary]
            record["config"] = {"section": section, "key": key, "toml_default": None,
                                "comment": "", "commented_out": False, "live": False}
            cli["quick_lca"] = True
        records.append(record)
    return records


# ---------------------------------------------------------------------------
# default_config.toml
# ---------------------------------------------------------------------------

_COMMENTED_VALUE = re.compile(r'^(true|false|-?[0-9.e-]+|"[^"]*"|<[^>]*>)$')


def parse_config_keys(path: Path) -> List[Dict[str, Any]]:
    from fillet.wizard import _toml

    with open(path, "rb") as fh:
        live = _toml.load(fh)
    rows: List[Dict[str, Any]] = []
    section = ""
    header_sections: List[str] = []
    comment: List[str] = []

    def comment_text() -> str:
        parts: List[str] = []
        para: List[str] = []
        for c in comment:
            body = c[1:].strip() if c.startswith("#") else c.strip()
            if body == "":
                if para:
                    parts.append(" ".join(para))
                    para = []
            else:
                para.append(body)
        if para:
            parts.append(" ".join(para))
        return "\n\n".join(parts)

    with open(path, encoding="utf-8") as fh:
        lines = fh.read().split("\n")
    for raw in lines:
        s = raw.rstrip()
        m = re.match(r"^\[([^\]]+)\]\s*$", s)
        if m:
            section = m.group(1)
            header_sections.append(section)
            comment = []
            continue
        if s.startswith("#"):
            mk = re.match(r"^#\s*([a-z_][a-z0-9_]*)\s*=\s*(.+)$", s)
            if mk and _COMMENTED_VALUE.match(mk.group(2).strip()):
                rows.append({"section": section, "key": mk.group(1), "live": False,
                             "toml_default": None, "toml_default_raw": mk.group(2).strip(),
                             "comment": comment_text(), "commented_out": True})
                comment = []
            else:
                comment.append(s)
            continue
        if not s.strip():
            comment = []
            continue
        mk = re.match(r"^([a-z_][a-z0-9_]*)\s*=\s*(.+?)\s*$", s)
        if mk:
            key = mk.group(1)
            node: Any = live
            for part in section.split("."):
                node = node[part]
            rows.append({"section": section, "key": key, "live": True, "toml_default": node[key],
                         "comment": comment_text(), "commented_out": False})
            comment = []
    # Fill in parsed values for commented keys where possible.
    for r in rows:
        if r["commented_out"]:
            try:
                r["toml_default"] = _toml.loads("x = %s" % r["toml_default_raw"])["x"]
            except Exception:  # placeholders such as <TBD ...>
                r["toml_default"] = None
    # Every leaf of the live document must be covered by a row.
    seen = {(r["section"], r["key"]) for r in rows if r["live"]}
    headers = set(header_sections)

    def walk(prefix: str, node: Dict[str, Any]) -> None:
        for k, v in node.items():
            path = ("%s.%s" % (prefix, k)) if prefix else k
            if isinstance(v, dict) and path in headers:
                walk(path, v)
            elif (prefix, k) not in seen:
                raise SystemExit("build_catalogue: live key %s.%s was not found by the line scanner" % (prefix, k))

    walk("", live)
    ids = [(r["section"], r["key"]) for r in rows]
    if len(ids) != len(set(ids)):
        raise SystemExit("build_catalogue: duplicate section/key rows in default_config.toml")
    return rows


def attach_config(records: List[Dict[str, Any]], cfg_rows: List[Dict[str, Any]]) -> None:
    cfg_map = {(r["section"], r["key"]): r for r in cfg_rows}
    used = set()
    for rec in records:
        c = rec["config"]
        if not c:
            continue
        row = cfg_map.get((c["section"], c["key"]))
        if row is not None:
            c["toml_default"] = row["toml_default"]
            c["comment"] = row["comment"]
            c["commented_out"] = row["commented_out"]
            c["live"] = row["live"]
            if row["commented_out"]:
                c["toml_default_raw"] = row["toml_default_raw"]
            used.add((c["section"], c["key"]))
    for row in cfg_rows:
        if (row["section"], row["key"]) in used:
            continue
        config = {"section": row["section"], "key": row["key"], "toml_default": row["toml_default"],
                  "comment": row["comment"], "commented_out": row["commented_out"], "live": row["live"]}
        if row["commented_out"]:
            config["toml_default_raw"] = row["toml_default_raw"]
        records.append({
            "id": "config.%s.%s" % (row["section"], row["key"]),
            "scope": "run",
            "cli": None,
            "config": config,
            "commands": list(WORKFLOWS),
            "help": row["comment"],
        })


# ---------------------------------------------------------------------------
# Batch sheet columns
# ---------------------------------------------------------------------------

def build_sheet_records() -> List[Dict[str, Any]]:
    from fillet import batchmeta as bm

    choices = {
        "platform": list(bm.PLATFORMS),
        "control_type": list(bm.CONTROL_TYPES),
        "udg_treatment": sorted(bm._VALID_UDG_TREATMENTS),
        "sample_type": sorted(bm._VALID_SAMPLE_TYPES),
    }
    aliases: Dict[str, List[str]] = {}
    for alias, canon in SHEET_ALIASES.items():
        aliases.setdefault(canon, []).append(alias)
    recs: List[Dict[str, Any]] = []
    for col in bm._TEMPLATE_HEADERS:
        recs.append({
            "id": "sheet.%s" % col,
            "scope": "sample",
            "cli": None,
            "config": None,
            "commands": ["batch"],
            "help": bm._TEMPLATE_DESCRIPTIONS.get(col, ""),
            "sheet": {
                "column": col,
                "hidden": False,
                "mandatory": col in bm._TEMPLATE_MANDATORY,
                "recommended": col in bm._TEMPLATE_RECOMMENDED,
                "choices": choices.get(col),
                "example": bm._TEMPLATE_EXAMPLE.get(col, ""),
                "aliases": sorted(aliases.get(col, [])),
            },
        })
    for col, desc in HIDDEN_SHEET_COLUMNS.items():
        recs.append({
            "id": "sheet.%s" % col,
            "scope": "sample",
            "cli": None,
            "config": None,
            "commands": ["batch"],
            "help": desc,
            "sheet": {"column": col, "hidden": True, "mandatory": False, "recommended": False,
                      "choices": None, "example": "", "aliases": []},
        })
    return recs


# ---------------------------------------------------------------------------
# Assemble
# ---------------------------------------------------------------------------

def build_catalogue() -> Dict[str, Any]:
    pkg = _import_fillet()
    from fillet import cli as fcli

    parser = fcli.build_parser()
    quick = {flag: (section, key) for flag, section, key, _caster in fcli.QUICK_LCA_FLAGS}
    entries = collect_cli_entries(parser)
    records = build_cli_records(entries, quick)
    cfg_path = pkg / "data" / "default_config.toml"
    attach_config(records, parse_config_keys(cfg_path))
    records.extend(build_sheet_records())
    ids = [r["id"] for r in records]
    dupes = sorted({i for i in ids if ids.count(i) > 1})
    if dupes:
        raise SystemExit("build_catalogue: duplicate record ids: %s" % ", ".join(dupes))
    records.sort(key=lambda r: r["id"])
    sha = hashlib.sha256(cfg_path.read_bytes()).hexdigest()
    return {
        "meta": {
            "catalogue_version": CATALOGUE_VERSION,
            "default_config_sha256": sha,
            "workflows": WORKFLOWS,
            "prepare_commands": PREPARE_COMMANDS,
            "levels": LEVELS,
            "statuses": STATUSES,
            "pages": PAGES,
            "groups": [{"id": g, "title": t, "stage": s} for g, t, s in GROUPS],
            "quick_lca_flags": sorted(quick),
        },
        "records": records,
    }


def render(catalogue: Dict[str, Any]) -> str:
    return json.dumps(catalogue, indent=1, sort_keys=True, ensure_ascii=False) + "\n"


# ---------------------------------------------------------------------------
# Text seeding
# ---------------------------------------------------------------------------

def _flag_to_id(flag: str) -> str:
    concept, _neg = _concept_of(flag)
    return concept


def seed_group(rec: Dict[str, Any]) -> str:
    rid = rec["id"]
    if rec["scope"] == "sample":
        return "sample-sheet"
    if rec["scope"] == "prepare":
        return "prepare"
    if rec["scope"] == "site":
        return "site"
    base = rid
    cfg = rec.get("config") or {}
    section = cfg.get("section", "")
    argparse_group = (rec.get("cli") or {}).get("group", "")
    # explicit name patterns first
    if section == "viewer":
        return "outputs"
    if re.search(r"damage-plots", base):
        return "outputs"
    if re.search(r"read-ledger", base):
        return "read-ledger"
    if re.search(r"simulation|benchmark", base):
        return "simulation-benchmark"
    if re.search(r"mini-db|clade-seqs|clade-db|deconvol|contaminants", base):
        return "deconvolution"
    if re.search(r"regional|plausib|gbif|pollen|fossil|eco[-_]|captive|palaeo|palynology", base):
        return "plausibility"
    if re.search(r"blank|control", base):
        return "blanks-controls"
    if re.search(r"damage|udg", base):
        return "damage"
    if re.search(r"composite|authenticity|min-direct-reads|min_direct_reads|min-cumulative|min_cumulative|"
                 r"confident|incongruent|min-reads-fungi|min_reads_fungi", base):
        return "authenticity"
    if re.search(r"(^|[-_.])ses([-_.]|$)|stack|windows|top-locus|top_locus|per-ref|per_ref|"
                 r"unique-references|unique_references|mean-windows|breadth", base):
        return "stack-ses"
    if re.search(r"posterior|em-|em_|entropy|dirichlet|assignment|rank|cross-clade|cross_clade|outside", base):
        return "assignment-em"
    if section == "hit_filters" or re.search(r"min-bitscore|max-evalue|min-aln|min-pident|min-qcov|min-read-len|"
                                              r"max-read-len|top-bitscore|max-hits", base):
        return "hit-filters"
    if section == "weights":
        return "scoring-weights"
    if base == "yes":
        return "compute"
    if base in ("shared-db", "last-db-prefix", "last-db-prefix-base"):
        return "databases"
    if section == "viewer" or re.search(r"viewer|merge|comparison-name|supplementary|log-file|outdir|^prefix$|"
                                         r"emit-unaligned|verbose", base):
        return "outputs"
    if re.search(r"^threads|parallel-chunks|chunk-timeout|chunk-size|^resume|stop-on-error|last-threads|"
                 r"threads-per-sample", base):
        return "compute"
    if re.search(r"^(metadata|generate-template|sample-id|fastq-r|bam$|query|input|columns|sample-sheet|"
                 r"from-stage|maf$|simulation-metadata|depth-file|query-fasta|reroute-taxid)", base):
        return "inputs"
    if re.search(r"^(nodes|names|taxonomy-tsv|root-taxid|blast-db-dir|kraken-db|last-db-prefix|nt-index|"
                 r"acc2taxid|taxid-file|custom-ref|skip-build-db|skip-db-healthcheck|uniqueness-index|config$)", base):
        return "databases"
    if argparse_group.startswith("Stage 0"):
        return "preprocessing"
    if argparse_group.startswith("Stage 1"):
        return "screening"
    if argparse_group.startswith("Stage 2"):
        return "reference-db"
    if argparse_group.startswith("Stage 3"):
        return "alignment"
    if section == "assignment":
        return "assignment-em"
    if section == "summary":
        return "authenticity"
    if section == "damage" or section.startswith("damage."):
        return "damage"
    if base in ("min-length", "preprocess-tool", "platform", "poly-g-trim", "track-dropped-reads"):
        return "preprocessing"
    return "assignment-em" if argparse_group.startswith("Stage 4") or "quick" in argparse_group else "outputs"


def seed_status(rec: Dict[str, Any]) -> Tuple[str, Optional[str]]:
    rid = rec["id"]
    cfg = rec.get("config") or {}
    key = cfg.get("key", "")
    if rid in UNWIRED_NOTES:
        return UNWIRED_NOTES[rid]
    if rid in EXPERIMENTAL_IDS or key in EXPERIMENTAL_CONFIG_KEYS or rec["help"].lower().startswith("[experimental"):
        return "experimental", "TODO: confirm the experimental label and describe the limitation."
    if rid in OPT_IN_IDS:
        return "opt-in", "TODO: state what the opt-in changes and its measured cost."
    for pat in OPT_IN_PATTERNS:
        if re.search(pat, rid) or (key and re.search(pat, key)):
            return "opt-in", "TODO: state what the opt-in changes and its measured cost."
    if cfg.get("commented_out"):
        return "opt-in", "TODO: commented out in the shipped defaults; state what enabling it changes."
    return "validated-default", None


def seed_level(rec: Dict[str, Any], group: str, common_ids: set) -> str:
    rid = rec["id"]
    if rid in KEY_IDS:
        return "key"
    if rid in common_ids:
        return "common"
    if rec["scope"] == "sample":
        sheet = rec["sheet"]
        if sheet["hidden"]:
            return "expert"
        return "common" if (sheet["mandatory"] or sheet["recommended"]) else "advanced"
    if rid.startswith("config.weights.") or rid.startswith("config.damage."):
        return "expert"
    if re.search(r"benchmark-output|read-ledger-format|read-ledger-in-db", rid):
        return "expert"
    return "advanced"


def seed_page(rec: Dict[str, Any], group: str, level: str) -> str:
    if rec["scope"] == "prepare":
        return "prepare-dbs"
    if rec["scope"] == "site":
        return "site"
    if rec["scope"] == "sample":
        return "samples"
    rid = rec["id"]
    if level == "key" and group not in ("plausibility", "compute"):
        return "key-decisions"
    if group in ("inputs",):
        return "samples"
    if group in ("databases",):
        return "databases"
    if group == "plausibility" and level in ("key", "common"):
        return "plausibility"
    if group in ("compute", "outputs", "simulation-benchmark", "read-ledger") and level in ("key", "common"):
        return "compute"
    return "advanced"


def seed_text_toml(catalogue: Dict[str, Any]) -> Tuple[str, Dict[str, Any]]:
    records = catalogue["records"]
    all_ids = {r["id"] for r in records}
    common_ids = {_flag_to_id(f) for f in COMMON_FLAGS} | set(EXTRA_COMMON_IDS)
    unmatched = sorted(i for i in common_ids if i not in all_ids)
    stage_of = {g: s for g, _t, s in GROUPS}
    order = {g: n for n, (g, _t, _s) in enumerate(GROUPS)}
    rows = []
    for r in records:
        group = seed_group(r)
        status, note = seed_status(r)
        if status == "experimental":
            group = "experimental"
        level = seed_level(r, group, common_ids)
        page = seed_page(r, group, level)
        stage = stage_of.get(group)
        rows.append((order[group], r["id"], level, group, page, stage, status, note))
    rows.sort(key=lambda t: (t[0], t[1]))
    out: List[str] = [
        "# Human-owned wizard catalogue text and classification.",
        "#",
        "# One table per option id. The machine-owned structure lives in catalogue_generated.json",
        "# (built by tools/wizard/build_catalogue.py) and is never edited by hand; this file carries",
        "# everything that cannot be derived from the code: level, group, page, stage, status and the",
        "# user-facing text. Fields seeded here are heuristic starting points and may be edited freely.",
        "#",
        "# level  : key | common | advanced | expert",
        "# status : validated-default | opt-in | experimental | deprecated | unwired | provisional",
        "# Records without text fields fall back to the argparse help or TOML comment (advanced/expert only).",
        "# Sorted by group, then id.",
        "",
    ]
    last_group = None
    for _o, rid, level, group, page, stage, status, note in rows:
        if group != last_group:
            title = dict((g, t) for g, t, _s in GROUPS)[group]
            out.append("# " + "-" * 70)
            out.append("# Group: %s (%s)" % (group, title))
            out.append("# " + "-" * 70)
            out.append("")
            last_group = group
        out.append("[option.%s]" % json.dumps(rid))
        out.append("level = %s" % json.dumps(level))
        out.append("group = %s" % json.dumps(group))
        out.append("page = %s" % json.dumps(page))
        if stage is not None:
            out.append("stage = %d" % stage)
        out.append("status = %s" % json.dumps(status))
        if note:
            out.append("status_note = %s" % json.dumps(note))
        out.append("")
    stats: Dict[str, Any] = {"records": len(rows), "unmatched_common": len(unmatched), "_unmatched": unmatched}
    for lv in LEVELS:
        stats["level_" + lv] = sum(1 for t in rows if t[2] == lv)
    return "\n".join(out), stats


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--check", action="store_true", help="exit 1 if the committed generated file is stale")
    ap.add_argument("--out", default=str(GENERATED_PATH), help="generated JSON path")
    ap.add_argument("--seed-text", metavar="PATH", help="write an initial catalogue_text.toml (never overwrites)")
    ns = ap.parse_args(argv)
    catalogue = build_catalogue()
    text = render(catalogue)
    out = Path(ns.out)
    if ns.check:
        if not out.exists():
            print("catalogue_generated.json is missing: %s" % out, file=sys.stderr)
            return 1
        if out.read_text(encoding="utf-8") != text:
            print("catalogue_generated.json is stale: run tools/wizard/build_catalogue.py", file=sys.stderr)
            return 1
        print("catalogue_generated.json is up to date (%d records)" % len(catalogue["records"]))
        return 0
    if ns.seed_text:
        target = Path(ns.seed_text)
        if target.exists():
            print("refusing to overwrite existing %s" % target, file=sys.stderr)
            return 1
        body, stats = seed_text_toml(catalogue)
        target.write_text(body + "\n", encoding="utf-8")
        print("seeded %s: %s" % (target, {k: v for k, v in stats.items() if not k.startswith("_")}))
        if stats.get("_unmatched"):
            print("common ids without a record: %s" % ", ".join(stats["_unmatched"]))
        return 0
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(text, encoding="utf-8")
    print("wrote %s (%d records)" % (out, len(catalogue["records"])))
    return 0


if __name__ == "__main__":
    sys.exit(main())
