"""Generate the JSON Schema for Fillet run profiles from the wizard catalogue.

Writes `src/fillet/data/wizard/fillet_run.schema.json` (draft 2020-12, deterministic). The schema is for
editors and external tooling; the wizard validates with the catalogue itself. Tables allow additional
properties on purpose: unknown keys are kept verbatim and flagged by the wizard, not rejected here.

Usage (from the repository root, with PYTHONPATH=src):
    python tools/wizard/build_schema.py            # (re)write the schema
    python tools/wizard/build_schema.py --check    # exit 1 if the committed schema is stale
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional

REPO_ROOT = Path(__file__).resolve().parents[2]
SCHEMA_PATH = REPO_ROOT / "src" / "fillet" / "data" / "wizard" / "fillet_run.schema.json"
SCHEMA_ID = "https://fillet.invalid/schema/fillet_run-1.0.json"
LAUNCH_METHODS = ["screen", "nohup", "terminal", "foreground", "none"]
THREADS_SCHEMA: Dict[str, Any] = {
    "oneOf": [
        {"const": "auto"},
        {"type": "string", "pattern": "^([1-9][0-9]?|100)%$"},
        {"type": "integer", "minimum": 1},
    ]
}
_SCALAR = {"bool": "boolean", "int": "integer", "float": "number", "str": "string", "path": "string",
           "choice": "string"}
_DESCRIPTION_LIMIT = 280
# Keys of the [site] table that the site model writes itself (fillet.wizard.sitegeo.SITE_KEYS).
SITE_SCHEMA: Dict[str, Any] = {
    "name": {"type": "string", "description": "Site name; used for file names and the registry id."},
    "mode": {"enum": ["point", "bbox"], "description": "Describe the site as one point or as a bounding box."},
    "lat": {"type": "number", "minimum": -90, "maximum": 90, "description": "Latitude of the site in decimal degrees."},
    "lon": {"type": "number", "minimum": -180, "maximum": 180, "description": "Longitude of the site in decimal degrees."},
    "precision": {"enum": ["precise", "site", "local", "region"],
                  "description": "How well the point is known; sets the closest search radius."},
    "radius_km": {"type": "number", "exclusiveMinimum": 0, "description": "Closest search radius in kilometres; replaces precision."},
    "bbox": {"type": "array", "items": {"type": "number"}, "minItems": 4, "maxItems": 4,
             "description": "Bounding box as west, south, east, north in decimal degrees."},
    "age_years": {"type": "number", "minimum": 0, "description": "Estimated sample age in years before present."},
    "taxa": {"type": "array", "items": {"type": "string"}, "description": "Organism groups to include."},
    "use_gbif": {"type": "boolean", "description": "Include modern GBIF records (needs FlyGuide and a network connection)."},
    "use_palaeo": {"type": "boolean", "description": "Include the bundled fossil and pollen records (samples older than 500 years)."},
}


def _description(rec: Any) -> str:
    text = rec.summary or rec.help or ""
    text = " ".join(text.split())
    return text if len(text) <= _DESCRIPTION_LIMIT else text[: _DESCRIPTION_LIMIT - 3].rstrip() + "..."


def option_schema(rec: Any) -> Dict[str, Any]:
    """Schema fragment for one option record."""
    if rec.type == "threads":
        schema: Dict[str, Any] = json.loads(json.dumps(THREADS_SCHEMA))
    elif rec.type in ("str_list", "path_list"):
        schema = {"type": "array", "items": {"type": "string"}}
    elif rec.type in _SCALAR:
        schema = {"type": _SCALAR[rec.type]}
        if rec.type == "choice" and rec.choices:
            schema["enum"] = list(rec.choices)
    else:
        schema = {}
    if rec.range:
        if rec.range.get("min") is not None:
            schema["minimum"] = rec.range["min"]
        if rec.range.get("max") is not None:
            schema["maximum"] = rec.range["max"]
    desc = _description(rec)
    if desc:
        schema["description"] = desc
    return schema


def _config_property(rec: Any) -> Dict[str, Any]:
    if rec.config.get("toml_default") is None:      # placeholder or commented-out key: type unknown
        schema: Dict[str, Any] = {}
        desc = _description(rec)
        if desc:
            schema["description"] = desc
        return schema
    return option_schema(rec)


def _table(properties: Dict[str, Any], description: str) -> Dict[str, Any]:
    return {"type": "object", "description": description, "properties": properties, "additionalProperties": True}


def build_schema() -> Dict[str, Any]:
    from fillet.wizard.catalogue import PREPARE_WORKFLOWS, RUN_WORKFLOWS, load_catalogue
    from fillet.wizard.profile import TABLE_ORDER, _key_for, table_for
    from fillet.wizard.emit import _SITE_MODEL_IDS

    cat = load_catalogue()
    tables: Dict[str, Dict[str, Any]] = {t: {} for t in TABLE_ORDER + ("launch",)}
    for rec in cat.records:
        if rec.scope == "sample" or rec.cli is None:
            continue
        if rec.id in _SITE_MODEL_IDS and rec.id not in ("site.nodes", "site.names"):
            continue            # written under the site model's own keys (see SITE_SCHEMA)
        tables[table_for(rec)][_key_for(rec)] = option_schema(rec)
    tables["site"].update(SITE_SCHEMA)
    tables["inputs"]["metadata_sha256"] = {"type": "string", "description": "SHA-256 of the batch metadata sheet when saved."}
    sections: Dict[str, Dict[str, Any]] = {}
    for rec in cat.records:
        if rec.config and rec.cli is None:
            sections.setdefault(rec.config["section"], {})[rec.config["key"]] = _config_property(rec)
    config_props: Dict[str, Any] = {}
    for dotted in sorted(sections):
        node = config_props
        parts = dotted.split(".")
        for part in parts[:-1]:
            node = node.setdefault(part, _table({}, "Scoring settings (%s)." % part))["properties"]
        existing = node.get(parts[-1])
        props = dict(sections[dotted])
        if existing:
            props.update(existing["properties"])
        node[parts[-1]] = _table(props, "Scoring settings that differ from default_config.toml (%s)." % dotted)

    profile_props = {
        "spec_version": {"type": "string", "pattern": "^[0-9]+\\.[0-9]+$"},
        "name": {"type": "string"},
        "workflow": {"enum": list(RUN_WORKFLOWS) + list(PREPARE_WORKFLOWS)},
        "description": {"type": "string"},
        "created": {"type": "string", "format": "date-time"},
        "modified": {"type": "string", "format": "date-time"},
    }
    launch_props = dict(tables["launch"])
    launch_props.update({
        "method": {"enum": LAUNCH_METHODS},
        "session": {"type": "string"},
        "after": {"enum": ["close", "keep"], "description": "What the wizard window does after starting a detached run."},
        "python": {"type": "string"},
        "env": {"type": "object", "additionalProperties": {"type": "string"}},
        "pin": {"type": "array", "items": {"type": "string"}, "description": "Option ids written even when equal to the default."},
    })
    properties: Dict[str, Any] = {
        "profile": {**_table(profile_props, "Profile identity."), "required": ["spec_version", "name", "workflow"]},
    }
    describe = {
        "inputs": "Samples and other inputs.", "databases": "Taxonomy, BLAST and Kraken databases.",
        "plausibility": "Ecological plausibility inputs.", "outputs": "Output location and logging.",
        "compute": "Threads and run control.", "options": "Options that differ from the effective default.",
        "prepare": "Database preparation settings.",
        "site": "The site (place and sample age) a site table is built for.",
    }
    for table in TABLE_ORDER:
        properties[table] = _table(tables[table], describe[table])
    properties["config"] = _table(config_props, "TOML-only scoring keys that differ from default_config.toml.")
    properties["launch"] = _table(launch_props, "How the run is started.")
    properties["provenance"] = _table({}, "Written by the wizard at save time; informational.")
    properties["wizard"] = _table({}, "Wizard window state; ignored by `fillet run`.")
    return {
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "$id": SCHEMA_ID,
        "title": "Fillet run profile",
        "description": "Generated from the wizard option catalogue; do not edit by hand.",
        "type": "object",
        "properties": properties,
        "required": ["profile"],
        "additionalProperties": True,
    }


def render(schema: Dict[str, Any]) -> str:
    return json.dumps(schema, indent=2, sort_keys=True, ensure_ascii=False) + "\n"


def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--check", action="store_true", help="exit 1 if the committed schema is stale")
    ap.add_argument("--out", default=str(SCHEMA_PATH), help="schema path")
    ns = ap.parse_args(argv)
    import fillet

    if not Path(fillet.__file__).resolve().is_relative_to(REPO_ROOT / "src"):
        print("fillet is imported from %s, not this clone: set PYTHONPATH=src" % fillet.__file__, file=sys.stderr)
        return 2
    text = render(build_schema())
    out = Path(ns.out)
    if ns.check:
        if not out.exists() or out.read_text(encoding="utf-8") != text:
            print("fillet_run.schema.json is missing or stale: run tools/wizard/build_schema.py", file=sys.stderr)
            return 1
        print("fillet_run.schema.json is up to date")
        return 0
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(text, encoding="utf-8")
    print("wrote %s" % out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
