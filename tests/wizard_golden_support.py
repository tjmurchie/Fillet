"""Shared scenarios and golden-file helpers for the wizard emitter and launch tests.

Six scenarios cover each workflow. Their states use made-up absolute paths (nothing is read from
disk), a fixed interpreter and a fixed timestamp, so the generated files only differ between runs in
the volatile tokens that :func:`normalise` replaces. Set ``UPDATE_GOLDEN=1`` to regenerate the files
under ``tests/fixtures/wizard/golden/`` and review the diff.
"""
from __future__ import annotations

import datetime as dt
import os
from pathlib import Path
from typing import Callable, Dict, List

from fillet.wizard import provenance
from fillet.wizard.state import WizardState

GOLDEN_DIR = Path(__file__).parent / "fixtures" / "wizard" / "golden"
FIXED_NOW = dt.datetime(2026, 11, 11, 12, 0, 0)
PYTHON = "/opt/fillet/bin/python"
ROOT = "/work/fillet_runs"


def _state(workflow: str, name: str, options: Dict[str, object], launch: Dict[str, object] = None,
           config: Dict[str, Dict[str, object]] = None, description: str = "") -> WizardState:
    state = WizardState(workflow=workflow, name=name, description=description)
    state.launch = dict({"python": PYTHON}, **(launch or {}))
    for key, value in options.items():
        state.set_option(key, value)
    for section, values in (config or {}).items():
        for key, value in values.items():
            state.set_config(section, key, value)
    return state


def batch_minimal() -> WizardState:
    return _state("batch", "minimal", {
        "metadata": ROOT + "/minimal/batch_metadata.tsv", "outdir": ROOT + "/minimal/out",
        "nodes": ROOT + "/tax/nodes.dmp", "names": ROOT + "/tax/names.dmp",
        "blast-db-dir": ROOT + "/nt", "kraken-db": ROOT + "/kraken",
    })


def batch_v1_patagonia() -> WizardState:
    base = ROOT + "/FinalV1/inputs/Patagonia"
    return _state("batch", "Patagonia", {
        "metadata": base + "/batch_metadata.tsv", "outdir": ROOT + "/FinalV1/runs/Patagonia",
        "nodes": ROOT + "/tax/nodes.dmp", "names": ROOT + "/tax/names.dmp", "blast-db-dir": ROOT + "/nt/2026-07-20",
        "threads": 48, "per-sample-plausibility": False, "regional-taxa": base + "/regional_taxa_v3final10.tsv",
        "track-dropped-reads": True, "simulation": True,
        "simulation-nt-index": ROOT + "/nt/2026-07-20/nt_accession_index.tsv.gz",
        "simulation-ground-truth-manifest": base + "/ground_truth_manifest.csv",
        "benchmark": True, "stop-on-error": True, "yes": True, "log-file": "{outdir}/fillet_batch.log",
        "kraken-db": ROOT + "/kraken/KrakenUniq-RefKingKeep_NT2026-07-20", "fossil-table": base + "/fossil_table.tsv",
    }, launch={"session": "fillet_Patagonia"}, description="Final v1 regional simulation, Patagonia")


def metagenome_pe_fastq() -> WizardState:
    return _state("metagenome", "sampleA", {
        "sample-id": "sampleA", "fastq-r1": ROOT + "/reads/sampleA_R1.fastq.gz", "fastq-r2": ROOT + "/reads/sampleA_R2.fastq.gz",
        "outdir": ROOT + "/sampleA", "nodes": ROOT + "/tax/nodes.dmp", "names": ROOT + "/tax/names.dmp",
        "blast-db-dir": ROOT + "/nt", "kraken-db": ROOT + "/kraken", "threads": "60%", "uniqweight": False,
        "min-kraken-unique-kmers": 75,
    }, config={"weights": {"habitat_prior": 0.2}})


def classify_tabular() -> WizardState:
    return _state("classify", "tab", {
        "input": [ROOT + "/aligned/s1.tsv", ROOT + "/aligned/s2.tsv"], "sample-id": "s1",
        "outdir": ROOT + "/tab/out", "nodes": ROOT + "/tax/nodes.dmp", "names": ROOT + "/tax/names.dmp",
    }, launch={"method": "foreground"})


def reclassify_from_maf() -> WizardState:
    return _state("metagenome", "rerun", {
        "sample-id": "sampleA", "from-stage": "classify", "maf": ROOT + "/sampleA/sampleA.maf.gz",
        "outdir": ROOT + "/sampleA", "nodes": ROOT + "/tax/nodes.dmp", "names": ROOT + "/tax/names.dmp",
        "blast-db-dir": ROOT + "/nt", "threads": 16,
    }, launch={"method": "nohup", "env": {"PYTHONPATH": ROOT + "/pinned/src"}})


def prepare_databases() -> WizardState:
    return _state("prepare-databases", "dbs", {
        "prepare.taxonomy-outdir": ROOT + "/db/taxdb", "prepare.outdir": ROOT + "/db/blastdb/2026-11-01",
        "prepare.db-dir": ROOT + "/db/kraken", "prepare.build-tier": "workstation", "prepare.threads": "50%",
        "prepare.skip-healthcheck": True, "prepare.auto-name-db-dir": True,
    })


SCENARIOS: Dict[str, Callable[[], WizardState]] = {
    "batch_minimal": batch_minimal,
    "batch_v1_patagonia": batch_v1_patagonia,
    "metagenome_pe_fastq": metagenome_pe_fastq,
    "classify_tabular": classify_tabular,
    "reclassify_from_maf": reclassify_from_maf,
    "prepare_databases": prepare_databases,
}


def normalise(text: str, folder: str) -> str:
    """Replace the values that change between hosts, folders and releases with fixed tokens."""
    facts = provenance.static_facts()
    replacements = [
        (folder, "@FOLDER@"),
        (facts["defaults_sha256"], "@DEFAULTS_SHA256@"),
        (facts["fillet_commit"], "@COMMIT@"),
        (facts["saved_by_host"], "@HOST@"),
        (facts["fillet_version"], "@VERSION@"),
    ]
    for old, new in replacements:
        if old and old != "unknown":
            text = text.replace(old, new)
    # A failed commit lookup yields "unknown": the commit is a placeholder either way.
    text = text.replace("Fillet commit: unknown", "Fillet commit: @COMMIT@").replace("(commit unknown)", "(commit @COMMIT@)")
    return text


def update_golden() -> bool:
    return os.environ.get("UPDATE_GOLDEN") == "1"


def golden_path(scenario: str, name: str) -> Path:
    return GOLDEN_DIR / scenario / name


def check_golden(scenario: str, name: str, text: str) -> None:
    """Compare *text* with the stored golden file (or rewrite it when UPDATE_GOLDEN=1)."""
    path = golden_path(scenario, name)
    if update_golden():
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
        return
    assert path.exists(), "missing golden file %s (run with UPDATE_GOLDEN=1 and review it)" % path
    expected = path.read_text(encoding="utf-8")
    assert text == expected, "%s differs from %s (run with UPDATE_GOLDEN=1 to regenerate, then review the diff)" % (name, path)


def artifact_names(scenario: str) -> List[str]:
    return [p.name for p in sorted((GOLDEN_DIR / scenario).glob("*"))] if (GOLDEN_DIR / scenario).exists() else []
