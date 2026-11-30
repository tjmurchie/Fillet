"""Tiny on-disk worlds for the wizard validation tests: reads, sheet, taxonomy, NT, Kraken, LAST folders.

Everything is a few bytes long. Nothing here runs a program: the tests replace the tool lookup and the
heavy-tier probes with stand-ins.
"""
from __future__ import annotations

import gzip
import json
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional

from fillet.wizard.state import WizardState

FASTQ = "@read1 1:N:0:1\nACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIII\n@read2 1:N:0:1\nTTGACCGTAGGCTTAACGGA\n+\nIIIIIIIIIIIIIIIIIIII\n"
FASTQ_R2 = FASTQ.replace(" 1:N", " 2:N")

SHEET_COLUMNS = ["library_id", "sample_id", "platform", "r1_path", "r2_path", "udg_treatment", "material_type",
                 "is_control", "control_type", "latitude", "longitude", "age_BP"]


@dataclass
class World:
    root: Path
    reads: Path
    sheet: Path
    nodes: Path
    names: Path
    nt: Path
    kraken: Path
    outdir: Path

    def read(self, name: str) -> str:
        return str(self.reads / name)


def write_gz(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        fh.write(text)


def write_sheet(path: Path, rows: Iterable[Dict[str, str]], columns: Optional[List[str]] = None) -> None:
    columns = columns or SHEET_COLUMNS
    lines = ["\t".join(columns)]
    for row in rows:
        lines.append("\t".join(str(row.get(c, "")) for c in columns))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def sheet_rows(world_reads: Path) -> List[Dict[str, str]]:
    base = {"platform": "MiSeq", "udg_treatment": "none", "material_type": "sediment", "is_control": "FALSE"}
    return [
        dict(base, library_id="libA", sample_id="libA", r1_path=str(world_reads / "libA_R1.fastq.gz"),
             r2_path=str(world_reads / "libA_R2.fastq.gz"), latitude="64.06", longitude="-139.43", age_BP="13000"),
        dict(base, library_id="libB", sample_id="libB", r1_path=str(world_reads / "libB_R1.fastq.gz"),
             r2_path=str(world_reads / "libB_R2.fastq.gz"), latitude="-51.25", longitude="-72.5", age_BP="9000"),
        dict(base, library_id="blank1", sample_id="blank1", r1_path=str(world_reads / "blank1_R1.fastq.gz"),
             r2_path=str(world_reads / "blank1_R2.fastq.gz"), is_control="TRUE", control_type="lab_negative_extraction"),
    ]


def build_world(root: Path, *, nt_date: str = "2026-07-20", tax_date: str = "2026-06-11") -> World:
    reads = root / "reads"
    for lib in ("libA", "libB", "blank1"):
        write_gz(reads / ("%s_R1.fastq.gz" % lib), FASTQ)
        write_gz(reads / ("%s_R2.fastq.gz" % lib), FASTQ_R2)
    sheet = root / "inputs" / "batch_metadata.tsv"
    write_sheet(sheet, sheet_rows(reads))
    tax = root / "tax" / tax_date
    tax.mkdir(parents=True)
    (tax / "nodes.dmp").write_text("1\t|\t1\t|\tno rank\t|\t\t|\n", encoding="utf-8")
    (tax / "names.dmp").write_text("1\t|\troot\t|\t\t|\tscientific name\t|\n", encoding="utf-8")
    nt = root / "blastdb" / nt_date
    nt.mkdir(parents=True)
    (nt / "nt.nal").write_text("", encoding="utf-8")
    (nt / "nt.000.nin").write_text("", encoding="utf-8")
    write_gz(nt / "nt_accession_index.tsv.gz", "acc\ttaxid\n")
    kraken = root / "kraken" / ("KrakenUniq-RefKingKeep_NT%s" % nt_date)
    kraken.mkdir(parents=True)
    (kraken / "database.kdb").write_text("", encoding="utf-8")
    (kraken / "database.idx").write_text("", encoding="utf-8")
    return World(root, reads, sheet, tax / "nodes.dmp", tax / "names.dmp", nt, kraken, root / "runs" / "out")


def write_nt_manifest(nt: Path, snapshot: str) -> None:
    (nt / "fillet_manifest.json").write_text(json.dumps({"source": {"nt_snapshot_date": snapshot}}), encoding="utf-8")


def write_kraken_manifest(kraken: Path, nt_snapshot: str, taxonomy_path: str, build_id: str = "FILLET-KRAKEN-x") -> None:
    (kraken / "fillet_manifest.json").write_text(json.dumps({
        "build_id": build_id,
        "source": {"nt_snapshot_date": nt_snapshot, "ncbi_taxonomy": {"path": taxonomy_path, "version": "x"}},
    }), encoding="utf-8")


def make_last_db(folder: Path, prefix: str = "db", *, drop: Iterable[str] = ()) -> str:
    folder.mkdir(parents=True, exist_ok=True)
    for suffix in (".bck", ".des", ".prj", ".sds", ".ssp", ".suf", ".tis"):
        if suffix not in drop:
            (folder / (prefix + suffix)).write_text("", encoding="utf-8")
    return str(folder / prefix)


def batch_state(world: World, name: str = "fixture", **extra) -> WizardState:
    """A complete, valid batch profile over *world* (per-sample plausibility on, auto threads)."""
    state = WizardState(workflow="batch", name=name)
    state.launch = {"python": "/opt/fillet/bin/python", "method": "foreground"}
    values = {
        "metadata": str(world.sheet), "outdir": str(world.outdir), "nodes": str(world.nodes), "names": str(world.names),
        "blast-db-dir": str(world.nt), "kraken-db": str(world.kraken),
    }
    values.update(extra)
    for key, value in values.items():
        state.set_option(key, value)
    return state


def metagenome_state(world: World, name: str = "single", **extra) -> WizardState:
    state = WizardState(workflow="metagenome", name=name)
    state.launch = {"python": "/opt/fillet/bin/python", "method": "foreground"}
    values = {
        "sample-id": "libA", "fastq-r1": world.read("libA_R1.fastq.gz"), "fastq-r2": world.read("libA_R2.fastq.gz"),
        "outdir": str(world.outdir), "nodes": str(world.nodes), "names": str(world.names),
        "blast-db-dir": str(world.nt), "kraken-db": str(world.kraken),
    }
    values.update(extra)
    for key, value in values.items():
        state.set_option(key, value)
    return state


def fake_which(tool: str, extra_dirs=()) -> str:
    return "/usr/bin/" + tool


def quiet_host() -> Dict[str, object]:
    return {"cpus": 64, "load1": 1.0, "ram_available_gb": 256.0}
