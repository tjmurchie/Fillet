"""Discovery (read only) and consistent-set proposals with date-skew assessment."""
from __future__ import annotations

import hashlib
import json
import os

import pytest

from fillet import dbregistry as R

from dbregistry_support import make_kraken, make_last, make_nt, make_taxonomy


@pytest.fixture(autouse=True)
def regfile(tmp_path, monkeypatch):
    path = tmp_path / "reg" / "databases.json"
    monkeypatch.setenv(R.ENV_VAR, str(path))
    return path


def _tree_state(root):
    out = {}
    for dirpath, _dirs, files in os.walk(root):
        for f in files:
            p = os.path.join(dirpath, f)
            out[p] = (os.stat(p).st_mtime_ns, hashlib.sha256(open(p, "rb").read()).hexdigest())
    return out


@pytest.fixture
def v1_tree(tmp_path):
    """The Final v1 layout: taxonomy folder 2026-06-11 whose nodes.dmp is dated 2026-06-12, NT 2026-06-11 and 2026-07-20,
    Kraken built from NT 07-20 + that taxonomy (its manifest records 2026-06-12)."""
    root = tmp_path / "dbs"
    root.mkdir()
    tax = make_taxonomy(root, "2026-06-11", dump_date="2026-06-12")
    make_nt(root, "2026-06-11")
    make_nt(root, "2026-07-20", manifest_date="2026-07-20")
    make_kraken(root, "KrakenUniq-RefKingKeep_NT2026-07-20", "2026-07-20", tax)
    make_last(root)
    return root


def test_scan_finds_every_layout(v1_tree):
    found = R.scan([str(v1_tree)])
    kinds = sorted((e.kind, os.path.basename(e.path)) for e in found)
    assert kinds == [("kraken", "KrakenUniq-RefKingKeep_NT2026-07-20"), ("last", "mydb"), ("nt_blast", "2026-06-11"),
                     ("nt_blast", "2026-07-20"), ("taxonomy", "2026-06-11")]
    assert all(e.registered_how == "discovered" for e in found)
    ids = {e.id for e in found}
    assert {"nt-2026-06-11", "nt-2026-07-20", "tax-2026-06-11", "kraken-NT2026-07-20"} <= ids and len(ids) == len(found)


def test_scan_reads_dates_from_manifests_and_links_the_kraken_entry(v1_tree):
    by_id = {e.id: e for e in R.scan([str(v1_tree)])}
    k = by_id["kraken-NT2026-07-20"]
    assert k.dates == {"nt_snapshot_date": "2026-07-20", "taxonomy_date": "2026-06-11", "kraken_build_date": "2026-09-09"}
    assert k.build_id == "FILLET-KRAKEN-2026-07-20-6a33038d"
    assert k.links["built_from_nt"] == "nt-2026-07-20" and k.links["built_from_taxonomy"] == "tax-2026-06-11"
    assert "date skew recorded" in k.links["skew_note"]
    assert by_id["nt-2026-07-20"].date_sources["nt_snapshot_date"] == "manifest"
    assert by_id["nt-2026-06-11"].date_sources["nt_snapshot_date"] == "folder_name"


def test_scan_never_modifies_anything_and_never_registers(v1_tree, regfile):
    before = _tree_state(v1_tree)
    R.scan([str(v1_tree)])
    assert _tree_state(v1_tree) == before
    assert not regfile.exists()


def test_scan_accepts_a_database_folder_directly_and_ignores_missing_roots(v1_tree, tmp_path):
    found = R.scan([str(v1_tree / "blastdb" / "2026-07-20"), str(tmp_path / "nope")])
    assert [e.id for e in found] == ["nt-2026-07-20"]


def test_scan_does_not_descend_into_a_database(tmp_path):
    root = tmp_path / "r"
    tax = make_taxonomy(root, "2026-06-11")
    k = make_kraken(root, "k1", "2026-07-20", tax)
    inner = k / "taxonomy"
    inner.mkdir()
    (inner / "nodes.dmp").write_text("x")
    (inner / "names.dmp").write_text("x")
    kinds = sorted(e.kind for e in R.scan([str(root)]))
    assert kinds == ["kraken", "taxonomy"]


def test_scan_respects_max_depth_and_skips_symlink_loops(tmp_path):
    deep = tmp_path / "a" / "b" / "c" / "d" / "e"
    deep.mkdir(parents=True)
    (deep / "nodes.dmp").write_text("x")
    (deep / "names.dmp").write_text("x")
    os.symlink(str(tmp_path / "a"), str(tmp_path / "a" / "loop"))
    assert R.scan([str(tmp_path)], max_depth=2) == []
    assert len(R.scan([str(tmp_path)], max_depth=6)) == 1


def test_scan_ignores_incomplete_last_prefix(tmp_path):
    (tmp_path / "x.prj").write_text("p")
    assert R.scan([str(tmp_path)]) == []


def test_scan_of_unreadable_folder_does_not_raise(tmp_path):
    d = tmp_path / "locked"
    d.mkdir()
    d.chmod(0)
    try:
        assert R.scan([str(tmp_path)]) == []
    finally:
        d.chmod(0o755)


def test_register_scan_adds_only_new_entries(v1_tree, regfile):
    found = R.scan([str(v1_tree)])
    added, known = R.register_scan(found)
    assert len(added) == 5 and known == []
    added2, known2 = R.register_scan(R.scan([str(v1_tree)]))
    assert added2 == [] and len(known2) == 5
    assert len(R.load().entries) == 5 and {e.registered_how for e in R.load().entries} == {"discovered"}


# ------------------------------------------------------------------------------ combinations

def test_final_v1_run_is_an_informational_recorded_skew(v1_tree):
    combos = R.propose_combinations(R.scan([str(v1_tree)]))
    kraken_combo = next(c for c in combos if c.kraken)
    assert (kraken_combo.nt.id, kraken_combo.taxonomy.id) == ("nt-2026-07-20", "tax-2026-06-11")
    assert kraken_combo.skew.level == "info" and kraken_combo.skew.days == 38
    assert "recorded in the Kraken build manifest" in kraken_combo.skew.messages[0]
    assert kraken_combo.label == "NT 2026-07-20, taxonomy 2026-06-12, Kraken kraken-NT2026-07-20"


def test_skew_and_pairing_use_the_dump_date_not_the_folder_name(v1_tree):
    """Tyler-like set: the folder name says 2026-06-11, nodes.dmp and the Kraken manifest say 2026-06-12. Skew lines, the
    Kraken pairing and the NT-only combination all reason with 2026-06-12; a one-day gap to the NT snapshot is no skew."""
    entries = R.scan([str(v1_tree)])
    by_id = {e.id: e for e in entries}
    assert by_id["tax-2026-06-11"].tax_date == "2026-06-11"             # the stored value keeps the folder date
    assert R.taxonomy_date_of(by_id["tax-2026-06-11"]) == "2026-06-12"
    assert R.taxonomy_date_of(by_id["kraken-NT2026-07-20"]) == "2026-06-12"
    quiet = R.assess_skew(by_id["nt-2026-06-11"], by_id["tax-2026-06-11"], None)
    assert quiet.level == "none" and quiet.days == -1
    clean = R.assess_skew(by_id["nt-2026-07-20"], by_id["tax-2026-06-11"], by_id["kraken-NT2026-07-20"])
    assert clean.level == "info" and not any("built with taxonomy" in m for m in clean.messages)
    assert "taxonomy 2026-06-12 and NT 2026-07-20 differ by 38 day(s)" in R.assess_skew(by_id["nt-2026-07-20"], by_id["tax-2026-06-11"], None).messages[0]
    combos = R.propose_combinations(entries)
    nt_only = next(c for c in combos if c.nt.id == "nt-2026-06-11")
    assert nt_only.skew.level == "none" and nt_only.taxonomy.id == "tax-2026-06-11"


def test_relink_pairs_a_kraken_database_by_the_dump_date(tmp_path):
    root = tmp_path / "r"
    make_taxonomy(root, "2026-06-11", dump_date="2026-06-12")
    make_nt(root, "2026-07-20", manifest_date="2026-07-20")
    make_kraken(root, "k", "2026-07-20", root / "taxdb" / "elsewhere", tax_version="2026-06-12")
    reg = R.Registry(path=str(tmp_path / "x.json"), entries=R.scan([str(root)]))
    kraken = next(e for e in reg.entries if e.kind == "kraken")
    kraken.links.pop("built_from_taxonomy", None)
    R.relink(reg)
    assert kraken.links["built_from_taxonomy"] == "tax-2026-06-11"


def test_unrecorded_skew_is_a_warning_never_an_error(v1_tree):
    entries = R.scan([str(v1_tree)])
    by_id = {e.id: e for e in entries}
    # NT 2026-07-20 with the 2026-06-11 taxonomy but no Kraken database: nobody recorded the skew.
    skew = R.assess_skew(by_id["nt-2026-07-20"], by_id["tax-2026-06-11"], None)
    assert skew.level == "warning" and "unrecorded date skew" in skew.messages[0]
    # The Kraken manifest records a different pair than the chosen NT.
    other = R.assess_skew(by_id["nt-2026-06-11"], by_id["tax-2026-06-11"], by_id["kraken-NT2026-07-20"])
    assert other.level == "warning" and "built from NT 2026-07-20" in other.messages[0]


def test_matching_dates_have_no_skew(tmp_path):
    root = tmp_path / "r"
    make_taxonomy(root, "2026-06-11", dump_date="2026-06-11")
    make_nt(root, "2026-06-11")
    combos = R.propose_combinations(R.scan([str(root)]))
    assert len(combos) == 1 and combos[0].skew.level == "none" and combos[0].kraken is None


def test_proposals_order_clean_sets_first_and_pair_nearest_earlier_taxonomy(tmp_path):
    root = tmp_path / "r"
    make_taxonomy(root, "2026-01-01", dump_date="2026-01-01")
    make_taxonomy(root, "2026-06-11", dump_date="2026-06-11")
    make_nt(root, "2026-06-11")
    make_nt(root, "2026-02-01")
    combos = R.propose_combinations(R.scan([str(root)]))
    labels = [(c.nt.nt_date, c.taxonomy.tax_date, c.skew.level) for c in combos]
    assert labels[0] == ("2026-06-11", "2026-06-11", "none")
    assert ("2026-02-01", "2026-01-01", "warning") in labels


def test_kraken_without_manifest_dates_gets_only_info(tmp_path):
    root = tmp_path / "r"
    make_kraken(root, "plain", None, None, manifest=False)
    k = R.scan([str(root)])[0]
    assert k.dates == {} and R.assess_skew(None, None, k).level == "info"
    combos = R.propose_combinations([k])
    assert combos[0].skew.level == "warning" and any("no registered NT" in m for m in combos[0].skew.messages)


def test_manual_skew_note_counts_as_recorded(tmp_path):
    root = tmp_path / "r"
    tax = make_taxonomy(root, "2026-06-11", dump_date="2026-06-11")
    make_nt(root, "2026-07-20")
    k = make_kraken(root, "k", "2026-07-20", tax)
    (k / "fillet_manifest.json").unlink()                     # no manifest: only a note can record it
    entries = R.scan([str(root)])
    kr = next(e for e in entries if e.kind == "kraken")
    kr.dates.update({"nt_snapshot_date": "2026-07-20", "taxonomy_date": "2026-06-11"})
    nt = next(e for e in entries if e.kind == "nt_blast")
    tx = next(e for e in entries if e.kind == "taxonomy")
    assert R.assess_skew(nt, tx, kr).level == "warning"
    kr.links["skew_note"] = "intended"
    assert R.assess_skew(nt, tx, kr).level == "info"


def test_real_manifest_shape_is_understood(tmp_path):
    """The manifest layout of the production Kraken DB (taxonomy path under source.ncbi_taxonomy)."""
    root = tmp_path / "r"
    tax = make_taxonomy(root, "2026-06-11")
    k = make_kraken(root, "KrakenUniq-RefKingKeep_NT2026-07-20", "2026-07-20", tax, tax_version="2026-06-12")
    entry = R.scan([str(k)])[0]
    assert entry.dates["taxonomy_date"] == "2026-06-11"          # the folder date, not the mtime-derived version
    assert json.loads((k / "fillet_manifest.json").read_text())["source"]["nt_snapshot_date"] == "2026-07-20"


@pytest.mark.parametrize("payload", ["[1, 2, 3]", '"text"', "7", "null", '{"artifact_type": "krakenuniq_db", "source": [1]}'])
def test_scan_tolerates_a_manifest_that_is_not_an_object(tmp_path, payload):
    root = tmp_path / "r"
    tax = make_taxonomy(root, "2026-06-11")
    k = make_kraken(root, "KrakenUniq-RefKingKeep_NT2026-07-20", "2026-07-20", tax)
    (k / "fillet_manifest.json").write_text(payload)
    entries = R.scan([str(root)])                 # must not raise
    assert any(e.kind == "taxonomy" for e in entries)
    assert R.detect_kind(str(k)) in ("kraken", None)
    R.inspect_path(str(tax))


def test_registry_writes_hold_the_lock_and_do_not_lose_concurrent_entries(tmp_path, regfile):
    import threading
    roots = []
    for i in range(6):
        root = tmp_path / ("t%d" % i)
        roots.append(make_taxonomy(root, "2026-06-%02d" % (i + 1)))
    errors = []

    def work(path):
        try:
            R.register(str(path), "taxonomy")
        except Exception as exc:     # noqa: BLE001
            errors.append(exc)

    threads = [threading.Thread(target=work, args=(p,)) for p in roots]
    for t in threads:
        t.start()
    for t in threads:
        t.join(60)
    assert not errors
    assert len(R.load().entries) == 6
    assert os.path.exists(str(regfile) + ".lock")


def test_a_lock_that_cannot_be_taken_never_fails_a_write(tmp_path, regfile, monkeypatch):
    tax = make_taxonomy(tmp_path / "r", "2026-06-11")
    import builtins
    real_open = builtins.open

    def refuse_lock(path, *a, **k):
        if str(path).endswith(".lock"):
            raise OSError("read only")
        return real_open(path, *a, **k)

    with monkeypatch.context() as m:
        m.setattr(builtins, "open", refuse_lock)
        entry = R.register(str(tax), "taxonomy")
    assert R.load().find(entry.id) is not None
