"""The out-of-process taxon index: built by a subprocess, cached on disk, queried read-only, same answers as the in-memory one."""
from __future__ import annotations

import os
import subprocess
import time
from pathlib import Path

import pytest

from fillet.wizard import fossiltable as ft
from fillet.wizard import taxindex

NODES = ("1\t|\t1\t|\tno rank\t|\n2\t|\t1\t|\torder\t|\n3\t|\t2\t|\tfamily\t|\n4\t|\t3\t|\tgenus\t|\n5\t|\t4\t|\tspecies\t|\n"
         "6\t|\t4\t|\tspecies\t|\n7\t|\t3\t|\tgenus\t|\n8\t|\t1\t|\tclass\t|\n9\t|\t7\t|\tspecies\t|\n10\t|\t7\t|\tspecies\t|\n")
NAMES = ("1\t|\troot\t|\t\t|\tscientific name\t|\n2\t|\tArtiodactyla\t|\t\t|\tscientific name\t|\n"
         "3\t|\tBovidae\t|\t\t|\tscientific name\t|\n4\t|\tBison\t|\tBison <Bison>\t|\tscientific name\t|\n"
         "5\t|\tBison bison\t|\t\t|\tscientific name\t|\n5\t|\tAmerican bison\t|\t\t|\tcommon name\t|\n"
         "5\t|\tBison bison (Linnaeus, 1758)\t|\t\t|\tsynonym\t|\n"
         "6\t|\tBison priscus\t|\t\t|\tscientific name\t|\n6\t|\tsteppe wisent\t|\t\t|\tgenbank synonym\t|\n"
         "7\t|\tBos\t|\t\t|\tscientific name\t|\n8\t|\tMammalia\t|\t\t|\tscientific name\t|\n"
         "9\t|\tBos taurus\t|\t\t|\tscientific name\t|\n9\t|\tcattle\t|\t\t|\tcommon name\t|\n"
         "10\t|\tBos primigenius\t|\t\t|\tscientific name\t|\n10\t|\tcattle\t|\t\t|\tcommon name\t|\n"
         "9\t|\tBos taurus Linnaeus, 1758\t|\t\t|\tsynonym\t|\n")
MERGED = "11\t|\t5\t|\n"

QUERIES = ["b", "bis", "bison", "bo", "bos", "bov", "a", "american", "cattle", "steppe", "m", "mammal", "5", "6", "11", "99", "zzz", "", "  Bison  "]
KNOWN = ["Bison", "bison bison", "Bison bison Linnaeus", "cattle", "steppe wisent", "nonsense", "5", "11", "99", "", "Bos taurus", "mammalia", "root"]


@pytest.fixture
def files(tmp_path):
    folder = tmp_path / "tax"
    folder.mkdir()
    (folder / "nodes.dmp").write_text(NODES)
    (folder / "names.dmp").write_text(NAMES)
    (folder / "merged.dmp").write_text(MERGED)
    return ft.TaxonomyFiles(str(folder / "nodes.dmp"), str(folder / "names.dmp"))


@pytest.fixture
def process_mode(monkeypatch, tmp_path):
    monkeypatch.setenv("FILLET_TAXINDEX_MODE", "process")
    monkeypatch.setenv("FILLET_TAXINDEX_CACHE", str(tmp_path / "cache"))
    return tmp_path / "cache"


def _memory(files) -> ft.TaxonIndex:
    from fillet.taxonomy import Taxonomy
    return ft.TaxonIndex.from_taxonomy(Taxonomy.from_ncbi(files.nodes, files.names, load_synonyms=True))


def _hits(index, text, limit=25):
    return [(h.taxid, h.name, h.rank, h.matched, h.via, h.lineage) for h in index.search(text, limit=limit)]


def test_the_default_mode_under_pytest_is_in_process_and_never_uses_the_user_cache():
    assert taxindex.mode() == "inprocess"
    assert str(taxindex.cache_dir()).startswith(os.path.realpath(os.environ.get("TMPDIR", "/tmp"))) or "fillet_taxindex_test_" in str(taxindex.cache_dir())
    assert os.path.expanduser("~/.cache/fillet") not in str(taxindex.cache_dir())


def test_the_database_gives_the_same_answers_as_the_in_memory_index(files, process_mode):
    disk = ft.TaxonIndex(files).load()
    assert disk.ready and disk.error == "" and disk._db is not None
    memory = _memory(files)
    for q in QUERIES:
        assert _hits(disk, q) == _hits(memory, q), q
        assert _hits(disk, q, limit=2) == _hits(memory, q, limit=2), q
    for q in KNOWN:
        assert disk.knows(q) == memory.knows(q), q
    for taxid in ("5", "6", "9", "4", "1", "11", "99"):
        assert disk.info(taxid) == memory.info(taxid), taxid
    for q in ("Bison", "bison bison", "american bison", "cattle", "bison", "5"):
        a, b = disk.resolve(q), memory.resolve(q)
        assert (a.taxid, a.matched) == (b.taxid, b.matched) if a and b else a == b, q
    assert _hits(disk, "bison")[0][1] in ("Bison", "Bison bison")          # built-in common names come first


def test_a_second_load_uses_the_cache_and_starts_no_process(files, process_mode, monkeypatch):
    taxindex.ensure_db(files.nodes, files.names)
    runs = []
    real = subprocess.run
    monkeypatch.setattr(subprocess, "run", lambda *a, **k: runs.append(a) or real(*a, **k))
    again = ft.TaxonIndex(files).load()
    assert again.ready and runs == []
    assert len(list(process_mode.glob("*.sqlite"))) == 1


def test_a_changed_taxonomy_file_builds_a_new_index_and_old_ones_are_pruned(files, process_mode):
    first = taxindex.ensure_db(files.nodes, files.names)
    later = time.time() + 5
    for name in range(3):
        Path(files.nodes).write_text(NODES + "%d\t|\t7\t|\tspecies\t|\n" % (100 + name))
        os.utime(files.nodes, (later + name, later + name))
        Path(files.names).write_text(NAMES + "%d\t|\tBos novus%d\t|\t\t|\tscientific name\t|\n" % (100 + name, name))
        current = taxindex.ensure_db(files.nodes, files.names)
        assert current != first
    left = sorted(process_mode.glob("*.sqlite"))
    assert current in left and len(left) <= taxindex.KEEP_PER_FOLDER
    index = ft.TaxonIndex(files).load()
    assert [h.name for h in index.search("bos novus2")] == ["Bos novus2"]


def test_a_failed_build_leaves_no_partial_file_and_sets_the_error(tmp_path, process_mode):
    index = ft.TaxonIndex(ft.TaxonomyFiles(str(tmp_path / "missing_nodes.dmp"), str(tmp_path / "missing_names.dmp"))).load()
    assert not index.ready and "taxonomy" in index.error
    assert list(process_mode.glob("*.sqlite")) == [] and list(process_mode.glob("*.building-*")) == []


def test_an_unfinished_index_is_not_trusted(files, process_mode):
    path = taxindex.db_path(files.nodes, files.names)
    path.parent.mkdir(parents=True)
    path.write_bytes(b"not a database")
    assert not taxindex.is_valid(path)
    built = ft.TaxonIndex(files).load()
    assert built.ready and taxindex.is_valid(path)


def test_the_wizard_process_never_parses_the_taxonomy_in_process_mode(files, process_mode, monkeypatch):
    import fillet.taxonomy as taxonomy

    def boom(*a, **k):
        raise AssertionError("the GUI process must not parse the taxonomy")

    monkeypatch.setattr(taxonomy.Taxonomy, "from_ncbi", staticmethod(boom))
    index = ft.TaxonIndex.for_files(files).load()
    assert index.ready and [h.name for h in index.search("bis")][0].startswith("Bison")


def test_the_fossil_page_loads_through_the_disk_index(files, process_mode):
    pytest.importorskip("qtpy")
    from qtpy.QtTest import QTest
    from qtpy.QtWidgets import QApplication
    from fillet.gui.launch_wizard.page_fossil import FossilPage
    from fillet.gui.launch_wizard.workers import wait_for_tasks
    from fillet.wizard.state import WizardState
    app = QApplication.instance() or QApplication([])           # keep a reference: a collected application aborts the process
    assert app is not None
    state = WizardState(workflow="batch", name="demo")
    state.options["nodes"], state.options["names"] = files.nodes, files.names
    page = FossilPage()
    page.set_state(state)
    page.ensure_index()
    QTest.qWait(100)
    assert wait_for_tasks(60)
    QTest.qWait(20)
    assert page.index is not None and page.index.ready and page.index._db is not None
    assert [h.name for h in page.lookup("bis")][:1] == ["Bison"]


def test_the_builder_command_line(files, tmp_path):
    out = tmp_path / "x.sqlite"
    assert taxindex.main(["build", files.nodes, files.names, str(out)]) == 0
    assert taxindex.is_valid(out)
    assert taxindex.main(["nonsense"]) == 2
