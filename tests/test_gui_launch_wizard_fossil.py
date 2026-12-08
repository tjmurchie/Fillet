"""The Fossil page: registration, loading, hand entry with the offline lookup, site and sample scope, editing, saving and the template."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtCore import QEvent, Qt  # noqa: E402
from qtpy.QtGui import QFocusEvent  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication, QMessageBox  # noqa: E402

from fillet import io as fio  # noqa: E402
from fillet.gui.launch_wizard.page_fossil import EVERY_SITE, FossilPage  # noqa: E402
from fillet.gui.launch_wizard.widgets import control_tips  # noqa: E402
from fillet.gui.launch_wizard.widgets.sample_table import ROLE_CHOICES, ROLE_COLUMN_KIND  # noqa: E402
from fillet.gui.launch_wizard.window import KEY_TO_ID, PAGE_ORDER, PAGE_SPECS, FilletLaunchWizard  # noqa: E402
from fillet.gui.launch_wizard.workers import wait_for_tasks  # noqa: E402
from fillet.wizard import fossiltable as ft  # noqa: E402
from fillet.wizard.emit import Sheet  # noqa: E402
from fillet.wizard.issues import make_report  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402

SHEET = ("library_id\tplatform\tr1_path\tsite_name\tage_BP\n"
         "L1\tMiSeq\t/r/1.fq\tCave A\t12000\n"
         "L2\tMiSeq\t/r/2.fq\tCave A\t15000\n"
         "L3\tMiSeq\t/r/3.fq\tBog B\t\n")
YUKON_LIKE = ("taxid\ttaxname\tevidence_type\tnotes\n"
              "9870\tRangifer tarandus\tpalaeontological\tCaribou\n"
              "268291\tBison priscus\tpalaeontological\tSteppe bison\n")
SCREENS = os.environ.get("FOSSIL_SCREEN_DIR", "")


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


def settle(ms: int = 150):
    QTest.qWait(ms)
    assert wait_for_tasks(10)
    QTest.qWait(10)


def fake_files(tmp_path):
    nodes = ("1\t|\t1\t|\tno rank\t|\n2\t|\t1\t|\torder\t|\n3\t|\t2\t|\tfamily\t|\n4\t|\t3\t|\tgenus\t|\n5\t|\t4\t|\tspecies\t|\n"
             "6\t|\t4\t|\tspecies\t|\n7\t|\t3\t|\tgenus\t|\n8\t|\t1\t|\tclass\t|\n")
    names = ("1\t|\troot\t|\t\t|\tscientific name\t|\n2\t|\tArtiodactyla\t|\t\t|\tscientific name\t|\n"
             "3\t|\tBovidae\t|\t\t|\tscientific name\t|\n4\t|\tBison\t|\tBison <Bison>\t|\tscientific name\t|\n"
             "5\t|\tBison bison\t|\t\t|\tscientific name\t|\n5\t|\tAmerican bison\t|\t\t|\tcommon name\t|\n"
             "6\t|\tBison priscus\t|\t\t|\tscientific name\t|\n7\t|\tBos\t|\t\t|\tscientific name\t|\n"
             "8\t|\tMammalia\t|\t\t|\tscientific name\t|\n")
    (tmp_path / "nodes.dmp").write_text(nodes)
    (tmp_path / "names.dmp").write_text(names)
    return str(tmp_path / "nodes.dmp"), str(tmp_path / "names.dmp")


def make_page(tmp_path, *, metadata=True, taxonomy=True, fossil=None):
    state = WizardState(workflow="batch", name="demo")
    if metadata:
        (tmp_path / "meta.tsv").write_text(SHEET, encoding="utf-8")
        state.options["metadata"] = str(tmp_path / "meta.tsv")
    if taxonomy:
        state.options["nodes"], state.options["names"] = fake_files(tmp_path)
    if fossil:
        (tmp_path / "fossil.tsv").write_text(fossil, encoding="utf-8", newline="")
        state.options["fossil-table"] = str(tmp_path / "fossil.tsv")
    page = FossilPage()
    page.set_state(state)
    page.ensure_index()
    settle()
    return page, state


def test_hidden_page_does_not_read_the_taxonomy_until_needed(tmp_path):
    state = WizardState(workflow="batch", name="demo")
    state.options["nodes"], state.options["names"] = fake_files(tmp_path)
    page = FossilPage()
    page.set_state(state)
    settle()
    assert page.index is None and page._index_state == "waiting" and "when you type" in page.taxonomy_label.text()
    page.taxon_edit.textEdited.emit("bis")                      # typing a taxon asks for the lookup
    settle()
    assert page.index is not None and page.index.ready


def test_showing_the_page_does_not_read_the_taxonomy(tmp_path):
    state = WizardState(workflow="batch", name="demo")
    state.options["nodes"], state.options["names"] = fake_files(tmp_path)
    (tmp_path / "meta.tsv").write_text(SHEET, encoding="utf-8")
    state.options["metadata"] = str(tmp_path / "meta.tsv")      # a sample sheet with rows must not trigger it either
    page = FossilPage()
    page.set_state(state)
    assert page._index_state == "waiting"
    page.show()
    settle()
    assert page.index is None and page._index_state == "waiting"
    page.hide()
    settle()
    assert page.index is None and page._index_state == "waiting"
    page.close()


def test_focusing_the_taxon_box_reads_the_taxonomy(tmp_path):
    state = WizardState(workflow="batch", name="demo")
    state.options["nodes"], state.options["names"] = fake_files(tmp_path)
    page = FossilPage()
    page.set_state(state)
    page.show()
    settle()
    assert page.index is None
    page.taxon_edit.setFocus()
    QApplication.sendEvent(page.taxon_edit, QFocusEvent(QEvent.Type.FocusIn))   # offscreen windows may not be active: send it
    settle()
    assert page.index is not None and page.index.ready
    page.close()


def test_jumping_across_the_fossil_page_never_submits_the_taxonomy_task(tmp_path, monkeypatch):
    submitted = []
    from fillet.gui.launch_wizard.workers import TaskRunner
    real = TaskRunner.submit

    def spy(self, key, fn, done):
        submitted.append(key)
        return real(self, key, fn, done)

    monkeypatch.setattr(TaskRunner, "submit", spy)
    state = WizardState(workflow="batch", name="demo")
    state.options["nodes"], state.options["names"] = fake_files(tmp_path)
    (tmp_path / "meta.tsv").write_text(SHEET, encoding="utf-8")
    state.options["metadata"] = str(tmp_path / "meta.tsv")
    win = FilletLaunchWizard(state, validate_fn=lambda s, tiers=(), **k: make_report([], tiers))
    try:
        win.show()
        settle()
        win.jump_to(KEY_TO_ID["samples"])
        settle()
        win.jump_to(KEY_TO_ID["plausibility"])
        settle()
        win.jump_to(KEY_TO_ID["samples"])
        win.jump_to(KEY_TO_ID["fossil"])
        settle()
        win.jump_to(KEY_TO_ID["plausibility"])
        settle()
        assert "taxonomy" not in submitted
    finally:
        win.close_forced()


def test_task_result_for_a_destroyed_owner_is_dropped():
    from qtpy.QtCore import QObject
    from fillet.gui.launch_wizard.workers import TaskRunner
    seen = []
    owner = QObject()
    runner = TaskRunner(owner)
    runner.submit("k", lambda: 1, lambda r, e: seen.append(r))
    del runner
    owner.deleteLater()
    QApplication.sendPostedEvents(None, 0)
    settle()
    assert seen in ([], [1])                                    # never a crash, never a call on a deleted owner


def rows_of(page):
    sheet = page.sheet()
    return [dict(zip(sheet.columns, r)) for r in sheet.rows]


def shot(widget, name):
    if SCREENS:
        QTest.qWait(250)                                    # let the layout catch up with the last change
        os.makedirs(SCREENS, exist_ok=True)
        widget.grab().save(os.path.join(SCREENS, name))


# ------------------------------------------------------------------------------------------ registration

def test_page_is_registered_between_samples_and_plausibility():
    keys = [s[1] for s in PAGE_SPECS]
    assert keys.index("samples") + 2 == keys.index("map") and keys.index("map") + 1 == keys.index("fossil") and keys.index("fossil") + 1 == keys.index("plausibility")
    spec = next(s for s in PAGE_SPECS if s[1] == "fossil")
    assert spec[0] == 13 and spec[5] == ("batch", "metagenome", "classify")
    assert len({s[0] for s in PAGE_SPECS}) == len(PAGE_SPECS)
    assert PAGE_ORDER.index(KEY_TO_ID["fossil"]) == PAGE_ORDER.index(KEY_TO_ID["samples"]) + 3         # the Simulation and Map steps sit between them


def test_window_shows_the_page_for_run_workflows_only():
    for workflow, shown in (("batch", True), ("metagenome", True), ("classify", True), ("prepare-databases", False), ("prepare-site", False)):
        win = FilletLaunchWizard(WizardState(workflow=workflow, name="x"), validate_fn=lambda s, tiers=(), **k: make_report([], tiers))
        try:
            assert (KEY_TO_ID["fossil"] in win.page_order()) is shown, workflow
        finally:
            win.close_forced()


# ------------------------------------------------------------------------------------------ loading and saving

def test_loads_the_file_named_by_the_profile_without_changing_it(tmp_path):
    page, state = make_page(tmp_path, fossil=YUKON_LIKE)
    assert page.sheet().columns == ["taxid", "taxname", "evidence_type", "notes"] and len(page.sheet().rows) == 2
    assert not page.sheet().edited
    assert "2 records" in page.status.text()
    assert open(tmp_path / "fossil.tsv", encoding="utf-8", newline="").read() == YUKON_LIKE


def test_load_file_sets_the_option_and_a_bad_file_is_reported(tmp_path):
    page, state = make_page(tmp_path)
    (tmp_path / "x.tsv").write_text(YUKON_LIKE, encoding="utf-8")
    assert page.load_file(str(tmp_path / "x.tsv"))
    settle()
    assert state.options["fossil-table"] == str(tmp_path / "x.tsv") and len(page.sheet().rows) == 2
    (tmp_path / "bad.tsv").write_text("site_name\tnotes\nA\tb\n", encoding="utf-8")
    page.load_file(str(tmp_path / "bad.tsv"))
    settle()
    assert "no taxon column" in page.status.text()


def test_save_as_writes_the_file_and_later_edits_follow_it(tmp_path):
    page, state = make_page(tmp_path)
    page.lookup("bison")
    page.choose_hit(page.index.resolve("Bison priscus"))
    assert page.add_current()
    target = str(tmp_path / "mine.tsv")
    assert page.save_as(target)
    assert state.options["fossil-table"] == target and os.path.isfile(target)
    assert [r["taxon"] for r in fio.read_fossil_table_structured(target)] == ["6"]
    page.model().setData(page.model().index(0, 1), "Bison priscus (steppe bison)")
    assert page.sheet().edited
    assert page.flush()
    assert "Bison priscus (steppe bison)" in open(target, encoding="utf-8").read()
    assert not page.sheet().edited


def test_unsaved_records_are_offered_a_save_on_next(tmp_path, monkeypatch):
    page, state = make_page(tmp_path)
    page.taxon_edit.setText("Bovidae")
    page.add_current()
    asked = []
    monkeypatch.setattr(page, "confirm_unsaved", lambda: asked.append(1) or False)
    assert page.validatePage() is False and asked
    monkeypatch.setattr(page, "confirm_unsaved", lambda: True)
    assert page.validatePage() is True


def test_saved_table_needs_no_question_on_next(tmp_path, monkeypatch):
    page, state = make_page(tmp_path)
    page.taxon_edit.setText("Bovidae")
    page.add_current()
    page.save_as(str(tmp_path / "t.tsv"))
    monkeypatch.setattr(page, "confirm_unsaved", lambda: (_ for _ in ()).throw(AssertionError("asked")))
    assert page.validatePage() is True


def test_write_template_creates_a_readable_file_and_reports_the_path(tmp_path):
    page, state = make_page(tmp_path, metadata=False, taxonomy=False)
    target = page.write_template(str(tmp_path / "tmpl.tsv"))
    assert target == str(tmp_path / "tmpl.tsv") and os.path.isfile(target)
    assert str(tmp_path / "tmpl.tsv") in page.template_message and str(tmp_path / "tmpl.tsv") in page.status.text()
    assert len(fio.read_fossil_table_structured(target)) == 1
    assert state.options.get("fossil-table") is None            # a template is not the run's table until it is loaded


def test_empty_page_has_no_option_and_says_so(tmp_path):
    page, state = make_page(tmp_path, metadata=False, taxonomy=False)
    assert "No fossil records yet" in page.status.text() and state.options.get("fossil-table") is None


# ------------------------------------------------------------------------------------------ lookup and hand entry

def test_lookup_lists_ranked_matches_with_lineage(tmp_path):
    page, _ = make_page(tmp_path)
    assert page.index is not None and page.index.ready and "ready" in page.taxonomy_label.text()
    hits = page.lookup("bison")
    assert [h.name for h in hits][0] == "Bison" and {"Bison bison", "Bison priscus"} <= {h.name for h in hits}
    assert all(h.rank in ft.LOOKUP_RANKS for h in hits)
    page.choose_hit(hits[0])
    assert "taxid 4" in page.hit_label.text() and "Bovidae" in page.hit_label.text()
    assert page._completion_model.stringList()


def test_enter_resolves_the_typed_name(tmp_path):
    page, _ = make_page(tmp_path)
    page.taxon_edit.setText("Bovidae")
    page._on_taxon_enter()
    assert page._hit is not None and page._hit.taxid == "3"


def test_add_at_family_rank_for_the_whole_run(tmp_path):
    page, _ = make_page(tmp_path)
    page.taxon_edit.setText("Bovidae")
    page.evidence_combo.setCurrentText("bone")
    page.source_edit.setText("Report 2021")
    added = page.add_current()
    row = rows_of(page)[added[0]]
    assert (row["taxon"], row["taxname"], row["rank"], row["scope"], row["site_name"], row["evidence_type"], row["source"]) == \
           ("3", "Bovidae", "family", "Site", "", "bone", "Report 2021")
    assert page.taxon_edit.text() == "" and "Added 1 record" in page.status.text()


def test_add_for_a_site_takes_sites_from_the_sample_sheet(tmp_path):
    page, _ = make_page(tmp_path)
    assert page.site_names() == ["Cave A", "Bog B"]
    assert [page.site_combo.itemText(i) for i in range(page.site_combo.count())] == [EVERY_SITE, "Cave A", "Bog B"]
    page.site_combo.setCurrentText("Cave A")
    page.age_min_edit.setText("20000")
    page.age_max_edit.setText("10000")
    page.taxon_edit.setText("Bison")
    [r] = page.add_current()
    row = rows_of(page)[r]
    assert (row["taxon"], row["site_name"], row["age_min_bp"], row["age_max_bp"]) == ("4", "Cave A", "20000", "10000")


def test_add_for_chosen_samples_writes_one_row_each_with_site_and_age(tmp_path):
    page, _ = make_page(tmp_path)
    page.scope_combo.setCurrentIndex(1)
    assert not page.samples_list.isHidden() or page.samples_list.count() == 3
    assert page.samples_list.count() == 3
    page.add_current()                                  # nothing typed
    assert "Type a taxon" in page.status.text()
    page.taxon_edit.setText("Bison bison")
    assert page.add_current() == [] and "Tick at least one sample" in page.status.text()
    page.set_checked_samples(["L1", "L3"])
    rows = page.add_current()
    assert len(rows) == 2
    a, b = (rows_of(page)[r] for r in rows)
    assert (a["applies_to"], a["site_name"], a["age_min_bp"], a["age_max_bp"], a["scope"]) == ("L1", "Cave A", "12000", "12000", "Sample")
    assert (b["applies_to"], b["site_name"], b["age_min_bp"]) == ("L3", "Bog B", "")


def test_choosing_a_site_limits_the_sample_list(tmp_path):
    page, _ = make_page(tmp_path)
    page.scope_combo.setCurrentIndex(1)
    page.site_combo.setCurrentText("Cave A")
    assert page.samples_list.count() == 2
    page.site_combo.setCurrentText(EVERY_SITE)
    assert page.samples_list.count() == 3


def test_free_text_without_a_taxonomy_is_kept_as_typed(tmp_path):
    page, state = make_page(tmp_path, taxonomy=False)
    assert "No NCBI taxonomy" in page.taxonomy_label.text() and page.index is None
    page.taxon_edit.setText("Jefferson's ground sloth")
    [r] = page.add_current()
    row = rows_of(page)[r]
    assert row["taxon"] == "Jefferson's ground sloth" and row["taxname"] == ""
    page.save_as(str(tmp_path / "f.tsv"))
    assert [x["taxon"] for x in fio.read_fossil_table_structured(str(tmp_path / "f.tsv"))] == ["Jefferson's ground sloth"]


def test_a_name_the_taxonomy_lacks_is_added_with_a_warning(tmp_path):
    page, _ = make_page(tmp_path)
    page.taxon_edit.setText("Unicornia magica")
    [r] = page.add_current()
    assert "not found in the taxonomy" in page.status.text() and rows_of(page)[r]["taxon"] == "Unicornia magica"
    assert any("not in the loaded NCBI taxonomy" in p.text for p in page.problems())


def test_unreadable_taxonomy_falls_back_to_free_text(tmp_path):
    state = WizardState(workflow="batch", name="demo")
    state.options["nodes"] = str(tmp_path / "nodes.dmp")
    state.options["names"] = str(tmp_path / "names.dmp")
    (tmp_path / "nodes.dmp").write_text("not a taxonomy\n")
    (tmp_path / "names.dmp").write_text("not a taxonomy\n")
    page = FossilPage()
    page.set_state(state)
    settle()
    page.taxon_edit.setText("Bison")
    assert page.add_current()
    assert page.sheet().rows


# ------------------------------------------------------------------------------------------ editing

def test_spreadsheet_edits_undo_paste_fill_and_delete(tmp_path):
    page, _ = make_page(tmp_path, fossil=YUKON_LIKE)
    model = page.model()
    assert page.insert_row()
    assert len(page.sheet().rows) == 3 and page.undo_button.isEnabled()
    assert page.undo() and len(page.sheet().rows) == 2
    # type into a cell, then fill it down
    ev = [model.column_name(c) for c in range(model.columnCount())].index("evidence_type")
    model.setData(model.index(0, ev), "bone")
    page.table.select_block(0, ev, 2, 1)
    assert page.table.fill_down() == 1 and [r[2] for r in page.sheet().rows] == ["bone", "bone"]
    QApplication.clipboard().setText("9895\tBovidae\tbone\tpasted\n")
    page.table.select_block(2, 0, 1, 1) if model.rowCount() > 2 else page.table.setCurrentIndex(model.index(1, 0))
    assert page.table.paste_clipboard()
    assert any(r[0] == "9895" for r in page.sheet().rows)
    page.table.select_block(0, 0, 1, 1)
    assert page.delete_rows() == 1
    assert page.undo()


def test_choice_columns_offer_their_values(tmp_path):
    page, _ = make_page(tmp_path)
    page.taxon_edit.setText("Bovidae")
    page.add_current()
    model = page.model()
    names = [model.column_name(c) for c in range(model.columnCount())]
    scope = model.index(0, names.index("scope"))
    assert model.data(scope, ROLE_COLUMN_KIND) == "choice"
    assert model.data(scope, ROLE_CHOICES) == ["Site", "Sample"]
    assert model.data(model.index(0, names.index("notes")), ROLE_CHOICES) == []


def test_problems_are_marked_in_the_table_and_listed(tmp_path):
    page, _ = make_page(tmp_path)
    page.taxon_edit.setText("Bovidae")
    page.site_combo.setCurrentText("Nowhere")
    page.add_current()
    assert "no sample in the sample sheet is at site 'Nowhere'" in page.issues_label.text()
    assert page.model().local_problem_count() == (0, 1)


# ------------------------------------------------------------------------------------------ the window and the sample sheet

def test_sites_follow_an_edited_sheet_held_by_the_window(tmp_path):
    win = FilletLaunchWizard(WizardState(workflow="batch", name="x"), validate_fn=lambda s, tiers=(), **k: make_report([], tiers))
    try:
        win.sheet = Sheet(columns=["library_id", "site_name", "age_BP"], rows=[["Z1", "Hall", "900"]], edited=True)
        page = win.pages[KEY_TO_ID["fossil"]]
        page.set_state(win.state)
        assert page.site_names() == ["Hall"]
    finally:
        win.close_forced()


# ------------------------------------------------------------------------------------------ tooltips

@pytest.mark.parametrize("workflow", ["batch", "metagenome", "classify"])
def test_every_control_on_the_page_has_a_tooltip(tmp_path, workflow):
    page, state = make_page(tmp_path)
    state.workflow = workflow
    page.scope_combo.setCurrentIndex(1)
    page.apply_control_tips()
    assert control_tips.uncovered(page, frozenset()) == []
    page.scope_combo.setCurrentIndex(0)
    page.apply_control_tips()
    assert control_tips.uncovered(page, frozenset()) == []


# ------------------------------------------------------------------------------------------ review fixes

def test_a_file_loaded_from_another_profile_is_not_rewritten_by_autosave(tmp_path):
    page, state = make_page(tmp_path)
    page.lookup("bison")
    page.choose_hit(page.index.resolve("Bison priscus"))
    assert page.add_current()
    assert page.save_as(str(tmp_path / "A.tsv"))
    other = tmp_path / "B.tsv"
    other.write_text("taxon\tsite_name\n9900\tElsewhere\n", encoding="utf-8")
    before = other.read_text(encoding="utf-8")
    state2 = WizardState(workflow="batch", name="two")
    state2.set_option("fossil-table", str(other))
    page.set_state(state2)
    settle()
    assert not page._owned
    page.model().setData(page.model().index(0, 1), "Edited")
    QTest.qWait(1000)
    page.flush()
    assert other.read_text(encoding="utf-8") == before
    assert "not saved" in page.status.text()


def test_a_late_read_does_not_replace_a_restored_table(tmp_path):
    page, state = make_page(tmp_path, fossil=YUKON_LIKE)
    other = tmp_path / "X.tsv"
    other.write_text("taxon\tsite_name\n9900\tElsewhere\n", encoding="utf-8")
    state2 = WizardState(workflow="batch", name="two")
    state2.set_option("fossil-table", str(other))
    page.set_state(state2)                                      # starts the read of X.tsv
    restored = Sheet(columns=["taxon", "site_name"], rows=[["Bison", "*"], ["Ovis", "*"], ["Bos", "*"]], edited=True)
    page.restore_sheet(restored)                                # a recovered draft arrives before the read lands
    settle()
    assert len(page.sheet().rows) == 3 and page.sheet().edited and page.unsaved_sheet() is not None


def test_a_header_file_with_a_list_suffix_is_flagged_as_an_error(tmp_path):
    (tmp_path / "t.txt").write_text("taxon\tsite_name\nBison priscus\tCave\nOvis\tCave\n", encoding="utf-8")
    page, state = make_page(tmp_path)
    assert page.load_file(str(tmp_path / "t.txt"))
    settle()
    errors = [p for p in page.problems() if p.severity == "error"]
    assert any("run would read" in p.text for p in errors)
    assert "error" in page.status.text()
    (tmp_path / "ok.tsv").write_text("taxon\tsite_name\nBison priscus\tCave\n", encoding="utf-8")
    page.load_file(str(tmp_path / "ok.tsv"))
    settle()
    assert not [p for p in page.problems() if "run would read" in p.text]


def test_runner_ids_are_never_reused_so_a_dead_runners_result_cannot_reach_a_new_one():
    import time
    from qtpy.QtCore import QObject
    from fillet.gui.launch_wizard.workers import TaskRunner
    ids = set()
    for _ in range(50):
        holder = QObject()
        runner = TaskRunner(holder)
        assert runner._id not in ids
        ids.add(runner._id)
        del runner
        holder.deleteLater()
        QApplication.sendPostedEvents(None, 0)
    hits = []
    holder_a = QObject()
    a = TaskRunner(holder_a)
    a.submit("read", lambda: (time.sleep(0.1), "OLD")[1], lambda r, e: hits.append(("A", r)))
    holder_a.deleteLater()
    QApplication.sendPostedEvents(None, 0)
    del a, holder_a
    holder_b = QObject()
    b = TaskRunner(holder_b)
    b.submit("read", lambda: (time.sleep(0.3), "NEW")[1], lambda r, e: hits.append(("B", r)))
    assert wait_for_tasks(10)
    QTest.qWait(50)
    assert ("B", "NEW") in hits and ("B", "OLD") not in hits


# ------------------------------------------------------------------------------------------ screenshots (only with FOSSIL_SCREEN_DIR)

@pytest.mark.skipif(not SCREENS, reason="screenshots are written only when FOSSIL_SCREEN_DIR is set")
def test_screenshots(tmp_path):
    win = FilletLaunchWizard(WizardState(workflow="batch", name="demo"), validate_fn=lambda s, tiers=(), **k: make_report([], tiers))
    win.resize(1400, 1000)
    try:
        (tmp_path / "meta.tsv").write_text(SHEET, encoding="utf-8")
        win.state.options["metadata"] = str(tmp_path / "meta.tsv")
        win.state.options["nodes"], win.state.options["names"] = fake_files(tmp_path)
        win.show()
        page = win.pages[KEY_TO_ID["fossil"]]
        win.jump_to(KEY_TO_ID["fossil"])
        settle(400)
        shot(win, "01_empty.png")
        page.lookup("bison")
        page.choose_hit(page.index.resolve("Bison priscus"))
        page.site_combo.setCurrentText("Cave A")
        page.evidence_combo.setCurrentText("bone")
        page.add_current()
        page.taxon_edit.setText("Bovidae")
        page.add_current()
        page.taxon_edit.setText("American bison")
        page._on_taxon_enter()
        shot(win, "02_hand_entry.png")
        page.scope_combo.setCurrentIndex(1)
        page.set_checked_samples(["L1", "L2"])
        page.add_current()
        shot(win, "03_sample_scope.png")
        page.write_template(str(tmp_path / "fossil_template.tsv"))
        shot(win, "04_template_written.png")
    finally:
        win.close_forced()
