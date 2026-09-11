"""Regression tests for LiveBatchDisplay's DB-build substage progress API
(set_db_substage_label / set_db_substage_progress), added to give
fillet download-nt / fillet build-kraken-db a live progress readout for
substeps whose completion fraction isn't file-size-based (e.g. a percentage
parsed live from a subprocess's own stdout, like krakenuniq-build's
"Processed N sequences" during set_lcas) -- an alternative/addition to the
existing set_db_substage(watch=[...]) byte-rate mechanism.
"""
from fillet.batch_display import LiveBatchDisplay


def _db_build_display() -> LiveBatchDisplay:
    """A display in "DB Build" footer mode (n_samples=0), matching how
    dbfetch.py drives it for the whole-command DB-build phase."""
    disp = LiveBatchDisplay(n_samples=1, verbose=False)
    disp.set_phase(1, 1, "fillet build-kraken-db", n_samples=0)
    return disp


class TestSetDbSubstageProgress:
    def test_percentage_and_note_appear_in_footer(self):
        disp = _db_build_display()
        disp.set_db_substage("[3/6] Running krakenuniq-build", total=6)
        disp.set_db_substage_progress(73.2, "3,263,512 / 3,273,146 sequences")
        lines = disp._build_footer_lines(160)
        db_line = next(l for l in lines if "DB Build" in l)
        assert "73%" in db_line
        assert "3,263,512 / 3,273,146 sequences" in db_line

    @staticmethod
    def _plain_suffix_after_step_count(db_line: str) -> str:
        """The plain (no-ANSI) text after the literal "step 1/6" marker and
        before the wave panel's escape codes start -- e.g. "  ·  0s" with no
        substage %, or "  ·  73%  (note)  ·  0s" once a substage percentage
        is set. Isolates set_db_substage_progress's own contribution from
        the step-count bar's OWN unrelated "NN%" (rendered by _mini_bar for
        steps-done/steps-total, e.g. "step 1/6 ... 17%" -- present
        regardless of set_db_substage_progress)."""
        plain = db_line.split("\x1b")[0]
        return plain.split("step 1/6", 1)[1]

    def test_no_percentage_set_shows_no_fabricated_number(self):
        """A substage that never calls set_db_substage_progress (e.g.
        db_sort's own sorting pass, which has no internal progress signal at
        all) must not show a substage percentage -- honesty over a fake bar.
        (The step-count bar itself always renders its own N-of-total %, e.g.
        "step 1/6 ... 17%" -- that's unrelated to set_db_substage_progress
        and must stay; only the extra "· NN%" substage readout is asserted
        absent here.)"""
        disp = _db_build_display()
        disp.set_db_substage("[3/6] Running krakenuniq-build", total=6)
        lines = disp._build_footer_lines(160)
        db_line = next(l for l in lines if "DB Build" in l)
        suffix = self._plain_suffix_after_step_count(db_line)
        assert "%" not in suffix, f"no substage percentage should appear: {suffix!r}"

    def test_progress_clears_when_pct_is_none(self):
        disp = _db_build_display()
        disp.set_db_substage("[3/6] Running krakenuniq-build", total=6)
        disp.set_db_substage_progress(42.0, "some note")
        disp.set_db_substage_progress(None)
        lines = disp._build_footer_lines(160)
        db_line = next(l for l in lines if "DB Build" in l)
        suffix = TestSetDbSubstageProgress._plain_suffix_after_step_count(db_line)
        assert "%" not in suffix
        assert "some note" not in suffix

    def test_new_substage_does_not_inherit_prior_percentage(self):
        """set_db_substage() (a genuinely new top-level step) must reset any
        percentage left over from the PREVIOUS substage -- a stale % from a
        different unit of work must never visually carry over."""
        disp = _db_build_display()
        disp.set_db_substage("[3/6] Running krakenuniq-build", total=6)
        disp.set_db_substage_progress(88.0, "88 of 100")
        disp.set_db_substage("[4/6] Verifying build classified successfully")
        lines = disp._build_footer_lines(160)
        db_line = next(l for l in lines if "DB Build" in l)
        assert "88%" not in db_line
        assert "88 of 100" not in db_line

    def test_percentage_is_clamped_to_0_100(self):
        disp = _db_build_display()
        disp.set_db_substage("[3/6] Running krakenuniq-build", total=6)
        disp.set_db_substage_progress(142.0)
        lines = disp._build_footer_lines(160)
        db_line = next(l for l in lines if "DB Build" in l)
        assert "100%" in db_line
        assert "142%" not in db_line


class TestSetDbSubstageLabel:
    def test_updates_label_without_advancing_step_counter(self):
        disp = _db_build_display()
        # Simulate reaching the 3rd of 6 named top-level steps.
        disp.set_db_substage("[1/6] step one", total=6)
        disp.set_db_substage("[2/6] step two")
        disp.set_db_substage("[3/6] Running krakenuniq-build")
        assert disp._db_steps_done == 3
        disp.set_db_substage_label("[3/6] Running krakenuniq-build  ·  set_lcas -- processing sequences")
        assert disp._db_steps_done == 3, \
            "set_db_substage_label must not count as a new top-level step"
        lines = disp._build_footer_lines(160)
        stage_line = next(l for l in lines if "set_lcas" in l)
        assert "processing sequences" in stage_line

    def test_does_not_reset_watch_list_or_percentage(self):
        """Unlike set_db_substage (a new counted step, which resets watch/%),
        set_db_substage_label is a same-step text update -- an in-flight
        percentage/byte-watch must survive it."""
        disp = _db_build_display()
        disp.set_db_substage("[3/6] Running krakenuniq-build", total=6)
        disp.set_db_substage_progress(55.0, "some note")
        disp.set_db_substage_label("[3/6] Running krakenuniq-build  ·  set_lcas")
        lines = disp._build_footer_lines(160)
        db_line = next(l for l in lines if "DB Build" in l)
        assert "55%" in db_line
        assert "some note" in db_line
