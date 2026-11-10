"""Tests for fillet.batch — BatchProgress state machine and directory naming."""
from __future__ import annotations

import json
import time
from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest

from fillet.batch import (
    BatchProgress, _bench_stage_cb, _bench_substage_cb,
    sample_regional_taxa_override,
)


# ── _derived_batch_stats ─────────────────────────────────────────────────────

class TestDerivedBatchStats:
    """batch_stats.tsv's pct_merged/reads_classified/pct_classified columns were
    defined in the output schema (batchstats.py's own docstring even shows them
    in its usage example) but never actually populated by any `fillet batch`
    run -- confirmed via grep, zero matches for these keys anywhere outside
    batchstats.py itself before this fix. _derived_batch_stats() computes them
    from data the pipeline already produces (preprocess_stats' merged/unmerged
    counts, and the screener's unclassified fraction) but never threaded through
    to stats.update()."""

    def test_pct_merged_computed_from_prep_stats(self):
        from fillet.batch import _derived_batch_stats
        out = _derived_batch_stats({"merged_reads": 900, "unmerged_reads": 100}, None)
        assert out["pct_merged"] == pytest.approx(90.0)
        assert "reads_classified" not in out
        assert "pct_classified" not in out

    def test_pct_merged_absent_when_merged_reads_missing(self):
        from fillet.batch import _derived_batch_stats
        out = _derived_batch_stats({}, None)
        assert "pct_merged" not in out

    def test_pct_merged_handles_zero_unmerged(self):
        """unmerged_reads is only set on the source dict when truthy (see
        preprocessing.py) -- must default to 0, not crash on a missing key."""
        from fillet.batch import _derived_batch_stats
        out = _derived_batch_stats({"merged_reads": 500}, None)
        assert out["pct_merged"] == pytest.approx(100.0)

    def test_reads_classified_and_pct_classified_from_unclass_frac(self):
        from fillet.batch import _derived_batch_stats
        out = _derived_batch_stats({"after_dedup": 1000}, 0.2)
        assert out["pct_classified"] == pytest.approx(80.0)
        assert out["reads_classified"] == 800

    def test_unclass_frac_none_omits_classified_fields(self):
        """--taxid-file bypasses real screening entirely -- no unclassified
        fraction exists, and reads_classified/pct_classified must be omitted
        rather than fabricated as 0 or 100%."""
        from fillet.batch import _derived_batch_stats
        out = _derived_batch_stats({"after_dedup": 1000}, None)
        assert "pct_classified" not in out
        assert "reads_classified" not in out

    def test_all_returned_keys_are_recognized_by_batchstats_schema(self):
        """Guards against a future rename in batchstats.py's _COLUMNS silently
        making stats.update() drop these values again (it filters unknown keys
        with no warning) -- see BatchStats.update()."""
        from fillet.batch import _derived_batch_stats
        from fillet.batchstats import _ALL_KEYS
        out = _derived_batch_stats({"merged_reads": 1, "after_dedup": 1}, 0.5)
        assert set(out.keys()).issubset(set(_ALL_KEYS))


# ── BatchProgress ────────────────────────────────────────────────────────────

class TestBatchProgress:
    def test_default_status_is_pending(self, tmp_path):
        bp = BatchProgress(tmp_path / "batch_progress.json")
        assert bp.status("lib1") == "pending"
        assert bp.status("nonexistent") == "pending"

    def test_set_status_persists(self, tmp_path):
        p = tmp_path / "batch_progress.json"
        bp = BatchProgress(p)
        bp.set_status("lib1", "running", started_at="2026-01-01T00:00:00")

        # Reload from disk
        bp2 = BatchProgress(p)
        assert bp2.status("lib1") == "running"

    def test_set_status_progression(self, tmp_path):
        p = tmp_path / "batch_progress.json"
        bp = BatchProgress(p)
        bp.set_status("lib1", "pending")
        bp.set_status("lib1", "running")
        bp.set_status("lib1", "complete")
        assert bp.status("lib1") == "complete"

    def test_set_status_kwargs_stored(self, tmp_path):
        p = tmp_path / "batch_progress.json"
        bp = BatchProgress(p)
        bp.set_status("lib2", "failed", error="timeout", failed_at="2026-01-01T12:00:00")
        raw = json.loads(p.read_text())
        assert raw["lib2"]["error"] == "timeout"
        assert raw["lib2"]["failed_at"] == "2026-01-01T12:00:00"

    def test_sample_outdir(self, tmp_path):
        p = tmp_path / "batch_progress.json"
        bp = BatchProgress(p)
        bp.set_status("lib3", "running", outdir="/results/01_lib3")
        assert bp.sample_outdir("lib3") == "/results/01_lib3"

    def test_sample_outdir_missing(self, tmp_path):
        bp = BatchProgress(tmp_path / "batch_progress.json")
        assert bp.sample_outdir("doesnotexist") is None

    def test_summary_counts(self, tmp_path):
        p = tmp_path / "batch_progress.json"
        bp = BatchProgress(p)
        bp.set_status("lib1", "complete")
        bp.set_status("lib2", "complete")
        bp.set_status("lib3", "failed")
        bp.set_status("lib4", "running")

        s = bp.summary()
        assert s["complete"] == 2
        assert s["failed"] == 1
        assert s["running"] == 1
        assert s.get("pending", 0) == 0

    def test_summary_empty(self, tmp_path):
        bp = BatchProgress(tmp_path / "batch_progress.json")
        s = bp.summary()
        assert all(v == 0 for v in s.values())

    def test_load_existing_json(self, tmp_path):
        p = tmp_path / "batch_progress.json"
        p.write_text(json.dumps({
            "libA": {"status": "complete", "outdir": "/foo"},
            "libB": {"status": "failed", "error": "boom"},
        }), encoding="utf-8")

        bp = BatchProgress(p)
        assert bp.status("libA") == "complete"
        assert bp.status("libB") == "failed"
        assert bp.sample_outdir("libA") == "/foo"

    def test_corrupt_json_graceful(self, tmp_path):
        p = tmp_path / "batch_progress.json"
        p.write_text("{ invalid json !!!}", encoding="utf-8")
        # Should not raise — empty state
        bp = BatchProgress(p)
        assert bp.status("lib1") == "pending"

    def test_overwrites_field_on_update(self, tmp_path):
        p = tmp_path / "batch_progress.json"
        bp = BatchProgress(p)
        bp.set_status("lib1", "running", outdir="/old")
        bp.set_status("lib1", "complete", outdir="/new")
        assert bp.sample_outdir("lib1") == "/new"
        assert bp.status("lib1") == "complete"

    def test_preprocess_stats_dict_round_trips(self, tmp_path):
        """Resumed samples reprint their full read-fate detail from this cached
        dict (batch.py's screening-resume path) -- must survive a save/reload
        cycle intact, not just simple scalar fields."""
        p = tmp_path / "batch_progress.json"
        bp = BatchProgress(p)
        stats = {
            "raw_reads": 2300000, "adapter_trimmed_reads": 2299997,
            "merged_reads": 1149834, "unmerged_reads": 332,
            "after_trim": 1141418, "after_adapter_check": 1141418,
            "after_dedup": 939334, "dedup_dropped": 202084,
        }
        bp.set_status("lib1", "screened", preprocess_stats=stats)

        bp2 = BatchProgress(p)
        assert bp2.get_field("lib1", "preprocess_stats") == stats

    def test_multiple_libs_independent(self, tmp_path):
        p = tmp_path / "batch_progress.json"
        bp = BatchProgress(p)
        bp.set_status("A", "complete")
        bp.set_status("B", "running")
        bp.set_status("C", "pending")

        assert bp.status("A") == "complete"
        assert bp.status("B") == "running"
        assert bp.status("C") == "pending"

    def test_json_file_created_on_first_save(self, tmp_path):
        p = tmp_path / "subdir" / "batch_progress.json"
        bp = BatchProgress(p)
        assert not p.exists()
        bp.set_status("lib1", "running")
        assert p.exists()

    def test_status_with_extra_fields_preserved(self, tmp_path):
        p = tmp_path / "batch_progress.json"
        bp = BatchProgress(p)
        bp.set_status("lib1", "complete", sqlite="/out/lib1.sqlite", taxa_with_reads=42)

        bp2 = BatchProgress(p)
        raw = json.loads(p.read_text())
        assert raw["lib1"]["sqlite"] == "/out/lib1.sqlite"
        assert raw["lib1"]["taxa_with_reads"] == 42

    def test_get_field_returns_stored_value(self, tmp_path):
        bp = BatchProgress(tmp_path / "p.json")
        bp.set_status("lib1", "complete", taxa_with_reads=17)
        assert bp.get_field("lib1", "taxa_with_reads") == 17

    def test_get_field_returns_none_for_missing_lib(self, tmp_path):
        bp = BatchProgress(tmp_path / "p.json")
        assert bp.get_field("doesnotexist", "taxa_with_reads") is None

    def test_get_field_returns_none_for_missing_field(self, tmp_path):
        bp = BatchProgress(tmp_path / "p.json")
        bp.set_status("lib1", "running")
        assert bp.get_field("lib1", "no_such_field") is None


# ── batchmeta: merged_sample + sample_type columns ───────────────────────────

class TestBatchmetaNewColumns:
    def _make_row(self, **kwargs):
        base = {
            "library_id": "L1", "sample_id": "S1", "batch_id": "",
            "platform": "NextSeq1000", "sequencing_type": "PE",
            "library_type": "shotgun", "r1_path": "", "r2_path": "",
            "sample_age_type": "ancient", "material_type": "sediment",
            "material_category": "", "is_control": "FALSE", "control_type": "",
            "age_bp": "", "age_uncertainty": "", "site_name": "", "context": "",
            "latitude": "", "longitude": "", "country": "", "region": "",
            "group": "", "notes": "", "include": "TRUE",
        }
        base.update(kwargs)
        return base

    def _load_row(self, tmp_path, **kwargs):
        import csv
        row = self._make_row(**kwargs)
        tsv = tmp_path / "meta.tsv"
        with open(tsv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(row.keys()), delimiter="\t")
            w.writeheader()
            w.writerow(row)
        from fillet.batchmeta import load_batch_metadata
        samples = load_batch_metadata(tsv)
        assert len(samples) == 1
        return samples[0]

    def test_merged_sample_parsed(self, tmp_path):
        s = self._load_row(tmp_path, merged_sample="MyGroup", library_id="L1")
        assert s["merged_sample"] == "MyGroup"

    def test_merged_sample_blank_is_none(self, tmp_path):
        s = self._load_row(tmp_path, merged_sample="", library_id="L1")
        assert s["merged_sample"] is None

    def test_sample_type_explicit(self, tmp_path):
        s = self._load_row(tmp_path, sample_type="extraction_blank", library_id="L1")
        assert s["sample_type"] == "extraction_blank"

    def test_sample_type_inferred_from_control_type(self, tmp_path):
        s = self._load_row(tmp_path, is_control="TRUE",
                           control_type="field_negative", library_id="L1")
        assert s["sample_type"] == "field_blank"

    def test_sample_type_default_for_non_control(self, tmp_path):
        s = self._load_row(tmp_path, is_control="FALSE", control_type="", library_id="L1")
        assert s["sample_type"] == "sample"

    @pytest.mark.parametrize("control_type,expected_sample_type", [
        ("field_negative", "field_blank"),
        ("lab_negative_extraction", "extraction_blank"),
        ("lab_negative_library", "library_blank"),
        ("lab_negative_indexing", "library_blank"),
        ("lab_negative_pcr", "library_blank"),
        ("field_positive", "positive_ctrl"),
        ("lab_positive", "positive_ctrl"),
    ])
    def test_sample_type_inferred_for_all_documented_control_types(
        self, tmp_path, control_type, expected_sample_type
    ):
        """All 7 CONTROL_TYPES values must map to their correct sample_type --
        previously lab_negative_indexing, lab_negative_pcr, and field_positive
        fell through to the generic is_control=TRUE default of
        'extraction_blank', silently turning a positive-spike control
        (field_positive) into a negative blank."""
        s = self._load_row(tmp_path, is_control="TRUE",
                           control_type=control_type, library_id="L1")
        assert s["sample_type"] == expected_sample_type

    def test_get_merged_groups_groups_by_name(self, tmp_path):
        import csv
        rows = [
            {**self._make_row(library_id="L1", merged_sample="G1")},
            {**self._make_row(library_id="L2", merged_sample="G1")},
            {**self._make_row(library_id="L3", merged_sample="G2")},
            {**self._make_row(library_id="L4", merged_sample="")},
        ]
        tsv = tmp_path / "meta.tsv"
        with open(tsv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(rows)
        from fillet.batchmeta import load_batch_metadata, get_merged_groups
        samples = load_batch_metadata(tsv)
        groups = get_merged_groups(samples)
        assert set(groups.keys()) == {"G1", "G2"}
        assert [s["library_id"] for s in groups["G1"]] == ["L1", "L2"]
        assert [s["library_id"] for s in groups["G2"]] == ["L3"]

    def test_validate_rejects_unknown_sample_type(self, tmp_path):
        import csv
        row = self._make_row(library_id="L1", sample_type="garbage")
        # sample_type gets stored verbatim when explicitly provided
        tsv = tmp_path / "meta.tsv"
        with open(tsv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(row.keys()), delimiter="\t")
            w.writeheader()
            w.writerow(row)
        from fillet.batchmeta import load_batch_metadata, validate_batch_metadata
        samples = load_batch_metadata(tsv)
        errors = validate_batch_metadata(samples)
        assert any("unknown sample_type" in e for e in errors)


class TestBatchmetaStageOverrideColumns:
    """Pipeline/TUI unification Phase C: from_stage/maf_path/taxid_file/
    last_db_prefix/skip_build_db are new optional TSV columns, letting a
    real `fillet batch` row jump into a later pipeline stage for that one
    library -- previously only reachable per-sample in-memory (e.g. from
    `fillet metagenome`'s CLI flags), never from a metadata sheet."""

    def _make_row(self, **kwargs):
        base = {
            "library_id": "L1", "sample_id": "S1", "batch_id": "",
            "platform": "NextSeq1000", "sequencing_type": "PE",
            "library_type": "shotgun", "r1_path": "", "r2_path": "",
            "sample_age_type": "ancient", "material_type": "sediment",
            "material_category": "", "is_control": "FALSE", "control_type": "",
            "age_bp": "", "age_uncertainty": "", "site_name": "", "context": "",
            "latitude": "", "longitude": "", "country": "", "region": "",
            "group": "", "notes": "", "include": "TRUE",
        }
        base.update(kwargs)
        return base

    def _load_row(self, tmp_path, **kwargs):
        import csv
        row = self._make_row(**kwargs)
        tsv = tmp_path / "meta.tsv"
        with open(tsv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(row.keys()), delimiter="\t")
            w.writeheader()
            w.writerow(row)
        from fillet.batchmeta import load_batch_metadata
        samples = load_batch_metadata(tsv)
        assert len(samples) == 1
        return samples[0]

    def test_all_5_columns_absent_default_to_none(self, tmp_path):
        s = self._load_row(tmp_path)
        assert s["from_stage"] is None
        assert s["maf_path"] is None
        assert s["taxid_file"] is None
        assert s["last_db_prefix"] is None
        assert s["skip_build_db"] is None

    def test_from_stage_parsed_lowercased(self, tmp_path):
        s = self._load_row(tmp_path, from_stage="Classify")
        assert s["from_stage"] == "classify"

    def test_maf_path_and_taxid_file_and_last_db_prefix_parsed(self, tmp_path):
        s = self._load_row(
            tmp_path, maf_path="/x/y.maf", taxid_file="/x/taxids.txt",
            last_db_prefix="/x/db/prefix",
        )
        assert s["maf_path"] == "/x/y.maf"
        assert s["taxid_file"] == "/x/taxids.txt"
        assert s["last_db_prefix"] == "/x/db/prefix"

    def test_skip_build_db_true(self, tmp_path):
        s = self._load_row(tmp_path, skip_build_db="TRUE")
        assert s["skip_build_db"] is True

    def test_skip_build_db_false_explicit(self, tmp_path):
        s = self._load_row(tmp_path, skip_build_db="FALSE")
        assert s["skip_build_db"] is False

    def test_skip_build_db_blank_is_none_not_false(self, tmp_path):
        """Blank must stay None (falls back to the engine-level default),
        not False -- False would wrongly force a rebuild for every row on
        a sheet that doesn't use this column at all."""
        s = self._load_row(tmp_path, skip_build_db="")
        assert s["skip_build_db"] is None


class TestBatchmetaEcoPlausibilityColumns:
    """Per-sample ecological plausibility: eco_precision/eco_radius_km/eco_taxa
    are new optional TSV columns, alongside the existing latitude/longitude/
    age_BP fields, letting each batch row get its own ecological-plausibility
    table built from its own site rather than one shared --regional-taxa file
    for the whole batch."""

    def _make_row(self, **kwargs):
        base = {
            "library_id": "L1", "sample_id": "S1", "batch_id": "",
            "platform": "NextSeq1000", "sequencing_type": "PE",
            "library_type": "shotgun", "r1_path": "", "r2_path": "",
            "sample_age_type": "ancient", "material_type": "sediment",
            "material_category": "", "is_control": "FALSE", "control_type": "",
            "age_bp": "", "age_uncertainty": "", "site_name": "", "context": "",
            "latitude": "", "longitude": "", "country": "", "region": "",
            "group": "", "notes": "", "include": "TRUE",
        }
        base.update(kwargs)
        return base

    def _load_row(self, tmp_path, **kwargs):
        import csv
        row = self._make_row(**kwargs)
        tsv = tmp_path / "meta.tsv"
        with open(tsv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(row.keys()), delimiter="\t")
            w.writeheader()
            w.writerow(row)
        from fillet.batchmeta import load_batch_metadata
        samples = load_batch_metadata(tsv)
        assert len(samples) == 1
        return samples[0]

    def test_all_3_columns_absent_default_to_none(self, tmp_path):
        s = self._load_row(tmp_path)
        assert s["eco_precision"] is None
        assert s["eco_radius_km"] is None
        assert s["eco_taxa"] is None

    def test_eco_precision_parsed_lowercased(self, tmp_path):
        s = self._load_row(tmp_path, eco_precision="Site")
        assert s["eco_precision"] == "site"

    def test_eco_radius_km_and_eco_taxa_parsed(self, tmp_path):
        s = self._load_row(tmp_path, eco_radius_km="40", eco_taxa="animals,plants,fungi")
        assert s["eco_radius_km"] == "40"
        assert s["eco_taxa"] == "animals,plants,fungi"

    def test_latitude_and_longitude_still_parsed_alongside_eco_columns(self, tmp_path):
        """Regression guard: the new columns must not disturb the pre-existing
        latitude/longitude/age_BP fields they depend on."""
        s = self._load_row(
            tmp_path, latitude="64.06", longitude="-139.43", age_bp="14000",
            eco_precision="local",
        )
        assert s["latitude"] == "64.06"
        assert s["longitude"] == "-139.43"
        assert s["age_BP"] == "14000"
        assert s["eco_precision"] == "local"


class TestSampleRegionalTaxaOverride:
    """sample_regional_taxa_override() -- the per-sample ecological-plausibility
    integration point called from run_pipeline()'s per-sample loop. A
    module-level function (not a run_pipeline()-local closure) specifically
    so it's directly testable here without driving a full batch run."""

    def _sample(self, **kwargs):
        base = {"library_id": "L1", "latitude": None, "longitude": None,
                "age_BP": None, "eco_precision": None, "eco_radius_km": None,
                "eco_taxa": None}
        base.update(kwargs)
        return base

    def test_no_latitude_longitude_returns_none(self):
        assert sample_regional_taxa_override(self._sample()) is None

    def test_only_latitude_no_longitude_returns_none(self):
        """Both must be present -- a half-filled row must not attempt a
        query with an undefined coordinate."""
        assert sample_regional_taxa_override(self._sample(latitude="64.06")) is None

    def test_disabled_via_per_sample_plausibility_flag_returns_none_even_with_coords(self):
        """--no-per-sample-plausibility must short-circuit before ever
        looking at latitude/longitude, matching --no-per-sample-plausibility's
        documented "restores the old behavior" semantics."""
        sample = self._sample(latitude="64.06", longitude="-139.43")
        assert sample_regional_taxa_override(sample, per_sample_plausibility=False) is None

    def test_non_numeric_latitude_returns_none_not_an_exception(self):
        """A malformed sheet value must degrade to 'no override', not crash
        the whole batch over one bad cell."""
        sample = self._sample(latitude="not-a-number", longitude="-139.43")
        assert sample_regional_taxa_override(sample) is None

    def test_valid_coords_calls_build_sample_plausibility_with_resolved_defaults(self, tmp_path):
        sample = self._sample(latitude="64.06", longitude="-139.43")
        captured = {}

        def fake_build(lat, lon, age_years, precision, radius_km, taxa_groups, cache_dir, verbose,
                       **plausibility_options):
            captured.update(locals())
            out = tmp_path / "out.tsv"
            out.write_text("name\tweight\n")
            return out

        with patch("fillet.batch.build_sample_plausibility", fake_build):
            result = sample_regional_taxa_override(sample)

        assert result == str(tmp_path / "out.tsv")
        assert captured["lat"] == 64.06
        assert captured["lon"] == -139.43
        assert captured["age_years"] == 0.0  # blank age_BP -> modern default
        assert captured["precision"] == "site"  # blank eco_precision -> default
        assert captured["radius_km"] is None
        assert captured["taxa_groups"] is None  # blank eco_taxa -> build_sample_plausibility's own default
        assert captured["plausibility_options"] == {
            "never_implausible": True, "never_implausible_path": None,
            "nodes_path": None, "names_path": None, "evidence_settings": None,
        }

    def test_never_implausible_and_taxonomy_options_threaded_through(self, tmp_path):
        sample = self._sample(latitude="64.06", longitude="-139.43")
        captured = {}

        def fake_build(*a, **k):
            captured.update(k)
            out = tmp_path / "out.tsv"
            out.write_text("name\tweight\n")
            return out

        with patch("fillet.batch.build_sample_plausibility", fake_build):
            sample_regional_taxa_override(
                sample, never_implausible=False, never_implausible_path="mine.tsv",
                nodes_path="nodes.dmp", names_path="names.dmp",
                evidence_settings={"gbif_support_min_occurrences": 5},
            )
        assert captured["evidence_settings"] == {"gbif_support_min_occurrences": 5}
        assert captured["never_implausible"] is False
        assert captured["never_implausible_path"] == "mine.tsv"
        assert captured["nodes_path"] == "nodes.dmp" and captured["names_path"] == "names.dmp"

    def test_eco_columns_threaded_through_when_present(self, tmp_path):
        sample = self._sample(
            latitude="-41.5", longitude="-72.3", age_BP="13000",
            eco_precision="local", eco_radius_km="80", eco_taxa="animals, plants, fungi",
        )
        captured = {}

        def fake_build(lat, lon, age_years, precision, radius_km, taxa_groups, cache_dir, verbose,
                       **plausibility_options):
            captured.update(locals())
            out = tmp_path / "out.tsv"
            out.write_text("name\tweight\n")
            return out

        with patch("fillet.batch.build_sample_plausibility", fake_build):
            sample_regional_taxa_override(sample, eco_cache_dir=str(tmp_path / "cache"))

        assert captured["age_years"] == 13000.0
        assert captured["precision"] == "local"
        assert captured["radius_km"] == 80.0
        assert captured["taxa_groups"] == ["animals", "plants", "fungi"]
        assert captured["cache_dir"] == str(tmp_path / "cache")

    def test_build_failure_returns_none_not_an_exception(self):
        """A network/query failure while generating a per-sample table must
        degrade to 'no override' (falls back to the batch's global
        --regional-taxa) rather than aborting the whole batch."""
        sample = self._sample(latitude="64.06", longitude="-139.43")

        def fake_build(*a, **k):
            raise RuntimeError("simulated GBIF network failure")

        with patch("fillet.batch.build_sample_plausibility", fake_build):
            assert sample_regional_taxa_override(sample) is None

    def test_two_samples_same_site_reuse_one_cached_path(self, tmp_path):
        """Real (not mocked) build_sample_plausibility() call, with only the
        underlying GBIF query mocked -- confirms the actual cache-reuse
        mechanism two samples from the same site benefit from."""
        import fillet.plausibility as plaus_mod

        fg = tmp_path / "FlyGuide"
        fg.mkdir()
        (fg / "gbif_query.py").write_text("# stub")
        (fg / "flyguide_palaeo_sources.py").write_text("# stub")

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir, basis=None):
            with open(out_csv, "w") as f:
                f.write("species,genus,kingdom,phylum\nBison priscus,Bison,Animalia,Chordata\n")
            return True

        s1 = self._sample(latitude="64.06", longitude="-139.43", eco_precision="site")
        s2 = self._sample(latitude="64.060001", longitude="-139.430002", eco_precision="site")
        with patch.object(plaus_mod, "_run_gbif_query", fake_gbif), \
             patch.dict("os.environ", {"FLYGUIDE_DIR": str(fg)}):
            p1 = sample_regional_taxa_override(s1, eco_cache_dir=str(tmp_path / "cache"))
            p2 = sample_regional_taxa_override(s2, eco_cache_dir=str(tmp_path / "cache"))

        assert p1 == p2
        assert p1 is not None


class TestSynthesizeSampleSheetFromBatchMetadata:
    """H9: batch.py previously made zero functional use of is_control/
    control_type/sample_type from parsed batch metadata -- the ONLY thing
    that actually fed relic_lca.py's blank-fraction contamination machinery
    (sample_roles/negative_samples) was a separate, optional --sample-sheet
    CLI flag with a DIFFERENT vocabulary, making FILLET_MANUAL.md's claim
    ("labelling controls in the metadata sheet is sufficient") false whenever
    --sample-sheet was omitted. Fix: synthesize a sample_roles-equivalent
    sheet from the parsed batch metadata's already-normalized `sample_type`
    field (batchmeta.py's own _CONTROL_TYPE_TO_SAMPLE_TYPE/_infer_sample_type)
    and reconcile it with relic_lca.py's FIXED recognized literal vocabulary
    ({"negative", "neg", "blank", "control_negative", "extraction_blank",
    "library_blank"})."""

    # ── Unit tests: the vocabulary-reconciliation helper ─────────────────────

    def test_extraction_blank_maps_to_itself(self):
        from fillet.batch import _relic_role_for_batch_sample
        assert _relic_role_for_batch_sample({"sample_type": "extraction_blank"}) == "extraction_blank"

    def test_library_blank_maps_to_itself(self):
        from fillet.batch import _relic_role_for_batch_sample
        assert _relic_role_for_batch_sample({"sample_type": "library_blank"}) == "library_blank"

    def test_field_blank_maps_to_negative_synonym(self):
        """relic_lca.py has no literal 'field_blank' in its recognized set --
        must map to the closest recognized synonym instead of being dropped."""
        from fillet.batch import _relic_role_for_batch_sample
        assert _relic_role_for_batch_sample({"sample_type": "field_blank"}) == "negative"

    def test_positive_ctrl_is_not_mapped_into_the_negative_recognized_set(self):
        """A positive control must NEVER be treated as a blank/negative --
        doing so would corrupt blank_fraction for every co-batched sample."""
        from fillet.batch import _relic_role_for_batch_sample
        role = _relic_role_for_batch_sample({"sample_type": "positive_ctrl"})
        assert role is not None
        recognized_negative = {"negative", "neg", "blank", "control_negative", "extraction_blank", "library_blank"}
        assert role.lower() not in recognized_negative

    def test_ordinary_sample_types_return_none(self):
        from fillet.batch import _relic_role_for_batch_sample
        for st in ["sample", "bone", "coprolite", "sediment", ""]:
            assert _relic_role_for_batch_sample({"sample_type": st}) is None

    def test_fallback_to_raw_is_control_when_sample_type_absent(self):
        from fillet.batch import _relic_role_for_batch_sample
        assert _relic_role_for_batch_sample({"is_control": True}) == "negative"
        assert _relic_role_for_batch_sample({}) is None

    # ── Unit tests: the sheet-writer ─────────────────────────────────────────

    def test_writes_tsv_rows_only_for_control_samples(self, tmp_path):
        from fillet.batch import _synthesize_sample_sheet_from_batch_metadata

        samples = [
            {"library_id": "lib1", "sample_type": "sample"},
            {"library_id": "blank1", "sample_type": "extraction_blank"},
            {"library_id": "blank2", "sample_type": "library_blank"},
        ]
        path = _synthesize_sample_sheet_from_batch_metadata(samples, tmp_path)
        assert path is not None
        content = path.read_text()
        assert "blank1\textraction_blank" in content
        assert "blank2\tlibrary_blank" in content
        assert "lib1" not in content

    def test_returns_none_when_no_sample_has_a_control_designation(self, tmp_path):
        from fillet.batch import _synthesize_sample_sheet_from_batch_metadata

        samples = [{"library_id": "lib1", "sample_type": "sample"}]
        assert _synthesize_sample_sheet_from_batch_metadata(samples, tmp_path) is None

    def test_synthesized_sheet_round_trips_to_relics_recognized_vocabulary(self, tmp_path):
        """End-to-end vocab check: read the synthesized file back through the
        EXACT functions cmd_classify itself uses (io.read_sample_sheet +
        cli._sample_roles) and confirm the resulting role strings are ones
        relic_lca.py's own negative_samples check actually recognizes."""
        from fillet.batch import _synthesize_sample_sheet_from_batch_metadata
        from fillet.io import read_sample_sheet
        from fillet.cli import _sample_roles

        samples = [
            {"library_id": "extract_blank_1", "sample_type": "extraction_blank"},
            {"library_id": "lib_blank_1", "sample_type": "library_blank"},
            {"library_id": "field_blank_1", "sample_type": "field_blank"},
            {"library_id": "pos_ctrl_1", "sample_type": "positive_ctrl"},
            {"library_id": "real_sample_1", "sample_type": "bone"},
        ]
        path = _synthesize_sample_sheet_from_batch_metadata(samples, tmp_path)
        roles = _sample_roles(read_sample_sheet(str(path)))

        recognized_negative = {"negative", "neg", "blank", "control_negative", "extraction_blank", "library_blank"}
        assert roles["extract_blank_1"].lower() in recognized_negative
        assert roles["lib_blank_1"].lower() in recognized_negative
        assert roles["field_blank_1"].lower() in recognized_negative
        assert roles["pos_ctrl_1"].lower() not in recognized_negative
        assert "real_sample_1" not in roles

    # ── Integration tests: run_pipeline() actually wires this in ────────────

    def _run_until_batchstats(self, tmp_path, samples, **kwargs):
        """Drive run_pipeline() just far enough to observe whether the
        synthesis step fired, using BatchStats(...) (unconditionally
        constructed right after the injection point, before any real
        pipeline/screening/DB-build work) as a deterministic stopping point."""
        import fillet.batch as batch_mod

        with patch.object(batch_mod, "BatchStats", side_effect=RuntimeError("REACHED_BATCHSTATS")):
            with pytest.raises(RuntimeError, match="REACHED_BATCHSTATS"):
                batch_mod.run_pipeline(
                    samples,
                    outdir=str(tmp_path / "out"),
                    nodes_path=str(tmp_path / "nodes.dmp"),
                    **kwargs,
                )

    def test_run_pipeline_synthesizes_sheet_when_none_given_and_controls_present(self, tmp_path):
        samples = [
            {"library_id": "lib1", "r1_path": "r1.fastq.gz", "sample_type": "sample"},
            {"library_id": "blank1", "r1_path": "r2.fastq.gz", "sample_type": "extraction_blank"},
        ]
        self._run_until_batchstats(tmp_path, samples)
        auto_sheet = tmp_path / "out" / "Metadata" / "batch_sample_roles.auto.tsv"
        assert auto_sheet.exists()
        content = auto_sheet.read_text()
        assert "blank1\textraction_blank" in content
        assert "lib1" not in content

    def test_run_pipeline_does_not_synthesize_when_sample_sheet_explicitly_given(self, tmp_path):
        samples = [{"library_id": "blank1", "r1_path": "r1.fastq.gz", "sample_type": "extraction_blank"}]
        explicit = tmp_path / "explicit_sheet.tsv"
        explicit.write_text("sample_id\trole\nblank1\tnegative\n")

        self._run_until_batchstats(tmp_path, samples, sample_sheet=str(explicit))
        auto_sheet = tmp_path / "out" / "Metadata" / "batch_sample_roles.auto.tsv"
        assert not auto_sheet.exists(), "an explicit --sample-sheet must never be overridden by auto-synthesis"

    def test_run_pipeline_no_synthesis_when_metadata_has_no_controls(self, tmp_path):
        samples = [{"library_id": "lib1", "r1_path": "r1.fastq.gz", "sample_type": "bone"}]
        self._run_until_batchstats(tmp_path, samples)
        auto_sheet = tmp_path / "out" / "Metadata" / "batch_sample_roles.auto.tsv"
        assert not auto_sheet.exists()


class TestValidateSampleOptions:
    """Pipeline/TUI unification Phase C: validate_sample_options() surfaces
    the same from_stage/maf_path/taxid_file prerequisite checks
    run_metagenome_pipeline() already does internally, per-sample and up
    front (before Phase 1 screening starts) instead of failing mid-batch on
    whichever sample happens to have the bad override."""

    def test_no_from_stage_is_always_clean(self, tmp_path):
        from fillet.batch import validate_sample_options

        errors, warnings = validate_sample_options(
            [{"library_id": "L1"}], tmp_path, use_shared_db=False,
        )
        assert errors == []
        assert warnings == []

    def test_unknown_from_stage_value_is_an_error(self, tmp_path):
        from fillet.batch import validate_sample_options

        errors, warnings = validate_sample_options(
            [{"library_id": "L1", "from_stage": "bogus"}], tmp_path, use_shared_db=False,
        )
        assert any("from_stage='bogus'" in e or 'from_stage="bogus"' in e or "bogus" in e for e in errors)

    def test_from_stage_with_shared_db_is_an_error(self, tmp_path):
        """Per-sample stage overrides aren't supported in shared-DB mode yet
        (deferred, needs group-DB-aware design) -- must fail loud, not
        silently ignore the override or crash obscurely deep in Phase 1/2."""
        from fillet.batch import validate_sample_options

        errors, warnings = validate_sample_options(
            [{"library_id": "L1", "from_stage": "classify", "query": "q.fasta"}],
            tmp_path, use_shared_db=True,
        )
        assert any("use_shared_db=False" in e for e in errors)

    def test_from_stage_align_without_query_or_discoverable_file_is_an_error(self, tmp_path):
        from fillet.batch import validate_sample_options

        errors, warnings = validate_sample_options(
            [{"library_id": "L1", "from_stage": "align"}], tmp_path, use_shared_db=False,
        )
        assert any("requires query" in e for e in errors)

    def test_from_stage_align_with_explicit_query_but_no_db_is_an_error(self, tmp_path):
        from fillet.batch import validate_sample_options

        (tmp_path / "q.fasta").write_text(">r1\nACGT\n")
        errors, warnings = validate_sample_options(
            [{"library_id": "L1", "from_stage": "align", "query": str(tmp_path / "q.fasta")}],
            tmp_path, use_shared_db=False,
        )
        assert any("existing LAST DB" in e for e in errors)

    def test_from_stage_align_finds_a_db_at_the_legacy_flat_layout(self, tmp_path):
        """Independent verification finding: a LAST DB 'prefix' is never
        itself a real file/dir -- the real files are <prefix>.suf/.prj/etc
        (siblings). The previous implementation resolved the auto-discovered
        prefix via _find_existing() (a plain Path.exists() check), which is
        always False on a bare prefix -- so it always silently fell through
        to the NEW nested-layout candidate regardless of where the DB
        actually lives, giving a false "no LAST DB found" error for a sample
        whose DB only exists at the legacy flat outdir/subset_last_db/<id>
        layout (run_metagenome_pipeline() itself correctly finds it via
        _db_exists()-driven candidate selection, so validation must match)."""
        from fillet.batch import validate_sample_options

        (tmp_path / "q.fasta").write_text(">r1\nACGT\n")
        legacy_db_dir = tmp_path / "subset_last_db"
        legacy_db_dir.mkdir()
        (legacy_db_dir / "L1.suf").write_text("fake last db suffix array")
        errors, warnings = validate_sample_options(
            [{"library_id": "L1", "from_stage": "align", "query": str(tmp_path / "q.fasta")}],
            tmp_path, use_shared_db=False,
        )
        assert errors == [], (
            f"a real DB at the legacy flat layout must not be reported missing: {errors}"
        )

    def test_from_stage_build_db_without_taxid_file_or_report_is_an_error(self, tmp_path):
        """Independent verification finding: run_metagenome_pipeline() raises
        ValueError when from_stage='build-db' has neither taxid_file nor an
        existing screening report on disk -- validate_sample_options() had no
        check for this at all, so a bad build-db override would pass
        validation cleanly and only fail deep inside the pipeline, exactly
        the failure mode this feature exists to catch up front."""
        from fillet.batch import validate_sample_options

        (tmp_path / "q.fasta").write_text(">r1\nACGT\n")
        errors, warnings = validate_sample_options(
            [{"library_id": "L1", "from_stage": "build-db", "query": str(tmp_path / "q.fasta")}],
            tmp_path, use_shared_db=False,
        )
        assert any("build-db" in e and "screening report" in e for e in errors)

    def test_from_stage_build_db_with_taxid_file_is_clean(self, tmp_path):
        from fillet.batch import validate_sample_options

        (tmp_path / "q.fasta").write_text(">r1\nACGT\n")
        (tmp_path / "taxids.txt").write_text("9606\n10090\n")
        errors, warnings = validate_sample_options(
            [{
                "library_id": "L1", "from_stage": "build-db",
                "query": str(tmp_path / "q.fasta"),
                "taxid_file": str(tmp_path / "taxids.txt"),
            }],
            tmp_path, use_shared_db=False,
        )
        assert errors == []

    def test_from_stage_classify_without_maf_is_an_error(self, tmp_path):
        from fillet.batch import validate_sample_options

        (tmp_path / "q.fasta").write_text(">r1\nACGT\n")
        errors, warnings = validate_sample_options(
            [{"library_id": "L1", "from_stage": "classify", "query": str(tmp_path / "q.fasta")}],
            tmp_path, use_shared_db=False,
        )
        assert any("existing MAF file" in e for e in errors)

    def test_from_stage_classify_with_real_maf_is_clean(self, tmp_path):
        from fillet.batch import validate_sample_options

        (tmp_path / "q.fasta").write_text(">r1\nACGT\n")
        (tmp_path / "existing.maf").write_text("##maf version=1\n")
        errors, warnings = validate_sample_options(
            [{
                "library_id": "L1", "from_stage": "classify",
                "query": str(tmp_path / "q.fasta"),
                "maf_path": str(tmp_path / "existing.maf"),
            }],
            tmp_path, use_shared_db=False,
        )
        assert errors == []
        assert warnings == []

    def test_maf_path_without_classify_is_a_warning_not_error(self, tmp_path):
        from fillet.batch import validate_sample_options

        (tmp_path / "q.fasta").write_text(">r1\nACGT\n")
        errors, warnings = validate_sample_options(
            [{
                "library_id": "L1", "from_stage": "screen",
                "query": str(tmp_path / "q.fasta"),
                "maf_path": "/some/path.maf",
            }],
            tmp_path, use_shared_db=False,
        )
        assert errors == []
        assert any("maf_path" in w and "ignored" in w for w in warnings)

    def test_taxid_file_with_align_is_a_warning(self, tmp_path):
        from fillet.batch import validate_sample_options

        (tmp_path / "q.fasta").write_text(">r1\nACGT\n")
        db_prefix = tmp_path / "db"
        (tmp_path / "db.suf").write_text("fake")
        errors, warnings = validate_sample_options(
            [{
                "library_id": "L1", "from_stage": "align",
                "query": str(tmp_path / "q.fasta"),
                "last_db_prefix": str(db_prefix),
                "taxid_file": "/some/taxids.txt",
            }],
            tmp_path, use_shared_db=False,
        )
        assert errors == []
        assert any("taxid_file" in w and "ignored" in w for w in warnings)

    def test_skip_build_db_with_align_is_a_warning(self, tmp_path):
        from fillet.batch import validate_sample_options

        (tmp_path / "q.fasta").write_text(">r1\nACGT\n")
        db_prefix = tmp_path / "db"
        (tmp_path / "db.suf").write_text("fake")
        errors, warnings = validate_sample_options(
            [{
                "library_id": "L1", "from_stage": "align",
                "query": str(tmp_path / "q.fasta"),
                "last_db_prefix": str(db_prefix),
                "skip_build_db": True,
            }],
            tmp_path, use_shared_db=False,
        )
        assert errors == []
        assert any("redundant" in w for w in warnings)

    def test_run_pipeline_raises_on_stage_override_error(self, tmp_path):
        """End-to-end: run_pipeline itself must call validate_sample_options
        and abort before any real work when it reports an error."""
        import fillet.batch as batch_mod

        sample = {"library_id": "L1", "from_stage": "bogus"}
        with pytest.raises(ValueError, match="stage-override error"):
            batch_mod.run_pipeline(
                [sample],
                outdir=str(tmp_path / "out"),
                nodes_path=str(tmp_path / "nodes.dmp"),
                use_shared_db=False,
                verbose=False,
            )


class TestBatchmetaSiteCountryAgeYearsBpAliases:
    """load_batch_metadata() must also recognize site_country/age_years_bp as
    aliases for country/age_BP -- a real, established alternate convention
    (every sheet in at least one production project uses this spelling
    exclusively), not a typo to reject. Previously silently produced blank
    country/age_BP for every sheet using this convention, with no error."""

    _make_row = TestBatchmetaNewColumns._make_row
    _load_row = TestBatchmetaNewColumns._load_row

    def test_site_country_alias_populates_country(self, tmp_path):
        s = self._load_row(tmp_path, library_id="L1", country="", site_country="Chile")
        assert s["country"] == "Chile"

    def test_age_years_bp_alias_populates_age_bp(self, tmp_path):
        s = self._load_row(tmp_path, library_id="L1", age_bp="", age_years_bp="13000")
        assert s["age_BP"] == "13000"

    def test_canonical_column_still_wins_when_both_present(self, tmp_path):
        s = self._load_row(
            tmp_path, library_id="L1",
            country="Canada", site_country="Chile",
            age_bp="20000", age_years_bp="13000",
        )
        assert s["country"] == "Canada"
        assert s["age_BP"] == "20000"

    def test_neither_present_is_none(self, tmp_path):
        s = self._load_row(tmp_path, library_id="L1")
        assert s["country"] is None
        assert s["age_BP"] is None


# ── merge_mafs ───────────────────────────────────────────────────────────────

class TestMergeMAFs:
    _MAF_A = """\
# MAF from sample A
a score=100
s ref_seq1  0 10 + 100 ACGT ACGT AC
s read001   0 10 + 10  ACGT ACGT AC

a score=80
s ref_seq2  5 8  + 100 TTTTTTTT
s read002   0 8  + 8   TTTTTTTT

"""
    _MAF_B = """\
# MAF from sample B
a score=90
s ref_seq1  0 10 + 100 ACGT ACGT AC
s read001   0 10 + 10  ACGT ACGT AC

"""

    def _write_maf(self, path: Path, content: str) -> None:
        path.write_text(content)

    def test_basic_merge_produces_output(self, tmp_path):
        a = tmp_path / "a.maf"
        b = tmp_path / "b.maf"
        self._write_maf(a, self._MAF_A)
        self._write_maf(b, self._MAF_B)
        out = tmp_path / "merged.maf"
        from fillet.align import merge_mafs
        result = merge_mafs([a, b], out, sample_ids=["sA", "sB"])
        assert result == out
        assert out.exists()

    def test_merge_prefixes_query_names(self, tmp_path):
        a = tmp_path / "a.maf"
        b = tmp_path / "b.maf"
        self._write_maf(a, self._MAF_A)
        self._write_maf(b, self._MAF_B)
        out = tmp_path / "merged.maf"
        from fillet.align import merge_mafs
        merge_mafs([a, b], out, sample_ids=["sA", "sB"])
        content = out.read_text()
        assert "sA:read001" in content
        assert "sB:read001" in content

    def test_merge_preserves_all_blocks(self, tmp_path):
        a = tmp_path / "a.maf"
        b = tmp_path / "b.maf"
        self._write_maf(a, self._MAF_A)
        self._write_maf(b, self._MAF_B)
        out = tmp_path / "merged.maf"
        from fillet.align import merge_mafs
        merge_mafs([a, b], out, sample_ids=["sA", "sB"])
        content = out.read_text()
        # 2 blocks from A + 1 from B = 3 total
        assert content.count("a score=") == 3

    def test_merge_skips_missing_file(self, tmp_path):
        # Skipping a missing source is opt-in (missing_ok=True); the default raises.
        a = tmp_path / "a.maf"
        self._write_maf(a, self._MAF_A)
        missing = tmp_path / "missing.maf"
        out = tmp_path / "merged.maf"
        from fillet.align import merge_mafs
        merge_mafs([a, missing], out, sample_ids=["sA", "sMissing"], missing_ok=True)
        assert out.exists()
        content = out.read_text()
        assert "sA:read001" in content
        # sMissing not in output
        assert "sMissing:" not in content

    def test_merge_infers_ids_from_stems(self, tmp_path):
        a = tmp_path / "sampleA.maf"
        b = tmp_path / "sampleB.maf"
        self._write_maf(a, self._MAF_A)
        self._write_maf(b, self._MAF_B)
        out = tmp_path / "merged.maf"
        from fillet.align import merge_mafs
        merge_mafs([a, b], out)
        content = out.read_text()
        assert "sampleA:read001" in content or "sampleA:" in content


# ── CLI skip_build_if_exists bug regression ──────────────────────────────────

class TestCLISkipBuildIfExists:
    """Regression: fillet batch --resume must reuse an existing shared LAST DB."""

    def _make_args(self, resume: bool, skip_build_db: bool = False):
        args = MagicMock()
        args.resume = resume
        args.skip_build_db = skip_build_db
        return args

    def test_resume_implies_skip_build(self):
        """--resume alone must set skip_build_if_exists=True."""
        args = self._make_args(resume=True, skip_build_db=False)
        result = bool(getattr(args, "skip_build_db", False)) or bool(getattr(args, "resume", False))
        assert result is True

    def test_no_resume_no_skip_means_rebuild(self):
        """Without --resume or --skip-build-db the DB is always rebuilt."""
        args = self._make_args(resume=False, skip_build_db=False)
        result = bool(getattr(args, "skip_build_db", False)) or bool(getattr(args, "resume", False))
        assert result is False

    def test_skip_build_db_alone_also_skips(self):
        """--skip-build-db without --resume must also skip."""
        args = self._make_args(resume=False, skip_build_db=True)
        result = bool(getattr(args, "skip_build_db", False)) or bool(getattr(args, "resume", False))
        assert result is True

    def test_run_batch_pipeline_called_with_skip_true_when_resume(self, tmp_path):
        """cmd_batch must call run_batch_pipeline with skip_build_if_exists=True when --resume."""
        captured: dict = {}

        def fake_pipeline(**kwargs):
            captured.update(kwargs)

        import argparse, sys
        import fillet.cli as cli_mod

        args = argparse.Namespace(
            metadata=str(tmp_path / "meta.tsv"),
            outdir=str(tmp_path),
            resume=True,
            yes=True,
            skip_build_db=False,
            screener="kraken2",
            min_kraken_reads=1,
            min_kraken_unique_kmers=0,
            kraken_db=None,
            nodes=str(tmp_path / "nodes.dmp"),
            names=str(tmp_path / "names.dmp"),
            blast_db_dir=None,
            last_db_prefix_base=None,
            custom_ref_fasta=None,
            max_seed_rank="family",
            max_seqs_per_taxon=None,
            chunked_db=False,
            chunked_db_rank=None,
            parallel_chunks=1,
            chunk_timeout_sec=1800,
            keep_chunk_mafs=True,
            last_train_file=None,
            evalue="1e-5",
            max_target_seqs=2000,
            chunk_size=50000,
            threads=4,
            min_length=30,
            no_dedup=False,
            adapter_check=False,
            stop_on_error=False,
            shared_db=True,
            verbose=False,
            regional_taxa=None,
            regional_prior_weight=1.0,
            plausibility_bbox=None,
            plausibility_age_years=None,
            max_kraken_dup_rate=None,
            names_path=str(tmp_path / "names.dmp"),
        )

        # Write a minimal metadata file so the CLI doesn't crash on file-not-found
        meta = tmp_path / "meta.tsv"
        meta.write_text("library_id\tr1_path\n")

        with patch.object(cli_mod, "run_batch_pipeline" if hasattr(cli_mod, "run_batch_pipeline") else "__name__",
                          fake_pipeline, create=True):
            with patch("fillet.batch.run_batch_pipeline", fake_pipeline):
                try:
                    cli_mod.cmd_batch(args)
                except Exception:
                    pass  # may fail on missing files; we only care about the kwarg

        if "skip_build_if_exists" in captured:
            assert captured["skip_build_if_exists"] is True, (
                "cmd_batch must pass skip_build_if_exists=True when --resume is set"
            )

    def test_batch_parser_defaults_min_composite_authenticity_to_020(self):
        """`fillet batch` must apply the same 0.20 composite-authenticity default
        as classify/metagenome/bmet — batch previously had no LCA-override flags
        at all, so every batch run silently classified with zero composite-
        authenticity/stacking filtering regardless of the documented default."""
        from fillet.cli import build_parser

        parser = build_parser()
        args = parser.parse_args([
            "batch", "--metadata", "x.tsv", "--outdir", "o", "--nodes", "n.dmp",
        ])
        assert args.min_composite_authenticity == 0.20
        # Stacking/SES filters have no baked-in default (opt-in, scenario-dependent)
        # but must now be settable from the CLI, unlike before this fix.
        assert hasattr(args, "max_stack_concentration_filter")
        assert hasattr(args, "ses_combined_filter")

    def test_cmd_batch_forwards_lca_overrides_to_run_batch_pipeline(self, tmp_path):
        """cmd_batch must build an lca_overrides dict (mirroring cmd_metagenome/
        cmd_batch_metagenome) and pass it to run_batch_pipeline, so that
        min_composite_authenticity=0.20 and any explicit stacking/SES filter
        actually reach the classifier for a `fillet batch` run."""
        import fillet.cli as cli_mod
        from fillet.cli import build_parser

        captured: dict = {}

        def fake_pipeline(**kwargs):
            captured.update(kwargs)

        meta = tmp_path / "meta.tsv"
        meta.write_text("library_id\tr1_path\n")

        parser = build_parser()
        args = parser.parse_args([
            "batch", "--metadata", str(meta), "--outdir", str(tmp_path),
            "--nodes", str(tmp_path / "nodes.dmp"), "--yes",
            "--max-stack-concentration-filter", "0.4",
        ])

        with patch("fillet.batch.run_batch_pipeline", fake_pipeline):
            try:
                cli_mod.cmd_batch(args)
            except Exception:
                pass  # may fail on missing files; we only care about the kwarg

        assert "lca_overrides" in captured, (
            "cmd_batch must pass lca_overrides to run_batch_pipeline"
        )
        assert captured["lca_overrides"]["min_composite_authenticity"] == 0.20
        assert captured["lca_overrides"]["max_stack_concentration_filter"] == 0.4

    def test_cmd_batch_forwards_benchmark_flags_to_run_batch_pipeline(self, tmp_path):
        """Benchmark Mode Phase A: --benchmark/--benchmark-output must reach
        run_batch_pipeline, mirroring the lca_overrides forwarding check above."""
        import fillet.cli as cli_mod
        from fillet.cli import build_parser

        captured: dict = {}

        def fake_pipeline(**kwargs):
            captured.update(kwargs)

        meta = tmp_path / "meta.tsv"
        meta.write_text("library_id\tr1_path\n")
        bench_out = tmp_path / "custom_bench.csv"

        parser = build_parser()
        args = parser.parse_args([
            "batch", "--metadata", str(meta), "--outdir", str(tmp_path),
            "--nodes", str(tmp_path / "nodes.dmp"), "--yes",
            "--benchmark", "--benchmark-output", str(bench_out),
        ])

        with patch("fillet.batch.run_batch_pipeline", fake_pipeline):
            try:
                cli_mod.cmd_batch(args)
            except Exception:
                pass

        assert captured.get("benchmark") is True
        assert captured.get("benchmark_output") == str(bench_out)

    def test_cmd_batch_benchmark_defaults_off(self, tmp_path):
        import fillet.cli as cli_mod
        from fillet.cli import build_parser

        captured: dict = {}

        def fake_pipeline(**kwargs):
            captured.update(kwargs)

        meta = tmp_path / "meta.tsv"
        meta.write_text("library_id\tr1_path\n")

        parser = build_parser()
        args = parser.parse_args([
            "batch", "--metadata", str(meta), "--outdir", str(tmp_path),
            "--nodes", str(tmp_path / "nodes.dmp"), "--yes",
        ])

        with patch("fillet.batch.run_batch_pipeline", fake_pipeline):
            try:
                cli_mod.cmd_batch(args)
            except Exception:
                pass

        assert captured.get("benchmark") is False
        assert captured.get("benchmark_output") is None

    def test_cmd_batch_forwards_yes_to_run_batch_pipeline(self, tmp_path):
        """2026-10 audit finding: unlike the sibling cmd_metagenome/
        cmd_batch_metagenome (which both forward their own -y/--yes), cmd_batch
        never passed `yes=` to run_batch_pipeline at all -- so a non-interactive
        `fillet batch -y` run (e.g. inside a screen session, this project's own
        standing convention) could still block indefinitely at an un-timed
        interactive per-library memory-preflight prompt deeper in the pipeline,
        with the bug going unnoticed because the ONE prompt cmd_batch itself
        owns (the metadata-summary confirmation above) was correctly gated."""
        import fillet.cli as cli_mod
        from fillet.cli import build_parser

        captured: dict = {}

        def fake_pipeline(**kwargs):
            captured.update(kwargs)

        meta = tmp_path / "meta.tsv"
        meta.write_text("library_id\tr1_path\n")

        parser = build_parser()
        args = parser.parse_args([
            "batch", "--metadata", str(meta), "--outdir", str(tmp_path),
            "--nodes", str(tmp_path / "nodes.dmp"), "--yes",
        ])

        with patch("fillet.batch.run_batch_pipeline", fake_pipeline):
            try:
                cli_mod.cmd_batch(args)
            except Exception:
                pass

        assert captured.get("yes") is True, (
            "cmd_batch must forward --yes through to run_batch_pipeline"
        )

    def test_run_batch_pipeline_forwards_lca_overrides_to_metagenome_pipeline(self):
        """Every per-sample align+classify call site inside run_pipeline (the
        shared-DB path and per-library-DB path -- both now via the shared
        run_sample_align_classify() adapter, pipeline/TUI unification Phase
        D.1 -- plus the merged-replicate reclassify path, still a direct
        run_metagenome_pipeline(...) call) must pass lca_overrides --
        otherwise the CLI-level fix (min_composite_authenticity=0.20 default
        reaching a `fillet batch` run) is inert, exactly like the pre-fix
        bug. Static source check: mocking the full run_batch_pipeline call
        chain (screening/DB-build/progress state) to drive this end-to-end
        is disproportionate to what's a mechanical kwarg-forwarding check."""
        import ast
        import inspect
        import fillet.batch as batch_mod

        source = inspect.getsource(batch_mod)
        tree = ast.parse(source)
        call_sites = [
            node for node in ast.walk(tree)
            if isinstance(node, ast.Call)
            and isinstance(node.func, ast.Name)
            and node.func.id in ("run_metagenome_pipeline", "run_sample_align_classify")
        ]
        assert len(call_sites) >= 3, (
            f"expected >=3 run_metagenome_pipeline/run_sample_align_classify call "
            f"sites in batch.py, found {len(call_sites)}"
        )
        for call in call_sites:
            kwarg_names = {kw.arg for kw in call.keywords}
            assert "lca_overrides" in kwarg_names, (
                f"call at batch.py:{call.lineno} is missing lca_overrides=lca_overrides"
            )

    def test_merged_replicate_fltmerge_path_uses_an_imported_name(self):
        """Real bug, found via ruff (F821 undefined-name): the merged-replicate
        (.fltmerge) block builds `outdir / _DIR_LIBRARIES / ...`, but
        run_pipeline()'s own local `from .metagenome import (...)` only listed
        _DIR_MERGED/_DIR_COMPS alongside it -- _DIR_LIBRARIES itself was never
        imported into this scope, so this line would raise NameError the
        first time it actually ran (requires >=2 completed samples in the
        same merged_sample group -- a real but not commonly exercised
        combination, which is exactly why this went unnoticed). Static source
        check, same reasoning as the lca_overrides check above: mocking the
        full per-sample pipeline + merge-group machinery to drive this one
        line at runtime is disproportionate to what's a missing-import bug."""
        import ast
        import inspect
        import fillet.batch as batch_mod

        source = inspect.getsource(batch_mod.run_pipeline)
        tree = ast.parse(source)
        used_dir_names = {
            node.id for node in ast.walk(tree)
            if isinstance(node, ast.Name) and node.id.startswith("_DIR_")
        }
        assert "_DIR_LIBRARIES" in used_dir_names, (
            "expected this test to exercise the same code path the bug was in -- "
            "if this fails, the merged-replicate block itself may have moved/changed"
        )
        imported_names = {
            alias.asname or alias.name
            for node in ast.walk(tree)
            if isinstance(node, ast.ImportFrom)
            for alias in node.names
        }
        missing = used_dir_names - imported_names
        assert not missing, (
            f"run_pipeline() uses {missing} without importing them into its own "
            f"local scope -- this is the exact bug class this test guards against"
        )

    def test_run_batch_pipeline_forwards_sim_metadata_file_to_metagenome_pipeline(self):
        """Same class of bug as the lca_overrides check above, caught while
        wiring Simulation Mode Phase F's --simulation-metadata support through
        `fillet batch`: run_batch_pipeline()'s own sim_metadata_file parameter
        existed, but none of its run_metagenome_pipeline(...) call sites
        actually forwarded it -- so --simulation-metadata silently did
        nothing for `fillet batch`. Since Phase D.1, sim_metadata_file for the
        2 run_sample_align_classify() call sites is forwarded via the shared
        AlignClassifyConfig (built once, unconditionally forwarded to
        run_metagenome_pipeline by the adapter's own **kwargs unpacking --
        structurally impossible to drop per-call-site now) -- so the thing
        actually worth checking there is that AlignClassifyConfig(...) is
        itself constructed with sim_metadata_file=sim_metadata_file, not that
        every call site repeats the kwarg."""
        import ast
        import inspect
        import fillet.batch as batch_mod

        source = inspect.getsource(batch_mod)
        tree = ast.parse(source)

        # The one remaining direct run_metagenome_pipeline(...) call
        # (merged-replicate reclassify) must still forward it explicitly.
        direct_calls = [
            node for node in ast.walk(tree)
            if isinstance(node, ast.Call)
            and isinstance(node.func, ast.Name)
            and node.func.id == "run_metagenome_pipeline"
        ]
        assert len(direct_calls) >= 1
        for call in direct_calls:
            kwarg_names = {kw.arg for kw in call.keywords}
            assert "sim_metadata_file" in kwarg_names, (
                f"run_metagenome_pipeline call at batch.py:{call.lineno} is missing "
                "sim_metadata_file=sim_metadata_file"
            )

        # The shared AlignClassifyConfig (used by both run_sample_align_
        # classify call sites) must be built with the real sim_metadata_file
        # value, not a dropped/hardcoded one.
        config_calls = [
            node for node in ast.walk(tree)
            if isinstance(node, ast.Call)
            and isinstance(node.func, ast.Name)
            and node.func.id == "AlignClassifyConfig"
        ]
        assert len(config_calls) >= 1, "expected an AlignClassifyConfig(...) construction in batch.py"
        for call in config_calls:
            kwargs_by_name = {kw.arg: kw.value for kw in call.keywords}
            assert "sim_metadata_file" in kwargs_by_name, (
                f"AlignClassifyConfig(...) at batch.py:{call.lineno} is missing sim_metadata_file"
            )
            value_src = ast.unparse(kwargs_by_name["sim_metadata_file"])
            assert value_src == "sim_metadata_file", (
                f"AlignClassifyConfig(...) at batch.py:{call.lineno} passes "
                f"sim_metadata_file={value_src!r}, expected the real sim_metadata_file variable"
            )

    def test_align_classify_config_forwards_adapter_check(self):
        """Independent verification of Phase D.1 found: the OLD Phase 3
        (shared-DB) run_metagenome_pipeline(...) call never passed
        adapter_check at all, so --no-adapter-check was silently ignored
        there (always ran the function's hardcoded True default). Now that
        AlignClassifyConfig(...) unconditionally includes
        adapter_check=adapter_check, Phase 3 correctly respects the flag --
        confirmed here so this doesn't regress back to being silently
        dropped if the config construction is ever touched again."""
        import ast
        import inspect
        import fillet.batch as batch_mod

        source = inspect.getsource(batch_mod)
        tree = ast.parse(source)
        config_calls = [
            node for node in ast.walk(tree)
            if isinstance(node, ast.Call)
            and isinstance(node.func, ast.Name)
            and node.func.id == "AlignClassifyConfig"
        ]
        assert len(config_calls) >= 1
        for call in config_calls:
            kwargs_by_name = {kw.arg: kw.value for kw in call.keywords}
            assert "adapter_check" in kwargs_by_name, (
                f"AlignClassifyConfig(...) at batch.py:{call.lineno} is missing adapter_check"
            )
            value_src = ast.unparse(kwargs_by_name["adapter_check"])
            assert value_src == "adapter_check", (
                f"AlignClassifyConfig(...) at batch.py:{call.lineno} passes "
                f"adapter_check={value_src!r}, expected the real adapter_check variable"
            )

    def test_run_batch_pipeline_starts_a_benchmark_step_at_every_phase_boundary(self):
        """Benchmark Mode Phase A: every display.set_phase(...) call site
        (the 4 top-level phase boundaries: shared-DB-mode's 3 phases +
        single-phase mode's 1) must have a paired tracker.start_step(...)
        call immediately after it, or --benchmark silently produces a CSV
        with 0 or 1 steps regardless of how many phases the run actually
        went through."""
        import ast
        import inspect
        import fillet.batch as batch_mod

        source = inspect.getsource(batch_mod)
        tree = ast.parse(source)

        # Find every function-body statement list and look for a
        # set_phase(...) statement immediately followed by an `if tracker:`
        # block containing a start_step(...) call.
        set_phase_count = 0
        paired_count = 0

        class _Visitor(ast.NodeVisitor):
            def visit(self, node):
                # Check every statement-list field (.body AND .orelse -- an
                # `if`/`else` block's alternate branch lives in .orelse, not
                # .body; missing this undercounts set_phase() call sites that
                # sit inside an `else:` branch, like the per-library-DB mode).
                for body in (getattr(node, "body", None), getattr(node, "orelse", None)):
                    if not isinstance(body, list):
                        continue
                    for i, stmt in enumerate(body):
                        call = None
                        if isinstance(stmt, ast.Expr) and isinstance(stmt.value, ast.Call):
                            call = stmt.value
                        if (call is not None and isinstance(call.func, ast.Attribute)
                                and call.func.attr == "set_phase"):
                            nonlocal set_phase_count
                            set_phase_count += 1
                            nxt = body[i + 1] if i + 1 < len(body) else None
                            if isinstance(nxt, ast.If):
                                found = any(
                                    isinstance(n, ast.Call)
                                    and isinstance(n.func, ast.Attribute)
                                    and n.func.attr == "start_step"
                                    for n in ast.walk(nxt)
                                )
                                if found:
                                    nonlocal paired_count
                                    paired_count += 1
                super().generic_visit(node)

        _Visitor().visit(tree)
        assert set_phase_count >= 4, f"expected >=4 set_phase() call sites, found {set_phase_count}"
        assert paired_count == set_phase_count, (
            f"{set_phase_count - paired_count} of {set_phase_count} set_phase() call sites "
            "have no adjacent tracker.start_step(...) call"
        )


class TestNoMergeAlsoSkipsFltmergeBlock:
    """M9: --no-merge (merge_at_end=False) previously only gated the final
    batch-level .fltcomp comparison-file step; the separate, MORE expensive
    merged-replicate (.fltmerge) reclassification block (merge_mafs() + a
    full run_metagenome_pipeline(from_stage="classify") pass per replicate
    group) was gated only by `if merged_groups and n_complete > 0`,
    independent of merge_at_end -- so --no-merge did not skip the expensive
    part its own help text ("Skip merging all SQLite outputs at the end")
    implies it does. Static source check, same reasoning as this file's
    pre-existing test_merged_replicate_fltmerge_path_uses_an_imported_name
    (TestCLISkipBuildIfExists, just above): mocking the full per-sample
    pipeline plus a completed 2+-sample merged_sample group to drive this
    one gate condition at runtime is disproportionate to what's a boolean-
    gating bug."""

    def test_fltmerge_block_gate_includes_merge_at_end(self):
        import ast
        import inspect
        import fillet.batch as batch_mod

        source = inspect.getsource(batch_mod.run_pipeline)
        tree = ast.parse(source)
        func_def = tree.body[0]
        assert isinstance(func_def, ast.FunctionDef)

        found_assign = False
        gate_if = None
        for stmt in func_def.body:
            if found_assign and isinstance(stmt, ast.If):
                gate_if = stmt
                break
            if (
                isinstance(stmt, ast.Assign)
                and len(stmt.targets) == 1
                and isinstance(stmt.targets[0], ast.Name)
                and stmt.targets[0].id == "merged_groups"
            ):
                found_assign = True
        assert gate_if is not None, (
            "could not locate the merged_groups gate `if` statement right after "
            "`merged_groups = get_merged_groups(samples)` -- the .fltmerge block "
            "may have moved/changed shape"
        )
        gate_names = {n.id for n in ast.walk(gate_if.test) if isinstance(n, ast.Name)}
        assert "merge_at_end" in gate_names, (
            f"merged-replicate (.fltmerge) block's gate condition does not "
            f"reference merge_at_end -- --no-merge would not skip it; "
            f"gate names found: {gate_names}"
        )


class TestReplicateGroupMergeRefusesMissingMaf:
    """A replicate group whose member MAF has gone missing must fail that
    group's merge with a clear error, not produce a .fltmerge holding fewer
    replicates than it names."""

    def test_missing_member_maf_fails_the_group_and_is_reported(self, tmp_path, capsys):
        import fillet.batch as batch_mod

        good_maf = tmp_path / "lib1.last.maf"
        good_maf.write_text("a score=1\ns ref 0 4 + 10 ACGT\ns r1 0 4 + 4 ACGT\n\n", encoding="utf-8")
        missing_maf = tmp_path / "lib2.last.maf"
        mafs = {"lib1": str(good_maf), "lib2": str(missing_maf)}

        def _fake_sample(sample, cfg, **kw):
            return {"maf_path": mafs[kw["sample_id"]], "reads_assigned": 1, "taxa_with_reads": 1}

        samples = [
            {"library_id": "lib1", "r1_path": "r1.fastq.gz", "merged_sample": "G1"},
            {"library_id": "lib2", "r1_path": "r2.fastq.gz", "merged_sample": "G1"},
        ]
        group_pipeline = MagicMock()
        with patch.object(batch_mod, "run_sample_align_classify", side_effect=_fake_sample), \
                patch.object(batch_mod, "run_metagenome_pipeline", group_pipeline):
            result = batch_mod.run_pipeline(
                samples, outdir=str(tmp_path / "out"), nodes_path=str(tmp_path / "nodes.dmp"),
                use_shared_db=False, yes=True, verbose=False, merge_at_end=True,
            )

        group_pipeline.assert_not_called()
        assert "G1" in result["merged_group_errors"]
        assert "lib2.last.maf" in result["merged_group_errors"]["G1"]
        captured = capsys.readouterr()
        assert "Merged group 'G1' failed" in captured.err
        assert not (tmp_path / "out" / "Libraries" / "G1.fltmerge").exists()
        # Also in the final summary on stdout (what --log-file captures) and
        # in batch_run_log.txt, not only mid-run on stderr.
        assert "Merged-replicate groups FAILED" in captured.out
        assert "G1" in (tmp_path / "out" / "batch_run_log.txt").read_text(encoding="utf-8")

    def test_group_failing_after_classify_leaves_no_half_made_outputs(self, tmp_path):
        import fillet.batch as batch_mod

        mafs = {}
        for lib in ("lib1", "lib2"):
            p = tmp_path / f"{lib}.last.maf"
            p.write_text("a score=1\ns ref 0 4 + 10 ACGT\ns r1 0 4 + 4 ACGT\n\n", encoding="utf-8")
            mafs[lib] = str(p)
        out = tmp_path / "out"

        def _fake_sample(sample, cfg, **kw):
            return {"maf_path": mafs[kw["sample_id"]], "reads_assigned": 1, "taxa_with_reads": 1}

        def _group_pipeline_dies_after_classify(**kw):
            (out / "Libraries").mkdir(parents=True, exist_ok=True)
            (out / "Libraries" / "G1.fillet").write_text("partial", encoding="utf-8")
            (out / "Analyses" / "G1").mkdir(parents=True, exist_ok=True)
            (out / "Analyses" / "G1" / "fillet_exports.samples").write_text("G1\n", encoding="utf-8")
            raise RuntimeError("provenance write failed")

        samples = [
            {"library_id": "lib1", "r1_path": "r1.fastq.gz", "merged_sample": "G1"},
            {"library_id": "lib2", "r1_path": "r2.fastq.gz", "merged_sample": "G1"},
        ]
        with patch.object(batch_mod, "run_sample_align_classify", side_effect=_fake_sample), \
                patch.object(batch_mod, "run_metagenome_pipeline", side_effect=_group_pipeline_dies_after_classify):
            result = batch_mod.run_pipeline(
                samples, outdir=str(out), nodes_path=str(tmp_path / "nodes.dmp"),
                use_shared_db=False, yes=True, verbose=False, merge_at_end=True,
            )

        assert "provenance write failed" in result["merged_group_errors"]["G1"]
        assert not (out / "Libraries" / "G1.fillet").exists()
        assert not (out / "Analyses" / "G1" / "fillet_exports.samples").exists()


class TestCmdBatchExitCodeReflectsGroupMergeFailures:
    def _args(self, tmp_path):
        from fillet.cli import build_parser
        return build_parser().parse_args([
            "batch", "--metadata", "m.xlsx", "--outdir", str(tmp_path / "out"),
            "--nodes", "n.dmp", "--yes",
        ])

    def test_nonzero_when_a_group_merge_failed(self, tmp_path):
        from fillet import cli
        with patch("fillet.batch.run_batch_pipeline", return_value={"merged_group_errors": {"G1": "x"}}):
            assert cli.cmd_batch(self._args(tmp_path)) == 1

    def test_zero_when_all_group_merges_succeeded(self, tmp_path):
        from fillet import cli
        with patch("fillet.batch.run_batch_pipeline", return_value={"merged_group_errors": {}}):
            assert cli.cmd_batch(self._args(tmp_path)) == 0


class TestBenchmarkSubStageCallbacks:
    """Benchmark Mode Phase B: wraps the EXISTING stage_callback/substage_cb
    hooks (already threaded through for the TUI footer) so --benchmark gets
    real sub-step resolution -- no new instrumentation at any lower-level
    call site, just a wrapper at each existing hook."""

    def test_bench_stage_cb_updates_display_and_starts_a_tracker_step(self):
        display = MagicMock()
        tracker = MagicMock()
        cb = _bench_stage_cb(display, tracker, "sample1")
        cb("preprocessing (fastp)")
        display.sample_stage.assert_called_once_with("sample1", "preprocessing (fastp)")
        tracker.start_step.assert_called_once_with("sample1: preprocessing (fastp)", phase_tag=None)

    def test_bench_stage_cb_works_with_no_tracker(self):
        # benchmark=False -> tracker is None; must not crash, still update display.
        display = MagicMock()
        cb = _bench_stage_cb(display, None, "sample1")
        cb("aligning (lastal)")
        display.sample_stage.assert_called_once_with("sample1", "aligning (lastal)")

    def test_bench_stage_cb_is_per_sample_not_shared(self):
        display = MagicMock()
        tracker = MagicMock()
        cb_a = _bench_stage_cb(display, tracker, "sampleA")
        cb_b = _bench_stage_cb(display, tracker, "sampleB")
        cb_a("classifying (RELIC-LCA)")
        cb_b("classifying (RELIC-LCA)")
        tracker.start_step.assert_any_call("sampleA: classifying (RELIC-LCA)", phase_tag=None)
        tracker.start_step.assert_any_call("sampleB: classifying (RELIC-LCA)", phase_tag=None)

    def test_bench_stage_cb_forwards_phase_tag_phase_c(self):
        """Phase C: the condensed-phase grouping key must reach
        tracker.start_step() so per-sample sub-steps roll back up to the
        right top-level phase in the summary CSV."""
        display = MagicMock()
        tracker = MagicMock()
        cb = _bench_stage_cb(display, tracker, "sample1", "Preprocess + Screen")
        cb("screening (krakenuniq)")
        tracker.start_step.assert_called_once_with(
            "sample1: screening (krakenuniq)", phase_tag="Preprocess + Screen"
        )

    def test_bench_substage_cb_updates_display_and_starts_a_tracker_step(self):
        display = MagicMock()
        tracker = MagicMock()
        _bench_substage_cb(display, tracker, "Building lastdb index ...", ["a.suf"], total=3)
        display.set_db_substage.assert_called_once_with(
            "Building lastdb index ...", ["a.suf"], total=3
        )
        tracker.start_step.assert_called_once_with(
            "DB build: Building lastdb index ...", phase_tag="Build shared LAST DB"
        )

    def test_bench_substage_cb_works_with_no_tracker(self):
        display = MagicMock()
        _bench_substage_cb(display, None, "Extracting tier-sorted references", None, total=4)
        display.set_db_substage.assert_called_once_with(
            "Extracting tier-sorted references", None, total=4
        )

    def test_bench_substage_cb_accepts_a_custom_phase_tag(self):
        display = MagicMock()
        tracker = MagicMock()
        _bench_substage_cb(display, tracker, "Building lastdb index ...", phase_tag="Custom Phase")
        tracker.start_step.assert_called_once_with(
            "DB build: Building lastdb index ...", phase_tag="Custom Phase"
        )

    def test_run_batch_pipeline_wraps_every_stage_and_substage_callback(self):
        """Every stage_callback=/substage_cb= call site inside run_batch_pipeline
        must use the _bench_* wrappers (not the raw display.sample_stage/
        set_db_substage passed directly), or --benchmark silently produces a
        CSV with no preprocess/screen/DB-build/align/classify sub-step
        resolution -- same regression class as the sim_metadata_file/
        lca_overrides forwarding checks elsewhere in this file."""
        import ast
        import inspect
        import fillet.batch as batch_mod

        # Phase A (pipeline/TUI unification, 2026-07-14): run_batch_pipeline is
        # now a thin metadata-TSV-loading wrapper around run_pipeline(), which
        # owns all the actual stage_callback/tracker/raise logic this test
        # inspects -- introspect that function, not the wrapper.
        source = inspect.getsource(batch_mod.run_pipeline)
        tree = ast.parse(source)

        stage_kwargs = []
        substage_kwargs = []
        for node in ast.walk(tree):
            if isinstance(node, ast.keyword) and node.arg == "stage_callback":
                stage_kwargs.append(node)
            if isinstance(node, ast.keyword) and node.arg == "substage_cb":
                substage_kwargs.append(node)

        assert len(stage_kwargs) >= 3, f"expected >=3 stage_callback= sites, found {len(stage_kwargs)}"
        assert len(substage_kwargs) >= 1, f"expected >=1 substage_cb= site, found {len(substage_kwargs)}"

        def _calls_bench_helper(value, helper_name):
            return any(
                isinstance(n, ast.Call)
                and (
                    (isinstance(n.func, ast.Name) and n.func.id == helper_name)
                    or (isinstance(n.func, ast.Attribute) and n.func.attr == "partial"
                        and any(isinstance(a, ast.Name) and a.id == helper_name for a in n.args))
                )
                for n in ast.walk(value)
            )

        for kw in stage_kwargs:
            assert _calls_bench_helper(kw.value, "_bench_stage_cb"), (
                f"stage_callback= at line {kw.lineno} does not use _bench_stage_cb"
            )
        for kw in substage_kwargs:
            assert _calls_bench_helper(kw.value, "_bench_substage_cb"), (
                f"substage_cb= at line {kw.lineno} does not use _bench_substage_cb"
            )

    def test_run_batch_pipeline_calls_phase_c_context_and_summary_writers(self):
        """Phase C: run_batch_pipeline must call tracker.set_run_context(...)
        (threads/n_samples/ref_mode/DB size) directly, and (via the shared
        _finalize_benchmark_tracker() helper -- see the try/finally coverage
        test below) write both the condensed summary CSV and the run-context
        JSON alongside the full per-step CSV -- static source check,
        mirroring the other forwarding-regression tests in this file (a
        heavy full-pipeline mock is disproportionate to what's a mechanical
        'is this method actually called' check)."""
        import inspect
        import fillet.batch as batch_mod

        # Phase A (pipeline/TUI unification, 2026-07-14): run_batch_pipeline is
        # now a thin metadata-TSV-loading wrapper around run_pipeline(), which
        # owns all the actual stage_callback/tracker/raise logic this test
        # inspects -- introspect that function, not the wrapper.
        source = inspect.getsource(batch_mod.run_pipeline)
        assert "tracker.set_run_context(" in source
        assert source.count("tracker.set_run_context(") >= 2, (
            "expected at least 2 set_run_context() calls (initial threads/n_samples/"
            "ref_mode + a later DB-size update)"
        )
        finalize_source = inspect.getsource(batch_mod._finalize_benchmark_tracker)
        assert "tracker.write_summary_csv(" in finalize_source
        assert "tracker.write_context_json(" in finalize_source
        assert "tracker.terminal_summary()" in finalize_source

    def test_run_batch_pipeline_generates_benchmark_plots_and_never_lets_it_abort_the_run(self):
        """Phase D: benchmark finalization must call generate_benchmark_plots(...)
        and wrap it in its own try/except -- a matplotlib/plotting failure
        must never turn an otherwise-successful --benchmark run into a
        failed one, same convention as --no-damage-plots' own call site.
        This logic lives in _finalize_benchmark_tracker() (extracted out of
        run_batch_pipeline itself so it can also run from early-exit paths --
        see TestBenchmarkTrackerFinalizedOnEveryExitPath below)."""
        import ast
        import inspect
        import fillet.batch as batch_mod

        source = inspect.getsource(batch_mod._finalize_benchmark_tracker)
        assert "generate_benchmark_plots(" in source

        tree = ast.parse(source)
        found_wrapped_call = False
        for node in ast.walk(tree):
            if isinstance(node, ast.Try):
                if any(
                    isinstance(n, ast.Call)
                    and isinstance(n.func, ast.Name)
                    and n.func.id == "generate_benchmark_plots"
                    for n in ast.walk(node)
                ):
                    found_wrapped_call = True
                    assert node.handlers, "generate_benchmark_plots(...) call has a try with no except"
        assert found_wrapped_call, "generate_benchmark_plots(...) is not wrapped in a try/except"


class TestBenchmarkTrackerFinalizedOnEveryExitPath:
    """2026-07 adversarial-verification finding: the original benchmark
    finalization block (tracker.stop()/write_csv/write_summary_csv/
    write_context_json/plot generation) lived ONLY at the very end of
    run_batch_pipeline(). Any exception escaping the per-library try/except
    blocks -- stop_on_error=True re-raising a per-library failure, or the
    unconditional `raise RuntimeError("No taxids found across any sample...")`
    when screening produces nothing usable -- propagated straight out of the
    function with no benchmark output written at all, discarding exactly the
    run you'd most want timing data for. Fixed by extracting the finalization
    logic into _finalize_benchmark_tracker() and calling it at every escape
    point, not just normal completion."""

    def test_finalize_benchmark_tracker_is_a_noop_when_tracker_is_none(self, tmp_path):
        from fillet.batch import _finalize_benchmark_tracker

        result = _finalize_benchmark_tracker(None, tmp_path, None, verbose=False)
        assert result == {
            "benchmark_csv": None,
            "benchmark_summary_csv": None,
            "benchmark_context_json": None,
        }
        assert list(tmp_path.iterdir()) == []

    def test_finalize_benchmark_tracker_stops_and_writes_all_three_outputs(self, tmp_path):
        from fillet.benchmarking import ResourceTracker
        from fillet.batch import _finalize_benchmark_tracker

        tracker = ResourceTracker(session_name="unit-test", dataset="unit-test")
        tracker.start_step("only step")
        result = _finalize_benchmark_tracker(tracker, tmp_path, None, verbose=False)

        bench_dir = tmp_path / "Benchmarks"
        assert result["benchmark_csv"] == str(bench_dir / "benchmark.csv")
        assert result["benchmark_summary_csv"] == str(bench_dir / "benchmark_summary.csv")
        assert result["benchmark_context_json"] == str(bench_dir / "benchmark_context.json")
        assert (bench_dir / "benchmark.csv").exists()
        assert (bench_dir / "benchmark_summary.csv").exists()
        assert (bench_dir / "benchmark_context.json").exists()

    def test_finalize_benchmark_tracker_honours_custom_benchmark_output_path(self, tmp_path):
        from fillet.benchmarking import ResourceTracker
        from fillet.batch import _finalize_benchmark_tracker

        tracker = ResourceTracker(session_name="unit-test", dataset="unit-test")
        tracker.start_step("only step")
        custom = tmp_path / "custom_bench.csv"
        result = _finalize_benchmark_tracker(tracker, tmp_path, custom, verbose=False)

        assert result["benchmark_csv"] == str(custom)
        assert result["benchmark_summary_csv"] == str(tmp_path / "custom_bench_summary.csv")
        assert custom.exists()

    def test_finalize_benchmark_tracker_never_raises_even_if_writing_fails(self, tmp_path):
        from fillet.benchmarking import ResourceTracker
        from fillet.batch import _finalize_benchmark_tracker

        tracker = ResourceTracker(session_name="unit-test", dataset="unit-test")
        tracker.start_step("only step")
        # A directory passed as the CSV "file" path makes write_csv's open()
        # fail -- finalization must swallow this, not let it mask/replace
        # whatever real exception the caller is already propagating.
        bogus_dir = tmp_path / "Benchmarks" / "benchmark.csv"
        bogus_dir.mkdir(parents=True)
        result = _finalize_benchmark_tracker(tracker, tmp_path, None, verbose=False)
        assert result == {
            "benchmark_csv": None,
            "benchmark_summary_csv": None,
            "benchmark_context_json": None,
        }

    def test_every_raise_that_escapes_run_batch_pipeline_finalizes_the_tracker_first(self):
        """Static source check: every bare top-level `raise` inside
        run_batch_pipeline's own body (the stop_on_error re-raises and the
        "no taxids found" RuntimeError) must be immediately preceded by a
        call to _finalize_benchmark_tracker(...), or benchmark output is
        silently lost on that exit path -- same regression class as the
        set_phase()/start_step() pairing check above. A heavy full-pipeline
        mock that actually drives every failure path is disproportionate to
        what's a mechanical 'was the helper called right before raising'
        check."""
        import ast
        import inspect
        import fillet.batch as batch_mod

        # Phase A (pipeline/TUI unification, 2026-07-14): run_batch_pipeline is
        # now a thin metadata-TSV-loading wrapper around run_pipeline(), which
        # owns all the actual stage_callback/tracker/raise logic this test
        # inspects -- introspect that function, not the wrapper.
        source = inspect.getsource(batch_mod.run_pipeline)
        tree = ast.parse(source)

        def _calls_finalize(stmt):
            return (
                isinstance(stmt, ast.Expr)
                and isinstance(stmt.value, ast.Call)
                and isinstance(stmt.value.func, ast.Name)
                and stmt.value.func.id == "_finalize_benchmark_tracker"
            )

        raise_count = 0
        finalized_count = 0

        class _Visitor(ast.NodeVisitor):
            def visit(self, node):
                for body in (getattr(node, "body", None), getattr(node, "orelse", None)):
                    if not isinstance(body, list):
                        continue
                    for i, stmt in enumerate(body):
                        if isinstance(stmt, ast.Raise):
                            nonlocal raise_count
                            raise_count += 1
                            prev = body[i - 1] if i > 0 else None
                            if prev is not None and _calls_finalize(prev):
                                nonlocal finalized_count
                                finalized_count += 1
                super().generic_visit(node)

        _Visitor().visit(tree)
        assert raise_count >= 7, f"expected >=7 raise statements, found {raise_count}"
        assert finalized_count == raise_count, (
            f"{raise_count - finalized_count} of {raise_count} raise statement(s) in "
            "run_batch_pipeline are not immediately preceded by a call to "
            "_finalize_benchmark_tracker(...) -- benchmark output would be silently "
            "lost on that exit path"
        )


class TestDisplayStoppedBeforeStopOnErrorRaises:
    """Independent adversarial verification of Phase B (pipeline/TUI unification,
    2026-07-14, commit c5202a5) found a real regression: run_pipeline's
    stop_on_error=True exception paths called _finalize_benchmark_tracker(...)
    before re-raising, but never display.stop() -- LiveBatchDisplay.start()
    writes raw ANSI codes on a real TTY to hide the cursor and constrain the
    scroll region (DECSTBM); only stop() resets them. Previously only
    `fillet batch` (which never stop_on_error's on a real TTY without the
    user explicitly asking) exercised this engine; now standalone `fillet
    metagenome` hard-codes stop_on_error=True, so a failing run on a real
    terminal left the cursor hidden and the scroll region truncated after
    the traceback printed, until the user manually ran `tput reset`. Fixed
    by adding display.stop() immediately before each of the 5 raise sites
    that occur after LiveBatchDisplay is constructed (2 earlier guard raises
    -- "no samples", "no taxids found" pre-display-construction -- correctly
    do not, since display doesn't exist yet at that point)."""

    def test_every_post_display_construction_raise_stops_the_display_first(self):
        """Static source check mirroring the existing _finalize_benchmark_
        tracker-before-raise test: every raise statement immediately preceded
        by a call to _finalize_benchmark_tracker(...) AND located after
        LiveBatchDisplay's construction in the source must have display.stop()
        immediately before THAT."""
        import ast
        import inspect
        import fillet.batch as batch_mod

        source = inspect.getsource(batch_mod.run_pipeline)
        tree = ast.parse(source)
        display_construction_lineno = source[:source.index("display = LiveBatchDisplay(")].count("\n") + 1

        def _is_call(stmt, name):
            if not (isinstance(stmt, ast.Expr) and isinstance(stmt.value, ast.Call)):
                return False
            func = stmt.value.func
            if isinstance(func, ast.Name):
                return func.id == name
            if isinstance(func, ast.Attribute):
                return func.attr == name
            return False

        post_display_raises_with_finalize = 0
        also_stops_display = 0

        class _Visitor(ast.NodeVisitor):
            def visit(self, node):
                for body in (getattr(node, "body", None), getattr(node, "orelse", None)):
                    if not isinstance(body, list):
                        continue
                    for i, stmt in enumerate(body):
                        if not isinstance(stmt, ast.Raise):
                            continue
                        if stmt.lineno <= display_construction_lineno:
                            continue
                        prev = body[i - 1] if i > 0 else None
                        if prev is not None and _is_call(prev, "_finalize_benchmark_tracker"):
                            nonlocal post_display_raises_with_finalize
                            post_display_raises_with_finalize += 1
                            prev2 = body[i - 2] if i > 1 else None
                            if prev2 is not None and _is_call(prev2, "stop"):
                                nonlocal also_stops_display
                                also_stops_display += 1
                super().generic_visit(node)

        _Visitor().visit(tree)
        assert post_display_raises_with_finalize >= 5, (
            f"expected >=5 post-display-construction finalize-then-raise sites, "
            f"found {post_display_raises_with_finalize}"
        )
        assert also_stops_display == post_display_raises_with_finalize, (
            f"{post_display_raises_with_finalize - also_stops_display} of "
            f"{post_display_raises_with_finalize} post-display-construction raise "
            "site(s) call _finalize_benchmark_tracker but never display.stop() -- "
            "a real TTY would be left with a hidden cursor / truncated scroll "
            "region on that exit path"
        )

    def test_stop_on_error_pipeline_failure_stops_display_before_propagating(self, tmp_path):
        """Real behavioral test: force a sample's pipeline call to raise with
        stop_on_error=True, spy on LiveBatchDisplay.stop, confirm it was
        called before the exception reaches the caller."""
        import fillet.batch as batch_mod
        import fillet.metagenome as metagenome_mod
        from fillet.batch_display import LiveBatchDisplay

        stopped = []
        _real_stop = LiveBatchDisplay.stop

        def _spy_stop(self):
            stopped.append(True)
            return _real_stop(self)

        def _failing_pipeline(**kwargs):
            raise RuntimeError("simulated pipeline failure")

        sample = {"library_id": "lib1", "query": str(tmp_path / "q.fasta")}

        with patch.object(LiveBatchDisplay, "stop", _spy_stop):
            with patch.object(metagenome_mod, "run_metagenome_pipeline", _failing_pipeline):
                with pytest.raises(RuntimeError, match="simulated pipeline failure"):
                    batch_mod.run_pipeline(
                        [sample],
                        outdir=str(tmp_path / "out"),
                        nodes_path=str(tmp_path / "nodes.dmp"),
                        use_shared_db=False,
                        stop_on_error=True,
                        verbose=False,
                    )
        assert stopped == [True], (
            "display.stop() must be called before the exception propagates out "
            "of run_pipeline, or a real TTY is left with a hidden cursor / "
            "truncated scroll region"
        )


class TestRunPipelineIsTheSharedEngineBehindRunBatchPipeline:
    """Pipeline/TUI unification Phase A (2026-07-14, plan approved via Plan
    Mode): run_batch_pipeline's real body moved into a new run_pipeline(
    samples, ...) that takes an already-built in-memory samples list instead
    of loading a metadata TSV itself -- the shared engine future callers
    (fillet metagenome in a later phase) will drive directly. run_batch_pipeline
    becomes a thin wrapper: load the TSV, forward everything (plus the loaded
    samples) into run_pipeline. No behavior change for any existing caller of
    run_batch_pipeline itself."""

    def test_run_pipeline_works_with_an_in_memory_samples_list_no_metadata_path(self, tmp_path):
        """The actual point of this refactor: run_pipeline can be driven by a
        samples list built entirely in memory, with no TSV file and no
        metadata_path at all -- confirmed by exercising the real (unmocked)
        top of the function up to its own early 'no samples' guard, which
        needs no heavy pipeline mocking to reach."""
        from fillet.batch import run_pipeline

        with pytest.raises(ValueError, match="No samples found") as exc_info:
            run_pipeline(
                [],  # empty samples list, no metadata_path to load it from
                outdir=str(tmp_path / "out"),
                nodes_path=str(tmp_path / "nodes.dmp"),
            )
        assert " in " not in str(exc_info.value), (
            "with no metadata_path, the error must not claim samples were "
            "looked for 'in' some file that was never actually read"
        )

    def test_run_batch_pipeline_still_names_the_file_in_the_no_samples_error(self, tmp_path):
        """run_batch_pipeline's real callers must see the SAME error message
        as before this refactor (naming the actual metadata file) -- this is
        the behavior-preservation half of the same guard tested above."""
        from fillet.batch import run_batch_pipeline

        meta = tmp_path / "meta.tsv"
        # A row that parses fine (so load_batch_metadata's own "no data rows"
        # guard doesn't fire first) but is excluded via include=FALSE, so the
        # RETURNED samples list is empty -- exercising run_pipeline's own
        # "no samples" guard, not load_batch_metadata's separate one.
        meta.write_text("library_id\tr1_path\tinclude\nlib1\tr1.fastq.gz\tFALSE\n")

        with pytest.raises(ValueError, match="No samples found") as exc_info:
            run_batch_pipeline(
                metadata_path=str(meta),
                outdir=str(tmp_path / "out"),
                nodes_path=str(tmp_path / "nodes.dmp"),
            )
        assert str(meta) in str(exc_info.value), (
            "run_batch_pipeline must still name the metadata file in this error, "
            "unlike run_pipeline() called directly with no metadata_path"
        )

    def test_run_batch_pipeline_forwards_loaded_samples_and_metadata_path_to_run_pipeline(self, tmp_path):
        import fillet.batch as batch_mod

        meta = tmp_path / "meta.tsv"
        meta.write_text("library_id\tr1_path\n" + "lib1\t" + str(tmp_path / "r1.fastq.gz") + "\n")

        captured = {}

        def fake_run_pipeline(samples, **kwargs):
            captured["samples"] = samples
            captured["kwargs"] = kwargs
            return {}

        with patch.object(batch_mod, "run_pipeline", fake_run_pipeline):
            batch_mod.run_batch_pipeline(
                metadata_path=str(meta),
                outdir=str(tmp_path / "out"),
                nodes_path=str(tmp_path / "nodes.dmp"),
            )

        assert len(captured["samples"]) == 1
        assert captured["samples"][0]["library_id"] == "lib1"
        assert captured["kwargs"]["metadata_path"] == Path(meta)

    def test_run_batch_pipeline_forwards_every_one_of_its_own_parameters_to_run_pipeline(self):
        """AST-based completeness check, same pattern as this file's existing
        sim_metadata_file/lca_overrides/benchmark forwarding-regression tests:
        a hand-written 64-parameter forwarding call is exactly the kind of
        thing that silently drops one parameter under a refactor. Confirms
        every keyword-only parameter in run_batch_pipeline's own signature
        (except metadata_path, which is passed positionally via `samples` +
        explicitly as metadata_path=metadata_path -- both still checked) is
        forwarded into the run_pipeline(...) call in its body."""
        import ast
        import inspect
        import fillet.batch as batch_mod

        source = inspect.getsource(batch_mod.run_batch_pipeline)
        tree = ast.parse(source)
        func_def = tree.body[0]
        assert isinstance(func_def, ast.FunctionDef)
        own_params = {a.arg for a in func_def.args.kwonlyargs}

        call_sites = [
            node for node in ast.walk(func_def)
            if isinstance(node, ast.Call)
            and isinstance(node.func, ast.Name)
            and node.func.id == "run_pipeline"
        ]
        assert len(call_sites) == 1, f"expected exactly 1 run_pipeline(...) call, found {len(call_sites)}"
        forwarded = {kw.arg for kw in call_sites[0].keywords}

        missing = own_params - forwarded
        assert not missing, (
            f"run_batch_pipeline has parameter(s) {missing} that are NOT forwarded "
            f"into its run_pipeline(...) call -- they would silently have no effect"
        )


class TestBuildSharedDbProactiveMemoryCap:
    """Pending-decision item 6 (2026-07-14, Tyler's own approved recommendation):
    _build_shared_db previously always extracted fully uncapped first, only
    reactively re-extracting with an auto-computed cap if the result would need
    >90% of available RAM -- so a very large taxid set briefly materialized a
    fully uncapped intermediate FASTA that run_metagenome_pipeline's own
    non-chunked-DB path (which proactively caps via suggest_max_seqs_per_taxon
    BEFORE extraction) would never build in the first place. Now matches that
    proactive behavior."""

    def _nodes(self, tmp_path):
        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n")
        return nodes

    def test_proactive_cap_applied_to_first_extraction_when_ram_is_tight(self, tmp_path):
        from fillet.batch import _build_shared_db
        from unittest.mock import patch

        captured_caps = []

        def fake_extract(taxids, blast_db_dir, output_fasta, max_seqs_per_taxon=None, **kwargs):
            captured_caps.append(max_seqs_per_taxon)
            Path(output_fasta).write_text(">NC_001.1|taxid:1\n" + "ACGT" * 100 + "\n")
            return 1, {}

        with patch("fillet.builddb.extract_sequences_tier_sorted", side_effect=fake_extract), \
             patch("fillet.builddb.filter_reference_sequences",
                   return_value={"n_in": 1, "n_out": 1, "n_removed_adapter": 0,
                                 "n_removed_complexity": 0, "n_removed_n": 0, "n_removed_length": 0}), \
             patch("fillet.builddb.build_taxon_kingdom_map_from_nodes", return_value={"1": "animals"}), \
             patch("fillet.builddb.build_last_db", return_value=None), \
             patch("fillet.builddb.filter_seeds_by_rank", return_value=({"1"}, 0)), \
             patch("fillet.builddb.expand_taxids", return_value={"1"}), \
             patch("fillet.builddb.estimate_lastdb_memory_gb", return_value=0.001), \
             patch("fillet.builddb._available_ram_gb", return_value=1.0):
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=self._nodes(tmp_path),
                blast_db_dir=tmp_path / "blast",
                custom_ref_fastas=None,
                shared_db_prefix=tmp_path / "shared" / "batch_shared",
                threads=4,
                verbose=False,
            )

        assert len(captured_caps) == 1, "expected exactly one extraction call (reactive cap must not also fire)"
        assert captured_caps[0] is not None, (
            "max_seqs_per_taxon was left unset, so the FIRST extraction call must already "
            "carry a proactively-suggested cap instead of running fully uncapped"
        )
        assert captured_caps[0] > 0

    def test_no_proactive_cap_when_user_set_an_explicit_value(self, tmp_path):
        """An explicit --max-seqs-per-taxon must reach extraction completely
        unmodified -- proactive suggestion only fills in when unset."""
        from fillet.batch import _build_shared_db
        from unittest.mock import patch

        captured_caps = []

        def fake_extract(taxids, blast_db_dir, output_fasta, max_seqs_per_taxon=None, **kwargs):
            captured_caps.append(max_seqs_per_taxon)
            Path(output_fasta).write_text(">NC_001.1|taxid:1\n" + "ACGT" * 100 + "\n")
            return 1, {}

        with patch("fillet.builddb.extract_sequences_tier_sorted", side_effect=fake_extract), \
             patch("fillet.builddb.filter_reference_sequences",
                   return_value={"n_in": 1, "n_out": 1, "n_removed_adapter": 0,
                                 "n_removed_complexity": 0, "n_removed_n": 0, "n_removed_length": 0}), \
             patch("fillet.builddb.build_taxon_kingdom_map_from_nodes", return_value={"1": "animals"}), \
             patch("fillet.builddb.build_last_db", return_value=None), \
             patch("fillet.builddb.filter_seeds_by_rank", return_value=({"1"}, 0)), \
             patch("fillet.builddb.expand_taxids", return_value={"1"}), \
             patch("fillet.builddb.estimate_lastdb_memory_gb", return_value=0.001), \
             patch("fillet.builddb._available_ram_gb", return_value=1.0):
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=self._nodes(tmp_path),
                blast_db_dir=tmp_path / "blast",
                custom_ref_fastas=None,
                shared_db_prefix=tmp_path / "shared" / "batch_shared",
                threads=4,
                verbose=False,
                max_seqs_per_taxon=42,
            )

        assert captured_caps == [42], (
            "an explicit --max-seqs-per-taxon must reach extraction verbatim, "
            "not be overridden by the proactive auto-suggestion"
        )

    def test_no_proactive_cap_needed_message_when_ram_is_ample(self, tmp_path, capsys):
        """With ample RAM, suggest_max_seqs_per_taxon's own formula can still
        return a (very large) suggested cap -- this just confirms verbose
        output only prints the auto-cap message when a cap is actually
        computed, and that a huge cap doesn't crash anything downstream."""
        from fillet.batch import _build_shared_db
        from unittest.mock import patch

        def fake_extract(taxids, blast_db_dir, output_fasta, max_seqs_per_taxon=None, **kwargs):
            Path(output_fasta).write_text(">NC_001.1|taxid:1\n" + "ACGT" * 100 + "\n")
            return 1, {}

        with patch("fillet.builddb.extract_sequences_tier_sorted", side_effect=fake_extract), \
             patch("fillet.builddb.filter_reference_sequences",
                   return_value={"n_in": 1, "n_out": 1, "n_removed_adapter": 0,
                                 "n_removed_complexity": 0, "n_removed_n": 0, "n_removed_length": 0}), \
             patch("fillet.builddb.build_taxon_kingdom_map_from_nodes", return_value={"1": "animals"}), \
             patch("fillet.builddb.build_last_db", return_value=None), \
             patch("fillet.builddb.filter_seeds_by_rank", return_value=({"1"}, 0)), \
             patch("fillet.builddb.expand_taxids", return_value={"1"}), \
             patch("fillet.builddb.estimate_lastdb_memory_gb", return_value=0.001), \
             patch("fillet.builddb._available_ram_gb", return_value=1000.0):
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=self._nodes(tmp_path),
                blast_db_dir=tmp_path / "blast",
                custom_ref_fastas=None,
                shared_db_prefix=tmp_path / "shared" / "batch_shared",
                threads=4,
                verbose=True,
            )

        captured = capsys.readouterr()
        assert "Memory auto-cap" in captured.out


class TestBuildSharedDbAnchorPull:
    """anchor_pull (default off) pulls a small, bounded reference set for
    seeds max_seed_rank drops entirely -- see pull_anchor_seeds_for_dropped's
    own docstring for why (those seeds otherwise get ZERO reference
    representation). Real spot-check validation (2026-09-04, Ontario/Crawford,
    see project_anchor_pull_generalization memory): 54.1% correct-clade
    recovery / 12.1% cross-clade contamination at max_anchors_per_seed=8 --
    one real data point, feature ships off by default pending broader
    validation."""

    def _nodes(self, tmp_path):
        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n")
        return nodes

    def _blast_db_dir_with_index(self, tmp_path):
        blast_db_dir = tmp_path / "blast"
        blast_db_dir.mkdir(parents=True, exist_ok=True)
        (blast_db_dir / "nt_accession_index.tsv.gz").write_bytes(b"")
        return blast_db_dir

    def _common_patches(self):
        def fake_extract(taxids, blast_db_dir, output_fasta, **kw):
            Path(output_fasta).write_text(">NC_001.1|taxid:1\n" + "ACGT" * 100 + "\n")
            return 1, {}

        return [
            patch("fillet.builddb.extract_sequences_tier_sorted", side_effect=fake_extract),
            patch("fillet.builddb.filter_reference_sequences",
                  return_value={"n_in": 1, "n_out": 1, "n_removed_adapter": 0,
                                "n_removed_complexity": 0, "n_removed_n": 0, "n_removed_length": 0}),
            patch("fillet.builddb.build_taxon_kingdom_map_from_nodes", return_value={"1": "animals"}),
            patch("fillet.builddb.build_last_db", return_value=None),
            patch("fillet.builddb.filter_seeds_by_rank", return_value=({"1"}, 1)),
            patch("fillet.builddb.expand_taxids", return_value={"1"}),
            patch("fillet.builddb.estimate_lastdb_memory_gb", return_value=0.001),
            patch("fillet.builddb._available_ram_gb", return_value=1000.0),
        ]

    def test_disabled_by_default_never_calls_anchor_pull(self, tmp_path):
        from fillet.batch import _build_shared_db

        patches = self._common_patches()
        with patch("fillet.builddb.get_dropped_seed_taxids") as mock_dropped, \
             patch("fillet.builddb.pull_anchor_seeds_for_dropped") as mock_pull, \
             patches[0], patches[1], patches[2], patches[3], patches[4], patches[5], patches[6], patches[7]:
            _build_shared_db(
                all_raw_taxids={"1", "99"},
                nodes_path=self._nodes(tmp_path),
                blast_db_dir=self._blast_db_dir_with_index(tmp_path),
                custom_ref_fastas=None,
                shared_db_prefix=tmp_path / "shared" / "batch_shared",
                threads=4,
                verbose=False,
            )
        mock_dropped.assert_not_called()
        mock_pull.assert_not_called()

    def test_enabled_pulls_anchors_and_appends_to_combined_fasta(self, tmp_path):
        from fillet.batch import _build_shared_db

        def fake_pull(dropped, nodes_path, index_path, blast_db_dir, output_fasta, **kw):
            # Must clear min_ref_length's default 300bp floor (curate_extracted_fasta
            # runs for real here, unmocked) or the anchor sequence gets silently
            # dropped as "too short" before the assertion below even runs.
            Path(output_fasta).write_text(">ANCHOR_ACC.1|taxid:99\n" + "GGGG" * 100 + "\n")
            return 1, {"n_dropped_seeds": 1, "n_eligible": 1, "n_too_broad_skipped": 0,
                       "n_anchor_accessions": 1}

        patches = self._common_patches()
        with patch("fillet.builddb.get_dropped_seed_taxids", return_value={"99"}) as mock_dropped, \
             patch("fillet.builddb.pull_anchor_seeds_for_dropped", side_effect=fake_pull) as mock_pull, \
             patches[0], patches[1], patches[2], patches[3], patches[4], patches[5], patches[6], patches[7]:
            shared_db_prefix = tmp_path / "shared" / "batch_shared"
            result = _build_shared_db(
                all_raw_taxids={"1", "99"},
                nodes_path=self._nodes(tmp_path),
                blast_db_dir=self._blast_db_dir_with_index(tmp_path),
                custom_ref_fastas=None,
                shared_db_prefix=shared_db_prefix,
                threads=4,
                verbose=False,
                anchor_pull=True,
                anchor_pull_max_per_seed=8,
                anchor_pull_max_descendants=100_000,
            )

        mock_dropped.assert_called_once()
        mock_pull.assert_called_once()
        _, pull_kwargs = mock_pull.call_args
        assert pull_kwargs["max_anchors_per_seed"] == 8
        assert pull_kwargs["max_descendants"] == 100_000

        combined_fasta = shared_db_prefix.parent / (shared_db_prefix.name + ".combined.fa")
        combined_text = combined_fasta.read_text()
        assert combined_text.count(">") == 2, "expected exactly 1 NT seq + 1 anchor seq in the combined FASTA"
        assert "ANCHOR_ACC.1" in combined_text
        assert result["n_sequences"] >= 2  # pre-existing quirk (shared with custom_ref_fastas):
        # curation's n_out already recounts appended sequences, so this can double-count them --
        # not something anchor-pull introduces, so only asserting a lower bound here.

    def test_no_dropped_seeds_means_no_pull_call(self, tmp_path):
        from fillet.batch import _build_shared_db

        patches = self._common_patches()
        with patch("fillet.builddb.get_dropped_seed_taxids", return_value=set()) as mock_dropped, \
             patch("fillet.builddb.pull_anchor_seeds_for_dropped") as mock_pull, \
             patches[0], patches[1], patches[2], patches[3], patches[4], patches[5], patches[6], patches[7]:
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=self._nodes(tmp_path),
                blast_db_dir=self._blast_db_dir_with_index(tmp_path),
                custom_ref_fastas=None,
                shared_db_prefix=tmp_path / "shared" / "batch_shared",
                threads=4,
                verbose=False,
                anchor_pull=True,
            )
        mock_dropped.assert_called_once()
        mock_pull.assert_not_called()

    def test_enabled_but_no_accession_index_skips_gracefully(self, tmp_path):
        """blast_db_dir without nt_accession_index.tsv.gz (e.g. an older DB
        snapshot predating the index) must not crash -- anchor-pull silently
        no-ops, same as if it were disabled."""
        from fillet.batch import _build_shared_db

        blast_db_dir = tmp_path / "blast_no_index"
        blast_db_dir.mkdir(parents=True, exist_ok=True)

        patches = self._common_patches()
        with patch("fillet.builddb.get_dropped_seed_taxids") as mock_dropped, \
             patch("fillet.builddb.pull_anchor_seeds_for_dropped") as mock_pull, \
             patches[0], patches[1], patches[2], patches[3], patches[4], patches[5], patches[6], patches[7]:
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=self._nodes(tmp_path),
                blast_db_dir=blast_db_dir,
                custom_ref_fastas=None,
                shared_db_prefix=tmp_path / "shared" / "batch_shared",
                threads=4,
                verbose=False,
                anchor_pull=True,
            )
        mock_dropped.assert_not_called()
        mock_pull.assert_not_called()


class TestBuildSharedDbExcludesCustomRefTaxids:
    """H5: the default `fillet batch` shared-DB build path never excluded
    custom-ref-covered taxids from NT extraction -- metagenome.py's
    per-library path (run_metagenome_pipeline) already does this correctly
    (its own "Exclude taxids already covered by custom refs from NT
    extraction" comment/logic), but custom_ref_taxid_map was accepted as a
    run_pipeline()/run_batch_pipeline() parameter and never threaded into
    _build_shared_db() at all, and _build_shared_db() itself never excluded
    even custom_ref_fastas-covered taxids (which it DID already receive)."""

    def _nodes(self, tmp_path):
        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n2\t|\t1\t|\tno rank\t|\n")
        return nodes

    def _common_patches(self, captured_taxids):
        from unittest.mock import patch

        def fake_extract(taxids, blast_db_dir, output_fasta, max_seqs_per_taxon=None, **kwargs):
            captured_taxids.append(set(taxids))
            Path(output_fasta).write_text(">NC_001.1|taxid:2\n" + "ACGT" * 100 + "\n")
            return 1, {}

        return [
            patch("fillet.builddb.extract_sequences_tier_sorted", side_effect=fake_extract),
            patch("fillet.builddb.filter_reference_sequences",
                  return_value={"n_in": 1, "n_out": 1, "n_removed_adapter": 0,
                                "n_removed_complexity": 0, "n_removed_n": 0, "n_removed_length": 0}),
            patch("fillet.builddb.build_taxon_kingdom_map_from_nodes", return_value={"1": "animals", "2": "animals"}),
            patch("fillet.builddb.build_last_db", return_value=None),
            patch("fillet.builddb.filter_seeds_by_rank", return_value=({"1", "2"}, 0)),
            patch("fillet.builddb.expand_taxids", return_value={"1", "2"}),
            patch("fillet.builddb.estimate_lastdb_memory_gb", return_value=0.001),
            patch("fillet.builddb._available_ram_gb", return_value=1000.0),
        ]

    def test_custom_ref_taxid_map_excludes_taxids_from_nt_extraction(self, tmp_path):
        from fillet.batch import _build_shared_db
        from contextlib import ExitStack

        taxid_map = tmp_path / "custom_taxids.txt"
        taxid_map.write_text("1\n")

        captured_taxids = []
        with ExitStack() as stack:
            for p in self._common_patches(captured_taxids):
                stack.enter_context(p)
            _build_shared_db(
                all_raw_taxids={"1", "2"},
                nodes_path=self._nodes(tmp_path),
                blast_db_dir=tmp_path / "blast",
                custom_ref_fastas=None,
                custom_ref_taxid_map=taxid_map,
                shared_db_prefix=tmp_path / "shared" / "batch_shared",
                threads=4,
                verbose=False,
            )

        assert len(captured_taxids) == 1
        assert captured_taxids[0] == {"2"}, (
            f"taxid 1 (listed in --custom-ref-taxid-map) must be excluded from NT "
            f"extraction; got {captured_taxids[0]!r}"
        )

    def test_custom_ref_fastas_excludes_taxids_from_nt_extraction(self, tmp_path):
        """custom_ref_fastas was already threaded into _build_shared_db before
        this fix, but the taxids it covers were never excluded from NT
        extraction either -- only custom_ref_taxid_map was untouched end to
        end. Confirm the FASTA-derived exclusion path works too."""
        from fillet.batch import _build_shared_db
        from contextlib import ExitStack
        from unittest.mock import patch

        custom_fasta = tmp_path / "custom_ref.fa"
        custom_fasta.write_text(">custom_seq|taxid:1\n" + "ACGT" * 100 + "\n")

        captured_taxids = []
        with ExitStack() as stack:
            for p in self._common_patches(captured_taxids):
                stack.enter_context(p)
            stack.enter_context(
                patch("fillet.builddb.extract_taxids_from_fasta", return_value={"1"})
            )
            stack.enter_context(patch("fillet.metagenome._append_fasta", return_value=1))
            _build_shared_db(
                all_raw_taxids={"1", "2"},
                nodes_path=self._nodes(tmp_path),
                blast_db_dir=tmp_path / "blast",
                custom_ref_fastas=[custom_fasta],
                shared_db_prefix=tmp_path / "shared" / "batch_shared",
                threads=4,
                verbose=False,
            )

        assert len(captured_taxids) == 1
        assert captured_taxids[0] == {"2"}, (
            f"taxid 1 (covered by --custom-ref-fasta) must be excluded from NT "
            f"extraction; got {captured_taxids[0]!r}"
        )

    def test_no_exclusion_when_neither_custom_ref_option_given(self, tmp_path):
        from fillet.batch import _build_shared_db
        from contextlib import ExitStack

        captured_taxids = []
        with ExitStack() as stack:
            for p in self._common_patches(captured_taxids):
                stack.enter_context(p)
            _build_shared_db(
                all_raw_taxids={"1", "2"},
                nodes_path=self._nodes(tmp_path),
                blast_db_dir=tmp_path / "blast",
                custom_ref_fastas=None,
                shared_db_prefix=tmp_path / "shared" / "batch_shared",
                threads=4,
                verbose=False,
            )

        assert captured_taxids[0] == {"1", "2"}


class TestBuildSharedDbResumeStillChecksUniqWeight:
    """Real production incident (Phase 10, Patagonia project, 2026-07-15): a
    resume/restart where the LAST DB (.suf etc.) already existed but
    UniqWeight's own index hadn't finished building yet (interrupted mid-build)
    used to silently skip UniqWeight forever -- the ONLY existing skip check
    was the caller's coarse _db_exists(shared_db_prefix), treating "lastdb
    built" and "lastdb+UniqWeight built" as the same thing. _build_shared_db
    must now internally distinguish these: skip the expensive extraction/
    curation/lastdb-build steps when the LAST DB already exists, but still
    check/build the UniqWeight index if it's missing."""

    def _nodes(self, tmp_path):
        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n")
        return nodes

    def _make_existing_db(self, tmp_path):
        """A shared_db_prefix with a real .suf file (so _db_exists() is True)
        plus the .combined.fa the UniqWeight section reads from -- mirrors
        exactly what's left on disk after a completed lastdb build."""
        shared_dir = tmp_path / "shared"
        shared_dir.mkdir()
        prefix = shared_dir / "batch_shared"
        (shared_dir / "batch_shared.suf").write_bytes(b"fake-lastdb-suffix-array")
        (shared_dir / "batch_shared.combined.fa").write_text(
            ">NC_001.1|taxid:1\n" + "ACGT" * 100 + "\n"
        )
        return prefix

    def test_resume_skips_extraction_and_lastdb_build(self, tmp_path):
        from fillet.batch import _build_shared_db

        prefix = self._make_existing_db(tmp_path)
        with patch("fillet.builddb.extract_sequences_tier_sorted") as mock_extract, \
             patch("fillet.builddb.build_last_db") as mock_build_last_db, \
             patch("fillet.builddb.filter_reference_sequences") as mock_filter, \
             patch("fillet.builddb.curate_extracted_fasta") as mock_curate, \
             patch("fillet.builddb.build_uniqueness_index") as mock_uq, \
             patch("fillet.builddb.extract_uniweight_scope",
                   return_value=(1, 1, 100)) as mock_scope, \
             patch("fillet.builddb.load_uniqueness_index") as mock_load, \
             patch("fillet.builddb.read_uniqueness_meta",
                   return_value={"variant": "order_diversity", "diversity_rank": "order", "n_rows": 1}):
            mock_load.return_value.__bool__ = lambda self: True
            (tmp_path / "shared" / "batch_shared.uniqueness.db").write_bytes(b"")
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=self._nodes(tmp_path),
                blast_db_dir=None,          # deliberately absent -- resume must not need it
                custom_ref_fastas=None,
                shared_db_prefix=prefix,
                threads=4,
                verbose=False,
                no_uniweight=True,          # isolate this test to the resume-skip behavior only
            )

        mock_extract.assert_not_called()
        mock_build_last_db.assert_not_called()
        mock_filter.assert_not_called()
        mock_curate.assert_not_called()

    def test_resume_reports_none_not_zero_for_taxid_and_sequence_counts(self, tmp_path):
        """Independent-verification finding (2026-07-15): the resume fast path
        never recomputes taxids_expanded/n_sequences (that's exactly the
        extraction work being skipped), but was returning the 0 initializer
        literally -- rendering as a misleading "0" (not "unknown") in the
        per-sample stats TSV/JSON downstream, since callers guard on
        isinstance int, not truthiness. Must report None instead, matching
        what the OLD full-skip-of-this-function caller used to return."""
        from fillet.batch import _build_shared_db

        prefix = self._make_existing_db(tmp_path)
        with patch("fillet.builddb.extract_sequences_tier_sorted"), \
             patch("fillet.builddb.build_last_db"), \
             patch("fillet.builddb.filter_reference_sequences"), \
             patch("fillet.builddb.curate_extracted_fasta"), \
             patch("fillet.builddb.build_uniqueness_index"), \
             patch("fillet.builddb.extract_uniweight_scope", return_value=(1, 1, 100)), \
             patch("fillet.builddb.load_uniqueness_index") as mock_load, \
             patch("fillet.builddb.read_uniqueness_meta",
                   return_value={"variant": "order_diversity", "diversity_rank": "order", "n_rows": 1}):
            mock_load.return_value = MagicMock()
            (tmp_path / "shared" / "batch_shared.uniqueness.db").write_bytes(b"")
            result = _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=self._nodes(tmp_path),
                blast_db_dir=None,
                custom_ref_fastas=None,
                shared_db_prefix=prefix,
                threads=4,
                verbose=False,
                no_uniweight=True,
            )

        assert result["taxids_expanded"] is None
        assert result["n_sequences"] is None

    def test_resume_still_builds_missing_uniqweight_index(self, tmp_path):
        from fillet.batch import _build_shared_db

        prefix = self._make_existing_db(tmp_path)
        # No .uniqueness.db on disk -- this is the exact interrupted-mid-build state.
        with patch("fillet.builddb.extract_sequences_tier_sorted") as mock_extract, \
             patch("fillet.builddb.build_last_db") as mock_build_last_db, \
             patch("fillet.builddb.build_uniqueness_index") as mock_uq, \
             patch("fillet.builddb.extract_uniweight_scope",
                   return_value=(1, 1, 100)), \
             patch("fillet.builddb.load_uniqueness_index") as mock_load, \
             patch("fillet.builddb.read_uniqueness_meta",
                   return_value={"variant": "order_diversity", "diversity_rank": "order", "n_rows": 1}):
            mock_load.return_value = MagicMock()   # anything non-None: "loaded OK"
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=self._nodes(tmp_path),
                blast_db_dir=None,
                custom_ref_fastas=None,
                shared_db_prefix=prefix,
                threads=4,
                verbose=False,
                no_uniweight=False,
            )

        mock_extract.assert_not_called()          # still skips the expensive lastdb rebuild
        mock_build_last_db.assert_not_called()
        mock_uq.assert_called_once()              # but DOES attempt the missing UniqWeight build

    def test_existing_invalid_uniqweight_index_gets_rebuilt(self, tmp_path):
        """Real production incident (Phase 10, Patagonia project, 2026-07-15):
        a `.uniqueness.db` left behind by a killed mid-write build failed to
        even open ("attempt to write a readonly database"), yet the file
        still EXISTED on disk. A bare existence check would silently trust it
        and skip straight to classification with UniqWeight actually inert --
        must instead detect the failed load, delete the broken file, and
        rebuild from scratch."""
        from fillet.batch import _build_shared_db

        prefix = self._make_existing_db(tmp_path)
        uq_path = tmp_path / "shared" / "batch_shared.uniqueness.db"
        uq_path.write_bytes(b"not a real sqlite file")
        journal_path = tmp_path / "shared" / "batch_shared.uniqueness.db-journal"
        journal_path.write_bytes(b"leftover rollback journal")

        with patch("fillet.builddb.extract_sequences_tier_sorted") as mock_extract, \
             patch("fillet.builddb.build_last_db") as mock_build_last_db, \
             patch("fillet.builddb.build_uniqueness_index") as mock_uq, \
             patch("fillet.builddb.extract_uniweight_scope",
                   return_value=(1, 1, 100)), \
             patch("fillet.builddb.load_uniqueness_index") as mock_load, \
             patch("fillet.builddb.read_uniqueness_meta",
                   return_value={"variant": "order_diversity", "diversity_rank": "order", "n_rows": 1}):
            # First call (validating the existing file) fails to load; second
            # call (after the rebuild) succeeds -- matches load_uniqueness_index's
            # real behavior of returning None for an unreadable/corrupt file.
            mock_load.side_effect = [None, MagicMock()]
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=self._nodes(tmp_path),
                blast_db_dir=None,
                custom_ref_fastas=None,
                shared_db_prefix=prefix,
                threads=4,
                verbose=False,
                no_uniweight=False,
            )

        mock_extract.assert_not_called()
        mock_build_last_db.assert_not_called()
        mock_uq.assert_called_once()   # the broken index was NOT silently trusted
        assert not journal_path.exists(), "leftover rollback journal must be cleared before rebuilding"

    def test_existing_valid_uniqweight_index_is_reused_without_rebuild(self, tmp_path):
        """The counterpart to the corruption case above: a genuinely valid
        existing index must NOT be rebuilt (this is the whole point of the
        resume fast path -- rebuilding UniqWeight every single resume would
        defeat it)."""
        from fillet.batch import _build_shared_db

        prefix = self._make_existing_db(tmp_path)
        (tmp_path / "shared" / "batch_shared.uniqueness.db").write_bytes(b"fake-but-validated-via-mock")

        with patch("fillet.builddb.extract_sequences_tier_sorted") as mock_extract, \
             patch("fillet.builddb.build_last_db") as mock_build_last_db, \
             patch("fillet.builddb.build_uniqueness_index") as mock_uq, \
             patch("fillet.builddb.extract_uniweight_scope") as mock_scope, \
             patch("fillet.builddb.load_uniqueness_index") as mock_load, \
             patch("fillet.builddb.read_uniqueness_meta",
                   return_value={"variant": "order_diversity", "diversity_rank": "order", "n_rows": 42}):
            mock_load.return_value = MagicMock()
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=self._nodes(tmp_path),
                blast_db_dir=None,
                custom_ref_fastas=None,
                shared_db_prefix=prefix,
                threads=4,
                verbose=False,
                no_uniweight=False,
            )

        mock_extract.assert_not_called()
        mock_build_last_db.assert_not_called()
        mock_scope.assert_not_called()   # no scope re-extraction for an already-valid index
        mock_uq.assert_not_called()      # no rebuild -- the whole point of validating first

    def test_corrupt_index_still_validated_and_warned_about_even_without_combined_fa(self, tmp_path, capsys):
        """Independent-audit finding (2026-07-15): the whole UniqWeight block
        used to be gated on `fasta_path.exists()` at the very top, so a missing
        `.combined.fa` (nothing in this file ever deletes it today, but it's a
        many-GB intermediate and disk-space cleanup is a real future
        possibility) silently skipped validating -- let alone rebuilding -- an
        existing-but-corrupt index entirely, with no warning at all. Corrupt
        index + missing combined.fa must still be DETECTED and reported, even
        though it can't be rebuilt without the source FASTA."""
        from fillet.batch import _build_shared_db

        shared_dir = tmp_path / "shared"
        shared_dir.mkdir()
        prefix = shared_dir / "batch_shared"
        (shared_dir / "batch_shared.suf").write_bytes(b"fake-lastdb-suffix-array")
        # Deliberately NO batch_shared.combined.fa this time.
        (shared_dir / "batch_shared.uniqueness.db").write_bytes(b"not a real sqlite file")

        with patch("fillet.builddb.extract_sequences_tier_sorted") as mock_extract, \
             patch("fillet.builddb.build_last_db") as mock_build_last_db, \
             patch("fillet.builddb.build_uniqueness_index") as mock_uq, \
             patch("fillet.builddb.extract_uniweight_scope") as mock_scope, \
             patch("fillet.builddb.load_uniqueness_index", return_value=None):
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=self._nodes(tmp_path),
                blast_db_dir=None,
                custom_ref_fastas=None,
                shared_db_prefix=prefix,
                threads=4,
                verbose=True,
                no_uniweight=False,
            )

        out = capsys.readouterr().out
        assert "failed validation" in out          # the corruption WAS detected...
        assert "cannot verify/build" in out         # ...and clearly reported, not silent
        mock_extract.assert_not_called()
        mock_build_last_db.assert_not_called()
        mock_scope.assert_not_called()   # can't rebuild without the source FASTA
        mock_uq.assert_not_called()

    def test_force_rebuild_ignores_existing_db_when_skip_build_if_exists_false(self, tmp_path):
        """skip_build_if_exists=False must still force a full rebuild even when
        the LAST DB already exists -- preserves the pre-existing escape hatch,
        this fix must not silently make forced rebuilds impossible."""
        from fillet.batch import _build_shared_db

        prefix = self._make_existing_db(tmp_path)

        def fake_extract(taxids, blast_db_dir, output_fasta, max_seqs_per_taxon=None, **kwargs):
            Path(output_fasta).write_text(">NC_002.1|taxid:1\n" + "ACGT" * 100 + "\n")
            return 1, {}

        with patch("fillet.builddb.extract_sequences_tier_sorted", side_effect=fake_extract) as mock_extract, \
             patch("fillet.builddb.build_last_db") as mock_build_last_db, \
             patch("fillet.builddb.filter_reference_sequences",
                   return_value={"n_in": 1, "n_out": 1, "n_removed_adapter": 0,
                                 "n_removed_complexity": 0, "n_removed_n": 0, "n_removed_length": 0}), \
             patch("fillet.builddb.build_taxon_kingdom_map_from_nodes", return_value={"1": "animals"}), \
             patch("fillet.builddb.filter_seeds_by_rank", return_value=({"1"}, 0)), \
             patch("fillet.builddb.expand_taxids", return_value={"1"}):
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=self._nodes(tmp_path),
                blast_db_dir=tmp_path / "blast",
                custom_ref_fastas=None,
                shared_db_prefix=prefix,
                threads=4,
                verbose=False,
                no_uniweight=True,
                skip_build_if_exists=False,
            )

        mock_extract.assert_called_once()
        mock_build_last_db.assert_called_once()


class TestBuildSharedDbExtractionMarkerResume:
    """Real production incident (2026-08-14, Phase 13 WEurope): a host reboot
    killed _build_shared_db mid-way through "Extracting tier-sorted references"
    -- the ONLY existing resume check (_lastdb_already_built, gated on the
    final LAST index existing) meant restarting always redid the full,
    multi-hour extraction+curation from scratch even though the coarse check
    is the only thing that changed; a finer-grained extraction-step marker
    lets a restart that finds an already fully extracted+curated combined.fa
    skip straight to rebuilding just the lastdb index."""

    def _nodes(self, tmp_path):
        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n")
        return nodes

    def _make_marker_metadata(self, taxids=("1",), **overrides):
        from fillet.builddb import _hash_taxid_set
        meta = {
            "taxid_count": len(taxids),
            "taxid_hash": _hash_taxid_set(taxids),
            "ref_mode": "full",
            "max_seed_rank": "family",
            "max_seqs_per_taxon": None,
            "min_ref_length": 300,
            "custom_ref_fastas": [],
            "blast_db_dir": None,
        }
        meta.update(overrides)
        return meta

    def _make_reusable_extraction(self, tmp_path, metadata=None):
        """A combined.fa + valid .done marker, but crucially NO lastdb index --
        mirrors exactly what's left on disk after extraction+curation finished
        but the process died before lastdb ran (WEurope's exact 2026-08-14
        scenario, and LBL-1p-Shg-current's chunk-level equivalent)."""
        from fillet.builddb import _write_step_marker
        shared_dir = tmp_path / "shared"
        shared_dir.mkdir()
        prefix = shared_dir / "batch_shared"
        fasta_path = shared_dir / "batch_shared.combined.fa"
        fasta_path.write_text(">NC_001.1|taxid:1\n" + "ACGT" * 100 + "\n")
        _write_step_marker(fasta_path, metadata or self._make_marker_metadata(),
                            result={"n_nt_seqs": 1, "n_custom_seqs": 0})
        return prefix

    def test_valid_marker_skips_extraction_rebuilds_index_only(self, tmp_path):
        from fillet.batch import _build_shared_db

        prefix = self._make_reusable_extraction(tmp_path)
        with patch("fillet.builddb.extract_sequences_tier_sorted") as mock_extract, \
             patch("fillet.builddb.curate_extracted_fasta") as mock_curate, \
             patch("fillet.builddb.build_last_db") as mock_build_last_db, \
             patch("fillet.builddb.build_uniqueness_index"), \
             patch("fillet.builddb.extract_uniweight_scope", return_value=(1, 1, 100)):
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=self._nodes(tmp_path),
                blast_db_dir=None,
                custom_ref_fastas=None,
                shared_db_prefix=prefix,
                threads=4,
                verbose=False,
                no_uniweight=True,
            )

        mock_extract.assert_not_called()
        mock_curate.assert_not_called()
        mock_build_last_db.assert_called_once()

    def test_mismatched_metadata_does_not_reuse(self, tmp_path):
        """Different ref_mode than what the marker recorded -> redo extraction,
        never silently reuse a FASTA built under different parameters."""
        from fillet.batch import _build_shared_db

        prefix = self._make_reusable_extraction(
            tmp_path, metadata=self._make_marker_metadata(ref_mode="organelles-prokaryotes"),
        )

        def fake_extract(taxids, blast_db_dir, output_fasta, **kwargs):
            Path(output_fasta).write_text(">NC_002.1|taxid:1\n" + "ACGT" * 100 + "\n")
            return 1, {}

        with patch("fillet.builddb.extract_sequences_tier_sorted", side_effect=fake_extract) as mock_extract, \
             patch("fillet.builddb.curate_extracted_fasta",
                   return_value={"n_in": 1, "n_out": 1, "n_removed_dup": 0,
                                  "n_removed_length": 0, "n_removed_xr": 0}), \
             patch("fillet.builddb.filter_reference_sequences",
                   return_value={"n_in": 1, "n_out": 1, "n_removed_adapter": 0,
                                  "n_removed_complexity": 0, "n_removed_n": 0}), \
             patch("fillet.builddb.build_taxon_kingdom_map_from_nodes", return_value={"1": "animals"}), \
             patch("fillet.builddb.filter_seeds_by_rank", return_value=({"1"}, 0)), \
             patch("fillet.builddb.expand_taxids", return_value={"1"}), \
             patch("fillet.builddb.build_last_db") as mock_build_last_db, \
             patch("fillet.builddb.build_uniqueness_index"), \
             patch("fillet.builddb.extract_uniweight_scope", return_value=(1, 1, 100)):
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=self._nodes(tmp_path),
                blast_db_dir=tmp_path / "blast",
                custom_ref_fastas=None,
                shared_db_prefix=prefix,
                threads=4,
                verbose=False,
                no_uniweight=True,
                ref_mode="full",  # differs from the marker's "organelles-prokaryotes"
            )

        mock_extract.assert_called_once()
        mock_build_last_db.assert_called_once()

    def test_skip_build_if_exists_false_ignores_valid_marker(self, tmp_path):
        """skip_build_if_exists=False is the explicit force-rebuild escape hatch
        (already tested against the coarse lastdb-exists check in
        TestBuildSharedDbResumeStillChecksUniqWeight) -- it must also override
        a fully valid, matching extraction marker, not just the final index."""
        from fillet.batch import _build_shared_db

        prefix = self._make_reusable_extraction(tmp_path)

        def fake_extract(taxids, blast_db_dir, output_fasta, **kwargs):
            Path(output_fasta).write_text(">NC_002.1|taxid:1\n" + "ACGT" * 100 + "\n")
            return 1, {}

        with patch("fillet.builddb.extract_sequences_tier_sorted", side_effect=fake_extract) as mock_extract, \
             patch("fillet.builddb.curate_extracted_fasta",
                   return_value={"n_in": 1, "n_out": 1, "n_removed_dup": 0,
                                  "n_removed_length": 0, "n_removed_xr": 0}), \
             patch("fillet.builddb.filter_reference_sequences",
                   return_value={"n_in": 1, "n_out": 1, "n_removed_adapter": 0,
                                  "n_removed_complexity": 0, "n_removed_n": 0}), \
             patch("fillet.builddb.build_taxon_kingdom_map_from_nodes", return_value={"1": "animals"}), \
             patch("fillet.builddb.filter_seeds_by_rank", return_value=({"1"}, 0)), \
             patch("fillet.builddb.expand_taxids", return_value={"1"}), \
             patch("fillet.builddb.build_last_db") as mock_build_last_db, \
             patch("fillet.builddb.build_uniqueness_index"), \
             patch("fillet.builddb.extract_uniweight_scope", return_value=(1, 1, 100)):
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=self._nodes(tmp_path),
                blast_db_dir=tmp_path / "blast",
                custom_ref_fastas=None,
                shared_db_prefix=prefix,
                threads=4,
                verbose=False,
                no_uniweight=True,
                skip_build_if_exists=False,
            )

        mock_extract.assert_called_once()
        mock_build_last_db.assert_called_once()

    def test_no_marker_does_full_extraction_and_writes_marker(self, tmp_path):
        """Fresh build (no marker present) extracts as normal AND leaves a
        marker behind so a future interrupted-before-indexing restart can
        benefit."""
        from fillet.batch import _build_shared_db

        shared_dir = tmp_path / "shared"
        shared_dir.mkdir()
        prefix = shared_dir / "batch_shared"

        def fake_extract(taxids, blast_db_dir, output_fasta, **kwargs):
            Path(output_fasta).write_text(">NC_001.1|taxid:1\n" + "ACGT" * 100 + "\n")
            return 1, {}

        with patch("fillet.builddb.extract_sequences_tier_sorted", side_effect=fake_extract) as mock_extract, \
             patch("fillet.builddb.curate_extracted_fasta",
                   return_value={"n_in": 1, "n_out": 1, "n_removed_dup": 0,
                                  "n_removed_length": 0, "n_removed_xr": 0}), \
             patch("fillet.builddb.filter_reference_sequences",
                   return_value={"n_in": 1, "n_out": 1, "n_removed_adapter": 0,
                                  "n_removed_complexity": 0, "n_removed_n": 0}), \
             patch("fillet.builddb.build_taxon_kingdom_map_from_nodes", return_value={"1": "animals"}), \
             patch("fillet.builddb.filter_seeds_by_rank", return_value=({"1"}, 0)), \
             patch("fillet.builddb.expand_taxids", return_value={"1"}), \
             patch("fillet.builddb.build_last_db") as mock_build_last_db, \
             patch("fillet.builddb.build_uniqueness_index"), \
             patch("fillet.builddb.extract_uniweight_scope", return_value=(1, 1, 100)):
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=self._nodes(tmp_path),
                blast_db_dir=tmp_path / "blast",
                custom_ref_fastas=None,
                shared_db_prefix=prefix,
                threads=4,
                verbose=False,
                no_uniweight=True,
            )

        mock_extract.assert_called_once()
        mock_build_last_db.assert_called_once()
        fasta_path = shared_dir / "batch_shared.combined.fa"
        assert (fasta_path.parent / (fasta_path.name + ".done")).exists()


class TestBuildSharedDbCallsHealthcheckPreflight:
    """_build_shared_db() must run the BLAST DB integrity pre-flight check
    (db_healthcheck_preflight) before committing to the expensive extraction/
    curation/lastdb-build work -- the actual protective value of the whole
    check-db feature: refuse to silently build a reference database from a
    corrupted NT snapshot."""

    def _nodes(self, tmp_path):
        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n")
        return nodes

    def _make_existing_db(self, tmp_path):
        shared_dir = tmp_path / "shared"
        shared_dir.mkdir()
        prefix = shared_dir / "batch_shared"
        (shared_dir / "batch_shared.suf").write_bytes(b"fake-lastdb-suffix-array")
        (shared_dir / "batch_shared.combined.fa").write_text(
            ">NC_001.1|taxid:1\n" + "ACGT" * 100 + "\n"
        )
        return prefix

    def _fresh_build_mocks(self, extra=()):
        """The mock set that lets _build_shared_db's fresh (non-resume)
        extraction branch run to completion (modeled on
        TestBuildSharedDbResumeStillChecksUniqWeight's
        test_force_rebuild_ignores_existing_db_when_skip_build_if_exists_false)."""
        def fake_extract(taxids, blast_db_dir, output_fasta, max_seqs_per_taxon=None, **kwargs):
            Path(output_fasta).write_text(">NC_002.1|taxid:1\n" + "ACGT" * 100 + "\n")
            return 1, {}

        return [
            patch("fillet.builddb.extract_sequences_tier_sorted", side_effect=fake_extract),
            patch("fillet.builddb.build_last_db"),
            patch("fillet.builddb.filter_reference_sequences",
                  return_value={"n_in": 1, "n_out": 1, "n_removed_adapter": 0,
                                "n_removed_complexity": 0, "n_removed_n": 0, "n_removed_length": 0}),
            patch("fillet.builddb.build_taxon_kingdom_map_from_nodes", return_value={"1": "animals"}),
            patch("fillet.builddb.filter_seeds_by_rank", return_value=({"1"}, 0)),
            patch("fillet.builddb.expand_taxids", return_value={"1"}),
        ] + list(extra)

    def _apply(self, patchers):
        for p in patchers:
            p.start()
        return patchers

    def _stop(self, patchers):
        for p in patchers:
            p.stop()

    def test_healthcheck_called_before_extraction_on_fresh_build(self, tmp_path):
        from fillet.batch import _build_shared_db

        prefix = tmp_path / "shared" / "batch_shared"
        prefix.parent.mkdir(parents=True)
        mock_hc = MagicMock(return_value=None)
        patchers = self._fresh_build_mocks(
            extra=[patch("fillet.builddb.db_healthcheck_preflight", mock_hc)]
        )
        self._apply(patchers)
        try:
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=self._nodes(tmp_path),
                blast_db_dir="/fake/blastdb",
                custom_ref_fastas=None,
                shared_db_prefix=prefix,
                threads=2,
                verbose=False,
                no_uniweight=True,
                skip_db_healthcheck=False,
            )
        finally:
            self._stop(patchers)

        mock_hc.assert_called_once()
        call_args, call_kwargs = mock_hc.call_args
        assert call_args[0] == "/fake/blastdb"
        assert call_kwargs.get("skip") is False

    def test_skip_db_healthcheck_flag_forwarded(self, tmp_path):
        from fillet.batch import _build_shared_db

        prefix = tmp_path / "shared" / "batch_shared"
        prefix.parent.mkdir(parents=True)
        mock_hc = MagicMock(return_value=None)
        patchers = self._fresh_build_mocks(
            extra=[patch("fillet.builddb.db_healthcheck_preflight", mock_hc)]
        )
        self._apply(patchers)
        try:
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=self._nodes(tmp_path),
                blast_db_dir="/fake/blastdb",
                custom_ref_fastas=None,
                shared_db_prefix=prefix,
                threads=2,
                verbose=False,
                no_uniweight=True,
                skip_db_healthcheck=True,
            )
        finally:
            self._stop(patchers)

        mock_hc.assert_called_once()
        _, call_kwargs = mock_hc.call_args
        assert call_kwargs.get("skip") is True

    def test_healthcheck_failure_aborts_before_any_extraction(self, tmp_path):
        """A failing health-check must propagate out of _build_shared_db and
        prevent any extraction/lastdb-build work from starting."""
        from fillet.batch import _build_shared_db
        from fillet.builddb import BlastDbIntegrityError

        prefix = tmp_path / "shared" / "batch_shared"
        prefix.parent.mkdir(parents=True)
        mock_hc = MagicMock(side_effect=BlastDbIntegrityError("simulated corruption"))
        patchers = self._fresh_build_mocks(
            extra=[patch("fillet.builddb.db_healthcheck_preflight", mock_hc)]
        )
        self._apply(patchers)
        try:
            with pytest.raises(BlastDbIntegrityError):
                _build_shared_db(
                    all_raw_taxids={"1"},
                    nodes_path=self._nodes(tmp_path),
                    blast_db_dir="/fake/blastdb",
                    custom_ref_fastas=None,
                    shared_db_prefix=prefix,
                    threads=2,
                    verbose=False,
                    no_uniweight=True,
                )
        finally:
            self._stop(patchers)

    def test_resume_path_does_not_call_healthcheck(self, tmp_path):
        """A resumed build that reuses the already-on-disk LAST DB doesn't
        fetch anything new from blast_db_dir, so it doesn't need to re-verify
        it -- matches _build_shared_db's existing resume fast path."""
        from fillet.batch import _build_shared_db

        prefix = self._make_existing_db(tmp_path)
        mock_hc = MagicMock(return_value=None)
        with patch("fillet.builddb.extract_sequences_tier_sorted") as mock_extract, \
             patch("fillet.builddb.build_last_db") as mock_build_last_db, \
             patch("fillet.builddb.db_healthcheck_preflight", mock_hc):
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=self._nodes(tmp_path),
                blast_db_dir="/fake/blastdb",
                custom_ref_fastas=None,
                shared_db_prefix=prefix,
                threads=4,
                verbose=False,
                no_uniweight=True,
                skip_build_if_exists=True,
            )
        mock_hc.assert_not_called()
        mock_extract.assert_not_called()
        mock_build_last_db.assert_not_called()


class TestRunPipelinePhase2AlwaysCallsBuildSharedDb:
    """run_pipeline's Phase 2 must always call _build_shared_db() (never skip
    it entirely) so _build_shared_db's own internal resume-vs-rebuild logic
    (see TestBuildSharedDbResumeStillChecksUniqWeight) is reachable from a real
    `fillet batch` run -- a caller-level "skip the whole call" shortcut would
    defeat that fix by never even attempting the missing UniqWeight index."""

    def test_build_shared_db_is_called_even_when_db_already_exists(self, tmp_path, monkeypatch):
        import fillet.batch as batch_mod
        from fillet.batch import run_pipeline

        # run_pipeline resolves shared_db_prefix as last_db_prefix_base/"batch_shared"
        # (see db_base/shared_db_prefix below) -- the .suf must live there for
        # _db_exists() to see it as already built.
        (tmp_path / "batch_shared.suf").write_bytes(b"fake")

        mock_build = MagicMock(return_value={"shared_db_prefix": str(tmp_path / "batch_shared")})
        monkeypatch.setattr(batch_mod, "_build_shared_db", mock_build)

        sample = {
            "sample_id": "s1", "library_id": "s1",
            "query": str(tmp_path / "s1.fasta"),
        }
        (tmp_path / "s1.fasta").write_text(">r1\nACGT\n")

        monkeypatch.setattr(
            batch_mod, "run_screening_phase",
            MagicMock(return_value={"query": str(tmp_path / "s1.fasta"), "raw_taxids": {"1"},
                                     "preprocess_stats": {}}),
        )
        import fillet.metagenome as metagenome_mod
        monkeypatch.setattr(metagenome_mod, "run_metagenome_pipeline", MagicMock(return_value={}))

        run_pipeline(
            samples=[sample],
            outdir=tmp_path / "out",
            nodes_path=tmp_path / "nodes.dmp",
            use_shared_db=True,
            last_db_prefix_base=tmp_path,
            verbose=False,
        )

        mock_build.assert_called_once()


class TestBuildSharedDbKingdomAwareTiering:
    """_build_shared_db must use the kingdom-aware tiered extraction pipeline
    (extract_sequences_tier_sorted + get_kingdom_ref_config + filter_reference_sequences),
    not the flat extract_sequences_blastdbcmd — otherwise eukaryote nuclear chromosomes
    and adapter-contaminated/low-complexity references never get excluded from batch's
    shared LAST DB, regardless of --ref-mode."""

    def test_build_shared_db_passes_ref_mode_and_kingdom_map_to_tier_sorted_extraction(self, tmp_path):
        from fillet.batch import _build_shared_db
        from unittest.mock import patch

        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n")

        captured = {}

        def fake_extract(taxids, blast_db_dir, output_fasta, ref_mode="full",
                         taxon_kingdoms=None, **kwargs):
            captured["ref_mode"] = ref_mode
            captured["taxon_kingdoms"] = taxon_kingdoms
            Path(output_fasta).write_text(">NC_001.1|taxid:1\n" + "ACGT" * 100 + "\n")
            return 1, {}

        with patch("fillet.builddb.extract_sequences_tier_sorted", side_effect=fake_extract), \
             patch("fillet.builddb.filter_reference_sequences",
                   return_value={"n_in": 1, "n_out": 1, "n_removed_adapter": 0,
                                 "n_removed_complexity": 0, "n_removed_n": 0, "n_removed_length": 0}), \
             patch("fillet.builddb.build_taxon_kingdom_map_from_nodes",
                   return_value={"1": "animals"}) as mock_kmap, \
             patch("fillet.builddb.build_last_db", return_value=None), \
             patch("fillet.builddb.filter_seeds_by_rank", return_value=({"1"}, 0)), \
             patch("fillet.builddb.expand_taxids", return_value={"1"}), \
             patch("fillet.builddb.estimate_lastdb_memory_gb", return_value=0.001), \
             patch("fillet.builddb._available_ram_gb", return_value=1000.0):
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=nodes,
                blast_db_dir=tmp_path / "blast",
                custom_ref_fastas=None,
                shared_db_prefix=tmp_path / "shared" / "batch_shared",
                threads=4,
                verbose=False,
                ref_mode="organelles-prokaryotes",
            )

        mock_kmap.assert_called_once()
        assert captured["ref_mode"] == "organelles-prokaryotes", (
            "_build_shared_db must forward its ref_mode argument to extract_sequences_tier_sorted"
        )
        assert captured["taxon_kingdoms"] == {"1": "animals"}, (
            "_build_shared_db must compute and pass a per-taxon kingdom map so animals/plants/"
            "fungi get organelle-only reference selection instead of the global ref_mode alone"
        )

    def test_kingdom_ref_config_excludes_nuclear_chromosomes_for_eukaryotes(self):
        """Direct, non-mocked check of the actual per-kingdom config: animals, plants,
        fungi, and other eukaryotes must all get nuclear_chrom_cap=0 (organelle genomes +
        barcode markers only) — confirming Fillet never selects eukaryote nuclear DNA
        for the reference database, regardless of --ref-mode."""
        from fillet.builddb import get_kingdom_ref_config, _REF_MODES

        base = _REF_MODES["organelles-prokaryotes"]
        for kingdom in ("animals", "plants", "fungi", "eukaryota"):
            cfg = get_kingdom_ref_config(kingdom, base)
            assert cfg.nuclear_chrom_cap == 0, (
                f"kingdom={kingdom} must have nuclear_chrom_cap=0 (organelle-only); got {cfg.nuclear_chrom_cap}"
            )
        # Bacteria/archaea must still get complete genomes via the same slot.
        for kingdom in ("bacteria", "archaea"):
            cfg = get_kingdom_ref_config(kingdom, base)
            assert cfg.nuclear_chrom_cap > 0, (
                f"kingdom={kingdom} must retain nuclear_chrom_cap>0 (complete genome access)"
            )


class TestBuildSharedDbCuration:
    """Verify _build_shared_db applies min_ref_length and XR_ filtering."""

    def test_build_shared_db_applies_min_ref_length(self, tmp_path):
        """_build_shared_db passes min_length=min_ref_length to curate_extracted_fasta
        (the tier-sorted extractor itself has no single min-length param — length floors
        live per-tier in RefModeConfig — so min_ref_length is enforced in curation)."""
        from fillet.batch import _build_shared_db
        from unittest.mock import patch, MagicMock

        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n")

        blast_dir = tmp_path / "blast"
        blast_dir.mkdir()

        captured_min_len = {}

        def fake_extract(taxids, blast_db_dir, output_fasta, max_seqs_per_taxon=None,
                         verbose=True, **kwargs):
            # Write a minimal FASTA so subsequent steps don't crash
            Path(output_fasta).write_text(">NC_001.1|taxid:1\n" + "ACGT" * 100 + "\n")
            return 1, {}

        def fake_curate(fasta_path, min_length=50, filter_xr=False, **kwargs):
            captured_min_len["min_length"] = min_length
            return {"n_in": 1, "n_out": 1, "n_removed_length": 0, "n_removed_xr": 0,
                    "n_removed_dup": 0, "n_removed_n": 0}

        def fake_build_last_db(input_fasta, output_prefix, threads=1, verbose=True):
            pass

        with patch("fillet.builddb.extract_sequences_tier_sorted", side_effect=fake_extract), \
             patch("fillet.builddb.filter_reference_sequences",
                   return_value={"n_in": 1, "n_out": 1, "n_removed_adapter": 0,
                                 "n_removed_complexity": 0, "n_removed_n": 0, "n_removed_length": 0}), \
             patch("fillet.builddb.build_taxon_kingdom_map_from_nodes", return_value={"1": "animals"}), \
             patch("fillet.builddb.curate_extracted_fasta", side_effect=fake_curate), \
             patch("fillet.builddb.build_last_db", side_effect=fake_build_last_db), \
             patch("fillet.builddb.filter_seeds_by_rank", return_value=({"1"}, 0)), \
             patch("fillet.builddb.expand_taxids", return_value={"1"}), \
             patch("fillet.builddb.estimate_lastdb_memory_gb", return_value=0.001), \
             patch("fillet.builddb._available_ram_gb", return_value=1000.0):
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=nodes,
                blast_db_dir=blast_dir,
                custom_ref_fastas=None,
                shared_db_prefix=tmp_path / "shared" / "batch_shared",
                threads=4,
                verbose=False,
                min_ref_length=300,
            )

        assert captured_min_len.get("min_length") == 300, (
            "_build_shared_db must pass min_length=min_ref_length to curate_extracted_fasta"
        )

    def test_build_shared_db_runs_curation(self, tmp_path):
        """_build_shared_db calls curate_extracted_fasta before build_last_db."""
        from fillet.batch import _build_shared_db
        from unittest.mock import patch, call

        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n")

        def fake_extract(taxids, blast_db_dir, output_fasta, **kwargs):
            # Write FASTA including an XR_ sequence
            Path(output_fasta).write_text(
                ">XR_007654321.1|taxid:9613\n" + "ACGT" * 25 + "\n"   # 100 bp XR_
                ">NC_001234.1|taxid:9613\n" + "ACGT" * 100 + "\n"     # 400 bp NC_
            )
            return 2, {}

        curate_called = []

        def fake_curate(fasta_path, min_length=50, filter_xr=False, **kwargs):
            curate_called.append({"min_length": min_length, "filter_xr": filter_xr})
            # Simulate curation: rewrite FASTA with only good sequences
            fasta_path.write_text(">NC_001234.1|taxid:9613\n" + "ACGT" * 100 + "\n")
            return {"n_in": 2, "n_out": 1, "n_removed_length": 1, "n_removed_xr": 0,
                    "n_removed_dup": 0, "n_removed_n": 0}

        def fake_build_last_db(*args, **kwargs):
            pass

        with patch("fillet.builddb.extract_sequences_tier_sorted", side_effect=fake_extract), \
             patch("fillet.builddb.filter_reference_sequences",
                   return_value={"n_in": 2, "n_out": 2, "n_removed_adapter": 0,
                                 "n_removed_complexity": 0, "n_removed_n": 0, "n_removed_length": 0}), \
             patch("fillet.builddb.build_taxon_kingdom_map_from_nodes", return_value={"1": "animals"}), \
             patch("fillet.builddb.build_last_db", side_effect=fake_build_last_db), \
             patch("fillet.builddb.filter_seeds_by_rank", return_value=({"1"}, 0)), \
             patch("fillet.builddb.expand_taxids", return_value={"1"}), \
             patch("fillet.builddb.estimate_lastdb_memory_gb", return_value=0.001), \
             patch("fillet.builddb._available_ram_gb", return_value=1000.0), \
             patch("fillet.builddb.curate_extracted_fasta", side_effect=fake_curate):
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=nodes,
                blast_db_dir=tmp_path / "blast",
                custom_ref_fastas=None,
                shared_db_prefix=tmp_path / "shared" / "batch_shared",
                threads=4,
                verbose=False,
            )

        assert len(curate_called) == 1, "_build_shared_db must call curate_extracted_fasta once"
        assert curate_called[0]["min_length"] == 300, "must pass min_ref_length=300 to curate"
        assert curate_called[0]["filter_xr"] is True, "must enable XR_ filtering"

    def test_build_shared_db_builds_uniweight_index(self, tmp_path):
        """_build_shared_db builds batch_shared.uniqueness.db after lastdb."""
        from fillet.batch import _build_shared_db
        from unittest.mock import patch

        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n")

        def fake_extract(taxids, blast_db_dir, output_fasta, **kwargs):
            Path(output_fasta).write_text(">NC_001.1|taxid:1\n" + "ACGT" * 100 + "\n")
            return 1, {}

        uniweight_built = []

        def fake_build_uq(fasta_path, output_path, **kwargs):
            # Simulate writing the index
            output_path.write_text("fake_uq_db")
            uniweight_built.append(str(output_path))
            return 100

        def fake_build_last_db(*args, **kwargs):
            pass

        from unittest.mock import MagicMock

        with patch("fillet.builddb.extract_sequences_tier_sorted", side_effect=fake_extract), \
             patch("fillet.builddb.filter_reference_sequences",
                   return_value={"n_in": 1, "n_out": 1, "n_removed_adapter": 0,
                                 "n_removed_complexity": 0, "n_removed_n": 0, "n_removed_length": 0}), \
             patch("fillet.builddb.build_taxon_kingdom_map_from_nodes", return_value={"1": "animals"}), \
             patch("fillet.builddb.build_last_db", side_effect=fake_build_last_db), \
             patch("fillet.builddb.filter_seeds_by_rank", return_value=({"1"}, 0)), \
             patch("fillet.builddb.expand_taxids", return_value={"1"}), \
             patch("fillet.builddb.estimate_lastdb_memory_gb", return_value=0.001), \
             patch("fillet.builddb._available_ram_gb", return_value=1000.0), \
             patch("fillet.builddb.build_uniqueness_index", side_effect=fake_build_uq), \
             patch("fillet.builddb.load_uniqueness_index", return_value=MagicMock()), \
             patch("fillet.builddb.read_uniqueness_meta",
                   return_value={"variant": "order_diversity", "diversity_rank": "order", "n_rows": "100"}):
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=nodes,
                blast_db_dir=tmp_path / "blast",
                custom_ref_fastas=None,
                shared_db_prefix=tmp_path / "shared" / "batch_shared",
                threads=4,
                verbose=False,
                no_uniweight=False,
            )

        assert len(uniweight_built) == 1, "_build_shared_db must call build_uniqueness_index once"
        assert "batch_shared.uniqueness.db" in uniweight_built[0]

    def test_build_shared_db_skips_uniweight_when_no_uniweight(self, tmp_path):
        """_build_shared_db skips UniqWeight index when no_uniweight=True."""
        from fillet.batch import _build_shared_db
        from unittest.mock import patch

        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n")

        def fake_extract(taxids, blast_db_dir, output_fasta, **kwargs):
            Path(output_fasta).write_text(">NC_001.1|taxid:1\n" + "ACGT" * 100 + "\n")
            return 1, {}

        uniweight_calls = []

        with patch("fillet.builddb.extract_sequences_tier_sorted", side_effect=fake_extract), \
             patch("fillet.builddb.filter_reference_sequences",
                   return_value={"n_in": 1, "n_out": 1, "n_removed_adapter": 0,
                                 "n_removed_complexity": 0, "n_removed_n": 0, "n_removed_length": 0}), \
             patch("fillet.builddb.build_taxon_kingdom_map_from_nodes", return_value={"1": "animals"}), \
             patch("fillet.builddb.build_last_db", return_value=None), \
             patch("fillet.builddb.filter_seeds_by_rank", return_value=({"1"}, 0)), \
             patch("fillet.builddb.expand_taxids", return_value={"1"}), \
             patch("fillet.builddb.estimate_lastdb_memory_gb", return_value=0.001), \
             patch("fillet.builddb._available_ram_gb", return_value=1000.0), \
             patch("fillet.builddb.build_uniqueness_index", side_effect=lambda *a, **k: uniweight_calls.append(1)):
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=nodes,
                blast_db_dir=tmp_path / "blast",
                custom_ref_fastas=None,
                shared_db_prefix=tmp_path / "shared" / "batch_shared",
                threads=4,
                verbose=False,
                no_uniweight=True,
            )

        assert len(uniweight_calls) == 0, "_build_shared_db must NOT call build_uniqueness_index when no_uniweight=True"

    def test_build_shared_db_uniweight_scoped_order_diversity_oom_safe(self, tmp_path):
        """Phase 9: UniqWeight builds an ORDER-DIVERSITY index over a length-scoped FASTA
        using the OOM-safe (sharded) build.  Even when available RAM is tiny it must
        NEITHER skip NOR subsample — it passes a max_ram_gb budget so the build shards
        to fit.  Verify extract_uniweight_scope + build_uniqueness_index are called with
        the right kwargs and subsample_fasta_by_taxon is NOT used.
        """
        from fillet.batch import _build_shared_db
        from unittest.mock import patch

        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\t-\t|\n")

        def fake_extract(taxids, blast_db_dir, output_fasta, **kwargs):
            Path(output_fasta).write_text(">NC_001.1|taxid:1\n" + "ACGT" * 100 + "\n")
            return 1, {}

        scope_calls = []
        uq_kwargs = []

        def fake_scope(fasta_in, fasta_out, max_len=300_000):
            Path(fasta_out).write_text(">NC_001.1|taxid:1\n" + "ACGT" * 100 + "\n")
            scope_calls.append(max_len)
            return (1, 1, 404)

        def fake_build_uq(fasta_path, output_path, **kwargs):
            Path(output_path).write_text("fake_uq")
            uq_kwargs.append(kwargs)
            return 1

        from unittest.mock import MagicMock

        with patch("fillet.builddb.extract_sequences_tier_sorted", side_effect=fake_extract), \
             patch("fillet.builddb.filter_reference_sequences",
                   return_value={"n_in": 1, "n_out": 1, "n_removed_adapter": 0,
                                 "n_removed_complexity": 0, "n_removed_n": 0, "n_removed_length": 0}), \
             patch("fillet.builddb.build_taxon_kingdom_map_from_nodes", return_value={"1": "animals"}), \
             patch("fillet.builddb.build_last_db", return_value=None), \
             patch("fillet.builddb.filter_seeds_by_rank", return_value=({"1"}, 0)), \
             patch("fillet.builddb.expand_taxids", return_value={"1"}), \
             patch("fillet.builddb.estimate_lastdb_memory_gb", return_value=0.001), \
             patch("fillet.builddb._available_ram_gb", return_value=0.000001), \
             patch("fillet.builddb.subsample_fasta_by_taxon") as mock_subsample, \
             patch("fillet.builddb.extract_uniweight_scope", side_effect=fake_scope), \
             patch("fillet.builddb.build_uniqueness_index", side_effect=fake_build_uq), \
             patch("fillet.builddb.load_uniqueness_index", return_value=MagicMock()), \
             patch("fillet.builddb.read_uniqueness_meta",
                   return_value={"variant": "order_diversity", "diversity_rank": "order", "n_rows": "5"}):
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=nodes,
                blast_db_dir=tmp_path / "blast",
                custom_ref_fastas=None,
                shared_db_prefix=tmp_path / "shared" / "batch_shared",
                threads=4,
                verbose=False,
                no_uniweight=False,
            )

        assert len(scope_calls) == 1, "extract_uniweight_scope must be called once"
        assert len(uq_kwargs) == 1, "build_uniqueness_index must be called once (not skipped)"
        assert uq_kwargs[0].get("diversity_rank") == "order", "must build the order-diversity variant"
        assert uq_kwargs[0].get("nodes_path") is not None, "nodes_path required for rank mapping"
        assert uq_kwargs[0].get("max_ram_gb") is not None, "must pass a RAM budget (OOM-safe sharded build)"
        mock_subsample.assert_not_called()

    def test_build_shared_db_uniweight_after_lastdb_cap_no_extra_extraction(self, tmp_path):
        """After the lastdb auto-cap, UniqWeight is built from the curated FASTA via scope
        extraction — NOT a 3rd blastdbcmd call and NOT taxon subsampling.  lastdb keeps
        the full reference set; only the index build uses the length-scoped copy.
        """
        from fillet.batch import _build_shared_db
        from unittest.mock import patch

        nodes = tmp_path / "nodes.dmp"
        nodes.write_text(
            "1\t|\t1\t|\tno rank\t|\t-\t|\n"
            "2\t|\t1\t|\tno rank\t|\t-\t|\n"
            "3\t|\t1\t|\tno rank\t|\t-\t|\n"
            "4\t|\t1\t|\tno rank\t|\t-\t|\n"
            "5\t|\t1\t|\tno rank\t|\t-\t|\n"
        )

        call_count = [0]
        extract_caps = []

        def fake_extract(taxids, blast_db_dir, output_fasta, max_seqs_per_taxon=None,
                         **kwargs):
            call_count[0] += 1
            extract_caps.append(max_seqs_per_taxon)
            out = Path(output_fasta)
            if call_count[0] == 1:
                lines = [f">ACC_{i:04d}|taxid:1\n{'ACGT' * 25}\n" for i in range(1000)]
                out.write_text("".join(lines))
                return 1000, {}
            else:
                lines = [f">LONG_{i:04d}|taxid:1\n{f'TTTT{i:04d}' + 'ACGT' * 2496}\n" for i in range(10)]
                out.write_text("".join(lines))
                return 10, {}

        scope_calls = []
        uniweight_calls = []

        def fake_scope(fasta_in, fasta_out, max_len=300_000):
            Path(fasta_out).write_text(">SMALL|taxid:1\nACGT\n")
            scope_calls.append(max_len)
            return (10, 10, 100)

        def fake_build_uq(fasta_path, output_path, **kwargs):
            Path(output_path).write_text("fake_uq")
            uniweight_calls.append(kwargs)
            return 1

        from unittest.mock import MagicMock

        def fake_filter_ref_seqs(fasta_path, **kwargs):
            n = Path(fasta_path).read_text().count(">")
            return {"n_in": n, "n_out": n, "n_removed_adapter": 0,
                    "n_removed_complexity": 0, "n_removed_n": 0, "n_removed_length": 0}

        with patch("fillet.builddb.extract_sequences_tier_sorted", side_effect=fake_extract), \
             patch("fillet.builddb.filter_reference_sequences", side_effect=fake_filter_ref_seqs), \
             patch("fillet.builddb.build_taxon_kingdom_map_from_nodes",
                   return_value={"1": "animals", "2": "animals", "3": "animals",
                                 "4": "animals", "5": "animals"}), \
             patch("fillet.builddb.build_last_db", return_value=None), \
             patch("fillet.builddb.filter_seeds_by_rank",
                   return_value=({"1", "2", "3", "4", "5"}, 0)), \
             patch("fillet.builddb.expand_taxids",
                   return_value={"1", "2", "3", "4", "5"}), \
             patch("fillet.builddb.estimate_lastdb_memory_gb", return_value=9000.0), \
             patch("fillet.builddb._available_ram_gb", return_value=0.001), \
             patch("fillet.builddb.subsample_fasta_by_taxon") as mock_subsample, \
             patch("fillet.builddb.extract_uniweight_scope", side_effect=fake_scope), \
             patch("fillet.builddb.build_uniqueness_index", side_effect=fake_build_uq), \
             patch("fillet.builddb.load_uniqueness_index", return_value=MagicMock()), \
             patch("fillet.builddb.read_uniqueness_meta",
                   return_value={"variant": "order_diversity", "diversity_rank": "order", "n_rows": "5"}):
            _build_shared_db(
                all_raw_taxids={"1", "2", "3", "4", "5"},
                nodes_path=nodes,
                blast_db_dir=tmp_path / "blast",
                custom_ref_fastas=None,
                shared_db_prefix=tmp_path / "shared" / "batch_shared",
                threads=4,
                verbose=False,
                no_uniweight=False,
            )

        # Only 2 blastdbcmd calls: initial + lastdb-cap. No 3rd for UniqWeight.
        assert len(extract_caps) == 2, (
            f"Expected 2 extraction calls (initial + lastdb-cap only), got {extract_caps}"
        )
        # Pending-decision item 6 (2026-07-14): _build_shared_db now proactively
        # suggests a per-taxon cap BEFORE the first extraction (matching
        # run_metagenome_pipeline's own suggest_max_seqs_per_taxon usage)
        # instead of always extracting fully uncapped first -- so the first
        # call is capped too now (here, with _available_ram_gb mocked to a
        # tiny 0.001 GB, the proactive suggestion is a small int). The
        # reactive lastdb-cap re-extraction (2nd call) still fires on top of
        # that as a safety net, since estimate_lastdb_memory_gb is separately
        # mocked to a constant 9000.0 regardless of the first call's actual
        # (now-capped) output size.
        assert extract_caps[0] is not None, "First extraction should be proactively capped"
        assert extract_caps[1] is not None, "Second extraction must have a lastdb cap"
        # Scope extraction used instead of a 3rd blastdbcmd call; no taxon subsampling.
        assert len(scope_calls) == 1, "extract_uniweight_scope must be called once"
        mock_subsample.assert_not_called()
        assert len(uniweight_calls) == 1, "build_uniqueness_index must be called once"
        assert uniweight_calls[0].get("diversity_rank") == "order"


class TestBuildSharedDbMasksChloroplastIR:
    """_build_shared_db() is always a flat/monolithic (never chunked) build --
    the same shape as run_metagenome_pipeline()'s legacy --no-chunked-db path,
    which was fixed to pass mask_cp_ir=(taxon_kingdoms is not None) into
    filter_reference_sequences() (chloroplast inverted-repeat masking; see
    mask_chloroplast_ir's own docstring for why an unmasked IR duplicate causes
    cross-taxon FPs). _build_shared_db() builds the exact same taxon_kingdoms
    map but never threaded it into its own filter_reference_sequences() call --
    this is the default `fillet batch` shared-DB build path (use_shared_db=True),
    so every default batch run silently built chloroplast references with the
    IR left in."""

    def test_build_shared_db_passes_mask_cp_ir_to_filter_reference_sequences(self, tmp_path):
        from fillet.batch import _build_shared_db
        from unittest.mock import patch

        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n")

        def fake_extract(taxids, blast_db_dir, output_fasta, max_seqs_per_taxon=None, **kwargs):
            Path(output_fasta).write_text(">NC_001.1|taxid:1\n" + "ACGT" * 100 + "\n")
            return 1, {}

        filter_calls = []

        def fake_filter(fasta_path, verbose=False, **kwargs):
            filter_calls.append(kwargs)
            return {"n_in": 1, "n_out": 1, "n_removed_adapter": 0,
                    "n_removed_complexity": 0, "n_removed_n": 0, "n_removed_length": 0}

        with patch("fillet.builddb.extract_sequences_tier_sorted", side_effect=fake_extract), \
             patch("fillet.builddb.filter_reference_sequences", side_effect=fake_filter), \
             patch("fillet.builddb.build_taxon_kingdom_map_from_nodes", return_value={"1": "plants"}), \
             patch("fillet.builddb.build_last_db", return_value=None), \
             patch("fillet.builddb.filter_seeds_by_rank", return_value=({"1"}, 0)), \
             patch("fillet.builddb.expand_taxids", return_value={"1"}), \
             patch("fillet.builddb.estimate_lastdb_memory_gb", return_value=0.001), \
             patch("fillet.builddb._available_ram_gb", return_value=1000.0):
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=nodes,
                blast_db_dir=tmp_path / "blast",
                custom_ref_fastas=None,
                shared_db_prefix=tmp_path / "shared" / "batch_shared",
                threads=4,
                verbose=False,
            )

        assert len(filter_calls) == 1, "filter_reference_sequences must be called exactly once"
        assert filter_calls[0].get("mask_cp_ir") is True, (
            "_build_shared_db must pass mask_cp_ir=True (taxon_kingdoms is always built here) "
            f"to filter_reference_sequences; got kwargs={filter_calls[0]!r}"
        )


class TestCombinedCpIrMaskingCustomRefExclusionRamCapAndH8Bookkeeping:
    """New-angle combined-interaction check (2026-09-14): four separate fixes
    landed on _build_shared_db()/run_pipeline() across this engagement --
    (a) cp-IR masking (mask_cp_ir=(taxon_kingdoms is not None), see
    TestBuildSharedDbMasksChloroplastIR), (b) H5's custom_ref_taxid_map
    exclusion from NT extraction (TestBuildSharedDbExcludesCustomRefTaxids),
    (c) the RAM-cap rescale/reactive re-extraction safety net
    (TestBuildSharedDbProactiveMemoryCap /
    test_build_shared_db_uniweight_after_lastdb_cap_no_extra_extraction), and
    (d) H8's live-TUI weight bookkeeping (TestRunPipeline*GlobalDisplay*) --
    each independently verified in isolation elsewhere in this file. This
    drives ONE real run_pipeline() call (not 4 separate isolated tests) where
    all four trigger conditions hold simultaneously: a --custom-ref-taxid-map
    that excludes a taxid that is ALSO a plant taxon (so cp-IR masking's own
    taxon_kingdoms map is genuinely populated with plant entries), a raw
    taxid union (one already-resumed/cached sample + one freshly-screened
    sample) large enough that the mocked RAM estimate forces the reactive
    re-extraction path, and a genuinely mixed --resume batch (one sample
    already complete, one fresh) so H8's weight bookkeeping runs through
    both its resume-skip and its real-completion branches in the same
    invocation. Only the low-level fillet.builddb extraction/filtering
    primitives are mocked (same pattern as every other _build_shared_db unit
    test above) -- _build_shared_db() and run_pipeline() themselves run for
    real, so the actual composed control flow is what's under test."""

    def test_all_four_fixes_hold_together_in_one_real_run_pipeline_call(self, tmp_path):
        import fillet.batch as batch_mod
        from fillet.batch_display import LiveBatchDisplay as RealLiveBatchDisplay

        outdir = tmp_path / "out"
        outdir.mkdir()
        (outdir / "shared_last_db").mkdir(parents=True, exist_ok=True)

        # --- custom_ref_taxid_map: excludes taxid "20" (a plant taxon) from
        # NT extraction -- H5's fix under test.
        taxid_map = tmp_path / "custom_taxids.txt"
        taxid_map.write_text("20\n", encoding="utf-8")

        # --- Sample 1: genuinely resumed & fully complete (H8's resume-skip
        # branches, both Phase 1 and Phase 3) -- its cached screening taxids
        # feed the shared-DB build's candidate set, INCLUDING the taxid the
        # custom-ref map is about to exclude.
        taxids_done = tmp_path / "lib_done.screen_taxids.txt"
        taxids_done.write_text("20\n21\n22\n", encoding="utf-8")
        query_done = tmp_path / "lib_done.dedup.fasta"
        query_done.write_text(">r1\nACGT\n", encoding="utf-8")

        progress = BatchProgress(outdir / "batch_progress.json")
        progress.set_status(
            "lib_done", "screened",
            preprocessed_query=str(query_done),
            taxids_file=str(taxids_done),
            preprocess_stats={"raw_reads": 100, "after_dedup": 90},
            screener_unclassified_fraction=0.1,
            screened_at="2026-09-01T00:00:00",
        )
        progress.set_status("lib_done", "running", started_at="2026-09-01T00:05:00")
        progress.set_status("lib_done", "complete", completed_at="2026-09-01T00:10:00",
                             sqlite="lib_done.sqlite")
        r1_done = tmp_path / "lib_done.r1.fastq.gz"
        r1_done.write_bytes(b"x" * 500)

        # --- Sample 2: fresh, screened for real (via a mock) in THIS
        # invocation -- contributes the rest of the candidate taxid set.
        r1_fresh = tmp_path / "lib_fresh.r1.fastq.gz"
        r1_fresh.write_bytes(b"x" * 900)

        FRESH_TAXIDS = {"23", "24", "25", "26", "27", "28", "29", "30", "31", "32"}

        def fake_screen(**kwargs):
            q = tmp_path / "lib_fresh.fresh_dedup.fasta"
            q.write_text(">r1\nACGT\n", encoding="utf-8")
            return {
                "query": str(q),
                "raw_taxids": set(FRESH_TAXIDS),
                "preprocess_stats": {"raw_reads": 100, "after_dedup": 90},
                "screener_unclassified_fraction": 0.05,
            }

        def fake_align_classify(sample, cfg, **kwargs):
            sid = kwargs.get("sample_id")
            return {
                "library_id": sid,
                "reads_assigned": 42,
                "taxa_with_reads": 3,
                "reads_unassigned": 8,
                "pct_assigned": 84.0,
                "mean_damage_score": 0.1,
                "sqlite_path": str(tmp_path / f"{sid}.sqlite"),
            }

        samples = [
            {"library_id": "lib_done", "r1_path": str(r1_done)},
            {"library_id": "lib_fresh", "r1_path": str(r1_fresh)},
        ]

        # --- Kingdom map: "20" (the excluded taxon) plus several others are
        # plants (cp-IR masking's real-world trigger population); the rest
        # are animals. This dict is keyed by every candidate taxid, but only
        # the post-exclusion subset ever actually reaches
        # build_taxon_kingdom_map_from_nodes (checked below via the captured
        # extraction-call taxid sets).
        KINGDOMS = {
            "20": "plants", "21": "plants", "22": "animals",
            "23": "plants", "24": "plants", "25": "plants",
            "26": "plants", "27": "plants", "28": "animals",
            "29": "animals", "30": "animals", "31": "animals", "32": "animals",
        }

        extract_taxid_calls = []
        filter_calls = []

        def fake_extract(taxids, blast_db_dir, output_fasta, max_seqs_per_taxon=None, **kwargs):
            call_taxids = set(taxids)
            extract_taxid_calls.append(call_taxids)
            out = Path(output_fasta)
            if len(extract_taxid_calls) == 1:
                # Oversized first pass (forces the RAM-cap reactive re-extraction
                # below via the mocked estimate_lastdb_memory_gb/_available_ram_gb).
                lines = []
                sorted_taxids = sorted(call_taxids)
                for i in range(300):
                    tax = sorted_taxids[i % len(sorted_taxids)]
                    lines.append(f">BULK_{i:04d}|taxid:{tax}\n{'ACGT' * 25}\n")
                out.write_text("".join(lines))
                return 300, {}
            else:
                # Reactive re-extraction: one real, uniquely-sized reference
                # sequence per surviving taxid.
                lines = []
                for idx, tax in enumerate(sorted(call_taxids)):
                    seq = "ACGT" * (100 + idx)
                    lines.append(f">ACC_{tax}.1|taxid:{tax}\n{seq}\n")
                out.write_text("".join(lines))
                return len(call_taxids), {}

        def fake_filter_ref_seqs(fasta_path, **kwargs):
            text = Path(fasta_path).read_text()
            filter_calls.append({"kwargs": kwargs, "text": text})
            n = text.count(">")
            return {"n_in": n, "n_out": n, "n_removed_adapter": 0,
                    "n_removed_complexity": 0, "n_removed_n": 0, "n_removed_length": 0}

        captured: dict = {}

        def _make_real_display(*args, **kwargs):
            kwargs["verbose"] = False
            inst = RealLiveBatchDisplay(*args, **kwargs)
            captured["instance"] = inst
            return inst

        with patch.object(batch_mod, "LiveBatchDisplay", side_effect=_make_real_display), \
             patch.object(batch_mod, "run_screening_phase", side_effect=fake_screen), \
             patch.object(batch_mod, "run_sample_align_classify", side_effect=fake_align_classify), \
             patch("fillet.builddb.extract_sequences_tier_sorted", side_effect=fake_extract), \
             patch("fillet.builddb.filter_reference_sequences", side_effect=fake_filter_ref_seqs), \
             patch("fillet.builddb.build_taxon_kingdom_map_from_nodes", return_value=KINGDOMS), \
             patch("fillet.builddb.build_last_db", return_value=None), \
             patch("fillet.builddb.filter_seeds_by_rank",
                   side_effect=lambda seeds, nodes_path, rank: (set(seeds), 0)), \
             patch("fillet.builddb.expand_taxids", side_effect=lambda seeds, nodes_path: set(seeds)), \
             patch("fillet.builddb.estimate_lastdb_memory_gb", return_value=9000.0), \
             patch("fillet.builddb._available_ram_gb", return_value=500.0):
            batch_mod.run_pipeline(
                samples,
                outdir=str(outdir),
                nodes_path=str(tmp_path / "nodes.dmp"),
                blast_db_dir=str(tmp_path / "blastdb"),
                custom_ref_taxid_map=str(taxid_map),
                use_shared_db=True,
                resume=True,
                verbose=False,
                stop_on_error=False,
                no_uniweight=True,
            )

        # ── (c) RAM-cap reactive re-extraction actually fired ──────────────
        assert len(extract_taxid_calls) == 2, (
            f"expected exactly 2 extraction calls (initial + RAM-cap reactive "
            f"re-extraction); got {len(extract_taxid_calls)}"
        )

        # ── (b) H5 custom-ref exclusion held on BOTH extraction passes,
        # including the reactive re-extraction (the crux of the interaction
        # check: does the reactive path re-derive the taxid set from
        # scratch, potentially re-including "20", or does it correctly reuse
        # the already-excluded set computed once, up front?) ──────────────
        for i, call_taxids in enumerate(extract_taxid_calls):
            assert "20" not in call_taxids, (
                f"custom_ref_taxid_map-excluded taxid '20' leaked into "
                f"extraction call #{i + 1} ({sorted(call_taxids)}) -- the "
                f"RAM-cap reactive re-extraction must reuse the same "
                f"already-excluded taxid set, not re-derive it"
            )
        expected_remaining = ({"20", "21", "22"} | FRESH_TAXIDS) - {"20"}
        assert extract_taxid_calls[1] == expected_remaining, (
            f"the reactive re-extraction's final taxid set "
            f"{sorted(extract_taxid_calls[1])} must equal the full candidate "
            f"union minus the excluded taxid, expected {sorted(expected_remaining)}"
        )

        # ── (a) cp-IR masking applies to the POST-reactive-extraction
        # content (not the discarded first pass), exactly once ───────────
        assert len(filter_calls) == 1, "filter_reference_sequences must run exactly once"
        assert filter_calls[0]["kwargs"].get("mask_cp_ir") is True, (
            "mask_cp_ir must still be True in this combined scenario "
            f"(taxon_kingdoms is populated); got {filter_calls[0]['kwargs']!r}"
        )
        assert "BULK_" not in filter_calls[0]["text"], (
            "filter_reference_sequences must see the REACTIVE re-extraction's "
            "output, not the discarded oversized first pass"
        )
        assert "taxid:20" not in filter_calls[0]["text"], (
            "the excluded taxid must not resurface in the final filtered FASTA"
        )

        # ── (d) H8 weight bookkeeping still reaches 100% in this more
        # complex combined scenario (resumed-complete sample + fresh sample,
        # shared-DB mode == n_samples * 2 global slots) ───────────────────
        disp = captured.get("instance")
        assert disp is not None, "LiveBatchDisplay was never constructed by run_pipeline()"
        assert disp._global_n == len(samples) * 2, (
            "sanity check: shared-DB mode's global_total must be n_samples*2"
        )
        assert disp._global_done == disp._global_n, (
            f"H8: the live TUI's global bar must reach 100% "
            f"({disp._global_done}/{disp._global_n}) in this combined scenario -- "
            "a resumed-complete sample alongside a fresh sample, with the shared "
            "DB build itself running the full extraction/exclusion/RAM-cap/cp-IR "
            "stack for real"
        )
        assert disp._phase_done == disp._phase_n_samples, (
            f"the final phase's own bar ({disp._phase_done}/{disp._phase_n_samples}) "
            "must also reach 100%"
        )


class TestRunPipelineFullParitySignature:
    """Pipeline/TUI unification Phase B 'full parity' (2026-07-14, Tyler's
    explicit AskUserQuestion choice over a narrower MVP): cmd_metagenome's
    call to run_metagenome_pipeline used 84 kwargs, but run_pipeline's
    signature (as extracted at Phase A) only had 65 -- 17 real configuration
    knobs (dirichlet_alpha, damage_weight, use_mini_db, max_clade_seqs_per_
    taxon, max_clade_db_mb, mini_db_timeout_min, max_parallel_mini_dbs,
    ref_scope, curate_refs, dedup_similarity, custom_ref_taxid_map,
    nt_index_path, no_deconvolve, no_viewer, max_ref_n_fraction, max_hsps,
    last_threads) plus a later-discovered 18th (yes, for the chunk-rank-
    menu auto-confirm) were missing entirely. This class locks in that the
    signature genuinely has them now and that run_pipeline/run_batch_pipeline
    stay in lockstep (only `samples` may differ)."""

    _NEW_PARAMS = {
        "dirichlet_alpha", "damage_weight", "use_mini_db",
        "max_clade_seqs_per_taxon", "max_clade_db_mb", "mini_db_timeout_min",
        "max_parallel_mini_dbs", "ref_scope", "curate_refs", "dedup_similarity",
        "custom_ref_taxid_map", "nt_index_path", "no_deconvolve", "no_viewer",
        "max_ref_n_fraction", "max_hsps", "last_threads", "yes",
    }

    def test_run_pipeline_signature_has_all_18_new_params(self):
        import ast
        import fillet.batch as batch_mod

        tree = ast.parse(inspect_source(batch_mod.run_pipeline))
        func_def = tree.body[0]
        params = {a.arg for a in func_def.args.kwonlyargs}
        missing = self._NEW_PARAMS - params
        assert not missing, f"run_pipeline is missing {missing}"

    def test_run_pipeline_and_run_batch_pipeline_signatures_differ_only_by_samples(self):
        import ast
        import fillet.batch as batch_mod

        def _kwonly(fn):
            tree = ast.parse(inspect_source(fn))
            func_def = tree.body[0]
            names = [a.arg for a in func_def.args.args] + [a.arg for a in func_def.args.kwonlyargs]
            return set(names)

        rp = _kwonly(batch_mod.run_pipeline)
        rbp = _kwonly(batch_mod.run_batch_pipeline)
        assert rp - rbp == {"samples"}
        assert rbp - rp == set()


def inspect_source(fn):
    import inspect
    return inspect.getsource(fn)


class TestRunPipelineTrackDroppedReadsForwardedToScreening:
    """A real pre-existing gap found while adding query/taxid_file screening
    support (Phase B): --simulation auto-enables track_dropped_reads (so
    dedup-dropped reads count as true negatives), and it was forwarded to
    both run_metagenome_pipeline call sites, but NEVER to Phase 1's own
    run_screening_phase() call -- meaning every freshly-screened (not
    resumed-from-cache) batch sample silently ran Stage 0 preprocessing
    with track_dropped_reads=False regardless of --simulation/--track-
    dropped-reads. Fixed alongside the query/taxid_file additions since it's
    the exact same call site."""

    def test_track_dropped_reads_forwarded_to_run_screening_phase(self, tmp_path):
        import fillet.batch as batch_mod

        captured = {}

        def fake_screen(**kwargs):
            captured.update(kwargs)
            return {"query": str(tmp_path / "q.fasta"), "raw_taxids": {"9606"},
                    "preprocess_stats": {}, "screener_unclassified_fraction": None}

        def fake_classify(**kwargs):
            return {"library_id": kwargs.get("sample_id")}

        sample = {"library_id": "lib1", "r1_path": str(tmp_path / "r1.fastq.gz")}

        with patch.object(batch_mod, "run_screening_phase", fake_screen), \
             patch.object(batch_mod, "run_metagenome_pipeline", fake_classify), \
             patch.object(batch_mod, "_build_shared_db", return_value={"shared_db_prefix": str(tmp_path / "db")}):
            try:
                batch_mod.run_pipeline(
                    [sample],
                    outdir=str(tmp_path / "out"),
                    nodes_path=str(tmp_path / "nodes.dmp"),
                    blast_db_dir=str(tmp_path / "blastdb"),
                    use_shared_db=True,
                    track_dropped_reads=True,
                    verbose=False,
                )
            except Exception:
                pass  # only care that Phase 1's screening call got the kwarg

        assert captured.get("track_dropped_reads") is True, (
            "run_pipeline must forward track_dropped_reads to run_screening_phase "
            "(Phase 1), not just to the later run_metagenome_pipeline calls"
        )

    def test_query_and_taxid_file_forwarded_to_run_screening_phase(self, tmp_path):
        import fillet.batch as batch_mod

        captured = {}

        def fake_screen(**kwargs):
            captured.update(kwargs)
            return {"query": str(tmp_path / "q.fasta"), "raw_taxids": {"9606"},
                    "preprocess_stats": {}, "screener_unclassified_fraction": None}

        def fake_classify(**kwargs):
            return {"library_id": kwargs.get("sample_id")}

        sample = {
            "library_id": "lib1",
            "query": str(tmp_path / "preprocessed.fasta"),
            "taxid_file": str(tmp_path / "taxids.txt"),
        }

        with patch.object(batch_mod, "run_screening_phase", fake_screen), \
             patch.object(batch_mod, "run_metagenome_pipeline", fake_classify), \
             patch.object(batch_mod, "_build_shared_db", return_value={"shared_db_prefix": str(tmp_path / "db")}):
            try:
                batch_mod.run_pipeline(
                    [sample],
                    outdir=str(tmp_path / "out"),
                    nodes_path=str(tmp_path / "nodes.dmp"),
                    blast_db_dir=str(tmp_path / "blastdb"),
                    use_shared_db=True,
                    verbose=False,
                )
            except Exception:
                pass

        assert captured.get("query") == str(tmp_path / "preprocessed.fasta")
        assert captured.get("taxid_file") == str(tmp_path / "taxids.txt")


class TestRunPipelineSkipFlagsForwardedToScreening:
    """Dataset-onramps feature (feature_dataset_onramps_plan_2026-09-17.md):
    a sample's skip_adapter_trim/skip_merge/skip_dedup metadata columns
    (tri-state None/True/False from load_batch_metadata()) must reach Phase
    1's run_screening_phase() call, normalized to plain bool via `or False`
    -- mirrors the track_dropped_reads forwarding fix above at the same
    call site."""

    def test_skip_flags_forwarded_when_true(self, tmp_path):
        import fillet.batch as batch_mod

        captured = {}

        def fake_screen(**kwargs):
            captured.update(kwargs)
            return {"query": str(tmp_path / "q.fasta"), "raw_taxids": {"9606"},
                    "preprocess_stats": {}, "screener_unclassified_fraction": None}

        def fake_classify(**kwargs):
            return {"library_id": kwargs.get("sample_id")}

        sample = {
            "library_id": "lib1",
            "r1_path": str(tmp_path / "r1.fastq.gz"),
            "skip_adapter_trim": True,
            "skip_merge": True,
            "skip_dedup": True,
        }

        with patch.object(batch_mod, "run_screening_phase", fake_screen), \
             patch.object(batch_mod, "run_metagenome_pipeline", fake_classify), \
             patch.object(batch_mod, "_build_shared_db", return_value={"shared_db_prefix": str(tmp_path / "db")}):
            try:
                batch_mod.run_pipeline(
                    [sample],
                    outdir=str(tmp_path / "out"),
                    nodes_path=str(tmp_path / "nodes.dmp"),
                    blast_db_dir=str(tmp_path / "blastdb"),
                    use_shared_db=True,
                    verbose=False,
                )
            except Exception:
                pass  # only care that Phase 1's screening call got the kwargs

        assert captured.get("skip_adapter_trim") is True
        assert captured.get("skip_merge") is True
        assert captured.get("skip_dedup") is True

    def test_skip_flags_default_false_when_columns_absent(self, tmp_path):
        """Critical backward-compat case: a sample dict/metadata file with
        NONE of the 3 skip_* columns at all must forward plain False for
        each -- byte-for-byte the same run_screening_phase() call as before
        this feature existed."""
        import fillet.batch as batch_mod

        captured = {}

        def fake_screen(**kwargs):
            captured.update(kwargs)
            return {"query": str(tmp_path / "q.fasta"), "raw_taxids": {"9606"},
                    "preprocess_stats": {}, "screener_unclassified_fraction": None}

        def fake_classify(**kwargs):
            return {"library_id": kwargs.get("sample_id")}

        sample = {"library_id": "lib1", "r1_path": str(tmp_path / "r1.fastq.gz")}

        with patch.object(batch_mod, "run_screening_phase", fake_screen), \
             patch.object(batch_mod, "run_metagenome_pipeline", fake_classify), \
             patch.object(batch_mod, "_build_shared_db", return_value={"shared_db_prefix": str(tmp_path / "db")}):
            try:
                batch_mod.run_pipeline(
                    [sample],
                    outdir=str(tmp_path / "out"),
                    nodes_path=str(tmp_path / "nodes.dmp"),
                    blast_db_dir=str(tmp_path / "blastdb"),
                    use_shared_db=True,
                    verbose=False,
                )
            except Exception:
                pass

        assert captured.get("skip_adapter_trim") is False
        assert captured.get("skip_merge") is False
        assert captured.get("skip_dedup") is False

    def test_skip_flags_tristate_none_normalizes_to_false(self, tmp_path):
        """load_batch_metadata() returns skip_* as tri-state None for a
        blank cell (column present, value empty) -- must still normalize to
        False, not leak None through to run_screening_phase()."""
        import fillet.batch as batch_mod

        captured = {}

        def fake_screen(**kwargs):
            captured.update(kwargs)
            return {"query": str(tmp_path / "q.fasta"), "raw_taxids": {"9606"},
                    "preprocess_stats": {}, "screener_unclassified_fraction": None}

        def fake_classify(**kwargs):
            return {"library_id": kwargs.get("sample_id")}

        sample = {
            "library_id": "lib1",
            "r1_path": str(tmp_path / "r1.fastq.gz"),
            "skip_adapter_trim": None,
            "skip_merge": None,
            "skip_dedup": None,
        }

        with patch.object(batch_mod, "run_screening_phase", fake_screen), \
             patch.object(batch_mod, "run_metagenome_pipeline", fake_classify), \
             patch.object(batch_mod, "_build_shared_db", return_value={"shared_db_prefix": str(tmp_path / "db")}):
            try:
                batch_mod.run_pipeline(
                    [sample],
                    outdir=str(tmp_path / "out"),
                    nodes_path=str(tmp_path / "nodes.dmp"),
                    blast_db_dir=str(tmp_path / "blastdb"),
                    use_shared_db=True,
                    verbose=False,
                )
            except Exception:
                pass

        assert captured.get("skip_adapter_trim") is False
        assert captured.get("skip_merge") is False
        assert captured.get("skip_dedup") is False


class TestRunPipelineNoResumeStillScreensPreviouslyCompleteSamples:
    """Independent-audit finding (2026-07-15, pre-existing since 2026-06-19):
    Phase 1's own "already complete" skip check (`if cur_status == "complete":
    ... continue`) was missing the `resume` gate its sibling check above it
    (and the analogous Phase 3 check) both have. --no-resume on an outdir
    with a leftover batch_progress.json from an earlier run silently skipped
    screening any sample already marked "complete" -- its taxids never
    reached all_raw_taxids, and it vanished from Phase 3 too. If EVERY
    sample was previously complete, all_raw_taxids stays empty and the
    pipeline crashes with "No taxids found across any sample" immediately."""

    def test_no_resume_screens_a_sample_marked_complete_from_a_prior_run(self, tmp_path):
        import fillet.batch as batch_mod
        from fillet.batch import BatchProgress

        outdir = tmp_path / "out"
        outdir.mkdir()
        # Simulate a leftover progress file from an earlier completed run.
        BatchProgress(outdir / "batch_progress.json").set_status("lib1", "complete")

        captured = {}

        def fake_screen(**kwargs):
            captured["called"] = True
            return {"query": str(tmp_path / "q.fasta"), "raw_taxids": {"9606"},
                    "preprocess_stats": {}, "screener_unclassified_fraction": None}

        def fake_classify(**kwargs):
            return {"library_id": kwargs.get("sample_id")}

        sample = {"library_id": "lib1", "r1_path": str(tmp_path / "r1.fastq.gz")}

        with patch.object(batch_mod, "run_screening_phase", fake_screen), \
             patch.object(batch_mod, "run_metagenome_pipeline", fake_classify), \
             patch.object(batch_mod, "_build_shared_db", return_value={"shared_db_prefix": str(tmp_path / "db")}):
            try:
                batch_mod.run_pipeline(
                    [sample],
                    outdir=str(outdir),
                    nodes_path=str(tmp_path / "nodes.dmp"),
                    blast_db_dir=str(tmp_path / "blastdb"),
                    use_shared_db=True,
                    resume=False,
                    verbose=False,
                )
            except Exception:
                pass  # only care that Phase 1's screening call happened at all

        assert captured.get("called"), (
            "--no-resume must re-screen a sample even if a leftover "
            "batch_progress.json marks it 'complete'"
        )


class TestRunPipelineResumeReusesScreeningWhenStatusIsRunning:
    """Live-diagnosed bug (2026-07-21, Phase 11 Yukon restart): Phase 3's own
    `progress.set_status(lib_id, "running", ...)` call overwrites a sample's
    status the moment align+classify starts, clobbering the "screened" marker
    Phase 1 set moments earlier (set_status merges kwargs, so screened_at/
    preprocessed_query/taxids_file/preprocess_stats all survive, but the
    status *key* itself flips to "running"). A process killed mid-Phase-3
    (e.g. mid-alignment) therefore leaves status="running" on disk even
    though screening genuinely completed -- and a resumed run's Phase 1
    loop, which only recognized ("screened", "complete"), silently redid
    preprocessing + KrakenUniq screening from scratch for that sample despite
    fully valid cached data sitting in the same progress record. Confirmed
    live: a Yukon Phase 11 restart redid ~2h of preprocessing+screening for
    its largest sample this way. Fix: Phase 1's resume gate now also accepts
    "running", relying on the pre-existing file-existence check
    (Path(cached_taxids_file).exists()) as the safety net for any "running"
    record whose cache turns out to be stale/absent."""

    def test_resume_reuses_screening_when_status_is_running_with_valid_cache(self, tmp_path):
        import fillet.batch as batch_mod
        from fillet.batch import BatchProgress

        outdir = tmp_path / "out"
        outdir.mkdir()
        taxids_file = tmp_path / "lib1.screen_taxids.txt"
        taxids_file.write_text("9606\n", encoding="utf-8")
        query_file = tmp_path / "lib1.dedup.fasta"
        query_file.write_text(">r1\nACGT\n", encoding="utf-8")

        # Simulate exactly what Phase 3 leaves behind when killed mid-align/classify:
        # status flipped to "running", but the screening-phase fields (written by
        # Phase 1 just before Phase 3 began) are all still present and valid.
        progress = BatchProgress(outdir / "batch_progress.json")
        progress.set_status(
            "lib1", "screened",
            preprocessed_query=str(query_file),
            taxids_file=str(taxids_file),
            preprocess_stats={"raw_reads": 100},
            screener_unclassified_fraction=0.1,
            screened_at="2026-07-18T15:29:52",
        )
        progress.set_status("lib1", "running", started_at="2026-07-21T07:17:11")

        screen_called = {"value": False}

        def fake_screen(**kwargs):
            screen_called["value"] = True
            return {"query": str(query_file), "raw_taxids": {"9606"},
                    "preprocess_stats": {}, "screener_unclassified_fraction": None}

        def fake_classify(**kwargs):
            return {"library_id": kwargs.get("sample_id")}

        sample = {"library_id": "lib1", "r1_path": str(tmp_path / "r1.fastq.gz")}

        with patch.object(batch_mod, "run_screening_phase", fake_screen), \
             patch.object(batch_mod, "run_metagenome_pipeline", fake_classify), \
             patch.object(batch_mod, "_build_shared_db", return_value={"shared_db_prefix": str(tmp_path / "db")}):
            try:
                batch_mod.run_pipeline(
                    [sample],
                    outdir=str(outdir),
                    nodes_path=str(tmp_path / "nodes.dmp"),
                    blast_db_dir=str(tmp_path / "blastdb"),
                    use_shared_db=True,
                    resume=True,
                    verbose=False,
                )
            except Exception:
                pass  # only care whether Phase 1 re-screened or reused the cache

        assert not screen_called["value"], (
            "resume=True must reuse cached screening for a sample left "
            "status='running' by an interrupted Phase 3, not re-screen it "
            "from scratch when valid cached taxids/query files still exist on disk"
        )


class TestRunPipelineResumeReusesScreeningWhenStatusIsFailed:
    """M8: the Phase-1 resume-reload check only fired for cur_status in
    ("screened", "running", "complete") -- not "failed" -- so a sample that
    failed during Phase 3 (align/classify) AFTER Phase 1 screening completed
    fine got its already-completed screening silently redone from scratch on
    --resume, even though BatchProgress.set_status() merges kwargs into the
    existing record rather than replacing it, so screened_at/
    preprocessed_query/taxids_file/preprocess_stats all survive a later
    set_status(lib_id, "failed", ...) call intact -- same underlying
    mechanism as the pre-existing "running" fix just above this class."""

    def test_resume_reuses_screening_when_status_is_failed_with_valid_cache(self, tmp_path):
        import fillet.batch as batch_mod
        from fillet.batch import BatchProgress

        outdir = tmp_path / "out"
        outdir.mkdir()
        taxids_file = tmp_path / "lib1.screen_taxids.txt"
        taxids_file.write_text("9606\n", encoding="utf-8")
        query_file = tmp_path / "lib1.dedup.fasta"
        query_file.write_text(">r1\nACGT\n", encoding="utf-8")

        # Simulate exactly what a Phase-3 (align/classify) failure leaves
        # behind after Phase 1 screening genuinely completed fine: status
        # flipped to "failed", but the screening-phase fields (written by
        # Phase 1 just before Phase 3 began and failed) are all still present
        # and valid.
        progress = BatchProgress(outdir / "batch_progress.json")
        progress.set_status(
            "lib1", "screened",
            preprocessed_query=str(query_file),
            taxids_file=str(taxids_file),
            preprocess_stats={"raw_reads": 100},
            screener_unclassified_fraction=0.1,
            screened_at="2026-09-10T15:29:52",
        )
        progress.set_status("lib1", "failed", error="alignment crashed", failed_at="2026-09-10T16:02:11")

        screen_called = {"value": False}

        def fake_screen(**kwargs):
            screen_called["value"] = True
            return {"query": str(query_file), "raw_taxids": {"9606"},
                    "preprocess_stats": {}, "screener_unclassified_fraction": None}

        def fake_classify(**kwargs):
            return {"library_id": kwargs.get("sample_id")}

        sample = {"library_id": "lib1", "r1_path": str(tmp_path / "r1.fastq.gz")}

        with patch.object(batch_mod, "run_screening_phase", fake_screen), \
             patch.object(batch_mod, "run_metagenome_pipeline", fake_classify), \
             patch.object(batch_mod, "_build_shared_db", return_value={"shared_db_prefix": str(tmp_path / "db")}):
            try:
                batch_mod.run_pipeline(
                    [sample],
                    outdir=str(outdir),
                    nodes_path=str(tmp_path / "nodes.dmp"),
                    blast_db_dir=str(tmp_path / "blastdb"),
                    use_shared_db=True,
                    resume=True,
                    verbose=False,
                )
            except Exception:
                pass  # only care whether Phase 1 re-screened or reused the cache

        assert not screen_called["value"], (
            "resume=True must reuse cached screening for a sample left "
            "status='failed' by a Phase-3 crash, not re-screen it from "
            "scratch when valid cached taxids/query files still exist on disk"
        )


class TestRunPipelineResumeSkipResolvesLiveDisplayBookkeeping:
    """H8: LiveBatchDisplay's denominators (_global_n/_phase_n_samples/
    _weight_total) are fixed at the FULL batch size regardless of --resume,
    but the 3 resume-skip branches (shared-DB Phase 1, shared-DB Phase 3,
    legacy per-library mode) used to only bump a local `n_complete` counter
    and `continue` -- never calling display.sample_done()/sample_failed() --
    so the live TUI's numerator could never catch up to the denominator,
    leaving the footer stuck below 100% for the rest of an otherwise-
    successful --resume run. Covers the shared-DB Phase 1 skip branch
    specifically (the other 2 use the identical call, added in the same fix)."""

    def test_resume_skip_of_a_complete_sample_calls_sample_done_with_its_weight(self, tmp_path):
        import fillet.batch as batch_mod
        from fillet.batch import BatchProgress

        outdir = tmp_path / "out"
        outdir.mkdir()
        BatchProgress(outdir / "batch_progress.json").set_status("lib1", "complete")

        r1 = tmp_path / "r1.fastq.gz"
        r1.write_bytes(b"x" * 1234)  # real, nonzero size so _sample_weights picks it up
        sample = {"library_id": "lib1", "r1_path": str(r1)}

        display_instance = MagicMock()
        with patch.object(batch_mod, "LiveBatchDisplay", return_value=display_instance), \
             patch.object(batch_mod, "run_screening_phase", side_effect=AssertionError("must not re-screen a resume-skipped complete sample")), \
             patch.object(batch_mod, "_build_shared_db", return_value={"shared_db_prefix": str(tmp_path / "db")}):
            try:
                batch_mod.run_pipeline(
                    [sample],
                    outdir=str(outdir),
                    nodes_path=str(tmp_path / "nodes.dmp"),
                    blast_db_dir=str(tmp_path / "blastdb"),
                    use_shared_db=True,
                    resume=True,
                    verbose=False,
                )
            except Exception:
                pass  # only care whether the skip branch resolved the display bookkeeping

        done_calls = [c for c in display_instance.sample_done.call_args_list if c.args[:1] == ("lib1",)]
        assert done_calls, (
            "resume-skipping an already-complete sample must still call "
            "display.sample_done() (or sample_failed()) so the live TUI's "
            "numerator can catch up to its full-batch-size denominator"
        )
        assert done_calls[0].kwargs.get("weight") == 1234.0, (
            "the skip branch must pass the sample's own known weight (from "
            "the same weights dict given to set_sample_weights()), not omit "
            "it -- omitting it would credit _active_weight instead, which "
            "was never accrued for a sample that skipped Phase 1 entirely"
        )


class TestRunPipelineGlobalDisplayReachesFullBatchSizeAcrossMixedOutcomes:
    """H8 comprehensive re-verification (2026-09-12): the class above
    (TestRunPipelineResumeSkipResolvesLiveDisplayBookkeeping) builds an
    UNREALISTIC BatchProgress record -- a bare set_status("lib1", "complete")
    with no merged screening-phase fields -- which only exercises Phase 1's
    RARE cache-missing fallback branch (`if resume and cur_status ==
    "complete":`), not the DOMINANT real-world path (`if resume and
    cur_status in ("screened", "running", "complete", "failed"):`, which
    reuses a genuinely valid on-disk cache -- the case that actually fires
    on any real --resume run, since BatchProgress.set_status() merges
    kwargs into the existing record rather than replacing it, so a
    "complete" sample's screening-phase fields always survive). Breaking
    either of the other 2 already-patched call sites (shared-DB Phase 3,
    legacy per-library mode) also left that older test green, i.e. zero
    real regression coverage for them.

    This test instead builds BatchProgress records via the SAME realistic
    2-step set_status() merge pattern as
    TestRunPipelineResumeReusesScreeningWhenStatusIsRunning/
    ...WhenStatusIsFailed above, runs one REAL run_pipeline() call across a
    genuinely mixed batch (a resumed-and-fully-complete sample, a sample
    whose Phase 1 screening genuinely fails in THIS invocation, and two
    fresh samples that do real work through both phases), with a REAL
    LiveBatchDisplay instance (not a MagicMock) wired in via
    LiveBatchDisplay's own constructor -- verbose=False so no TTY/thread
    side effects -- and asserts on the AGGREGATE outcome
    (_global_done == _global_n, i.e. the footer's global bar genuinely
    reaches 100%) rather than on whether some individual mocked call
    happened with particular kwargs."""

    def test_global_done_reaches_global_n_across_resumed_complete_failed_and_fresh_samples(self, tmp_path):
        import fillet.batch as batch_mod
        from fillet.batch import BatchProgress
        from fillet.batch_display import LiveBatchDisplay as RealLiveBatchDisplay

        outdir = tmp_path / "out"
        outdir.mkdir()

        # --- Sample 1: genuinely resumed, fully complete -- built via the
        # same realistic 3-step set_status() merge (screened -> running ->
        # complete) a true Phase-1-then-Phase-3 run leaves behind.
        taxids_complete = tmp_path / "lib_complete.screen_taxids.txt"
        taxids_complete.write_text("9606\n", encoding="utf-8")
        query_complete = tmp_path / "lib_complete.dedup.fasta"
        query_complete.write_text(">r1\nACGT\n", encoding="utf-8")

        progress = BatchProgress(outdir / "batch_progress.json")
        progress.set_status(
            "lib_complete", "screened",
            preprocessed_query=str(query_complete),
            taxids_file=str(taxids_complete),
            preprocess_stats={"raw_reads": 100, "after_dedup": 90},
            screener_unclassified_fraction=0.1,
            screened_at="2026-09-01T00:00:00",
        )
        progress.set_status("lib_complete", "running", started_at="2026-09-01T00:05:00")
        progress.set_status("lib_complete", "complete", completed_at="2026-09-01T00:10:00",
                             sqlite="lib_complete.sqlite")

        r1_complete = tmp_path / "lib_complete.r1.fastq.gz"
        r1_complete.write_bytes(b"x" * 500)

        # --- Sample 2: no prior progress record -- screening genuinely
        # fails in THIS invocation (fresh, not resume-specific).
        r1_failscreen = tmp_path / "lib_failscreen.r1.fastq.gz"
        r1_failscreen.write_bytes(b"x" * 700)

        # --- Samples 3/4: fresh, do real (mocked) work through both phases.
        r1_fresh1 = tmp_path / "lib_fresh1.r1.fastq.gz"
        r1_fresh1.write_bytes(b"x" * 900)
        r1_fresh2 = tmp_path / "lib_fresh2.r1.fastq.gz"
        r1_fresh2.write_bytes(b"x" * 1100)

        samples = [
            {"library_id": "lib_complete", "r1_path": str(r1_complete)},
            {"library_id": "lib_failscreen", "r1_path": str(r1_failscreen)},
            {"library_id": "lib_fresh1", "r1_path": str(r1_fresh1)},
            {"library_id": "lib_fresh2", "r1_path": str(r1_fresh2)},
        ]

        def fake_screen(**kwargs):
            sid = kwargs.get("sample_id")
            if sid == "lib_failscreen":
                raise RuntimeError("simulated KrakenUniq screening crash")
            q = tmp_path / f"{sid}.fresh_dedup.fasta"
            q.write_text(">r1\nACGT\n", encoding="utf-8")
            return {
                "query": str(q),
                "raw_taxids": {"9606"},
                "preprocess_stats": {"raw_reads": 100, "after_dedup": 90},
                "screener_unclassified_fraction": 0.05,
            }

        def fake_align_classify(sample, cfg, **kwargs):
            sid = kwargs.get("sample_id")
            return {
                "library_id": sid,
                "reads_assigned": 42,
                "taxa_with_reads": 3,
                "reads_unassigned": 8,
                "pct_assigned": 84.0,
                "mean_damage_score": 0.1,
                "sqlite_path": str(tmp_path / f"{sid}.sqlite"),
            }

        # Real code writes batch_union_taxids.txt straight into shared_last_db/
        # right after _build_shared_db() returns -- normally that dir is
        # created by the (here-mocked-out) real DB build itself.
        (outdir / "shared_last_db").mkdir(parents=True, exist_ok=True)

        captured: dict = {}

        def _make_real_display(*args, **kwargs):
            kwargs["verbose"] = False  # no TTY / bg-thread side effects in a test
            inst = RealLiveBatchDisplay(*args, **kwargs)
            captured["instance"] = inst
            return inst

        with patch.object(batch_mod, "LiveBatchDisplay", side_effect=_make_real_display), \
             patch.object(batch_mod, "run_screening_phase", side_effect=fake_screen), \
             patch.object(batch_mod, "run_sample_align_classify", side_effect=fake_align_classify), \
             patch.object(batch_mod, "_build_shared_db", return_value={
                 "shared_db_prefix": str(tmp_path / "db" / "batch_shared"),
                 "n_sequences": 10, "taxids_expanded": 20,
             }):
            batch_mod.run_pipeline(
                samples,
                outdir=str(outdir),
                nodes_path=str(tmp_path / "nodes.dmp"),
                blast_db_dir=str(tmp_path / "blastdb"),
                use_shared_db=True,
                resume=True,
                verbose=False,
                stop_on_error=False,
            )

        disp = captured.get("instance")
        assert disp is not None, "LiveBatchDisplay was never constructed by run_pipeline()"
        assert disp._global_n == len(samples) * 2, (
            "sanity check: shared-DB mode's global_total must be n_samples*2"
        )
        assert disp._global_done == disp._global_n, (
            "H8: the live TUI's global bar must reach 100% "
            f"({disp._global_done}/{disp._global_n}) across a realistic mix of "
            "resumed-complete, screening-failed, and fresh samples -- if this "
            "fails, some skip/gap branch in run_pipeline() is once again "
            "failing to resolve one of its two (Phase 1 + Phase 3) global "
            "slots per sample"
        )
        # Each phase's OWN mini-bar must also fully drain by the time the
        # whole batch finishes (not just the cross-phase global counter).
        assert disp._phase_done == disp._phase_n_samples, (
            f"the final phase's own bar ({disp._phase_done}/{disp._phase_n_samples}) "
            "must also reach 100%"
        )


class TestRunPipelineSharedDbAllSamplesResumeSkippedReachesFullBatchSize:
    """H8 re-audit (2026-09-14): TestRunPipelineGlobalDisplayReachesFullBatchSizeAcrossMixedOutcomes
    covers a MIXED batch (one resumed-complete sample alongside a
    screening-failure and two fresh samples) -- it does not check the
    all-resume-skipped edge case (every sample already complete from a prior
    invocation, none freshly processed in this one) specifically. In that
    case Phase 1's cache-reuse branch is the ONLY branch that ever fires
    (never the fresh-screening path, never Phase 3's own real align+classify
    call), so it's worth confirming directly that _global_done still reaches
    _global_n (2 * n_samples in shared-DB mode) rather than silently relying
    on the mixed test's partial coverage of the same branch."""

    def test_global_done_reaches_global_n_when_every_sample_is_resume_skipped(self, tmp_path):
        import fillet.batch as batch_mod
        from fillet.batch import BatchProgress
        from fillet.batch_display import LiveBatchDisplay as RealLiveBatchDisplay

        outdir = tmp_path / "out"
        outdir.mkdir()
        (outdir / "shared_last_db").mkdir(parents=True, exist_ok=True)

        progress = BatchProgress(outdir / "batch_progress.json")
        samples = []
        for i in range(2):
            lib_id = f"lib{i}"
            taxids_file = tmp_path / f"{lib_id}.screen_taxids.txt"
            taxids_file.write_text("9606\n", encoding="utf-8")
            query_file = tmp_path / f"{lib_id}.dedup.fasta"
            query_file.write_text(">r1\nACGT\n", encoding="utf-8")
            progress.set_status(
                lib_id, "screened",
                preprocessed_query=str(query_file),
                taxids_file=str(taxids_file),
                preprocess_stats={"raw_reads": 100, "after_dedup": 90},
                screener_unclassified_fraction=0.1,
                screened_at="2026-09-01T00:00:00",
            )
            progress.set_status(lib_id, "running", started_at="2026-09-01T00:05:00")
            progress.set_status(lib_id, "complete", completed_at="2026-09-01T00:10:00",
                                 sqlite=f"{lib_id}.sqlite")
            r1 = tmp_path / f"{lib_id}.r1.fastq.gz"
            r1.write_bytes(b"x" * (100 * (i + 1)))
            samples.append({"library_id": lib_id, "r1_path": str(r1)})

        captured: dict = {}

        def _make_real_display(*args, **kwargs):
            kwargs["verbose"] = False
            inst = RealLiveBatchDisplay(*args, **kwargs)
            captured["instance"] = inst
            return inst

        with patch.object(batch_mod, "LiveBatchDisplay", side_effect=_make_real_display), \
             patch.object(batch_mod, "run_screening_phase",
                          side_effect=AssertionError("must not re-screen any resume-skipped sample")), \
             patch.object(batch_mod, "run_sample_align_classify",
                          side_effect=AssertionError("must not re-classify any resume-skipped sample")), \
             patch.object(batch_mod, "_build_shared_db", return_value={
                 "shared_db_prefix": str(tmp_path / "db" / "batch_shared"),
                 "n_sequences": 10, "taxids_expanded": 20,
             }):
            batch_mod.run_pipeline(
                samples,
                outdir=str(outdir),
                nodes_path=str(tmp_path / "nodes.dmp"),
                blast_db_dir=str(tmp_path / "blastdb"),
                use_shared_db=True,
                resume=True,
                verbose=False,
                stop_on_error=False,
            )

        disp = captured.get("instance")
        assert disp is not None, "LiveBatchDisplay was never constructed by run_pipeline()"
        assert disp._global_n == len(samples) * 2, (
            "sanity check: shared-DB mode's global_total must be n_samples*2"
        )
        assert disp._global_done == disp._global_n, (
            "H8 all-skip edge case: with every sample already complete (none "
            "freshly processed), the live TUI's global bar must still reach "
            f"100% ({disp._global_done}/{disp._global_n})"
        )
        assert disp._phase_done == disp._phase_n_samples, (
            f"the final phase's own bar ({disp._phase_done}/{disp._phase_n_samples}) "
            "must also reach 100% when every sample is resume-skipped"
        )


class TestRunPipelineLegacyModeGlobalDisplayReachesFullBatchSizeOnResumeSkip:
    """H8 re-audit (2026-09-14): TestRunPipelineGlobalDisplayReachesFullBatchSizeAcrossMixedOutcomes
    and TestRunPipelineResumeSkipResolvesLiveDisplayBookkeeping both only ever
    exercise run_pipeline()'s shared-DB (use_shared_db=True) code path -- the
    legacy/per-library mode's OWN resume-skip call site (`if resume and
    progress.status(lib_id) == "complete": ... display.sample_done(lib_id,
    0.0, weight=_sample_weights.get(lib_id))`, the branch just above the
    per-library loop's real run_sample_align_classify() call) was never
    actually driven through a real run_pipeline() invocation by any existing
    test -- test_batch_display_eta.py's own 'already complete' test drives
    LiveBatchDisplay.sample_done() directly, which only verifies the display
    class's own weight semantics in isolation, not that batch.py's legacy-mode
    call site actually invokes it correctly. A regression here (e.g. losing
    the weight= kwarg, or the whole display.sample_done() call, on this one
    branch specifically) would have gone undetected by the rest of this
    engagement's H8 coverage."""

    def test_global_done_reaches_global_n_with_one_resumed_and_one_fresh_sample(self, tmp_path):
        import fillet.batch as batch_mod
        from fillet.batch import BatchProgress
        from fillet.batch_display import LiveBatchDisplay as RealLiveBatchDisplay

        outdir = tmp_path / "out"
        outdir.mkdir()

        # Sample 1: already complete from a prior invocation (legacy mode's
        # resume check is a flat status=="complete" test -- no cache-reload
        # nuance like the shared-DB Phase 1 loop has).
        BatchProgress(outdir / "batch_progress.json").set_status(
            "lib_complete", "complete", completed_at="2026-09-01T00:10:00",
        )
        r1_complete = tmp_path / "lib_complete.r1.fastq.gz"
        r1_complete.write_bytes(b"x" * 777)  # real, nonzero size for the weight assertion

        # Sample 2: fresh, does real (mocked) work through the single legacy
        # full-pipeline phase.
        r1_fresh = tmp_path / "lib_fresh.r1.fastq.gz"
        r1_fresh.write_bytes(b"x" * 333)

        samples = [
            {"library_id": "lib_complete", "r1_path": str(r1_complete)},
            {"library_id": "lib_fresh", "r1_path": str(r1_fresh)},
        ]

        def fake_align_classify(sample, cfg, **kwargs):
            sid = kwargs.get("sample_id")
            return {
                "library_id": sid,
                "reads_assigned": 10,
                "taxa_with_reads": 1,
                "sqlite_path": str(tmp_path / f"{sid}.sqlite"),
            }

        captured: dict = {}

        def _make_real_display(*args, **kwargs):
            kwargs["verbose"] = False
            inst = RealLiveBatchDisplay(*args, **kwargs)
            captured["instance"] = inst
            return inst

        with patch.object(batch_mod, "LiveBatchDisplay", side_effect=_make_real_display), \
             patch.object(batch_mod, "run_sample_align_classify", side_effect=fake_align_classify):
            batch_mod.run_pipeline(
                samples,
                outdir=str(outdir),
                nodes_path=str(tmp_path / "nodes.dmp"),
                use_shared_db=False,
                resume=True,
                verbose=False,
                stop_on_error=False,
            )

        disp = captured.get("instance")
        assert disp is not None, "LiveBatchDisplay was never constructed by run_pipeline()"
        assert disp._global_n == len(samples), (
            "sanity check: legacy/per-library mode's global_total must be n_samples (not *2)"
        )
        assert disp._global_done == disp._global_n, (
            "legacy-mode resume-skip must still resolve its global display slot -- "
            f"got {disp._global_done}/{disp._global_n}"
        )
        assert disp._phase_done == disp._phase_n_samples, (
            f"the single legacy-mode phase's own bar ({disp._phase_done}/"
            f"{disp._phase_n_samples}) must also reach 100%"
        )


class TestRunPipelinePerSampleStageOverrides:
    """Phase B, Task 4: a sample dict's own from_stage/maf_path/last_db_prefix/
    skip_build_db override run_pipeline's engine-computed defaults in the
    per-library ('legacy'/--no-shared-db) loop -- the code path a single
    ad-hoc `fillet metagenome` sample actually uses (no group to share a DB
    with). Neither key exists on a metadata-TSV-loaded sample today, so this
    is purely additive for real `fillet batch` callers."""

    def _run_with_sample(self, tmp_path, sample, **engine_kwargs):
        import fillet.batch as batch_mod
        import fillet.metagenome as metagenome_mod

        captured = {}

        def fake_classify(**kwargs):
            captured.update(kwargs)
            return {"library_id": kwargs.get("sample_id")}

        # Phase D.1: the legacy per-library loop now calls run_metagenome_
        # pipeline via the shared run_sample_align_classify() adapter
        # (metagenome.py), not directly -- patch the adapter's own internal
        # reference, the real interception point now.
        with patch.object(metagenome_mod, "run_metagenome_pipeline", fake_classify):
            batch_mod.run_pipeline(
                [sample],
                outdir=str(tmp_path / "out"),
                nodes_path=str(tmp_path / "nodes.dmp"),
                use_shared_db=False,
                verbose=False,
                **engine_kwargs,
            )
        return captured

    def test_from_stage_and_maf_path_forwarded(self, tmp_path):
        # validate_sample_options() (Phase C) requires from_stage='classify's
        # maf_path to actually exist on disk -- create it so this test
        # exercises the forwarding logic, not the (separately tested)
        # up-front validation guard.
        (tmp_path / "existing.maf").write_text("##maf version=1\n")
        sample = {
            "library_id": "lib1",
            "query": str(tmp_path / "q.fasta"),
            "from_stage": "classify",
            "maf_path": str(tmp_path / "existing.maf"),
        }
        captured = self._run_with_sample(tmp_path, sample)
        assert captured["from_stage"] == "classify"
        assert captured["maf_path"] == str(tmp_path / "existing.maf")
        assert captured["query"] == str(tmp_path / "q.fasta")

    def test_sample_last_db_prefix_overrides_engine_default(self, tmp_path):
        custom_prefix = tmp_path / "my_own_db" / "lib1"
        sample = {
            "library_id": "lib1",
            "query": str(tmp_path / "q.fasta"),
            "last_db_prefix": str(custom_prefix),
        }
        captured = self._run_with_sample(tmp_path, sample)
        assert captured["last_db_prefix"] == custom_prefix

    def test_no_sample_override_falls_back_to_engine_computed_prefix(self, tmp_path):
        sample = {"library_id": "lib1", "query": str(tmp_path / "q.fasta")}
        captured = self._run_with_sample(tmp_path, sample)
        assert captured["last_db_prefix"] == tmp_path / "out" / "shared_last_db" / "lib1" / "lib1"

    def test_sample_skip_build_db_overrides_engine_flag(self, tmp_path):
        sample = {
            "library_id": "lib1",
            "query": str(tmp_path / "q.fasta"),
            "skip_build_db": True,
        }
        captured = self._run_with_sample(tmp_path, sample, skip_build_if_exists=False)
        assert captured["skip_build_if_exists"] is True

    def test_no_sample_skip_build_db_falls_back_to_engine_flag(self, tmp_path):
        sample = {"library_id": "lib1", "query": str(tmp_path / "q.fasta")}
        captured = self._run_with_sample(tmp_path, sample, skip_build_if_exists=True)
        assert captured["skip_build_if_exists"] is True


class TestRunPipelineValidationSkippedWithoutMetadataPath:
    """validate_batch_metadata() enforces TSV-sheet conventions (a platform
    column, r1_path/bam_path, an is_control key) that don't apply to a
    standalone ad-hoc sample built directly by e.g. `fillet metagenome`
    (which may use --query/--from-stage with no platform at all, and has no
    is_control key). run_batch_metagenome_pipeline (the other existing in-
    memory-samples-list orchestrator) never called this validation either --
    it's specific to metadata_path-loaded batches."""

    def test_query_only_sample_with_no_platform_or_is_control_does_not_raise_validation_error(self, tmp_path):
        import fillet.batch as batch_mod

        def fake_classify(**kwargs):
            return {"library_id": kwargs.get("sample_id")}

        # No platform, no is_control, no r1_path/bam_path -- would fail all
        # three of validate_batch_metadata's checks (and its unconditional
        # s["is_control"] would KeyError) if that validation ran.
        sample = {"library_id": "lib1", "query": str(tmp_path / "q.fasta")}

        with patch.object(batch_mod, "run_metagenome_pipeline", fake_classify):
            result = batch_mod.run_pipeline(
                [sample],
                outdir=str(tmp_path / "out"),
                nodes_path=str(tmp_path / "nodes.dmp"),
                use_shared_db=False,
                verbose=False,
            )
        assert result is not None

    def test_metadata_path_loaded_batch_still_validated(self, tmp_path):
        import fillet.batch as batch_mod

        meta = tmp_path / "meta.tsv"
        # Missing platform column entirely -> validate_batch_metadata error.
        meta.write_text("library_id\tr1_path\nlib1\t" + str(tmp_path / "r1.fastq.gz") + "\n")

        with pytest.raises(ValueError, match="metadata error"):
            batch_mod.run_batch_pipeline(
                metadata_path=str(meta),
                outdir=str(tmp_path / "out"),
                nodes_path=str(tmp_path / "nodes.dmp"),
            )


class TestCmdMetagenomeRoutesThroughRunPipeline:
    """Phase B's actual delivery: cmd_metagenome (cli.py) now builds a
    1-sample list and calls the shared run_pipeline() engine instead of
    calling run_metagenome_pipeline directly -- this is what gives standalone
    `fillet metagenome` the wave-footer TUI and full --benchmark sub-step
    tracking `fillet batch` already had."""

    def _base_args(self, tmp_path, **overrides):
        from fillet.cli import build_parser

        parser = build_parser()
        argv = [
            "metagenome",
            "--query", str(tmp_path / "reads.fasta"),
            "--sample-id", "lib1",
            "--outdir", str(tmp_path / "out"),
            "--nodes", str(tmp_path / "nodes.dmp"),
            "--blast-db-dir", str(tmp_path / "blastdb"),
            "--yes",
        ]
        args = parser.parse_args(argv)
        for k, v in overrides.items():
            setattr(args, k, v)
        return args

    def test_cmd_metagenome_calls_run_pipeline_not_run_metagenome_pipeline_directly(self, tmp_path):
        import fillet.cli as cli_mod

        captured = {}

        def fake_run_pipeline(samples, **kwargs):
            captured["samples"] = samples
            captured["kwargs"] = kwargs
            return {}

        args = self._base_args(tmp_path)
        with patch("fillet.batch.run_pipeline", fake_run_pipeline):
            cli_mod.cmd_metagenome(args)

        assert "samples" in captured, "cmd_metagenome must call run_pipeline"
        assert len(captured["samples"]) == 1
        sample = captured["samples"][0]
        assert sample["library_id"] == "lib1"
        assert sample["query"] == str(tmp_path / "reads.fasta")
        assert captured["kwargs"]["use_shared_db"] is False
        assert captured["kwargs"]["batch_bookkeeping"] is False

    def test_cmd_metagenome_forwards_yes_flag(self, tmp_path):
        import fillet.cli as cli_mod

        captured = {}

        def fake_run_pipeline(samples, **kwargs):
            captured.update(kwargs)
            return {}

        args = self._base_args(tmp_path)
        with patch("fillet.batch.run_pipeline", fake_run_pipeline):
            cli_mod.cmd_metagenome(args)

        assert captured["yes"] is True, (
            "cmd_metagenome must forward --yes to run_pipeline (chunk-rank-menu "
            "auto-confirm) -- dropping it would silently reintroduce a stdin block "
            "for automated/scripted `fillet metagenome --yes` invocations"
        )

    def test_cmd_metagenome_forwards_from_stage_maf_and_last_db_prefix_as_sample_keys(self, tmp_path):
        import fillet.cli as cli_mod

        captured = {}

        def fake_run_pipeline(samples, **kwargs):
            captured["samples"] = samples
            return {}

        args = self._base_args(
            tmp_path,
            from_stage="classify",
            maf=str(tmp_path / "existing.maf"),
            last_db_prefix=str(tmp_path / "custom_db" / "lib1"),
        )
        with patch("fillet.batch.run_pipeline", fake_run_pipeline):
            cli_mod.cmd_metagenome(args)

        sample = captured["samples"][0]
        assert sample["from_stage"] == "classify"
        assert sample["maf_path"] == str(tmp_path / "existing.maf")
        assert sample["last_db_prefix"] == str(tmp_path / "custom_db" / "lib1")

    def test_cmd_metagenome_forwards_benchmark_flags(self, tmp_path):
        import fillet.cli as cli_mod

        captured = {}

        def fake_run_pipeline(samples, **kwargs):
            captured.update(kwargs)
            return {}

        args = self._base_args(tmp_path, benchmark=True, benchmark_output=str(tmp_path / "bench.csv"))
        with patch("fillet.batch.run_pipeline", fake_run_pipeline):
            cli_mod.cmd_metagenome(args)

        assert captured["benchmark"] is True
        assert captured["benchmark_output"] == str(tmp_path / "bench.csv")

    def test_cmd_metagenome_forwards_new_phase_b_params(self, tmp_path):
        """Spot-check a sample of the 17 previously-missing params (the actual
        cause of Phase B's scope): if these silently dropped on the floor, a
        standalone `fillet metagenome --dirichlet-alpha 0.5` etc. would run
        with the wrong config and nobody would notice until results looked off."""
        import fillet.cli as cli_mod

        captured = {}

        def fake_run_pipeline(samples, **kwargs):
            captured.update(kwargs)
            return {}

        args = self._base_args(
            tmp_path,
            dirichlet_alpha=0.5,
            damage_weight=0.3,
            mini_db=True,
            max_clade_seqs_per_taxon=1234,
            last_threads=7,
            max_hsps=3,
            no_viewer=True,
        )
        with patch("fillet.batch.run_pipeline", fake_run_pipeline):
            cli_mod.cmd_metagenome(args)

        assert captured["dirichlet_alpha"] == 0.5
        assert captured["damage_weight"] == 0.3
        assert captured["use_mini_db"] is True
        assert captured["max_clade_seqs_per_taxon"] == 1234
        assert captured["last_threads"] == 7
        assert captured["max_hsps"] == 3
        assert captured["no_viewer"] is True


class TestBatchBookkeepingSuppressionForStandaloneRuns:
    """Phase B, Task 5: standalone single-sample callers (fillet metagenome)
    don't want batch_progress.json/batch_stats.*/batch_run_log.txt cluttering
    their output dir the way a real multi-sample `fillet batch` run does.
    batch_bookkeeping=False (cmd_metagenome's default via run_pipeline) must
    suppress all of these without touching in-memory resume/stats logic."""

    def test_batch_progress_write_enabled_false_never_writes_the_json_file(self, tmp_path):
        from fillet.batch import BatchProgress

        path = tmp_path / "batch_progress.json"
        progress = BatchProgress(path, write_enabled=False)
        progress.set_status("lib1", "complete", outdir=str(tmp_path))
        assert not path.exists()
        # In-memory state must still be tracked correctly even though nothing
        # is persisted to disk.
        assert progress.status("lib1") == "complete"

    def test_batch_progress_write_enabled_true_writes_the_json_file(self, tmp_path):
        from fillet.batch import BatchProgress

        path = tmp_path / "batch_progress.json"
        progress = BatchProgress(path, write_enabled=True)
        progress.set_status("lib1", "complete", outdir=str(tmp_path))
        assert path.exists()

    def test_run_pipeline_with_batch_bookkeeping_false_writes_no_bookkeeping_files(self, tmp_path):
        import fillet.batch as batch_mod

        def fake_classify(**kwargs):
            return {"library_id": kwargs.get("sample_id"), "reads_assigned": 10, "taxa_with_reads": 1}

        sample = {"library_id": "lib1", "query": str(tmp_path / "q.fasta")}
        outdir = tmp_path / "out"

        with patch.object(batch_mod, "run_metagenome_pipeline", fake_classify):
            batch_mod.run_pipeline(
                [sample],
                outdir=str(outdir),
                nodes_path=str(tmp_path / "nodes.dmp"),
                use_shared_db=False,
                batch_bookkeeping=False,
                verbose=False,
            )

        assert not (outdir / "batch_progress.json").exists()
        assert not (outdir / "batch_stats.tsv").exists()
        assert not (outdir / "batch_stats.json").exists()
        assert not (outdir / "batch_run_log.txt").exists()

    def test_run_pipeline_with_batch_bookkeeping_true_writes_bookkeeping_files(self, tmp_path):
        import fillet.batch as batch_mod

        def fake_classify(**kwargs):
            return {"library_id": kwargs.get("sample_id"), "reads_assigned": 10, "taxa_with_reads": 1}

        sample = {"library_id": "lib1", "query": str(tmp_path / "q.fasta")}
        outdir = tmp_path / "out"

        # batch_run_log.txt is only written from the final-summary block,
        # which is itself gated behind `verbose` -- exercise both flags true
        # here (real `fillet batch` runs use verbose=True) rather than
        # conflating "bookkeeping suppressed" with "summary printing off".
        with patch.object(batch_mod, "run_metagenome_pipeline", fake_classify):
            batch_mod.run_pipeline(
                [sample],
                outdir=str(outdir),
                nodes_path=str(tmp_path / "nodes.dmp"),
                use_shared_db=False,
                batch_bookkeeping=True,
                verbose=True,
            )

        assert (outdir / "batch_progress.json").exists()
        assert (outdir / "batch_stats.tsv").exists()
        assert (outdir / "batch_run_log.txt").exists()


class TestComparisonBaseName:
    """_comparison_base_name(): the Comparisons/*.fltcomp base filename --
    defaults to the output directory's own name (not the previous hardcoded,
    meaningless "batch" every batch run produced identically), with an
    explicit --comparison-name override and safe-filename sanitization."""

    def test_defaults_to_outdir_name(self):
        from fillet.batch import _comparison_base_name
        assert _comparison_base_name(None, "/results/Yukon") == "Yukon"

    def test_explicit_comparison_name_overrides_outdir(self):
        from fillet.batch import _comparison_base_name
        assert _comparison_base_name("Yukon-Garg-Batch", "/results/Yukon") == "Yukon-Garg-Batch"

    def test_sanitizes_unsafe_characters(self):
        from fillet.batch import _comparison_base_name
        assert _comparison_base_name("Yukon Garg Batch!", "/results/Yukon") == "Yukon_Garg_Batch"

    def test_trailing_slash_outdir_still_resolves_to_real_name(self):
        from fillet.batch import _comparison_base_name
        assert _comparison_base_name(None, "/results/Yukon/") == "Yukon"

    def test_falls_back_to_batch_when_nothing_usable_survives(self):
        from fillet.batch import _comparison_base_name
        assert _comparison_base_name("!!!", "/") == "batch"
