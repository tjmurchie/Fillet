"""Tests for fillet.palaeo_dbfetch -- the `fillet build-palaeo-db` orchestration
module: the 4 auto-download helpers (PHYLACINE/FosSahul/Packrat Midden/MEGA14C),
the geoBoundaries auto-download+simplify prerequisite, the combine/UNION step
(the one genuinely missing piece this module adds), manifest-writing wiring, and
the build_palaeo_db() orchestrator itself (resume/force/partial-failure).

No real network calls -- every urllib/subprocess/git call is mocked.
"""
from __future__ import annotations

import json
import sqlite3
import urllib.error
import zipfile
from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest

from fillet.palaeo_db import PalaeoRecord, read_builtin_palaeo_db, write_builtin_palaeo_db
from fillet.palaeo_dbfetch import (
    ALL_PALAEO_SOURCES,
    ExistingPalaeoDbError,
    PackratAutoDownloadBlockedError,
    PalaeoSourceDownloadError,
    _PACKRAT_EXPECTED_FILES,
    build_palaeo_db,
    combine_palaeo_sources,
    default_builtin_db_path,
    download_fossahul,
    download_mega14c,
    download_packrat_midden,
    download_phylacine,
    ensure_geoboundaries,
)


class _FakeResponse:
    """Minimal stand-in for urllib.request.urlopen()'s context-manager result."""

    def __init__(self, data: bytes):
        self._data = data

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False

    def read(self):
        return self._data


def _record(taxon_name="Ursus arctos", source="TestSource", **kwargs) -> PalaeoRecord:
    defaults = dict(
        record_type="occurrence_point",
        source=source,
        source_license="CC0",
        source_citation="Test citation",
        lat=45.0,
        lon=-100.0,
    )
    defaults.update(kwargs)
    return PalaeoRecord(taxon_name=taxon_name, **defaults)


# ---------------------------------------------------------------------------
# download_phylacine
# ---------------------------------------------------------------------------

class TestDownloadPhylacine:
    def test_skips_clone_if_marker_already_present(self, tmp_path):
        dest = tmp_path / "phylacine"
        marker_dir = dest / "Data" / "Traits"
        marker_dir.mkdir(parents=True)
        (marker_dir / "Trait_data.csv").write_text("Binomial.1.2\n")
        with patch("fillet.palaeo_dbfetch.subprocess.run") as mock_run:
            result = download_phylacine(dest, verbose=False)
        mock_run.assert_not_called()
        assert result == dest

    def test_raises_if_git_not_on_path(self, tmp_path):
        with patch("fillet.palaeo_dbfetch.shutil.which", return_value=None):
            with pytest.raises(PalaeoSourceDownloadError, match="git"):
                download_phylacine(tmp_path / "phylacine", verbose=False)

    def test_raises_if_dest_nonempty_without_marker(self, tmp_path):
        dest = tmp_path / "phylacine"
        dest.mkdir()
        (dest / "some_other_file.txt").write_text("x")
        with patch("fillet.palaeo_dbfetch.shutil.which", return_value="/usr/bin/git"):
            with pytest.raises(PalaeoSourceDownloadError, match="non-empty"):
                download_phylacine(dest, verbose=False)

    def test_success_clones_and_verifies_marker(self, tmp_path):
        dest = tmp_path / "phylacine"

        def fake_clone(cmd, **kwargs):
            marker_dir = dest / "Data" / "Traits"
            marker_dir.mkdir(parents=True)
            (marker_dir / "Trait_data.csv").write_text("Binomial.1.2\n")
            return MagicMock(returncode=0, stderr=b"")

        with patch("fillet.palaeo_dbfetch.shutil.which", return_value="/usr/bin/git"), \
             patch("fillet.palaeo_dbfetch.subprocess.run", side_effect=fake_clone) as mock_run:
            result = download_phylacine(dest, verbose=False)
        mock_run.assert_called_once()
        assert result == dest
        assert (dest / "Data" / "Traits" / "Trait_data.csv").exists()

    def test_raises_on_nonzero_clone_returncode(self, tmp_path):
        dest = tmp_path / "phylacine"
        with patch("fillet.palaeo_dbfetch.shutil.which", return_value="/usr/bin/git"), \
             patch("fillet.palaeo_dbfetch.subprocess.run",
                   return_value=MagicMock(returncode=128, stderr=b"fatal: boom")):
            with pytest.raises(PalaeoSourceDownloadError, match="boom"):
                download_phylacine(dest, verbose=False)

    def test_raises_if_clone_succeeds_but_marker_still_missing(self, tmp_path):
        dest = tmp_path / "phylacine"
        with patch("fillet.palaeo_dbfetch.shutil.which", return_value="/usr/bin/git"), \
             patch("fillet.palaeo_dbfetch.subprocess.run", return_value=MagicMock(returncode=0, stderr=b"")):
            with pytest.raises(PalaeoSourceDownloadError, match="still missing"):
                download_phylacine(dest, verbose=False)


# ---------------------------------------------------------------------------
# download_fossahul / download_mega14c (both go through _figshare_download_file)
# ---------------------------------------------------------------------------

class TestFigshareDownloadHelpers:
    def test_fossahul_skips_download_if_dest_exists(self, tmp_path):
        dest = tmp_path / "FosSahul2.0.csv"
        dest.write_text("already here")
        with patch("fillet.palaeo_dbfetch.urllib.request.urlopen") as mock_urlopen:
            result = download_fossahul(dest, verbose=False)
        mock_urlopen.assert_not_called()
        assert result == dest
        assert dest.read_text() == "already here"

    def test_fossahul_downloads_matching_file(self, tmp_path):
        dest = tmp_path / "FosSahul2.0.csv"
        meta = {
            "files": [
                {"name": "TimeBins.csv", "download_url": "https://example.org/timebins.csv", "size": 100},
                {"name": "FosSahul2.0.csv", "download_url": "https://example.org/fossahul.csv", "size": 200},
            ]
        }

        def fake_urlretrieve(url, tmp_dest):
            assert url == "https://example.org/fossahul.csv"
            Path(tmp_dest).write_text("genus,species\nUrsus,arctos\n")

        with patch("fillet.palaeo_dbfetch.urllib.request.urlopen",
                   return_value=_FakeResponse(json.dumps(meta).encode("utf-8"))), \
             patch("fillet.palaeo_dbfetch.urllib.request.urlretrieve", side_effect=fake_urlretrieve):
            result = download_fossahul(dest, verbose=False)
        assert result == dest
        assert dest.exists()
        assert "Ursus" in dest.read_text()

    def test_mega14c_downloads_matching_file(self, tmp_path):
        dest = tmp_path / "MEGA14C_Dataset_figshare.xlsx"
        meta = {"files": [{"name": "MEGA14C_Dataset_figshare.xlsx",
                            "download_url": "https://example.org/mega14c.xlsx", "size": 300}]}

        def fake_urlretrieve(url, tmp_dest):
            Path(tmp_dest).write_bytes(b"fake-xlsx-bytes")

        with patch("fillet.palaeo_dbfetch.urllib.request.urlopen",
                   return_value=_FakeResponse(json.dumps(meta).encode("utf-8"))), \
             patch("fillet.palaeo_dbfetch.urllib.request.urlretrieve", side_effect=fake_urlretrieve):
            result = download_mega14c(dest, verbose=False)
        assert result == dest
        assert dest.read_bytes() == b"fake-xlsx-bytes"

    def test_raises_if_expected_filename_not_in_figshare_listing(self, tmp_path):
        dest = tmp_path / "FosSahul2.0.csv"
        meta = {"files": [{"name": "SomethingElse.csv", "download_url": "https://example.org/x.csv"}]}
        with patch("fillet.palaeo_dbfetch.urllib.request.urlopen",
                   return_value=_FakeResponse(json.dumps(meta).encode("utf-8"))):
            with pytest.raises(PalaeoSourceDownloadError, match="SomethingElse.csv"):
                download_fossahul(dest, verbose=False)


# ---------------------------------------------------------------------------
# download_packrat_midden -- confirmed blocked by ScienceBase's Cloudflare
# bot-challenge in real life (2026-09-21); tested here via mocks either way.
# ---------------------------------------------------------------------------

class TestDownloadPackratMidden:
    def test_skips_download_if_all_expected_files_present(self, tmp_path):
        dest = tmp_path / "packrat"
        dest.mkdir()
        for name in _PACKRAT_EXPECTED_FILES:
            (dest / name).write_text("x")
        with patch("fillet.palaeo_dbfetch.urllib.request.urlopen") as mock_urlopen:
            result = download_packrat_midden(dest, verbose=False)
        mock_urlopen.assert_not_called()
        assert result == dest

    def test_http_error_raises_blocked_error(self, tmp_path):
        dest = tmp_path / "packrat"
        with patch("fillet.palaeo_dbfetch.urllib.request.urlopen",
                   side_effect=urllib.error.HTTPError("url", 403, "Forbidden", {}, None)):
            with pytest.raises(PackratAutoDownloadBlockedError, match="Cloudflare"):
                download_packrat_midden(dest, verbose=False)

    def test_non_json_response_raises_blocked_error(self, tmp_path):
        """Real confirmed behavior (2026-09-21): ScienceBase returns a 200-shaped-ish
        Cloudflare 'Just a moment...' HTML challenge page, not necessarily a
        clean HTTPError -- must still be caught, not crash with a raw
        JSONDecodeError."""
        dest = tmp_path / "packrat"
        with patch("fillet.palaeo_dbfetch.urllib.request.urlopen",
                   return_value=_FakeResponse(b"<html>Just a moment...</html>")):
            with pytest.raises(PackratAutoDownloadBlockedError):
                download_packrat_midden(dest, verbose=False)

    def test_success_downloads_and_extracts_zip(self, tmp_path):
        dest = tmp_path / "packrat"
        meta = {"files": [{"name": "csv_data_tables.zip", "url": "https://example.org/packrat.zip"}]}

        def fake_urlretrieve(url, zip_dest):
            with zipfile.ZipFile(zip_dest, "w") as zf:
                for name in _PACKRAT_EXPECTED_FILES:
                    zf.writestr(name, "col1,col2\n1,2\n")

        with patch("fillet.palaeo_dbfetch.urllib.request.urlopen",
                   return_value=_FakeResponse(json.dumps(meta).encode("utf-8"))), \
             patch("fillet.palaeo_dbfetch.urllib.request.urlretrieve", side_effect=fake_urlretrieve):
            result = download_packrat_midden(dest, verbose=False)
        assert result == dest
        for name in _PACKRAT_EXPECTED_FILES:
            assert (dest / name).exists()

    def test_no_zip_entry_raises(self, tmp_path):
        dest = tmp_path / "packrat"
        meta = {"files": [{"name": "readme.txt", "url": "https://example.org/readme.txt"}]}
        with patch("fillet.palaeo_dbfetch.urllib.request.urlopen",
                   return_value=_FakeResponse(json.dumps(meta).encode("utf-8"))):
            with pytest.raises(PalaeoSourceDownloadError, match="no .zip entry|\\.zip"):
                download_packrat_midden(dest, verbose=False)

    def test_missing_files_after_extraction_raises(self, tmp_path):
        dest = tmp_path / "packrat"
        meta = {"files": [{"name": "csv_data_tables.zip", "url": "https://example.org/packrat.zip"}]}

        def fake_urlretrieve(url, zip_dest):
            with zipfile.ZipFile(zip_dest, "w") as zf:
                zf.writestr(_PACKRAT_EXPECTED_FILES[0], "col1,col2\n1,2\n")  # only 1 of 4

        with patch("fillet.palaeo_dbfetch.urllib.request.urlopen",
                   return_value=_FakeResponse(json.dumps(meta).encode("utf-8"))), \
             patch("fillet.palaeo_dbfetch.urllib.request.urlretrieve", side_effect=fake_urlretrieve):
            with pytest.raises(PalaeoSourceDownloadError, match="still missing"):
                download_packrat_midden(dest, verbose=False)


# ---------------------------------------------------------------------------
# ensure_geoboundaries
# ---------------------------------------------------------------------------

class TestEnsureGeoboundaries:
    def test_skips_download_if_both_files_present(self, tmp_path):
        (tmp_path / "gb_metadata_all.json").write_text("[]")
        (tmp_path / "geoBoundariesCGAZ_ADM0_simplified.geojson").write_text('{"type":"FeatureCollection","features":[]}')
        with patch("fillet.palaeo_dbfetch.urllib.request.urlopen") as mock_urlopen, \
             patch("fillet.palaeo_dbfetch.urllib.request.urlretrieve") as mock_urlretrieve:
            result = ensure_geoboundaries(tmp_path, verbose=False)
        mock_urlopen.assert_not_called()
        mock_urlretrieve.assert_not_called()
        assert result["metadata_path"] == tmp_path / "gb_metadata_all.json"
        assert result["geojson_path"] == tmp_path / "geoBoundariesCGAZ_ADM0_simplified.geojson"

    def test_downloads_and_simplifies(self, tmp_path):
        metadata_bytes = json.dumps([{"boundaryISO": "USA", "Continent": "Northern America"}]).encode("utf-8")
        raw_fc = {
            "type": "FeatureCollection",
            "features": [
                {
                    "type": "Feature",
                    "properties": {"iso3": "USA", "name": "United States"},
                    "geometry": {
                        "type": "Polygon",
                        "coordinates": [[[0, 0], [0, 1], [1, 1], [1, 0], [0, 0]]],
                    },
                }
            ],
        }

        def fake_urlretrieve(url, dest):
            Path(dest).write_text(json.dumps(raw_fc))

        with patch("fillet.palaeo_dbfetch.urllib.request.urlopen",
                   return_value=_FakeResponse(metadata_bytes)), \
             patch("fillet.palaeo_dbfetch.urllib.request.urlretrieve", side_effect=fake_urlretrieve):
            result = ensure_geoboundaries(tmp_path, verbose=False)

        assert result["metadata_path"].exists()
        assert json.loads(result["metadata_path"].read_text())[0]["boundaryISO"] == "USA"
        assert result["geojson_path"].exists()
        simplified = json.loads(result["geojson_path"].read_text())
        assert len(simplified["features"]) == 1
        assert simplified["features"][0]["geometry"]["type"] == "Polygon"
        # the raw (unsimplified) download must be kept, not auto-deleted
        assert (tmp_path / "geoBoundariesCGAZ_ADM0.geojson").exists()


# ---------------------------------------------------------------------------
# combine_palaeo_sources -- the one genuinely missing piece
# ---------------------------------------------------------------------------

class TestCombinePalaeoSources:
    def test_combines_and_dedups_exact_duplicate_rows(self, tmp_path):
        rec1 = _record(taxon_name="Ursus arctos", source="A")
        rec2 = _record(taxon_name="Bison bison", source="A", lat=50.0, lon=-90.0)
        rec2_dup = _record(taxon_name="Bison bison", source="A", lat=50.0, lon=-90.0)  # identical to rec2
        rec3 = _record(taxon_name="Alces alces", source="B", lat=60.0, lon=-120.0)

        path_a = tmp_path / "A.sqlite"
        path_b = tmp_path / "B.sqlite"
        write_builtin_palaeo_db([rec1, rec2], path_a)
        write_builtin_palaeo_db([rec2_dup, rec3], path_b)

        output_path = tmp_path / "combined.sqlite"
        result = combine_palaeo_sources({"A": path_a, "B": path_b}, output_path)

        assert result["per_source_counts"] == {"A": 2, "B": 2}
        assert result["n_duplicates_removed"] == 1
        assert result["n_total"] == 3

        combined = read_builtin_palaeo_db(output_path)
        assert len(combined) == 3
        names = sorted(r.taxon_name for r in combined)
        assert names == ["Alces alces", "Bison bison", "Ursus arctos"]

    def test_dedup_false_keeps_all_rows(self, tmp_path):
        rec = _record(taxon_name="Ursus arctos", source="A")
        path_a = tmp_path / "A.sqlite"
        path_b = tmp_path / "B.sqlite"
        write_builtin_palaeo_db([rec], path_a)
        write_builtin_palaeo_db([rec], path_b)

        output_path = tmp_path / "combined.sqlite"
        result = combine_palaeo_sources({"A": path_a, "B": path_b}, output_path, dedup=False)
        assert result["n_total"] == 2
        assert result["n_duplicates_removed"] == 0

    def test_different_sources_same_species_both_kept(self, tmp_path):
        """A real species independently confirmed by two different sources (different
        `source` field) must NOT be treated as a duplicate -- see the module's own
        documented dedup-design decision."""
        rec_a = _record(taxon_name="Ursus arctos", source="PBDB", lat=10.0, lon=10.0)
        rec_b = _record(taxon_name="Ursus arctos", source="Neotoma:FAUNMAP", lat=10.0, lon=10.0)
        path_a = tmp_path / "A.sqlite"
        path_b = tmp_path / "B.sqlite"
        write_builtin_palaeo_db([rec_a], path_a)
        write_builtin_palaeo_db([rec_b], path_b)

        output_path = tmp_path / "combined.sqlite"
        result = combine_palaeo_sources({"A": path_a, "B": path_b}, output_path)
        assert result["n_total"] == 2
        assert result["n_duplicates_removed"] == 0


# ---------------------------------------------------------------------------
# build_palaeo_db orchestration
# ---------------------------------------------------------------------------

class TestBuildPalaeoDbOrchestration:
    def test_default_output_resolves_to_packaged_path(self, tmp_path):
        fake_default = tmp_path / "packaged" / "builtin_palaeo.sqlite"
        with patch("fillet.palaeo_dbfetch.default_builtin_db_path", return_value=fake_default), \
             patch("fillet.palaeo_dbfetch.extract_neotoma", return_value=[_record()]):
            result = build_palaeo_db(output=None, sources=["neotoma"], verbose=False)
        assert result["output"] == fake_default
        assert fake_default.exists()

    def test_refuses_to_overwrite_existing_output_without_force(self, tmp_path):
        output = tmp_path / "builtin_palaeo.sqlite"
        output.write_text("pre-existing")
        with patch("fillet.palaeo_dbfetch.extract_neotoma") as mock_extract:
            with pytest.raises(ExistingPalaeoDbError):
                build_palaeo_db(output=output, sources=["neotoma"], verbose=False)
        mock_extract.assert_not_called()

    def test_force_overwrites_existing_output(self, tmp_path):
        output = tmp_path / "builtin_palaeo.sqlite"
        output.write_text("pre-existing")
        with patch("fillet.palaeo_dbfetch.extract_neotoma", return_value=[_record()]):
            result = build_palaeo_db(output=output, sources=["neotoma"], force=True, verbose=False)
        assert result["combine_result"]["n_total"] == 1

    def test_unknown_source_raises_value_error(self, tmp_path):
        with pytest.raises(ValueError, match="Unknown palaeo source"):
            build_palaeo_db(output=tmp_path / "out.sqlite", sources=["not_a_real_source"], verbose=False)

    def test_resume_skips_already_cached_source(self, tmp_path):
        output = tmp_path / "out.sqlite"
        work_dir = tmp_path / "work"
        with patch("fillet.palaeo_dbfetch.extract_neotoma", return_value=[_record(), _record(taxon_name="Bison bison")]) as mock_extract:
            build_palaeo_db(output=output, work_dir=work_dir, sources=["neotoma"], verbose=False)
        assert mock_extract.call_count == 1

        output2 = tmp_path / "out2.sqlite"
        with patch("fillet.palaeo_dbfetch.extract_neotoma") as mock_extract2:
            result = build_palaeo_db(output=output2, work_dir=work_dir, sources=["neotoma"], verbose=False)
        mock_extract2.assert_not_called()
        assert result["source_results"]["neotoma"]["status"] == "skipped_cached"
        assert result["source_results"]["neotoma"]["n_records"] == 2

    def test_force_redoes_cached_source(self, tmp_path):
        output = tmp_path / "out.sqlite"
        work_dir = tmp_path / "work"
        with patch("fillet.palaeo_dbfetch.extract_neotoma", return_value=[_record()]):
            build_palaeo_db(output=output, work_dir=work_dir, sources=["neotoma"], verbose=False)

        output2 = tmp_path / "out2.sqlite"
        with patch("fillet.palaeo_dbfetch.extract_neotoma", return_value=[_record(), _record(taxon_name="X")]) as mock_extract2:
            result = build_palaeo_db(output=output2, work_dir=work_dir, sources=["neotoma"], force=True, verbose=False)
        mock_extract2.assert_called_once()
        assert result["source_results"]["neotoma"]["status"] == "ok"
        assert result["source_results"]["neotoma"]["n_records"] == 2

    def test_one_source_failing_does_not_abort_build(self, tmp_path):
        output = tmp_path / "out.sqlite"
        with patch("fillet.palaeo_dbfetch.extract_neotoma", return_value=[_record()]), \
             patch("fillet.palaeo_dbfetch.download_packrat_midden",
                   side_effect=PackratAutoDownloadBlockedError("Cloudflare bot-challenge")):
            result = build_palaeo_db(output=output, sources=["neotoma", "packrat"], verbose=False)
        assert result["source_results"]["neotoma"]["status"] == "ok"
        assert result["source_results"]["packrat"]["status"] == "failed"
        assert "Cloudflare" in result["source_results"]["packrat"]["error"]
        assert result["combine_result"]["n_total"] == 1

    def test_all_sources_failing_raises(self, tmp_path):
        output = tmp_path / "out.sqlite"
        with patch("fillet.palaeo_dbfetch.extract_neotoma", side_effect=RuntimeError("network down")):
            with pytest.raises(RuntimeError, match="All requested palaeo sources failed"):
                build_palaeo_db(output=output, sources=["neotoma"], verbose=False)
        assert not output.exists()

    def test_manifest_written_and_returned(self, tmp_path):
        output = tmp_path / "out.sqlite"
        with patch("fillet.palaeo_dbfetch.extract_neotoma", return_value=[_record()]):
            result = build_palaeo_db(output=output, sources=["neotoma"], verbose=False)
        manifest_path = result["manifest_path"]
        assert manifest_path.exists()
        data = json.loads(manifest_path.read_text())
        assert data["artifact_type"] == "palaeo_db"
        assert data["n_sequences"] == 1

    def test_geocoder_built_once_and_shared_for_sources_that_need_it(self, tmp_path):
        output = tmp_path / "out.sqlite"
        fake_geocoder = MagicMock()
        with patch("fillet.palaeo_dbfetch.ensure_geoboundaries",
                   return_value={"geojson_path": tmp_path / "g.geojson", "metadata_path": tmp_path / "m.json"}) as mock_ensure, \
             patch("fillet.palaeo_geocode.CountryGeocoder", return_value=fake_geocoder) as mock_geocoder_cls, \
             patch("fillet.palaeo_dbfetch.extract_pbdb", return_value=[_record()]) as mock_pbdb:
            build_palaeo_db(output=output, sources=["pbdb"], verbose=False)
        mock_ensure.assert_called_once()
        mock_geocoder_cls.assert_called_once()
        mock_pbdb.assert_called_once()
        assert mock_pbdb.call_args[0][0] is fake_geocoder

    def test_explicit_geoboundaries_paths_skip_auto_download(self, tmp_path):
        output = tmp_path / "out.sqlite"
        geojson_path = tmp_path / "g.geojson"
        metadata_path = tmp_path / "m.json"
        with patch("fillet.palaeo_dbfetch.ensure_geoboundaries") as mock_ensure, \
             patch("fillet.palaeo_geocode.CountryGeocoder", return_value=MagicMock()), \
             patch("fillet.palaeo_dbfetch.extract_pbdb", return_value=[_record()]):
            build_palaeo_db(
                output=output, sources=["pbdb"],
                geoboundaries_geojson=geojson_path, geoboundaries_metadata=metadata_path,
                verbose=False,
            )
        mock_ensure.assert_not_called()

    def test_sources_not_needing_geocoder_skip_geoboundaries_entirely(self, tmp_path):
        output = tmp_path / "out.sqlite"
        with patch("fillet.palaeo_dbfetch.ensure_geoboundaries") as mock_ensure, \
             patch("fillet.palaeo_dbfetch.extract_neotoma", return_value=[_record()]):
            build_palaeo_db(output=output, sources=["neotoma"], verbose=False)
        mock_ensure.assert_not_called()
