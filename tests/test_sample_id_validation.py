"""Sample IDs become folder and file names (RunData/<id>/, Analyses/<id>/,
Libraries/<id>.fillet); IDs that would nest, escape or hide those paths are
rejected up front with a clear error."""
from __future__ import annotations

import pytest

from fillet.batchmeta import sample_id_errors, sample_id_folder_problem


@pytest.mark.parametrize("bad", ["", "   ", None, "site/depth", "a\\b", "..", ".hidden", "a\tb", "x\ny", "z\x7f"])
def test_unusable_ids_are_rejected(bad):
    assert sample_id_folder_problem(bad)


@pytest.mark.parametrize("ok", ["S1", "LBL-1p_A", "sample 1", "café.2", "a.b", "H14-P1-Enr"])
def test_ordinary_ids_are_accepted(ok):
    assert sample_id_folder_problem(ok) is None


def test_error_names_the_id_and_the_reason():
    (err,) = sample_id_errors(["site/depth"], "library_id")
    assert "'site/depth'" in err and "library_id" in err and "separator" in err


def test_run_metagenome_pipeline_refuses_before_creating_anything(tmp_path):
    from fillet.metagenome import run_metagenome_pipeline

    with pytest.raises(ValueError, match="cannot be used as a folder name"):
        run_metagenome_pipeline(
            query=str(tmp_path / "q.fasta"), sample_id="../escape", outdir=tmp_path / "out",
            nodes_path=str(tmp_path / "nodes.dmp"), verbose=False,
        )
    assert not (tmp_path / "out").exists()


def test_batch_run_pipeline_refuses_a_bad_library_id(tmp_path):
    import fillet.batch as batch_mod

    with pytest.raises(ValueError, match="sample ID error"):
        batch_mod.run_pipeline(
            [{"library_id": "a/b", "r1_path": "r1.fastq.gz"}],
            outdir=str(tmp_path / "out"), nodes_path=str(tmp_path / "nodes.dmp"),
            use_shared_db=False, yes=True, verbose=False,
        )


def test_batch_run_pipeline_refuses_a_bad_replicate_group_name(tmp_path):
    import fillet.batch as batch_mod

    with pytest.raises(ValueError, match="sample ID error"):
        batch_mod.run_pipeline(
            [{"library_id": "L1", "r1_path": "r1.fastq.gz", "merged_sample": ".."}],
            outdir=str(tmp_path / "out"), nodes_path=str(tmp_path / "nodes.dmp"),
            use_shared_db=False, yes=True, verbose=False,
        )


def test_batch_metagenome_library_function_refuses(tmp_path):
    from fillet.metagenome import run_batch_metagenome_pipeline

    with pytest.raises(ValueError, match="cannot be used as a folder name"):
        run_batch_metagenome_pipeline(
            [{"sample_id": "x/y", "outdir": str(tmp_path / "o")}],
            shared_db_outdir=tmp_path / "db", nodes_path=str(tmp_path / "nodes.dmp"),
        )


def test_cli_metagenome_reports_a_clean_error(tmp_path, capsys):
    from fillet.cli import main

    rc = main(["metagenome", "--sample-id", "a/b", "--query", str(tmp_path / "q.fasta"),
               "--outdir", str(tmp_path / "out"), "--nodes", str(tmp_path / "nodes.dmp")])
    assert rc == 1
    assert "cannot be used as a folder name" in capsys.readouterr().err


def test_cli_batch_metagenome_reports_a_clean_error(tmp_path, capsys):
    from fillet.cli import main

    sheet = tmp_path / "sheet.tsv"
    sheet.write_text(f"sample_id\toutdir\tquery\nS1\t{tmp_path}/o\tq.fa\n..\t{tmp_path}/o\tq.fa\n",
                     encoding="utf-8")
    rc = main(["batch-metagenome", "--samples", str(sheet), "--shared-db-dir", str(tmp_path / "db"),
               "--nodes", str(tmp_path / "nodes.dmp")])
    assert rc == 1
    assert "'..'" in capsys.readouterr().err


def test_rebuild_finds_per_sample_exports_nested_deeper(tmp_path):
    from fillet.report import rebuild_combined_exports, write_sample_exports
    from fillet.relic_lca import ReadAssignment
    from fillet.taxonomy import Taxon, Taxonomy

    tax = Taxonomy({"1": Taxon(taxid="1", parent="1", rank="root", name="root"),
                    "9606": Taxon(taxid="9606", parent="1", rank="species", name="Homo sapiens")},
                   root_taxid="1")
    a = ReadAssignment(
        read_id="r1", sample_id="S1", assigned_taxid="9606", assigned_name="Homo sapiens",
        assigned_rank="species", posterior=0.9, entropy=0.1, status="assigned", reason="",
        n_hits_raw=1, n_hits_used=1, best_hit_taxid="9606", best_hit_name="Homo sapiens",
        best_bitscore=80.0, best_pident=98.0, best_qcov=1.0,
    )
    write_sample_exports(tmp_path / "Analyses" / "site" / "S1", ["S1"], [], [a], tax, lock_dir=tmp_path)
    rebuild_combined_exports(tmp_path)
    assert "\tS1\t" in (tmp_path / "fillet_read2tax.tsv").read_text(encoding="utf-8")
