"""`fillet batch-metagenome` and `fillet workflow` must forward every flag they
advertise to the per-sample pipeline, exactly as `fillet metagenome` /
`fillet classify` would apply it. The heavy stages are mocked; assertions are
on the arguments they receive."""

from __future__ import annotations

from pathlib import Path
from unittest.mock import MagicMock

from fillet import cli
from fillet.cli import apply_mode_profile, build_parser, load_config


def _write_nodes(tmp_path: Path) -> str:
    p = tmp_path / "nodes.dmp"
    p.write_text(
        "1\t|\t1\t|\tno rank\t|\n9999\t|\t1\t|\tspecies\t|\n", encoding="utf-8"
    )
    return str(p)


def _batch_tsv(tmp_path: Path) -> Path:
    outdir = tmp_path / "s1"
    outdir.mkdir()
    fasta = outdir / "s1.fasta"
    fasta.write_text(">r1\nACGT\n", encoding="utf-8")
    tsv = tmp_path / "samples.tsv"
    tsv.write_text(
        "sample_id\toutdir\tgroup_id\tquery\n"
        f"s1\t{outdir}\tg1\t{fasta}\n",
        encoding="utf-8",
    )
    return tsv


class TestBatchMetagenomeForwardsMode:
    def _run(self, tmp_path, monkeypatch, extra):
        pipeline = MagicMock(return_value={})
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline)
        monkeypatch.setattr(
            "fillet.metagenome.run_screening_phase",
            MagicMock(return_value={"query": str(tmp_path / "s1" / "s1.fasta"),
                                    "raw_taxids": {"9999"}, "preprocess_stats": {}}),
        )
        argv = [
            "batch-metagenome", "--samples", str(_batch_tsv(tmp_path)),
            "--shared-db-dir", str(tmp_path / "shared"),
            "--nodes", _write_nodes(tmp_path), "--names", str(tmp_path / "names.dmp"),
            "--kraken-db", str(tmp_path / "kdb"), "--blast-db-dir", "/fake/blast",
            "--yes", *extra,
        ]
        args = build_parser().parse_args(argv)
        assert cli.cmd_batch_metagenome(args) == 0
        return pipeline

    def test_mode_reaches_per_sample_pipeline(self, tmp_path, monkeypatch):
        pipeline = self._run(tmp_path, monkeypatch, ["--mode", "animal-mito"])
        assert pipeline.call_count >= 1
        for c in pipeline.call_args_list:
            assert c.kwargs["mode"] == "animal-mito"
        assert apply_mode_profile(load_config(None), "animal-mito") != load_config(None)

    def test_default_mode_is_auto(self, tmp_path, monkeypatch):
        pipeline = self._run(tmp_path, monkeypatch, [])
        for c in pipeline.call_args_list:
            assert c.kwargs["mode"] == "auto"

    def test_blast_db_dir_and_lca_toggles_still_forwarded(self, tmp_path, monkeypatch):
        pipeline = self._run(
            tmp_path, monkeypatch, ["--suppress-unclassified-nodes"]
        )
        kw = pipeline.call_args_list[0].kwargs
        assert str(kw["blast_db_dir"]) == "/fake/blast"
        assert kw["lca_overrides"]["suppress_unclassified_nodes"] is True


class TestWorkflowForwardsToClassify:
    def _run(self, tmp_path, monkeypatch, extra):
        classify = MagicMock(return_value=0)
        monkeypatch.setattr(cli, "cmd_classify", classify)
        monkeypatch.setattr(cli, "run_chunked_alignment", MagicMock())
        q = tmp_path / "q.fasta"
        q.write_text(">r1\nACGT\n", encoding="utf-8")
        argv = [
            "workflow", "--aligner", "last", "--query", str(q),
            "--sample-id", "s1", "--outdir", str(tmp_path / "out"),
            "--last-db-prefix", str(tmp_path / "db" / "lastdb"),
            "--acc2taxid", str(tmp_path / "a2t.tsv"),
            "--nodes", _write_nodes(tmp_path), "--names", str(tmp_path / "names.dmp"),
            "--yes", *extra,
        ]
        args = build_parser().parse_args(argv)
        assert cli.cmd_workflow(args) == 0
        assert classify.call_count == 1
        return classify.call_args.args[0]

    def test_mode_reaches_classify(self, tmp_path, monkeypatch):
        ca = self._run(tmp_path, monkeypatch, ["--mode", "plant-chloroplast"])
        assert ca.mode == "plant-chloroplast"
        assert apply_mode_profile(load_config(None), ca.mode) != load_config(None)

    def test_lca_toggles_reach_classify(self, tmp_path, monkeypatch):
        ca = self._run(
            tmp_path, monkeypatch,
            ["--suppress-unclassified-nodes", "--no-cross-clade-graduated"],
        )
        assert ca.suppress_unclassified_nodes is True
        assert ca.cross_clade_graduated_off is True

    def test_last_db_prefix_reaches_classify_for_uniweight_discovery(
        self, tmp_path, monkeypatch
    ):
        ca = self._run(tmp_path, monkeypatch, [])
        assert ca.last_db_prefix == str(tmp_path / "db" / "lastdb")
        assert ca.blast_db_dir is None
        assert ca.mode == "auto"

    def test_uniqweight_flags_still_forwarded(self, tmp_path, monkeypatch):
        ca = self._run(
            tmp_path, monkeypatch,
            ["--no-uniqweight", "--uniqueness-index", "/x/u.db"],
        )
        assert ca.no_uniweight is True
        assert ca.uniqueness_index == "/x/u.db"
