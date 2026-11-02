"""Tests for fillet.simulation -- --simulation mode's ground-truth parsing
and severity-graded scoring (Phase A: header parsing + categorize_call +
per-taxon aggregation, ahead of CLI/GUI wiring)."""
from __future__ import annotations

import gzip
import sqlite3
import textwrap

import pytest

from fillet.simulation import (
    SIMULATION_METADATA_FIELDS,
    REASON_ACCEPTED_SISTER_SPECIES,
    REASON_TAXONOMIC_INSTABILITY,
    TAXONOMIC_EQUIVALENCES,
    GroundTruthManifest,
    SimCategory,
    TP_LIKE_CATEGORIES,
    TaxonSimSummary,
    apply_input_read_counts,
    build_ground_truth_from_read_ids,
    build_ground_truth_from_reads,
    categorize_call,
    fp_specificity,
    iter_dedup_dropped_ids,
    iter_fillet_db_read_pairs,
    iter_read_assignment_pairs,
    iter_read_ids,
    load_called_taxids_from_fillet_db,
    load_called_taxids_from_read_assignments,
    load_dedup_dropped_ids,
    load_ground_truth_manifest,
    parse_accession_from_read_id,
    parse_simulation_metadata_file,
    read_scores_to_rows,
    resolve_accession_set,
    resolve_accessions_to_taxid,
    resolve_accessions_via_manifest,
    score_dedup_dropped_as_tn,
    score_reads,
    score_simulation,
    score_simulation_from_read_rows,
    simulation_metadata_to_rows,
    summarize_by_true_taxon,
    taxon_summaries_to_rows,
)
from fillet.taxonomy import AmbiguousNameError, Taxon, Taxonomy


# ── Shared synthetic taxonomy fixture ───────────────────────────────────────
#
#            1 (root, no rank)
#          /   \
#        10    11 (phylum B)              -> sibling phylum, unrelated
#      (phylum A)
#        |
#       100    101 (class A2)             -> sibling class, unrelated
#     (class A1)
#        |
#      1000   1001 (order A1b)            -> sibling order, unrelated
#    (order A1a)
#        |
#     10000                                (family A1a1)
#      /   \
#  100000  100010 (genus G2)               -> sister genus, same family
# (genus G1)  \
#   /   \     100011 (species S3, genus G2)
# 100001 100003 (species S2, genus G1 -- sister species)
# (species S1, TRUE)
#   |
# 100002 (strain of S1)
#
# Plus 100021 under order A1b, 100030 under class A2, 100040 under phylum B --
# each a species several ranks away from S1 on a different branch.

@pytest.fixture
def taxonomy() -> Taxonomy:
    taxa = {
        "1":      Taxon("1", "1", "no rank", "root"),
        "10":     Taxon("10", "1", "phylum", "Phylum A"),
        "11":     Taxon("11", "1", "phylum", "Phylum B"),
        "100":    Taxon("100", "10", "class", "Class A1"),
        "101":    Taxon("101", "10", "class", "Class A2"),
        "1000":   Taxon("1000", "100", "order", "Order A1a"),
        "1001":   Taxon("1001", "100", "order", "Order A1b"),
        "10000":  Taxon("10000", "1000", "family", "Family A1a1"),
        "100000": Taxon("100000", "10000", "genus", "Genus G1"),
        "100010": Taxon("100010", "10000", "genus", "Genus G2"),
        "100001": Taxon("100001", "100000", "species", "Species S1"),
        "100003": Taxon("100003", "100000", "species", "Species S2"),
        "100002": Taxon("100002", "100001", "strain", "Strain of S1"),
        "100011": Taxon("100011", "100010", "species", "Species S3"),
        "100021": Taxon("100021", "1001", "species", "Species S4"),
        "100030": Taxon("100030", "101", "species", "Species S5"),
        "100040": Taxon("100040", "11", "species", "Species S6"),
        # Second below-species descendant of S1 (sibling of strain 100002) --
        # for the "two infraspecific taxa of the same species" NEAR_TP case.
        "100004": Taxon("100004", "100001", "subspecies", "Subspecies of S1"),
        # Subfamily branch: family A1a3 -> ONE subfamily -> two sister genera ->
        # two species, for a sister-branch LCA landing on a subfamily rank
        # (both species share the same subfamily, differing only in genus).
        "10002":   Taxon("10002", "1000", "family", "Family A1a3"),
        "100050":  Taxon("100050", "10002", "subfamily", "Subfamily F1"),
        "1000500": Taxon("1000500", "100050", "genus", "Genus GF1"),
        "1000501": Taxon("1000501", "100050", "genus", "Genus GF2"),
        "10005000": Taxon("10005000", "1000500", "species", "Species SF1"),
        "10005010": Taxon("10005010", "1000501", "species", "Species SF2"),
        # Suborder branch: class A1 -> suborder -> two orders -> family/genus/
        # species, for a sister-branch LCA landing on a suborder rank.
        "1002":    Taxon("1002", "100", "suborder", "Suborder O1"),
        "10020":   Taxon("10020", "1002", "order", "Order A1c"),
        "10021":   Taxon("10021", "1002", "order", "Order A1d"),
        "100200":  Taxon("100200", "10020", "family", "Family A1c1"),
        "100210":  Taxon("100210", "10021", "family", "Family A1d1"),
        "1002000": Taxon("1002000", "100200", "genus", "Genus GO1"),
        "1002100": Taxon("1002100", "100210", "genus", "Genus GO2"),
        "1002001": Taxon("1002001", "1002000", "species", "Species SO1"),
        "1002101": Taxon("1002101", "1002100", "species", "Species SO2"),
        # Unranked "clade" branch: class A1 -> 6 filler "clade"-rank nodes
        # (mimicking a real NCBI lineage's many unranked intermediate nodes,
        # so the shared prefix dominates recall the way a real deep taxonomy
        # does) -> one more "clade" split node -> two orders -> family/genus/
        # species. Gives a sister-branch LCA with rank "clade" and a real,
        # calculable tas (0.429) comfortably above _UNRANKED_MODERATE_TAS_FLOOR
        # (0.20), to test the new tas-gated unranked-clade rescue.
        "f1": Taxon("f1", "100", "clade", "Filler1"),
        "f2": Taxon("f2", "f1", "clade", "Filler2"),
        "f3": Taxon("f3", "f2", "clade", "Filler3"),
        "f4": Taxon("f4", "f3", "clade", "Filler4"),
        "f5": Taxon("f5", "f4", "clade", "Filler5"),
        "f6": Taxon("f6", "f5", "clade", "Filler6"),
        "2002":    Taxon("2002", "f6", "clade", "Clade X1"),
        "20020":   Taxon("20020", "2002", "order", "Order A1e"),
        "20021":   Taxon("20021", "2002", "order", "Order A1f"),
        "200200":  Taxon("200200", "20020", "family", "Family A1e1"),
        "200210":  Taxon("200210", "20021", "family", "Family A1f1"),
        "2002000": Taxon("2002000", "200200", "genus", "Genus GX1"),
        "2002100": Taxon("2002100", "200210", "genus", "Genus GX2"),
        "2002001": Taxon("2002001", "2002000", "species", "Species SX1"),
        "2002101": Taxon("2002101", "2002100", "species", "Species SX2"),
    }
    return Taxonomy(taxa)


TRUE = "100001"  # Species S1


# ── Header parsing ───────────────────────────────────────────────────────────

class TestParseAccessionFromReadId:
    def test_art_gargammel_header(self):
        assert parse_accession_from_read_id("NC_059785.1:-:10590:10641:51e-2/1") == "NC_059785.1"

    def test_no_colon_returns_none(self):
        assert parse_accession_from_read_id("SRR123.1") is None

    def test_illumina_style_no_colon_before_whitespace_returns_none(self):
        # iter_read_ids() already splits on whitespace before this is called,
        # so a real Illumina read_id token never contains a colon.
        assert parse_accession_from_read_id("M01234:56:AAAAA:1:1101:1000:2000") == "M01234"
        # (accidentally matches Illumina's own colon-delimited fields -- this
        # is expected/documented behavior, not a bug: the parser can't tell
        # simulator conventions apart from real-instrument ones by shape
        # alone; --simulation's low-resolution-fraction check is what catches
        # a genuinely non-simulated input.)

    def test_empty_string(self):
        assert parse_accession_from_read_id("") is None


class TestIterReadIds:
    def test_fasta_plain(self, tmp_path):
        p = tmp_path / "reads.fasta"
        p.write_text(">acc1:+:1:2:x/1\nACGT\n>acc2:+:3:4:y/2\nTTTT\n")
        assert list(iter_read_ids(p)) == ["acc1:+:1:2:x/1", "acc2:+:3:4:y/2"]

    def test_fasta_gz(self, tmp_path):
        p = tmp_path / "reads.fasta.gz"
        with gzip.open(p, "wt") as fh:
            fh.write(">acc1:+:1:2:x/1\nACGT\n")
        assert list(iter_read_ids(p)) == ["acc1:+:1:2:x/1"]

    def test_fastq_plain(self, tmp_path):
        p = tmp_path / "reads.fastq"
        p.write_text(textwrap.dedent("""\
            @acc1:+:1:2:x/1
            ACGT
            +
            IIII
            @acc2:+:3:4:y/2
            TTTT
            +
            IIII
            """))
        assert list(iter_read_ids(p)) == ["acc1:+:1:2:x/1", "acc2:+:3:4:y/2"]

    def test_fastq_with_header_whitespace_token(self, tmp_path):
        p = tmp_path / "reads.fastq"
        p.write_text("@M01234:56:AAAAA:1:1101:1000:2000 1:N:0:ATCG\nACGT\n+\nIIII\n")
        assert list(iter_read_ids(p)) == ["M01234:56:AAAAA:1:1101:1000:2000"]

    def test_malformed_fastq_raises(self, tmp_path):
        p = tmp_path / "reads.fastq"
        p.write_text("@ok\nACGT\n+\nIIII\nNOT_A_HEADER\nACGT\n+\nIIII\n")
        with pytest.raises(ValueError, match="expected a FASTQ header"):
            list(iter_read_ids(p))

    def test_unrecognized_format_raises(self, tmp_path):
        p = tmp_path / "reads.txt"
        p.write_text("not a sequence file\n")
        with pytest.raises(ValueError, match="not a recognized FASTA/FASTQ"):
            list(iter_read_ids(p))


# ── Accession -> taxid resolution ───────────────────────────────────────────

class TestResolveAccessionsToTaxid:
    def _write_index(self, tmp_path, rows):
        p = tmp_path / "nt_accession_index.tsv.gz"
        with gzip.open(p, "wt") as fh:
            for row in rows:
                fh.write("\t".join(row) + "\n")
        return p

    def test_exact_match(self, tmp_path):
        idx = self._write_index(tmp_path, [
            ("NC_059785.1", "9606", "100", "Homo sapiens chromosome 1"),
            ("NC_000001.2", "10090", "200", "Mus musculus chromosome 1"),
        ])
        result = resolve_accessions_to_taxid({"NC_059785.1"}, idx)
        assert result == {"NC_059785.1": "9606"}

    def test_version_stripped_fallback_query_has_version_index_does_not(self, tmp_path):
        idx = self._write_index(tmp_path, [("NC_059785", "9606", "100", "title")])
        result = resolve_accessions_to_taxid({"NC_059785.1"}, idx)
        assert result == {"NC_059785.1": "9606"}

    def test_version_stripped_fallback_index_has_version_query_does_not(self, tmp_path):
        idx = self._write_index(tmp_path, [("NC_059785.3", "9606", "100", "title")])
        result = resolve_accessions_to_taxid({"NC_059785"}, idx)
        assert result == {"NC_059785": "9606"}

    def test_unresolved_accession_absent_from_result(self, tmp_path):
        idx = self._write_index(tmp_path, [("NC_000001.1", "10090", "200", "title")])
        result = resolve_accessions_to_taxid({"NC_059785.1"}, idx)
        assert result == {}

    def test_empty_input(self, tmp_path):
        idx = self._write_index(tmp_path, [("NC_000001.1", "10090", "200", "title")])
        assert resolve_accessions_to_taxid(set(), idx) == {}

    def test_multiple_accessions_all_resolved(self, tmp_path):
        idx = self._write_index(tmp_path, [
            ("NC_1.1", "111", "10", "a"),
            ("NC_2.1", "222", "10", "b"),
            ("NC_3.1", "333", "10", "c"),
        ])
        result = resolve_accessions_to_taxid({"NC_1.1", "NC_3.1"}, idx)
        assert result == {"NC_1.1": "111", "NC_3.1": "333"}


class TestBuildGroundTruthFromReads:
    def _write_index(self, tmp_path, rows):
        p = tmp_path / "idx.tsv.gz"
        with gzip.open(p, "wt") as fh:
            for row in rows:
                fh.write("\t".join(row) + "\n")
        return p

    def test_happy_path(self, tmp_path):
        reads = tmp_path / "reads.fasta"
        reads.write_text(
            ">NC_1.1:+:1:2:a/1\nACGT\n"
            ">NC_1.1:+:3:4:b/2\nACGT\n"
            ">NC_2.1:+:5:6:c/1\nACGT\n"
        )
        idx = self._write_index(tmp_path, [("NC_1.1", "111", "10", "a"), ("NC_2.1", "222", "10", "b")])
        gt = build_ground_truth_from_reads(reads, idx)
        assert gt == {
            "NC_1.1:+:1:2:a/1": "111",
            "NC_1.1:+:3:4:b/2": "111",
            "NC_2.1:+:5:6:c/1": "222",
        }

    def test_no_parseable_headers_raises(self, tmp_path):
        reads = tmp_path / "reads.fasta"
        reads.write_text(">real_illumina_read_no_colon\nACGT\n")
        idx = self._write_index(tmp_path, [("NC_1.1", "111", "10", "a")])
        with pytest.raises(ValueError, match="no read headers matched"):
            build_ground_truth_from_reads(reads, idx)

    def test_low_resolution_fraction_raises(self, tmp_path):
        reads = tmp_path / "reads.fasta"
        reads.write_text(
            ">NC_1.1:+:1:2:a/1\nACGT\n"
            ">NC_2.1:+:1:2:a/1\nACGT\n"
            ">NC_3.1:+:1:2:a/1\nACGT\n"
        )
        idx = self._write_index(tmp_path, [("NC_1.1", "111", "10", "a")])  # only 1/3 resolves
        with pytest.raises(ValueError, match="refusing to build ground truth"):
            build_ground_truth_from_reads(reads, idx, min_resolution_fraction=0.5)

    def test_resolution_fraction_exactly_at_threshold_passes(self, tmp_path):
        reads = tmp_path / "reads.fasta"
        reads.write_text(">NC_1.1:+:1:2:a/1\nACGT\n>NC_2.1:+:1:2:a/1\nACGT\n")
        idx = self._write_index(tmp_path, [("NC_1.1", "111", "10", "a")])  # 1/2 = 0.5
        gt = build_ground_truth_from_reads(reads, idx, min_resolution_fraction=0.5)
        assert gt == {"NC_1.1:+:1:2:a/1": "111"}


class TestBuildGroundTruthFromReadIds:
    def _write_index(self, tmp_path, rows):
        p = tmp_path / "idx.tsv.gz"
        with gzip.open(p, "wt") as fh:
            for row in rows:
                fh.write("\t".join(row) + "\n")
        return p

    def test_no_file_io_needed(self, tmp_path):
        idx = self._write_index(tmp_path, [("NC_1.1", "111", "10", "a")])
        gt = build_ground_truth_from_read_ids(["NC_1.1:+:1:2:a/1", "NC_1.1:+:3:4:b/2"], idx)
        assert gt == {"NC_1.1:+:1:2:a/1": "111", "NC_1.1:+:3:4:b/2": "111"}

    def test_no_parseable_ids_raises(self, tmp_path):
        idx = self._write_index(tmp_path, [("NC_1.1", "111", "10", "a")])
        with pytest.raises(ValueError, match="no read headers matched"):
            build_ground_truth_from_read_ids(["plain_illumina_read"], idx)

    def test_matches_file_based_result_for_the_same_reads(self, tmp_path):
        # The whole point of this function: same result as the file-based
        # builder, without touching the original FASTQ/FASTA at all.
        idx = self._write_index(tmp_path, [("NC_1.1", "111", "10", "a"), ("NC_2.1", "222", "10", "b")])
        reads = tmp_path / "reads.fasta"
        reads.write_text(">NC_1.1:+:1:2:a/1\nACGT\n>NC_2.1:+:5:6:c/1\nACGT\n")
        from_file = build_ground_truth_from_reads(reads, idx)
        from_ids = build_ground_truth_from_read_ids(["NC_1.1:+:1:2:a/1", "NC_2.1:+:5:6:c/1"], idx)
        assert from_file == from_ids


class TestLoadGroundTruthManifest:
    """The offline, index-independent alternative to nt_accession_index.tsv.gz
    -- for simulations whose original accessions (e.g. WGS-contig genomes
    fetched directly from NCBI at build time) have since fallen out of the
    current NT snapshot."""

    def test_reads_the_real_yukon_manifest_column_shape(self, tmp_path):
        """accession,spp,sim_tax_path,taxid -- the real shape of the
        provenance CSV this feature was built to unblock. sim_tax_path
        matches no alias and is correctly ignored."""
        p = tmp_path / "manifest.csv"
        p.write_text(
            "accession,spp,sim_tax_path,taxid\n"
            "JBBKVL010000348.1,Janthinobacterium svalbardensis,NCBI;Bacteria;...,368607\n"
            "CP047234.1,Bacillus amyloliquefaciens,NCBI;Bacteria;...,1390\n",
            encoding="utf-8",
        )
        manifest = load_ground_truth_manifest(p)
        assert manifest.entries["JBBKVL010000348.1"] == ("368607", "Janthinobacterium svalbardensis")
        assert manifest.entries["CP047234.1"] == ("1390", "Bacillus amyloliquefaciens")

    def test_tsv_with_alias_headers(self, tmp_path):
        p = tmp_path / "manifest.tsv"
        p.write_text("acc\ttax_id\tspecies\nNC_1.1\t111\tSomething sp.\n", encoding="utf-8")
        manifest = load_ground_truth_manifest(p)
        assert manifest.entries["NC_1.1"] == ("111", "Something sp.")

    def test_content_sniffed_when_extension_disagrees(self, tmp_path):
        """A .csv-named file with tab-delimited content is sniffed from the
        header line rather than trusted blindly from the extension."""
        p = tmp_path / "manifest.csv"
        p.write_text("accession\ttaxid\nNC_1.1\t111\n", encoding="utf-8")
        manifest = load_ground_truth_manifest(p)
        assert manifest.entries["NC_1.1"] == ("111", None)

    def test_version_stripped_key_also_present(self, tmp_path):
        p = tmp_path / "manifest.csv"
        p.write_text("accession,taxid\nNC_1.5,111\n", encoding="utf-8")
        manifest = load_ground_truth_manifest(p)
        assert manifest.entries["NC_1.5"] == ("111", None)
        assert manifest.entries["NC_1"] == ("111", None)

    def test_species_only_row_no_taxid_column(self, tmp_path):
        p = tmp_path / "manifest.csv"
        p.write_text("accession,spp\nNC_1.1,Urocitellus parryii\n", encoding="utf-8")
        manifest = load_ground_truth_manifest(p)
        assert manifest.entries["NC_1.1"] == (None, "Urocitellus parryii")

    def test_no_accession_column_raises(self, tmp_path):
        p = tmp_path / "manifest.csv"
        p.write_text("taxid,spp\n111,Something\n", encoding="utf-8")
        with pytest.raises(ValueError, match="no accession column"):
            load_ground_truth_manifest(p)

    def test_neither_taxid_nor_species_column_raises(self, tmp_path):
        p = tmp_path / "manifest.csv"
        p.write_text("accession,sim_tax_path\nNC_1.1,NCBI;...\n", encoding="utf-8")
        with pytest.raises(ValueError, match="neither a taxid nor a species-name column"):
            load_ground_truth_manifest(p)

    def test_ambiguous_header_raises(self, tmp_path):
        p = tmp_path / "manifest.csv"
        p.write_text("accession,acc,taxid\nNC_1.1,NC_1.1,111\n", encoding="utf-8")
        with pytest.raises(ValueError, match="ambiguous header"):
            load_ground_truth_manifest(p)

    def test_row_missing_accession_value_raises_with_line_number(self, tmp_path):
        p = tmp_path / "manifest.csv"
        p.write_text("accession,taxid\n,111\n", encoding="utf-8")
        with pytest.raises(ValueError, match=r"manifest\.csv:2: row has no accession value"):
            load_ground_truth_manifest(p)

    def test_row_missing_both_taxid_and_species_raises(self, tmp_path):
        p = tmp_path / "manifest.csv"
        p.write_text("accession,taxid,spp\nNC_1.1,,\n", encoding="utf-8")
        with pytest.raises(ValueError, match="neither a taxid nor a"):
            load_ground_truth_manifest(p)

    def test_empty_file_raises(self, tmp_path):
        p = tmp_path / "manifest.csv"
        p.write_text("", encoding="utf-8")
        with pytest.raises(ValueError, match="empty ground-truth manifest"):
            load_ground_truth_manifest(p)


class TestResolveAccessionsViaManifest:
    def _manifest(self, tmp_path, rows):
        p = tmp_path / "manifest.csv"
        text = "accession,taxid,spp\n" + "\n".join(",".join(r) for r in rows) + "\n"
        p.write_text(text, encoding="utf-8")
        return load_ground_truth_manifest(p)

    def test_resolves_via_taxid_when_no_taxonomy_supplied(self, tmp_path):
        manifest = self._manifest(tmp_path, [("NC_1.1", "111", "Species A")])
        result = resolve_accessions_via_manifest(["NC_1.1"], manifest)
        assert result == {"NC_1.1": "111"}

    def test_falls_back_to_species_name_when_taxid_missing(self, tmp_path):
        manifest = self._manifest(tmp_path, [("NC_1.1", "", "Species A")])
        tax = Taxonomy({"1": Taxon("1", "1", "no rank", "root"), "999": Taxon("999", "1", "species", "Species A")})
        result = resolve_accessions_via_manifest(["NC_1.1"], manifest, taxonomy=tax)
        assert result == {"NC_1.1": "999"}

    def test_falls_back_to_species_name_when_manifest_taxid_no_longer_exists(self, tmp_path):
        """The manifest's own taxid was merged/deleted in a newer taxonomy
        dump -- name resolution repairs it rather than using a dead taxid."""
        manifest = self._manifest(tmp_path, [("NC_1.1", "12345_does_not_exist", "Species A")])
        tax = Taxonomy({"1": Taxon("1", "1", "no rank", "root"), "999": Taxon("999", "1", "species", "Species A")})
        result = resolve_accessions_via_manifest(["NC_1.1"], manifest, taxonomy=tax)
        assert result == {"NC_1.1": "999"}

    def test_accession_absent_from_manifest_simply_omitted(self, tmp_path):
        manifest = self._manifest(tmp_path, [("NC_1.1", "111", "Species A")])
        result = resolve_accessions_via_manifest(["NC_9999.1"], manifest)
        assert result == {}

    def test_version_stripped_match(self, tmp_path):
        manifest = self._manifest(tmp_path, [("NC_1.5", "111", "Species A")])
        result = resolve_accessions_via_manifest(["NC_1.9"], manifest)
        assert result == {"NC_1.9": "111"}

    def test_ambiguous_species_name_raises_aggregated_across_whole_call(self, tmp_path):
        manifest = self._manifest(tmp_path, [
            ("NC_1.1", "", "Shared name"),
            ("NC_2.1", "", "Shared name"),
        ])
        tax = Taxonomy({
            "1": Taxon("1", "1", "no rank", "root"),
            "10": Taxon("10", "1", "species", "Shared name"),
            "20": Taxon("20", "1", "species", "Shared name"),
        })
        with pytest.raises(ValueError, match="ambiguously"):
            resolve_accessions_via_manifest(["NC_1.1", "NC_2.1"], manifest, taxonomy=tax)


class TestGroundTruthComposedResolution:
    """_ground_truth_from_read_accessions (exercised via the public builders):
    NT-index-first, manifest-backfill-for-the-remainder, union against the
    resolution threshold -- the actual fix for simulations whose accessions
    the current NT index doesn't cover."""

    def _index(self, tmp_path, rows):
        p = tmp_path / "idx.tsv.gz"
        with gzip.open(p, "wt") as fh:
            for row in rows:
                fh.write("\t".join(row) + "\n")
        return p

    def _manifest(self, tmp_path, rows):
        p = tmp_path / "manifest.csv"
        text = "accession,taxid\n" + "\n".join(f"{a},{t}" for a, t in rows) + "\n"
        p.write_text(text, encoding="utf-8")
        return p

    def test_manifest_backfills_what_the_index_cannot_resolve(self, tmp_path):
        """The actual bug this closes: accessions the index doesn't cover
        (simulated from genomes since removed from NT) resolve via the
        manifest instead, rather than failing the whole run."""
        idx = self._index(tmp_path, [("NC_1.1", "111", "10", "a")])
        manifest = self._manifest(tmp_path, [("JBBKVL010000348.1", "368607")])
        gt = build_ground_truth_from_read_ids(
            ["NC_1.1:+:1:2:a/1", "JBBKVL010000348.1:+:1:2:a/1"],
            nt_accession_index_path=idx, manifest_path=manifest,
        )
        assert gt == {"NC_1.1:+:1:2:a/1": "111", "JBBKVL010000348.1:+:1:2:a/1": "368607"}

    def test_manifest_only_no_index_at_all(self, tmp_path):
        manifest = self._manifest(tmp_path, [("JBBKVL010000348.1", "368607")])
        gt = build_ground_truth_from_read_ids(
            ["JBBKVL010000348.1:+:1:2:a/1"], manifest_path=manifest,
        )
        assert gt == {"JBBKVL010000348.1:+:1:2:a/1": "368607"}

    def test_neither_source_supplied_raises(self, tmp_path):
        with pytest.raises(ValueError, match="no ground-truth resolution source"):
            build_ground_truth_from_read_ids(["NC_1.1:+:1:2:a/1"])

    def test_index_alone_insufficient_but_union_with_manifest_passes_threshold(self, tmp_path):
        """Reproduces the actual stuck-dataset shape: an index that resolves
        far too little alone (below threshold) is rescued by the manifest
        covering the rest, so the union clears min_resolution_fraction."""
        idx = self._index(tmp_path, [("NC_1.1", "111", "10", "a")])  # 1/3 alone -> below 0.5
        manifest = self._manifest(tmp_path, [("NC_2.1", "222"), ("NC_3.1", "333")])
        gt = build_ground_truth_from_read_ids(
            ["NC_1.1:+:1:2:a/1", "NC_2.1:+:1:2:a/1", "NC_3.1:+:1:2:a/1"],
            nt_accession_index_path=idx, manifest_path=manifest, min_resolution_fraction=0.5,
        )
        assert gt == {"NC_1.1:+:1:2:a/1": "111", "NC_2.1:+:1:2:a/1": "222", "NC_3.1:+:1:2:a/1": "333"}

    def test_below_threshold_even_with_both_sources_still_raises(self, tmp_path):
        idx = self._index(tmp_path, [("NC_1.1", "111", "10", "a")])
        manifest = self._manifest(tmp_path, [("NC_2.1", "222")])
        with pytest.raises(ValueError, match="refusing to build ground truth"):
            build_ground_truth_from_read_ids(
                ["NC_1.1:+:1:2:a/1", "NC_2.1:+:1:2:a/1", "NC_3.1:+:1:2:a/1", "NC_4.1:+:1:2:a/1"],
                nt_accession_index_path=idx, manifest_path=manifest, min_resolution_fraction=0.9,
            )


# ── categorize_call ──────────────────────────────────────────────────────────

class TestCategorizeCall:
    def test_exact_match_is_tp_exact(self, taxonomy):
        cat, recall, div, tas = categorize_call(TRUE, TRUE, taxonomy)
        assert cat == SimCategory.TP_EXACT
        assert recall == 1.0
        assert div == 0.0
        assert tas == 1.0

    def test_descendant_strain_call_is_tp_exact(self, taxonomy):
        # true=species S1, called=its own strain (more specific than truth)
        cat, recall, div, tas = categorize_call(TRUE, "100002", taxonomy)
        assert cat == SimCategory.TP_EXACT
        assert recall == 1.0
        assert div > 0.0  # called has 1 extra rank beyond the shared lineage

    def test_ancestor_call_at_genus_is_near_tp(self, taxonomy):
        cat, recall, div, tas = categorize_call(TRUE, "100000", taxonomy)  # Genus G1
        assert cat == SimCategory.NEAR_TP
        assert div == 0.0  # ancestor call adds no wrong branch
        assert 0 < recall < 1.0

    def test_true_below_species_call_at_parent_species_is_tp_conservative(self, taxonomy):
        """2026-07-15 (Tyler): when the TRUE simulated taxon is itself below
        species rank (subspecies/strain/etc.) and Fillet's call correctly
        resolves to its immediate parent species, this is functionally a true
        positive -- the organism was identified correctly, nothing below
        species rank is realistically resolvable from short aDNA reads anyway
        -- but kept as its own distinct category rather than folded into
        TP_EXACT or PTP."""
        # true=100002 (Strain of S1, rank "strain"), called=100001 (Species S1,
        # its real parent) -- called is an ancestor of true, stopping exactly
        # at species rank.
        cat, recall, div, tas = categorize_call("100002", TRUE, taxonomy)
        assert cat == SimCategory.TP_CONSERVATIVE
        assert div == 0.0  # ancestor call adds no wrong branch
        assert 0 < recall < 1.0

    def test_true_below_species_call_at_genus_is_still_near_tp_not_conservative(self, taxonomy):
        """The new TP_CONSERVATIVE bucket is scoped precisely to a call that
        stops exactly at the true taxon's parent SPECIES -- a call that stops
        even further up (e.g. genus) for the same below-species true taxon is
        NOT specially exempted, it's graded exactly like any other genus-rank
        ancestor call."""
        cat, *_ = categorize_call("100002", "100000", taxonomy)  # Genus G1
        assert cat == SimCategory.NEAR_TP

    def test_ancestor_call_at_family_is_ptp(self, taxonomy):
        cat, recall, div, tas = categorize_call(TRUE, "10000", taxonomy)  # Family A1a1
        assert cat == SimCategory.PTP
        assert div == 0.0

    def test_ancestor_call_at_order_is_ptp(self, taxonomy):
        cat, recall, div, tas = categorize_call(TRUE, "1000", taxonomy)  # Order A1a
        assert cat == SimCategory.PTP

    def test_sister_species_same_genus_is_near_tp(self, taxonomy):
        # true=S1, called=S2 -- sister species, LCA is Genus G1
        cat, recall, div, tas = categorize_call(TRUE, "100003", taxonomy)
        assert cat == SimCategory.NEAR_TP
        assert div > 0.0  # a real wrong branch was added, unlike an ancestor call

    def test_sister_genus_same_family_is_fp_moderate(self, taxonomy):
        # true=S1 (genus G1), called=S3 (genus G2) -- LCA is Family A1a1
        cat, recall, div, tas = categorize_call(TRUE, "100011", taxonomy)
        assert cat == SimCategory.FP_MODERATE

    def test_different_order_same_class_is_fp_moderate(self, taxonomy):
        # true=S1 (order A1a), called=S4 (order A1b) -- LCA is Class A1
        cat, recall, div, tas = categorize_call(TRUE, "100021", taxonomy)
        assert cat == SimCategory.FP_MODERATE

    def test_two_infraspecific_taxa_of_same_species_is_near_tp(self, taxonomy):
        """2026-07-16 (Phase 10 FP audit): true and called are two different
        below-species taxa of the SAME species (e.g. two subspecies) -- their
        LCA is the shared species node itself. Previously fell through to
        FP_SEVERE (rank "species" wasn't in either rank set) despite scoring
        recall=0.95/tas=0.91 continuously in the real Alnus alnobetula case
        this reproduces. Confirmed live against the real Alnus alnobetula
        subsp. maximowiczii vs subsp. alnobetula pair before this fix."""
        cat, recall, div, tas = categorize_call("100002", "100004", taxonomy)
        assert cat == SimCategory.NEAR_TP
        assert div > 0.0  # a real wrong branch was added, unlike an ancestor call

    def test_sister_genus_same_subfamily_is_fp_moderate(self, taxonomy):
        # true=SF1 (genus GF1), called=SF2 (genus GF2) -- both share Subfamily
        # F1 as their nearest common ancestor. Confirms the expanded
        # _MODERATE_RANKS catches subfamily-rank LCAs, not just the 3 classic
        # Linnean names (family/order/class).
        cat, recall, div, tas = categorize_call("10005000", "10005010", taxonomy)
        assert cat == SimCategory.FP_MODERATE

    def test_sister_suborder_same_class_is_fp_moderate(self, taxonomy):
        # true=SO1 (order A1c), called=SO2 (order A1d) -- LCA is Suborder O1.
        # Confirmed live against the real Mylodon darwinii vs Bradypus pair
        # (LCA=Folivora, rank=suborder), which previously scored FP_SEVERE
        # despite recall=0.89/tas=0.81 continuously -- this is exactly the
        # ~40% of Patagonia's FP_severe rate traced to this rank-vocabulary gap.
        cat, recall, div, tas = categorize_call("1002001", "1002101", taxonomy)
        assert cat == SimCategory.FP_MODERATE

    def test_unranked_clade_lca_with_high_tas_is_fp_moderate(self, taxonomy):
        """2026-07-30 audit: an unranked NCBI "clade"/"no rank" LCA node was
        previously ALWAYS graded FP_SEVERE regardless of how close the split
        actually is -- no fixed-name allowlist addition can fix this, since
        the same "clade" string covers everything from a several-order
        botanical subclade to a near-kingdom-scale split. Confirmed live
        against real Phase 11 data: unranked-LCA sister-branch reads had a
        HIGHER median tas (0.562) than the currently-accepted "class" tier
        itself (0.200) -- proof the two were miscalibrated relative to each
        other. This fixture's "Clade X1" branch has a long shared "clade"-rank
        prefix (mimicking a real deep NCBI lineage's many unranked
        intermediate nodes) before the two orders diverge, giving tas=0.429
        -- comfortably above _UNRANKED_MODERATE_TAS_FLOOR (0.20) -- so it must
        grade FP_MODERATE despite its LCA rank being "clade", not a name in
        _MODERATE_RANKS."""
        cat, recall, div, tas = categorize_call("2002001", "2002101", taxonomy)
        assert tas >= 0.20
        assert cat == SimCategory.FP_MODERATE

    def test_unranked_clade_lca_with_low_tas_stays_fp_severe(self, taxonomy):
        """The unranked-clade rescue is tas-gated, not a blanket promotion --
        a genuinely broad/distant unranked split (root itself has rank "no
        rank" in this fixture, mirroring real near-kingdom-scale clades like
        "Eutheria"/"Mesangiospermae") must stay FP_SEVERE. This is the same
        true=S1/called=S6 pair as test_different_phylum_is_fp_severe, whose
        LCA is root ("no rank") -- confirms the tas floor doesn't accidentally
        rescue the genuinely-distant case just because its rank is unranked
        too."""
        cat, recall, div, tas = categorize_call(TRUE, "100040", taxonomy)
        assert tas < 0.20
        assert cat == SimCategory.FP_SEVERE

    def test_different_class_same_phylum_is_fp_severe(self, taxonomy):
        # true=S1 (class A1), called=S5 (class A2) -- LCA is Phylum A
        cat, recall, div, tas = categorize_call(TRUE, "100030", taxonomy)
        assert cat == SimCategory.FP_SEVERE

    def test_different_phylum_is_fp_severe(self, taxonomy):
        # true=S1 (phylum A), called=S6 (phylum B) -- LCA is root
        cat, recall, div, tas = categorize_call(TRUE, "100040", taxonomy)
        assert cat == SimCategory.FP_SEVERE

    def test_unclassified_taxid_zero(self, taxonomy):
        cat, recall, div, tas = categorize_call(TRUE, "0", taxonomy)
        assert cat == SimCategory.UNCLASSIFIED
        assert (recall, div, tas) == (0.0, 0.0, 0.0)

    def test_unclassified_taxid_none(self, taxonomy):
        cat, *_ = categorize_call(TRUE, None, taxonomy)
        assert cat == SimCategory.UNCLASSIFIED

    def test_unclassified_taxid_not_in_taxonomy(self, taxonomy):
        cat, *_ = categorize_call(TRUE, "99999999", taxonomy)
        assert cat == SimCategory.UNCLASSIFIED

    def test_unknown_true_taxid_is_unclassified(self, taxonomy):
        cat, *_ = categorize_call("99999999", TRUE, taxonomy)
        assert cat == SimCategory.UNCLASSIFIED

    def test_tp_and_ptp_are_the_tp_like_group(self):
        assert TP_LIKE_CATEGORIES == {
            SimCategory.TP_EXACT, SimCategory.TP_CONSERVATIVE, SimCategory.PTP,
        }
        assert SimCategory.NEAR_TP not in TP_LIKE_CATEGORIES
        assert SimCategory.FP_MODERATE not in TP_LIKE_CATEGORIES


class TestFpSpecificity:
    """fp_specificity() -- the orthogonal call-specificity axis (2026-08-18):
    is FP_moderate/FP_severe's called_taxid itself a specific organism claim
    (genus-or-more-specific) or an ancestral/non-specific one (family-or-
    broader)? Purely additive -- must never change categorize_call()'s own
    category/recall/divergence/tas."""

    def test_none_for_tp_exact(self, taxonomy):
        assert fp_specificity(SimCategory.TP_EXACT, TRUE, taxonomy) is None

    def test_none_for_near_tp(self, taxonomy):
        assert fp_specificity(SimCategory.NEAR_TP, "100000", taxonomy) is None  # Genus G1

    def test_none_for_ptp(self, taxonomy):
        assert fp_specificity(SimCategory.PTP, "10000", taxonomy) is None  # Family A1a1

    def test_none_for_unclassified(self, taxonomy):
        assert fp_specificity(SimCategory.UNCLASSIFIED, None, taxonomy) is None

    def test_none_for_tn(self, taxonomy):
        assert fp_specificity(SimCategory.TN, None, taxonomy) is None

    def test_fp_moderate_species_level_call_is_species(self, taxonomy):
        # true=S1, called=S3 (genus G2, species rank) -- FP_moderate per
        # TestCategorizeCall.test_sister_genus_same_family_is_fp_moderate.
        cat, *_ = categorize_call(TRUE, "100011", taxonomy)
        assert cat == SimCategory.FP_MODERATE
        assert fp_specificity(cat, "100011", taxonomy) == "species"

    def test_fp_moderate_ancestral_call_is_ancestral(self, taxonomy):
        # true=S1 (order A1a), called=Order A1b itself (not a species under
        # it) -- sister branch, LCA=Class A1 -> FP_moderate, but the CALL
        # itself is order-rank, not a specific organism claim.
        cat, *_ = categorize_call(TRUE, "1001", taxonomy)
        assert cat == SimCategory.FP_MODERATE
        assert fp_specificity(cat, "1001", taxonomy) == "ancestral"

    def test_fp_severe_species_level_call_is_species(self, taxonomy):
        # true=S1 (class A1), called=S5 (class A2, species rank) -- sister
        # branch, LCA=Phylum A -> FP_severe.
        cat, *_ = categorize_call(TRUE, "100030", taxonomy)
        assert cat == SimCategory.FP_SEVERE
        assert fp_specificity(cat, "100030", taxonomy) == "species"

    def test_fp_severe_ancestral_call_is_ancestral(self, taxonomy):
        # true=S1, called=Class A2 itself -- sister branch, LCA=Phylum A ->
        # FP_severe, call itself is class-rank, no specific organism claim.
        cat, *_ = categorize_call(TRUE, "101", taxonomy)
        assert cat == SimCategory.FP_SEVERE
        assert fp_specificity(cat, "101", taxonomy) == "ancestral"

    def test_genus_rank_call_counts_as_specific(self, taxonomy):
        # A wrong-branch call landing exactly on a genus node (not a species
        # under it) is still a concrete, actionable claim ("this genus was
        # here") -- treated as "species"-type, not "ancestral".
        cat, *_ = categorize_call(TRUE, "100010", taxonomy)  # Genus G2
        assert cat == SimCategory.FP_MODERATE
        assert fp_specificity(cat, "100010", taxonomy) == "species"

    def test_none_when_called_taxid_unknown(self, taxonomy):
        assert fp_specificity(SimCategory.FP_SEVERE, "99999999", taxonomy) is None

    def test_does_not_change_categorize_call_outputs(self, taxonomy):
        """Calling fp_specificity() alongside categorize_call() must not alter
        categorize_call()'s own return values at all -- it's a read-only,
        purely additive second opinion computed from the same inputs."""
        cat, recall, div, tas = categorize_call(TRUE, "100011", taxonomy)
        _ = fp_specificity(cat, "100011", taxonomy)
        cat2, recall2, div2, tas2 = categorize_call(TRUE, "100011", taxonomy)
        assert (cat, recall, div, tas) == (cat2, recall2, div2, tas2)


# ── Known taxonomic-equivalence groups ──────────────────────────────────────
#
# A second, real-taxid mini taxonomy mirroring the actual NCBI nodes.dmp/
# names.dmp structure for the 3 confirmed cases -- unlike the synthetic
# TestCategorizeCall fixture above (fictitious taxids), TAXONOMIC_EQUIVALENCES
# hardcodes real NCBI taxids, so these regression tests need real ones too.
# Structure (confirmed live against
# /path/to/data/Working/databases/ncbi-nt-aDNA/taxdb/2026-06-11/ this session):
#
#   1892259 (family Aphanizomenonaceae)
#     |-- 77021   (genus Cylindrospermopsis)
#     |-- 244599  (genus Raphidiopsis)
#
#   9789 (genus Equus)
#     |-- 9796      (species Equus caballus)
#     |-- 1114792   (species Equus ferus)
#   1225529 (Equus incertae sedis, "no rank", parent genus 9789)
#     |-- 1542494   (species Equus lambei)
#
#   1141645 (genus Urocitellus)
#     |-- 9999    (species Urocitellus parryii)
#     |-- 37591   (species Urocitellus richardsonii)
#
# Plus one deliberately UNRELATED pair (two sister genera in a different
# family, not listed in TAXONOMIC_EQUIVALENCES at all) to confirm the new
# mechanism doesn't over-relax calls it was never told about.
@pytest.fixture
def real_taxid_taxonomy() -> Taxonomy:
    taxa = {
        "1": Taxon("1", "1", "no rank", "root"),
        # Cylindrospermopsis / Raphidiopsis (genus reclassification case)
        "1892259": Taxon("1892259", "1", "family", "Aphanizomenonaceae"),
        "77021":   Taxon("77021", "1892259", "genus", "Cylindrospermopsis"),
        "244599":  Taxon("244599", "1892259", "genus", "Raphidiopsis"),
        "77022":   Taxon("77022", "77021", "species", "Cylindrospermopsis raciborskii"),
        "244600":  Taxon("244600", "244599", "species", "Raphidiopsis curvispora"),
        # Equus lambei / caballus / ferus (incertae sedis case)
        "9789":      Taxon("9789", "1", "genus", "Equus"),
        "9796":      Taxon("9796", "9789", "species", "Equus caballus"),
        "1114792":   Taxon("1114792", "9789", "species", "Equus ferus"),
        "1225529":   Taxon("1225529", "9789", "no rank", "Equus incertae sedis"),
        "1542494":   Taxon("1542494", "1225529", "species", "Equus lambei"),
        # Urocitellus parryii / richardsonii (accepted sister-species case)
        "1141645": Taxon("1141645", "1", "genus", "Urocitellus"),
        "9999":    Taxon("9999", "1141645", "species", "Urocitellus parryii"),
        "37591":   Taxon("37591", "1141645", "species", "Urocitellus richardsonii"),
        # Unrelated pair -- NOT in TAXONOMIC_EQUIVALENCES -- two ordinary
        # sister genera in an unrelated family, used to confirm the new
        # mechanism doesn't fire on pairs it wasn't told about.
        "5555": Taxon("5555", "1", "family", "Unrelated Family"),
        "5556": Taxon("5556", "5555", "genus", "Unrelated Genus A"),
        "5557": Taxon("5557", "5555", "genus", "Unrelated Genus B"),
        "5558": Taxon("5558", "5556", "species", "Unrelated Species A"),
        "5559": Taxon("5559", "5557", "species", "Unrelated Species B"),
    }
    return Taxonomy(taxa)


class TestTaxonomicEquivalences:
    def test_cylindrospermopsis_vs_raphidiopsis_genus_cross_call_is_near_tp(self, real_taxid_taxonomy):
        """Confirmed real case: many former C. raciborskii strains have been
        reclassified to Raphidiopsis in current literature, but NCBI has not
        merged the two genus nodes -- a call landing on the sister genus's
        species (LCA=family Aphanizomenonaceae) must be graded NEAR_TP per the
        equivalence entry, not whatever the raw family-rank LCA rule would
        have produced on its own."""
        cat, *_ = categorize_call("77022", "244600", real_taxid_taxonomy)
        assert cat == SimCategory.NEAR_TP
        # And the reverse direction (true/called swapped) matches too.
        cat_rev, *_ = categorize_call("244600", "77022", real_taxid_taxonomy)
        assert cat_rev == SimCategory.NEAR_TP

    def test_cylindrospermopsis_genus_taxid_itself_also_matches(self, real_taxid_taxonomy):
        """A call landing directly on the genus taxid (not one of its species)
        must also match -- matching walks the full ancestor lineage of both
        sides, not just an exact species-level pair."""
        cat, *_ = categorize_call("77022", "244599", real_taxid_taxonomy)
        assert cat == SimCategory.NEAR_TP

    def test_equus_lambei_vs_caballus_is_near_tp(self, real_taxid_taxonomy):
        """Confirmed real case: Equus lambei sits under the formal NCBI
        quarantine node 'Equus incertae sedis' (1225529) while caballus/ferus
        attach directly to genus Equus -- ancient equid sequences are commonly
        deposited under the modern species name. Should not be scored as a
        hard mismatch just because lambei's lineage detours through the
        incertae-sedis node."""
        cat, *_ = categorize_call("1542494", "9796", real_taxid_taxonomy)
        assert cat == SimCategory.NEAR_TP

    def test_equus_lambei_vs_ferus_is_near_tp(self, real_taxid_taxonomy):
        cat, *_ = categorize_call("1542494", "1114792", real_taxid_taxonomy)
        assert cat == SimCategory.NEAR_TP

    def test_urocitellus_parryii_vs_richardsonii_is_near_tp(self, real_taxid_taxonomy):
        cat, *_ = categorize_call("9999", "37591", real_taxid_taxonomy)
        assert cat == SimCategory.NEAR_TP
        cat_rev, *_ = categorize_call("37591", "9999", real_taxid_taxonomy)
        assert cat_rev == SimCategory.NEAR_TP

    def test_urocitellus_reason_tag_is_sister_species_not_instability(self):
        """IMPORTANT NUANCE: unlike the Cylindrospermopsis/Raphidiopsis and
        Equus entries (real, ongoing taxonomic-naming disagreements),
        Urocitellus parryii/richardsonii are BOTH stable, ordinary species
        nodes with no synonym or incertae-sedis flag anywhere in NCBI
        taxonomy -- ordinary accepted sister-species similarity, not a
        taxonomic-instability case. Its reason_category must carry the
        distinct REASON_ACCEPTED_SISTER_SPECIES tag, never
        REASON_TAXONOMIC_INSTABILITY, so the two concepts are never conflated
        in code or reporting."""
        urocitellus = next(
            eq for eq in TAXONOMIC_EQUIVALENCES if {"9999", "37591"} <= eq.members
        )
        assert urocitellus.reason_category == REASON_ACCEPTED_SISTER_SPECIES
        assert urocitellus.reason_category != REASON_TAXONOMIC_INSTABILITY

        cylindrospermopsis = next(
            eq for eq in TAXONOMIC_EQUIVALENCES if {"77021", "244599"} <= eq.members
        )
        equus = next(
            eq for eq in TAXONOMIC_EQUIVALENCES if {"9796", "1542494"} <= eq.members
        )
        assert cylindrospermopsis.reason_category == REASON_TAXONOMIC_INSTABILITY
        assert equus.reason_category == REASON_TAXONOMIC_INSTABILITY

    def test_unrelated_sister_genus_pair_not_affected(self, real_taxid_taxonomy):
        """An unrelated sister-genus pair (not listed in
        TAXONOMIC_EQUIVALENCES at all) must still fall through to the
        ordinary rank-distance rule (LCA=family -> FP_MODERATE) -- confirms
        the new mechanism doesn't over-relax pairs it was never told about."""
        cat, *_ = categorize_call("5558", "5559", real_taxid_taxonomy)
        assert cat == SimCategory.FP_MODERATE

    def test_exact_match_within_an_equivalence_group_is_still_tp_exact(self, real_taxid_taxonomy):
        """A call that's an exact match (or ancestor/descendant of the SAME
        member) must not be affected by the equivalence table at all -- it's
        already a correct outcome via the ordinary logic."""
        cat, *_ = categorize_call("77022", "77022", real_taxid_taxonomy)
        assert cat == SimCategory.TP_EXACT
        # called is the genus ancestor of the SAME member as true -- ordinary
        # ancestor-call grading (NEAR_TP via genus rank), not equivalence-driven.
        cat2, *_ = categorize_call("77022", "77021", real_taxid_taxonomy)
        assert cat2 == SimCategory.NEAR_TP


# ── load_called_taxids_from_read_assignments ────────────────────────────────

class TestLoadCalledTaxidsFromReadAssignments:
    def test_loads_assigned_taxid_column(self, tmp_path):
        p = tmp_path / "sample.read_assignments.tsv"
        p.write_text(
            "read_id\tsample_id\tassigned_taxid\tassigned_name\tstatus\n"
            "r1\ts\t100001\tSpecies S1\tassigned\n"
            "r2\ts\t0\t\tunclassified_no_hits\n"
        )
        result = load_called_taxids_from_read_assignments(p)
        assert result == {"r1": "100001", "r2": "0"}

    def test_missing_file_raises(self, tmp_path):
        with pytest.raises(FileNotFoundError):
            load_called_taxids_from_read_assignments(tmp_path / "nope.tsv")


class TestLoadCalledTaxidsFromFilletDb:
    def _make_db(self, tmp_path, rows):
        p = tmp_path / "run.fillet"
        con = sqlite3.connect(p)
        con.execute(
            "CREATE TABLE read_assignment(read_key TEXT PRIMARY KEY, read_id TEXT, "
            "sample_id TEXT, assigned_taxid TEXT, payload_json TEXT NOT NULL)"
        )
        for i, (read_id, sample_id, assigned_taxid) in enumerate(rows):
            con.execute(
                "INSERT INTO read_assignment VALUES (?, ?, ?, ?, '{}')",
                (f"key{i}", read_id, sample_id, assigned_taxid),
            )
        con.commit()
        con.close()
        return p

    def test_loads_all_samples_when_unfiltered(self, tmp_path):
        db = self._make_db(tmp_path, [("r1", "s1", "100001"), ("r2", "s2", "0")])
        result = load_called_taxids_from_fillet_db(db)
        assert result == {"r1": "100001", "r2": "0"}

    def test_filters_by_sample_id(self, tmp_path):
        db = self._make_db(tmp_path, [("r1", "s1", "100001"), ("r2", "s2", "100003")])
        result = load_called_taxids_from_fillet_db(db, sample_id="s1")
        assert result == {"r1": "100001"}

    def test_missing_db_raises(self, tmp_path):
        with pytest.raises(FileNotFoundError):
            load_called_taxids_from_fillet_db(tmp_path / "nope.fillet")


# ── score_reads + aggregation ────────────────────────────────────────────────

class TestScoreReadsAndAggregate:
    def test_read_present_in_ground_truth_but_never_classified_is_unclassified(self, taxonomy):
        ground_truth = {"r1": TRUE}
        called = {}  # r1 never made it into read_assignments.tsv (e.g. dedup-dropped)
        scores = score_reads(ground_truth, called, taxonomy)
        assert len(scores) == 1
        assert scores[0].category == SimCategory.UNCLASSIFIED
        assert scores[0].called_taxid is None

    def test_full_pipeline_aggregation(self, taxonomy):
        ground_truth = {
            "r1": TRUE, "r2": TRUE, "r3": TRUE, "r4": TRUE, "r5": TRUE,
        }
        called = {
            "r1": TRUE,        # TP_exact
            "r2": "100003",    # near-TP would need TRUE as true and called=sister -- here
                               # we're testing per-READ true=TRUE, called=100003 (sister) => near-TP
            "r3": "10000",     # ancestor at family => pTP
            "r4": "100040",    # different phylum => FP_severe
            "r5": "0",         # unclassified
        }
        scores = score_reads(ground_truth, called, taxonomy)
        cats = {s.read_id: s.category for s in scores}
        assert cats["r1"] == SimCategory.TP_EXACT
        assert cats["r2"] == SimCategory.NEAR_TP
        assert cats["r3"] == SimCategory.PTP
        assert cats["r4"] == SimCategory.FP_SEVERE
        assert cats["r5"] == SimCategory.UNCLASSIFIED

        by_taxon = summarize_by_true_taxon(scores, taxonomy)
        assert set(by_taxon.keys()) == {TRUE}
        summary = by_taxon[TRUE]
        assert summary.n_simulated == 5
        assert summary.n_TP_exact == 1
        assert summary.n_near_TP == 1
        assert summary.n_pTP == 1
        assert summary.n_FP_severe == 1
        assert summary.n_unclassified == 1
        assert summary.recall == 4 / 5  # 4 of 5 reads got SOME call
        assert summary.name == "Species S1"

    def test_fp_specificity_subsplit_sums_to_existing_totals(self, taxonomy):
        """The new n_FP_moderate_species/_ancestral and n_FP_severe_species/
        _ancestral columns (2026-08-18) are additive sub-splits -- they must
        sum exactly to the pre-existing n_FP_moderate/n_FP_severe totals,
        which must themselves be completely unaffected by this feature."""
        ground_truth = {"r1": TRUE, "r2": TRUE, "r3": TRUE, "r4": TRUE}
        called = {
            "r1": "100011",  # FP_moderate, called is species-rank -> "species"
            "r2": "1001",    # FP_moderate, called is order-rank -> "ancestral"
            "r3": "100030",  # FP_severe, called is species-rank -> "species"
            "r4": "101",     # FP_severe, called is class-rank -> "ancestral"
        }
        scores = score_reads(ground_truth, called, taxonomy)
        by_spec = {s.read_id: s.fp_specificity for s in scores}
        assert by_spec == {"r1": "species", "r2": "ancestral", "r3": "species", "r4": "ancestral"}

        summary = summarize_by_true_taxon(scores, taxonomy)[TRUE]
        assert summary.n_FP_moderate == 2
        assert summary.n_FP_moderate_species == 1
        assert summary.n_FP_moderate_ancestral == 1
        assert summary.n_FP_severe == 2
        assert summary.n_FP_severe_species == 1
        assert summary.n_FP_severe_ancestral == 1
        assert (summary.n_FP_moderate_species + summary.n_FP_moderate_ancestral
                == summary.n_FP_moderate)
        assert (summary.n_FP_severe_species + summary.n_FP_severe_ancestral
                == summary.n_FP_severe)

    def test_tp_conservative_counted_and_treated_as_recalled(self, taxonomy):
        """A below-species true taxon whose call correctly stops at its parent
        species contributes to n_TP_conservative, is NOT unclassified, and
        counts as recalled the same as any other non-unclassified category."""
        ground_truth = {"r1": "100002"}  # true = strain of S1
        called = {"r1": TRUE}            # called = Species S1 (its parent)
        scores = score_reads(ground_truth, called, taxonomy)
        by_taxon = summarize_by_true_taxon(scores, taxonomy)
        summary = by_taxon["100002"]
        assert summary.n_TP_conservative == 1
        assert summary.n_unclassified == 0
        assert summary.recall == 1.0
        rows = taxon_summaries_to_rows(by_taxon)
        assert rows[0]["n_TP_conservative"] == 1

    def test_row_conversion_helpers(self, taxonomy):
        ground_truth = {"r1": TRUE}
        called = {"r1": TRUE}
        scores = score_reads(ground_truth, called, taxonomy)
        read_rows = read_scores_to_rows(scores)
        assert read_rows == [{
            "read_id": "r1",
            "true_taxid": TRUE,
            "called_taxid": TRUE,
            "category": "TP_exact",
            "lineage_recall": "1",
            "lineage_divergence": "0",
            "tas": "1",
            "fp_specificity": "",
            "source_key": None,
        }]

        by_taxon = summarize_by_true_taxon(scores, taxonomy)
        taxon_rows = taxon_summaries_to_rows(by_taxon)
        assert len(taxon_rows) == 1
        assert taxon_rows[0]["taxid"] == TRUE
        assert taxon_rows[0]["n_simulated"] == 1
        assert taxon_rows[0]["n_TP_exact"] == 1
        assert taxon_rows[0]["n_FP_moderate_species"] == 0
        assert taxon_rows[0]["n_FP_moderate_ancestral"] == 0
        assert taxon_rows[0]["n_FP_severe_species"] == 0
        assert taxon_rows[0]["n_FP_severe_ancestral"] == 0

    def test_row_conversion_includes_fp_specificity_when_present(self, taxonomy):
        ground_truth = {"r1": TRUE}
        called = {"r1": "100011"}  # FP_moderate, called is species-rank
        scores = score_reads(ground_truth, called, taxonomy)
        read_rows = read_scores_to_rows(scores)
        assert read_rows[0]["category"] == "FP_moderate"
        assert read_rows[0]["fp_specificity"] == "species"

        taxon_rows = taxon_summaries_to_rows(summarize_by_true_taxon(scores, taxonomy))
        assert taxon_rows[0]["n_FP_moderate"] == 1
        assert taxon_rows[0]["n_FP_moderate_species"] == 1
        assert taxon_rows[0]["n_FP_moderate_ancestral"] == 0

    def test_multi_taxon_rows_sorted_by_n_simulated_desc(self, taxonomy):
        ground_truth = {"a1": TRUE, "a2": TRUE, "b1": "100011"}
        called = {"a1": TRUE, "a2": TRUE, "b1": "100011"}
        scores = score_reads(ground_truth, called, taxonomy)
        by_taxon = summarize_by_true_taxon(scores, taxonomy)
        rows = taxon_summaries_to_rows(by_taxon)
        assert [r["taxid"] for r in rows] == [TRUE, "100011"]


class TestScoreSimulation:
    def test_orchestration_matches_manual_pipeline(self, taxonomy):
        ground_truth = {"r1": TRUE, "r2": TRUE, "r3": "100011"}
        called = {"r1": TRUE, "r2": "0", "r3": "100011"}
        result = score_simulation(ground_truth, called, taxonomy)
        assert result.n_ground_truth_reads == 3
        assert result.n_scored_reads == 3
        assert {s.read_id: s.category for s in result.scores} == {
            "r1": SimCategory.TP_EXACT,
            "r2": SimCategory.UNCLASSIFIED,
            "r3": SimCategory.TP_EXACT,
        }
        assert set(result.taxon_summaries.keys()) == {TRUE, "100011"}
        assert result.taxon_summaries[TRUE].n_simulated == 2
        assert result.taxon_summaries[TRUE].n_unclassified == 1


# ── Phase C: true-negative (PCR-duplicate) accounting ───────────────────────

class TestLoadDedupDroppedIds:
    def test_reads_one_id_per_line(self, tmp_path):
        p = tmp_path / "sample.dedup_dropped.txt"
        p.write_text("NC_1.1:+:1:2:a/1\nNC_2.1:+:3:4:b/1\n")
        assert load_dedup_dropped_ids(p) == {"NC_1.1:+:1:2:a/1", "NC_2.1:+:3:4:b/1"}

    def test_strips_whitespace_and_skips_blank_lines(self, tmp_path):
        p = tmp_path / "sample.dedup_dropped.txt"
        p.write_text("  read1  \n\nread2\n\n")
        assert load_dedup_dropped_ids(p) == {"read1", "read2"}

    def test_missing_file_raises(self, tmp_path):
        with pytest.raises(FileNotFoundError):
            load_dedup_dropped_ids(tmp_path / "nope.txt")

    def test_empty_file_returns_empty_set(self, tmp_path):
        p = tmp_path / "empty.txt"
        p.write_text("")
        assert load_dedup_dropped_ids(p) == set()


class TestTrueNegativeScoring:
    def test_dedup_dropped_read_scores_as_tn_not_unclassified(self, taxonomy):
        ground_truth = {"r1": TRUE, "r2": TRUE}
        called = {"r1": TRUE}  # r2 never reached classification (dropped at dedup)
        dedup_dropped_ids = {"r2"}

        scores = score_reads(ground_truth, called, taxonomy, dedup_dropped_ids=dedup_dropped_ids)
        cats = {s.read_id: s.category for s in scores}
        assert cats["r1"] == SimCategory.TP_EXACT
        assert cats["r2"] == SimCategory.TN

    def test_without_dedup_dropped_ids_same_read_is_unclassified(self, taxonomy):
        # Backward compatibility: omitting the parameter must reproduce the
        # exact pre-Phase-C behavior.
        ground_truth = {"r2": TRUE}
        called = {}
        scores = score_reads(ground_truth, called, taxonomy)
        assert scores[0].category == SimCategory.UNCLASSIFIED

    def test_reached_classification_read_never_becomes_tn_even_if_id_matches(self, taxonomy):
        # A read that DID get a call (even an explicit "0"/rejected one) is not
        # a dedup casualty -- dedup_dropped_ids matching by coincidence must
        # not override a real classification outcome.
        ground_truth = {"r1": TRUE}
        called = {"r1": "0"}
        scores = score_reads(ground_truth, called, taxonomy, dedup_dropped_ids={"r1"})
        assert scores[0].category == SimCategory.UNCLASSIFIED

    def test_empty_dedup_dropped_ids_behaves_like_none(self, taxonomy):
        ground_truth = {"r2": TRUE}
        called = {}
        scores = score_reads(ground_truth, called, taxonomy, dedup_dropped_ids=set())
        assert scores[0].category == SimCategory.UNCLASSIFIED

    def test_score_simulation_forwards_dedup_dropped_ids(self, taxonomy):
        ground_truth = {"r1": TRUE, "r2": TRUE}
        called = {"r1": TRUE}
        result = score_simulation(ground_truth, called, taxonomy, dedup_dropped_ids={"r2"})
        assert {s.read_id: s.category for s in result.scores} == {
            "r1": SimCategory.TP_EXACT, "r2": SimCategory.TN,
        }
        assert result.taxon_summaries[TRUE].n_TN == 1
        assert result.taxon_summaries[TRUE].n_unclassified == 0


class TestRecallExcludesTrueNegatives:
    def test_recall_denominator_excludes_tn_reads(self, taxonomy):
        # 4 reads for TRUE: 1 TP, 1 genuinely unclassified, 2 TN (dedup).
        # Eligible = 4 - 2 = 2; recall = (2 - 1) / 2 = 0.5 -- NOT (4-1)/4=0.75,
        # which would wrongly treat correctly-deduped reads as classification
        # failures.
        ground_truth = {"r1": TRUE, "r2": TRUE, "r3": TRUE, "r4": TRUE}
        called = {"r1": TRUE}  # r2 unclassified-for-real, r3/r4 dedup-dropped
        scores = score_reads(ground_truth, called, taxonomy, dedup_dropped_ids={"r3", "r4"})
        by_taxon = summarize_by_true_taxon(scores, taxonomy)
        summary = by_taxon[TRUE]
        assert summary.n_simulated == 4
        assert summary.n_TN == 2
        assert summary.n_unclassified == 1
        assert summary.recall == pytest.approx(0.5)

    def test_recall_formula_reduces_to_original_when_no_tn(self, taxonomy):
        # n_TN=0 (no dedup_dropped_ids supplied) must reproduce the exact
        # pre-Phase-C formula: (n - n_unclassified) / n.
        ground_truth = {"r1": TRUE, "r2": TRUE, "r3": TRUE}
        called = {"r1": TRUE}
        scores = score_reads(ground_truth, called, taxonomy)
        by_taxon = summarize_by_true_taxon(scores, taxonomy)
        summary = by_taxon[TRUE]
        assert summary.n_TN == 0
        assert summary.recall == pytest.approx((3 - 2) / 3)

    def test_all_reads_tn_gives_zero_recall_not_zerodivision(self, taxonomy):
        ground_truth = {"r1": TRUE}
        called = {}
        scores = score_reads(ground_truth, called, taxonomy, dedup_dropped_ids={"r1"})
        by_taxon = summarize_by_true_taxon(scores, taxonomy)
        summary = by_taxon[TRUE]
        assert summary.n_TN == 1
        assert summary.recall == 0.0

    def test_taxon_summary_row_includes_n_tn(self, taxonomy):
        ground_truth = {"r1": TRUE}
        called = {}
        scores = score_reads(ground_truth, called, taxonomy, dedup_dropped_ids={"r1"})
        by_taxon = summarize_by_true_taxon(scores, taxonomy)
        rows = taxon_summaries_to_rows(by_taxon)
        assert rows[0]["n_TN"] == 1


class TestMeanTasExcludesTrueNegatives:
    def test_mean_tas_denominator_excludes_tn_reads(self, taxonomy):
        # r1: TP_exact (tas=1.0). r2/r3: dedup-dropped TN (tas=0.0 by
        # construction). Dividing by the full n_simulated=3 would report
        # mean_tas=0.333, wrongly treating correctly-deduped reads as failed
        # classifications the way the pre-fix recall formula used to.
        ground_truth = {"r1": TRUE, "r2": TRUE, "r3": TRUE}
        called = {"r1": TRUE}
        scores = score_reads(ground_truth, called, taxonomy, dedup_dropped_ids={"r2", "r3"})
        by_taxon = summarize_by_true_taxon(scores, taxonomy)
        summary = by_taxon[TRUE]
        assert summary.n_simulated == 3
        assert summary.n_TN == 2
        assert summary.mean_tas == pytest.approx(1.0)

    def test_divergence_denominator_excludes_tn_reads(self, taxonomy):
        # r1: called as sister species 100003 (real nonzero divergence).
        # r2: dedup-dropped TN (divergence=0.0 by construction). Dividing by
        # the full n_simulated=2 would report half of r1's true divergence,
        # wrongly diluting it with a read that was never a real call.
        _, _, expected_div, _ = categorize_call(TRUE, "100003", taxonomy)
        assert expected_div > 0.0
        ground_truth = {"r1": TRUE, "r2": TRUE}
        called = {"r1": "100003"}
        scores = score_reads(ground_truth, called, taxonomy, dedup_dropped_ids={"r2"})
        by_taxon = summarize_by_true_taxon(scores, taxonomy)
        summary = by_taxon[TRUE]
        assert summary.n_TN == 1
        assert summary.divergence == pytest.approx(expected_div)

    def test_mean_tas_formula_reduces_to_original_when_no_tn(self, taxonomy):
        ground_truth = {"r1": TRUE, "r2": TRUE}
        called = {"r1": TRUE, "r2": TRUE}
        scores = score_reads(ground_truth, called, taxonomy)
        by_taxon = summarize_by_true_taxon(scores, taxonomy)
        summary = by_taxon[TRUE]
        assert summary.n_TN == 0
        assert summary.mean_tas == pytest.approx(1.0)

    def test_all_reads_tn_gives_zero_mean_tas_not_zerodivision(self, taxonomy):
        ground_truth = {"r1": TRUE}
        called = {}
        scores = score_reads(ground_truth, called, taxonomy, dedup_dropped_ids={"r1"})
        by_taxon = summarize_by_true_taxon(scores, taxonomy)
        summary = by_taxon[TRUE]
        assert summary.n_TN == 1
        assert summary.mean_tas == 0.0
        assert summary.divergence == 0.0


class TestParseSimulationMetadataFile:
    """Phase F: optional --simulation-metadata file -- descriptive context
    carried through to the .fillet DB/GUI, never read by scoring itself."""

    def test_parses_key_tab_value_pairs(self, tmp_path):
        p = tmp_path / "meta.tsv"
        p.write_text("sim_tool\tgargammel+ART\ndamage_nick\t0.03\n")
        result = parse_simulation_metadata_file(p)
        assert result == {"sim_tool": "gargammel+ART", "damage_nick": "0.03"}

    def test_blank_lines_and_comments_ignored(self, tmp_path):
        p = tmp_path / "meta.tsv"
        p.write_text("# a comment\n\nsim_age_bp\t20000\n   \n# another\n")
        result = parse_simulation_metadata_file(p)
        assert result == {"sim_age_bp": "20000"}

    def test_unrecognized_key_still_accepted_free_form(self, tmp_path):
        p = tmp_path / "meta.tsv"
        p.write_text("some_custom_note\tanything goes here\n")
        result = parse_simulation_metadata_file(p)
        assert result == {"some_custom_note": "anything goes here"}
        assert "some_custom_note" not in SIMULATION_METADATA_FIELDS

    def test_malformed_line_raises_value_error(self, tmp_path):
        p = tmp_path / "meta.tsv"
        p.write_text("this line has no tab at all\n")
        with pytest.raises(ValueError):
            parse_simulation_metadata_file(p)

    def test_empty_key_raises_value_error(self, tmp_path):
        p = tmp_path / "meta.tsv"
        p.write_text("\tvalue with no key\n")
        with pytest.raises(ValueError):
            parse_simulation_metadata_file(p)

    def test_missing_file_raises_file_not_found(self, tmp_path):
        with pytest.raises(FileNotFoundError):
            parse_simulation_metadata_file(tmp_path / "does_not_exist.tsv")

    def test_gzip_file_supported(self, tmp_path):
        p = tmp_path / "meta.tsv.gz"
        with gzip.open(p, "wt") as fh:
            fh.write("read_length\t75\n")
        result = parse_simulation_metadata_file(p)
        assert result == {"read_length": "75"}


class TestSimulationMetadataToRows:
    def test_structured_keys_sort_before_free_form_keys(self):
        rows = simulation_metadata_to_rows({
            "zzz_custom": "x", "sim_tool": "gargammel", "aaa_custom": "y",
        })
        keys_in_order = [r["key"] for r in rows]
        # Both structured keys (recognized) come before both free-form keys,
        # regardless of alphabetical position ("aaa_custom" < "sim_tool").
        assert keys_in_order.index("sim_tool") < keys_in_order.index("aaa_custom")
        assert keys_in_order.index("sim_tool") < keys_in_order.index("zzz_custom")

    def test_recognized_key_gets_friendly_label(self):
        rows = simulation_metadata_to_rows({"damage_nick": "0.03"})
        assert rows[0]["label"] == SIMULATION_METADATA_FIELDS["damage_nick"]

    def test_unrecognized_key_uses_key_as_label(self):
        rows = simulation_metadata_to_rows({"my_custom_field": "value"})
        assert rows[0]["label"] == "my_custom_field"


# ── Read-ID-collision fix: row-preserving scoring ───────────────────────────
#
# High-read-depth ART/gargammel simulations can legitimately emit the SAME
# read_id for many distinct physical reads (independently-resampled
# sequencing errors at the same simulated fragment position). The dict-based
# path above (build_ground_truth_from_read_ids -> {read_id: ...} ->
# score_reads/score_simulation) silently collapses all but one such read at
# the ground-truth-dict-building step; everything below tests the
# row-preserving replacement that never builds a read_id-keyed dict.

def _write_gz_index(tmp_path, rows, name="idx.tsv.gz"):
    p = tmp_path / name
    with gzip.open(p, "wt") as fh:
        for row in rows:
            fh.write("\t".join(row) + "\n")
    return p


class TestResolveAccessionSet:
    """The accession-set-first entry point extracted out of
    _ground_truth_from_read_accessions -- both the original dict-based
    builders and the new row-preserving path share this one implementation."""

    def test_resolves_via_index(self, tmp_path):
        idx = _write_gz_index(tmp_path, [("NC_1.1", "111", "10", "a"), ("NC_2.1", "222", "10", "b")])
        result = resolve_accession_set({"NC_1.1", "NC_2.1"}, idx, 0.5, "test")
        assert result == {"NC_1.1": "111", "NC_2.1": "222"}

    def test_empty_accession_set_raises(self, tmp_path):
        idx = _write_gz_index(tmp_path, [("NC_1.1", "111", "10", "a")])
        with pytest.raises(ValueError, match="no read headers matched"):
            resolve_accession_set(set(), idx, 0.5, "test")

    def test_below_threshold_raises(self, tmp_path):
        idx = _write_gz_index(tmp_path, [("NC_1.1", "111", "10", "a")])
        with pytest.raises(ValueError, match="refusing to build ground truth"):
            resolve_accession_set({"NC_1.1", "NC_2.1", "NC_3.1"}, idx, 0.5, "test")

    def test_no_source_supplied_raises(self):
        with pytest.raises(ValueError, match="no ground-truth resolution source"):
            resolve_accession_set({"NC_1.1"}, None, 0.5, "test")


class TestIterReadAssignmentPairs:
    def test_streams_rows_in_order_without_collapsing_duplicates(self, tmp_path):
        p = tmp_path / "sample.read_assignments.tsv"
        p.write_text(
            "read_id\tsample_id\tassigned_taxid\tstatus\n"
            "r1\ts\t111\tassigned\n"
            "r1\ts\t222\tassigned\n"
            "r2\ts\t0\tunclassified_no_hits\n"
        )
        pairs = list(iter_read_assignment_pairs(p))
        # Same read_id (r1) appears TWICE, each with its OWN called taxid --
        # a dict built from this would keep only the last ("222"). "0" (an
        # explicit rejected/no-confident-call taxid) is a truthy string, so
        # it round-trips as "0", not None -- only a genuinely empty column
        # value becomes None (see load_called_taxids_from_read_assignments's
        # own `... or None` convention, unchanged here).
        assert pairs == [("r1", "111"), ("r1", "222"), ("r2", "0")]

    def test_missing_file_raises(self, tmp_path):
        with pytest.raises(FileNotFoundError):
            list(iter_read_assignment_pairs(tmp_path / "nope.tsv"))

    def test_matches_dict_loader_when_no_collisions(self, tmp_path):
        p = tmp_path / "sample.read_assignments.tsv"
        p.write_text("read_id\tassigned_taxid\nr1\t111\nr2\t0\n")
        assert dict(iter_read_assignment_pairs(p)) == load_called_taxids_from_read_assignments(p)


class TestIterFilletDbReadPairs:
    def _make_db(self, tmp_path, rows):
        p = tmp_path / "run.fillet"
        con = sqlite3.connect(p)
        con.execute(
            "CREATE TABLE read_assignment(read_key TEXT PRIMARY KEY, read_id TEXT, "
            "sample_id TEXT, assigned_taxid TEXT, payload_json TEXT NOT NULL)"
        )
        for i, (read_id, sample_id, assigned_taxid) in enumerate(rows):
            con.execute(
                "INSERT INTO read_assignment VALUES (?, ?, ?, ?, '{}')",
                (f"key{i}", read_id, sample_id, assigned_taxid),
            )
        con.commit()
        con.close()
        return p

    def test_streams_all_rows_including_colliding_ids(self, tmp_path):
        db = self._make_db(tmp_path, [("r1", "s1", "111"), ("r1", "s1", "222"), ("r2", "s1", "0")])
        pairs = list(iter_fillet_db_read_pairs(db))
        assert pairs == [("r1", "111", "key0"), ("r1", "222", "key1"), ("r2", "0", "key2")]

    def test_filters_by_sample_id(self, tmp_path):
        db = self._make_db(tmp_path, [("r1", "s1", "111"), ("r2", "s2", "222")])
        pairs = list(iter_fillet_db_read_pairs(db, sample_id="s1"))
        assert pairs == [("r1", "111", "key0")]

    def test_read_key_matches_read_assignment_for_same_physical_read(self, tmp_path):
        """The whole point of the 3rd element: it IS read_assignment's own
        read_key for this row, so a caller retrofitting simulation results
        into this same DB can reuse it verbatim and get a real cross-table
        match -- not an independently-recomputed index that can diverge (see
        ReadScore.source_key's docstring for the bug this guards against)."""
        db = self._make_db(tmp_path, [("r1", "s1", "111"), ("r2", "s1", "222")])
        con = sqlite3.connect(db)
        try:
            real_keys = dict(con.execute("SELECT read_id, read_key FROM read_assignment"))
        finally:
            con.close()
        for read_id, _assigned, read_key in iter_fillet_db_read_pairs(db):
            assert read_key == real_keys[read_id]


class TestIterDedupDroppedIds:
    def test_streams_duplicate_ids_without_collapsing(self, tmp_path):
        p = tmp_path / "sample.dedup_dropped.txt"
        p.write_text("r1\nr1\nr2\n")
        assert list(iter_dedup_dropped_ids(p)) == ["r1", "r1", "r2"]

    def test_skips_blank_lines_and_strips_whitespace(self, tmp_path):
        p = tmp_path / "sample.dedup_dropped.txt"
        p.write_text("  r1  \n\nr2\n\n")
        assert list(iter_dedup_dropped_ids(p)) == ["r1", "r2"]

    def test_missing_file_raises(self, tmp_path):
        with pytest.raises(FileNotFoundError):
            list(iter_dedup_dropped_ids(tmp_path / "nope.txt"))

    def test_load_dedup_dropped_ids_still_collapses_to_a_set(self, tmp_path):
        # load_dedup_dropped_ids() is now implemented in terms of
        # iter_dedup_dropped_ids() -- confirm its own (unchanged) contract
        # still holds: a plain deduplicated set for membership tests.
        p = tmp_path / "sample.dedup_dropped.txt"
        p.write_text("r1\nr1\nr2\n")
        assert load_dedup_dropped_ids(p) == {"r1", "r2"}


class TestScoreSimulationFromReadRows:
    """The fix itself: score every ROW of a real classification output
    directly, so N physical reads sharing one read_id all get scored, not
    just whichever one survives a {read_id: ...} dict collapse."""

    def test_colliding_read_id_scores_every_row_independently(self, tmp_path, taxonomy):
        # 3 PHYSICAL reads all sharing read_id "r1" (same simulated fragment
        # position, independently-resampled sequencing errors) but with
        # THREE DIFFERENT classification outcomes -- the exact real-world
        # shape confirmed on Phase 13 Yukon's garg_up scenario.
        idx = _write_gz_index(tmp_path, [("NC_1.1", TRUE, "10", "a")])

        def pairs():
            return iter([
                ("NC_1.1:+:1:2:a/1", TRUE),        # TP_exact
                ("NC_1.1:+:1:2:a/1", "100003"),     # sister species -> NEAR_TP
                ("NC_1.1:+:1:2:a/1", "100040"),     # different phylum -> FP_severe
            ])

        result = score_simulation_from_read_rows(pairs, taxonomy, idx)
        assert len(result.scores) == 3
        assert result.n_scored_reads == 3
        cats = [s.category for s in result.scores]
        assert cats == [SimCategory.TP_EXACT, SimCategory.NEAR_TP, SimCategory.FP_SEVERE]
        # All 3 rolled up under the one true taxon -- this is the number that
        # was silently undercounted (to 1) by the old dict-based path.
        assert result.taxon_summaries[TRUE].n_simulated == 3

    def test_contrasts_with_old_dict_based_undercount(self, tmp_path, taxonomy):
        """Direct side-by-side proof of the bug and the fix on the SAME data:
        the dict-based path (score_simulation) silently keeps only the LAST
        of 3 colliding rows; the row-preserving path keeps all 3."""
        idx = _write_gz_index(tmp_path, [("NC_1.1", TRUE, "10", "a")])
        rows = [
            ("NC_1.1:+:1:2:a/1", TRUE),
            ("NC_1.1:+:1:2:a/1", "100003"),
            ("NC_1.1:+:1:2:a/1", "100040"),
        ]

        # Old (buggy) path: both ground truth and called-taxid dicts collapse
        # the 3 colliding rows down to 1 (the read_id's last-seen taxid).
        ground_truth = build_ground_truth_from_read_ids((rid for rid, _ in rows), idx)
        called = dict(rows)
        old_result = score_simulation(ground_truth, called, taxonomy)
        assert old_result.n_scored_reads == 1

        # New (fixed) path: all 3 physical reads scored.
        new_result = score_simulation_from_read_rows(lambda: iter(rows), taxonomy, idx)
        assert new_result.n_scored_reads == 3

    def test_non_colliding_case_matches_old_dict_based_result(self, tmp_path, taxonomy):
        idx = _write_gz_index(tmp_path, [("NC_1.1", TRUE, "10", "a"), ("NC_2.1", "100011", "10", "b")])
        rows = [("NC_1.1:+:1:2:a/1", TRUE), ("NC_2.1:+:1:2:b/1", "100011")]

        ground_truth = build_ground_truth_from_read_ids((rid for rid, _ in rows), idx)
        called = dict(rows)
        old_result = score_simulation(ground_truth, called, taxonomy)

        new_result = score_simulation_from_read_rows(lambda: iter(rows), taxonomy, idx)

        assert new_result.n_scored_reads == old_result.n_scored_reads == 2
        old_cats = {s.read_id: s.category for s in old_result.scores}
        new_cats = {s.read_id: s.category for s in new_result.scores}
        assert old_cats == new_cats

    def test_unresolvable_accession_rows_excluded_not_scored(self, tmp_path, taxonomy):
        idx = _write_gz_index(tmp_path, [("NC_1.1", TRUE, "10", "a")])
        rows = [("NC_1.1:+:1:2:a/1", TRUE), ("NC_UNKNOWN.1:+:1:2:b/1", TRUE)]
        result = score_simulation_from_read_rows(
            lambda: iter(rows), taxonomy, idx, min_resolution_fraction=0.1,
        )
        assert {s.read_id for s in result.scores} == {"NC_1.1:+:1:2:a/1"}

    def test_low_resolution_fraction_raises_before_scoring(self, tmp_path, taxonomy):
        idx = _write_gz_index(tmp_path, [("NC_1.1", TRUE, "10", "a")])
        rows = [
            ("NC_1.1:+:1:2:a/1", TRUE),
            ("NC_2.1:+:1:2:b/1", TRUE),
            ("NC_3.1:+:1:2:c/1", TRUE),
        ]
        with pytest.raises(ValueError, match="refusing to build ground truth"):
            score_simulation_from_read_rows(
                lambda: iter(rows), taxonomy, idx, min_resolution_fraction=0.9,
            )

    def test_extra_scores_folded_into_result(self, tmp_path, taxonomy):
        idx = _write_gz_index(tmp_path, [("NC_1.1", TRUE, "10", "a")])
        rows = [("NC_1.1:+:1:2:a/1", TRUE)]
        from fillet.simulation import ReadScore
        extra = [ReadScore(
            read_id="dropped/1", true_taxid=TRUE, called_taxid=None,
            category=SimCategory.TN, lineage_recall=0.0, lineage_divergence=0.0, tas=0.0,
        )]
        result = score_simulation_from_read_rows(lambda: iter(rows), taxonomy, idx, extra_scores=extra)
        assert result.n_scored_reads == 2
        assert result.taxon_summaries[TRUE].n_TN == 1
        assert result.taxon_summaries[TRUE].n_TP_exact == 1

    def test_collision_diagnostics_are_populated(self, tmp_path, taxonomy):
        idx = _write_gz_index(tmp_path, [("NC_1.1", TRUE, "10", "a")])
        rows = [
            ("NC_1.1:+:1:2:a/1", TRUE),
            ("NC_1.1:+:1:2:a/1", TRUE),
            ("NC_1.1:+:1:2:a/1", TRUE),
            ("NC_1.1:+:3:4:b/1", TRUE),
        ]
        result = score_simulation_from_read_rows(lambda: iter(rows), taxonomy, idx)
        assert result.n_rows == 4
        assert result.n_distinct_read_ids == 2
        assert result.n_duplicate_id_rows == 2

    def test_no_collisions_gives_zero_duplicate_rows(self, tmp_path, taxonomy):
        idx = _write_gz_index(tmp_path, [("NC_1.1", TRUE, "10", "a")])
        rows = [("NC_1.1:+:1:2:a/1", TRUE), ("NC_1.1:+:3:4:b/1", TRUE)]
        result = score_simulation_from_read_rows(lambda: iter(rows), taxonomy, idx)
        assert result.n_rows == 2
        assert result.n_distinct_read_ids == 2
        assert result.n_duplicate_id_rows == 0

    def test_manifest_path_supported(self, tmp_path, taxonomy):
        manifest = tmp_path / "manifest.csv"
        manifest.write_text(f"accession,taxid\nJBB01.1,{TRUE}\n", encoding="utf-8")
        rows = [("JBB01.1:+:1:2:a/1", TRUE)]
        result = score_simulation_from_read_rows(
            lambda: iter(rows), taxonomy, nt_accession_index_path=None, manifest_path=manifest,
        )
        assert result.n_scored_reads == 1
        assert result.scores[0].category == SimCategory.TP_EXACT


class TestApplyInputReadCounts:
    """apply_input_read_counts() -- folds a TRUE per-taxon input read count
    (from a query FASTA, counted independent of alignment) into already-built
    taxon_summaries, without touching n_simulated/recall/mean_tas at all."""

    def test_taxon_with_some_never_aligned_reads(self):
        # 10 reads truly simulated; only 7 ever produced an assignment row
        # (summarize_by_true_taxon already ran and gave this taxon n_simulated=7,
        # all TP_exact, mean_tas=1.0).
        summaries = {
            TRUE: TaxonSimSummary(
                taxid=TRUE, name="S1", n_simulated=7, n_TP_exact=7, mean_tas=1.0, recall=1.0,
            ),
        }
        apply_input_read_counts(summaries, {TRUE: 10})
        s = summaries[TRUE]
        assert s.n_input_reads == 10
        assert s.n_never_aligned == 3
        # recall_of_input: (10 - 0 unclassified - 3 never_aligned) / 10 = 0.7
        assert s.recall_of_input == pytest.approx(0.7)
        # mean_tas_of_input: tas_sum (7 * 1.0 = 7) / eligible_input (10) = 0.7
        assert s.mean_tas_of_input == pytest.approx(0.7)
        # existing fields completely untouched
        assert s.n_simulated == 7
        assert s.mean_tas == 1.0
        assert s.recall == 1.0

    def test_taxon_with_zero_scored_rows_gets_new_all_zero_entry(self):
        """The core real-data case this exists for: a taxon whose reads 100%
        failed to align has NO entry in taxon_summaries at all (summarize_by_
        true_taxon only ever creates an entry when it sees >=1 score) -- it
        must not stay invisible once its true input count is known."""
        summaries: dict = {}
        apply_input_read_counts(summaries, {TRUE: 5}, taxonomy=None)
        assert TRUE in summaries
        s = summaries[TRUE]
        assert s.n_simulated == 0
        assert s.n_input_reads == 5
        assert s.n_never_aligned == 5
        assert s.recall_of_input == pytest.approx(0.0)
        assert s.mean_tas_of_input == pytest.approx(0.0)

    def test_true_negatives_are_disjoint_from_input_reads(self):
        # TN (dedup-dropped) reads are removed from a sample BEFORE the
        # post-dedup FASTA is written, so they can never be part of
        # n_input_reads -- n_TN and n_input_reads count disjoint populations,
        # unlike the old (wrong) premise that n_TN reads were a subset of
        # n_input_reads to be subtracted back out. Here: 3 real aligned reads
        # (all TP_exact) + 2 TN reads folded in already (n_simulated=5,
        # n_TN=2, mean_tas=1.0 -- summarize_by_true_taxon's own mean_tas
        # already excludes TN, matching how this fixture would look after a
        # real score_simulation_from_read_rows(extra_scores=tn_scores) call),
        # and the post-dedup query FASTA had 4 reads total for this taxon (3
        # aligned + 1 that never produced an assignment row).
        summaries = {
            TRUE: TaxonSimSummary(taxid=TRUE, n_simulated=5, n_TN=2, mean_tas=1.0),
        }
        apply_input_read_counts(summaries, {TRUE: 4})
        s = summaries[TRUE]
        # eligible_scored = n_simulated - n_TN = 3 (the real aligned count)
        # n_never_aligned = n_input_reads - eligible_scored = 4 - 3 = 1
        assert s.n_never_aligned == 1
        # eligible_input = n_input_reads (NOT n_input_reads - n_TN)
        # recall_of_input = (4 - 0 unclassified - 1 never_aligned) / 4 = 0.75
        assert s.recall_of_input == pytest.approx(0.75)
        # mean_tas_of_input: tas_sum (3 * 1.0 = 3) / eligible_input (4) = 0.75
        assert s.mean_tas_of_input == pytest.approx(0.75)

    def test_taxon_not_in_input_map_is_untouched(self):
        summaries = {
            TRUE: TaxonSimSummary(taxid=TRUE, n_simulated=3, recall=1.0),
        }
        apply_input_read_counts(summaries, {})
        s = summaries[TRUE]
        assert s.n_input_reads == 0
        assert s.n_never_aligned == 0
        assert s.recall_of_input == 0.0

    def test_taxonomy_backfills_name_for_new_zero_row_entry(self, taxonomy):
        summaries: dict = {}
        apply_input_read_counts(summaries, {TRUE: 2}, taxonomy=taxonomy)
        assert summaries[TRUE].name == taxonomy.name(TRUE)


def _write_query_fasta(tmp_path, read_ids, name="query.fasta"):
    p = tmp_path / name
    with open(p, "w", encoding="utf-8") as fh:
        for rid in read_ids:
            fh.write(f">{rid}\nACGT\n")
    return p


class TestScoreSimulationFromReadRowsWithQueryFasta:
    """query_fasta_path integration: the real bug this closes is that a read
    with zero LAST alignment blocks never reaches pairs_provider() at all, so
    n_simulated/recall/mean_tas silently only ever describe the ALIGNED
    subset. query_fasta_path independently counts the TRUE simulated
    population from the original query file."""

    def test_never_aligned_reads_reduce_recall_of_input_but_not_recall(self, tmp_path, taxonomy):
        idx = _write_gz_index(tmp_path, [("NC_1.1", TRUE, "10", "a")])
        # Only 2 of these 5 simulated reads ever produced an assignment row.
        aligned_rows = [
            ("NC_1.1:+:1:2:a/1", TRUE),
            ("NC_1.1:+:3:4:b/1", TRUE),
        ]
        query_fasta = _write_query_fasta(tmp_path, [
            "NC_1.1:+:1:2:a/1", "NC_1.1:+:3:4:b/1",
            "NC_1.1:+:5:6:c/1", "NC_1.1:+:7:8:d/1", "NC_1.1:+:9:10:e/1",
        ])
        result = score_simulation_from_read_rows(
            lambda: iter(aligned_rows), taxonomy, idx, query_fasta_path=query_fasta,
        )
        s = result.taxon_summaries[TRUE]
        assert s.n_simulated == 2
        assert s.recall == 1.0  # unchanged: 2/2 aligned reads were TP_exact
        assert s.n_input_reads == 5
        assert s.n_never_aligned == 3
        assert s.recall_of_input == pytest.approx(2 / 5)
        assert result.n_ground_truth_taxa_with_zero_rows == 0

    def test_taxon_with_100pct_never_aligned_reads_gets_zero_row_entry(self, tmp_path, taxonomy):
        never_aligned_taxid = "100003"  # Species S2, a real taxid in the fixture
        idx = _write_gz_index(
            tmp_path, [("NC_1.1", TRUE, "10", "a"), ("NC_2.1", never_aligned_taxid, "10", "b")],
        )
        # NC_2.1/S2 is fully simulated (3 reads) but NONE of them ever
        # aligned -- absent from aligned_rows entirely.
        aligned_rows = [("NC_1.1:+:1:2:a/1", TRUE)]
        query_fasta = _write_query_fasta(tmp_path, [
            "NC_1.1:+:1:2:a/1",
            "NC_2.1:+:1:2:x/1", "NC_2.1:+:3:4:y/1", "NC_2.1:+:5:6:z/1",
        ])
        result = score_simulation_from_read_rows(
            lambda: iter(aligned_rows), taxonomy, idx, query_fasta_path=query_fasta,
        )
        assert never_aligned_taxid in result.taxon_summaries
        other = result.taxon_summaries[never_aligned_taxid]
        assert other.n_simulated == 0
        assert other.n_input_reads == 3
        assert other.n_never_aligned == 3
        assert other.recall_of_input == 0.0
        assert result.n_ground_truth_taxa_with_zero_rows == 1

    def test_without_query_fasta_new_fields_stay_at_zero_default(self, tmp_path, taxonomy):
        """Backward compatibility: omitting query_fasta_path (every existing
        caller, until each is updated) leaves the new fields at their inert
        defaults -- no behavior change for anything that doesn't opt in."""
        idx = _write_gz_index(tmp_path, [("NC_1.1", TRUE, "10", "a")])
        rows = [("NC_1.1:+:1:2:a/1", TRUE)]
        result = score_simulation_from_read_rows(lambda: iter(rows), taxonomy, idx)
        s = result.taxon_summaries[TRUE]
        assert s.n_input_reads == 0
        assert s.n_never_aligned == 0
        assert s.recall_of_input == 0.0
        assert result.n_ground_truth_taxa_with_zero_rows == 0

    def test_query_fasta_resolution_failure_falls_back_to_scored_rows_only(
        self, tmp_path, taxonomy, capsys
    ):
        """The graceful-degradation path (simulation.py's ValueError handler
        around resolve_accession_set): a never-aligned read can legitimately
        carry an accession no resolution source has ever heard of -- if
        folding query_fasta_path's own accessions into the combined
        resolution pass pushes the fraction below min_resolution_fraction,
        that must NOT abort scoring that would otherwise have succeeded from
        the scored rows alone. Only 1 of 4 combined accessions resolves here
        (25% < the 0.5 default), but the scored-rows-only accession set
        (just NC_1.1) resolves 100% -- the retry must succeed and silently
        drop back to "no query_fasta_path" behavior for this taxon."""
        idx = _write_gz_index(tmp_path, [("NC_1.1", TRUE, "10", "a")])
        aligned_rows = [("NC_1.1:+:1:2:a/1", TRUE)]
        query_fasta = _write_query_fasta(tmp_path, [
            "NC_1.1:+:1:2:a/1",
            "NC_UNKNOWNX.1:+:1:2:b/1", "NC_UNKNOWNY.1:+:1:2:c/1", "NC_UNKNOWNZ.1:+:1:2:d/1",
        ])

        result = score_simulation_from_read_rows(
            lambda: iter(aligned_rows), taxonomy, idx, query_fasta_path=query_fasta,
        )

        stderr = capsys.readouterr().err
        assert "pushed the combined resolution fraction below" in stderr, (
            "expected the graceful-degradation WARNING on stderr -- its absence means "
            "the fallback branch was never actually exercised by this fixture"
        )

        s = result.taxon_summaries[TRUE]
        # query_fasta_path's contribution was discarded on fallback -- same
        # inert defaults as the "no query_fasta_path given at all" case.
        assert s.n_input_reads == 0
        assert s.n_never_aligned == 0
        assert s.recall_of_input == 0.0
        assert result.n_ground_truth_taxa_with_zero_rows == 0
        # The scored row itself must still have scored normally -- the
        # fallback must not have aborted scoring altogether.
        assert s.n_simulated == 1
        assert s.recall == 1.0

    def test_query_fasta_resolution_failure_without_fallback_still_raises(self, tmp_path, taxonomy):
        """Sanity check on the fallback's own guard condition: if the
        scored-rows-only accession set ALSO fails resolution (not just the
        combined set), there is nothing to fall back to and the ValueError
        must propagate, not be silently swallowed."""
        idx = _write_gz_index(tmp_path, [("NC_1.1", TRUE, "10", "a")])
        # Every aligned-row accession is itself unresolvable -- the retry
        # against pairs_accessions alone would fail identically.
        aligned_rows = [("NC_UNRESOLVABLE.1:+:1:2:a/1", TRUE)]
        query_fasta = _write_query_fasta(tmp_path, [
            "NC_UNRESOLVABLE.1:+:1:2:a/1",
            "NC_UNKNOWNX.1:+:1:2:b/1", "NC_UNKNOWNY.1:+:1:2:c/1",
        ])
        with pytest.raises(ValueError, match="refusing to build ground truth"):
            score_simulation_from_read_rows(
                lambda: iter(aligned_rows), taxonomy, idx, query_fasta_path=query_fasta,
            )


class TestScoreDedupDroppedAsTn:
    """Row-preserving analogue of the ground-truth-dict + score_reads(TN)
    path, for reads dropped before classification (PCR duplicates)."""

    def test_each_dropped_row_scored_as_tn_independently(self, tmp_path, taxonomy):
        idx = _write_gz_index(tmp_path, [("NC_1.1", TRUE, "10", "a")])
        # Same dropped read_id appearing twice -- two distinct physical reads
        # both happened to be recognized as PCR duplicates.
        dropped = ["NC_1.1:+:1:2:a/1", "NC_1.1:+:1:2:a/1", "NC_1.1:+:5:6:b/1"]
        scores, n_rows, n_distinct = score_dedup_dropped_as_tn(lambda: iter(dropped), taxonomy, idx)
        assert n_rows == 3
        assert n_distinct == 2
        assert len(scores) == 3
        assert all(s.category == SimCategory.TN for s in scores)
        assert all(s.true_taxid == TRUE for s in scores)
        assert all(s.called_taxid is None for s in scores)

    def test_unresolvable_dropped_id_excluded(self, tmp_path, taxonomy):
        idx = _write_gz_index(tmp_path, [("NC_1.1", TRUE, "10", "a")])
        dropped = ["NC_1.1:+:1:2:a/1", "NC_UNKNOWN.1:+:1:2:b/1"]
        scores, _n_rows, _n_distinct = score_dedup_dropped_as_tn(
            lambda: iter(dropped), taxonomy, idx, min_resolution_fraction=0.1,
        )
        assert [s.read_id for s in scores] == ["NC_1.1:+:1:2:a/1"]

    def test_low_resolution_fraction_raises(self, tmp_path, taxonomy):
        idx = _write_gz_index(tmp_path, [("NC_1.1", TRUE, "10", "a")])
        dropped = ["NC_1.1:+:1:2:a/1", "NC_2.1:+:1:2:b/1", "NC_3.1:+:1:2:c/1"]
        with pytest.raises(ValueError, match="refusing to build ground truth"):
            score_dedup_dropped_as_tn(lambda: iter(dropped), taxonomy, idx, min_resolution_fraction=0.9)

    def test_missing_file_propagates_via_iter_dedup_dropped_ids(self, tmp_path, taxonomy):
        idx = _write_gz_index(tmp_path, [("NC_1.1", TRUE, "10", "a")])
        missing = tmp_path / "nope.txt"
        with pytest.raises(FileNotFoundError):
            score_dedup_dropped_as_tn(lambda: iter_dedup_dropped_ids(missing), taxonomy, idx)


class TestScoreSimulationFromReadRowsWithTnAndQueryFastaTogether:
    """The exact combination no test covered before this fix: true-negative
    (dedup-dropped) scores folded in via extra_scores TOGETHER with
    query_fasta_path's input-read-count enhancement, through the SAME
    score_simulation_from_read_rows call -- the shape every real cli.py call
    site now uses (extra_scores computed and passed in up front, not folded
    in afterward via a rebuild that discarded apply_input_read_counts'
    fields). A regression here would silently zero n_input_reads/
    n_never_aligned/recall_of_input/mean_tas_of_input again."""

    def test_tn_scores_and_query_fasta_compose_correctly(self, tmp_path, taxonomy):
        idx = _write_gz_index(tmp_path, [("NC_1.1", TRUE, "10", "a")])
        # 3 reads aligned (all TP_exact); 2 more reads for the same taxon were
        # dropped as PCR duplicates before dedup (never reach alignment at
        # all, so NOT in the query FASTA below); the post-dedup query FASTA
        # has 4 reads total for this taxon -- the 3 that aligned plus 1 that
        # never produced an assignment row.
        aligned_rows = [
            ("NC_1.1:+:1:2:a/1", TRUE),
            ("NC_1.1:+:3:4:b/1", TRUE),
            ("NC_1.1:+:5:6:c/1", TRUE),
        ]
        query_fasta = _write_query_fasta(tmp_path, [
            "NC_1.1:+:1:2:a/1", "NC_1.1:+:3:4:b/1", "NC_1.1:+:5:6:c/1",
            "NC_1.1:+:7:8:d/1",
        ])
        dropped = ["NC_1.1:+:9:10:e/1", "NC_1.1:+:11:12:f/1"]
        tn_scores, _n_rows, _n_distinct = score_dedup_dropped_as_tn(
            lambda: iter(dropped), taxonomy, idx,
        )
        assert len(tn_scores) == 2

        result = score_simulation_from_read_rows(
            lambda: iter(aligned_rows), taxonomy, idx,
            query_fasta_path=query_fasta, extra_scores=tn_scores,
        )
        s = result.taxon_summaries[TRUE]
        # n_simulated includes the folded-in TN scores (3 aligned + 2 TN = 5)
        assert s.n_simulated == 5
        assert s.n_TN == 2
        # recall/mean_tas (the pre-existing fields) already exclude TN via
        # summarize_by_true_taxon's own eligible = n_simulated - n_TN.
        assert s.recall == 1.0
        assert s.mean_tas == pytest.approx(1.0)
        # The fields this fix exists for must NOT be silently zeroed by the
        # TN fold-in -- this is the exact defect the adversarial review found.
        assert s.n_input_reads == 4
        assert s.n_never_aligned == 1  # 4 input - (5 simulated - 2 TN) = 1
        assert s.recall_of_input == pytest.approx(0.75)  # (4-0-1)/4
        assert s.mean_tas_of_input == pytest.approx(0.75)  # (1.0*3)/4
        # n_scored_reads reflects the full folded-in population.
        assert result.n_scored_reads == len(result.scores) == 5

    def test_zero_row_taxon_synthesized_even_with_tn_scores_present(self, tmp_path, taxonomy):
        """A ground-truth taxon that is 100% never-aligned must still get a
        synthesized zero-row entry when TN scores for a DIFFERENT taxon are
        also being folded into the same call."""
        never_aligned_taxid = "100003"
        idx = _write_gz_index(
            tmp_path, [("NC_1.1", TRUE, "10", "a"), ("NC_2.1", never_aligned_taxid, "10", "b")],
        )
        aligned_rows = [("NC_1.1:+:1:2:a/1", TRUE)]
        query_fasta = _write_query_fasta(tmp_path, [
            "NC_1.1:+:1:2:a/1",
            "NC_2.1:+:1:2:x/1", "NC_2.1:+:3:4:y/1",
        ])
        dropped = ["NC_1.1:+:5:6:c/1"]
        tn_scores, _n_rows, _n_distinct = score_dedup_dropped_as_tn(
            lambda: iter(dropped), taxonomy, idx,
        )
        result = score_simulation_from_read_rows(
            lambda: iter(aligned_rows), taxonomy, idx,
            query_fasta_path=query_fasta, extra_scores=tn_scores,
        )
        assert never_aligned_taxid in result.taxon_summaries
        other = result.taxon_summaries[never_aligned_taxid]
        assert other.n_simulated == 0
        assert other.n_input_reads == 2
        assert other.n_never_aligned == 2
        assert result.n_ground_truth_taxa_with_zero_rows == 1
        # The TP taxon's TN score is still folded in correctly alongside it.
        assert result.taxon_summaries[TRUE].n_TN == 1


class TestEndToEndCollisionRecoveryFromRealFile:
    """A tiny synthetic read_assignments.tsv on disk, shaped like the real
    bug (one read_id shared by several physical reads with different calls),
    proving the row-preserving path recovers reads the dict-based path
    silently dropped -- the actual regression this fix closes."""

    def test_tsv_with_colliding_ids_fully_recovered(self, tmp_path, taxonomy):
        ra_tsv = tmp_path / "sample.read_assignments.tsv"
        ra_tsv.write_text(
            "read_id\tsample_id\tassigned_taxid\tstatus\n"
            f"NC_1.1:+:1:2:a/1\ts\t{TRUE}\tassigned\n"
            f"NC_1.1:+:1:2:a/1\ts\t{TRUE}\tassigned\n"
            f"NC_1.1:+:1:2:a/1\ts\t100003\tassigned\n"
            f"NC_1.1:+:1:2:a/1\ts\t0\tunclassified_no_hits\n"
            f"NC_1.1:+:1:2:a/1\ts\t100040\tassigned\n"
        )
        idx = _write_gz_index(tmp_path, [("NC_1.1", TRUE, "10", "a")])

        # Old path: collapses to the LAST row's call only.
        old_ground_truth = build_ground_truth_from_read_ids(
            load_called_taxids_from_read_assignments(ra_tsv).keys(), idx,
        )
        old_called = load_called_taxids_from_read_assignments(ra_tsv)
        old_result = score_simulation(old_ground_truth, old_called, taxonomy)
        assert old_result.n_scored_reads == 1

        # New path: every one of the 5 physical rows is scored.
        new_result = score_simulation_from_read_rows(
            lambda: iter_read_assignment_pairs(ra_tsv), taxonomy, idx,
        )
        assert new_result.n_scored_reads == 5
        assert new_result.n_rows == 5
        assert new_result.n_distinct_read_ids == 1
        assert new_result.n_duplicate_id_rows == 4
        summary = new_result.taxon_summaries[TRUE]
        assert summary.n_simulated == 5
        assert summary.n_TP_exact == 2
        assert summary.n_near_TP == 1
        assert summary.n_unclassified == 1
        assert summary.n_FP_severe == 1
