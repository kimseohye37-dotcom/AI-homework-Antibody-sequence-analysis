import csv
import tempfile
import unittest
from io import BytesIO
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
from zipfile import ZipFile

from Bio import SeqIO

from src.analysis_pipeline import (
    analyze_dna_fasta,
    create_result_archive,
    get_annotation_preview,
    read_annotation_preview_from_workbook,
)
from src.imgt_annotation import ImgtAnnotationResult


class AnalysisPipelineTests(unittest.TestCase):
    def test_annotation_preview_matches_workbook_and_supports_older_results(self):
        fasta = ">clone-1\nATGAAATGGGCTGCTCGTTATTTT\n"

        def fake_annotations(records):
            return {
                record_index: ImgtAnnotationResult(
                    record_index=record_index,
                    status="success",
                    chain_type="H",
                    regions={
                        "FR1": "",
                        "CDR1": "AA",
                        "FR2": "",
                        "CDR2": "R",
                        "FR3": "",
                        "CDR3": "RYF",
                        "FR4": "",
                    },
                )
                for record_index, _record_id, _sequence in records
            }

        with tempfile.TemporaryDirectory() as directory:
            with patch("src.analysis_pipeline.annotate_vhh_sequences", fake_annotations):
                result = analyze_dna_fasta(
                    fasta,
                    start_motif="MKW",
                    end_motif="RYF",
                    output_dir=directory,
                )

            workbook_rows = read_annotation_preview_from_workbook(
                result.output_paths["analysis_workbook"]
            )
            self.assertEqual(result.annotation_preview, workbook_rows)
            self.assertEqual(get_annotation_preview(result), workbook_rows)

            # Streamlit can retain a result object created before the preview
            # field was introduced. In that case, the workbook remains the
            # canonical source for the same annotation table.
            older_result = SimpleNamespace(output_paths=result.output_paths)
            self.assertEqual(get_annotation_preview(older_result), workbook_rows)

        self.assertEqual(
            list(workbook_rows[0]),
            [
                "ID", "Full_read", "VHH_aa", "CDR1_len", "CDR2_len", "CDR3_len",
                "CDR1", "CDR2", "CDR3", "VHH_AA_sequence",
            ],
        )
        self.assertEqual(workbook_rows[0]["CDR1"], "AA")
        self.assertEqual(workbook_rows[0]["CDR2"], "R")
        self.assertEqual(workbook_rows[0]["CDR3"], "RYF")

    def test_translates_extracts_clusters_and_writes_downloadable_artifacts(self):
        dna = "ATGAAATGGGCTGCTCGTTATTTT"
        fasta = f">clone-1\n{dna}\n"
        with tempfile.TemporaryDirectory() as directory:
            result = analyze_dna_fasta(
                fasta,
                start_motif="MKW",
                end_motif="RYF",
                output_dir=directory,
            )

            self.assertEqual(result.input_count, 1)
            self.assertEqual(result.extracted_count, 1)
            self.assertEqual(result.identity_threshold, 0.90)
            self.assertEqual(result.extractions[0].antibody_sequence, "AARYF")
            self.assertIsNotNone(result.similarity)
            self.assertEqual(result.similarity.representatives[0]["selection_status"], "singleton")
            for path in result.output_paths.values():
                self.assertTrue(Path(path).is_file(), path)
            with ZipFile(BytesIO(create_result_archive(result))) as archive:
                names = set(archive.namelist())
            self.assertIn(Path(result.output_paths["antibody_fasta"]).name, names)
            self.assertIn("similarity/pairwise_similarity_matrix.csv", names)
            self.assertIn("similarity/clustering_dendrogram.png", names)

    def test_failed_records_are_reported_while_valid_sequences_are_analyzed(self):
        valid = "ATGAAATGGGCTGCTCGTTATTTT"
        fasta = f">valid\n{valid}\n>missing-boundaries\nATGATGATG\n"
        with tempfile.TemporaryDirectory() as directory:
            result = analyze_dna_fasta(
                fasta,
                start_motif="MKW",
                end_motif="RYF",
                output_dir=directory,
            )
            self.assertEqual(result.input_count, 2)
            self.assertEqual(result.extracted_count, 1)
            self.assertEqual(result.failed_extraction_count, 1)
            self.assertEqual(len(result.similarity.clones), 1)
            status_csv = Path(result.output_paths["analysis_status"]).read_text(encoding="utf-8-sig")
            self.assertIn("included", status_csv)
            self.assertIn("excluded", status_csv)

    def test_full_vhh_reads_are_translated_through_tag_stop_without_changing_extraction(self):
        project_root = Path(__file__).resolve().parents[1]
        source = project_root / "tests" / "fixtures" / "synthetic_VHH_20_full_reads.fasta"
        with tempfile.TemporaryDirectory() as directory:
            result = analyze_dna_fasta(
                source,
                start_motif="PAMAMG",
                end_motif="TVSS",
                output_dir=directory,
            )
            translated = list(SeqIO.parse(result.output_paths["translated_fasta"], "fasta"))
            antibodies = list(SeqIO.parse(result.output_paths["antibody_fasta"], "fasta"))
            report_rows = list(csv.DictReader(result.output_paths["processing_report"].open(encoding="utf-8-sig")))

        self.assertEqual(len(translated), 20)
        self.assertEqual(len(antibodies), 20)
        self.assertEqual([record.id for record in translated], [record.id for record in antibodies])
        self.assertEqual(len({str(record.seq) for record in translated}), 20)
        self.assertEqual(len({str(record.seq) for record in antibodies}), 20)
        self.assertEqual(sum(item.start_match_type == "exact" for item in result.translations), 19)
        self.assertEqual(sum(item.start_match_type == "similar" for item in result.translations), 1)
        variant = next(item for item in result.translations if "VHH_variant_19|" in item.record_id)
        variant_extraction = next(item for item in result.extractions if item.record_index == variant.record_index)
        self.assertEqual(variant.reading_frame, "+2")
        self.assertEqual(variant.input_start_motif, "PAMAMG")
        self.assertEqual(variant.matched_start_motif, "PAMAMA")
        self.assertEqual(variant.start_mismatch_count, 1)
        self.assertEqual(variant.start_match_type, "similar")
        self.assertEqual(variant_extraction.status, "success")
        variant_report = next(row for row in report_rows if "VHH_variant_19|" in row["record_id"])
        self.assertEqual(variant_report["input_start_motif"], "PAMAMG")
        self.assertEqual(variant_report["detected_start_motif"], "PAMAMA")
        self.assertEqual(variant_report["start_mismatch_count"], "1")
        self.assertEqual(variant_report["start_match_type"], "similar")
        self.assertEqual(variant_report["tag_start_position"], str(variant_extraction.tag_start_position))
        translation_by_id = {item.record_id: item for item in result.translations}
        for full_record, antibody_record in zip(translated, antibodies):
            full = str(full_record.seq)
            antibody = str(antibody_record.seq)
            translation = translation_by_id[full_record.id]
            start_motif = translation.matched_start_motif
            start = full.index(start_motif)
            end = full.index("TVSS", start)
            his_tag = full.index("HHHHHH", end)
            stop = full.index("*", his_tag + len("HHHHHH"))
            self.assertLess(start, end)
            self.assertLess(end, his_tag)
            self.assertTrue(full.endswith("*"))
            self.assertEqual(full[start + len(start_motif) : end + len("TVSS")], antibody)
            self.assertTrue(antibody.endswith("TVSS"))
            self.assertEqual(len(antibody), 116)
            self.assertGreater(stop, his_tag)


if __name__ == "__main__":
    unittest.main()
