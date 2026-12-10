import csv
import tempfile
import unittest
from pathlib import Path

from src.antibody_extraction import AntibodyExtractionResult
from src.processing_report import (
    REPORT_COLUMNS,
    build_processing_report_rows,
    write_processing_report_csv,
)
from src.sequence_translation import TranslationResult


class ProcessingReportTests(unittest.TestCase):
    def test_report_rows_include_detection_and_extraction_fields(self):
        translation = TranslationResult(
            record_id="duplicate",
            record_index=2,
            reading_frame="+2",
            strand="+",
            status="success",
            warnings=["ambiguous DNA"],
            detected_start_pattern="QVQL",
            detected_domain_type="VH",
            detected_start_position=12,
            candidate_count=1,
            detection_status="found",
            validation_status="validated_candidate",
            confidence="high",
        )
        extraction = AntibodyExtractionResult(
            record_id="duplicate",
            record_index=2,
            status="success",
            start_position=12,
            tag_start_position=121,
            reading_frame="+2",
            strand="+",
            translation_status="success",
            detected_start_pattern="QVQL",
            detected_domain_type="VH",
            detected_start_position=12,
            candidate_count=1,
            detection_status="found",
            confidence="high",
            validation_status="validated_candidate",
        )
        rows = build_processing_report_rows([translation], [extraction])
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["record_id"], "duplicate")
        self.assertEqual(rows[0]["record_index"], 2)
        self.assertEqual(rows[0]["detected_start_pattern"], "QVQL")
        self.assertEqual(rows[0]["detected_domain_type"], "VH")
        self.assertEqual(rows[0]["detected_start_position"], 12)
        self.assertEqual(rows[0]["candidate_count"], 1)
        self.assertEqual(rows[0]["detection_status"], "found")
        self.assertEqual(rows[0]["validation_status"], "validated_candidate")
        self.assertEqual(rows[0]["confidence"], "high")
        self.assertEqual(rows[0]["tag_start_position"], 121)
        self.assertEqual(rows[0]["translation_warnings"], "ambiguous DNA")
        self.assertEqual(set(REPORT_COLUMNS), set(rows[0]))

    def test_csv_writer_keeps_duplicate_ids_as_separate_rows(self):
        translations = [
            TranslationResult(record_id="dup", record_index=i, status="success")
            for i in (1, 2)
        ]
        extractions = [
            AntibodyExtractionResult(record_id="dup", record_index=i, status="success")
            for i in (1, 2)
        ]
        with tempfile.TemporaryDirectory() as temp_dir:
            destination = Path(temp_dir) / "processing_report.csv"
            write_processing_report_csv(translations, extractions, destination)
            with destination.open(newline="", encoding="utf-8-sig") as csv_file:
                rows = list(csv.DictReader(csv_file))
        self.assertEqual(len(rows), 2)
        self.assertEqual([row["record_id"] for row in rows], ["dup", "dup"])
        self.assertEqual([row["record_index"] for row in rows], ["1", "2"])


if __name__ == "__main__":
    unittest.main()
