"""CSV report serialization for translation and antibody extraction results."""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Iterable

from src.antibody_extraction import AntibodyExtractionResult
from src.sequence_translation import TranslationResult


REPORT_COLUMNS = [
    "record_id",
    "record_index",
    "reading_frame",
    "strand",
    "translation_status",
    "translation_warnings",
    "translation_failure_reason",
    "translation_diagnostics",
    "antibody_extraction_status",
    "antibody_extraction_failure_reason",
    "antibody_extraction_diagnostics",
    "input_start_motif",
    "detected_start_motif",
    "start_mismatch_count",
    "start_match_type",
    "detected_start_pattern",
    "detected_domain_type",
    "detected_start_position",
    "candidate_count",
    "candidate_details",
    "detection_status",
    "confidence",
    "validation_status",
    "tag_start_position",
    "failure_or_ambiguity_reasons",
]


def build_processing_report_rows(
    translations: Iterable[TranslationResult],
    extractions: Iterable[AntibodyExtractionResult],
) -> list[dict[str, str | int | None]]:
    """Build one report row per input translation, preserving record order."""
    extraction_by_index = {
        result.record_index: result
        for result in extractions
        if result.record_index is not None
    }
    rows: list[dict[str, str | int | None]] = []
    for translation in translations:
        extraction = extraction_by_index.get(translation.record_index)
        detected_pattern = (
            extraction.detected_start_pattern if extraction else None
        ) or translation.detected_start_pattern
        detected_domain = (
            extraction.detected_domain_type if extraction else None
        ) or translation.detected_domain_type
        detected_position = (
            extraction.detected_start_position if extraction else None
        ) or translation.detected_start_position
        candidate_count = (
            extraction.candidate_count
            if extraction and extraction.candidate_count
            else translation.candidate_count
        )
        detection_status = (
            extraction.detection_status
            if extraction and extraction.detection_status != "not_evaluated"
            else translation.detection_status
        )
        confidence = (
            extraction.confidence
            if extraction and extraction.confidence != "none"
            else translation.confidence
        )
        validation_status = (
            extraction.validation_status
            if extraction and extraction.validation_status != "not_evaluated"
            else translation.validation_status
        )
        reasons = list(translation.error_details)
        if extraction:
            reasons.extend(extraction.error_details)
        rows.append(
            {
                "record_id": translation.record_id,
                "record_index": translation.record_index,
                "reading_frame": translation.reading_frame,
                "strand": translation.strand,
                "translation_status": translation.status,
                "translation_warnings": "; ".join(translation.warnings),
                "translation_failure_reason": "; ".join(translation.failure_reasons),
                "translation_diagnostics": "; ".join(translation.diagnostics),
                "antibody_extraction_status": extraction.status if extraction else "not_run",
                "antibody_extraction_failure_reason": (
                    "; ".join(extraction.failure_reasons) if extraction else ""
                ),
                "antibody_extraction_diagnostics": (
                    "; ".join(extraction.diagnostics) if extraction else ""
                ),
                "input_start_motif": (
                    extraction.input_start_motif if extraction else None
                ) or translation.input_start_motif,
                "detected_start_motif": (
                    extraction.detected_start_motif if extraction else None
                ) or translation.matched_start_motif,
                "start_mismatch_count": (
                    extraction.start_mismatch_count
                    if extraction and extraction.start_mismatch_count is not None
                    else translation.start_mismatch_count
                ),
                "start_match_type": (
                    extraction.start_match_type if extraction else None
                ) or translation.start_match_type,
                "detected_start_pattern": detected_pattern,
                "detected_domain_type": detected_domain,
                "detected_start_position": detected_position,
                "candidate_count": candidate_count,
                "candidate_details": "; ".join(
                    f"{item.get('reading_frame')}:{item.get('actual_start_motif')} "
                    f"({item.get('mismatch_count')} mismatch; end {item.get('end_position')})"
                    for item in translation.candidate_details
                ),
                "detection_status": detection_status,
                "confidence": confidence,
                "validation_status": validation_status,
                "tag_start_position": extraction.tag_start_position if extraction else None,
                "failure_or_ambiguity_reasons": "; ".join(reasons),
            }
        )
    return rows


def write_processing_report_csv(
    translations: Iterable[TranslationResult],
    extractions: Iterable[AntibodyExtractionResult],
    destination: str | Path,
) -> Path:
    """Write the combined per-record results to a CSV file."""
    path = Path(destination)
    rows = build_processing_report_rows(translations, extractions)
    with path.open("w", newline="", encoding="utf-8-sig") as report_file:
        writer = csv.DictWriter(report_file, fieldnames=REPORT_COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    return path


__all__ = ["REPORT_COLUMNS", "build_processing_report_rows", "write_processing_report_csv"]
