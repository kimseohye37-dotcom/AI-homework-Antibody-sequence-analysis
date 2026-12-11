"""Extract a motif-delimited antibody region from a full translated protein."""

from __future__ import annotations

from dataclasses import dataclass, field

from src.fr1_detection import detect_fr1_start
from src.sequence_translation import (
    END_MOTIF_NOT_FOUND,
    MULTIPLE_EXTRACTION_CANDIDATES,
    NO_VALID_READING_FRAME,
    PREMATURE_STOP_CODON,
    START_MOTIF_NOT_FOUND,
    TranslationResult,
)


_AA_MOTIF = frozenset("ACDEFGHIKLMNPQRSTVWYBXZJUO*")


@dataclass
class AntibodyExtractionResult:
    """Stage 2 outcome for one translated protein.

    Motif positions are one-based residue positions in the full translated
    protein, which makes them directly useful in a human-readable report.
    """

    record_id: str | None = None
    record_index: int | None = None
    antibody_sequence: str | None = None
    status: str = "failed"
    start_position: int | None = None
    tag_start_position: int | None = None
    reading_frame: str | None = None
    strand: str | None = None
    translation_status: str | None = None
    translation_warnings: list[str] = field(default_factory=list)
    failure_reasons: list[str] = field(default_factory=list)
    diagnostics: list[str] = field(default_factory=list)
    detected_start_pattern: str | None = None
    detected_domain_type: str | None = None
    detected_start_position: int | None = None
    input_start_motif: str | None = None
    detected_start_motif: str | None = None
    start_mismatch_count: int | None = None
    start_match_type: str | None = None
    candidate_count: int = 0
    detection_status: str = "not_evaluated"
    confidence: str = "none"
    validation_status: str = "not_evaluated"
    error_details: list[str] = field(default_factory=list)


def _validate_motif(motif: str, name: str) -> str:
    if not isinstance(motif, str) or not motif.strip():
        raise ValueError(f"{name} motif must be a non-empty amino acid sequence.")
    normalized = motif.strip().upper()
    invalid = sorted(set(normalized) - _AA_MOTIF)
    if invalid:
        raise ValueError(
            f"{name} motif contains invalid amino acid symbol(s): {''.join(invalid)}"
        )
    return normalized


def _occurrences(sequence: str, motif: str) -> list[int]:
    positions: list[int] = []
    offset = 0
    while True:
        found = sequence.find(motif, offset)
        if found < 0:
            return positions
        positions.append(found)
        offset = found + 1


def _could_match_with_x(sequence: str, motif: str) -> bool:
    width = len(motif)
    return any(
        "X" in window
        and all(actual == expected or actual == "X" for actual, expected in zip(window, motif))
        for window in (
            sequence[index : index + width]
            for index in range(max(0, len(sequence) - width + 1))
        )
    )


def extract_antibody_region(
    full_protein: str | TranslationResult,
    start_motif: str | None = None,
    tag_start_motif: str | None = None,
    *,
    include_start_motif: bool = True,
    include_tag_motif: bool = False,
) -> AntibodyExtractionResult:
    """Extract from the complete antibody start motif up to the tag motif.

    ``full_protein`` may be a raw amino acid string or a successful
    :class:`TranslationResult`. Set ``start_motif=None`` to automatically
    detect and validate an FR1 start candidate across the complete protein.
    By default the start motif is included and the tag motif is excluded, which
    preserves the established behavior. Set the two inclusion flags to define
    alternative user-supplied boundary semantics. Missing or ambiguous
    boundaries and internal stops fail safely.
    """
    tag = _validate_motif(tag_start_motif, "Tag start")
    start = None if start_motif is None else _validate_motif(start_motif, "Start")

    if isinstance(full_protein, TranslationResult):
        result = AntibodyExtractionResult(
            record_id=full_protein.record_id,
            record_index=full_protein.record_index,
            reading_frame=full_protein.reading_frame,
            strand=full_protein.strand,
            translation_status=full_protein.status,
            translation_warnings=list(full_protein.warnings),
            input_start_motif=full_protein.input_start_motif or start,
            detected_start_motif=full_protein.matched_start_motif,
            start_mismatch_count=full_protein.start_mismatch_count,
            start_match_type=full_protein.start_match_type,
        )
        if full_protein.status != "success" or full_protein.translated_sequence is None:
            result.error_details.append(
                "Cannot extract antibody region because translation did not succeed."
            )
            result.failure_reasons.extend(full_protein.failure_reasons)
            result.diagnostics.extend(full_protein.diagnostics)
            return result
        protein = full_protein.selected_frame_sequence or full_protein.translated_sequence
        if full_protein.matched_start_motif:
            start = full_protein.matched_start_motif
    elif isinstance(full_protein, str):
        result = AntibodyExtractionResult()
        protein = full_protein
        result.input_start_motif = start
        result.detected_start_motif = start
        result.start_mismatch_count = 0 if start is not None else None
        result.start_match_type = "exact" if start is not None else None
    else:
        raise TypeError("full_protein must be an amino acid string or TranslationResult")

    protein_upper = protein.upper()
    if start is None:
        detection = detect_fr1_start(protein)
        result.detected_start_pattern = detection.detected_start_pattern
        result.detected_domain_type = detection.detected_domain_type
        result.detected_start_position = detection.detected_start_position
        result.candidate_count = detection.candidate_count
        result.detection_status = detection.detection_status
        result.confidence = detection.confidence
        result.validation_status = detection.validation_status
        if detection.detection_status == "not_found":
            result.error_details.extend(detection.error_details)
            result.failure_reasons.append(START_MOTIF_NOT_FOUND)
            if not _occurrences(protein_upper, tag):
                result.failure_reasons.append(END_MOTIF_NOT_FOUND)
            return result
        if detection.detection_status == "ambiguous":
            result.status = "ambiguous"
            result.error_details.extend(detection.error_details)
            if detection.candidate_count > 1:
                result.failure_reasons.append(MULTIPLE_EXTRACTION_CANDIDATES)
            else:
                result.failure_reasons.append(NO_VALID_READING_FRAME)
            return result
        if detection.validation_status != "validated_candidate":
            result.status = "needs_user_confirmation"
            result.error_details.extend(detection.error_details)
            result.failure_reasons.append(NO_VALID_READING_FRAME)
            return result
        # A fully validated candidate has exactly one start pattern.
        start = detection.candidates[0].patterns[0]
        result.detected_start_motif = start
        result.start_match_type = "fr1"
    else:
        result.detection_status = "manual"
        result.validation_status = "not_applicable"
        result.input_start_motif = result.input_start_motif or start
        result.detected_start_motif = result.detected_start_motif or start
        if result.start_mismatch_count is None and start is not None:
            result.start_mismatch_count = 0
        result.start_match_type = result.start_match_type or ("exact" if start is not None else None)

    starts = _occurrences(protein_upper, start)
    tags = _occurrences(protein_upper, tag)
    if starts:
        result.start_position = starts[0] + 1
    if tags:
        result.tag_start_position = tags[0] + 1

    if not starts or not tags:
        possible_from_x = _could_match_with_x(protein_upper, start) or _could_match_with_x(
            protein_upper, tag
        )
        if possible_from_x:
            result.status = "ambiguous"
            result.error_details.append(
                "Ambiguous translated residue(s) may affect antibody or tag motif matching."
            )
            result.failure_reasons.append(NO_VALID_READING_FRAME)
            result.diagnostics.append(
                "Ambiguous translated residue(s) prevented confirmation of a boundary motif."
            )
        else:
            if not starts:
                result.failure_reasons.append(START_MOTIF_NOT_FOUND)
            if not tags:
                result.failure_reasons.append(END_MOTIF_NOT_FOUND)
            result.error_details.append(
                "Antibody start motif or C-terminal tag start motif was not found."
            )
        return result

    if len(starts) != 1 or len(tags) != 1:
        result.status = "ambiguous"
        result.failure_reasons.append(MULTIPLE_EXTRACTION_CANDIDATES)
        result.error_details.append(
            "Repeated motif occurrences create multiple possible antibody extraction regions."
        )
        return result

    start_index, tag_index = starts[0], tags[0]
    if start_index >= tag_index or start_index + len(start) > tag_index:
        result.failure_reasons.append(NO_VALID_READING_FRAME)
        result.error_details.append(
            "Antibody start motif must occur before and not overlap the C-terminal tag motif."
        )
        return result

    extracted_start = start_index if include_start_motif else start_index + len(start)
    extracted_end = tag_index + len(tag) if include_tag_motif else tag_index
    extracted = protein[extracted_start:extracted_end]
    if "*" in extracted:
        result.failure_reasons.append(PREMATURE_STOP_CODON)
        stop_position = extracted_start + extracted.index("*") + 1
        result.diagnostics.append(
            f"{PREMATURE_STOP_CODON} at translated position {stop_position} between the selected boundaries."
        )
        result.error_details.append(
            "An internal stop codon occurs within the antibody region."
        )
        return result

    result.antibody_sequence = extracted
    result.status = "success"
    return result


__all__ = ["AntibodyExtractionResult", "extract_antibody_region"]
