"""Translate multi-FASTA DNA records and select a motif-bearing reading frame.

Frame selection uses the supplied amino acid boundary motifs, while the
returned full protein extends from the selected frame's beginning through its
first in-frame stop codon. Antibody-region extraction is handled separately.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from io import StringIO
from pathlib import Path
from typing import TextIO

from Bio import SeqIO
from Bio.Seq import Seq

from src.fr1_detection import (
    FR1_START_PATTERNS,
    detect_fr1_start,
    find_fr1_candidates,
)


_IUPAC_DNA = frozenset("ACGTRYSWKMBDHVN")
_AA_MOTIF = frozenset("ACDEFGHIKLMNPQRSTVWYBXZJUO*")
DEFAULT_MAX_START_MISMATCHES = 1

START_MOTIF_NOT_FOUND = "Start motif not found"
END_MOTIF_NOT_FOUND = "End motif not found"
NO_IN_FRAME_STOP_CODON = "No in-frame stop codon detected"
PREMATURE_STOP_CODON = "Premature stop codon detected"
INVALID_NUCLEOTIDE_SEQUENCE = "Invalid nucleotide sequence"
MULTIPLE_EXTRACTION_CANDIDATES = "Multiple extraction candidates detected"
NO_VALID_READING_FRAME = "No valid reading frame detected"


class FastaInputError(ValueError):
    """Raised when the FASTA file as a whole cannot be parsed."""


@dataclass
class TranslationResult:
    """Outcome for one input FASTA record."""

    record_id: str
    record_index: int
    translated_sequence: str | None = None
    # Complete translation in the selected frame, including residues following
    # upstream stops, for downstream boundary extraction from full-read inputs.
    selected_frame_sequence: str | None = None
    input_start_motif: str | None = None
    matched_start_motif: str | None = None
    start_mismatch_count: int | None = None
    start_match_type: str | None = None
    tag_start_position: int | None = None
    candidate_details: list[dict[str, object]] = field(default_factory=list)
    reading_frame: str | None = None
    strand: str | None = None
    status: str = "failed"
    warnings: list[str] = field(default_factory=list)
    error_details: list[str] = field(default_factory=list)
    failure_reasons: list[str] = field(default_factory=list)
    diagnostics: list[str] = field(default_factory=list)
    detected_start_pattern: str | None = None
    detected_domain_type: str | None = None
    detected_start_position: int | None = None
    candidate_count: int = 0
    detection_status: str = "not_evaluated"
    validation_status: str = "not_evaluated"
    confidence: str = "none"
    validation_features: dict[str, bool] = field(default_factory=dict)


@dataclass(frozen=True)
class _Candidate:
    sequence: str
    frame: str
    strand: str
    start: int
    end: int
    start_pattern: str | None = None
    domain_type: str | None = None
    matched_start_motif: str | None = None
    mismatch_count: int = 0
    match_type: str = "exact"


def _read_fasta(source: str | Path | TextIO) -> list:
    if hasattr(source, "read"):
        try:
            text = source.read()
        except Exception as exc:  # pragma: no cover - depends on caller stream
            raise FastaInputError(f"Could not read FASTA input: {exc}") from exc
    elif isinstance(source, Path):
        try:
            text = source.read_text(encoding="utf-8")
        except (OSError, UnicodeError) as exc:
            raise FastaInputError(f"Could not read FASTA file: {exc}") from exc
    elif isinstance(source, str):
        if source.lstrip().startswith(">") or "\n" in source or "\r" in source:
            text = source
        else:
            try:
                text = Path(source).read_text(encoding="utf-8")
            except (OSError, UnicodeError) as exc:
                raise FastaInputError(f"Could not read FASTA file: {exc}") from exc
    else:
        raise TypeError("source must be FASTA text, a path, or a text stream")

    try:
        records = list(SeqIO.parse(StringIO(text), "fasta"))
    except Exception as exc:
        raise FastaInputError(f"Malformed FASTA input: {exc}") from exc
    if not records:
        raise FastaInputError("Malformed FASTA input: no FASTA records were found.")
    return records


def _validate_motif(motif: str, name: str) -> str:
    if not isinstance(motif, str) or not motif.strip():
        raise ValueError(f"{name} motif must be a non-empty amino acid sequence.")
    normalized = motif.strip().upper()
    invalid = sorted(set(normalized) - _AA_MOTIF)
    if invalid:
        raise ValueError(f"{name} motif contains invalid amino acid symbol(s): {''.join(invalid)}")
    return normalized


def _all_occurrences(sequence: str, motif: str) -> list[int]:
    positions: list[int] = []
    offset = 0
    while True:
        found = sequence.find(motif, offset)
        if found < 0:
            return positions
        positions.append(found)
        # Advance one residue so overlapping occurrences are detected.
        offset = found + 1


def _motif_hits(
    sequence: str, motif: str, max_mismatches: int
) -> list[tuple[int, str, int]]:
    """Return equal-length motif windows within a configurable Hamming limit."""
    hits: list[tuple[int, str, int]] = []
    width = len(motif)
    for position in range(max(0, len(sequence) - width + 1)):
        found = sequence[position : position + width]
        mismatch_count = sum(actual != expected for actual, expected in zip(found, motif))
        if mismatch_count <= max_mismatches:
            hits.append((position, found, mismatch_count))
    return hits


def _could_match_with_x(sequence: str, motif: str) -> bool:
    """Whether an X-containing window could be the motif if X were resolved."""
    width = len(motif)
    return any(
        "X" in window
        and all(actual == expected or actual == "X" for actual, expected in zip(window, motif))
        for window in (
            sequence[index : index + width]
            for index in range(max(0, len(sequence) - width + 1))
        )
    )


def _translate_frame(dna: str, offset: int, strand: str) -> tuple[str, int]:
    oriented = dna if strand == "+" else str(Seq(dna).reverse_complement())
    frame_dna = oriented[offset:]
    trailing = len(frame_dna) % 3
    complete = frame_dna[: len(frame_dna) - trailing] if trailing else frame_dna
    protein = str(Seq(complete).translate(table=1, to_stop=False)) if complete else ""
    frame_number = offset + 1 if strand == "+" else -(offset + 1)
    return protein, frame_number


def _frame_candidate(
    protein: str,
    start_motif: str,
    end_motif: str,
    frame: str,
    strand: str,
    max_mismatches: int = 0,
) -> tuple[list[_Candidate], bool]:
    """Return ordered motif-paired candidates and a multiplicity flag."""
    starts = _motif_hits(protein.upper(), start_motif, max_mismatches)
    ends = _all_occurrences(protein.upper(), end_motif)
    if not starts or not ends:
        return [], False
    candidates: list[_Candidate] = []
    for start, matched, mismatch_count in starts:
        for end in ends:
            if start < end and start + len(start_motif) <= end:
                candidates.append(
                    _Candidate(
                        sequence=protein,
                        frame=frame,
                        strand=strand,
                        start=start,
                        end=end,
                        matched_start_motif=matched,
                        mismatch_count=mismatch_count,
                        match_type="exact" if mismatch_count == 0 else "similar",
                    )
                )
    ambiguous = len(starts) != 1 or len(ends) != 1 or not candidates
    return candidates, ambiguous


def _automatic_frame_candidates(
    protein: str, tag_motif: str, frame: str, strand: str
) -> tuple[list[_Candidate], bool]:
    """Pair all distinct FR1 positions with a unique downstream tag boundary."""
    starts = find_fr1_candidates(protein)
    tags = _all_occurrences(protein.upper(), tag_motif)
    candidates: list[_Candidate] = []
    ambiguous = False
    for start in starts:
        start_index = start.position - 1
        max_pattern_length = max(map(len, start.patterns))
        possible_tags = [
            position for position in tags
            if position >= start_index + max_pattern_length
        ]
        if len(possible_tags) > 1:
            ambiguous = True
            continue
        if len(possible_tags) == 1:
            domain_type = (
                start.domain_types[0]
                if len(start.domain_types) == 1
                else "multiple"
            )
            candidates.append(
                _Candidate(
                    sequence=protein,
                    frame=frame,
                    strand=strand,
                    start=start_index,
                    end=possible_tags[0],
                    start_pattern="|".join(start.patterns),
                    domain_type=domain_type,
                )
            )

    if tags:
        for patterns in FR1_START_PATTERNS.values():
            if any(_could_match_with_x(protein.upper(), pattern) for pattern in patterns):
                ambiguous = True
                break
    return candidates, ambiguous


def _boundary_diagnostic_summary(
    frame_proteins: dict[str, str],
    start_motif: str | None,
    end_motif: str,
    max_mismatches: int,
) -> tuple[bool, bool, int, bool, bool, str]:
    """Summarize observed motif hits without inferring unobserved causes."""
    start_found = False
    end_found = False
    candidate_count = 0
    multiple_boundaries = False
    uncertain_boundary = False
    summaries: list[str] = []

    for frame, protein in frame_proteins.items():
        if start_motif is None:
            fr1_hits = find_fr1_candidates(protein)
            starts = [
                (item.position - 1, max(map(len, item.patterns)))
                for item in fr1_hits
            ]
            start_uncertain = any(
                _could_match_with_x(protein.upper(), pattern)
                for patterns in FR1_START_PATTERNS.values()
                for pattern in patterns
            )
        else:
            starts = [
                (position, len(start_motif))
                for position, _matched, _mismatches in _motif_hits(
                    protein.upper(), start_motif, max_mismatches
                )
            ]
            start_uncertain = _could_match_with_x(protein.upper(), start_motif)

        ends = _all_occurrences(protein.upper(), end_motif)
        end_uncertain = _could_match_with_x(protein.upper(), end_motif)
        start_found = start_found or bool(starts)
        end_found = end_found or bool(ends)
        pairs = [
            (start_position, end_position)
            for start_position, start_length in starts
            for end_position in ends
            if start_position + start_length <= end_position
        ]
        candidate_count += len(pairs)
        if pairs and (len(starts) > 1 or len(ends) > 1):
            multiple_boundaries = True
        if (start_uncertain and ends) or (end_uncertain and starts):
            uncertain_boundary = True
        summaries.append(
            f"{frame}: start_hits={len(starts)}, end_hits={len(ends)}, "
            f"ordered_candidates={len(pairs)}"
        )

    multiple_boundaries = multiple_boundaries or candidate_count > 1
    summary = "Frame scan: " + ("; ".join(summaries) if summaries else "no translated frames")
    return start_found, end_found, candidate_count, multiple_boundaries, uncertain_boundary, summary


def _process_record(
    record,
    index: int,
    start_motif: str | None,
    end_motif: str,
    max_start_mismatches: int,
) -> TranslationResult:
    result = TranslationResult(record_id=record.id, record_index=index)
    dna = str(record.seq).upper()
    if not dna:
        result.error_details.append("DNA sequence is empty.")
        result.failure_reasons.append(INVALID_NUCLEOTIDE_SEQUENCE)
        return result

    invalid = sorted(set(dna) - _IUPAC_DNA)
    if invalid:
        result.error_details.append(
            f"DNA sequence contains invalid character(s): {''.join(invalid)}."
        )
        result.failure_reasons.append(INVALID_NUCLEOTIDE_SEQUENCE)
        return result

    has_ambiguous = any(base not in "ACGT" for base in dna)
    if has_ambiguous:
        result.warnings.append("Sequence contains ambiguous IUPAC DNA bases; ambiguous codons may translate as X.")

    frame_proteins: dict[str, str] = {}

    def inspect_strand(
        strand: str, max_mismatches: int = 0
    ) -> tuple[list[_Candidate], bool, dict[str, str], set[str], set[str]]:
        candidates: list[_Candidate] = []
        multiplicity = False
        proteins: dict[str, str] = {}
        start_hit_frames: set[str] = set()
        end_hit_frames: set[str] = set()
        for offset in range(3):
            protein, frame_number = _translate_frame(dna, offset, strand)
            frame = f"{frame_number:+d}"
            proteins[frame] = protein
            frame_proteins[frame] = protein
            oriented_length = len(dna) - offset
            trailing = oriented_length % 3
            if trailing:
                warning = f"Frame {frame} has {trailing} trailing nucleotide(s); incomplete codon was ignored."
                if warning not in result.warnings:
                    result.warnings.append(warning)
            if start_motif is None:
                frame_candidates, ambiguous = _automatic_frame_candidates(
                    protein, end_motif, frame, strand
                )
                candidates.extend(frame_candidates)
                multiplicity = multiplicity or ambiguous
            else:
                frame_starts = _motif_hits(protein.upper(), start_motif, max_mismatches)
                frame_ends = _all_occurrences(protein.upper(), end_motif)
                if frame_starts:
                    start_hit_frames.add(frame)
                if frame_ends:
                    end_hit_frames.add(frame)
                frame_candidates, ambiguous = _frame_candidate(
                    protein,
                    start_motif,
                    end_motif,
                    frame,
                    strand,
                    max_mismatches=max_mismatches,
                )
                multiplicity = multiplicity or ambiguous
                for candidate in frame_candidates:
                    end_slice = candidate.sequence[
                        candidate.end : candidate.end + len(end_motif)
                    ]
                    if "X" in candidate.matched_start_motif or "X" in end_slice:
                        multiplicity = True
                    else:
                        candidates.append(candidate)
        return candidates, multiplicity, proteins, start_hit_frames, end_hit_frames

    def classify_unselected_frame(additional_detail: str | None = None) -> None:
        (
            start_found,
            end_found,
            ordered_candidates,
            multiple_boundaries,
            uncertain_boundary,
            summary,
        ) = _boundary_diagnostic_summary(
            frame_proteins, start_motif, end_motif, max_start_mismatches
        )
        if not start_found and not uncertain_boundary:
            result.failure_reasons.append(START_MOTIF_NOT_FOUND)
        if not end_found and not uncertain_boundary:
            result.failure_reasons.append(END_MOTIF_NOT_FOUND)
        if multiple_boundaries:
            result.failure_reasons.append(MULTIPLE_EXTRACTION_CANDIDATES)
        if (
            (start_found and end_found and ordered_candidates == 0)
            or uncertain_boundary
        ):
            result.failure_reasons.append(NO_VALID_READING_FRAME)
        if not result.failure_reasons:
            result.failure_reasons.append(NO_VALID_READING_FRAME)
        result.failure_reasons[:] = list(dict.fromkeys(result.failure_reasons))
        result.diagnostics.append(summary)
        if uncertain_boundary:
            result.diagnostics.append(
                "Ambiguous translated residue(s) could match a boundary motif; no frame was selected."
            )
        if additional_detail:
            result.diagnostics.append(additional_detail)

    selected: _Candidate | None = None
    if start_motif is not None:
        result.input_start_motif = start_motif

        def mark_ambiguous(candidates: list[_Candidate], reason: str) -> None:
            result.status = "ambiguous"
            result.candidate_count = len(candidates)
            result.candidate_details = [
                {
                    "reading_frame": candidate.frame,
                    "strand": candidate.strand,
                    "actual_start_motif": candidate.matched_start_motif,
                    "mismatch_count": candidate.mismatch_count,
                    "match_type": candidate.match_type,
                    "end_position": candidate.end + 1,
                }
                for candidate in candidates
            ]
            result.error_details.append(reason)
            classify_unselected_frame(reason)

        tiers = list(dict.fromkeys((0, max_start_mismatches)))
        for mismatch_limit in tiers:
            forward, forward_ambiguous, _, forward_start_hits, forward_end_hits = inspect_strand(
                "+", max_mismatches=mismatch_limit
            )
            split_forward = bool(
                forward_start_hits and forward_end_hits
                and not (forward_start_hits & forward_end_hits)
            )
            if split_forward:
                mark_ambiguous(
                    forward,
                    "Start and end motifs were found in different forward reading-frame candidates.",
                )
                return result
            if forward_ambiguous or len(forward) > 1:
                mark_ambiguous(
                    forward,
                    "Multiple or repeated start/end motif candidates were found in forward reading frames.",
                )
                return result
            if len(forward) == 1:
                selected = forward[0]
                break

            reverse, reverse_ambiguous, _, reverse_start_hits, reverse_end_hits = inspect_strand(
                "-", max_mismatches=mismatch_limit
            )
            split_reverse = bool(
                reverse_start_hits and reverse_end_hits
                and not (reverse_start_hits & reverse_end_hits)
            )
            cross_strand_split = bool(
                (forward_start_hits and reverse_end_hits)
                or (forward_end_hits and reverse_start_hits)
            )
            if split_reverse or cross_strand_split:
                mark_ambiguous(
                    [*forward, *reverse],
                    "Start and end motifs were found in different strand/frame candidates.",
                )
                return result
            if reverse_ambiguous or len(reverse) > 1:
                mark_ambiguous(
                    reverse,
                    "Multiple or repeated start/end motif candidates were found in reverse-complement reading frames.",
                )
                return result
            if len(reverse) == 1:
                selected = reverse[0]
                break

        if selected is None:
            result.error_details.append(
                f"No valid motif-delimited candidate was found within {max_start_mismatches} start-motif mismatch(es)."
            )
            classify_unselected_frame()
            return result
        result.matched_start_motif = selected.matched_start_motif
        result.start_mismatch_count = selected.mismatch_count
        result.start_match_type = selected.match_type
        result.tag_start_position = selected.end + 1
        result.candidate_count = 1
        result.candidate_details = [{
            "reading_frame": selected.frame,
            "strand": selected.strand,
            "actual_start_motif": selected.matched_start_motif,
            "mismatch_count": selected.mismatch_count,
            "match_type": selected.match_type,
            "end_position": selected.end + 1,
        }]
    else:
        forward, forward_ambiguous, forward_proteins, _, _ = inspect_strand("+")
        if len(forward) > 1:
            result.status = "ambiguous"
            result.candidate_count = len(forward)
            result.detection_status = "ambiguous"
            result.validation_status = "needs_user_confirmation"
            result.error_details.append("Multiple valid candidates were found in forward reading frames.")
            classify_unselected_frame(result.error_details[-1])
            return result
        if forward_ambiguous:
            result.status = "ambiguous"
            result.detection_status = "ambiguous"
            result.validation_status = "needs_user_confirmation"
            result.candidate_count = max(
                (len(find_fr1_candidates(protein)) for protein in forward_proteins.values()),
                default=0,
            )
            result.error_details.append("An ambiguous FR1 pattern match was found in forward reading frames.")
            classify_unselected_frame(result.error_details[-1])
            return result
        if len(forward) == 1:
            selected = forward[0]
        else:
            reverse, reverse_ambiguous, reverse_proteins, _, _ = inspect_strand("-")
            if len(reverse) > 1 or reverse_ambiguous:
                result.status = "ambiguous"
                result.detection_status = "ambiguous"
                result.validation_status = "needs_user_confirmation"
                result.candidate_count = len(reverse)
                result.error_details.append("Multiple or ambiguous FR1 candidates were found in reverse-complement frames.")
                classify_unselected_frame(result.error_details[-1])
                return result
            if len(reverse) == 1:
                selected = reverse[0]
            else:
                result.detection_status = "not_found"
                result.validation_status = "not_evaluated"
                result.error_details.append("No valid motif-delimited translation candidate was found.")
                classify_unselected_frame(result.error_details[-1])
                return result

    first_stop = selected.sequence.find("*")
    full_translation = (
        selected.sequence[: first_stop + 1]
        if first_stop >= 0
        else selected.sequence
    )
    result.translated_sequence = full_translation
    result.selected_frame_sequence = selected.sequence
    result.reading_frame = selected.frame
    result.strand = selected.strand
    extracted_region = selected.sequence[selected.start : selected.end]
    if "*" in extracted_region:
        stop_position = selected.start + extracted_region.index("*")
        result.warnings.append(
            f"Premature stop codon at translated position {stop_position + 1} occurs inside the antibody region."
        )
        result.diagnostics.append(
            f"{PREMATURE_STOP_CODON} at translated position {stop_position + 1} in reading frame {selected.frame}."
        )
    stop_after_end = selected.sequence.find("*", selected.end + len(end_motif))
    if stop_after_end < 0:
        result.diagnostics.append(
            f"{NO_IN_FRAME_STOP_CODON} downstream of the end motif in selected reading frame {selected.frame}."
        )

    if start_motif is None:
        detection = detect_fr1_start(full_translation)
        result.detected_start_pattern = detection.detected_start_pattern
        result.detected_domain_type = detection.detected_domain_type
        result.detected_start_position = detection.detected_start_position
        result.candidate_count = detection.candidate_count
        result.detection_status = detection.detection_status
        result.validation_status = detection.validation_status
        result.confidence = detection.confidence
        result.validation_features = detection.validation_features
        result.error_details.extend(detection.error_details)

    # Warnings for unselected frames are not useful to downstream users; retain
    # only sequence-wide warnings and any tail warning for the selected frame.
    result.warnings[:] = [
        warning for warning in result.warnings
        if warning.startswith("Sequence contains ambiguous")
        or warning.startswith(f"Frame {selected.frame} ")
        or warning.startswith("Stop codon")
        or warning.startswith("Premature stop codon")
    ]
    result.status = "success"
    return result


def translate_fasta(
    source: str | Path | TextIO,
    start_motif: str | None = None,
    end_motif: str | None = None,
    *,
    max_start_mismatches: int = DEFAULT_MAX_START_MISMATCHES,
) -> list[TranslationResult]:
    """Translate FASTA records and select a unique motif-bearing frame.

    ``source`` may be FASTA text, a filesystem path, or a text stream. A
    file-level parsing or I/O failure raises :class:`FastaInputError`; invalid
    individual sequences instead return failed record results and do not stop
    processing subsequent records. Pass ``start_motif=None`` (the default) to
    search the configured FR1 patterns automatically; the tag-start motif is
    still required. Supplying a start motif retains the explicit legacy mode.
    """
    if not isinstance(max_start_mismatches, int) or isinstance(max_start_mismatches, bool) or max_start_mismatches < 0:
        raise ValueError("max_start_mismatches must be a non-negative integer.")
    start = None if start_motif is None else _validate_motif(start_motif, "Start")
    end = _validate_motif(end_motif, "Tag start")
    records = _read_fasta(source)
    return [
        _process_record(record, index, start, end, max_start_mismatches)
        for index, record in enumerate(records, 1)
    ]


__all__ = ["DEFAULT_MAX_START_MISMATCHES", "FastaInputError", "TranslationResult", "translate_fasta"]
