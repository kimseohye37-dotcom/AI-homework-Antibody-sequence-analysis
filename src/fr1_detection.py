"""Heuristic discovery and validation of antibody FR1 start candidates.

The configured patterns are initial search hints, not a complete antibody
catalog. A pattern hit is validated using downstream domain features and a
broad, domain-type-specific length range before it can be auto-accepted.
"""

from __future__ import annotations

from dataclasses import dataclass, field


FR1_START_PATTERNS: dict[str, list[str]] = {
    "VH": ["QVQL", "EVQL", "QVTL", "EVKL"],
    "VL_kappa": ["DIQM", "DIVM", "DIQL", "EIVL", "EIVM"],
    "VL_lambda_other": [
        "QSVL", "SYVL", "QPVL", "DVQM", "DTVM", "DVLM", "ELDM", "ELVM"
    ],
}

# Broad windows reflect variable CDR lengths and differences in IMGT domain
# layouts. They are validation ranges, not fixed residue-number alignments.
_DOMAIN_WINDOWS = {
    "VH": {"w": (20, 55), "c": (52, 105), "j": (88, 140), "length": (96, 140)},
    "VL_kappa": {"w": (18, 53), "c": (48, 102), "j": (82, 136), "length": (90, 136)},
    "VL_lambda_other": {"w": (18, 54), "c": (48, 104), "j": (82, 138), "length": (90, 138)},
}
_J_REGION_PATTERNS = ("WGQG", "FG.G")


@dataclass(frozen=True)
class FR1Candidate:
    """A unique FR1 motif start, with any same-position motif hits grouped."""

    position: int  # one-based position in the full translated protein
    patterns: tuple[str, ...]
    domain_types: tuple[str, ...]


@dataclass
class FR1DetectionResult:
    """Automatic FR1 scan result and the evidence for a unique candidate."""

    detection_status: str
    candidate_count: int
    detected_start_pattern: str | None = None
    detected_domain_type: str | None = None
    detected_start_position: int | None = None
    validation_status: str = "not_evaluated"
    confidence: str = "none"
    validation_features: dict[str, bool] = field(default_factory=dict)
    estimated_domain_length: int | None = None
    candidates: list[FR1Candidate] = field(default_factory=list)
    error_details: list[str] = field(default_factory=list)


def find_fr1_candidates(protein: str) -> list[FR1Candidate]:
    """Find all distinct FR1 start positions across the complete protein.

    Multiple patterns matching at one location are grouped into one candidate
    so overlapping pattern definitions do not inflate the candidate count.
    """
    sequence = protein.upper()
    grouped: dict[int, dict[str, set[str]]] = {}
    for domain_type, patterns in FR1_START_PATTERNS.items():
        for pattern in patterns:
            motif = pattern.upper()
            offset = 0
            while True:
                found = sequence.find(motif, offset)
                if found < 0:
                    break
                at_position = grouped.setdefault(found, {"patterns": set(), "types": set()})
                at_position["patterns"].add(motif)
                at_position["types"].add(domain_type)
                offset = found + 1  # include overlapping occurrences

    return [
        FR1Candidate(
            position=position + 1,
            patterns=tuple(sorted(values["patterns"])),
            domain_types=tuple(sorted(values["types"])),
        )
        for position, values in sorted(grouped.items())
    ]


def _find_first_in_range(sequence: str, pattern: str, start: int, end: int) -> int | None:
    start = max(0, start)
    end = min(len(sequence), end)
    index = sequence.find(pattern, start, end)
    return index if index >= 0 else None


def _find_j_region(sequence: str, start: int, end: int) -> tuple[int, str] | None:
    start = max(0, start)
    end = min(len(sequence), end)
    hits: list[tuple[int, str]] = []
    for position in range(start, max(start, end - 3)):
        tetrad = sequence[position : position + 4]
        if tetrad == "WGQG" or (tetrad[:2] == "FG" and tetrad[3] == "G"):
            hits.append((position, tetrad))
    return min(hits) if hits else None


def _validate_candidate(protein: str, candidate: FR1Candidate) -> tuple[dict[str, bool], int | None]:
    sequence = protein.upper()
    start = candidate.position - 1
    type_name = candidate.domain_types[0] if len(candidate.domain_types) == 1 else None
    if type_name not in _DOMAIN_WINDOWS:
        return {
            "cdr1_spacing": False,
            "fr2_conserved_w": False,
            "fr3_conserved_c": False,
            "fr4_j_region": False,
            "domain_length": False,
        }, None

    window = _DOMAIN_WINDOWS[type_name]
    # Conserved FR2 W follows FR1 and CDR1. The intervening sequence is
    # checked as a plausible variable loop span without prescribing its motif.
    w_pos = _find_first_in_range(
        sequence,
        "W",
        start + len(candidate.patterns[0]) + 4,
        start + window["w"][1] + 1,
    )
    w_offset = w_pos - start if w_pos is not None else None
    cdr1_spacing = w_offset is not None and 8 <= w_offset - len(candidate.patterns[0]) <= 30
    fr2_w = w_pos is not None and window["w"][0] <= w_offset <= window["w"][1]

    c_pos = None
    if w_pos is not None:
        c_pos = _find_first_in_range(
            sequence, "C", w_pos + 12, start + window["c"][1] + 1
        )
    c_offset = c_pos - start if c_pos is not None else None
    fr3_c = c_offset is not None and window["c"][0] <= c_offset <= window["c"][1]

    j_pos = None
    j_sequence = None
    if c_pos is not None:
        found_j = _find_j_region(
            sequence, c_pos + 1, start + window["j"][1] + 1
        )
        if found_j is not None:
            j_pos, j_sequence = found_j
    j_offset = j_pos - start if j_pos is not None else None
    fr4_j = j_offset is not None and window["j"][0] <= j_offset <= window["j"][1]

    domain_length = None
    length_ok = False
    if j_pos is not None and j_sequence is not None:
        domain_length = j_pos - start + len(j_sequence)
        length_ok = window["length"][0] <= domain_length <= window["length"][1]

    return {
        "cdr1_spacing": cdr1_spacing,
        "fr2_conserved_w": fr2_w,
        "fr3_conserved_c": fr3_c,
        "fr4_j_region": fr4_j,
        "domain_length": length_ok,
    }, domain_length


def detect_fr1_start(protein: str) -> FR1DetectionResult:
    """Scan the entire protein for FR1 candidates and validate a unique hit."""
    candidates = find_fr1_candidates(protein)
    if not candidates:
        return FR1DetectionResult(
            detection_status="not_found",
            candidate_count=0,
            validation_status="not_evaluated",
            confidence="none",
            error_details=["No configured FR1 start pattern was found."],
        )
    if len(candidates) > 1:
        return FR1DetectionResult(
            detection_status="ambiguous",
            candidate_count=len(candidates),
            validation_status="needs_user_confirmation",
            confidence="low",
            candidates=candidates,
            error_details=[
                "FR1-like patterns were found at multiple positions; user confirmation is required."
            ],
        )

    candidate = candidates[0]
    features, domain_length = _validate_candidate(protein, candidate)
    matching_features = sum(features.values())
    type_is_unique = len(candidate.domain_types) == 1
    fully_validated = matching_features == len(features) and type_is_unique
    if fully_validated:
        validation_status, confidence = "validated_candidate", "high"
    else:
        validation_status = "needs_user_confirmation"
        confidence = "medium" if matching_features >= 3 and type_is_unique else "low"

    patterns = "|".join(candidate.patterns)
    domain_type = "|".join(candidate.domain_types) if type_is_unique else "multiple"
    errors = [] if fully_validated else [
        "FR1 pattern found, but downstream variable-domain evidence is incomplete; user confirmation is required."
    ]
    return FR1DetectionResult(
        detection_status="found",
        candidate_count=1,
        detected_start_pattern=patterns,
        detected_domain_type=domain_type,
        detected_start_position=candidate.position,
        validation_status=validation_status,
        confidence=confidence,
        validation_features=features,
        estimated_domain_length=domain_length,
        candidates=candidates,
        error_details=errors,
    )


__all__ = [
    "FR1_START_PATTERNS",
    "FR1Candidate",
    "FR1DetectionResult",
    "detect_fr1_start",
    "find_fr1_candidates",
]
