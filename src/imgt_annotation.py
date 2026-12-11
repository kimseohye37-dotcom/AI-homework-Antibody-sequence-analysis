"""Local ANARCII-backed IMGT numbering and region extraction."""

from __future__ import annotations

import json
from dataclasses import dataclass
from typing import Iterable


REGION_RANGES = {
    "FR1": (1, 26),
    "CDR1": (27, 38),
    "FR2": (39, 55),
    "CDR2": (56, 65),
    "FR3": (66, 104),
    "CDR3": (105, 117),
    "FR4": (118, 128),
}


@dataclass
class ImgtAnnotationResult:
    record_index: int
    status: str
    scheme: str = "IMGT"
    chain_type: str = ""
    score: float | None = None
    regions: dict[str, str] | None = None
    numbering: list[tuple[tuple[int, str], str]] | None = None
    ambiguity: str = "none"
    error: str = ""

    def status_row(self, record_id: str) -> dict[str, object]:
        regions = self.regions or {}
        return {
            "ID": record_id,
            "Annotation_status": self.status,
            "Numbering_scheme": self.scheme,
            "Chain_type": self.chain_type,
            "Score": self.score if self.score is not None else "",
            **{name: regions.get(name, "") for name in REGION_RANGES},
            "Numbering_result": json.dumps(self.numbering or [], ensure_ascii=True),
            "Ambiguity": self.ambiguity,
            "IMGT_annotation_failure_reason": self.error,
        }


def _region_sequences(numbering: Iterable[tuple[tuple[int, str], str]]) -> dict[str, str]:
    collected = {name: [] for name in REGION_RANGES}
    seen_positions: set[tuple[int, str]] = set()
    for (position, insertion), residue in numbering:
        key = (int(position), str(insertion).strip())
        if key in seen_positions:
            raise ValueError(f"Duplicate IMGT position {key[0]}{key[1]} makes numbering ambiguous.")
        seen_positions.add(key)
        if residue in {"-", ".", ""}:
            continue
        for name, (start, end) in REGION_RANGES.items():
            if start <= key[0] <= end:
                collected[name].append(residue)
                break
    return {name: "".join(residues) for name, residues in collected.items()}


def annotate_vhh_sequences(
    sequences: list[tuple[int, str, str]],
) -> dict[int, ImgtAnnotationResult]:
    """Number VHH proteins with ANARCII's local antibody accuracy model.

    ``sequences`` contains ``(record_index, unique_record_id, amino_acids)``.
    CDR boundaries are derived only from ANARCII's IMGT position labels;
    insertion labels (for example 112.1) are included with their numbered
    position and alignment gaps are omitted from the extracted regions.
    """
    results = {
        index: ImgtAnnotationResult(record_index=index, status="failed")
        for index, _, _ in sequences
    }
    if not sequences:
        return results

    try:
        from anarcii import Anarcii
    except ImportError:
        for result in results.values():
            result.status = "tool_unavailable"
            result.error = "ANARCII is not installed in this Python environment."
        return results

    try:
        model = Anarcii(seq_type="antibody", mode="accuracy", cpu=True, verbose=False)
        model_results = model.number([(record_id, sequence) for _, record_id, sequence in sequences])
    except Exception as exc:
        for result in results.values():
            result.status = "tool_error"
            result.error = f"ANARCII inference failed: {type(exc).__name__}: {exc}"
        return results

    outputs = list(model_results.items()) if isinstance(model_results, dict) else []
    for index, record_id, _sequence in sequences:
        matching = [
            value for key, value in outputs
            if (isinstance(key, tuple) and record_id in key)
            or key == record_id
        ]
        if not matching and len(sequences) == len(outputs):
            # ANARCII versions may return generated seqN keys for list inputs.
            matching = [outputs[position][1] for position, item in enumerate(sequences) if item[0] == index]
        if len(matching) != 1:
            results[index].status = "ambiguous"
            results[index].ambiguity = f"Expected one ANARCII result for {record_id}; found {len(matching)}."
            results[index].error = results[index].ambiguity
            continue

        value = matching[0]
        if not isinstance(value, dict) or not value.get("numbering"):
            error = value.get("error", "No IMGT numbering was returned.") if isinstance(value, dict) else "Malformed ANARCII result."
            results[index].error = str(error)
            results[index].status = "failed"
            continue
        chain_type = str(value.get("chain_type", ""))
        results[index].chain_type = chain_type
        results[index].score = float(value["score"]) if value.get("score") is not None else None
        if chain_type != "H":
            results[index].status = "failed"
            results[index].error = f"Expected a VHH/heavy-chain domain; ANARCII classified this as {chain_type or 'unknown'}."
            continue

        numbering = [((int(position), str(insertion)), str(residue)) for (position, insertion), residue in value["numbering"]]
        try:
            regions = _region_sequences(numbering)
        except ValueError as exc:
            results[index].status = "ambiguous"
            results[index].ambiguity = str(exc)
            results[index].error = str(exc)
            results[index].numbering = numbering
            continue
        results[index].status = "success"
        results[index].regions = regions
        results[index].numbering = numbering
    return results


__all__ = ["ImgtAnnotationResult", "REGION_RANGES", "annotate_vhh_sequences"]
