"""Pairwise antibody protein similarity, clustering, and summary outputs.

Identity is the percentage of identical residues across global-alignment
columns. Every column is in the denominator, including columns containing a
gap. Ambiguous residues are retained and only identical symbols count as a
match. Stop symbols and non-protein characters invalidate that input record.
"""

from __future__ import annotations

import csv
import math
from collections import Counter
from dataclasses import dataclass
from io import StringIO
from pathlib import Path
from typing import TextIO

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from Bio import Align, SeqIO
from Bio.Align import substitution_matrices
from scipy.cluster.hierarchy import dendrogram, fcluster, linkage
from scipy.spatial.distance import squareform


_PROTEIN_ALPHABET = frozenset("ACDEFGHIKLMNPQRSTVWYBXZ")


@dataclass
class CloneSequence:
    """One FASTA record and its analysis state."""

    clone_id: str
    record_index: int
    display_id: str
    sequence: str
    status: str = "pending"
    error: str = ""


@dataclass
class SimilarityAnalysisResult:
    """Paths and calculated data returned by the analysis pipeline."""

    clones: list[CloneSequence]
    similarity_matrix: np.ndarray
    matrix_ids: list[str]
    cluster_assignments: list[dict[str, object]]
    representatives: list[dict[str, object]]
    output_paths: dict[str, Path]


def _read_records(source: str | Path | TextIO) -> list[CloneSequence]:
    if hasattr(source, "read"):
        text = source.read()
    elif isinstance(source, Path):
        text = source.read_text(encoding="utf-8")
    elif isinstance(source, str) and (source.lstrip().startswith(">") or "\n" in source or "\r" in source):
        text = source
    else:
        text = Path(source).read_text(encoding="utf-8")

    try:
        records = list(SeqIO.parse(StringIO(text), "fasta"))
    except Exception as exc:
        raise ValueError(f"Could not parse FASTA input: {exc}") from exc
    if not records:
        raise ValueError("No FASTA records were found.")

    counts = Counter(record.id for record in records)
    used: set[str] = set()
    clones: list[CloneSequence] = []
    for index, record in enumerate(records, 1):
        clone_id = record.id
        display_id = f"{clone_id}|record_{index}" if counts[clone_id] > 1 else clone_id
        unique_id = display_id
        suffix = 2
        while unique_id in used:
            unique_id = f"{display_id}|copy_{suffix}"
            suffix += 1
        used.add(unique_id)
        sequence = "".join(str(record.seq).split()).upper()
        invalid = sorted(set(sequence) - _PROTEIN_ALPHABET)
        if not sequence:
            status, error = "failed", "Protein sequence is empty."
        elif invalid:
            status, error = "failed", f"Invalid protein character(s): {''.join(invalid)}."
        else:
            status, error = "ready", ""
        clones.append(CloneSequence(clone_id, index, unique_id, sequence, status, error))
    return clones


def _pairwise_identity(aligner: Align.PairwiseAligner, first: str, second: str) -> float:
    """Return identity in [0, 1], counting all gap columns in the denominator."""
    if not first or not second:
        raise ValueError("Cannot align an empty protein sequence.")
    alignment = aligner.align(first, second)[0]
    coordinates = alignment.coordinates
    matches = 0
    columns = 0
    for column in range(coordinates.shape[1] - 1):
        a0, a1 = int(coordinates[0, column]), int(coordinates[0, column + 1])
        b0, b1 = int(coordinates[1, column]), int(coordinates[1, column + 1])
        da, db = a1 - a0, b1 - b0
        if da and db:
            span = min(da, db)
            matches += sum(first[a0 + i] == second[b0 + i] for i in range(span))
            columns += max(da, db)
        else:
            columns += da + db
    if columns == 0:
        raise ValueError("Alignment contained no residue columns.")
    return matches / columns


def _write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, object]]) -> None:
    with path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def _save_heatmap(path: Path, matrix: np.ndarray, labels: list[str]) -> None:
    if not labels:
        fig, ax = plt.subplots(figsize=(6, 4))
        ax.text(0.5, 0.5, "No valid clones", ha="center", va="center")
        ax.set_axis_off()
        fig.tight_layout()
        fig.savefig(path, dpi=160)
        plt.close(fig)
        return
    size = max(6, min(18, 0.45 * len(labels) + 4))
    fig, ax = plt.subplots(figsize=(size, size))
    image = ax.imshow(matrix * 100, vmin=0, vmax=100, cmap="viridis")
    ax.set_xticks(range(len(labels)), labels=labels, rotation=90)
    ax.set_yticks(range(len(labels)), labels=labels)
    ax.set_title("Pairwise sequence identity (%)")
    fig.colorbar(image, ax=ax, label="Identity (%)")
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def _save_dendrogram(path: Path, linkage_matrix: np.ndarray | None, labels: list[str]) -> None:
    fig, ax = plt.subplots(figsize=(max(7, min(18, 0.5 * len(labels) + 4)), 5))
    if linkage_matrix is None:
        ax.text(0.5, 0.5, labels[0] if labels else "No valid clones", ha="center", va="center")
        ax.set_axis_off()
    else:
        dendrogram(linkage_matrix, labels=labels, leaf_rotation=90, ax=ax)
        ax.set_ylabel("Distance (1 − identity)")
        ax.set_title("Complete-linkage hierarchical clustering")
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def analyze_sequence_similarity(
    source: str | Path | TextIO,
    output_dir: str | Path,
    threshold: float = 0.9,
) -> SimilarityAnalysisResult:
    """Analyze a protein FASTA, write matrices, clusters, representatives, and plots.

    ``threshold`` is the minimum complete-linkage identity similarity in
    [0, 1]. Invalid records remain in ``cluster_assignments.csv`` with a
    failure status and are excluded from pairwise calculations and clustering.
    """
    if not isinstance(threshold, (int, float)) or not math.isfinite(threshold) or not 0 <= threshold <= 1:
        raise ValueError("threshold must be a finite identity fraction between 0 and 1.")

    clones = _read_records(source)
    valid = [clone for clone in clones if clone.status == "ready"]
    count = len(valid)
    matrix = np.eye(count, dtype=float)
    if count:
        aligner = Align.PairwiseAligner()
        aligner.mode = "global"
        aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
        aligner.open_gap_score = -10.0
        aligner.extend_gap_score = -0.5
        for i in range(count):
            for j in range(i + 1, count):
                identity = _pairwise_identity(aligner, valid[i].sequence, valid[j].sequence)
                matrix[i, j] = matrix[j, i] = identity

    if count > 1:
        distances = 1.0 - matrix
        np.fill_diagonal(distances, 0.0)
        condensed = squareform(distances, checks=True)
        tree = linkage(condensed, method="complete")
        raw_clusters = fcluster(tree, t=1.0 - float(threshold), criterion="distance")
    elif count == 1:
        tree = None
        raw_clusters = np.array([1], dtype=int)
    else:
        tree = None
        raw_clusters = np.array([], dtype=int)

    # Renumber groups by first occurrence for stable, input-order-friendly CSVs.
    cluster_number: dict[int, int] = {}
    assignments: list[dict[str, object]] = []
    representatives: list[dict[str, object]] = []
    for clone, raw_cluster in zip(valid, raw_clusters):
        raw_value = int(raw_cluster)
        cluster_number.setdefault(raw_value, len(cluster_number) + 1)
        clone.status = "success"

    for cluster_id in sorted(set(cluster_number.values())):
        indices = [i for i, raw in enumerate(raw_clusters) if cluster_number[int(raw)] == cluster_id]
        members = [valid[i] for i in indices]
        group_scores: list[tuple[CloneSequence, float]] = []
        for local_i, clone in zip(indices, members):
            mean_identity = 1.0 if len(indices) == 1 else float(np.mean([
                matrix[local_i, other_i] for other_i in indices if other_i != local_i
            ]))
            group_scores.append((clone, mean_identity))
        best = max(score for _, score in group_scores)
        medoids = [clone for clone, score in group_scores if math.isclose(score, best, rel_tol=0.0, abs_tol=1e-12)]
        representative_ids = ";".join(clone.display_id for clone in medoids)
        for clone, score in group_scores:
            assignments.append({
                "clone_id": clone.clone_id,
                "record_index": clone.record_index,
                "display_id": clone.display_id,
                "status": "success",
                "cluster_id": cluster_id,
                "cluster_size": len(indices),
                "mean_identity_within_cluster": 100.0 * score,
                "is_medoid_candidate": clone in medoids,
                "cluster_representative_candidates": representative_ids,
                "error": "",
            })
        representatives.append({
            "cluster_id": cluster_id,
            "cluster_size": len(indices),
            "representative_clone_ids": representative_ids,
            "representative_record_indices": ";".join(str(clone.record_index) for clone in medoids),
            "mean_identity_within_cluster": 100.0 * best,
            "selection_status": "tie" if len(medoids) > 1 else ("singleton" if len(indices) == 1 else "selected"),
            "member_clone_ids": ";".join(clone.display_id for clone in members),
        })

    valid_by_index = {clone.record_index: clone for clone in valid}
    for clone in clones:
        if clone.record_index not in valid_by_index:
            assignments.append({
                "clone_id": clone.clone_id,
                "record_index": clone.record_index,
                "display_id": clone.display_id,
                "status": "failed",
                "cluster_id": "",
                "cluster_size": "",
                "mean_identity_within_cluster": "",
                "is_medoid_candidate": False,
                "cluster_representative_candidates": "",
                "error": clone.error,
            })
    assignments.sort(key=lambda row: int(row["record_index"]))

    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    matrix_path = out / "pairwise_similarity_matrix.csv"
    cluster_path = out / "cluster_assignments.csv"
    representative_path = out / "representative_clones.csv"
    heatmap_path = out / "similarity_heatmap.png"
    dendrogram_path = out / "clustering_dendrogram.png"

    with matrix_path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.writer(handle)
        writer.writerow(["clone_id", *[clone.display_id for clone in valid]])
        for clone, row in zip(valid, matrix):
            writer.writerow([clone.display_id, *[f"{100.0 * value:.8f}" for value in row]])
    _write_csv(cluster_path, [
        "clone_id", "record_index", "display_id", "status", "cluster_id", "cluster_size",
        "mean_identity_within_cluster", "is_medoid_candidate", "cluster_representative_candidates", "error",
    ], assignments)
    _write_csv(representative_path, [
        "cluster_id", "cluster_size", "representative_clone_ids", "representative_record_indices",
        "mean_identity_within_cluster", "selection_status", "member_clone_ids",
    ], representatives)
    _save_heatmap(heatmap_path, matrix, [clone.display_id for clone in valid])
    _save_dendrogram(dendrogram_path, tree, [clone.display_id for clone in valid])

    return SimilarityAnalysisResult(
        clones=clones,
        similarity_matrix=matrix,
        matrix_ids=[clone.display_id for clone in valid],
        cluster_assignments=assignments,
        representatives=representatives,
        output_paths={
            "similarity_matrix": matrix_path,
            "cluster_assignments": cluster_path,
            "representatives": representative_path,
            "heatmap": heatmap_path,
            "dendrogram": dendrogram_path,
        },
    )


__all__ = ["CloneSequence", "SimilarityAnalysisResult", "analyze_sequence_similarity"]
