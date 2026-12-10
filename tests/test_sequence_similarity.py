"""Synthetic tests for pairwise identity and clustering outputs."""

import csv
import tempfile
import unittest
from pathlib import Path

from src.sequence_similarity import analyze_sequence_similarity


def fasta(*records: tuple[str, str]) -> str:
    return "".join(f">{clone_id}\n{sequence}\n" for clone_id, sequence in records)


class SequenceSimilarityTests(unittest.TestCase):
    def analyze(self, text: str, threshold: float = 0.9):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        result = analyze_sequence_similarity(text, directory.name, threshold=threshold)
        return result, Path(directory.name)

    def test_identical_sequences_have_100_percent_identity(self):
        result, _ = self.analyze(fasta(("clone-a", "ACDEFG"), ("clone-b", "ACDEFG")))
        self.assertEqual(result.similarity_matrix[0, 1], 1.0)

    def test_high_similarity_has_expected_identity(self):
        result, _ = self.analyze(fasta(("a", "AAAAAA"), ("b", "AAAARA")))
        self.assertAlmostEqual(result.similarity_matrix[0, 1], 5 / 6)

    def test_low_similarity_has_zero_identity(self):
        result, _ = self.analyze(fasta(("a", "AAAAA"), ("b", "RRRRR")))
        self.assertEqual(result.similarity_matrix[0, 1], 0.0)

    def test_length_difference_counts_terminal_gap_column(self):
        result, _ = self.analyze(fasta(("a", "AAAA"), ("b", "AAAAA")))
        self.assertAlmostEqual(result.similarity_matrix[0, 1], 4 / 5)

    def test_insertion_and_deletion_are_aligned_and_count_as_gap(self):
        result, _ = self.analyze(fasta(("a", "ACDEFG"), ("b", "ACDKEFG")))
        self.assertAlmostEqual(result.similarity_matrix[0, 1], 6 / 7)

    def test_threshold_can_create_singleton_clusters_and_singletons_are_medoids(self):
        result, _ = self.analyze(fasta(("a", "AAAAA"), ("b", "RRRRR")), threshold=0.9)
        self.assertEqual(len(result.representatives), 2)
        self.assertTrue(all(row["selection_status"] == "singleton" for row in result.representatives))
        self.assertTrue(all(row["cluster_size"] == 1 for row in result.representatives))

    def test_duplicate_ids_remain_distinguishable(self):
        result, _ = self.analyze(fasta(("same", "ACDE"), ("same", "ACDF")))
        self.assertEqual(result.matrix_ids, ["same|record_1", "same|record_2"])
        self.assertEqual([row["clone_id"] for row in result.cluster_assignments], ["same", "same"])

    def test_outputs_include_matrix_assignments_representatives_and_plots(self):
        result, _ = self.analyze(fasta(("a", "AAAA"), ("b", "AAAA")))
        self.assertEqual(set(result.output_paths), {
            "similarity_matrix", "cluster_assignments", "representatives", "heatmap", "dendrogram"
        })
        self.assertTrue(all(path.is_file() and path.stat().st_size > 0 for path in result.output_paths.values()))
        with result.output_paths["similarity_matrix"].open(encoding="utf-8-sig", newline="") as handle:
            rows = list(csv.reader(handle))
        self.assertEqual(rows[0], ["clone_id", "a", "b"])
        self.assertEqual(rows[1][1:], ["100.00000000", "100.00000000"])

    def test_invalid_record_is_reported_not_silently_dropped(self):
        result, _ = self.analyze(fasta(("good", "ACDE"), ("bad", "ACD*")))
        self.assertEqual(result.matrix_ids, ["good"])
        failed = next(row for row in result.cluster_assignments if row["clone_id"] == "bad")
        self.assertEqual(failed["status"], "failed")
        self.assertIn("Invalid protein", failed["error"])

    def test_all_invalid_records_still_produce_failure_report(self):
        result, _ = self.analyze(fasta(("bad", "ACD*")))
        self.assertEqual(result.similarity_matrix.shape, (0, 0))
        self.assertEqual(result.representatives, [])
        self.assertEqual(result.cluster_assignments[0]["status"], "failed")
        self.assertTrue(all(path.is_file() for path in result.output_paths.values()))

    def test_tied_medoids_are_all_reported(self):
        result, _ = self.analyze(fasta(("a", "ACDE"), ("b", "ACDE")))
        self.assertEqual(result.representatives[0]["representative_clone_ids"], "a;b")
        self.assertEqual(result.representatives[0]["selection_status"], "tie")


if __name__ == "__main__":
    unittest.main()
