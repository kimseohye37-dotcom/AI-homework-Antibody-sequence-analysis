import unittest
from unittest.mock import patch

from src.fr1_detection import (
    FR1_START_PATTERNS,
    detect_fr1_start,
    find_fr1_candidates,
)


def antibody_domain(pattern="QVQL", j_feature="WGQG", leader="MNNK"):
    # Artificial feature layout only: FR1 pattern, a variable CDR1 span, FR2 W,
    # FR3 C, and a generic J-region-related tetrad.
    return leader + pattern + ("A" * 23) + "W" + ("A" * 47) + "C" + ("A" * 25) + j_feature + ("A" * 8)


class FR1DetectionTests(unittest.TestCase):
    def test_initial_pattern_registry_matches_requested_candidates(self):
        self.assertEqual(
            FR1_START_PATTERNS,
            {
                "VH": ["QVQL", "EVQL", "QVTL", "EVKL"],
                "VL_kappa": ["DIQM", "DIVM", "DIQL", "EIVL", "EIVM"],
                "VL_lambda_other": [
                    "QSVL", "SYVL", "QPVL", "DVQM", "DTVM", "DVLM", "ELDM", "ELVM"
                ],
            },
        )

    def test_every_initial_pattern_is_searchable(self):
        for domain_type, patterns in FR1_START_PATTERNS.items():
            for pattern in patterns:
                with self.subTest(domain_type=domain_type, pattern=pattern):
                    candidates = find_fr1_candidates("LEADER" + pattern + "TAIL")
                    self.assertEqual(len(candidates), 1)
                    self.assertEqual(candidates[0].position, len("LEADER") + 1)
                    self.assertIn(pattern, candidates[0].patterns)
                    self.assertIn(domain_type, candidates[0].domain_types)

    def test_searches_after_leader_and_validates_domain_features(self):
        protein = antibody_domain()
        result = detect_fr1_start(protein)
        self.assertEqual(result.detection_status, "found")
        self.assertEqual(result.detected_start_position, len("MNNK") + 1)
        self.assertEqual(result.detected_start_pattern, "QVQL")
        self.assertEqual(result.detected_domain_type, "VH")
        self.assertEqual(result.validation_status, "validated_candidate")
        self.assertEqual(result.confidence, "high")
        self.assertTrue(all(result.validation_features.values()))
        self.assertTrue(96 <= result.estimated_domain_length <= 140)

    def test_lambda_candidate_uses_variable_length_windows(self):
        result = detect_fr1_start(antibody_domain("QSVL", "FGVG"))
        self.assertEqual(result.detected_domain_type, "VL_lambda_other")
        self.assertEqual(result.validation_status, "validated_candidate")

    def test_alternate_kappa_candidate_uses_variable_length_windows(self):
        result = detect_fr1_start(antibody_domain("EIVL", "FGVG"))
        self.assertEqual(result.detected_domain_type, "VL_kappa")
        self.assertEqual(result.validation_status, "validated_candidate")

    def test_kappa_candidate_uses_variable_length_windows(self):
        result = detect_fr1_start(antibody_domain("DIQM", "FGVG"))
        self.assertEqual(result.detected_domain_type, "VL_kappa")
        self.assertEqual(result.validation_status, "validated_candidate")

    def test_no_candidate_is_not_found(self):
        result = detect_fr1_start("MSTNAGSSQAAAAAGGGSGGGSHSHHSH")
        self.assertEqual(result.detection_status, "not_found")
        self.assertEqual(result.candidate_count, 0)

    def test_multiple_positions_are_ambiguous(self):
        protein = antibody_domain() + "GSGS" + antibody_domain("EVQL", leader="")
        result = detect_fr1_start(protein)
        self.assertEqual(result.detection_status, "ambiguous")
        self.assertEqual(result.candidate_count, 2)
        self.assertEqual(result.validation_status, "needs_user_confirmation")

    def test_same_position_pattern_hits_are_grouped_as_one_candidate(self):
        with patch(
            "src.fr1_detection.FR1_START_PATTERNS",
            {"VH": ["QVQL"], "VL_kappa": ["QVQL"]},
        ):
            candidates = find_fr1_candidates(antibody_domain())
            result = detect_fr1_start(antibody_domain())
        self.assertEqual(len(candidates), 1)
        self.assertEqual(candidates[0].domain_types, ("VH", "VL_kappa"))
        self.assertEqual(result.candidate_count, 1)
        self.assertEqual(result.detected_domain_type, "multiple")
        self.assertEqual(result.validation_status, "needs_user_confirmation")

    def test_single_pattern_without_conserved_features_requires_confirmation(self):
        result = detect_fr1_start("LEADERQVQLAAAAAAHSHHSH")
        self.assertEqual(result.detection_status, "found")
        self.assertEqual(result.validation_status, "needs_user_confirmation")
        self.assertNotEqual(result.confidence, "high")


if __name__ == "__main__":
    unittest.main()
