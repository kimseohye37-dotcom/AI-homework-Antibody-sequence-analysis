import unittest

from src.antibody_extraction import extract_antibody_region
from src.sequence_translation import TranslationResult


START = "KQW"
TAG = "HSHHSH"
FULL_PROTEIN = "MSTNAGSSQKQWVLPEPTIDEGGGSVHSEQHSHHSHDYKDDDDK*"
EXPECTED = "KQWVLPEPTIDEGGGSVHSEQ"


class AntibodyExtractionTests(unittest.TestCase):
    def test_includes_antibody_start_and_excludes_tag_and_tail(self):
        result = extract_antibody_region(FULL_PROTEIN, START, TAG)
        self.assertEqual(result.status, "success")
        self.assertEqual(result.antibody_sequence, EXPECTED)
        self.assertEqual(result.start_position, FULL_PROTEIN.index(START) + 1)
        self.assertEqual(result.tag_start_position, FULL_PROTEIN.index(TAG) + 1)

    def test_user_boundary_mode_excludes_start_marker_and_includes_end_marker(self):
        result = extract_antibody_region(
            "PREFIXMKWANTIBODYRYFTAG",
            "MKW",
            "RYF",
            include_start_motif=False,
            include_tag_motif=True,
        )
        self.assertEqual(result.status, "success")
        self.assertEqual(result.antibody_sequence, "ANTIBODYRYF")

    def test_selected_frame_can_find_user_boundaries_after_an_upstream_stop(self):
        translated = TranslationResult(
            record_id="upstream-stop",
            record_index=1,
            translated_sequence="PREFIX*",
            selected_frame_sequence="PREFIX*PAMAMGANTIBODYTVSS*",
            status="success",
        )
        result = extract_antibody_region(
            translated,
            "PAMAMG",
            "TVSS",
            include_start_motif=False,
            include_tag_motif=True,
        )
        self.assertEqual(result.status, "success")
        self.assertEqual(result.antibody_sequence, "ANTIBODYTVSS")

    def test_matching_is_case_insensitive(self):
        result = extract_antibody_region(FULL_PROTEIN.lower(), START.lower(), TAG.lower())
        self.assertEqual(result.status, "success")
        self.assertEqual(result.antibody_sequence, EXPECTED.lower())

    def test_missing_start_motif_fails(self):
        result = extract_antibody_region(FULL_PROTEIN.replace(START, "AAA"), START, TAG)
        self.assertEqual(result.status, "failed")
        self.assertIn("was not found", result.error_details[0])

    def test_missing_tag_motif_fails(self):
        result = extract_antibody_region(FULL_PROTEIN.replace(TAG, "AAAAAA"), START, TAG)
        self.assertEqual(result.status, "failed")
        self.assertIn("was not found", result.error_details[0])

    def test_repeated_motifs_are_ambiguous(self):
        protein = "KQWONEKQWTWOHSHHSH"
        result = extract_antibody_region(protein, START, TAG)
        self.assertEqual(result.status, "ambiguous")
        self.assertIn("Repeated motif occurrences", result.error_details[0])

    def test_out_of_order_motifs_fail(self):
        result = extract_antibody_region("HSHHSHSOMEPROTEINKQW", START, TAG)
        self.assertEqual(result.status, "failed")
        self.assertIn("must occur before", result.error_details[0])

    def test_internal_stop_inside_antibody_region_fails(self):
        result = extract_antibody_region("PREFIXKQWVL*LINKERVHSEQHSHHSHTAG", START, TAG)
        self.assertEqual(result.status, "failed")
        self.assertIn("internal stop codon", result.error_details[0])
        self.assertIsNone(result.antibody_sequence)

    def test_ambiguous_residue_that_could_match_motif_is_ambiguous(self):
        result = extract_antibody_region("PREFIXKQXVLHSHHSH", START, TAG)
        self.assertEqual(result.status, "ambiguous")
        self.assertIn("Ambiguous translated residue", result.error_details[0])

    def test_translation_result_metadata_is_preserved(self):
        translated = TranslationResult(
            record_id="source-7",
            record_index=7,
            translated_sequence=FULL_PROTEIN,
            reading_frame="-2",
            strand="-",
            status="success",
        )
        result = extract_antibody_region(translated, START, TAG)
        self.assertEqual(result.record_id, "source-7")
        self.assertEqual(result.record_index, 7)
        self.assertEqual(result.status, "success")
        self.assertEqual(result.antibody_sequence, EXPECTED)

    def test_unsuccessful_translation_cannot_be_extracted(self):
        translated = TranslationResult(
            record_id="bad-record",
            record_index=2,
            status="failed",
            error_details=["invalid DNA"],
        )
        result = extract_antibody_region(translated, START, TAG)
        self.assertEqual(result.status, "failed")
        self.assertEqual(result.record_id, "bad-record")
        self.assertIn("translation did not succeed", result.error_details[0])

    def test_fr1_start_is_detected_and_extracted_without_user_start_motif(self):
        protein = (
            "MNNKQVQL" + "A" * 23 + "W" + "A" * 47 + "C" + "A" * 25
            + "WGQG" + "A" * 8 + "HSHHSHDYKDDDDK"
        )
        result = extract_antibody_region(protein, tag_start_motif=TAG)
        self.assertEqual(result.status, "success")
        self.assertEqual(result.detected_start_pattern, "QVQL")
        self.assertEqual(result.detected_domain_type, "VH")
        self.assertEqual(result.detected_start_position, 5)
        self.assertEqual(result.candidate_count, 1)
        self.assertEqual(result.detection_status, "found")
        self.assertEqual(result.validation_status, "validated_candidate")
        self.assertTrue(result.antibody_sequence.startswith("QVQL"))
        self.assertNotIn(TAG, result.antibody_sequence)

    def test_unvalidated_fr1_candidate_requires_user_confirmation(self):
        result = extract_antibody_region(
            "PREFIXQVQLAAAAAAHSHHSHFLAG", tag_start_motif=TAG
        )
        self.assertEqual(result.status, "needs_user_confirmation")
        self.assertEqual(result.detection_status, "found")
        self.assertEqual(result.validation_status, "needs_user_confirmation")
        self.assertIsNone(result.antibody_sequence)

    def test_multiple_fr1_positions_are_ambiguous(self):
        first = "QVQL" + "A" * 23 + "W" + "A" * 47 + "C" + "A" * 25 + "WGQG" + "A" * 8
        second = "EVQL" + "A" * 23 + "W" + "A" * 47 + "C" + "A" * 25 + "WGQG" + "A" * 8
        result = extract_antibody_region(
            "LEADER" + first + "GGG" + second + TAG,
            tag_start_motif=TAG,
        )
        self.assertEqual(result.status, "ambiguous")
        self.assertEqual(result.detection_status, "ambiguous")
        self.assertEqual(result.candidate_count, 2)
        self.assertIsNone(result.antibody_sequence)


if __name__ == "__main__":
    unittest.main()
