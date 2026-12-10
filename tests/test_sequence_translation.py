import unittest

from Bio.Seq import Seq

from src.sequence_translation import FastaInputError, translate_fasta


START = "MKW"
END = "RYF"
CODING_DNA = "ATGAAATGGGCTGCTCGTTATTTT"


def fasta(sequence: str, record_id: str = "record-1") -> str:
    return f">{record_id} example description\n{sequence}\n"


class TranslationTests(unittest.TestCase):
    def test_selects_each_forward_reading_frame(self):
        for offset, prefix in enumerate(("", "A", "AA"), 1):
            with self.subTest(frame=offset):
                result = translate_fasta(fasta(prefix + CODING_DNA), START, END)[0]
                self.assertEqual(result.status, "success")
                self.assertEqual(result.reading_frame, f"+{offset}")
                self.assertEqual(result.strand, "+")
                self.assertTrue(result.translated_sequence.startswith("MKW"))

    def test_automatic_fr1_search_selects_frame_without_user_start_motif(self):
        protein = (
            "MNNKQVQL" + "A" * 23 + "W" + "A" * 47 + "C" + "A" * 25
            + "WGQG" + "A" * 8 + "HSHHSHDYKDDDDK*"
        )
        codons = {
            "A":"GCT", "C":"TGT", "D":"GAT", "E":"GAA", "F":"TTT",
            "G":"GGT", "H":"CAT", "I":"ATT", "K":"AAA", "L":"CTG",
            "M":"ATG", "N":"AAT", "P":"CCT", "Q":"CAA", "R":"CGT",
            "S":"TCT", "T":"ACT", "V":"GTT", "W":"TGG", "Y":"TAT",
            "*":"TAA",
        }
        dna = "".join(codons[amino_acid] for amino_acid in protein)
        result = translate_fasta(fasta(dna), end_motif="HSHHSH")[0]
        self.assertEqual(result.status, "success")
        self.assertEqual(result.reading_frame, "+1")
        self.assertEqual(result.detected_start_pattern, "QVQL")
        self.assertEqual(result.detected_domain_type, "VH")
        self.assertEqual(result.detected_start_position, 5)
        self.assertEqual(result.candidate_count, 1)
        self.assertEqual(result.detection_status, "found")
        self.assertEqual(result.validation_status, "validated_candidate")
        self.assertTrue(result.translated_sequence.endswith("*"))

    def test_automatic_fr1_search_uses_reverse_complement_fallback(self):
        protein = (
            "MNNKQVQL" + "A" * 23 + "W" + "A" * 47 + "C" + "A" * 25
            + "WGQG" + "A" * 8 + "HSHHSHDYKDDDDK*"
        )
        codons = {
            "A":"GCT", "C":"TGT", "D":"GAT", "E":"GAA", "F":"TTT",
            "G":"GGT", "H":"CAT", "I":"ATT", "K":"AAA", "L":"CTG",
            "M":"ATG", "N":"AAT", "P":"CCT", "Q":"CAA", "R":"CGT",
            "S":"TCT", "T":"ACT", "V":"GTT", "W":"TGG", "Y":"TAT",
            "*":"TAA",
        }
        coding_dna = "".join(codons[amino_acid] for amino_acid in protein)
        reverse_oriented_input = str(Seq(coding_dna).reverse_complement())
        result = translate_fasta(fasta(reverse_oriented_input), end_motif="HSHHSH")[0]
        self.assertEqual(result.status, "success")
        self.assertEqual(result.strand, "-")
        self.assertEqual(result.reading_frame, "-1")
        self.assertEqual(result.detected_start_pattern, "QVQL")
        self.assertEqual(result.validation_status, "validated_candidate")

    def test_automatic_fr1_search_does_not_choose_between_multiple_starts(self):
        first = "QVQL" + "A" * 23 + "W" + "A" * 47 + "C" + "A" * 25 + "WGQG" + "A" * 8
        second = "EVQL" + "A" * 23 + "W" + "A" * 47 + "C" + "A" * 25 + "WGQG" + "A" * 8
        protein = "MNNK" + first + "GGG" + second + "HSHHSHDYKDDDDK*"
        codons = {
            "A":"GCT", "C":"TGT", "D":"GAT", "E":"GAA", "F":"TTT",
            "G":"GGT", "H":"CAT", "I":"ATT", "K":"AAA", "L":"CTG",
            "M":"ATG", "N":"AAT", "P":"CCT", "Q":"CAA", "R":"CGT",
            "S":"TCT", "T":"ACT", "V":"GTT", "W":"TGG", "Y":"TAT",
            "*":"TAA",
        }
        dna = "".join(codons[amino_acid] for amino_acid in protein)
        result = translate_fasta(fasta(dna), end_motif="HSHHSH")[0]
        self.assertEqual(result.status, "ambiguous")
        self.assertEqual(result.detection_status, "ambiguous")
        self.assertEqual(result.candidate_count, 2)

    def test_reverse_complement_is_used_as_fallback(self):
        reverse = str(Seq(CODING_DNA).reverse_complement())
        result = translate_fasta(fasta(reverse), START, END)[0]
        self.assertEqual(result.status, "success")
        self.assertEqual(result.strand, "-")
        self.assertEqual(result.reading_frame, "-1")
        self.assertTrue(result.translated_sequence.startswith("MKW"))

    def test_preserves_record_ids_order_and_duplicate_records(self):
        text = fasta(CODING_DNA, "same") + fasta(CODING_DNA, "same")
        results = translate_fasta(text, START, END)
        self.assertEqual([item.record_id for item in results], ["same", "same"])
        self.assertEqual([item.record_index for item in results], [1, 2])

    def test_ambiguous_bases_are_translated_and_warned(self):
        sequence = "NNN" + CODING_DNA
        result = translate_fasta(fasta(sequence), START, END)[0]
        self.assertEqual(result.status, "success")
        self.assertTrue(result.translated_sequence.startswith("X"))
        self.assertTrue(any("ambiguous IUPAC" in warning for warning in result.warnings))

    def test_terminal_stop_is_preserved_after_tag_region(self):
        # The final TAA translates to *, outside the motif-delimited region.
        result = translate_fasta(fasta(CODING_DNA + "GCTTAAGCT"), START, END)[0]
        self.assertEqual(result.status, "success")
        self.assertTrue(result.translated_sequence.endswith("*"))

    def test_internal_stop_inside_candidate_is_preserved_and_warned(self):
        sequence = "ATGAAATGGGCTTAAGCTCGTTATTTT"
        result = translate_fasta(fasta(sequence), START, END)[0]
        self.assertEqual(result.status, "success")
        self.assertTrue(result.translated_sequence.endswith("*"))
        self.assertTrue(any("possible internal stop" in warning for warning in result.warnings))

    def test_incomplete_trailing_nucleotides_are_ignored_and_warned(self):
        result = translate_fasta(fasta(CODING_DNA + "A"), START, END)[0]
        self.assertEqual(result.status, "success")
        self.assertTrue(result.translated_sequence.startswith("MKW"))
        self.assertTrue(any("trailing nucleotide" in warning for warning in result.warnings))

    def test_invalid_record_fails_without_stopping_later_records(self):
        text = fasta("ATGAA!TGG", "invalid") + fasta(CODING_DNA, "valid")
        invalid, valid = translate_fasta(text, START, END)
        self.assertEqual(invalid.status, "failed")
        self.assertTrue(any("invalid character" in error for error in invalid.error_details))
        self.assertEqual(valid.status, "success")
        self.assertEqual(valid.record_id, "valid")

    def test_empty_record_fails_without_stopping_later_records(self):
        text = ">empty\n>valid\n" + CODING_DNA + "\n"
        empty, valid = translate_fasta(text, START, END)
        self.assertEqual(empty.status, "failed")
        self.assertTrue(any("empty" in error for error in empty.error_details))
        self.assertEqual(valid.status, "success")

    def test_multiple_valid_candidates_are_ambiguous(self):
        sequence = CODING_DNA + "GCTGCT" + CODING_DNA
        result = translate_fasta(fasta(sequence), START, END)[0]
        self.assertEqual(result.status, "ambiguous")
        self.assertIsNone(result.translated_sequence)
        self.assertTrue(result.error_details)

    def test_start_and_end_motifs_in_different_frames_are_ambiguous(self):
        # MKW is encoded in +1; the leading A places RYF in +2.
        sequence = "ATGAAATGG" + "A" + "CGTTATTTT"
        result = translate_fasta(fasta(sequence), START, END)[0]
        self.assertEqual(result.status, "ambiguous")
        self.assertIn("different forward reading-frame candidates", result.error_details[0])

    def test_similar_start_motif_is_selected_when_exact_candidate_is_absent(self):
        protein = "MNNPAMAMAQQTVSSHHHHHH*"
        codons = {
            "A": "GCT", "G": "GGT", "H": "CAT", "M": "ATG", "N": "AAT", "P": "CCT",
            "Q": "CAA", "S": "TCT", "T": "ACT", "V": "GTT", "*": "TAA",
        }
        dna = "".join(codons[residue] for residue in protein)
        result = translate_fasta(fasta(dna), "PAMAMG", "TVSS")[0]
        self.assertEqual(result.status, "success")
        self.assertEqual(result.reading_frame, "+1")
        self.assertEqual(result.input_start_motif, "PAMAMG")
        self.assertEqual(result.matched_start_motif, "PAMAMA")
        self.assertEqual(result.start_mismatch_count, 1)
        self.assertEqual(result.start_match_type, "similar")
        self.assertEqual(result.tag_start_position, protein.index("TVSS") + 1)

    def test_exact_start_candidate_is_preferred_over_a_similar_candidate(self):
        protein = "MNNPAMAMAPAMAMGQQTVSSHHHHHH*"
        codons = {
            "A": "GCT", "G": "GGT", "H": "CAT", "M": "ATG", "N": "AAT", "P": "CCT",
            "Q": "CAA", "S": "TCT", "T": "ACT", "V": "GTT", "*": "TAA",
        }
        dna = "".join(codons[residue] for residue in protein)
        result = translate_fasta(fasta(dna), "PAMAMG", "TVSS")[0]
        self.assertEqual(result.status, "success")
        self.assertEqual(result.matched_start_motif, "PAMAMG")
        self.assertEqual(result.start_mismatch_count, 0)
        self.assertEqual(result.start_match_type, "exact")

    def test_multiple_similar_start_candidates_are_ambiguous(self):
        protein = "MNNPAMAMAPAMAMAQQTVSSHHHHHH*"
        codons = {
            "A": "GCT", "H": "CAT", "M": "ATG", "N": "AAT", "P": "CCT",
            "Q": "CAA", "S": "TCT", "T": "ACT", "V": "GTT", "*": "TAA",
        }
        dna = "".join(codons[residue] for residue in protein)
        result = translate_fasta(fasta(dna), "PAMAMG", "TVSS")[0]
        self.assertEqual(result.status, "ambiguous")
        self.assertIsNone(result.reading_frame)

    def test_similar_start_search_can_be_disabled_by_configuration(self):
        protein = "MNNPAMAMAQQTVSSHHHHHH*"
        codons = {
            "A": "GCT", "H": "CAT", "M": "ATG", "N": "AAT", "P": "CCT",
            "Q": "CAA", "S": "TCT", "T": "ACT", "V": "GTT", "*": "TAA",
        }
        dna = "".join(codons[residue] for residue in protein)
        result = translate_fasta(
            fasta(dna), "PAMAMG", "TVSS", max_start_mismatches=0
        )[0]
        self.assertEqual(result.status, "failed")
        self.assertIsNone(result.reading_frame)

    def test_file_level_fasta_parse_failure_raises(self):
        with self.assertRaises(FastaInputError):
            translate_fasta("sequence without a FASTA header", START, END)


if __name__ == "__main__":
    unittest.main()
