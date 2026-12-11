import tempfile
import unittest
import re
from pathlib import Path
from xml.etree import ElementTree
from zipfile import ZipFile

from src.analysis_pipeline import analyze_dna_fasta
from src.antibody_extraction import extract_antibody_region
from src.sequence_translation import (
    END_MOTIF_NOT_FOUND,
    INVALID_NUCLEOTIDE_SEQUENCE,
    MULTIPLE_EXTRACTION_CANDIDATES,
    NO_IN_FRAME_STOP_CODON,
    NO_VALID_READING_FRAME,
    PREMATURE_STOP_CODON,
    START_MOTIF_NOT_FOUND,
    translate_fasta,
)


START = "MKW"
END = "RYF"
CODONS = {
    "A": "GCT", "C": "TGT", "D": "GAT", "E": "GAA", "F": "TTT",
    "G": "GGT", "H": "CAT", "I": "ATT", "K": "AAA", "L": "CTG",
    "M": "ATG", "N": "AAT", "P": "CCT", "Q": "CAA", "R": "CGT",
    "S": "TCT", "T": "ACT", "V": "GTT", "W": "TGG", "Y": "TAT",
    "*": "TAA",
}


def encode_protein(protein: str) -> str:
    return "".join(CODONS[residue] for residue in protein)


def translate_protein(protein: str):
    return translate_fasta(f">test\n{encode_protein(protein)}\n", START, END)[0]


class FailureDiagnosticsTests(unittest.TestCase):
    def test_start_motif_not_found(self):
        result = translate_protein("AAAAAAAARYF*")
        self.assertIn(START_MOTIF_NOT_FOUND, result.failure_reasons)

    def test_end_motif_not_found(self):
        result = translate_protein("MKWAAAAAA*")
        self.assertIn(END_MOTIF_NOT_FOUND, result.failure_reasons)

    def test_missing_in_frame_stop_is_diagnostic_without_failing_valid_extraction(self):
        translation = translate_protein("MKWAAARYFHHHHHH")
        extraction = extract_antibody_region(
            translation,
            START,
            END,
            include_start_motif=False,
            include_tag_motif=True,
        )
        self.assertEqual(translation.status, "success")
        self.assertTrue(any(NO_IN_FRAME_STOP_CODON in item for item in translation.diagnostics))
        self.assertEqual(extraction.status, "success")
        self.assertEqual(extraction.failure_reasons, [])

    def test_premature_stop_is_an_extraction_failure(self):
        translation = translate_protein("MKWAA*ARYFHHHHHH*")
        extraction = extract_antibody_region(
            translation,
            START,
            END,
            include_start_motif=False,
            include_tag_motif=True,
        )
        self.assertIn(PREMATURE_STOP_CODON, extraction.failure_reasons)
        self.assertIn(PREMATURE_STOP_CODON, " ".join(extraction.diagnostics))
        self.assertIsNone(extraction.antibody_sequence)

    def test_invalid_nucleotide_sequence_is_classified(self):
        result = translate_fasta(f">invalid\nATGAA!TGG\n", START, END)[0]
        self.assertIn(INVALID_NUCLEOTIDE_SEQUENCE, result.failure_reasons)

    def test_multiple_extraction_candidates_are_classified(self):
        coding = encode_protein("MKW AARYF".replace(" ", ""))
        sequence = coding + encode_protein("AA") + coding
        result = translate_fasta(f">multiple\n{sequence}\n", START, END)[0]
        self.assertIn(MULTIPLE_EXTRACTION_CANDIDATES, result.failure_reasons)

    def test_no_valid_reading_frame_is_classified(self):
        sequence = "ATGAAATGGACGTTATTTT"
        result = translate_fasta(f">split-frames\n{sequence}\n", START, END)[0]
        self.assertIn(NO_VALID_READING_FRAME, result.failure_reasons)

    def test_annotation_status_separates_extraction_and_imgt_failures(self):
        with tempfile.TemporaryDirectory() as directory:
            result = analyze_dna_fasta(
                ">invalid\nATGAA!TGG\n",
                START,
                END,
                Path(directory),
            )
            workbook_path = result.output_paths["analysis_workbook"]
            with ZipFile(workbook_path) as workbook:
                root = ElementTree.fromstring(workbook.read("xl/worksheets/sheet2.xml"))

        ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}

        def cell_value(cell):
            text = cell.find("m:is/m:t", ns)
            return text.text if text is not None else cell.findtext("m:v", default="", namespaces=ns)

        rows = root.findall(".//m:sheetData/m:row", ns)
        headers = {
            re.match(r"[A-Z]+", cell.attrib["r"]).group(0): cell_value(cell)
            for cell in rows[0].findall("m:c", ns)
        }
        values = {
            re.match(r"[A-Z]+", cell.attrib["r"]).group(0): cell_value(cell)
            for cell in rows[1].findall("m:c", ns)
        }
        row = {headers[column]: value for column, value in values.items()}
        self.assertEqual(row["Extraction_failure_reason"], INVALID_NUCLEOTIDE_SEQUENCE)
        self.assertEqual(row["Annotation_status"], "not_attempted")
        self.assertIn("IMGT numbering was not attempted", row["IMGT_annotation_failure_reason"])


if __name__ == "__main__":
    unittest.main()
