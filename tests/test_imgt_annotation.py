import sys
import types
import unittest
from unittest.mock import patch

from src.imgt_annotation import _region_sequences, annotate_vhh_sequences


class ImgtAnnotationTests(unittest.TestCase):
    def test_extracts_regions_from_numbered_positions_and_insertions(self):
        numbering = [
            ((26, " "), "A"),
            ((27, " "), "C"),
            ((27, "A"), "D"),
            ((38, " "), "E"),
            ((39, " "), "F"),
            ((55, " "), "G"),
            ((56, " "), "H"),
            ((65, " "), "I"),
            ((66, " "), "K"),
            ((104, " "), "L"),
            ((111, "A"), "M"),
            ((112, " "), "N"),
            ((117, " "), "P"),
            ((118, " "), "Q"),
            ((128, " "), "R"),
        ]
        regions = _region_sequences(numbering)
        self.assertEqual(regions["FR1"], "A")
        self.assertEqual(regions["CDR1"], "CDE")
        self.assertEqual(regions["FR2"], "FG")
        self.assertEqual(regions["CDR2"], "HI")
        self.assertEqual(regions["FR3"], "KL")
        self.assertEqual(regions["CDR3"], "MNP")
        self.assertEqual(regions["FR4"], "QR")

    def test_duplicate_numbering_position_is_rejected_as_ambiguous(self):
        with self.assertRaisesRegex(ValueError, "Duplicate IMGT position"):
            _region_sequences([((27, " "), "A"), ((27, " "), "B")])

    def test_local_anarcii_result_populates_cdrs_and_status(self):
        sequence = "CDEFGHIKLMNP"
        numbering = [((position, " "), residue) for position, residue in zip(range(27, 39), sequence)]
        value = {
            "numbering": numbering,
            "chain_type": "H",
            "score": 30.0,
            "error": None,
            "scheme": "imgt",
        }

        class FakeAnarcii:
            def __init__(self, **kwargs):
                self.kwargs = kwargs

            def number(self, inputs):
                return {name: value for name, _ in inputs}

        fake_module = types.ModuleType("anarcii")
        fake_module.Anarcii = FakeAnarcii
        with patch.dict(sys.modules, {"anarcii": fake_module}):
            result = annotate_vhh_sequences([(1, "clone-1", sequence)])[1]

        self.assertEqual(result.status, "success")
        self.assertEqual(result.scheme, "IMGT")
        self.assertEqual(result.chain_type, "H")
        self.assertEqual(result.regions["CDR1"], sequence)
        self.assertEqual(result.regions["CDR2"], "")
        self.assertEqual(result.status_row("clone-1")["Numbering_scheme"], "IMGT")


if __name__ == "__main__":
    unittest.main()
