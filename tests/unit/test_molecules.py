import unittest

from pipeline.molecules import Molecule


class MoleculeTests(unittest.TestCase):
    """Unit tests for the Molecule class and its methods."""

    def test_from_row_and_report_for_ethanol(self):
        mol = Molecule.from_row({"mol_id": "ethanol", "smiles": "CCO"})
        self.assertIsInstance(mol, Molecule)
        report = mol.to_report()
        self.assertEqual(
            list(report),
            [
                "mol_id",
                "smiles",
                "MW",
                "LogP",
                "TPSA",
                "HBD",
                "HBA",
                "RotBonds",
                "Rings",
                "QED",
                "Ro5_pass",
            ],
        )
        self.assertEqual((report["mol_id"], report["smiles"]), ("ethanol", "CCO"))
        for key, expected in {
            "MW": 46.069,
            "LogP": -0.0014,
            "TPSA": 20.23,
            "QED": 0.406808,
        }.items():
            with self.subTest(key=key):
                self.assertAlmostEqual(report[key], expected, places=4)
        self.assertEqual(
            [report[k] for k in ("HBD", "HBA", "RotBonds", "Rings")], [1, 1, 0, 0]
        )
        self.assertIs(report["Ro5_pass"], True)

    def test_fingerprint_is_independent_of_smiles_traversal(self):
        mol = Molecule.from_row({"mol_id": "first", "smiles": "CCO"})
        other = Molecule.from_row({"mol_id": "second", "smiles": "OCC"})
        self.assertEqual(mol.fingerprint.GetNumBits(), 4096)
        self.assertGreater(mol.fingerprint.GetNumOnBits(), 0)
        self.assertEqual(mol.fingerprint.ToBitString(), other.fingerprint.ToBitString())

    def test_blank_missing_and_invalid_smiles(self):
        for smiles in ("", "  ", None, "C1"):
            with self.subTest(smiles=smiles):
                self.assertIsNone(
                    Molecule.from_row({"mol_id": "bad", "smiles": smiles})
                )

    def test_missing_identifier_is_invalid(self):
        for value in (None, "", "   "):
            self.assertIsNone(Molecule.from_row({"mol_id": value, "smiles": "CCO"}))

    def test_numeric_id_is_reported_as_invalid(self):
        with self.assertLogs("pipeline.molecules", level="DEBUG") as log:
            self.assertIsNone(Molecule.from_row({"mol_id": 42, "smiles": "CCO"}))
        self.assertIn("Expected non-empty strings", log.records[0].getMessage())


class Ro5Tests(unittest.TestCase):
    def setUp(self):
        self.mol = Molecule.from_row({"mol_id": "test", "smiles": "CCO"})
        # Set the four descriptors directly to isolate the rule from RDKit.
        self.mol.MW, self.mol.LogP, self.mol.HBD, self.mol.HBA = 500, 5, 5, 10

    def test_all_limits_are_inclusive(self):
        self.assertIs(self.mol.ro5_pass, True)

    def test_each_violation_alone_fails(self):
        for name, above_limit in (
            ("MW", 500.01),
            ("LogP", 5.01),
            ("HBD", 6),
            ("HBA", 11),
        ):
            with self.subTest(descriptor=name):
                original = getattr(self.mol, name)
                setattr(self.mol, name, above_limit)
                self.assertIs(self.mol.ro5_pass, False)
                setattr(self.mol, name, original)
