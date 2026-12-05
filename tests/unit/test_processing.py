import unittest

from pipeline.clustering import clusterise
from pipeline.processing import calculate_properties

ROWS = [
    {"mol_id": "first", "smiles": "CCO"},
    {"mol_id": "blank", "smiles": ""},
    {"mol_id": "ring", "smiles": "c1ccccc1"},
    {"mol_id": "broken", "smiles": "C1"},
    {"mol_id": "repeat", "smiles": "CCO"},
]


class ProcessingTests(unittest.TestCase):
    def test_invalid_records_are_separated_in_input_order(self):
        valid, rejected = calculate_properties(ROWS)
        self.assertEqual([m.mol_id for m in valid], ["first", "ring", "repeat"])
        self.assertEqual(rejected, [ROWS[1], ROWS[3]])
        self.assertTrue(valid[0].ro5_pass)
        self.assertAlmostEqual(valid[0].MW, 46.069, places=2)

    def test_clustering_with_identical_fingerprints(self):
        molecules, _ = calculate_properties(ROWS)
        labels = clusterise(molecules)
        self.assertEqual(labels[0], labels[2])
        self.assertNotEqual(labels[0], labels[1])

    def test_nonpositive_workers(self):
        with self.assertRaisesRegex(ValueError, "workers"):
            calculate_properties(ROWS, workers=0)
