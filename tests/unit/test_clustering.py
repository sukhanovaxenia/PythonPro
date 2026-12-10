import unittest

from pipeline.clustering import clusterise
from pipeline.molecules import Molecule


class ClusteringTests(unittest.TestCase):
    def test_cluster_labels_follow_input_order(self):
        rows = [("a", "CCO"), ("b", "c1ccccc1"), ("c", "CCO")]
        molecules = [
            Molecule.from_row({"mol_id": key, "smiles": value}) for key, value in rows
        ]
        labels = clusterise(molecules)
        self.assertEqual(len(labels), len(rows))
        self.assertEqual(labels[0], labels[2])
        self.assertNotEqual(labels[0], labels[1])
