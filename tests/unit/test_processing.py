import os
import unittest
from unittest.mock import patch

from pipeline.clustering import clusterise
from pipeline.processing import AUTO_POOL_MIN_ROWS, calculate_properties, worker_count

ROWS = [
    {"mol_id": "first", "smiles": "CCO"},
    {"mol_id": "blank", "smiles": ""},
    {"mol_id": "ring", "smiles": "c1ccccc1"},
    {"mol_id": "broken", "smiles": "C1"},
    {"mol_id": "repeat", "smiles": "CCO"},
]


class ProcessingTests(unittest.TestCase):
    """Unit tests for the processing module, focusing on property calculation and worker management."""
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

    def test_auto_small_input_uses_no_pool(self):
        with patch("pipeline.processing.ProcessPoolExecutor") as pool:
            self.assertEqual(calculate_properties([], "auto"), ([], []))
            valid, invalid = calculate_properties(ROWS, "auto")
            self.assertEqual(len(valid), 3)
            self.assertEqual(len(invalid), 2)
            pool.assert_not_called()

    def test_auto_cutoff_and_cpu_limit(self):
        with patch.object(os, "sched_getaffinity", create=True, return_value={0, 1}):
            self.assertEqual(worker_count(AUTO_POOL_MIN_ROWS - 1, "auto"), 1)
            self.assertEqual(worker_count(AUTO_POOL_MIN_ROWS, "auto"), 2)
        with patch.object(
            os, "sched_getaffinity", create=True, return_value=set(range(12))
        ):
            self.assertEqual(worker_count(AUTO_POOL_MIN_ROWS, "auto"), 4)
        self.assertEqual(worker_count(2, 4), 2)
        self.assertEqual(worker_count(28, 4), 4)
