import unittest
from types import SimpleNamespace

from pipeline.reporting import log_statistics


class StatisticsTests(unittest.TestCase):
    """Unit tests for the log_statistics function, ensuring correct console output for various molecule lists and invalid counts."""

    def output_lines(self, molecules, invalid_count):
        with self.assertLogs("pipeline.reporting", level="INFO") as log:
            log_statistics(molecules, invalid_count)
        return [record.getMessage() for record in log.records]

    def test_empty_and_all_invalid_inputs(self):
        for invalid_count in (0, 3):
            with self.subTest(invalid=invalid_count):
                self.assertEqual(
                    self.output_lines([], invalid_count),
                    [
                        f"Valid molecules: 0 / {invalid_count}",
                        f"Ro5 pass: 0 / {invalid_count}",
                    ],
                )

    def test_mixed_results_and_first_ten_in_input_order(self):
        molecules = [
            SimpleNamespace(
                mol_id=f"M{i}",
                MW=100.25 + i,
                LogP=1,
                TPSA=20,
                QED=0.5,
                ro5_pass=i % 2 == 0,
            )
            for i in range(12)
        ]
        lines = self.output_lines(molecules, invalid_count=2)
        self.assertEqual(
            lines[:3],
            [
                "Valid molecules: 12 / 14",
                "Ro5 pass: 6 / 14",
                "MW range: 100.2 — 111.2",
            ],
        )
        self.assertEqual(
            [line.split()[0] for line in lines[3:]], [f"M{i}" for i in range(10)]
        )
        self.assertEqual(lines[3], "M0 100.25 1 20 0.5 True")
