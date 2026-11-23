"""Run with: python3 -m unittest discover -s paper_draft/validation -v"""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from audit_fire_outputs import (  # noqa: E402
    HERE, audit, check_tunnel_row, trapezoid_13,
)


class AuditHelpersTest(unittest.TestCase):
    def test_trapezoid_constant(self):
        self.assertAlmostEqual(trapezoid_13([1.0] * 13), 1.0)

    def test_trapezoid_linear_decline(self):
        self.assertAlmostEqual(trapezoid_13([1 - i / 12 for i in range(13)]), 0.5)

    def test_bad_length_rejected(self):
        with self.assertRaises(ValueError):
            trapezoid_13([1.0] * 12)

    def test_tunnel_arithmetic(self):
        row = dict(burned_cells="10", perimeter_cells="20", overlap_cells="5",
                   burned_km2="0.009", recall="0.25", precision="0.5", iou="0.2")
        self.assertEqual(check_tunnel_row(row), [])
        row["recall"] = "0.26"
        self.assertTrue(check_tunnel_row(row))

    def test_committed_results(self):
        repo = HERE.parents[1]
        result = audit(repo / "paper_draft/urban_results",
                       repo / "paper_draft/RESULTS_FACTS.csv")
        self.assertEqual(result["status"], "PASS", result["failures"])
        self.assertGreater(result["counts"]["spill120_cross_square_pairs"], 0)


if __name__ == "__main__":
    unittest.main()
