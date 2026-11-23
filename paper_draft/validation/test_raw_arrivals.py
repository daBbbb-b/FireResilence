"""Synthetic *test-only* rasters; never substitute for ELMFIRE output."""
import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HAS_NUMPY = importlib.util.find_spec("numpy") is not None

if HAS_NUMPY:
    import numpy as np
    from audit_raw_arrivals import load_grid, summarize_arrival


@unittest.skipUnless(HAS_NUMPY, "NumPy unavailable; run with an isolated NumPy environment")
class RawArrivalTest(unittest.TestCase):
    GRID = {
        "nx": 6, "ny": 6,
        "geotransform": [1440, 30, 0, 150, 0, -30], "epsg": 26910,
    }
    UNIT = "G1500_0_0"
    CASE = "G1500_0_0_r01_diablo_W"
    MANIFEST = {UNIT: [{"rank": 1, "row": 0, "col": 0}]}

    @staticmethod
    def array():
        arrival = np.full((6, 6), np.inf, dtype=np.float32)
        arrival[0, :4] = [0, 5, 15, 30]
        return arrival

    def test_crossing_is_single_fire_not_stitching(self):
        result = summarize_arrival(
            self.array(), self.GRID, (0, 10, 20, 30),
            self.CASE, self.MANIFEST, {"G1500_0_0", "G1500_1_0"}
        )
        self.assertEqual(result["status"], "PASS", result)
        self.assertEqual([x["burned_cells"] for x in result["snapshots"]], [1, 2, 3, 4])
        self.assertEqual(
            [x["different_study_square_reached"] for x in result["snapshots"]],
            [False, False, True, True],
        )

    def test_bad_ignition_fails(self):
        a = self.array()
        a[0, 0] = np.inf
        result = summarize_arrival(a, self.GRID, (10,), self.CASE, self.MANIFEST)
        self.assertEqual(result["status"], "FAIL")

    def test_manifest_mismatch_fails(self):
        result = summarize_arrival(self.array(), self.GRID, (10,), self.CASE,
                                   {"G1500_0_0": [{"rank": 2, "row": 0, "col": 0}]})
        self.assertEqual(result["status"], "FAIL")

    def test_nan_rejected(self):
        a = self.array()
        a[0, 1] = np.nan
        with self.assertRaisesRegex(ValueError, "NaNs"):
            summarize_arrival(a, self.GRID, (10,), self.CASE, self.MANIFEST)

    def test_wrong_shape_rejected(self):
        with self.assertRaisesRegex(ValueError, "arrival shape"):
            summarize_arrival(np.zeros((3, 6)), self.GRID, (10,),
                              self.CASE, self.MANIFEST)

    def test_bad_affine_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "grid.json"
            bad = dict(self.GRID)
            bad["geotransform"] = [1440, 60, 0, 150, 0, -60]
            p.write_text(json.dumps(bad))
            with self.assertRaisesRegex(ValueError, "30-m"):
                load_grid(p)

    def test_cli_roundtrip(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            (root / "arrivals").mkdir()
            (root / "grid.json").write_text(json.dumps(self.GRID))
            (root / "manifest.json").write_text(json.dumps({"ignitions": self.MANIFEST}))
            np.savez_compressed(root / "arrivals" / (self.CASE + ".npz"),
                                arrival_min=self.array())
            result = subprocess.run(
                [sys.executable, str(Path(__file__).parent / "audit_raw_arrivals.py"),
                 "--grid", str(root / "grid.json"),
                 "--arrivals", str(root / "arrivals"),
                 "--manifest", str(root / "manifest.json"),
                 "--horizons", "0,10,20,30", "--out", str(root / "report.json")],
                check=False, capture_output=True, text=True
            )
            self.assertEqual(result.returncode, 0, result.stderr + result.stdout)
            output = json.loads((root / "report.json").read_text())
            self.assertEqual(output["npz_checked"], 1)
            self.assertEqual(output["runs"][0]["snapshots"][-1]["total_square_bins_reached"], 2)


if __name__ == "__main__":
    unittest.main()
