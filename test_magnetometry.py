import tempfile
import unittest
from pathlib import Path

import numpy as np

from magnetometry import analyze_magnetometry, resolved_crossings


def write_scan(directory, filename, orientation, temperatures, magnetization):
    path = directory / filename
    # For a 2 mm³ film the moment in emu is M × 0.002 cm³.
    rows = [f"TITLE,H {orientation}", "INFO,2,SAMPLE_VOLUME", "[Data]",
            "Moment (emu),Temperature (K)"]
    rows.extend(f"{m * .002},{t}" for t, m in zip(temperatures, magnetization))
    path.write_text("\n".join(rows), encoding="latin-1")
    return path


class MagnetometryTests(unittest.TestCase):
    def test_header_orientation_and_background_change_the_crossing(self):
        with tempfile.TemporaryDirectory() as folder:
            directory = Path(folder)
            t = [10, 11, 12, 13, 279, 280, 281, 318, 319, 320]
            ip = write_scan(directory, "PLD449_outofplane.dat", "in plane", t,
                            [12, 10, 8, 6, 4, 4, 4, 4, 4, 4])
            op = write_scan(directory, "PLD449_inplane.dat", "out of plane", t,
                            [7, 7, 7, 7, 2, 2, 2, 2, 2, 2])
            sample = analyze_magnetometry([op, ip])["PLD449"]
            self.assertTrue(sample["background_subtracted"])
            self.assertEqual(sample["plateau_emu_cm3"], {"in_plane": 4., "out_of_plane": 2.})
            np.testing.assert_allclose(sample["in_plane"][:4], [8, 6, 4, 2])
            np.testing.assert_allclose(sample["out_of_plane"][:4], 5)
            self.assertAlmostEqual(sample["crossings_K"][0], 11.5)
            self.assertAlmostEqual(sample["uncorrected_crossings_K"][0], 12.5)
            self.assertTrue(np.isnan(sample["in_plane"][-1]))

    def test_bins_use_medians_and_interpolate_only_in_measured_range(self):
        with tempfile.TemporaryDirectory() as folder:
            directory = Path(folder)
            t = [9.8, 10, 10.5, 12.0]
            ip = write_scan(directory, "PLD451_A.dat", "in plane", t, [2, 8, 28, 16])
            op = write_scan(directory, "PLD451_B.dat", "out of plane", t, [7, 7, 7, 7])
            sample = analyze_magnetometry([ip, op])["PLD451"]
            self.assertFalse(sample["background_subtracted"])
            np.testing.assert_allclose(sample["in_plane"][:3], [8, 12, 16])
            self.assertTrue(np.isnan(sample["in_plane"][3:]).all())
            self.assertEqual(sample["crossings_K"], [])
            with self.assertRaisesRegex(ValueError, "both in-plane and out-of-plane"):
                analyze_magnetometry([ip])

    def test_crossings_need_a_sign_reversal_and_continuous_resolved_signal(self):
        # Exact-equality plateau, tangency, gap, unresolved sample and another crossing.
        t = np.arange(17.)
        ip = np.array([7, 6, 6, 5, 6, 5, np.nan, 8, 1, 5, 8, 2, 1, 8, 7, 6, 6.])
        op = np.full(len(t), 6.)
        op[[8, 11, 12]] = [2, 1, 1]
        np.testing.assert_allclose(resolved_crossings(t, ip, op), [1.5, 9 + 1 / 3])


if __name__ == "__main__":
    unittest.main()
