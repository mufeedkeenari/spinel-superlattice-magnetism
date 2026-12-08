"""Check XMCD signs and transmission scaling with a known pair of spectra."""

from pathlib import Path
import tempfile
import unittest

import numpy as np

from dichroism import EDGES, analyze_xmcd


class EdgeReductionTests(unittest.TestCase):
    @staticmethod
    def write_scan(directory, label, energy, absorption, field, polarization):
        # Detector and monitor have the same electronic polarity. Include a
        # large electron-yield signal to make selecting the wrong channel visible.
        lines = ["#Pol\tTemperature\tCADC1\tFieldX\tCADC3\tEcrbk\tCADC2"]
        for e, mu in zip(energy[::-1], absorption[::-1]):
            lines.append(f"CIRC {polarization}\t140\t9999\t{field}\t{-3 * np.exp(-mu)}\t{e}\t-3")
        (directory / f"scan-140K_{label}.txt").write_text("\n".join(lines), encoding="utf-8")

    def test_field_reversal_peak_window_and_signed_difference(self):
        with tempfile.TemporaryDirectory() as root:
            for el, ((lower, upper), (start, end)) in EDGES.items():
                directory = Path(root, "film01", f"{el}_vs_T")
                directory.mkdir(parents=True)
                energy = np.linspace(lower, upper, 1001)
                target = (energy >= start) & (energy <= end)
                other = (energy > end + 1) & (energy < end + 2)
                # Corrected helicity spectra sum to 4 at the desired feature,
                # and to 5 at another energy. The denominator is global.
                plus = 2.5 * target + 3.5 * other
                minus = 1.5 * target + 1.5 * other
                self.write_scan(directory, "a", energy, 0.9 + plus, 7, "+")
                self.write_scan(directory, "b", energy, 0.1 + minus, -7, "+")
                self.write_scan(directory, "c", energy, 0.3 + plus, -7, "-")
                self.write_scan(directory, "d", energy, 1.2 + plus * 4, 0.1, "+")

            result = analyze_xmcd(root)["film01"]
            for el, edge in result.items():
                self.assertEqual(edge["scans"], 3)
                self.assertAlmostEqual(edge["peak_percent"], 20.0, places=10)
                self.assertAlmostEqual(edge["dichroism_percent"].min(), -40.0, places=10)
                start, end = EDGES[el][1]
                mask = (edge["energy_eV"] >= start) & (edge["energy_eV"] <= end)
                np.testing.assert_allclose(edge["dichroism_percent"][mask], -20, atol=1e-10)

    def test_single_effective_helicity_raises(self):
        with tempfile.TemporaryDirectory() as root:
            directory = Path(root, "film01", "Fe_vs_T")
            directory.mkdir(parents=True)
            energy = np.linspace(695, 745, 101)
            self.write_scan(directory, "a", energy, np.ones_like(energy), 7, "+")
            with self.assertRaisesRegex(ValueError, "Both effective helicities"):
                analyze_xmcd(root)


if __name__ == "__main__":
    unittest.main()
