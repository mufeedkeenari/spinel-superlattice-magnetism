"""Recover the Fe and Cr XMCD spectra at 140 K from the transmission scans."""

import csv
from pathlib import Path
import re

import numpy as np


# Full measured energy range, followed by the L3 feature used for its amplitude.
EDGES = {
    "Fe": ((695.0, 745.0), (708.2, 709.0)),
    "Cr": ((560.0, 610.0), (576.2, 577.2)),
}
TEMPERATURE_TAG = re.compile(r"-(\d+(?:\.\d+)?)K_")
POLARIZATION = {"CIRC +": 1, "CIRC -": -1}


def _read_scan(path, grid):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        header = stream.readline().lstrip("#").strip().split("\t")
        lines = (line for line in stream if line.strip() and not line.startswith("#"))
        rows = list(csv.DictReader(lines, fieldnames=header, delimiter="\t"))
    if not rows:
        return None

    try:
        energy, monitor, diode, field, temperature = np.array([
            [float(row[key]) for row in rows]
            for key in ("Ecrbk", "CADC2", "CADC3", "FieldX", "Temperature")
        ])
        polarizations = {POLARIZATION[row["Pol"].strip()] for row in rows}
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError(f"Unreadable transmission scan {path}: {exc}") from exc
    if not np.isfinite([energy, monitor, diode, field, temperature]).all():
        raise ValueError(f"Nonfinite measurement in {path}")
    if (energy.min() > grid[0] + 1 or energy.max() < grid[-1] - 1
            or np.min(abs(field)) < 6 or abs(np.median(temperature) - 140) > 1
            or np.ptp(temperature) > 2):
        return None
    if len(polarizations) != 1 or np.any(np.sign(field) != np.sign(field[0])):
        raise ValueError(f"Polarization or field direction changed during scan {path}")
    if np.any(monitor == 0) or np.any(diode / monitor <= 0):
        raise ValueError(f"Nonpositive transmission or zero incident beam in {path}")

    # Both channels can have negative electronic polarity. Their ratio is positive.
    absorption = -np.log(diode / monitor)
    order = np.argsort(energy)
    spectrum = np.interp(grid, energy[order], absorption[order])
    return int(np.sign(field[0])) * polarizations.pop(), spectrum


def _edge_spectrum(directory, element):
    (lower, upper), (feature_start, feature_end) = EDGES[element]
    energy = np.linspace(lower, upper, 1001)
    scans = {-1: [], 1: []}
    for path in sorted(directory.glob("*.txt")):
        tag = TEMPERATURE_TAG.search(path.name)
        if tag is None or abs(float(tag[1]) - 140) > 0.6:
            continue
        scan = _read_scan(path, energy)
        if scan is not None:
            sign, spectrum = scan
            scans[sign].append(spectrum)
    if not scans[-1] or not scans[1]:
        raise ValueError(f"Both effective helicities at 140 K are required in {directory}")

    minus, plus = (np.mean(scans[sign], axis=0) for sign in (-1, 1))
    pre_edge = energy < lower + 3
    minus -= minus[pre_edge].mean()
    plus -= plus[pre_edge].mean()
    peak_sum = (plus + minus).max()
    if peak_sum <= 0:
        raise ValueError(f"No positive absorption edge in {directory}")
    dichroism = 100 * (minus - plus) / peak_sum
    feature = (energy >= feature_start) & (energy <= feature_end)
    return {
        "energy_eV": energy,
        "dichroism_percent": dichroism,
        "peak_percent": float(np.max(np.abs(dichroism[feature]))),
        "scans": len(scans[-1]) + len(scans[1]),
    }


def analyze_xmcd(directory):
    """Return signed spectra and L3 feature magnitudes, keyed by sample and element.

    Each sample directory contains Fe_vs_T and Cr_vs_T. Effective helicity is
    circular polarization times beam-parallel field sign. Each sign contributes
    equally after its scans are averaged and its constant pre-edge is removed.
    """
    result = {}
    for sample in sorted(Path(directory).iterdir()):
        if sample.is_dir() and any((sample / f"{el}_vs_T").is_dir() for el in EDGES):
            result[sample.name] = {
                el: _edge_spectrum(sample / f"{el}_vs_T", el) for el in EDGES
            }
    if not result:
        raise ValueError(f"No sample with element-specific transmission scans found in {directory}")
    return result
