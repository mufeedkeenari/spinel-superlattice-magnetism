"""Recover in-plane and out-of-plane magnetization from the deposited MPMS scans."""

import csv
import re
from pathlib import Path

import numpy as np


TEMPERATURE_K = np.arange(10., 331.)
SIGNAL_FLOOR = 2.0  # emu/cm³


def _read_curve(path):
    with path.open(encoding="latin-1", newline="") as stream:
        title = ""
        volume = None
        for row in csv.reader(stream):
            if row == ["[Data]"]:
                break
            if row and row[0] == "TITLE":
                title = " ".join(row[1:]).lower()
            if len(row) >= 3 and row[0] == "INFO" and row[2].strip() == "SAMPLE_VOLUME":
                volume = float(row[1]) * 1e-3  # Convert the instrument's mm³ to cm³.
        orientation = re.search(r"\b(in|out of)[ -]plane\b", title)
        if not orientation or volume is None or not np.isfinite(volume) or volume <= 0:
            raise ValueError(f"{path.name}: need an orientation in TITLE and a positive SAMPLE_VOLUME.")
        reader = csv.DictReader(stream)
        if not {"Temperature (K)", "Moment (emu)"}.issubset(reader.fieldnames or []):
            raise ValueError(f"{path.name}: missing temperature or moment column.")
        points = [(float(row["Temperature (K)"]), float(row["Moment (emu)"]))
                  for row in reader if row["Temperature (K)"] and row["Moment (emu)"]]

    values = np.asarray(points, dtype=float).reshape(-1, 2)
    values = values[np.isfinite(values).all(axis=1)]
    if not len(values):
        raise ValueError(f"{path.name}: empty temperature scan.")
    temperature, moment = values.T
    magnetization = moment / volume
    # Right-closed intervals (T - 0.5, T + 0.5], with no extrapolation.
    centers = np.ceil(temperature - 0.5)
    medians = np.array([np.median(magnetization[centers == t]) if np.any(centers == t)
                        else np.nan for t in TEMPERATURE_K])
    present = np.isfinite(medians)
    if not np.any(present):
        raise ValueError(f"{path.name}: no measurements in the 10–330 K analysis grid.")
    curve = np.interp(TEMPERATURE_K, TEMPERATURE_K[present], medians[present],
                      left=np.nan, right=np.nan)
    plateau = float(np.median(magnetization[temperature > temperature.max() - 3]))
    near_280 = magnetization[np.abs(temperature - 280) < 2]
    flat = bool(len(near_280) and abs(np.median(near_280) - plateau) < 1.0)
    key = "in_plane" if orientation[1] == "in" else "out_of_plane"
    return key, (curve, plateau, flat)


def resolved_crossings(temperature, in_plane, out_of_plane):
    """Find sign changes in M_in − M_out while either |M| exceeds 2 emu/cm³.

    Linear interpolation locates a sign change between sampled temperatures.
    A run of equal values between opposite signs counts once, at its midpoint.
    Missing or low-signal points interrupt a crossing.
    """
    difference = in_plane - out_of_plane
    valid = np.isfinite(difference) & (np.maximum(abs(in_plane), abs(out_of_plane)) > SIGNAL_FLOOR)
    crossings = []
    previous = None
    for i, value in enumerate(difference):
        if not valid[i]:
            previous = None
        elif value != 0:
            if previous is not None and np.sign(difference[previous]) != np.sign(value):
                if i == previous + 1:
                    start, end = temperature[previous], temperature[i]
                    crossing = start + (end - start) * difference[previous] / (difference[previous] - value)
                else:
                    crossing = (temperature[previous + 1] + temperature[i - 1]) / 2
                crossings.append(float(crossing))
            previous = i
    return crossings


def analyze_magnetometry(paths):
    """Analyze one pair of original MPMS .dat files per PLD specimen.

    Returns a mapping from sample code to temperature_K, in_plane, out_of_plane,
    crossings_K, uncorrected_crossings_K, background_subtracted, and
    plateau_emu_cm3. The two magnetization arrays are in emu/cm³ and use the
    sample's primary background choice. The plateau mapping records the median
    of the top 3 K for each orientation. It is subtracted from each curve only
    when both scans change by less than 1 emu/cm³ from near 280 K to that plateau.
    """
    scans = {}
    for item in paths:
        path = Path(item)
        sample = re.match(r"^(PLD\d+)_", path.name, re.IGNORECASE)
        if not sample:
            raise ValueError(f"{path.name}: expected a PLD sample code followed by an underscore.")
        pair = scans.setdefault(sample[1].upper(), {})
        key, measurement = _read_curve(path)
        if key in pair:
            raise ValueError(f"{path.name}: duplicate {key} scan for {sample[1]}.")
        pair[key] = measurement

    results = {}
    for sample, pair in sorted(scans.items()):
        if set(pair) != {"in_plane", "out_of_plane"}:
            raise ValueError(f"{sample}: need both in-plane and out-of-plane scans.")
        ip, op = pair["in_plane"][0], pair["out_of_plane"][0]
        original = resolved_crossings(TEMPERATURE_K, ip, op)
        subtract = all(flat for _, _, flat in pair.values())
        plateaus = {key: plateau for key, (_, plateau, _) in pair.items()}
        if subtract:
            ip = ip - plateaus["in_plane"]
            op = op - plateaus["out_of_plane"]
        results[sample] = {
            "temperature_K": TEMPERATURE_K.copy(), "in_plane": ip, "out_of_plane": op,
            "crossings_K": resolved_crossings(TEMPERATURE_K, ip, op),
            "uncorrected_crossings_K": original, "background_subtracted": subtract,
            "plateau_emu_cm3": plateaus,
        }
    return results
