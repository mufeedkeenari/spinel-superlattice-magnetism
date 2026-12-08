"""Compare magnetic reorientation and Fe/Cr dichroism across five oxide superlattices."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from dichroism import analyze_xmcd
from magnetometry import analyze_magnetometry
from sources import input_paths


# Sample identities from Samples_list.txt and the period axis of Fig. 3b.
# Periods here are rounded to 0.01 nm for matching and display.
PERIOD_NM = {"PLD451": 2.00, "PLD452": 2.71, "PLD449": 3.66,
             "PLD450": 7.81, "PLD468": 15.38}


def published_values(path):
    """Read the authors' figure values by layer period, skipping headings and units."""
    with path.open(encoding="utf-8-sig", newline="") as file:
        rows = csv.reader(file, delimiter="\t")
        _, *names = next(rows)
        next(rows)
        return {
            round(float(period), 2): {
                name: float(field) if field.strip() else None for name, field in zip(names, fields, strict=True)
            }
            for period, *fields in rows if period.strip()
        }


def summarize(magnetometry, spectra, published):
    reorientation = published_values(published / "Fig3b.dat")
    dichroism = published_values(published / "Fig6b.dat")
    results = []
    for sample, period in PERIOD_NM.items():
        measured = magnetometry[sample]
        crossings = [float(t) for t in measured["crossings_K"]]
        elements = {}
        for element, edge in spectra.get(sample, {}).items():
            elements[element] = {
                "peak_percent": float(edge["peak_percent"]),
                "published_peak_percent": dichroism[period][f"XMCD {element}"],
                "scans_used": int(edge["scans"]),
            }
        results.append({
            "sample": sample,
            "period_nm": period,
            "crossings_K": crossings,
            "upper_crossing_K": max(crossings, default=None),
            "published_reorientation_K": reorientation[period]["T_R"],
            "uncorrected_crossings_K": [float(t) for t in measured["uncorrected_crossings_K"]],
            "background_subtracted": bool(measured["background_subtracted"]),
            "high_temperature_plateau_emu_cm3": measured["plateau_emu_cm3"],
            "xmcd_at_140_K": elements,
        })
    return results


def export_curves(output, magnetometry, spectra):
    with (output / "magnetization.csv").open("w", encoding="utf-8", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["sample", "period_nm", "temperature_K", "in_plane_emu_cm3",
                         "out_of_plane_emu_cm3"])
        for sample, period in PERIOD_NM.items():
            m = magnetometry[sample]
            for t, parallel, perpendicular in zip(m["temperature_K"], m["in_plane"], m["out_of_plane"]):
                writer.writerow([sample, period, t, parallel if np.isfinite(parallel) else "",
                                 perpendicular if np.isfinite(perpendicular) else ""])
    with (output / "dichroism.csv").open("w", encoding="utf-8", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["sample", "period_nm", "element", "temperature_K", "energy_eV",
                         "signed_xmcd_percent"])
        for sample, edges in spectra.items():
            for element, edge in edges.items():
                writer.writerows((sample, PERIOD_NM[sample], element, 140, e, x)
                                 for e, x in zip(edge["energy_eV"], edge["dichroism_percent"]))


def plot(results, magnetometry, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig = plt.figure(figsize=(9.0, 7.5), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=[1, 1])
    curves = fig.add_subplot(grid[0, :])
    temperatures = fig.add_subplot(grid[1, 0])
    edges = fig.add_subplot(grid[1, 1])
    colors = ("#114e69", "#168184", "#7b729d", "#b86636", "#833c52")

    curves.axhline(0, color="#888888", lw=0.9)
    for result, color in zip(results, colors):
        sample, period = result["sample"], result["period_nm"]
        m = magnetometry[sample]
        difference = m["in_plane"] - m["out_of_plane"]
        curves.plot(m["temperature_K"], difference, color=color, lw=1.6, label=f"{period:.2f} nm")
        crossings = result["crossings_K"]
        curves.scatter(crossings, np.zeros(len(crossings)), color=color, zorder=3, s=23)
    curves.set(title="Where do the in-plane and out-of-plane responses cross?",
               xlabel="Temperature (K)", ylabel="In-plane minus out-of-plane\nmagnetization (emu/cm³)")
    curves.legend(frameon=False, loc="best", ncols=3, fontsize=9)

    resolved = [r for r in results if r["upper_crossing_K"] is not None]
    x = [r["period_nm"] for r in resolved]
    temperatures.scatter(x, [r["upper_crossing_K"] for r in resolved],
                         color="#126a74", s=60, label="From raw measurements")
    temperatures.scatter(x, [r["published_reorientation_K"] for r in resolved],
                         marker="x", color="#202121", s=26, label="Published Fig. 3b")
    corrected = [r for r in resolved if r["background_subtracted"] and r["uncorrected_crossings_K"]]
    temperatures.scatter([r["period_nm"] for r in corrected],
                         [max(r["uncorrected_crossings_K"]) for r in corrected],
                         marker="^", edgecolors="#8d5549", facecolors="none", s=36,
                         label="Before plateau subtraction")
    for r in resolved:
        lower = [t for t in r["crossings_K"] if t < r["upper_crossing_K"]]
        if lower:
            temperatures.scatter([r["period_nm"]] * len(lower), lower, marker="o",
                                 facecolors="none", edgecolors="#126a74", s=44, label="Lower crossing")
    temperatures.set(title="Reorientation across periods", xlabel="Superlattice period (nm)",
                     ylabel="Crossing temperature (K)", ylim=(0, 200))
    temperatures.legend(loc="best", fontsize=8, frameon=False)

    with_spectra = [r for r in results if r["xmcd_at_140_K"]]
    for element, color, symbol in (("Fe", "#9d4c30", "o"), ("Cr", "#246c81", "s")):
        x = [r["period_nm"] for r in with_spectra]
        y = [r["xmcd_at_140_K"][element]["peak_percent"] for r in with_spectra]
        edges.plot(x, y, color=color, marker=symbol, lw=1.3, ms=6, label=element)
    edges.set(title="Element-specific response at 140 K", xlabel="Superlattice period (nm)",
              ylabel="XMCD peak magnitude (%)")
    edges.legend(frameon=False, fontsize=9)
    for ax in (curves, temperatures, edges):
        ax.spines[["right", "top"]].set_visible(False)
        ax.grid(axis="y", color="#dddddd", lw=0.55, zorder=0)
    fig.savefig(path, dpi=170)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("data"))
    parser.add_argument("--output", type=Path, default=Path("output"))
    args = parser.parse_args()
    data = input_paths(args.data)
    magnetometry = analyze_magnetometry(sorted((data / "squid").glob("*.dat")))
    spectra = analyze_xmcd(data / "xmcd_vs_T")
    results = summarize(magnetometry, spectra, data / "published")
    args.output.mkdir(parents=True, exist_ok=True)
    export_curves(args.output, magnetometry, spectra)
    with (args.output / "results.json").open("w", encoding="utf-8") as file:
        json.dump(results, file, indent=2, allow_nan=False)
        file.write("\n")
    plot(results, magnetometry, args.output / "spinel-magnetism.png")
    for result in results:
        values = ", ".join(f"{t:.1f} K" for t in result["crossings_K"])
        print(f"{result['sample']} ({result['period_nm']:.2f} nm): {values or 'no resolved crossing'}")


if __name__ == "__main__":
    main()
