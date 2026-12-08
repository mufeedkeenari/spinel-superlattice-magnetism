# When does the magnetization turn in a spinel superlattice?

CoCr₂O₄ and CoFe₂O₄ can be grown as alternating oxide layers. As a film warms, at what temperature do its in-plane and perpendicular magnetic responses exchange order? How does that temperature depend on the thickness of one repeating pair of layers?

This study works from ten magnetometer scans of five films measured on warming in a 200 Oe field. It recovers their magnetization crossings and compares them with the reported reorientation temperatures. A second experiment uses polarized X-rays to follow the iron and chromium responses separately at 140 K. The measurements come from Motti and colleagues. [Paper](https://doi.org/10.1103/PhysRevB.108.104426) · [Data deposited by Valerio Scagnoli](https://doi.org/10.5281/zenodo.8405790)

![Magnetization differences versus temperature, crossing temperatures versus layer period, and Fe and Cr dichroism at 140 K](docs/spinel-magnetism.png)

A positive value in the top panel means the in-plane magnetization is larger. Follow the 7.81 nm curve through zero twice. Compare it with the 15.38 nm film, where the perpendicular response stays larger throughout the measured range.

## What the measurements show

| Repeat period (nm) | Sample | Resolved crossings (K) | Published reorientation (K) | Fe peak at 140 K (%) | Cr peak at 140 K (%) |
| ---: | --- | ---: | ---: | ---: | ---: |
| 2.00 | PLD451 | 179.6 | 179 | 18.19 | 11.03 |
| 2.71 | PLD452 | 165.9 | 167 | — | — |
| 3.66 | PLD449 | 133.3 | 133 | 19.17 | 8.54 |
| 7.81 | PLD450 | 25.6, 70.1 | 71 | 21.72 | 5.04 |
| 15.38 | PLD468 | None resolved | — | 22.52 | 2.62 |

The upper crossing falls from **179.6 K to 70.1 K** as the repeat period increases from 2.00 to 7.81 nm. Each upper crossing is within 1.2 K of the authors' Figure 3b. The 15.38 nm film has no resolved crossing in the 10–330 K analysis window.

The Fe feature grows and the Cr feature weakens across the four films with X-ray spectra. The largest difference from the deposited Figure 6b peak values is 0.52 percentage points. Each peak is normalized to its own absorption edge. These numbers describe spectral contrast. Converting them to magnetic moments would require further analysis. The deposit provides no 140 K spectra for PLD452. [Deposited figure values and raw scans](https://zenodo.org/records/8405790)

## Reproduce it

Use Python 3.12 and run these commands from the repository directory.

```sh
python -m pip install -r requirements.txt
python sources.py --data data
python study.py --data data --output output
python -m unittest -v
```

The first run downloads the authors' 317.3 MB archive. If you have it already, use `python sources.py --archive data_PhysRevB.108.104426.zip --data data` for offline preparation. The loader checks the archive against the deposit checksum and verifies the selected files with SHA-256. Subsequent analyses run offline.

The `output` directory contains the figure, a `results.json` table with every crossing and the corresponding published values, `magnetization.csv` with both orientations on a common temperature grid, and `dichroism.csv` with the signed Fe and Cr spectra.

## Two choices that affect the answer

**Magnetometry.** The instrument header records the field orientation. This matters for PLD449, whose two filenames reverse those labels. The analysis divides moment by sample volume, takes medians in 1 K bins, and interpolates between measured bins. It subtracts each orientation's high-temperature background only when both scans are flat there. For that check, the median within 2 K of 280 K must differ from the median of the top 3 K by less than 1 emu/cm³ in each orientation. For PLD452, the crossing moves from **144.4 K to 165.9 K** after subtraction. Both results are recorded. To count a crossing, the magnetization difference must reverse sign and the larger absolute magnetization must exceed 2 emu/cm³ on both sides. The upper resolved crossing is the one compared with Figure 3b.

**X-ray magnetic circular dichroism (XMCD).** These scans use a much stronger field than the magnetometry, 6.8 or 7.0 T along the beam. The diode measures luminescence from the substrate after the X-rays pass through the film. The analysis converts the diode-to-beam-monitor ratio to absorption with a negative logarithm. It averages scans by circular polarization times field sign, subtracts each mean spectrum's pre-edge baseline, and computes the signed percentage as 100 × (μ₋ − μ₊) / max(μ₊ + μ₋). The peak magnitudes use the tetrahedral Fe feature at 708.2–709.0 eV and the Cr feature at 576.2–577.2 eV. Four Fe scans and eight Cr scans contribute per film with spectral data. The published figure tables enter only after the raw-data calculations, for comparison.

## Sources and reuse

Federico Motti et al. (2023), *Effect of periodicity on the magnetic anisotropy in spinel oxide superlattices*, Physical Review B **108**, 104426. Figures 3 and 6 give the experimental context. [Article](https://doi.org/10.1103/PhysRevB.108.104426)

Valerio Scagnoli (2023), *Effect of periodicity on the magnetic anisotropy in spinel oxide superlattices*, Zenodo, version 2. The data are licensed under CC BY 4.0. The figure in this repository was newly plotted from those measurements using the processing steps described above. Please retain the data attribution when reusing it. [Dataset](https://doi.org/10.5281/zenodo.8405790) · [License](https://creativecommons.org/licenses/by/4.0/)

## Software license

The repository owner's original software and documentation are licensed under the [PolyForm Noncommercial License 1.0.0](LICENSE). Use of that material outside the permitted purposes requires separate permission from the owner.

The SQUID and XMCD measurements and published figure tables in Scagnoli's Zenodo deposit retain their CC BY 4.0 license.
