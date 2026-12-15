# GEDI Beam Continuity Filter
[![DOI](https://zenodo.org/badge/github/1497104315.svg)](https://doi.org/10.5281/zenodo.25218456)

A lightweight Python utility to compute an along-beam **`Continuity`** metric for NASA GEDI HDF5 (`.h5`) footprints across all 8 laser beams (`BEAM0000`–`BEAM1011`), recording the number of consecutive valid shots in each unbroken track segment.

## Why Use a Continuity Filter?

Standard GEDI quality filtering relies on per-shot flags (`quality_flag == 1`, `degrade_flag == 0`, and `sensitivity >= 0.95`). While these flags remove most poor returns, **isolated valid-flagged shots frequently survive near cloud edges, thin aerosols, atmospheric haze, steep topography, or brief signal dropouts**. 

Because those stray shots sit immediately adjacent to flagged/invalid returns, they carry a higher risk of residual cloud contamination, false canopy/ground mode detection, or degraded SNR that evaded shot-level thresholding.

By measuring how many **consecutive valid shots** occur sequentially along a single laser beam:
- **Removes residual outliers:** Isolated footprints surrounded by low-quality or degraded shots receive low `Continuity` scores (e.g., `1–5`) and are easily excluded.
- **Preserves high-confidence transects:** Retaining longer continuous runs (e.g., `Continuity >= 25` or `>= 50` shots, ~1.5–3 km along-track) favors stable atmospheric and instrument conditions across the orbit pass.
- **Beam-independent & dynamic:** Continuity is evaluated strictly along each beam's native `shot_index` order and updates automatically whenever upstream parameters (`sensitivity`, `quality_flag`, `degrade_flag`) are adjusted.

## How It Works

1. **Read once (`read_gedi_h5`):** Extracts coordinates, `shot_index`, `quality_flag` (supporting L1B/L2A/L2B/L4A/L4C flag names), `degrade_flag`, and `sensitivity` for each of the 8 beams.
2. **Filter & compute (`update_continuity`):** Applies your parameter thresholds, splits each beam wherever valid `shot_index` values are non-consecutive (`diff != 1`), and writes the run length into a `Continuity` column (`0` for filtered shots).
3. **Tune thresholds fast:** Re-run `update_continuity` with different `min_sensitivity` or `min_continuity` thresholds in memory without re-reading `.h5` files from disk.

## Installation

```bash
pip install h5py numpy pandas
```

## Quick Start
```Python
from gedi_continuity import read_gedi_h5, update_continuity

# Load raw beam data once
raw_df = read_gedi_h5("your_gedi_file.h5")

# Compute Continuity at sensitivity >= 0.95 and keep runs of >= 25 consecutive shots
clean_df = update_continuity(
    raw_df,
    require_quality=True,
    require_non_degraded=True,
    min_sensitivity=0.95,
    min_continuity=25,
)

print(clean_df[["beam", "shot_index", "lat", "lon", "Continuity"]].head())
```
## Citation

If you use this software in your research, please cite it as:

> Csillik, O. (2026). *GEDI Continuity Filter* (v1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25218456

```bibtex
@software{csillik_gedi_continuity_filter_2026,
  author       = {Csillik, Ovidiu},
  title        = {GEDI Continuity Filter},
  year         = 2026,
  publisher    = {Zenodo},
  version      = {v1.0.0},
  doi          = {10.5281/zenodo.25218456},
  url          = {[https://doi.org/10.5281/zenodo.25218456](https://doi.org/10.5281/zenodo.25218456)}
}
