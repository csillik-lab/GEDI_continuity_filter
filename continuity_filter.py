"""
GEDI Beam Continuity Filter
===========================
Reads NASA GEDI HDF5 (.h5) files across all 8 laser beams (BEAM0000–BEAM1011),
applies standard quality filters (quality_flag, degrade_flag, sensitivity),
and computes a "Continuity" column recording the number of consecutive valid
shots along each beam.

Separating HDF5 loading from filtering lets you adjust thresholds (such as
min_sensitivity or min_continuity) without re-reading the HDF5 file from disk.
"""

import h5py
import numpy as np
import pandas as pd


def compute_continuity(valid_mask: np.ndarray, shot_index: np.ndarray) -> np.ndarray:
    """
    Compute the consecutive valid shot run length for every shot along a single beam.

    Parameters
    ----------
    valid_mask : np.ndarray (bool)
        True where a shot passes all active quality/spatial/threshold filters.
    shot_index : np.ndarray (int)
        Original 0-based along-beam index from the HDF5 file (sorted ascending).

    Returns
    -------
    np.ndarray (int)
        Array matching `valid_mask` length where each passing shot stores the
        length of its unbroken consecutive run, and failing shots receive 0.
    """
    # Initialize all shots to 0 (invalid shots always have Continuity = 0)
    continuity = np.zeros(len(valid_mask), dtype=int)

    # Find positions within this beam that passed every filter
    pos = np.where(valid_mask)[0]
    if len(pos) == 0:
        return continuity

    # Check consecutive along-beam shot indices: any jump != 1 means at least
    # one shot was missing or filtered out, so start a new contiguous segment
    splits = np.where(np.diff(shot_index[pos]) != 1)[0] + 1

    # Assign the total segment length to every shot belonging to that segment
    for run in np.split(pos, splits):
        continuity[run] = len(run)

    return continuity


def _read_ds(grp: h5py.Group, candidates: list[str], default):
    """Return the first matching HDF5 dataset from `candidates`, or `default` if absent."""
    for name in candidates:
        if name in grp:
            return grp[name][:]
    return default


def read_gedi_h5(h5_path: str) -> pd.DataFrame:
    """
    Read all 8 GEDI beams from an HDF5 file into a single DataFrame.

    Only reads raw geometry and quality fields once so downstream filtering and
    continuity updates can be re-run rapidly in memory.
    """
    rows = []

    with h5py.File(h5_path, "r") as hf:
        # Iterate through top-level HDF5 groups and keep only GEDI laser beams
        # (4 coverage beams + 4 full-power beams: BEAM0000 .. BEAM1011)
        for beam_name, grp in hf.items():
            if not beam_name.upper().startswith("BEAM"):
                continue

            # L2A/L2B/L4A store coordinates at root (lat_lowestmode); L1B uses geolocation/*
            lat = _read_ds(grp, ["lat_lowestmode", "geolocation/latitude_bin0"], None)
            lon = _read_ds(grp, ["lon_lowestmode", "geolocation/longitude_bin0"], None)
            if lat is None or lon is None:
                continue
            n = len(lat)

            # Handle product-specific quality flag names across L1B, L2A, L2B, L4A, and L4C
            quality = _read_ds(
                grp,
                ["quality_flag", "l2b_quality_flag", "l4_quality_flag", "l4c_quality_flag"],
                np.ones(n, dtype=int),
            )

            # Degrade flag and beam sensitivity may sit at beam root or under geolocation/
            degrade = _read_ds(
                grp,
                ["degrade_flag", "geolocation/degrade_flag"],
                np.zeros(n, dtype=int),
            )
            sensitivity = _read_ds(
                grp,
                ["sensitivity", "geolocation/sensitivity"],
                np.ones(n, dtype=float),
            )

            # Store shot_index (0..n-1) so continuity tracks true along-beam adjacency
            rows.append(pd.DataFrame({
                "beam": beam_name,
                "shot_index": np.arange(n),
                "lat": lat,
                "lon": lon,
                "quality_flag": quality,
                "degrade_flag": degrade,
                "sensitivity": sensitivity,
            }))

    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def update_continuity(
    df: pd.DataFrame,
    require_quality: bool = True,
    require_non_degraded: bool = True,
    min_sensitivity: float = 0.95,
    min_continuity: int = 1,
) -> pd.DataFrame:
    """
    Apply quality/sensitivity filters and dynamically recompute `Continuity` per beam.

    Call this function whenever any parameter changes to immediately update
    the consecutive shot count recorded in `Continuity`.
    """
    if df.empty:
        return df.copy()

    # Sort chronologically/spatially along each beam before evaluating adjacency
    out = df.sort_values(["beam", "shot_index"]).copy()

    # 1. Start with basic coordinate sanity checks (exclude NaNs / fill values)
    valid_mask = (
        np.isfinite(out["lat"])
        & np.isfinite(out["lon"])
        & (np.abs(out["lat"]) <= 90)
        & (np.abs(out["lon"]) <= 180)
    )

    # 2. Apply NASA GEDI science quality flags before computing continuity runs
    if require_quality:
        valid_mask &= (out["quality_flag"] == 1)       # 1 = highest-quality return
    if require_non_degraded:
        valid_mask &= (out["degrade_flag"] == 0)       # 0 = no pointing/timing degradation
    if min_sensitivity is not None:
        valid_mask &= np.isfinite(out["sensitivity"]) & (out["sensitivity"] >= min_sensitivity)

    # 3. Recompute Continuity independently for each of the 8 beams
    #    (a valid run on BEAM0101 must never merge with BEAM0110)
    out["Continuity"] = 0
    for _, idx in out.groupby("beam", sort=False).groups.items():
        pos = out.index.get_indexer(idx)
        out.iloc[pos, out.columns.get_loc("Continuity")] = compute_continuity(
            valid_mask.iloc[pos].to_numpy(),
            out["shot_index"].iloc[pos].to_numpy(),
        )

    # 4. Optionally drop shots that fail the minimum consecutive run requirement
    if min_continuity > 1:
        return out[out["Continuity"] >= min_continuity].copy()
    return out


# ==============================================================================
# Example Usage — read HDF5 once, then adjust parameters dynamically in memory
# ==============================================================================
if __name__ == "__main__":
    # Step 1: Load all 8 beams and their raw flags/sensitivity from disk once
    raw_df = read_gedi_h5("your_gedi_file.h5")

    # Step 2: Run with sensitivity >= 0.90 (keeps all shots and records Continuity)
    df_90 = update_continuity(raw_df, min_sensitivity=0.90)

    # Step 3: Raise sensitivity to >= 0.95 — Continuity automatically shrinks
    #         where lower-sensitivity shots break previously continuous tracks
    df_95 = update_continuity(raw_df, min_sensitivity=0.95)

    # Step 4: Keep only continuous segments with at least 25 consecutive valid shots
    df_95_runs = update_continuity(
        raw_df,
        require_quality=True,
        require_non_degraded=True,
        min_sensitivity=0.95,
        min_continuity=25,
    )

    # Compare how the maximum along-beam run length changes with sensitivity
    print("Max Continuity @ sens>=0.90:", df_90["Continuity"].max())
    print("Max Continuity @ sens>=0.95:", df_95["Continuity"].max())

    # Inspect the filtered footprints and their updated Continuity column
    print(df_95_runs.head())