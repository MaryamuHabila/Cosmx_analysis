#!/usr/bin/env python3
# =============================================================================
# export_python_flightpath_coords.py
#   Writes the per-cell coordinates of the PYTHON flightpath (the one in N14/01_flightpath/flightpath_clusters.png)
#   to N14/01_flightpath/flightpath_cell_coords.csv  (columns: cell_id, x, y).
#   Celltyping_combined_datasets_Dec10.R reads that csv first, so the cell-typing flightpaths then have exactly
#   the same layout as the clustering run, only with the new names and colours.
#
# RUN (once per dataset / combination set):
#   python export_python_flightpath_coords.py "/Volumes/Untitled 2/Celltyping_Dec/Combined_TAA_minuse_sec01_combined_control_TAA_and_AAA/N14"
# THEN delete the cached R layout of that dataset before re-running the R cell typing, e.g.:
#   rm "/Volumes/Untitled 2/Celltyping_Dec/Combined_TAA_minuse_sec01_combined_control_TAA_and_AAA/CellTyping_Results/Results/00_cache/flightpath_cell_coords.csv"
# =============================================================================
import os
import pickle
import sys

import numpy as np
import pandas as pd

SEED = 42   # same SEED as the clustering script


def flightpath_layout(probs, profiles, seed):
    """Identical to flightpath_layout() in the clustering script."""
    from sklearn.manifold import MDS
    K = probs.shape[1]
    lp = np.log1p(np.maximum(profiles, 0))
    cc = np.corrcoef(lp.T) if K > 1 else np.ones((1, 1))
    dist = np.clip(1 - cc, 0, None)
    np.fill_diagonal(dist, 0)
    clustpos = MDS(n_components=2, dissimilarity="precomputed", random_state=seed, n_init=4).fit_transform(dist) \
        if K > 2 else np.array([[0, 0], [1, 0]])[:K]
    clustpos = clustpos / (np.std(clustpos) + 1e-9)
    rng = np.random.default_rng(seed)
    conf = probs.max(1)
    cellpos = probs @ clustpos + rng.normal(0, 1, (len(probs), 2)) * (0.05 + 0.25 * (1 - conf))[:, None]
    return cellpos


def main():
    if len(sys.argv) != 2:
        sys.exit('usage: python export_python_flightpath_coords.py "/path/to/<run>/N14"')
    n_dir = sys.argv[1]
    f_pkl = os.path.join(n_dir, "insitutype_unsup_results.pkl")
    f_cells = os.path.join(n_dir, "cells_cluster.csv")
    for f in (f_pkl, f_cells):
        if not os.path.exists(f):
            sys.exit(f"not found: {f}")
    with open(f_pkl, "rb") as fh:
        res = pickle.load(fh)["res"]
    cells = pd.read_csv(f_cells, usecols=["cell_id", "cluster"])
    if len(cells) != len(res["clust"]):
        sys.exit(f"cells_cluster.csv has {len(cells)} cells, the pkl {len(res['clust'])}: not the same run")
    agree = np.mean(cells.cluster.astype(str).values == np.asarray(res["clust"]).astype(str))
    if agree < 0.999:
        sys.exit(f"clusters in cells_cluster.csv and the pkl agree for only {100 * agree:.2f}% of cells: not the same run")
    pos = flightpath_layout(res["probs"], res["profiles"], SEED)
    out_dir = os.path.join(n_dir, "01_flightpath")
    os.makedirs(out_dir, exist_ok=True)
    out = os.path.join(out_dir, "flightpath_cell_coords.csv")
    pd.DataFrame(dict(cell_id=cells.cell_id.astype(str), x=pos[:, 0], y=pos[:, 1])).to_csv(out, index=False)
    print(f"{len(cells):,} cells -> {out}")


if __name__ == "__main__":
    main()
