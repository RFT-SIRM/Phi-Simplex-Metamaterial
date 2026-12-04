#!/usr/bin/env python3
"""Expanded dimensionless spectral tuning study for the coupled SG3/Phi model.

This is a resonance-spectrum parameter study, not a mechanical-strength model.
It compares XYZ noncommuting links against common-Z commuting links on identical
finite graphs, mass matrices, and interface springs.
"""
from __future__ import annotations

import csv
import json
import math
import os
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from phi_simplex import model

THETAS = (0.35, 0.70, 1.10, math.pi/2, 2.10, 2.65, math.pi)
ETAS = (0.02, 0.05, 0.10, 0.20, 0.50, 1.0, 2.0)
CASES = ((1, 1), (1, 2), (1, 3), (2, 1), (2, 2))


def main():
    rows = []
    for core_m, surf_m in CASES:
        for theta in THETAS:
            for eta in ETAS:
                pair = {}
                meta = None
                for control in (False, True):
                    K, M, meta = model.build_coupled_system(
                        core_m=core_m, surf_m=surf_m, theta=theta,
                        eta=eta, control=control,
                    )
                    herm = float(np.linalg.norm(K-K.conj().T))
                    eig = model.generalized_eigenvalues(K, M)
                    pair[control] = (eig, herm)
                xyz, z = pair[False][0], pair[True][0]
                f_xyz = math.sqrt(max(float(xyz[0]), 0.0))
                f_z = math.sqrt(max(float(z[0]), 0.0))
                rows.append({
                    "core_level": core_m,
                    "surface_level": surf_m,
                    "theta_rad": theta,
                    "eta": eta,
                    "real_dof": meta["real_dof"],
                    "lambda_min_xyz": float(xyz[0]),
                    "lambda_min_common_z": float(z[0]),
                    "frequency_min_xyz": f_xyz,
                    "frequency_min_common_z": f_z,
                    "frequency_ratio_xyz_to_common_z": f_xyz/f_z if f_z else float("nan"),
                    "lambda_ratio_xyz_to_common_z": float(xyz[0]/z[0]) if z[0] else float("nan"),
                    "min_eigenvalue_xyz": float(xyz[0]),
                    "min_eigenvalue_common_z": float(z[0]),
                    "hermiticity_residual_xyz": pair[False][1],
                    "hermiticity_residual_common_z": pair[True][1],
                    "kramers_pair_error_xyz": model.kramers_pair_error(xyz),
                    "kramers_pair_error_common_z": model.kramers_pair_error(z),
                })
        print(f"completed core_m={core_m}, surf_m={surf_m}", flush=True)

    out = ROOT / "results" / "extended_spectral_sweep.csv"
    with out.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    # Summarize best and worst spectral ratios per architecture.
    summary = {"theta_grid_rad": list(THETAS), "eta_grid": list(ETAS), "cases": {}}
    for core_m, surf_m in CASES:
        group = [r for r in rows if r["core_level"] == core_m and r["surface_level"] == surf_m]
        best = max(group, key=lambda r: r["frequency_ratio_xyz_to_common_z"])
        worst = min(group, key=lambda r: r["frequency_ratio_xyz_to_common_z"])
        summary["cases"][f"core{core_m}_surface{surf_m}"] = {
            "rows": len(group),
            "max_frequency_ratio": best["frequency_ratio_xyz_to_common_z"],
            "max_ratio_theta": best["theta_rad"],
            "max_ratio_eta": best["eta"],
            "min_frequency_ratio": worst["frequency_ratio_xyz_to_common_z"],
            "min_ratio_theta": worst["theta_rad"],
            "min_ratio_eta": worst["eta"],
            "max_hermiticity_residual": max(
                max(r["hermiticity_residual_xyz"], r["hermiticity_residual_common_z"])
                for r in group
            ),
            "max_kramers_pair_error": max(
                max(r["kramers_pair_error_xyz"], r["kramers_pair_error_common_z"])
                for r in group
            ),
            "all_min_eigenvalues_nonnegative_within_1e-10": all(
                r["min_eigenvalue_xyz"] > -1e-10 and r["min_eigenvalue_common_z"] > -1e-10
                for r in group
            ),
        }
    summary["scope_note"] = (
        "Dimensionless resonator eigenfrequency comparison only. This is not a tensile, "
        "yield, fracture, fatigue, buckling, or material-strength result."
    )
    (ROOT / "results" / "extended_spectral_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )

    # Per-design heatmaps; identical colour range across all five panels.
    ratios = np.array([r["frequency_ratio_xyz_to_common_z"] for r in rows])
    vmin, vmax = float(ratios.min()), float(ratios.max())
    fig, axes = plt.subplots(2, 3, figsize=(15, 8.5), constrained_layout=True)
    for ax, (core_m, surf_m) in zip(axes.flat, CASES):
        data = np.array([
            [next(r["frequency_ratio_xyz_to_common_z"] for r in rows
                  if r["core_level"] == core_m and r["surface_level"] == surf_m
                  and r["theta_rad"] == theta and r["eta"] == eta)
             for eta in ETAS]
            for theta in THETAS
        ])
        im = ax.pcolormesh(ETAS, THETAS, data, shading="nearest", vmin=vmin, vmax=vmax)
        ax.set_xscale("log")
        ax.set_xlabel("Interface spring eta")
        ax.set_ylabel("Rotation angle theta (rad)")
        ax.set_title(f"Core SG3 level {core_m} / face SG2 level {surf_m}")
        for i, theta in enumerate(THETAS):
            for j, eta in enumerate(ETAS):
                ax.text(eta, theta, f"{data[i,j]:.3f}", ha="center", va="center", fontsize=6)
    axes.flat[-1].axis("off")
    cb = fig.colorbar(im, ax=axes.flat[:len(CASES)], shrink=0.85)
    cb.set_label("Lowest-frequency ratio: XYZ / common-Z")
    fig.suptitle("Expanded dimensionless spectral tuning map", fontsize=15)
    fig.savefig(ROOT / "figures" / "extended_spectral_heatmap.png", dpi=180)
    plt.close(fig)

    print(json.dumps(summary, indent=2), flush=True)
    print(f"wrote {out}", flush=True)


if __name__ == "__main__":
    main()
