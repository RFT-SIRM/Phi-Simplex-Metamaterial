#!/usr/bin/env python3
"""1-D longitudinal-wave screen for the geometry-derived eight-stage buffer.

The stages use the actual radii and total length selected in hybrid_model.py.
This is a lossless rod/transfer-matrix proxy, not a 3-D wave simulation. In
particular, it predicts reflection and transmission, not irreversible absorption.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np

from hybrid_model import (
    BUFFER_LENGTH_FRACTION,
    BUFFER_STEPS,
    CORE_ALPHA,
    CORE_EDGE_M,
    E_PARENT,
    NU_PARENT,
    RHO_PARENT,
    PANEL_RADIUS_FACTOR,
)


def longitudinal_speed(E: float, nu: float, rho: float) -> float:
    """Bulk isotropic longitudinal-wave speed for the parent-material scenario."""
    factor = (1.0 - nu) / ((1.0 + nu) * (1.0 - 2.0 * nu))
    return math.sqrt(E * factor / rho)


def transfer_coefficients(
    frequency_hz: float,
    radii_m: np.ndarray,
    total_length_m: float,
    rho: float = RHO_PARENT,
    c_l: float | None = None,
) -> dict[str, float]:
    """Power reflection/transmission for stepped 1-D longitudinal rod sections.

    State is axial force / particle velocity. Characteristic impedance is
    Z_i = rho*c_L*A_i. The end media are semi-infinite rods matching the first
    and last stage areas. This intentionally omits 3-D mode conversion.
    """
    if c_l is None:
        c_l = longitudinal_speed(E_PARENT, NU_PARENT, rho)
    if frequency_hz < 0 or total_length_m <= 0 or len(radii_m) < 1:
        raise ValueError("Invalid frequency, length or stage count")
    if np.any(np.asarray(radii_m) <= 0):
        raise ValueError("All stage radii must be positive")

    areas = math.pi * np.asarray(radii_m, dtype=float) ** 2
    impedances = rho * c_l * areas
    z_left, z_right = float(impedances[0]), float(impedances[-1])
    stage_length = total_length_m / len(impedances)
    phase = 2.0 * math.pi * frequency_hz * stage_length / c_l
    cosine, sine = math.cos(phase), math.sin(phase)

    matrix = np.eye(2, dtype=np.complex128)
    for z in impedances:
        layer = np.array(
            [[cosine, 1j * z * sine], [1j * sine / z, cosine]],
            dtype=np.complex128,
        )
        matrix = matrix @ layer

    A, B = matrix[0, 0], matrix[0, 1]
    C, D = matrix[1, 0], matrix[1, 1]
    denominator = A + B / z_right + z_left * (C + D / z_right)
    transmission_amplitude = 2.0 / denominator
    reflection_amplitude = (A + B / z_right) * transmission_amplitude - 1.0
    reflected = float(abs(reflection_amplitude) ** 2)
    transmitted = float((z_left / z_right) * abs(transmission_amplitude) ** 2)
    abrupt = ((z_right - z_left) / (z_right + z_left)) ** 2
    return {
        "frequency_hz": float(frequency_hz),
        "phase_per_stage_rad": float(phase),
        "reflection_energy_fraction": reflected,
        "transmission_energy_fraction": transmitted,
        "abrupt_step_reflection_fraction": float(abrupt),
        "relative_reflection_reduction_percent": float(100.0 * (1.0 - reflected / abrupt)),
        "energy_balance_error": abs(reflected + transmitted - 1.0),
    }


def run(out_dir: Path) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    edge = CORE_EDGE_M
    core_radius = CORE_ALPHA * edge / 2.0
    panel_radius = core_radius * PANEL_RADIUS_FACTOR
    length = BUFFER_LENGTH_FRACTION * edge
    radii = np.geomspace(core_radius, panel_radius, BUFFER_STEPS)
    c_l = longitudinal_speed(E_PARENT, NU_PARENT, RHO_PARENT)
    characteristic_frequency = c_l / length

    anchor_frequencies = [
        15.639408667e6,
        50.42932742e6,
        70.635058806e6,
        100.0e6,
        180.0e6,
        characteristic_frequency,
    ]
    anchor_rows = [transfer_coefficients(f, radii, length, c_l=c_l) for f in anchor_frequencies]
    f_grid = np.geomspace(1e6, 2.0 * characteristic_frequency, 501)
    rows = [transfer_coefficients(float(f), radii, length, c_l=c_l) for f in f_grid]

    result = {
        "scope": "lossless 1-D longitudinal transfer-matrix screen of the geometry-derived stepped buffer; not a 3-D transient/shock calculation",
        "material_scenario": {
            "E_parent_GPa": E_PARENT / 1e9,
            "nu_parent": NU_PARENT,
            "rho_parent_kg_m3": RHO_PARENT,
            "longitudinal_speed_m_s": c_l,
            "status": "hypothetical parent-material scenario inherited from E-SG3 HEC example; not measured E-SG3 properties",
        },
        "geometry": {
            "core_edge_um": edge * 1e6,
            "total_buffer_length_um": length * 1e6,
            "stage_count": BUFFER_STEPS,
            "stage_length_nm": length / BUFFER_STEPS * 1e9,
            "core_radius_nm": core_radius * 1e9,
            "panel_radius_nm": panel_radius * 1e9,
            "stage_radii_nm": (radii * 1e9).tolist(),
            "area_impedance_ratio_core_to_panel": float((core_radius / panel_radius) ** 2),
            "dimensionless_frequency_q_equals_1_hz": characteristic_frequency,
        },
        "abrupt_interface_reflection_energy_fraction": anchor_rows[0]["abrupt_step_reflection_fraction"],
        "anchor_results": anchor_rows,
        "max_lossless_energy_balance_error": max(r["energy_balance_error"] for r in rows),
        "interpretation": [
            "The 8 stages are assigned the actual geometric radii used in the hybrid CAD model.",
            "At the 15–100 MHz resonator band the total buffer thickness is deeply sub-wavelength, so its 8-step grading barely changes reflection.",
            "Near q=1 the grading reduces reflection strongly, but the model is lossless: the energy is transmitted, not absorbed.",
            "A real hybrid requires 3-D elastodynamic modelling with mode conversion, junctions, damping and damage before shock-protection claims.",
        ],
    }
    (out_dir / "graded_buffer_acoustics.json").write_text(json.dumps(result, indent=2) + "\n")
    with (out_dir / "graded_buffer_acoustics.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return result


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--out-dir", type=Path, default=Path(__file__).resolve().parents[1] / "results")
    args = parser.parse_args()
    data = run(args.out_dir)
    print(json.dumps({
        "q1_frequency_MHz": data["geometry"]["dimensionless_frequency_q_equals_1_hz"] / 1e6,
        "anchors": [{
            "MHz": r["frequency_hz"] / 1e6,
            "R_step": r["reflection_energy_fraction"],
            "reduction_percent": r["relative_reflection_reduction_percent"],
            "T": r["transmission_energy_fraction"],
        } for r in data["anchor_results"]],
    }, indent=2))
