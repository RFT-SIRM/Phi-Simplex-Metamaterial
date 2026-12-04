#!/usr/bin/env python3
"""Sandbox E-SG3 / Phi-SG2 hybrid reduced-order research model.

The source repositories are read-only inputs; this module is independent.

Physical interpretation used by the current report:
- E-SG3-T core and four SG2 structural panels: rigid-jointed Euler-Bernoulli
  beam frames with six mechanical DOFs per structural node.
- Eight-stage graded connector paths: Timoshenko beam elements including
  transverse shear; the short connectors still need 3-D solid-FEM validation.
- Phi layer: separate four-real-DOF relative resonator coordinates per SG2
  node, with the source Q+ = D + A_U SU(2) operator as the relative stiffness.
  The Phi coordinates are mass-coupled to the mechanical panels and do not
  substitute for the panel beam-frame stiffness.
- All six SG2 level-1 nodes map to the six nodes on each SG3 tetrahedral face;
  the three outer face corners are mechanically connected through buffers.

The mapping from the four real Phi coordinates to three local translations
and one face-normal generalized rotation, the 20% panel-mass allocation to
relative resonators, and the dimensionless-to-SI Phi stiffness scale are
explicit reduced-order assumptions requiring a designed resonator geometry
and calibration. This is not a validated constitutive model.
"""
from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations
from math import pi, sqrt
from pathlib import Path
import json

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh, spsolve

# Hypothetical parent-material scenario taken from the E-SG3 repo's HEC example.
E_PARENT = 300.0e9       # Pa; scenario input, not measured E-SG3 material
NU_PARENT = 0.20
RHO_PARENT = 4950.0      # kg/m^3; scenario input

CORE_LEVEL = 1
CORE_ALPHA = 0.09450     # E-SG3 level-1 exact CAD 20%-density match
CORE_EDGE_M = 3.1746031746031745e-6  # 150 nm core diameter at level 1
PANEL_RADIUS_FACTOR = 0.50             # panel strut radius / core strut radius
BUFFER_STEPS = 8
BUFFER_LENGTH_FRACTION = 0.50          # total connector length / tetra edge
THETA = np.pi
FACE_PHASE_CODE = (1, 1, 2, 2)  # robust phase-screen code at selected reduced-order setting
PHI_STIFFNESS_SCALE = 0.0003  # tuned reduced-order scaling; requires physical resonator calibration


def sg_simplex_graph(d: int, level: int):
    if d < 1 or level < 0:
        raise ValueError("d >= 1 and level >= 0 required")
    V = [tuple(1 if k == i else 0 for k in range(d + 1)) for i in range(d + 1)]
    E = {(i, j) for i in range(d + 1) for j in range(i + 1, d + 1)}
    cells = [tuple(range(d + 1))]
    for step in range(1, level + 1):
        half = 2 ** (step - 1)
        newV, index, maps = [], {}, []
        for i in range(d + 1):
            mp = {}
            for j, q in enumerate(V):
                p = tuple(q[k] + (half if k == i else 0) for k in range(d + 1))
                if p not in index:
                    index[p] = len(newV)
                    newV.append(p)
                mp[j] = index[p]
            maps.append(mp)
        newE, newcells = set(), []
        for mp in maps:
            for a, b in E:
                newE.add(tuple(sorted((mp[a], mp[b]))))
            for cell in cells:
                newcells.append(tuple(mp[v] for v in cell))
        V, E, cells = newV, newE, newcells
    return V, sorted(E), cells


def regular_tetrahedron(edge: float = 1.0) -> np.ndarray:
    return edge * np.array([
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.5, sqrt(3.0) / 2.0, 0.0],
        [0.5, sqrt(3.0) / 6.0, sqrt(2.0 / 3.0)],
    ])


def embed_barycentric(V, level: int, corners: np.ndarray) -> np.ndarray:
    return (np.asarray(V, dtype=float) / (2**level)) @ corners


def outer_corner_indices(V, d: int, level: int):
    scale = 2**level
    lookup = {v: i for i, v in enumerate(V)}
    return [lookup[tuple(scale if j == k else 0 for j in range(d + 1))]
            for k in range(d + 1)]


def xyz_axes(k: int):
    return ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))[k % 3]


def su2_rotation(axis, theta: float) -> np.ndarray:
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    pauli = (sx, sy, sz)
    return np.cos(theta / 2) * np.eye(2) - 1j * np.sin(theta / 2) * sum(
        float(axis[k]) * pauli[k] for k in range(3)
    )


def phi_qplus_complex(level: int, theta: float, phase_shift: int,
                      commuting_control: bool = False) -> np.ndarray:
    """Source-convention SG2 signless lift Q+=D+A_U, complex 2N x 2N."""
    V, E, cells = sg_simplex_graph(2, level)
    n = len(V)
    degree = np.zeros(n)
    for u, v in E:
        degree[u] += 1
        degree[v] += 1
    Q = np.zeros((2*n, 2*n), dtype=complex)
    for v in range(n):
        Q[2*v:2*v+2, 2*v:2*v+2] = degree[v] * np.eye(2)
    flux = {}
    for k, cell in enumerate(cells):
        axis = (0.0, 0.0, 1.0) if commuting_control else xyz_axes(k + phase_shift)
        flux[(cell[0], cell[1])] = su2_rotation(axis, theta)
    eye = np.eye(2, dtype=complex)
    for u, v in E:
        if (u, v) in flux:
            U = flux[(u, v)]
        elif (v, u) in flux:
            U = flux[(v, u)].conj().T
        else:
            U = eye
        Q[2*u:2*u+2, 2*v:2*v+2] = U
        Q[2*v:2*v+2, 2*u:2*u+2] = U.conj().T
    return Q


def realify_vertex_blocks(A: np.ndarray, n_vertices: int) -> np.ndarray:
    """Realify 2x2 complex vertex blocks to 4x4 real blocks per graph vertex."""
    out = np.zeros((4*n_vertices, 4*n_vertices), dtype=float)
    for u in range(n_vertices):
        for v in range(n_vertices):
            B = A[2*u:2*u+2, 2*v:2*v+2]
            R = np.block([[B.real, -B.imag], [B.imag, B.real]])
            out[4*u:4*u+4, 4*v:4*v+4] = R
    return (out + out.T) / 2


def local_frame(p1: np.ndarray, p2: np.ndarray) -> np.ndarray:
    ex = np.asarray(p2, float) - np.asarray(p1, float)
    ex /= np.linalg.norm(ex)
    reference = np.array([0.0, 0.0, 1.0])
    if abs(float(ex @ reference)) > 0.9:
        reference = np.array([0.0, 1.0, 0.0])
    ey = np.cross(reference, ex)
    ey /= np.linalg.norm(ey)
    ez = np.cross(ex, ey)
    ez /= np.linalg.norm(ez)
    return np.vstack((ex, ey, ez))


def local_eb_stiffness(E: float, nu: float, r: float, L: float) -> np.ndarray:
    """12x12 Euler-Bernoulli beam stiffness; DOFs [u,v,w,rx,ry,rz] at ends."""
    G = E / (2 * (1 + nu))
    A = pi * r*r
    I = pi * r**4 / 4
    J = pi * r**4 / 2
    K = np.zeros((12, 12), dtype=float)
    axial = E*A/L
    K[np.ix_([0, 6], [0, 6])] += axial*np.array([[1, -1], [-1, 1]])
    torsion = G*J/L
    K[np.ix_([3, 9], [3, 9])] += torsion*np.array([[1, -1], [-1, 1]])
    ids = [1, 5, 7, 11]
    K[np.ix_(ids, ids)] += E*I/L**3*np.array([
        [12, 6*L, -12, 6*L],
        [6*L, 4*L**2, -6*L, 2*L**2],
        [-12, -6*L, 12, -6*L],
        [6*L, 2*L**2, -6*L, 4*L**2],
    ])
    ids = [2, 4, 8, 10]
    K[np.ix_(ids, ids)] += E*I/L**3*np.array([
        [12, -6*L, -12, -6*L],
        [-6*L, 4*L**2, 6*L, 2*L**2],
        [-12, 6*L, 12, 6*L],
        [-6*L, 2*L**2, 6*L, 4*L**2],
    ])
    return K


def global_eb_stiffness(p1, p2, r: float, E: float, nu: float) -> np.ndarray:
    L = float(np.linalg.norm(p2-p1))
    Kl = local_eb_stiffness(E, nu, r, L)
    R = local_frame(p1, p2)
    T = np.zeros((12, 12))
    for b in range(4):
        T[3*b:3*b+3, 3*b:3*b+3] = R
    return T.T @ Kl @ T


def local_timoshenko_stiffness(E: float, nu: float, r: float, L: float) -> np.ndarray:
    """12x12 circular Timoshenko beam stiffness including transverse shear.

    This remains a reduced-order beam approximation; very short connectors still
    require 3-D solid-element verification. Cowper's circular-section shear
    correction is used instead of silently applying Euler-Bernoulli theory.
    """
    if min(E, r, L) <= 0 or not (-0.99 < nu < 0.49):
        raise ValueError("Invalid Timoshenko beam material or geometry")
    G = E / (2.0 * (1.0 + nu))
    A = pi * r*r
    I = pi * r**4 / 4.0
    J = pi * r**4 / 2.0
    kappa = 6.0 * (1.0 + nu) / (7.0 + 6.0 * nu)
    phi = 12.0 * E * I / (kappa * G * A * L*L)
    K = np.zeros((12, 12), dtype=float)
    axial = E*A/L
    K[np.ix_([0, 6], [0, 6])] += axial*np.array([[1.0, -1.0], [-1.0, 1.0]])
    torsion = G*J/L
    K[np.ix_([3, 9], [3, 9])] += torsion*np.array([[1.0, -1.0], [-1.0, 1.0]])
    kz = E*I/(L**3*(1.0+phi))*np.array([
        [12.0, 6.0*L, -12.0, 6.0*L],
        [6.0*L, (4.0+phi)*L*L, -6.0*L, (2.0-phi)*L*L],
        [-12.0, -6.0*L, 12.0, -6.0*L],
        [6.0*L, (2.0-phi)*L*L, -6.0*L, (4.0+phi)*L*L],
    ])
    K[np.ix_([1, 5, 7, 11], [1, 5, 7, 11])] += kz
    ky = E*I/(L**3*(1.0+phi))*np.array([
        [12.0, -6.0*L, -12.0, -6.0*L],
        [-6.0*L, (4.0+phi)*L*L, 6.0*L, (2.0-phi)*L*L],
        [-12.0, 6.0*L, 12.0, 6.0*L],
        [-6.0*L, (2.0-phi)*L*L, 6.0*L, (4.0+phi)*L*L],
    ])
    K[np.ix_([2, 4, 8, 10], [2, 4, 8, 10])] += ky
    return K


def global_timoshenko_stiffness(p1, p2, r: float, E: float, nu: float) -> np.ndarray:
    L = float(np.linalg.norm(p2-p1))
    Kl = local_timoshenko_stiffness(E, nu, r, L)
    R = local_frame(p1, p2)
    T = np.zeros((12, 12))
    for b in range(4):
        T[3*b:3*b+3, 3*b:3*b+3] = R
    return T.T @ Kl @ T


def assemble_core(level: int, alpha: float, edge_m: float,
                  core_mass_kg: float, E: float = E_PARENT,
                  nu: float = NU_PARENT, rho: float = RHO_PARENT):
    V, edges, _ = sg_simplex_graph(3, level)
    pts = embed_barycentric(V, level, regular_tetrahedron(edge_m))
    n = len(V)
    K = np.zeros((6*n, 6*n), dtype=float)
    member_lengths = []
    raw_node_weight = np.zeros(n)
    raw_rot_inertia = np.zeros(n)
    raw_cyl_mass = 0.0
    for a, b in edges:
        L = float(np.linalg.norm(pts[b]-pts[a]))
        r = alpha*L
        kel = global_eb_stiffness(pts[a], pts[b], r, E, nu)
        dofs = np.r_[np.arange(6*a, 6*a+6), np.arange(6*b, 6*b+6)]
        K[np.ix_(dofs, dofs)] += kel
        A = pi*r*r
        me = rho*A*L
        raw_cyl_mass += me
        raw_node_weight[a] += me/2
        raw_node_weight[b] += me/2
        # Lumped beam rotary inertia: each end receives one half of m*L^2/12.
        raw_rot_inertia[a] += me*L*L/24
        raw_rot_inertia[b] += me*L*L/24
        member_lengths.append(L)
    scale = core_mass_kg/raw_cyl_mass
    transl_mass = raw_node_weight*scale
    rot_inertia = raw_rot_inertia*scale
    Mdiag = np.zeros(6*n)
    for i in range(n):
        Mdiag[6*i:6*i+3] = transl_mass[i]
        Mdiag[6*i+3:6*i+6] = max(rot_inertia[i], transl_mass[i]*(alpha*edge_m)**2*1e-3)
    corner_ids = outer_corner_indices(V, 3, level)
    return {
        "V": V, "edges": edges, "points": pts, "K": K, "Mdiag": Mdiag,
        "corners": corner_ids, "mass": core_mass_kg, "alpha": alpha,
        "edge_lengths": member_lengths, "radius": alpha*member_lengths[0],
        "raw_cylinder_mass": raw_cyl_mass,
    }


def core_face_maps(core: dict, panel_level: int, buffer_offset_m: float):
    """Map every SG2 level-1 panel vertex exactly onto a tetra face core vertex."""
    V2, E2, cells2 = sg_simplex_graph(2, panel_level)
    core_lookup = {tuple(v): i for i, v in enumerate(core["V"])}
    tetra = regular_tetrahedron(CORE_EDGE_M)
    centroid = tetra.mean(axis=0)
    data = []
    for omit in range(4):
        face_ids = [i for i in range(4) if i != omit]
        face = tetra[face_ids]
        face_center = face.mean(axis=0)
        normal = face_center-centroid
        normal /= np.linalg.norm(normal)
        t1 = face[1]-face[0]
        t1 /= np.linalg.norm(t1)
        t2 = np.cross(normal, t1)
        t2 /= np.linalg.norm(t2)
        # Map 2D barycentric integer coordinates into the 3D core face.
        mapped_core_ids = []
        for q in V2:
            b4 = [0, 0, 0, 0]
            for j, idx in enumerate(face_ids):
                b4[idx] = q[j]
            key = tuple(b4)
            if key not in core_lookup:
                raise AssertionError(f"SG2 panel node {q} not found on SG3 face {omit}: {key}")
            mapped_core_ids.append(core_lookup[key])
        panel_points = embed_barycentric(V2, panel_level, face) + buffer_offset_m*normal
        T = np.zeros((4, 6))
        T[0, :3] = t1
        T[1, :3] = t2
        T[2, :3] = normal
        T[3, 3:] = core["radius"]*normal
        data.append({
            "omit": omit, "face_ids": face_ids, "normal": normal,
            "t1": t1, "t2": t2, "V": V2, "E": E2, "cells": cells2,
            "core_ids": mapped_core_ids, "port_nodes": outer_corner_indices(V2, 2, panel_level),
            "panel_points": panel_points, "T": T,
        })
    return data


def build_cad_geometry(alpha_core: float, panel_radius_factor: float = PANEL_RADIUS_FACTOR,
                       buffer_steps: int = BUFFER_STEPS,
                       buffer_length_fraction: float = BUFFER_LENGTH_FRACTION,
                       edge_unit: float = 1.0,
                       export_dir: Path | None = None,
                       export_stem: str = "e_sg3_phi_hybrid"):

    """Use CadQuery to calculate exact B-rep union volumes for the model geometry."""
    import cadquery as cq
    V3, E3, _ = sg_simplex_graph(3, CORE_LEVEL)
    tetra = regular_tetrahedron(edge_unit)
    P3 = embed_barycentric(V3, CORE_LEVEL, tetra)
    core_r = alpha_core*edge_unit/(2**CORE_LEVEL)
    core_solids = []
    for a, b in E3:
        p1, p2 = P3[a], P3[b]
        vec = p2-p1
        L = float(np.linalg.norm(vec))
        core_solids.append(cq.Solid.makeCylinder(core_r, L, cq.Vector(*p1), cq.Vector(*(vec/L))))
    for p in P3:
        core_solids.append(cq.Solid.makeSphere(core_r, cq.Vector(*p), angleDegrees1=-90, angleDegrees2=90))
    core_network = core_solids[0].fuse(*core_solids[1:])

    # Regular tetrahedron envelope from four planar triangular faces.
    faces = []
    for ids in combinations(range(4), 3):
        poly = [cq.Vector(*tetra[i]) for i in ids]
        poly.append(poly[0])
        wire = cq.Wire.makePolygon(poly)
        faces.append(cq.Face.makeFromWires(wire))
    envelope = cq.Solid.makeSolid(cq.Shell.makeShell(faces))
    core_solid = core_network.intersect(envelope)
    core_volume = float(core_solid.Volume())

    face_maps = core_face_maps_for_unit(V3, tetra, edge_unit,
                                        buffer_length_fraction*edge_unit)
    panel_r = core_r*panel_radius_factor
    panel_shapes = []
    connector_shapes = []
    buffer_volume_sum = 0.0
    for face in face_maps:
        pts = face["panel_points"]
        E2 = face["E"]
        panel_parts = []
        for a, b in E2:
            p1, p2 = pts[a], pts[b]
            vec = p2-p1
            L = float(np.linalg.norm(vec))
            panel_parts.append(cq.Solid.makeCylinder(panel_r, L, cq.Vector(*p1), cq.Vector(*(vec/L))))
        for p in pts:
            panel_parts.append(cq.Solid.makeSphere(panel_r, cq.Vector(*p), angleDegrees1=-90, angleDegrees2=90))
        panel_shapes.append(panel_parts[0].fuse(*panel_parts[1:]))

        D = buffer_length_fraction*edge_unit
        segL = D/buffer_steps
        radii = np.geomspace(core_r, panel_r, buffer_steps)
        for node_idx in face["port_nodes"]:
            core_idx = face["core_ids"][node_idx]
            start = P3[core_idx]
            direction = face["normal"]
            parts = []
            for j in range(buffer_steps):
                # CAD chain is constructed core-to-panel; radius steps down.
                r0 = radii[j]
                p0 = start + j*segL*direction
                parts.append(cq.Solid.makeCylinder(r0, segL, cq.Vector(*p0), cq.Vector(*direction)))
                buffer_volume_sum += pi*r0*r0*segL
            connector_shapes.append(parts[0].fuse(*parts[1:]))

    panel_union = panel_shapes[0].fuse(*panel_shapes[1:])
    panel_volume = float(panel_union.Volume())
    all_shapes = [core_solid, panel_union] + connector_shapes
    hybrid_solid = all_shapes[0].fuse(*all_shapes[1:])
    hybrid_volume = float(hybrid_solid.Volume())
    result = {
        "core_volume": core_volume,
        "panel_union_volume": panel_volume,
        "buffer_sum_cylinder_volume": buffer_volume_sum,
        "hybrid_union_volume": hybrid_volume,
        "core_solid_valid": bool(core_solid.isValid()),
        "panel_union_valid": bool(panel_union.isValid()),
        "hybrid_union_valid": bool(hybrid_solid.isValid()),
        "hybrid_solid_count": len(hybrid_solid.Solids()),
        "tetra_volume": sqrt(2)/12*edge_unit**3,
        "edge_unit": edge_unit,
        "edge_unit_interpretation": "CAD coordinate length in millimetres when exported as STEP/STL",
    }
    if export_dir is not None:
        import trimesh
        export_dir = Path(export_dir)
        export_dir.mkdir(parents=True, exist_ok=True)
        step_path = export_dir / f"{export_stem}.step"
        stl_path = export_dir / f"{export_stem}.stl"
        # A small, scale-aware absolute tessellation tolerance is used for the
        # micron-scale STEP geometry, which is exported with millimetre units.
        cq.exporters.export(hybrid_solid, str(step_path), exportType="STEP", unit="MM")
        cq.exporters.export(
            hybrid_solid, str(stl_path), exportType="STL", unit="MM",
            tolerance=max(edge_unit * 1e-4, 1e-8), angularTolerance=0.05,
        )
        step_roundtrip = cq.importers.importStep(str(step_path)).val()
        mesh = trimesh.load(stl_path, force="mesh")
        step_error = abs(float(step_roundtrip.Volume()) - hybrid_volume) / hybrid_volume
        stl_error = abs(abs(float(mesh.volume)) - hybrid_volume) / hybrid_volume
        result["cad_export"] = {
            "step_file": step_path.name,
            "stl_file": stl_path.name,
            "step_bytes": step_path.stat().st_size,
            "stl_bytes": stl_path.stat().st_size,
            "step_roundtrip_relative_volume_error": step_error,
            "stl_mesh_relative_volume_error": stl_error,
            "stl_watertight": bool(mesh.is_watertight),
            "stl_vertices": int(len(mesh.vertices)),
            "stl_faces": int(len(mesh.faces)),
            "step_reimport_valid": bool(step_roundtrip.isValid()),
        }
        if not result["cad_export"]["step_reimport_valid"] or step_error > 1e-3:
            raise ArithmeticError(f"STEP CAD export round-trip verification failed: {result['cad_export']}")
        if not result["cad_export"]["stl_watertight"]:
            result["cad_export"]["stl_status"] = "non-watertight tessellation; visualization only, not for manufacturing or printing"
        else:
            result["cad_export"]["stl_status"] = "watertight reference tessellation"
        bbox = hybrid_solid.BoundingBox()
        result["hybrid_bounding_box"] = {
            "x_length": float(bbox.xlen),
            "y_length": float(bbox.ylen),
            "z_length": float(bbox.zlen),
            "bounding_box_volume": float(bbox.xlen*bbox.ylen*bbox.zlen),
            "material_fraction_of_axis_aligned_bounding_box": float(hybrid_volume/(bbox.xlen*bbox.ylen*bbox.zlen)),
        }
    return result


def core_face_maps_for_unit(V3, tetra, edge_unit, offset):
    V2, E2, cells2 = sg_simplex_graph(2, 1)
    lookup = {tuple(v):i for i,v in enumerate(V3)}
    cent = tetra.mean(axis=0)
    out=[]
    for omit in range(4):
        ids=[i for i in range(4) if i!=omit]
        face=tetra[ids]
        n=face.mean(axis=0)-cent
        n/=np.linalg.norm(n)
        mapped=[]
        for q in V2:
            b4=[0,0,0,0]
            for j,idx in enumerate(ids): b4[idx]=q[j]
            key=tuple(b4)
            if key not in lookup: raise AssertionError(f"face map missing {key}")
            mapped.append(lookup[key])
        points=embed_barycentric(V2,1,face)+offset*n
        out.append({"omit":omit,"E":E2,"core_ids":mapped,"port_nodes":outer_corner_indices(V2,2,1),"panel_points":points,"normal":n})
    return out


def cad_core_volume(alpha: float, edge_unit: float = 1.0) -> float:
    """Core-only B-rep union volume; used for exact CAD mass matching."""
    import cadquery as cq
    V3, E3, _ = sg_simplex_graph(3, CORE_LEVEL)
    tetra = regular_tetrahedron(edge_unit)
    P3 = embed_barycentric(V3, CORE_LEVEL, tetra)
    radius = alpha*edge_unit/(2**CORE_LEVEL)
    parts=[]
    for a,b in E3:
        p1,p2=P3[a],P3[b]
        vec=p2-p1; L=float(np.linalg.norm(vec))
        parts.append(cq.Solid.makeCylinder(radius,L,cq.Vector(*p1),cq.Vector(*(vec/L))))
    for point in P3:
        parts.append(cq.Solid.makeSphere(radius,cq.Vector(*point),angleDegrees1=-90,angleDegrees2=90))
    network=parts[0].fuse(*parts[1:])
    faces=[]
    for ids in combinations(range(4),3):
        poly=[cq.Vector(*tetra[i]) for i in ids]; poly.append(poly[0])
        faces.append(cq.Face.makeFromWires(cq.Wire.makePolygon(poly)))
    envelope=cq.Solid.makeSolid(cq.Shell.makeShell(faces))
    return float(network.intersect(envelope).Volume())


def solve_equal_mass_alpha(target_volume: float, low: float = CORE_ALPHA,
                            high: float = 0.32, tolerance: float = 2e-5):
    """Bisection on CAD-union core volume to match total hybrid material volume."""
    vlo = cad_core_volume(low)
    vhi = cad_core_volume(high)
    if not (vlo <= target_volume <= vhi):
        raise ValueError(f"No core-only equal-mass alpha in [{low},{high}]: target={target_volume}, bracket=({vlo},{vhi})")
    history=[]
    for _ in range(18):
        mid=(low+high)/2
        vm=cad_core_volume(mid)
        history.append({"alpha":mid,"relative_density":vm/(sqrt(2)/12)})
        if abs(vm-target_volume)/target_volume < tolerance:
            return mid, vm, history
        if vm < target_volume: low=mid
        else: high=mid
    mid=(low+high)/2
    return mid,cad_core_volume(mid),history


def core_mass_from_volume(volume_unit: float, edge_m: float) -> float:
    scale = edge_m**3  # geometry unit edge is 1
    return RHO_PARENT * volume_unit * scale


def add_block(K: sp.lil_matrix, rows, cols, block: np.ndarray):
    for i, ri in enumerate(rows):
        for j, cj in enumerate(cols):
            value = block[i, j]
            if value != 0:
                K[ri, cj] += value


def add_pair_spring(K: sp.lil_matrix, a_indices, b_indices, T_a: np.ndarray,
                    T_b: np.ndarray, block: np.ndarray):
    """Add 1/2 (T_a q_a - T_b q_b)^T block (..) to sparse K."""
    aa = T_a.T @ block @ T_a
    bb = T_b.T @ block @ T_b
    ab = -T_a.T @ block @ T_b
    add_block(K, a_indices, a_indices, aa)
    add_block(K, b_indices, b_indices, bb)
    add_block(K, a_indices, b_indices, ab)
    add_block(K, b_indices, a_indices, ab.T)


def build_hybrid_system(core_alpha: float, cad: dict, commuting_control: bool = False,
                        theta: float = THETA, phases=FACE_PHASE_CODE):
    """Assemble physical-unit hybrid K/M with the source Phi three-port face interfaces."""
    edge_m = CORE_EDGE_M
    V3, E3, _ = sg_simplex_graph(3, CORE_LEVEL)
    tetra = regular_tetrahedron(edge_m)
    P3 = embed_barycentric(V3, CORE_LEVEL, tetra)
    core_mass = RHO_PARENT * cad["core_volume"] * edge_m**3
    core = assemble_core(CORE_LEVEL, core_alpha, edge_m, core_mass)
    faces = core_face_maps(core, 1, BUFFER_LENGTH_FRACTION*edge_m)
    ncore = len(V3)
    n_panel = 6
    n_panels = 4
    n_connectors = 12
    nbuf_each = BUFFER_STEPS-1
    ncore_dof = 6*ncore
    npanel_dof = n_panels*n_panel*4
    nbuf_dof = n_connectors*nbuf_each*4
    N = ncore_dof + npanel_dof + nbuf_dof
    K = sp.lil_matrix((N,N), dtype=float)
    Mdiag = np.zeros(N)
    K[:ncore_dof,:ncore_dof] = core["K"]
    Mdiag[:ncore_dof] = core["Mdiag"]

    r_core = core["radius"]
    r_panel = PANEL_RADIUS_FACTOR*r_core
    panel_edge = edge_m/2
    A_panel = pi*r_panel**2
    k_panel = E_PARENT*A_panel/panel_edge
    # Geometry mass allocation: panel volume from B-rep union, evenly apportioned
    # across four congruent panels; node weights follow half incident bar mass.
    panel_mass_total = RHO_PARENT * cad["panel_union_volume"] * edge_m**3
    panel_mass_each = panel_mass_total/4
    V2,E2,cells2 = sg_simplex_graph(2,1)
    p_degree_weight = np.zeros(n_panel)
    p_rot_weight = np.zeros(n_panel)
    raw_bar_mass = 0.0
    for a,b in E2:
        L=float(np.linalg.norm(embed_barycentric(V2,1,np.array([[0,0,0],[1,0,0],[.5,sqrt(3)/2,0]]))[a]-embed_barycentric(V2,1,np.array([[0,0,0],[1,0,0],[.5,sqrt(3)/2,0]]))[b]))*edge_m
        me=RHO_PARENT*A_panel*L
        raw_bar_mass+=me
        p_degree_weight[a]+=me/2; p_degree_weight[b]+=me/2
        p_rot_weight[a]+=0.5*me*r_panel**2/2
        p_rot_weight[b]+=0.5*me*r_panel**2/2
    p_scale=panel_mass_each/raw_bar_mass
    p_node_mass=p_degree_weight*p_scale
    p_node_rot=p_rot_weight*p_scale

    # Connector material mass is the exact hybrid B-rep remainder after core/panels.
    hybrid_mass = RHO_PARENT * cad["hybrid_union_volume"] * edge_m**3
    buffer_mass_total = hybrid_mass-core_mass-panel_mass_total
    if buffer_mass_total <= 0:
        raise ValueError("CAD hybrid union has no positive buffer mass remainder")
    segL=BUFFER_LENGTH_FRACTION*edge_m/BUFFER_STEPS
    radii=np.geomspace(r_panel,r_core,BUFFER_STEPS)
    raw_buffer_mass=0.0
    raw_buffer_rot=0.0
    seg_mass=[]
    for r in radii:
        ms=RHO_PARENT*pi*r*r*segL
        seg_mass.append(ms); raw_buffer_mass+=ms
        raw_buffer_rot += 0.5*ms*r*r
    buffer_mass_scale=buffer_mass_total/(n_connectors*raw_buffer_mass)
    seg_mass=np.asarray(seg_mass)*buffer_mass_scale
    seg_rot=np.asarray([0.5*RHO_PARENT*pi*r**4*segL for r in radii])*buffer_mass_scale

    # Allocate face panel graph operators and mass.
    panel_starts=[]
    panel_axis_info=[]
    for face_idx, face in enumerate(faces):
        pstart=ncore_dof+face_idx*n_panel*4
        panel_starts.append(pstart)
        Q=phi_qplus_complex(1,theta,phases[face_idx],commuting_control)
        Qr=realify_vertex_blocks(Q,n_panel)
        if np.linalg.norm(Qr-Qr.T)>1e-9:
            raise AssertionError("realified Phi panel operator is not symmetric")
        ev=np.linalg.eigvalsh(Qr)
        if ev[0] < -1e-9:
            raise AssertionError(f"Phi Q+ panel is not PSD: {ev[0]}")
        K[pstart:pstart+4*n_panel,pstart:pstart+4*n_panel] = k_panel*Qr
        for v in range(n_panel):
            base=pstart+4*v
            Mdiag[base:base+3]=p_node_mass[v]
            Mdiag[base+3]=max(p_node_rot[v]/(r_core**2), p_node_mass[v]*1e-5)
        panel_axis_info.append({"face":face_idx,"Qplus_min_eigenvalue":float(ev[0]),"Qplus_max_eigenvalue":float(ev[-1])})

    # 12 connectors (3 per face), each with 8 graded segments and 7 internal 4-DOF nodes.
    buffer_cursor=ncore_dof+npanel_dof
    connector_metadata=[]
    connector_index=0
    for face_idx, face in enumerate(faces):
        pstart=panel_starts[face_idx]
        for panel_node in face["port_nodes"]:
            core_node=face["core_ids"][panel_node]
            internal_indices=[]
            for j in range(nbuf_each):
                base=buffer_cursor+connector_index*nbuf_each*4+j*4
                internal_indices.extend(range(base,base+4))
            # M for seven internal points: half adjacent segment mass/inertia.
            for j in range(nbuf_each):
                idx=internal_indices[4*j]
                left=j
                right=j+1
                mt=0.5*seg_mass[left]+0.5*seg_mass[right]
                it=0.5*seg_rot[left]+0.5*seg_rot[right]
                Mdiag[idx:idx+3]=mt
                Mdiag[idx+3]=max(it/(r_core**2),mt*1e-5)
            panel_indices=list(range(pstart+4*panel_node,pstart+4*panel_node+4))
            core_indices=list(range(6*core_node,6*core_node+6))
            # Core port -> panel local state: two tangential translations, normal
            # translation, and face-normal rotation scaled by the core radius.
            Tcore=face["T"]
            # Endpoint list from panel to core through seven internal nodes.
            endpoints=[(panel_indices,np.eye(4))]
            endpoints += [(internal_indices[4*j:4*j+4],np.eye(4)) for j in range(nbuf_each)]
            endpoints += [(core_indices,Tcore)]
            for j in range(BUFFER_STEPS):
                rj=radii[j]  # chain runs from thin panel end to thick core end
                A=pi*rj*rj; I=pi*rj**4/4; J=pi*rj**4/2
                G=E_PARENT/(2*(1+NU_PARENT))
                kt=12*E_PARENT*I/(segL**3)
                kn=E_PARENT*A/segL
                kr=G*J/(segL*r_core**2)
                Kseg=np.diag([kt,kt,kn,kr])
                ia,Ta=endpoints[j]
                ib,Tb=endpoints[j+1]
                add_pair_spring(K,ia,ib,Ta,Tb,Kseg)
            connector_metadata.append({"face":face_idx,"panel_node":panel_node,"core_node":core_node})
            connector_index += 1

    if not np.all(Mdiag>0):
        bad=np.where(Mdiag<=0)[0][:10].tolist()
        raise ArithmeticError(f"non-positive lumped mass entries: {bad}")
    return {
        "K":K.tocsr(),"Mdiag":Mdiag,"core":core,"faces":faces,
        "core_dofs":ncore_dof,"panel_dofs":npanel_dof,"buffer_dofs":nbuf_dof,
        "total_dofs":N,"core_mass_kg":core_mass,"panel_mass_kg":panel_mass_total,
        "buffer_mass_kg":buffer_mass_total,"total_mass_kg":hybrid_mass,
        "r_core_m":r_core,"r_panel_m":r_panel,"k_panel_N_m":k_panel,
        "panel_axes":panel_axis_info,"connectors":connector_metadata,
        "commuting_control":commuting_control,"theta_rad":theta,"phase_code":phases,
    }


def strain_map(points: np.ndarray, corner_ids: list[int]) -> np.ndarray:
    mapping=np.zeros((24,6))
    for li,vid in enumerate(corner_ids):
        x,y,z=points[vid]
        mapping[6*li:6*li+3,:]=[
            [x,0,0,0,z/2,y/2],
            [0,y,0,z/2,0,x/2],
            [0,0,z,y/2,x/2,0],
        ]
    return mapping


def effective_stiffness(K: sp.csr_matrix, core: dict) -> dict:
    corners=core["corners"]
    boundary=np.array([6*v+d for v in corners for d in range(6)],dtype=int)
    allidx=np.arange(K.shape[0])
    mask=np.ones(K.shape[0],dtype=bool); mask[boundary]=False
    internal=allidx[mask]
    Kbb=K[boundary,:][:,boundary].toarray()
    Kib=K[internal,:][:,boundary].tocsr()
    Kii=K[internal,:][:,internal].tocsc()
    Kbi=K[boundary,:][:,internal].tocsr()
    X=sp.linalg.spsolve(Kii,Kib.toarray())
    Kcond=Kbb-Kbi@X
    Kcond=(Kcond+Kcond.T)/2
    A=strain_map(core["points"],corners)
    Vtet=sqrt(2)/12*CORE_EDGE_M**3
    C=A.T@Kcond@A/Vtet
    C=(C+C.T)/2
    compliance=np.linalg.inv(C)
    Eeff=[1/compliance[i,i] for i in range(3)]
    return {"C_over_E_parent":(C/E_PARENT).tolist(),"Eeff_xyz_Pa":Eeff,
            "Eeff_over_Eparent_xyz":[x/E_PARENT for x in Eeff],
            "Ex_Pa":Eeff[0],"internal_condensed_dofs":len(internal)}


def modal_frequencies(K: sp.csr_matrix, Mdiag: np.ndarray,
                      fixed_dofs: np.ndarray, k: int = 24):
    allidx=np.arange(K.shape[0])
    mask=np.ones(K.shape[0],dtype=bool); mask[fixed_dofs]=False
    free=allidx[mask]
    Kf=K[free,:][:,free].tocsc()
    Mf=sp.diags(Mdiag[free],format="csc")
    kval=min(k,Kf.shape[0]-2)
    vals=eigsh(Kf,k=kval,M=Mf,sigma=0.0,which="LM",return_eigenvectors=False,tol=1e-8)
    vals=np.sort(np.maximum(vals,0))
    freqs=np.sqrt(vals)/(2*np.pi)
    return freqs,free,Kf,Mf


def response_sweep(model: dict, input_dofs: np.ndarray, input_weights: np.ndarray,
                   output_dofs: np.ndarray, output_weights: np.ndarray, fixed_dofs: np.ndarray,
                   f_grid: np.ndarray, zeta: float=0.02):
    freqs,free,Kf,Mf=modal_frequencies(model["K"],model["Mdiag"],fixed_dofs,k=24)
    Mdiag=model["Mdiag"][free]
    # Rayleigh coefficients give the requested damping ratio at the first and
    # 20th retained modes; this is a declared numerical damping scenario.
    w1=2*np.pi*freqs[0]; wn=2*np.pi*freqs[min(19,len(freqs)-1)]
    ar=2*zeta*w1*wn/(w1+wn)
    br=2*zeta/(w1+wn)
    C=ar*Mf+br*Kf
    mapidx={int(d):i for i,d in enumerate(free)}
    F=np.zeros(len(free),dtype=complex)
    for d,val in zip(input_dofs,input_weights):
        if int(d) in mapidx: F[mapidx[int(d)]]=val
    outvec=np.zeros(len(free),dtype=float)
    for d,val in zip(output_dofs,output_weights):
        if int(d) in mapidx: outvec[mapidx[int(d)]]=val
    if not np.any(F): raise ValueError("input dof is constrained")
    if not np.any(outvec): raise ValueError("output dof is constrained")
    I=sp.eye(len(free),format="csc")
    transfer=[]
    for f in f_grid:
        w=2*np.pi*f
        A=Kf-(w*w)*Mf+1j*w*C
        x=spsolve(A,F)
        transfer.append(abs(np.dot(outvec,x)))
    return {"frequencies_hz":freqs.tolist(),"transfer_abs_m_per_N":transfer,
            "rayleigh_alpha_per_s":ar,"rayleigh_beta_s":br,"free_dofs":len(free)}


def dynamic_inputs(model: dict):
    # Excitation: normal force at panel 0 corner 0. Readout: displacement of
    # the opposite SG3 tetrahedron apex along that same face normal.
    # Face opposite core vertex 3; excitation is applied at its panel corner 0.
    face_idx=3
    face=model["faces"][face_idx]
    panel_start=model["core_dofs"]+face_idx*6*4
    input_dofs=np.array([panel_start+4*0+2])
    input_weights=np.array([1.0])
    core=model["core"]
    opp=core["corners"][3]
    output_dofs=np.array([6*opp,6*opp+1,6*opp+2])
    output_weights=face["normal"].copy()
    fixed=np.array([6*core["corners"][1]+d for d in range(6)],dtype=int)
    return input_dofs,input_weights,output_dofs,output_weights,fixed


def core_only_inputs(core_model: dict, face_normal: np.ndarray):
    # Same boundary excitation location on the core itself for the uniform-core control.
    core=core_model["core"]
    face0=core_face_maps(core,1,BUFFER_LENGTH_FRACTION*CORE_EDGE_M)[0]
    node_in=face0["core_ids"][0]
    node_out=core["corners"][3]
    input_dofs=np.array([6*node_in,6*node_in+1,6*node_in+2])
    input_weights=face_normal.copy()
    output_dofs=np.array([6*node_out,6*node_out+1,6*node_out+2])
    fixed=np.array([6*core["corners"][1]+d for d in range(6)],dtype=int)
    return input_dofs,input_weights,output_dofs,face_normal.copy(),fixed


def response_sweep_core(model: dict, face_normal: np.ndarray, f_grid: np.ndarray,
                        zeta: float=0.02):
    freqs,free,Kf,Mf=modal_frequencies(model["K"],model["Mdiag"],
                                       np.array([6*model["core"]["corners"][1]+d for d in range(6)]),k=24)
    w1=2*np.pi*freqs[0]; wn=2*np.pi*freqs[min(19,len(freqs)-1)]
    ar=2*zeta*w1*wn/(w1+wn); br=2*zeta/(w1+wn)
    C=ar*Mf+br*Kf
    face=core_face_maps(model["core"],1,BUFFER_LENGTH_FRACTION*CORE_EDGE_M)[3]
    ni=face["core_ids"][face["port_nodes"][0]]; no=model["core"]["corners"][3]
    mapidx={int(d):i for i,d in enumerate(free)}
    F=np.zeros(len(free),dtype=complex)
    for j,d in enumerate([6*ni,6*ni+1,6*ni+2]):
        if d in mapidx: F[mapidx[d]]=face_normal[j]
    outvec=np.zeros(len(free))
    for j,d in enumerate([6*no,6*no+1,6*no+2]):
        if d in mapidx: outvec[mapidx[d]]=face_normal[j]
    transfer=[]
    for f in f_grid:
        w=2*np.pi*f
        x=spsolve(Kf-w*w*Mf+1j*w*C,F)
        transfer.append(abs(np.dot(outvec,x)))
    return {"frequencies_hz":freqs.tolist(),"transfer_abs_m_per_N":transfer,
            "rayleigh_alpha_per_s":ar,"rayleigh_beta_s":br,"free_dofs":len(free)}


def run_case(commuting_control: bool, alpha_core: float, cad: dict,
             f_grid: np.ndarray, theta: float=THETA, phases=FACE_PHASE_CODE):
    model=build_hybrid_system(alpha_core,cad,commuting_control,theta,phases)
    eff=effective_stiffness(model["K"],model["core"])
    in_d,in_w,out_d,out_w,fixed=dynamic_inputs(model)
    dyn=response_sweep(model,in_d,in_w,out_d,out_w,fixed,f_grid)
    return model,eff,dyn


def make_summary(cad: dict, alpha_equal: float, alpha_equal_volume: float,
                 base_core_cad: dict, model_xyz: dict, eff_xyz: dict, dyn_xyz: dict,
                 model_z: dict, eff_z: dict, dyn_z: dict, eq_core: dict,
                 eff_eq: dict, dyn_eq: dict, f_grid: np.ndarray) -> dict:
    tx=np.asarray(dyn_xyz["transfer_abs_m_per_N"])
    tz=np.asarray(dyn_z["transfer_abs_m_per_N"])
    teq=np.asarray(dyn_eq["transfer_abs_m_per_N"])
    ratio=tx/np.maximum(teq,1e-300)
    ratio_z=tz/np.maximum(teq,1e-300)
    suppression=1-ratio
    db=-20*np.log10(np.maximum(ratio,1e-300))
    best=int(np.argmax(db))
    # Band average uses log-spaced samples and reports median/percentiles.
    return {
      "scope":"reduced-order harmonic screening; not shock, ballistic or material qualification",
      "source_repositories":{
        "E_SG3":"RFT-SIRM/Evgeny-SG3-Nanomaterial",
        "Phi":"RFT-SIRM/Phi-Simplex-Metamaterial"
      },
      "scenario":{
        "core_level":CORE_LEVEL,"panel_level":1,"edge_length_um":CORE_EDGE_M*1e6,
        "parent_E_GPa":E_PARENT/1e9,"parent_nu":NU_PARENT,"parent_density_g_cm3":RHO_PARENT/1000,
        "core_alpha_r_over_member_length":CORE_ALPHA,
        "panel_radius_factor":PANEL_RADIUS_FACTOR,
        "buffer_steps":BUFFER_STEPS,"buffer_length_fraction_of_core_edge":BUFFER_LENGTH_FRACTION,
        "buffer_length_um":BUFFER_LENGTH_FRACTION*CORE_EDGE_M*1e6,
        "SU2_theta_rad":THETA,"face_phase_code":"".join(map(str,FACE_PHASE_CODE)),
        "damping_ratio_scenario":0.02,
        "resonator_mass_fraction_of_panel":RESONATOR_MASS_FRACTION,
      },
      "geometry_mass":{
        "core_relative_density":base_core_cad["core_volume"]/base_core_cad["tetra_volume"],
        "hybrid_union_volume_over_core_tetra_volume":cad["hybrid_union_volume"]/cad["tetra_volume"],
        "hybrid_relative_solid_volume_in_core_envelope":cad["hybrid_union_volume"]/cad["tetra_volume"],
        "hybrid_mass_pg":model_xyz["total_mass_kg"]*1e15,
        "core_mass_pg":model_xyz["core_mass_kg"]*1e15,
        "four_panel_mass_pg":model_xyz["panel_mass_kg"]*1e15,
        "graded_buffer_mass_pg":model_xyz["buffer_mass_kg"]*1e15,
        "equal_mass_core_alpha":alpha_equal,
        "equal_mass_core_relative_density":alpha_equal_volume/cad["tetra_volume"],
        "mass_match_relative_error":(alpha_equal_volume-cad["hybrid_union_volume"])/cad["hybrid_union_volume"],
        "core_only_base_mass_pg":model_xyz["core_mass_kg"]*1e15,
      },
      "static_stiffness":{
        "unreinforced_E_SG3_20pct_core_Ex_over_parent_E":None,
        "equal_mass_uniform_core_Ex_GPa":eff_eq["Ex_Pa"]/1e9,
        "hybrid_noncommuting_Ex_GPa":eff_xyz["Ex_Pa"]/1e9,
        "hybrid_commuting_control_Ex_GPa":eff_z["Ex_Pa"]/1e9,
        "hybrid_to_equal_mass_core_Ex_ratio":eff_xyz["Ex_Pa"]/eff_eq["Ex_Pa"],
        "hybrid_to_equal_mass_core_Ex_percent":100*(eff_xyz["Ex_Pa"]/eff_eq["Ex_Pa"]-1),
        "normalization":"finite-cell stiffness normalized by original core tetrahedron volume; not periodic homogenization",
      },
      "dynamic_transmission":{
        "frequency_grid_hz":[float(f_grid[0]),float(f_grid[-1]),len(f_grid)],
        "reference":"equal-total-mass uniform E-SG3-T core; same material and support boundary condition",
        "excitation":"1 N harmonic normal force at one outer SG2 panel corner (or corresponding E-SG3 core corner for the control)",
        "response":"normal displacement at the opposite E-SG3 tetrahedron corner",
        "hybrid_vs_equal_mass_core_median_suppression_percent":100*(1-float(np.median(ratio))),
        "hybrid_vs_equal_mass_core_mean_suppression_percent":100*(1-float(np.mean(ratio))),
        "hybrid_vs_equal_mass_core_p10_suppression_percent":100*(1-float(np.quantile(ratio,0.9))),
        "hybrid_vs_equal_mass_core_p90_suppression_percent":100*(1-float(np.quantile(ratio,0.1))),
        "best_suppression_percent":100*float(suppression[best]),
        "best_suppression_db":float(db[best]),
        "best_frequency_hz":float(f_grid[best]),
        "frequency_points_with_at_least_3db_suppression":int(np.sum(db>=3.0)),
        "total_frequency_points":len(f_grid),
        "noncommuting_vs_commuting_median_suppression_percent":100*(1-float(np.median(tx/np.maximum(tz,1e-300)))),
        "note":"Harmonic transfer screening only. No transient shock pulse, nonlinear contact, damage, fracture, or measured material attenuation is included.",
      },
      "modal_frequencies_hz":{
        "equal_mass_core_first_12":dyn_eq["frequencies_hz"][:12],
        "hybrid_noncommuting_first_12":dyn_xyz["frequencies_hz"][:12],
        "hybrid_commuting_first_12":dyn_z["frequencies_hz"][:12],
      },
      "numerical_checks":{
        "hybrid_noncommuting_K_symmetry_residual":float(sp.linalg.norm(model_xyz["K"]-model_xyz["K"].T)),
        "hybrid_commuting_K_symmetry_residual":float(sp.linalg.norm(model_z["K"]-model_z["K"].T)),
        "positive_lumped_mass_entries":bool(np.all(model_xyz["Mdiag"]>0)),
        "panel_Qplus_min_eigenvalues":[x["Qplus_min_eigenvalue"] for x in model_xyz["panel_axes"]],
      },
      "interpretation":"Positive suppression means lower harmonic transfer mobility into the core than the equal-mass uniform E-SG3-T control. Values may be negative at resonant peaks; no universal attenuation is implied.",
    }


def main(out_dir: Path | None = None):
    import csv
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    root = Path(out_dir or Path(__file__).resolve().parents[1])
    results_dir=root/"results"; figures_dir=root/"figures"
    results_dir.mkdir(parents=True,exist_ok=True); figures_dir.mkdir(parents=True,exist_ok=True)

    # 1) Exact CAD union for the level-1 core + four offset SG2 panels + 12
    # eight-step tapered connectors. Geometry is in normalized unit-edge units.
    print("[1/6] Build hybrid B-rep and measure material volume",flush=True)
    cad=build_cad_geometry(CORE_ALPHA)
    base_core_density=cad["core_volume"]/cad["tetra_volume"]
    if abs(base_core_density-0.19960390187819668)>2e-5:
        raise AssertionError(f"E-SG3 base CAD density does not reproduce source: {base_core_density}")

    # 2) Same-mass uniform E-SG3 control: solve the actual CAD-union volume,
    # rather than scaling density by alpha^2.
    print("[2/6] Solve equal-mass uniform E-SG3 CAD control",flush=True)
    alpha_eq,vol_eq,alpha_history=solve_equal_mass_alpha(cad["hybrid_union_volume"])
    eq_mass=RHO_PARENT*vol_eq*CORE_EDGE_M**3
    core0_mass=RHO_PARENT*cad["core_volume"]*CORE_EDGE_M**3
    print(f"  hybrid relative material volume={cad['hybrid_union_volume']/cad['tetra_volume']:.6f}",flush=True)
    print(f"  equal-mass E-SG3 alpha={alpha_eq:.6f}",flush=True)

    # 3) Assemble baseline and hybrid dynamic/stiffness operators.
    print("[3/6] Assemble core, noncommuting Phi hybrid, and commuting Phi control",flush=True)
    base_core=assemble_core(CORE_LEVEL,CORE_ALPHA,CORE_EDGE_M,core0_mass)
    eq_core=assemble_core(CORE_LEVEL,alpha_eq,CORE_EDGE_M,eq_mass)
    Kbase=sp.csr_matrix(base_core["K"])
    Keq=sp.csr_matrix(eq_core["K"])
    base_eff=effective_stiffness(Kbase,base_core)
    eff_eq=effective_stiffness(Keq,eq_core)
    model_xyz=build_hybrid_physical(CORE_ALPHA,cad,False,THETA,FACE_PHASE_CODE)
    model_z=build_hybrid_physical(CORE_ALPHA,cad,True,THETA,FACE_PHASE_CODE)
    eff_xyz=effective_stiffness(model_xyz["K"],model_xyz["core"])
    eff_z=effective_stiffness(model_z["K"],model_z["core"])

    # 4) Modal screening determines one common log-frequency band for all three
    # systems. A 2% Rayleigh damping ratio is a scenario, not measured damping.
    print("[4/6] Modal analysis and harmonic transfer sweep",flush=True)
    fixed_eq=np.array([6*eq_core["corners"][1]+d for d in range(6)],dtype=int)
    fixed_xyz=np.array([6*model_xyz["core"]["corners"][1]+d for d in range(6)],dtype=int)
    freq_eq=modal_frequencies(Keq,eq_core["Mdiag"],fixed_eq,k=24)[0]
    freq_xyz=modal_frequencies_full(model_xyz["K"],model_xyz["M"],fixed_xyz,k=24)[0]
    freq_z=modal_frequencies_full(model_z["K"],model_z["M"],fixed_xyz,k=24)[0]
    fmin=min(freq_eq[0],freq_xyz[0],freq_z[0])*0.70
    fmax=max(freq_eq[-1],freq_xyz[-1],freq_z[-1])*1.30
    f_grid=np.geomspace(fmin,fmax,240)
    dyn_eq=response_sweep_core({"K":Keq,"Mdiag":eq_core["Mdiag"],"core":eq_core},
                               core_face_maps(eq_core,1,BUFFER_LENGTH_FRACTION*CORE_EDGE_M)[0]["normal"],f_grid)
    in_d,in_w,out_d,out_w,fixed=dynamic_inputs_physical(model_xyz)
    dyn_xyz=response_sweep_full(model_xyz,in_d,in_w,out_d,out_w,fixed,f_grid)
    dyn_z=response_sweep_full(model_z,in_d,in_w,out_d,out_w,fixed,f_grid)

    # 5) Assemble auditable results.
    print("[5/6] Write numerical results and diagnostics",flush=True)
    summary=make_summary(cad,alpha_eq,vol_eq,cad,model_xyz,eff_xyz,dyn_xyz,
                         model_z,eff_z,dyn_z,eq_core,eff_eq,dyn_eq,f_grid)
    summary["static_stiffness"]["unreinforced_E_SG3_20pct_core_Ex_GPa"]=base_eff["Ex_Pa"]/1e9
    summary["static_stiffness"]["hybrid_to_unreinforced_core_Ex_ratio"]=eff_xyz["Ex_Pa"]/base_eff["Ex_Pa"]
    summary["static_stiffness"]["hybrid_to_unreinforced_core_Ex_percent"]=100*(eff_xyz["Ex_Pa"]/base_eff["Ex_Pa"]-1)
    summary["geometry_mass"].update({
        "core_base_CAD_relative_density":base_core_density,
        "panel_strut_diameter_nm":2*model_xyz["r_panel_m"]*1e9,
        "core_strut_diameter_nm":2*model_xyz["r_core_m"]*1e9,
        "buffer_port_count":len(model_xyz["connectors"]),
        "panel_count":4,"panel_nodes_per_face":6,"connected_ports_per_face":3,
        "hybrid_B_rep_valid":cad["hybrid_union_valid"],
        "hybrid_B_rep_solid_count":cad["hybrid_solid_count"],
        "panel_union_volume_fraction_of_hybrid":cad["panel_union_volume"]/cad["hybrid_union_volume"],
        "buffer_overlap_volume_correction_fraction":1-cad["hybrid_union_volume"]/(cad["core_volume"]+cad["panel_union_volume"]+cad["buffer_sum_cylinder_volume"]),
    })
    summary["static_stiffness"]["equal_mass_core_E_x_over_E_parent"]=eff_eq["Ex_Pa"]/E_PARENT
    summary["static_stiffness"]["hybrid_E_x_over_E_parent"]=eff_xyz["Ex_Pa"]/E_PARENT
    summary["static_stiffness"]["unreinforced_core_E_x_over_E_parent"]=base_eff["Ex_Pa"]/E_PARENT
    summary["modal_frequencies_hz"]["frequency_band_hz"]= [float(fmin),float(fmax)]
    summary["modal_frequencies_hz"]["equal_mass_core_fixed_support_modes_24_hz"]=dyn_eq["frequencies_hz"]
    summary["modal_frequencies_hz"]["hybrid_noncommuting_fixed_support_modes_24_hz"]=dyn_xyz["frequencies_hz"]
    summary["modal_frequencies_hz"]["hybrid_commuting_fixed_support_modes_24_hz"]=dyn_z["frequencies_hz"]
    summary["geometry_mass"]["alpha_equal_mass_root_history"]=alpha_history
    summary["numerical_checks"].update({
        "hybrid_B_rep_core_valid":cad["core_solid_valid"],
        "hybrid_B_rep_panel_valid":cad["panel_union_valid"],
        "hybrid_B_rep_total_valid":cad["hybrid_union_valid"],
        "base_core_modal_mass_positive":bool(np.all(eq_core["Mdiag"]>0)),
        "hybrid_dofs":model_xyz["total_dofs"],
        "hybrid_mass_matrix_symmetric":bool(sp.linalg.norm(model_xyz["M"]-model_xyz["M"].T)<1e-7),
        "hybrid_resonator_dofs":model_xyz["resonator_dofs"],
        "hybrid_frame_dofs":model_xyz["frame_dofs"],
    })
    (results_dir/"hybrid_summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    with (results_dir/"hybrid_frequency_response.csv").open("w",newline="") as f:
        w=csv.writer(f); w.writerow(["frequency_hz","H_equal_mass_core_m_per_N","H_hybrid_XYZ_m_per_N","H_hybrid_commonZ_m_per_N","XYZ_vs_core_suppression_dB","commonZ_vs_core_suppression_dB"])
        for ff,a,b,c in zip(f_grid,dyn_eq["transfer_abs_m_per_N"],dyn_xyz["transfer_abs_m_per_N"],dyn_z["transfer_abs_m_per_N"]):
            w.writerow([ff,a,b,c,20*np.log10(max(a,1e-300)/max(b,1e-300)),20*np.log10(max(a,1e-300)/max(c,1e-300))])
    (results_dir/"hybrid_cad_geometry.json").write_text(json.dumps({
        **cad,"core_relative_density":base_core_density,
        "hybrid_relative_volume_against_core_tetra":cad["hybrid_union_volume"]/cad["tetra_volume"],
        "equal_mass_core_alpha":alpha_eq,
        "equal_mass_core_relative_density":vol_eq/cad["tetra_volume"],
        "equal_mass_core_volume":vol_eq,
    },indent=2)+"\n")

    # 6) Figures.
    plt.figure(figsize=(9,5.2))
    plt.semilogx(f_grid/1e6,20*np.log10(np.maximum(dyn_eq["transfer_abs_m_per_N"],1e-300)),label="Uniform E-SG3, equal mass")
    plt.semilogx(f_grid/1e6,20*np.log10(np.maximum(dyn_xyz["transfer_abs_m_per_N"],1e-300)),label="Hybrid, Phi XYZ")
    plt.semilogx(f_grid/1e6,20*np.log10(np.maximum(dyn_z["transfer_abs_m_per_N"],1e-300)),label="Hybrid, Phi common-Z",alpha=.8)
    plt.xlabel("Frequency (MHz)"); plt.ylabel("Transfer mobility magnitude (m/N, dB re 1 m/N)")
    plt.title("E-SG3 / Phi-SG2 hybrid: harmonic transfer to core")
    plt.grid(True,which="both",alpha=.25); plt.legend(); plt.tight_layout()
    plt.savefig(figures_dir/"hybrid_frequency_response.png",dpi=180); plt.close()

    labels=["E-SG3 20% core","Uniform core\nequal mass","Hybrid Phi XYZ","Hybrid common-Z"]
    ex=[base_eff["Ex_Pa"]/1e9,eff_eq["Ex_Pa"]/1e9,eff_xyz["Ex_Pa"]/1e9,eff_z["Ex_Pa"]/1e9]
    plt.figure(figsize=(8.5,5))
    plt.bar(labels,ex); plt.ylabel("Finite-cell apparent E_x (GPa)")
    plt.title("Static stiffness screen at the same core tetrahedron boundary")
    plt.grid(axis="y",alpha=.25); plt.tight_layout()
    plt.savefig(figures_dir/"hybrid_static_stiffness.png",dpi=180); plt.close()

    plt.figure(figsize=(8.5,5))
    masses=[model_xyz["core_mass_kg"]*1e15,model_xyz["panel_mass_kg"]*1e15,model_xyz["buffer_mass_kg"]*1e15]
    plt.bar(["E-SG3 core","4 SG2 panels","8-step buffers"],masses)
    plt.ylabel("Mass contribution (pg)"); plt.title("Hybrid material mass budget")
    plt.grid(axis="y",alpha=.25); plt.tight_layout()
    plt.savefig(figures_dir/"hybrid_mass_budget.png",dpi=180); plt.close()

    print(json.dumps({
        "hybrid_mass_pg":summary["geometry_mass"]["hybrid_mass_pg"],
        "equal_mass_alpha":alpha_eq,
        "equal_mass_core_relative_density":summary["geometry_mass"]["equal_mass_core_relative_density"],
        "static_Ex_hybrid_GPa":eff_xyz["Ex_Pa"]/1e9,
        "static_Ex_equal_mass_core_GPa":eff_eq["Ex_Pa"]/1e9,
        "median_suppression_percent":summary["dynamic_transmission"]["hybrid_vs_equal_mass_core_median_suppression_percent"],
        "best_suppression_percent":summary["dynamic_transmission"]["best_suppression_percent"],
        "best_frequency_MHz":summary["dynamic_transmission"]["best_frequency_hz"]/1e6,
        "dofs":model_xyz["total_dofs"],
    },indent=2))
    print(f"Wrote results to {results_dir}")
    return summary


# -------------------- Physically separated hybrid formulation -----------------
# The shell and graded bridge are conventional beam frames. Phi Q+ governs
# internal relative resonator coordinates only; it is not used as shell static
# stiffness. The resonator inertia is coupled to shell motion through the
# kinetic energy of its absolute coordinate (T*q_shell + q_relative).

RESONATOR_MASS_FRACTION = 0.20


def assemble_panel_frame(face: dict, radius: float, panel_mass_kg: float,
                         E: float=E_PARENT, nu: float=NU_PARENT,
                         rho: float=RHO_PARENT):
    points=face["panel_points"]
    edges=face["E"]
    n=len(points)
    K=np.zeros((6*n,6*n))
    raw_node_mass=np.zeros(n)
    raw_node_rot=np.zeros(n)
    raw_mass=0.0
    for a,b in edges:
        L=float(np.linalg.norm(points[b]-points[a]))
        Ke=global_eb_stiffness(points[a],points[b],radius,E,nu)
        dofs=np.r_[np.arange(6*a,6*a+6),np.arange(6*b,6*b+6)]
        K[np.ix_(dofs,dofs)]+=Ke
        me=rho*pi*radius**2*L
        raw_mass+=me
        raw_node_mass[a]+=me/2; raw_node_mass[b]+=me/2
        raw_node_rot[a]+=me*L*L/24; raw_node_rot[b]+=me*L*L/24
    scale=panel_mass_kg/raw_mass
    Mdiag=np.zeros(6*n)
    for i in range(n):
        Mdiag[6*i:6*i+3]=raw_node_mass[i]*scale
        Mdiag[6*i+3:6*i+6]=max(raw_node_rot[i]*scale,
                               raw_node_mass[i]*scale*(radius**2)*1e-3)
    return {"K":K,"Mdiag":Mdiag,"raw_bar_mass":raw_mass,
            "node_mass":raw_node_mass*scale,"node_rotary_inertia":raw_node_rot*scale}


def add_dense_to_sparse(M: sp.lil_matrix, rows, cols, block):
    for i,ri in enumerate(rows):
        for j,cj in enumerate(cols):
            value=block[i,j]
            if value != 0:
                M[ri,cj]+=value


def build_hybrid_physical(core_alpha: float, cad: dict,
                          commuting_control: bool=False,
                          theta: float=THETA, phases=FACE_PHASE_CODE,
                          phi_stiffness_scale: float=PHI_STIFFNESS_SCALE,
                          include_phi_resonators: bool=True,
                          resonator_mass_fraction: float=RESONATOR_MASS_FRACTION):
    """Assemble core frame + physical SG2 beam panels + 8-step beam buffers + Phi resonators.

    Mechanical frame DOFs are six per core/panel/buffer node. Phi resonators are
    four relative coordinates per SG2 node. Their mass is split from the panel
    mass (20% scenario) and their absolute velocity is T*u_panel_dot + q_rel_dot.
    """
    edge_m=CORE_EDGE_M
    V3,E3,_=sg_simplex_graph(3,CORE_LEVEL)
    tetra=regular_tetrahedron(edge_m)
    P3=embed_barycentric(V3,CORE_LEVEL,tetra)
    core_mass=RHO_PARENT*cad["core_volume"]*edge_m**3
    core=assemble_core(CORE_LEVEL,core_alpha,edge_m,core_mass)
    faces=core_face_maps(core,1,BUFFER_LENGTH_FRACTION*edge_m)
    ncore=len(V3); n_panel=6; n_faces=4; n_connectors=12
    core_dofs=6*ncore
    panel_dofs=6*n_faces*n_panel
    buffer_nodes_per_connector=BUFFER_STEPS-1
    buffer_dofs=6*n_connectors*buffer_nodes_per_connector
    frame_dofs=core_dofs+panel_dofs+buffer_dofs
    if not (0.0 <= resonator_mass_fraction < 1.0):
        raise ValueError("resonator_mass_fraction must lie in [0,1)")
    if include_phi_resonators and resonator_mass_fraction <= 0:
        raise ValueError("positive resonator mass is required when Phi resonators are enabled")
    if not include_phi_resonators:
        resonator_mass_fraction = 0.0
    resonator_dofs=4*n_faces*n_panel if include_phi_resonators else 0
    total_dofs=frame_dofs+resonator_dofs

    K=sp.lil_matrix((total_dofs,total_dofs),dtype=float)
    M=sp.lil_matrix((total_dofs,total_dofs),dtype=float)
    K[:core_dofs,:core_dofs]=core["K"]
    for i,m in enumerate(core["Mdiag"]): M[i,i]=m

    r_core=core["radius"]
    r_panel=PANEL_RADIUS_FACTOR*r_core
    panel_mass_total=RHO_PARENT*cad["panel_union_volume"]*edge_m**3
    panel_mass_structural=panel_mass_total*(1-resonator_mass_fraction)
    panel_mass_resonator=panel_mass_total*resonator_mass_fraction
    panel_mass_each=panel_mass_structural/n_faces
    resonator_mass_each=panel_mass_resonator/n_faces
    panel_models=[]
    panel_starts=[]
    for face_idx,face in enumerate(faces):
        pstart=core_dofs+face_idx*6*n_panel
        panel_starts.append(pstart)
        pm=assemble_panel_frame(face,r_panel,panel_mass_each)
        K[pstart:pstart+6*n_panel,pstart:pstart+6*n_panel]=pm["K"]
        for i,m in enumerate(pm["Mdiag"]): M[pstart+i,pstart+i]=m
        panel_models.append(pm)

    # Exact CAD mass balance: B-rep hybrid remainder is assigned to the 12
    # graded connector paths, after core and four-panel material are removed.
    hybrid_mass=RHO_PARENT*cad["hybrid_union_volume"]*edge_m**3
    buffer_mass_total=hybrid_mass-core_mass-panel_mass_total
    if buffer_mass_total<=0: raise ValueError("non-positive graded-buffer B-rep mass")
    segL=BUFFER_LENGTH_FRACTION*edge_m/BUFFER_STEPS
    radii_core_to_panel=np.geomspace(r_core,r_panel,BUFFER_STEPS)
    raw_seg_mass=np.array([RHO_PARENT*pi*r*r*segL for r in radii_core_to_panel])
    raw_mass_all=n_connectors*raw_seg_mass.sum()
    buffer_scale=buffer_mass_total/raw_mass_all
    seg_mass=raw_seg_mass*buffer_scale
    seg_rot=np.array([0.5*RHO_PARENT*pi*r**4*segL for r in radii_core_to_panel])*buffer_scale

    # Connector coordinate chain: core face vertex -> 7 intermediate beam nodes
    # -> external panel corner. Three ports per face preserve Phi's source topology.
    buffer_node_start=core_dofs+panel_dofs
    connector_meta=[]
    connector_index=0
    buffer_node_masses=np.zeros((n_connectors*buffer_nodes_per_connector,6))
    for face_idx,face in enumerate(faces):
        pstart=panel_starts[face_idx]
        for panel_node in face["port_nodes"]:
            core_node=face["core_ids"][panel_node]
            p_core=core["points"][core_node]
            p_panel=face["panel_points"][panel_node]
            direction=p_panel-p_core
            D=float(np.linalg.norm(direction)); direction/=D
            internal_nodes=[]
            for j in range(buffer_nodes_per_connector):
                node_global=ncore+n_faces*n_panel+connector_index*buffer_nodes_per_connector+j
                internal_nodes.append(node_global)
            node_chain=[core_node]+internal_nodes+[ncore+face_idx*n_panel+panel_node]
            point_chain=[p_core]+[p_core+(j+1)*segL*direction for j in range(buffer_nodes_per_connector)]+[p_panel]
            for j in range(BUFFER_STEPS):
                n1,n2=node_chain[j],node_chain[j+1]
                p1,p2=point_chain[j],point_chain[j+1]
                kel=global_timoshenko_stiffness(p1,p2,radii_core_to_panel[j],E_PARENT,NU_PARENT)
                dofs=np.r_[np.arange(6*n1,6*n1+6),np.arange(6*n2,6*n2+6)]
                # Remap temporary beam graph indices to assembled global DOFs.
                g1=dofs[:6] if n1 < ncore else np.arange(
                    (core_dofs+6*(n1-ncore)),(core_dofs+6*(n1-ncore)+6))
                g2=dofs[6:] if n2 < ncore else np.arange(
                    (core_dofs+6*(n2-ncore)),(core_dofs+6*(n2-ncore)+6))
                gdofs=np.r_[g1,g2]
                add_dense_to_sparse(K,gdofs,gdofs,kel)
                me=seg_mass[j]
                ir=seg_rot[j]
                # Lump half of each tapered segment to its two beam nodes.
                for node_global in (n1,n2):
                    if node_global < ncore:
                        base=6*node_global
                    else:
                        base=core_dofs+6*(node_global-ncore)
                    for d in range(3): M[base+d,base+d]+=0.5*me
                    for d in range(3,6): M[base+d,base+d]+=max(0.5*ir,0.5*me*radii_core_to_panel[j]**2*1e-4)
            connector_meta.append({"face":face_idx,"panel_node":panel_node,"core_node":core_node,
                                   "buffer_node_indices":internal_nodes})
            connector_index+=1

    # Phi relative resonators: Q+ acts on four internal coordinates per node.
    k_phi=0.0
    axes_info=[]
    if include_phi_resonators:
        # The physical panel has all six SG2 nodes; only its three corners are ports
        # to the E-SG3 core, matching the source Phi 3-port boundary structure.
        resonator_start=frame_dofs
        resonator_node_weights=[]
        axes_info=[]
        V2,E2,cells2=sg_simplex_graph(2,1)
        raw_node_mass=np.zeros(n_panel)
        raw_node_rot=np.zeros(n_panel)
        raw_res_mass=0.0
        for a,b in E2:
            tri=np.array([[0.0,0.0,0.0],[1.0,0.0,0.0],[0.5,sqrt(3)/2,0.0]])
            p=embed_barycentric(V2,1,tri)
            L=float(np.linalg.norm(p[a]-p[b]))*edge_m
            me=RHO_PARENT*pi*r_panel**2*L
            raw_res_mass+=me
            raw_node_mass[a]+=me/2;raw_node_mass[b]+=me/2
            raw_node_rot[a]+=0.25*me*r_panel**2
            raw_node_rot[b]+=0.25*me*r_panel**2
        res_scale=resonator_mass_each/raw_res_mass
        res_node_mass=raw_node_mass*res_scale
        res_node_rot=raw_node_rot*res_scale
        panel_edge=edge_m/2
        if phi_stiffness_scale <= 0:
            raise ValueError("phi_stiffness_scale must be positive")
        k_phi=phi_stiffness_scale*E_PARENT*pi*r_panel**2/panel_edge
        for face_idx,face in enumerate(faces):
            Q=phi_qplus_complex(1,theta,phases[face_idx],commuting_control)
            Qr=realify_vertex_blocks(Q,n_panel)
            qev=np.linalg.eigvalsh(Qr)
            if qev[0]<-1e-9: raise ArithmeticError(f"Phi Q+ not PSD: {qev[0]}")
            axes_info.append({"face":face_idx,"Qplus_min_eigenvalue":float(qev[0]),"Qplus_max_eigenvalue":float(qev[-1])})
            rstart=resonator_start+face_idx*n_panel*4
            K[rstart:rstart+4*n_panel,rstart:rstart+4*n_panel]=k_phi*Qr
            pstart=panel_starts[face_idx]
            t1,t2,norm=face["t1"],face["t2"],face["normal"]
            T=np.zeros((4,6));T[0,:3]=t1;T[1,:3]=t2;T[2,:3]=norm;T[3,3:]=r_core*norm
            for v in range(n_panel):
                panel_dof=np.arange(pstart+6*v,pstart+6*v+6)
                res_dof=np.arange(rstart+4*v,rstart+4*v+4)
                Mr=np.diag([res_node_mass[v]]*3+[max(res_node_rot[v]/(r_core**2),res_node_mass[v]*1e-5)])
                add_dense_to_sparse(M,panel_dof,panel_dof,T.T@Mr@T)
                add_dense_to_sparse(M,res_dof,res_dof,Mr)
                add_dense_to_sparse(M,panel_dof,res_dof,T.T@Mr)
                add_dense_to_sparse(M,res_dof,panel_dof,Mr@T)
                resonator_node_weights.append(float(res_node_mass[v]))
    K=K.tocsr();M=M.tocsr()
    if np.linalg.norm((K-K.T).data)>1e-7:
        raise ArithmeticError("assembled hybrid stiffness is not symmetric")
    if np.linalg.norm((M-M.T).data)>1e-7:
        raise ArithmeticError("assembled hybrid mass is not symmetric")
    if np.any(M.diagonal()<=0): raise ArithmeticError("non-positive mass diagonal")
    return {
        "K":K,"M":M,"Mdiag":M.diagonal(),"core":core,"faces":faces,
        "core_dofs":core_dofs,"panel_dofs":panel_dofs,"buffer_dofs":buffer_dofs,
        "resonator_dofs":resonator_dofs,"frame_dofs":frame_dofs,
        "total_dofs":total_dofs,"core_mass_kg":core_mass,
        "panel_mass_kg":panel_mass_total,"panel_structural_mass_kg":panel_mass_structural,
        "panel_resonator_mass_kg":panel_mass_resonator,"buffer_mass_kg":buffer_mass_total,
        "total_mass_kg":hybrid_mass,"r_core_m":r_core,"r_panel_m":r_panel,
        "k_phi_N_m":k_phi,"panel_axes":axes_info,"connectors":connector_meta,
        "commuting_control":commuting_control,"theta_rad":theta,"phase_code":phases,
        "resonator_mass_fraction":resonator_mass_fraction,
        "include_phi_resonators":include_phi_resonators,
        "phi_stiffness_scale":phi_stiffness_scale,
    }


def modal_frequencies_full(K: sp.csr_matrix, M: sp.csr_matrix,
                            fixed_dofs: np.ndarray, k: int=24):
    allidx=np.arange(K.shape[0]);mask=np.ones(K.shape[0],dtype=bool);mask[fixed_dofs]=False
    free=allidx[mask]
    Kf=K[free,:][:,free].tocsc();Mf=M[free,:][:,free].tocsc()
    kval=min(k,Kf.shape[0]-2)
    vals=eigsh(Kf,k=kval,M=Mf,sigma=0.0,which="LM",return_eigenvectors=False,tol=1e-8)
    vals=np.sort(np.maximum(vals,0));freqs=np.sqrt(vals)/(2*np.pi)
    return freqs,free,Kf,Mf


def response_sweep_full(model: dict, input_dofs: np.ndarray, input_weights: np.ndarray,
                        output_dofs: np.ndarray, output_weights: np.ndarray,
                        fixed_dofs: np.ndarray, f_grid: np.ndarray,zeta:float=0.02):
    freqs,free,Kf,Mf=modal_frequencies_full(model["K"],model["M"],fixed_dofs,k=24)
    w1=2*np.pi*freqs[0];wn=2*np.pi*freqs[min(19,len(freqs)-1)]
    ar=2*zeta*w1*wn/(w1+wn);br=2*zeta/(w1+wn)
    C=ar*Mf+br*Kf
    mapidx={int(d):i for i,d in enumerate(free)}
    F=np.zeros(len(free),dtype=complex);outvec=np.zeros(len(free))
    for d,val in zip(input_dofs,input_weights):
        if int(d) in mapidx:F[mapidx[int(d)]]=val
    for d,val in zip(output_dofs,output_weights):
        if int(d) in mapidx:outvec[mapidx[int(d)]]=val
    if not np.any(F):raise ValueError("hybrid input DOF is constrained")
    if not np.any(outvec):raise ValueError("hybrid output DOF is constrained")
    transfer=[]
    for f in f_grid:
        w=2*np.pi*f
        x=spsolve(Kf-(w*w)*Mf+1j*w*C,F)
        transfer.append(abs(np.dot(outvec,x)))
    return {"frequencies_hz":freqs.tolist(),"transfer_abs_m_per_N":transfer,
            "rayleigh_alpha_per_s":ar,"rayleigh_beta_s":br,"free_dofs":len(free)}


def dynamic_inputs_physical(model: dict):
    face_idx=3
    face=model["faces"][face_idx]
    pstart=model["core_dofs"]+face_idx*6*6
    input_dofs=np.array([pstart,pstart+1,pstart+2])
    input_weights=face["normal"].copy()
    opp=model["core"]["corners"][3]
    output_dofs=np.array([6*opp,6*opp+1,6*opp+2])
    output_weights=face["normal"].copy()
    fixed=np.array([6*model["core"]["corners"][1]+d for d in range(6)],dtype=int)
    return input_dofs,input_weights,output_dofs,output_weights,fixed


if __name__ == "__main__":
    # Legacy entry point. Canonical path: bash scripts/run_all.sh
    import argparse
    import sys
    parser = argparse.ArgumentParser(
        description="LEGACY / DISABLED by default. Use: bash scripts/run_all.sh"
    )
    parser.add_argument("--out-dir", type=Path, default=None)
    parser.add_argument(
        "--force-legacy-write",
        action="store_true",
        help="Explicitly allow this legacy main() to write results (not recommended).",
    )
    args = parser.parse_args()
    if not args.force_legacy_write:
        print(
            "hybrid_model.py: legacy CLI is disabled to protect frozen results.\n"
            "Canonical path: bash scripts/run_all.sh\n"
            "If you intentionally need the old entry point, pass --force-legacy-write.",
            file=sys.stderr,
        )
        sys.exit(2)
    main(args.out_dir)
