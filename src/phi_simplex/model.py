"""Independent SG-simplex / SU(2) / Phi-Schur research model.

Exact part: Fraction arithmetic for Tr(H^6) on small SG_d(m) graphs.
Floating-point part: matrix-valued 3-port Schur response and coupled oscillator model.

Conventions:
  theorem core: H_minus = D - A_U
  Phi signless lift: Q_plus = D + A_U
Only the designated edge (cell[0], cell[1]) carries U; reverse edge is U^dagger.
"""
from __future__ import annotations

from fractions import Fraction as F
from itertools import combinations
from math import comb, gcd
from typing import Callable
import numpy as np


# ------------------------------ SG simplex graph ------------------------------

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


def expected_counts(d: int, m: int):
    r = d + 1
    return {
        "vertices": (r ** (m + 1) + r) // 2,
        "edges": comb(r, 2) * r**m,
        "cells": r**m,
    }


def outer_corner_indices(V, d: int, m: int):
    scale = 2**m
    target = [tuple(scale if i == j else 0 for i in range(d + 1)) for j in range(d + 1)]
    lookup = {v: i for i, v in enumerate(V)}
    return [lookup[q] for q in target]


# ------------------------- Exact Gaussian rational blocks ---------------------

Z = (F(0), F(0))
I2 = ((F(1), F(0)), Z, Z, (F(1), F(0)))


def cadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def cmul(a, b):
    return (a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0])


def cconj(a):
    return (a[0], -a[1])


def cneg(a):
    return (-a[0], -a[1])


def m2add(A, B):
    return tuple(cadd(x, y) for x, y in zip(A, B))


def m2neg(A):
    return tuple(cneg(x) for x in A)


def m2dag(A):
    a, b, c, d = A
    return (cconj(a), cconj(c), cconj(b), cconj(d))


def m2mul(A, B):
    a, b, c, d = A
    e, f, g, h = B
    return (
        cadd(cmul(a, e), cmul(b, g)),
        cadd(cmul(a, f), cmul(b, h)),
        cadd(cmul(c, e), cmul(d, g)),
        cadd(cmul(c, f), cmul(d, h)),
    )


def cabs2(a):
    return a[0]*a[0] + a[1]*a[1]


def rotation_exact(axis, c, s):
    x, y, z = map(F, axis)
    # exp(-i phi n.sigma), row-major 2x2 complex matrix.
    return (
        (c, -s*z), (-s*y, -s*x),
        (s*y, -s*x), (c, s*z),
    )


def node_cs(t):
    t = F(t)
    return ((1 - t*t)/(1 + t*t), 2*t/(1 + t*t))


RATIONAL_AXIS_POOL = (
    (F(1), F(0), F(0)),
    (F(0), F(1), F(0)),
    (F(0), F(0), F(1)),
    (F(3,5), F(4,5), F(0)),
    (F(0), F(5,13), F(12,13)),
    (F(8,17), F(0), F(15,17)),
    (F(2,3), F(1,3), F(2,3)),
    (F(1,3), F(2,3), F(2,3)),
    (F(-6,7), F(2,7), F(3,7)),
    (F(4,9), F(4,9), F(7,9)),
)
CONTROL_AXIS = (F(0), F(0), F(1))


def xyz_axes(k: int):
    return ((F(1),F(0),F(0)), (F(0),F(1),F(0)), (F(0),F(0),F(1)))[k % 3]


def pool_axes(k: int):
    return RATIONAL_AXIS_POOL[(7*k + 3) % len(RATIONAL_AXIS_POOL)]


def shifted_pool_axes(a: int, b: int):
    return lambda k: RATIONAL_AXIS_POOL[(a*k+b) % len(RATIONAL_AXIS_POOL)]


def trace_h6_exact(d: int, m: int, t, axes_fn, control: bool, sign: int):
    """Exact Tr(H^6), using integer-scaled Gaussian blocks.

    H = D + sign*A_U; sign=-1 is the theorem convention, +1 is Phi's lift.
    A common integer denominator is removed before multiplication, so the
    entire H^3 Frobenius norm is accumulated with Python integers. The final
    result is an exact Fraction; no floating-point arithmetic is used.
    """
    if sign not in (-1, +1):
        raise ValueError("sign must be -1 or +1")
    V, E, cells = sg_simplex_graph(d, m)
    n = len(V)

    # For t=p/q, cos(phi)=(q^2-p^2)/(q^2+p^2), sin(phi)=2pq/(q^2+p^2).
    t = F(t)
    p, q = t.numerator, t.denominator
    angle_den = p*p + q*q
    cos_num, sin_num = q*q - p*p, 2*p*q

    axes = [tuple(map(F, CONTROL_AXIS if control else axes_fn(k)))
            for k in range(len(cells))]
    axis_den = 1
    for axis in axes:
        for component in axis:
            axis_den = axis_den * component.denominator // gcd(
                axis_den, component.denominator
            )
    scale = angle_den * axis_den

    def scaled_rotation(axis):
        x, y, z = (int(component * axis_den) for component in axis)
        c = cos_num * axis_den
        s = sin_num
        # Row-major 2x2 complex matrix, each entry (real, imaginary):
        # cos(phi) I - i sin(phi) (x*sigma_x+y*sigma_y+z*sigma_z).
        return (c, -s*z, -s*y, -s*x,
                s*y, -s*x, c, s*z)

    def add(A, B):
        return tuple(x+y for x, y in zip(A, B))

    def neg(A):
        return tuple(-x for x in A)

    def dagger(A):
        a,b,c,d,e,f,g,h = A
        return (a,-b,e,-f,c,-d,g,-h)

    def mul(A, B):
        # Four complex entries, represented as adjacent integer pairs.
        a,b,c,d,e,f,g,h = A
        i,j,k,l,m,n_,o,p_ = B
        # (a+ib)(i+ij) etc.; local helper avoids Fraction construction.
        def cmul(x,y,u,v):
            return x*u-y*v, x*v+y*u
        x1,y1 = cmul(a,b,i,j); x2,y2 = cmul(c,d,m,n_)
        x3,y3 = cmul(a,b,k,l); x4,y4 = cmul(c,d,o,p_)
        x5,y5 = cmul(e,f,i,j); x6,y6 = cmul(g,h,m,n_)
        x7,y7 = cmul(e,f,k,l); x8,y8 = cmul(g,h,o,p_)
        return (x1+x2,y1+y2,x3+x4,y3+y4,
                x5+x6,y5+y6,x7+x8,y7+y8)

    degree = [0] * n
    for u, v in E:
        degree[u] += 1
        degree[v] += 1

    flux = {(cell[0], cell[1]): scaled_rotation(axes[k])
            for k, cell in enumerate(cells)}
    identity = (scale,0,0,0,0,0,scale,0)
    blocks = {}
    for v in range(n):
        dv = degree[v] * scale
        blocks[(v,v)] = (dv,0,0,0,0,0,dv,0)
    for u, v in E:
        U = flux.get((u,v))
        if U is None:
            U = dagger(flux[(v,u)]) if (v,u) in flux else identity
        Buv = U if sign == +1 else neg(U)
        blocks[(u,v)] = Buv
        blocks[(v,u)] = dagger(Buv)

    neighbours = {v: [v] for v in range(n)}
    for u, v in blocks:
        if u != v:
            neighbours[u].append(v)
    rows = [{v: blocks[(u,v)] for v in neighbours[u]} for u in range(n)]

    # H^3 from H by two sparse block-matrix products.
    for _ in range(2):
        out = []
        for u in range(n):
            acc = {}
            for w, Huw in rows[u].items():
                for v in neighbours[w]:
                    term = mul(Huw, blocks[(w,v)])
                    acc[v] = add(acc[v], term) if v in acc else term
            out.append(acc)
        rows = out

    # H is Hermitian, hence Tr(H^6)=||H^3||_F^2.
    total = sum(value*value for row in rows for block in row.values() for value in block)
    return F(total, scale**6)


H6_NODES = tuple(map(F, (0, 1, -1, 2, -2, F(1,2), F(-1,2), 3, -3, F(1,3), F(-1,3), F(2,3), F(-2,3))))


def solve_linear_fraction(A, b):
    M = [list(map(F, row)) + [F(rhs)] for row, rhs in zip(A, b)]
    n = len(M)
    for col in range(n):
        pivot = next(i for i in range(col, n) if M[i][col])
        M[col], M[pivot] = M[pivot], M[col]
        fac = M[col][col]
        M[col] = [x/fac for x in M[col]]
        for i in range(n):
            if i != col and M[i][col]:
                fac = M[i][col]
                M[i] = [M[i][j] - fac*M[col][j] for j in range(n+1)]
    return [M[i][-1] for i in range(n)]


def fit_h6_coefficients(d: int, m: int, axes_fn, sign: int):
    """Fit (a0,a1,b3) from 3 rational nodes and return exact residuals on 13 nodes."""
    fit_nodes = (F(1), F(2), F(1,2))
    rows, vals = [], []
    for t in fit_nodes:
        c,s = node_cs(t)
        rows.append((2*s*s, 4*c*s*s, -4*s**3))
        vals.append(
            trace_h6_exact(d,m,t,axes_fn,False,sign)
            - trace_h6_exact(d,m,t,axes_fn,True,sign)
        )
    coeff = solve_linear_fraction(rows, vals)
    residuals = []
    for t in H6_NODES:
        c,s = node_cs(t)
        pred = 2*coeff[0]*s*s + 4*coeff[1]*c*s*s - 4*coeff[2]*s**3
        actual = (
            trace_h6_exact(d,m,t,axes_fn,False,sign)
            - trace_h6_exact(d,m,t,axes_fn,True,sign)
        )
        residuals.append(actual-pred)
    return coeff, residuals


# ------------------- Theorem H6 block classification and weights --------------

def h6_block_type(d: int, m: int, block: int):
    if m == 1:
        return "I"
    r = d+1
    digits, x = [], block
    for _ in range(m-1):
        digits.append(x % r)
        x //= r
    digits.reverse()
    if len(set(digits)) == 1 and digits[0] in (0,1):
        return f"E{digits[0]}"
    return "L" if digits[-1] >= 2 else "G"


def h6_weights(d: int, typ: str):
    glued = {"I":(0,0,0), "E0":(0,1,0), "E1":(1,0,0), "G":(1,1,0), "L":(1,1,1)}
    c0,c1,last = glued[typ]
    k = c0+c1
    w01 = -12*(2*d-3)*(d-1)
    ws = 192*d*d + 384*d + 60
    wr = 276*d*d + 168*d - 408
    f01 = 12*(3*d+2)*(d-1)
    fs = -12*(3*d+2)
    fr = 24
    u = 36*d+24
    ds = 12*d*(7*d+5)
    dr = -12*d
    alpha,beta,gamma = 6*d*(d-1), -6*d, 6*d
    w0,w1,w3 = {},{},{}
    for i,j in combinations(range(d+1),2):
        if (i,j)==(0,1):
            w0[i,j] = w01 - 12*last
            w1[i,j] = f01 + alpha*k
        elif i==0:
            w0[i,j] = ws + ds*c0
            w1[i,j] = fs + beta*k
        elif i==1:
            w0[i,j] = ws + ds*c1
            w1[i,j] = fs + beta*k
        else:
            w0[i,j] = wr + dr*k
            w1[i,j] = fr
    for j in range(2,d+1):
        w3[0,1,j] = u + gamma*k
    return w0,w1,w3


def dot3(u,v):
    return sum(a*b for a,b in zip(u,v))


def det3(u,v,w):
    return (u[0]*(v[1]*w[2]-v[2]*w[1])
            -u[1]*(v[0]*w[2]-v[2]*w[0])
            +u[2]*(v[0]*w[1]-v[1]*w[0]))


def theorem_h6_block_law(d: int, m: int, t, axes_fn):
    """Theorem's arbitrary-axis H6 block law."""
    c,s = node_cs(t)
    total = F(0)
    r = d+1
    for block in range(r**(m-1)):
        w0,w1,w3 = h6_weights(d,h6_block_type(d,m,block))
        local = [axes_fn(r*block+i) for i in range(r)]
        a0 = sum(w*(dot3(local[i],local[j])-1) for (i,j),w in w0.items())
        a1 = sum(w*(dot3(local[i],local[j])-1) for (i,j),w in w1.items())
        b3 = sum(w*det3(local[i],local[j],local[k]) for (i,j,k),w in w3.items())
        total += 2*a0*s*s + 4*a1*c*s*s - 4*b3*s**3
    return total


def verify_theorem_phi_bridge(d: int, m: int, axes_fn, include_phi_signless: bool):
    """13-node exact check. Theorem H-; Phi Q+ has (a0,-a1,-b3) only for d=2."""
    coeff, residuals = fit_h6_coefficients(d,m,axes_fn,sign=-1)
    assert all(x == 0 for x in residuals), "Theorem H6 harmonic form failed"
    law_residuals = []
    for t in H6_NODES:
        direct = (
            trace_h6_exact(d,m,t,axes_fn,False,-1)
            - trace_h6_exact(d,m,t,axes_fn,True,-1)
        )
        law_residuals.append(direct-theorem_h6_block_law(d,m,t,axes_fn))
    assert all(x == 0 for x in law_residuals), "Theorem block law does not match exact trace"
    phi_residuals = []
    if include_phi_signless:
        if d != 2:
            raise ValueError("The Q+=D+A_U projection checked here is specific to Phi's d=2 graph")
        a0,a1,b3 = coeff
        for t in H6_NODES:
            c,s = node_cs(t)
            predicted = 2*a0*s*s - 4*a1*c*s*s + 4*b3*s**3
            direct_plus = (
                trace_h6_exact(d,m,t,axes_fn,False,+1)
                - trace_h6_exact(d,m,t,axes_fn,True,+1)
            )
            phi_residuals.append(direct_plus-predicted)
        assert all(x == 0 for x in phi_residuals), "Phi signless H6 sign-map failed"
    return {
        "dimension_d": d, "level_m": m,
        "coefficients_Hminus_a0_a1_b3": [str(x) for x in coeff],
        "nodes": len(H6_NODES),
        "theorem_Hminus_exact_residual_zero": all(x == 0 for x in residuals),
        "theorem_block_law_exact_residual_zero": all(x == 0 for x in law_residuals),
        "phi_Hplus_sign_map_checked": include_phi_signless,
        "phi_Hplus_exact_residual_zero": (all(x == 0 for x in phi_residuals) if include_phi_signless else None),
    }


# ---------------------- Numeric SU(2) connection operators ---------------------

def sigma_matrices():
    sx = np.array([[0,1],[1,0]],dtype=complex)
    sy = np.array([[0,-1j],[1j,0]],dtype=complex)
    sz = np.array([[1,0],[0,-1]],dtype=complex)
    return (sx,sy,sz)


def su2_rotation(axis, theta):
    c,s = np.cos(theta/2),np.sin(theta/2)
    return c*np.eye(2,dtype=complex) - 1j*s*sum(float(axis[k])*sigma_matrices()[k] for k in range(3))


def build_su2_graph_matrix(d: int, m: int, theta: float, axes_fn, sign: int):
    """Block matrix D + sign*A_U. Each vertex carries C^2 (four real coordinates)."""
    V,E,cells = sg_simplex_graph(d,m)
    n = len(V)
    degree = np.zeros(n)
    for u,v in E:
        degree[u]+=1; degree[v]+=1
    H = np.zeros((2*n,2*n),dtype=complex)
    for v in range(n):
        H[2*v:2*v+2,2*v:2*v+2] = degree[v]*np.eye(2)
    flux = {}
    for k,cell in enumerate(cells):
        flux[(cell[0],cell[1])] = su2_rotation(axes_fn(k),theta)
    eye = np.eye(2,dtype=complex)
    for u,v in E:
        if (u,v) in flux:
            U = flux[(u,v)]
        elif (v,u) in flux:
            U = flux[(v,u)].conj().T
        else:
            U = eye
        H[2*u:2*u+2,2*v:2*v+2] = sign*U
        H[2*v:2*v+2,2*u:2*u+2] = sign*U.conj().T
    return V,E,cells,H


def _dense_boundary_schur(H, boundary_vertices, lam: float):
    B = np.array([2*v+j for v in boundary_vertices for j in range(2)],dtype=int)
    Bset = set(B.tolist())
    I = np.array([i for i in range(H.shape[0]) if i not in Bset],dtype=int)
    shifted = H-lam*np.eye(H.shape[0])
    if len(I)==0:
        return shifted[np.ix_(B,B)]
    return shifted[np.ix_(B,B)] - shifted[np.ix_(B,I)] @ np.linalg.solve(
        shifted[np.ix_(I,I)], shifted[np.ix_(I,B)]
    )


def direct_boundary_schur(d: int,m: int,theta: float,axes_fn,sign: int,lam: float):
    V,E,cells,H = build_su2_graph_matrix(d,m,theta,axes_fn,sign)
    corners = outer_corner_indices(V,d,m)
    return _dense_boundary_schur(H,corners,lam)


def verify_boundary_schur_gauge_covariance(level: int, theta: float=1.1, lam: float=0.137):
    """Check S(GHG*) = G_boundary S(H) G_boundary* for independent SU(2) vertex gauges."""
    V,E,cells,H = build_su2_graph_matrix(2,level,theta,pool_axes,+1)
    corners = outer_corner_indices(V,2,level)
    S = _dense_boundary_schur(H,corners,lam)
    G = np.zeros_like(H)
    for v in range(len(V)):
        axis = RATIONAL_AXIS_POOL[(3*v+2) % len(RATIONAL_AXIS_POOL)]
        angle = 0.071*(v+1)
        G[2*v:2*v+2,2*v:2*v+2] = su2_rotation(axis,angle)
    Hg = G@H@G.conj().T
    Sg = _dense_boundary_schur(Hg,corners,lam)
    GB = np.zeros((6,6),dtype=complex)
    for port,v in enumerate(corners):
        GB[2*port:2*port+2,2*port:2*port+2] = G[2*v:2*v+2,2*v:2*v+2]
    return {
        "level":level,
        "schur_gauge_covariance_residual":float(np.linalg.norm(Sg-GB@S@GB.conj().T)),
        "spectrum_gauge_invariance_residual":float(
            np.linalg.norm(np.linalg.eigvalsh(Hg)-np.linalg.eigvalsh(H))
        ),
    }


def base_face_schur(theta: float, axes_fn, start: int, lam: float):
    """Level-0 SG2 Schur response; 3 ports x 2 internal coordinates."""
    U = su2_rotation(axes_fn(start),theta)
    I = np.eye(2,dtype=complex)
    S = np.zeros((6,6),dtype=complex)
    for i in range(3):
        S[2*i:2*i+2,2*i:2*i+2] = (2-lam)*I
    for i,j,W in ((0,1,U),(0,2,I),(1,2,I)):
        S[2*i:2*i+2,2*j:2*j+2] = W
        S[2*j:2*j+2,2*i:2*i+2] = W.conj().T
    return S


def assemble_child_schurs(childS, lam: float):
    """Glue three SG2 children; restore one duplicated -lambda on each midpoint."""
    maps = ((0,3,4),(3,1,5),(4,5,2))
    P = np.zeros((18,12),dtype=complex)
    for child,mp in enumerate(maps):
        for local,glob in enumerate(mp):
            P[6*child+2*local:6*child+2*local+2,2*glob:2*glob+2] = np.eye(2)
    Sblk = np.zeros((18,18),dtype=complex)
    for child,S in enumerate(childS):
        Sblk[6*child:6*child+6,6*child:6*child+6] = S
    A = P.conj().T @ Sblk @ P
    # Shared midpoints 3,4,5 appeared in two child Schur shifts.
    for g in (3,4,5):
        A[2*g:2*g+2,2*g:2*g+2] += lam*np.eye(2)
    B = np.arange(6)
    I = np.arange(6,12)
    return A[np.ix_(B,B)] - A[np.ix_(B,I)] @ np.linalg.solve(A[np.ix_(I,I)],A[np.ix_(I,B)])


def recursive_boundary_schur(level: int,theta: float,axes_fn,lam: float,start: int=0):
    if level == 0:
        return base_face_schur(theta,axes_fn,start,lam)
    child_cells = 3**(level-1)
    children = [
        recursive_boundary_schur(level-1,theta,axes_fn,lam,start+i*child_cells)
        for i in range(3)
    ]
    return assemble_child_schurs(children,lam)


def scalar_phi_schur_coefficients(level: int, lam: float):
    """The existing Phi-Genesis scalar recursion, zero-connection specialization."""
    a,b = 2-lam,1.0
    for _ in range(level):
        c = 2*a + lam - b
        den = c*(c+3*b)
        a,b = (
            a - 2*b*b*(c+b)/den,
            -b*b*(c-b)/den,
        )
    return a,b


def matrix_boundary_to_scalar(S):
    """Read scalar a,b if every internal 2x2 block is a multiple of I2."""
    a = float(np.trace(S[:2,:2]).real/2)
    b = float(np.trace(S[:2,2:4]).real/2)
    residual = S.copy()
    for i in range(3):
        for j in range(3):
            block = residual[2*i:2*i+2,2*j:2*j+2]
            scalar = (a if i==j else b)
            residual[2*i:2*i+2,2*j:2*j+2] = block - scalar*np.eye(2)
    return a,b,float(np.linalg.norm(residual))


# ------------------------- Coupled core + face modules -------------------------

def build_coupled_system(
    core_m=1, surf_m=1, theta=1.1, eta=0.2, control=False,
    face_phase_shifts=(0,1,2,0),
):
    """Assemble SG3 core (D-A_U), 4 Phi-derived SG2 panels (D+A_U), interface springs.

    Dimensionless model. Each graph vertex has C^2 / four real coordinates.
    Unit masses are used. Interface spring energy is eta * ||x_core-y_panel||^2.
    """
    if len(face_phase_shifts) != 4 or any(int(x) not in (0,1,2) for x in face_phase_shifts):
        raise ValueError("face_phase_shifts must be four integers from {0,1,2}")
    axes = (lambda k: CONTROL_AXIS) if control else xyz_axes
    Vc,Ec,Cc,Kc = build_su2_graph_matrix(3,core_m,theta,axes,sign=-1)
    nc = len(Vc)
    core_corners = outer_corner_indices(Vc,3,core_m)
    face_core_vertices = [[core_corners[j] for j in range(4) if j!=omit] for omit in range(4)]
    surface_data = []
    for face in range(4):
        phase = int(face_phase_shifts[face])
        face_axes = (lambda k,face=face: CONTROL_AXIS) if control else (lambda k,phase=phase: xyz_axes(k+phase))
        Vs,Es,Cs,Ks = build_su2_graph_matrix(2,surf_m,theta,face_axes,sign=+1)
        surface_data.append((Vs,Es,Cs,Ks,outer_corner_indices(Vs,2,surf_m)))
    ns = len(surface_data[0][0])
    N = nc + 4*ns
    K = np.zeros((2*N,2*N),dtype=complex)
    K[:2*nc,:2*nc] = Kc
    for face,(Vs,Es,Cs,Ks,surf_corners) in enumerate(surface_data):
        off = nc + face*ns
        K[2*off:2*(off+ns),2*off:2*(off+ns)] = Ks
        for surf_v,core_v in zip(surf_corners,face_core_vertices[face]):
            si,ci = off+surf_v,core_v
            K[2*ci:2*ci+2,2*ci:2*ci+2] += eta*np.eye(2)
            K[2*si:2*si+2,2*si:2*si+2] += eta*np.eye(2)
            K[2*ci:2*ci+2,2*si:2*si+2] -= eta*np.eye(2)
            K[2*si:2*si+2,2*ci:2*ci+2] -= eta*np.eye(2)
    masses = np.ones(2*N)
    return K,masses,{
        "core_vertices":nc,"surface_vertices_per_face":ns,
        "total_vertices":N,"complex_dof":2*N,"real_dof":4*N,
        "core_outer_corners":core_corners,"face_core_vertices":face_core_vertices,
        "surface_level":surf_m,"core_level":core_m,"eta":eta,"theta":theta,
        "connection_mode":"commuting-control" if control else "XYZ-noncommuting",
        "face_phase_shifts":tuple(int(x) for x in face_phase_shifts)
    }


def generalized_eigenvalues(K,masses):
    Mroot = np.sqrt(masses)
    A = K / Mroot[:,None] / Mroot[None,:]
    A = (A+A.conj().T)/2
    return np.linalg.eigvalsh(A)


def kramers_pair_error(evals):
    if len(evals)%2:
        return float("nan")
    return float(max(abs(evals[2*i+1]-evals[2*i]) for i in range(len(evals)//2)))


def run_coupled_sweep():
    rows = []
    for surf_m in (1,2,3):
        for eta in (0.05,0.1,0.2,0.5,1.0):
            vals = {}
            meta = None
            for control in (False,True):
                K,M,meta = build_coupled_system(1,surf_m,1.1,eta,control)
                ev = generalized_eigenvalues(K,M)
                vals[control] = ev
            non,comm = vals[False],vals[True]
            rows.append({
                "core_level":1,"surface_level":surf_m,"theta_rad":1.1,"eta":eta,
                "dof_real":meta["real_dof"],
                "lambda_min_noncommuting":float(non[0]),
                "lambda_min_commuting":float(comm[0]),
                "frequency_min_noncommuting":float(np.sqrt(max(non[0],0))),
                "frequency_min_commuting":float(np.sqrt(max(comm[0],0))),
                "lambda_ratio_noncommuting_to_commuting":float(non[0]/comm[0]),
                "frequency_ratio_noncommuting_to_commuting":float(np.sqrt(non[0]/comm[0])),
                "kramers_pair_error_noncommuting":kramers_pair_error(non),
                "k_min_eigenvalue_noncommuting":float(non[0]),
                "k_min_eigenvalue_commuting":float(comm[0]),
            })
    return rows


def run_all_core_checks():
    """Main reproducible run; results have deterministic input order."""
    exact_checks = []
    # Theorem convention on SG3 and SG2; Phi signless lift only on SG2.
    for d,levels in ((2,(1,2,3)),(3,(1,2))):
        for m in levels:
            axes_cases = (("XYZ",xyz_axes),("rational_nonorthogonal",pool_axes))
            for axis_name,axes_fn in axes_cases:
                exact_checks.append({
                    "axis_assignment":axis_name,
                    **verify_theorem_phi_bridge(d,m,axes_fn,include_phi_signless=(d==2))
                })
    schur_checks = []
    for theta,axes_name,axes_fn in ((0.0,"zero",xyz_axes),(1.1,"XYZ",xyz_axes),(1.1,"rational_pool",pool_axes)):
        for level in range(4):
            lam = 0.137
            direct = direct_boundary_schur(2,level,theta,axes_fn,+1,lam)
            recursive = recursive_boundary_schur(level,theta,axes_fn,lam)
            schur_checks.append({
                "level":level,"theta_rad":theta,"axes":axes_name,"lambda_shift":lam,
                "frobenius_residual_direct_vs_recursive":float(np.linalg.norm(direct-recursive)),
                "max_abs_entry_residual":float(np.max(np.abs(direct-recursive))),
                "hermiticity_residual":float(np.linalg.norm(recursive-recursive.conj().T)),
            })
    phi_scalar_checks = []
    lam = 0.137
    for level in range(4):
        S = recursive_boundary_schur(level,0.0,xyz_axes,lam)
        a,b,res = matrix_boundary_to_scalar(S)
        ar,br = scalar_phi_schur_coefficients(level,lam)
        phi_scalar_checks.append({
            "level":level,"matrix_a":a,"matrix_b":b,
            "phi_scalar_a":ar,"phi_scalar_b":br,
            "max_scalar_lift_residual":max(abs(a-ar),abs(b-br),res)
        })
    return exact_checks,schur_checks,phi_scalar_checks


# ------------------------------ H4 theorem check -------------------------------

H4_NODES = tuple(map(F, (0, 1, -1, 2, -2, F(1,2), F(-1,2), 3, -3)))


def trace_h4_exact(d: int,m: int,t,axes_fn,control: bool,sign: int=-1):
    """Exact Tr(H^4)=||H^2||_F^2 for H=D+sign*A_U."""
    c,s = node_cs(t)
    V,E,cells = sg_simplex_graph(d,m)
    n = len(V)
    degree = [0]*n
    for u,v in E:
        degree[u]+=1; degree[v]+=1
    flux = {}
    for k,cell in enumerate(cells):
        ax = CONTROL_AXIS if control else axes_fn(k)
        flux[(cell[0],cell[1])] = rotation_exact(ax,c,s)
    blocks = {}
    for v in range(n):
        dv=(F(degree[v]),F(0))
        blocks[(v,v)] = (dv,Z,Z,dv)
    for u,v in E:
        U=flux.get((u,v))
        if U is None:
            U=m2dag(flux[(v,u)]) if (v,u) in flux else I2
        Buv=U if sign==1 else m2neg(U)
        blocks[(u,v)]=Buv
        blocks[(v,u)]=m2dag(Buv)
    nbrs={v:[v] for v in range(n)}
    for u,v in blocks:
        if u!=v: nbrs[u].append(v)
    total=F(0)
    for u in range(n):
        acc={}
        for w,Huw in ((w,blocks[(u,w)]) for w in nbrs[u]):
            for v in nbrs[w]:
                term=m2mul(Huw,blocks[(w,v)])
                acc[v]=m2add(acc[v],term) if v in acc else term
        for block in acc.values():
            total += sum(cabs2(z) for z in block)
    return total


def theorem_h4_block_law(d: int,m: int,t,axes_fn):
    _,s=node_cs(t)
    r=d+1
    total=F(0)
    for block in range(r**(m-1)):
        base=r*block
        local=[axes_fn(base+i) for i in range(r)]
        for i,j in combinations(range(r),2):
            if (i,j)!=(0,1):
                total += 1-dot3(local[i],local[j])
    return -16*s*s*total


def verify_h4_theorem(d: int,m: int,axes_fn):
    residuals=[]
    for t in H4_NODES:
        direct=(
            trace_h4_exact(d,m,t,axes_fn,False,-1)
            -trace_h4_exact(d,m,t,axes_fn,True,-1)
        )
        residuals.append(direct-theorem_h4_block_law(d,m,t,axes_fn))
    assert all(x==0 for x in residuals)
    return {
        "dimension_d":d,"level_m":m,"nodes":len(H4_NODES),
        "exact_block_sum_residual_zero":True,
    }


def verify_h6_mirror_chirality_relation(d: int, m: int, axes_fn=pool_axes):
    """Exact mirror test: pair invariants stay fixed; the H6 triple-product term flips.

    The mirror is the improper orthogonal map (x,y,z)->(-x,y,z). It preserves
    every pairwise dot product and reverses every scalar triple product. The
    13-node H6 fit therefore predicts (a0,a1,b3)->(a0,a1,-b3); the H4 pair
    invariant is unchanged. This is checked against the exact finite traces.
    """
    def mirrored(k):
        x,y,z=axes_fn(k)
        return (-x,y,z)

    original, original_residuals = fit_h6_coefficients(d,m,axes_fn,sign=-1)
    reflected, reflected_residuals = fit_h6_coefficients(d,m,mirrored,sign=-1)
    assert all(x==0 for x in original_residuals+reflected_residuals)
    assert original[0]==reflected[0]
    assert original[1]==reflected[1]
    assert original[2]==-reflected[2]

    h4_mirror_residuals=[]
    for t in H4_NODES:
        h4_mirror_residuals.append(
            theorem_h4_block_law(d,m,t,axes_fn)-theorem_h4_block_law(d,m,t,mirrored)
        )
    assert all(x==0 for x in h4_mirror_residuals)
    return {
        "dimension_d":d,"level_m":m,"h6_nodes":len(H6_NODES),
        "h4_mirror_invariant_exact":True,
        "h6_a0_mirror_invariant_exact":True,
        "h6_a1_mirror_invariant_exact":True,
        "h6_b3_mirror_odd_exact":True,
        "coefficients_original":[str(x) for x in original],
        "coefficients_mirrored":[str(x) for x in reflected],
        "chirality_contrast_formula":"Delta6(axis)-Delta6(mirror) = -8*b3*sin(theta/2)^3",
    }


def trace_h6_pendant_exact(
    d: int, t, axes_fn, control: bool, glued_corners=(), sign: int=-1,
    external_six_cycle: bool = False,
):
    """Exact H6 trace on SG_d(1) with #37 glued-corner neighbourhoods.

    Each glued corner receives d identity-connected pendant neighbours, each
    with diagonal D-entry 2d. If ``external_six_cycle`` is true, one neighbour
    at each of corners 0 and 1 is joined through one additional degree-2d
    vertex, creating the external six-cycle through v0-m01-v1. This is the
    distinct type-L topology from theorem commit #36; it is not a pendant-only
    approximation.
    """
    c,s=node_cs(t)
    V,E,cells=sg_simplex_graph(d,1)
    r=d+1
    cellsets=[set(x) for x in cells]
    other0=set().union(*cellsets[1:])
    other1=set().union(*(cellsets[i] for i in range(r) if i!=1))
    (v0,)=cellsets[0]-other0
    (v1,)=cellsets[1]-other1
    corners=(v0,v1)
    n=len(V)
    degree=[0]*n
    for u,v in E:
        degree[u]+=1;degree[v]+=1
    pendant_edges=[]
    pendant_by_corner={}
    for which in glued_corners:
        v=corners[which]
        pendant_by_corner[which]=[]
        for _ in range(d):
            pendant= n
            pendant_edges.append((v,pendant))
            pendant_by_corner[which].append(pendant)
            degree[v]+=1
            degree.append(2*d)
            n+=1
    external_cycle_edges=[]
    if external_six_cycle:
        if 0 not in pendant_by_corner or 1 not in pendant_by_corner:
            raise ValueError("type L requires both designated corners to be glued")
        # v1 -- p1 -- q -- p0 -- v0 closes the six-cycle with v0-m01-v1.
        p1=pendant_by_corner[1][0]
        p0=pendant_by_corner[0][0]
        q=n
        degree.append(2*d)
        n+=1
        external_cycle_edges.extend(((p1,q),(q,p0)))
    flux={}
    for k,cell in enumerate(cells):
        ax=CONTROL_AXIS if control else axes_fn(k)
        flux[(cell[0],cell[1])]=rotation_exact(ax,c,s)
    blocks={}
    for v in range(n):
        dv=(F(degree[v]),F(0))
        blocks[(v,v)]=(dv,Z,Z,dv)
    for u,v in E:
        U=flux.get((u,v))
        if U is None:
            U=m2dag(flux[(v,u)]) if (v,u) in flux else I2
        Buv=U if sign==1 else m2neg(U)
        blocks[(u,v)]=Buv
        blocks[(v,u)]=m2dag(Buv)
    for u,v in pendant_edges + external_cycle_edges:
        Buv=I2 if sign==1 else m2neg(I2)
        blocks[(u,v)]=Buv
        blocks[(v,u)]=m2dag(Buv)
    nbrs={v:[v] for v in range(n)}
    for u,v in blocks:
        if u!=v:nbrs[u].append(v)
    rows=[{v:blocks[(u,v)] for v in nbrs[u]} for u in range(n)]
    for _ in range(2):
        out=[]
        for u in range(n):
            acc={}
            for w,Huw in rows[u].items():
                for v in nbrs[w]:
                    term=m2mul(Huw,blocks[(w,v)])
                    acc[v]=m2add(acc[v],term) if v in acc else term
            out.append(acc)
        rows=out
    total=F(0)
    for row in rows:
        for block in row.values():
            total += sum(cabs2(z) for z in block)
    return total


def verify_h6_type_L_external_cycle(d: int, axes_fn=xyz_axes):
    """Exact 13-node check of the separate type-L external six-cycle term."""
    w0,w1,w3=h6_weights(d,"L")
    local=[axes_fn(i) for i in range(d+1)]
    a0=sum(w*(dot3(local[i],local[j])-1) for (i,j),w in w0.items())
    a1=sum(w*(dot3(local[i],local[j])-1) for (i,j),w in w1.items())
    b3=sum(w*det3(local[i],local[j],local[k]) for (i,j,k),w in w3.items())
    residuals=[]
    for t in H6_NODES:
        c,s=node_cs(t)
        predicted=2*a0*s*s+4*a1*c*s*s-4*b3*s**3
        direct=(
            trace_h6_pendant_exact(
                d,t,axes_fn,False,(0,1),-1,external_six_cycle=True
            )
            -trace_h6_pendant_exact(
                d,t,axes_fn,True,(0,1),-1,external_six_cycle=True
            )
        )
        residuals.append(direct-predicted)
    assert all(x==0 for x in residuals)
    return {
        "dimension_d":d,"type":"L","nodes":len(H6_NODES),
        "pendant_model_exact":False,"external_six_cycle_exact":True,
    }


def verify_h6_pendant_corner_model(d: int,typ: str,axes_fn=xyz_axes):
    """Compare pendant-neighbour local model to latest H6 block-law type, at 13 nodes."""
    glued={"I":(),"E0":(1,),"E1":(0,),"G":(0,1)}
    if typ not in glued:
        raise ValueError("Type L requires the external six-cycle; not a pendant-only model")
    residuals=[]
    w0,w1,w3=h6_weights(d,typ)
    local=[axes_fn(i) for i in range(d+1)]
    a0=sum(w*(dot3(local[i],local[j])-1) for (i,j),w in w0.items())
    a1=sum(w*(dot3(local[i],local[j])-1) for (i,j),w in w1.items())
    b3=sum(w*det3(local[i],local[j],local[k]) for (i,j,k),w in w3.items())
    for t in H6_NODES:
        c,s=node_cs(t)
        predicted=2*a0*s*s+4*a1*c*s*s-4*b3*s**3
        direct=(
            trace_h6_pendant_exact(d,t,axes_fn,False,glued[typ],-1)
            -trace_h6_pendant_exact(d,t,axes_fn,True,glued[typ],-1)
        )
        residuals.append(direct-predicted)
    assert all(x==0 for x in residuals)
    return {
        "dimension_d":d,"type":typ,"nodes":len(H6_NODES),
        "pendant_model_exact":True,"external_six_cycle_exact":False,
    }
