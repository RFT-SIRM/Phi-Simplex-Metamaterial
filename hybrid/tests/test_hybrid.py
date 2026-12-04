from __future__ import annotations
import csv
import json
from pathlib import Path
import sys
import numpy as np
import pytest
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import hybrid_model as hm
from graded_buffer_acoustics import transfer_coefficients

@pytest.fixture(scope='session')
def cad_unit():
    return hm.build_cad_geometry(hm.CORE_ALPHA)

@pytest.fixture(scope='session')
def hybrid(cad_unit):
    return hm.build_hybrid_physical(
        hm.CORE_ALPHA,cad_unit,False,hm.THETA,(1,1,2,2),
        phi_stiffness_scale=0.0003,include_phi_resonators=True
    )

def test_source_graph_counts_and_face_maps(cad_unit):
    v,e,_=hm.sg_simplex_graph(3,1)
    assert (len(v),len(e))==(10,24)
    core_mass=hm.RHO_PARENT*cad_unit['core_volume']*hm.CORE_EDGE_M**3
    core=hm.assemble_core(1,hm.CORE_ALPHA,hm.CORE_EDGE_M,core_mass)
    faces=hm.core_face_maps(core,1,hm.BUFFER_LENGTH_FRACTION*hm.CORE_EDGE_M)
    assert len(faces)==4
    assert all(len(f['V'])==6 and len(f['E'])==9 for f in faces)
    assert all(len(f['port_nodes'])==3 for f in faces)
    for face in faces:
        assert len(set(face['core_ids']))==6

def test_cad_union_is_single_valid_solid(cad_unit):
    assert cad_unit['core_solid_valid']
    assert cad_unit['panel_union_valid']
    assert cad_unit['hybrid_union_valid']
    assert cad_unit['hybrid_solid_count']==1
    assert abs(cad_unit['core_volume']/cad_unit['tetra_volume']-0.19960390187819668)<2e-5

def test_equal_mass_core_volume_solver_bisection(monkeypatch):
    # Exercise the root-finding logic without repeating expensive OpenCascade unions.
    monkeypatch.setattr(hm, 'cad_core_volume', lambda alpha: alpha**2)
    alpha,volume,history=hm.solve_equal_mass_alpha(0.04,low=0.1,high=0.3,tolerance=1e-8)
    assert alpha == pytest.approx(0.2,abs=1e-7)
    assert volume == pytest.approx(0.04,rel=1e-8)
    assert history


def test_recorded_equal_mass_core_geometry_matches_hybrid_volume():
    summary=json.loads((ROOT/'results/hybrid_summary.json').read_text())
    geom=summary['geometry_and_mass']
    assert geom['equal_mass_uniform_core_alpha']>hm.CORE_ALPHA
    assert geom['equal_mass_uniform_core_CAD_volume_ratio_to_core_tetra']==pytest.approx(
        geom['hybrid_material_volume_over_original_core_tetra_reference'],rel=2e-5
    )

def test_timoshenko_connector_element_is_symmetric_psd():
    p1=np.array([0.,0.,0.]);p2=np.array([0.,0.,2e-7])
    k=hm.global_timoshenko_stiffness(p1,p2,1e-7,hm.E_PARENT,hm.NU_PARENT)
    assert np.linalg.norm(k-k.T)<1e-7
    assert np.linalg.eigvalsh((k+k.T)/2).min()>-1e-6*np.linalg.norm(k,2)

def test_realified_phi_operator_psd():
    q=hm.phi_qplus_complex(1,np.pi,2,False)
    qr=hm.realify_vertex_blocks(q,6)
    assert qr.shape==(24,24)
    assert np.linalg.norm(qr-qr.T)<1e-10
    assert np.linalg.eigvalsh(qr).min()>0

def test_physical_hybrid_matrices_and_mass_balance(hybrid):
    k=hybrid['K'];m=hybrid['M']
    assert hybrid['total_dofs']==804
    assert hybrid['frame_dofs']==708
    assert hybrid['resonator_dofs']==96
    assert np.linalg.norm((k-k.T).data)<1e-7
    assert np.linalg.norm((m-m.T).data)<1e-7
    assert np.all(m.diagonal()>0)
    assert hybrid['total_mass_kg']==pytest.approx(
        hybrid['core_mass_kg']+hybrid['panel_mass_kg']+hybrid['buffer_mass_kg'],rel=1e-10
    )
    assert hybrid['phi_stiffness_scale']==pytest.approx(0.0003)

def test_no_phi_reference_preserves_total_mass(cad_unit,hybrid):
    mechanical=hm.build_hybrid_physical(
        hm.CORE_ALPHA,cad_unit,False,hm.THETA,(1,1,2,2),
        include_phi_resonators=False
    )
    assert mechanical['total_mass_kg']==pytest.approx(hybrid['total_mass_kg'],rel=1e-10)
    assert mechanical['resonator_dofs']==0
    assert mechanical['total_dofs']==708

def test_modal_frequencies_positive(hybrid):
    fixed=np.array([6*hybrid['core']['corners'][1]+d for d in range(6)])
    f=hm.modal_frequencies_full(hybrid['K'],hybrid['M'],fixed,k=8)[0]
    assert len(f)==8
    assert np.all(np.isfinite(f))
    assert np.all(f>0)

def test_one_dimensional_buffer_energy_balance_and_scale():
    radii=np.geomspace(150e-9,75e-9,8)
    low=transfer_coefficients(70e6,radii,1.5873015873e-6)
    high=transfer_coefficients(5.169842621e9,radii,1.5873015873e-6)
    assert low['energy_balance_error']<1e-10
    assert high['energy_balance_error']<1e-10
    assert low['relative_reflection_reduction_percent']<0.2
    assert high['relative_reflection_reduction_percent']>95

def test_recorded_phase_scan_has_all_81_codes():
    data=json.loads((ROOT/'results/phase_code_hybrid_search.json').read_text())
    assert len(data['all_81'])==81
    assert data['phi_stiffness_scale']==pytest.approx(0.0003)
    assert data['best_robust']['phase_code']=='1122'
    rows=list(csv.DictReader((ROOT/'results/phase_code_hybrid_search.csv').open()))
    assert len(rows)==81

def test_recorded_damping_band_survives_all_assumed_damping_cases():
    data=json.loads((ROOT/'results/damping_sensitivity.json').read_text())
    assert [x['target_modal_damping_ratio'] for x in data['cases']]==[0.01,0.02,0.05]
    for case in data['cases']:
        assert any(b['min_dB']>=3.0 for b in case['bands_ge_3dB'])

def test_mass_matrix_cholesky_positive_definite(hybrid):
    """Full mass matrix M must admit a Cholesky factorization (SPD check)."""
    import numpy as np
    from scipy.linalg import cholesky
    M = hybrid["M"]
    Md = M.toarray() if hasattr(M, "toarray") else np.asarray(M)
    L = cholesky(Md, lower=True, check_finite=False)
    assert L.shape == Md.shape
    recon = L @ L.T
    rel = np.linalg.norm(recon - Md) / max(np.linalg.norm(Md), 1e-30)
    assert rel < 1e-8


def test_cholesky_rejects_non_positive_definite_matrix():
    """Sanity: a deliberately non-SPD matrix must make Cholesky fail."""
    import numpy as np
    from scipy.linalg import cholesky, LinAlgError
    bad = np.array([[1.0, 2.0], [2.0, 1.0]])
    try:
        cholesky(bad, lower=True, check_finite=False)
        raised = False
    except LinAlgError:
        raised = True
    assert raised, "Cholesky should reject a matrix with a negative eigenvalue"
