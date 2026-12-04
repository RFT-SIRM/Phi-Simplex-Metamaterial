import numpy as np
import pytest

from phi_simplex import model


@pytest.mark.parametrize("d,m", [(2,0),(2,1),(2,2),(3,0),(3,1),(3,2),(3,3)])
def test_sg_simplex_closed_counts(d,m):
    V,E,C=model.sg_simplex_graph(d,m)
    assert len(V)==model.expected_counts(d,m)["vertices"]
    assert len(E)==model.expected_counts(d,m)["edges"]
    assert len(C)==model.expected_counts(d,m)["cells"]


@pytest.mark.parametrize("d,m", [(2,1),(2,2),(2,3),(3,1),(3,2),(3,3)])
def test_h4_arbitrary_axis_block_formula_exact(d,m):
    result=model.verify_h4_theorem(d,m,model.pool_axes)
    assert result["exact_block_sum_residual_zero"]


@pytest.mark.parametrize("d,m,signless", [
    (2,1,True),(2,2,True),(2,3,True),(2,4,True),(2,5,True),
    (3,1,False),(3,2,False),(3,3,False),(3,4,False),
])
def test_h6_theorem_block_law_and_phi_projection_exact(d,m,signless):
    result=model.verify_theorem_phi_bridge(d,m,model.pool_axes,include_phi_signless=signless)
    assert result["theorem_Hminus_exact_residual_zero"]
    assert result["theorem_block_law_exact_residual_zero"]
    if signless:
        assert result["phi_Hplus_exact_residual_zero"]


@pytest.mark.parametrize("d,typ", [
    (2,"I"),(2,"E0"),(2,"E1"),(2,"G"),
    (3,"I"),(3,"E0"),(3,"E1"),(3,"G"),
    (4,"I"),(4,"E0"),(4,"E1"),(4,"G"),
])
def test_latest_h6_pendant_neighbour_model_exact(d,typ):
    assert model.verify_h6_pendant_corner_model(d,typ,model.pool_axes)["pendant_model_exact"]


def test_mirror_preserves_h4_and_h6_pair_coefficients_but_reverses_chirality():
    result=model.verify_h6_mirror_chirality_relation(3,2,model.pool_axes)
    assert result["h4_mirror_invariant_exact"]
    assert result["h6_a0_mirror_invariant_exact"]
    assert result["h6_a1_mirror_invariant_exact"]
    assert result["h6_b3_mirror_odd_exact"]


@pytest.mark.parametrize("d", [2,3,4])
def test_latest_h6_type_L_external_six_cycle_exact(d):
    result=model.verify_h6_type_L_external_cycle(d,model.pool_axes)
    assert result["external_six_cycle_exact"]


@pytest.mark.parametrize("theta,axes", [
    (0.0,model.xyz_axes),
    (1.1,model.xyz_axes),
    (1.1,model.pool_axes),
])
@pytest.mark.parametrize("level", [0,1,2,3])
def test_matrix_schur_recursion_matches_direct_elimination(theta,axes,level):
    lam=0.137
    direct=model.direct_boundary_schur(2,level,theta,axes,+1,lam)
    recursive=model.recursive_boundary_schur(level,theta,axes,lam)
    assert np.linalg.norm(direct-recursive) < 2e-12
    assert np.linalg.norm(recursive-recursive.conj().T) < 2e-12


@pytest.mark.parametrize("level", [0,1,2,3])
def test_matrix_recursion_reduces_to_phi_scalar_recursion_at_zero_flux(level):
    lam=0.137
    S=model.recursive_boundary_schur(level,0.0,model.xyz_axes,lam)
    a,b,res=model.matrix_boundary_to_scalar(S)
    ar,br=model.scalar_phi_schur_coefficients(level,lam)
    assert abs(a-ar)<2e-12
    assert abs(b-br)<2e-12
    assert res<2e-12


@pytest.mark.parametrize("surf_m", [1,2,3])
@pytest.mark.parametrize("eta", [0.05,0.2,1.0])
def test_coupled_core_face_operator_is_hermitian_psd_and_kramers_paired(surf_m,eta):
    K,M,meta=model.build_coupled_system(1,surf_m,1.1,eta,False)
    assert np.linalg.norm(K-K.conj().T)<1e-12
    ev=model.generalized_eigenvalues(K,M)
    assert ev[0]>0
    assert model.kramers_pair_error(ev)<2e-10


@pytest.mark.parametrize("d", [2,3,4,5])
def test_type_L_has_the_distinct_external_six_cycle_weight(d):
    w0g,w1g,w3g=model.h6_weights(d,"G")
    w0l,w1l,w3l=model.h6_weights(d,"L")
    assert w0l[(0,1)]-w0g[(0,1)] == -12
    assert {k:v for k,v in w0l.items() if k!=(0,1)} == {k:v for k,v in w0g.items() if k!=(0,1)}
    assert w1l == w1g
    assert w3l == w3g


def test_face_phase_codes_are_explicit_and_dimension_preserving():
    default=model.build_coupled_system(1,1,1.1,0.2,False)
    explicit=model.build_coupled_system(1,1,1.1,0.2,False,(0,1,2,0))
    assert default[2]["face_phase_shifts"] == (0,1,2,0)
    assert explicit[2]["real_dof"] == default[2]["real_dof"]
    assert np.linalg.norm(explicit[0]-default[0]) == 0


@pytest.mark.parametrize("level", [1,2,3])
def test_matrix_schur_boundary_response_is_su2_gauge_covariant(level):
    result=model.verify_boundary_schur_gauge_covariance(level)
    assert result["schur_gauge_covariance_residual"]<2e-12
    assert result["spectrum_gauge_invariance_residual"]<2e-11
