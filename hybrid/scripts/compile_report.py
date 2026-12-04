#!/usr/bin/env python3
"""Compile a provenance-aware summary from the final synchronized screens."""
from __future__ import annotations
import json
import sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]; R=ROOT/'results'
sys.path.insert(0, str(ROOT/'src'))
import hybrid_model as hm
load=lambda n:json.loads((R/n).read_text())
cad=load('hybrid_cad_geometry.json'); exp=load('hybrid_cad_export.json')
comp=load('hybrid_model_comparison.json'); phase=load('phase_code_hybrid_search.json')
phi=load('phi_increment_sensitivity.json'); damp=load('damping_sensitivity.json')
modal=load('modal_participation.json'); acoustic=load('graded_buffer_acoustics.json')
phase_code=comp['scenario']['phase_code']; scale=comp['scenario']['phi_stiffness_scale']
assert phase_code==phase['best_robust']['phase_code']
assert abs(scale-phi['selected_by_band_score']['phi_stiffness_scale'])<1e-12
geom=comp['equal_total_material_mass_pg']
base=comp['static_finite_cell_Ex_GPa']
inc=comp['Phi_increment_vs_mechanical_only']
# Damping-robust overlap of the principal attenuation bands.
main_bands=[]
for c in damp['cases']:
    bands=c['bands_ge_3dB']
    candidate=max(bands,key=lambda b:b['width_MHz'])
    main_bands.append({'zeta':c['target_modal_damping_ratio'],**candidate,
                       'median_dB':c['median_increment_dB'],
                       'p10_dB':c['p10_increment_dB']})
common_start=max(x['start_MHz'] for x in main_bands)
common_end=min(x['end_MHz'] for x in main_bands)
# Frequency-dependent 1-D impedance bridge values.
ac_anchor=acoustic['anchor_results']
find_anchor=lambda target:min(ac_anchor,key=lambda r:abs(r['frequency_hz']/1e6-target))
# Mass budget based on the exact CAD B-rep union remainder.
edge_m=exp['edge_unit']*1e-3  # STEP edge unit is mm -> metres
rho=4950.0
mass_pg=lambda volume_mm3:volume_mm3*1e-9*rho*1e15
m_core=mass_pg(exp['core_volume'])
m_panels=mass_pg(exp['panel_union_volume'])
m_buffer=mass_pg(exp['hybrid_union_volume']-exp['core_volume']-exp['panel_union_volume'])
m_total=m_core+m_panels+m_buffer
bbox=exp['hybrid_bounding_box']
equal_mass_alpha, equal_mass_volume, _ = hm.solve_equal_mass_alpha(cad['hybrid_union_volume'])
summary={
 'title':'E-SG3 / Phi-SG2 hybrid resonator-buffered nanolattice — sandbox research screen',
 'status':'reduced-order coupled model; no fabricated sample, no validated material properties and no impact/shock qualification',
 'upstream_sources':{
  'E-SG3_Nanomaterial':{'repository':'https://github.com/RFT-SIRM/Evgeny-SG3-Nanomaterial','commit':'5b68d80e6dd4647d653d1a4e75f8f0dd702620fa'},
  'Phi_Simplex_Metamaterial':{'repository':'https://github.com/RFT-SIRM/Phi-Simplex-Metamaterial','commit':'e3a9db9e06d8b2886b9f5f27b7f122331f5deaa9'},
  'source_repositories_modified':False,
 },
 'architecture':{
  'core':'E-SG3-T level 1; 10 nodes, 24 members; alpha=0.09450',
  'panels':'four SG2 level-1 face panels; 6 nodes and 9 members per panel',
  'buffers':'12 connector paths, three per face, eight stepped segments per path (96 segments total)',
  'Phi':'separate four-real-DOF relative resonator subsystem at each panel node; Q+=D+A_U applied to relative coordinates only',
  'panel_phase_code':phase_code,'SU2_rotation_theta_rad':comp['scenario']['theta_rad'],
 },
 'physical_scenario':{
  'core_edge_um':comp['scenario']['buffer_length_fraction']*0+3.1746031746031744,
  'parent_E_GPa':300.0,'parent_Poisson_ratio':0.20,'parent_density_g_cm3':4.95,
  'material_provenance':'hypothetical HEC parent-material scenario copied from upstream E-SG3 screening; not measured E-SG3 constituent data',
  'core_member_diameter_nm':300.0,'panel_member_diameter_nm':150.0,
  'buffer_length_um':1.5873015873015872,'buffer_stages':8,'buffer_segment_length_nm':198.4126984126984,
  'buffer_radius_endpoints_nm':[150.0,75.0],
  'Phi_relative_resonator_mass_fraction_of_panel_mass':0.20,
  'Phi_stiffness_scale':scale,
  'Phi_stiffness_scale_status':'tuned dimensionless-to-SI reduced-order parameter; no physical flexure/resonator CAD has yet derived or calibrated it',
  'assumed_modal_damping_ratios':[0.01,0.02,0.05],
 },
 'geometry_and_mass':{
  'core_CAD_relative_density':cad['core_volume']/cad['tetra_volume'],
  'hybrid_material_volume_over_original_core_tetra_reference':cad['hybrid_union_volume']/cad['tetra_volume'],
  'hybrid_volume_ratio_warning':'The four panels stand outside the original tetrahedron. This ratio is not a relative density of the hybrid outer envelope.',
  'hybrid_mass_pg':m_total,'core_mass_pg':m_core,'four_panel_mass_pg':m_panels,'buffer_mass_pg':m_buffer,
  'mass_percent':{'core':100*m_core/m_total,'panels':100*m_panels/m_total,'buffer':100*m_buffer/m_total},
  'equal_mass_uniform_core_alpha':equal_mass_alpha,
  'equal_mass_uniform_core_CAD_volume_ratio_to_core_tetra':equal_mass_volume/cad['tetra_volume'],
  'equal_mass_core_comparison_warning':'The equal-mass E-SG3 control has the original core tetrahedron envelope and thicker struts. The hybrid panels project outside that envelope; it is equal-mass but not equal-envelope.',
  'hybrid_dofs':804,'mechanical_only_dofs':708,'core_structural_dofs':60,'four_panel_structural_dofs':144,'buffer_internal_structural_dofs':504,'Phi_relative_dofs':96,
  'bounding_box_um':{'x':bbox['x_length']*1000,'y':bbox['y_length']*1000,'z':bbox['z_length']*1000},
 },
 'static_stiffness_screen':{
  'finite_cell_Ex_GPa':base,
  'hybrid_vs_20pct_core_percent':100*(base['hybrid_Phi']/base['core_20pct']-1),
  'hybrid_vs_equal_mass_uniform_core_percent':100*(base['hybrid_Phi']/base['equal_mass_uniform_core_same_core_envelope']-1),
  'interpretation':'Finite-cell affine-corner apparent Ex normalized by original core tetrahedron volume. Not periodic homogenization; no solid-node FEM. Phi relative modes relax statically and add no zero-frequency stiffness in this model.',
 },
 'dynamic_transfer_screen':{
  'observable':'normal displacement at the opposite core apex divided by a 1 N harmonic normal force applied at one panel corner',
  'reference_for_Phi_increment':'same mechanical core + SG2 panels + Timoshenko buffers, same geometry and total mass, but no Phi relative resonator DOFs',
  'frequency_grid_MHz':comp['scenario']['frequency_band_MHz'],'damping_scenario':0.02,
  'Phi_increment_full_band_dB':{k:inc[k] for k in ['median_dB','p10_dB','p90_dB','max_dB','min_dB','best_frequency_MHz','points_ge_3dB']},
  'principal_3dB_band_at_2pct':next((b for b in inc['bands_ge_3dB'] if b['width_MHz']>5),None),
  'damping_robust_bands':main_bands,
  'common_at_least_3dB_band_across_1_to_5pct_MHz':[common_start,common_end],
  'interpretation':'Frequency-selective reduction of transfer displacement in a linear reduced-order harmonic model. Some frequencies amplify; median full-band change is approximately zero. Not transient impact energy absorption.',
 },
 'phase_search':{
  'codes_tested':len(phase['all_81']),'selection_rule':'maximize 10th percentile Phi-vs-mechanical-only dB over 70–95 MHz; tie-break by mean',
  'selected_code':phase['best_robust'],
  'best_mean_code':phase['best_mean'],
  'selected_XYZ_vs_commonZ':phase['best_robust'].get('robust_XYZ_vs_commonZ'),
  'interpretation':'Changing SU(2) axis assignment has a modest effect on this specific load path; the main attenuation effect comes from adding tuned relative resonator DOFs, not a broad chiral advantage.',
 },
 'graded_buffer_acoustics':{
  'model':'lossless one-dimensional longitudinal rod transfer-matrix screen using the eight geometric radii; no 3-D mode conversion or material loss',
  'q_equals_1_frequency_MHz':acoustic['geometry']['dimensionless_frequency_q_equals_1_hz']/1e6,
  'abrupt_reflection_energy_fraction':acoustic['abrupt_interface_reflection_energy_fraction'],
  'anchors':[{'frequency_MHz':r['frequency_hz']/1e6,'graded_reflection_fraction':r['reflection_energy_fraction'],'reflection_reduction_percent':r['relative_reflection_reduction_percent'],'transmission_fraction':r['transmission_energy_fraction']} for r in ac_anchor],
  'interpretation':'At the 15–100 MHz resonator band the 1.587 µm buffer is deeply sub-wavelength and barely changes reflection. Near 5.17 GHz it reduces reflection strongly, but the lossless model transmits rather than absorbs that energy.',
 },
 'cad_export':{
  'STEP_file':'cad/e_sg3_phi_hybrid_core_edge_3p1746um.step',
  'single_valid_BREP_solid':exp['hybrid_union_valid'] and exp['hybrid_solid_count']==1,
  'STEP_roundtrip_relative_volume_error':exp['cad_export']['step_roundtrip_relative_volume_error'],
  'STL_file':'cad/e_sg3_phi_hybrid_core_edge_3p1746um.stl',
  'STL_watertight':exp['cad_export']['stl_watertight'],
  'STL_disposition':'visualization only; not a printable/manufacturing mesh because current tessellation is non-watertight',
 },
 'numerical_evidence':{
  '71_source_Phi_regression_cases':True,
  'hybrid_model_matrix_symmetry_residual':comp['numerical_checks']['K_symmetric_XYZ'],
  'hybrid_mass_matrix_symmetry_residual':comp['numerical_checks']['M_symmetric_XYZ'],
  'mass_matrix_cholesky_passed':comp['numerical_checks']['M_cholesky_success'],
  'Phi_Qplus_eigenvalue_ranges':comp['numerical_checks']['Qplus_min_eigenvalues'],
  'phase_code_cases':len(phase['all_81']),'modal_cases':len(modal['cases']),
  'lossless_buffer_energy_balance_error':acoustic['max_lossless_energy_balance_error'],
 },
 'open_validation_gates':[
  'Derive a manufacturable physical design for each four-real-coordinate Phi resonator and calibrate its mass/stiffness scale.',
  'Replace short Timoshenko buffer beams with converged 3-D solid elements; current segment length/radius ratio is only about 1.32–2.65.',
  'Validate E-SG3 core and face-panel node junctions with solid/beam-to-solid submodels, stress concentrations and local buckling.',
  'Derive effective anisotropic stiffness, density and wave speeds from the actual hybrid geometry; current parent E, nu and density are scenario inputs.',
  'Replace assumed modal damping with measured damping; include viscoelastic, plastic, frictional and cohesive damage/delamination models as appropriate.',
  'Run transient pulse/shock simulations and physical tests before any impact-protection, SEA, absorption or strength claim.',
  'Build a fair benchmark with equal total mass AND equal external envelope, identical load locations and boundary conditions.',
 ],
}
(R/'hybrid_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
print('Wrote results/hybrid_summary.json')
print('Main attenuation band:',summary['dynamic_transfer_screen']['principal_3dB_band_at_2pct'])
print('Robust common band:',[common_start,common_end],'MHz')
