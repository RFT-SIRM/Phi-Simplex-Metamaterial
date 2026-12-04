#!/usr/bin/env python3
"""Audit the sandbox hybrid deliverable without rerunning the expensive screens."""
from __future__ import annotations
import csv,json,hashlib,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
RES=ROOT/'results';SRC=ROOT/'src';FIG=ROOT/'figures';CAD=ROOT/'cad'
required=[
 'hybrid_cad_geometry.json','hybrid_cad_export.json','hybrid_model_comparison.json',
 'hybrid_model_comparison.csv','phi_increment_sensitivity.json','phase_code_hybrid_search.json',
 'phase_code_hybrid_search.csv','damping_sensitivity.json','modal_participation.json',
 'graded_buffer_acoustics.json','graded_buffer_acoustics.csv','hybrid_summary.json'
]
missing=[x for x in required if not (RES/x).is_file()]
assert not missing, f'Missing result files: {missing}'
comp=json.loads((RES/'hybrid_model_comparison.json').read_text())
assert comp['scenario']['phase_code']=='1122'
assert abs(comp['scenario']['phi_stiffness_scale']-0.0003)<1e-12
assert len(list(csv.DictReader((RES/'hybrid_model_comparison.csv').open())))==260
phase=json.loads((RES/'phase_code_hybrid_search.json').read_text())
assert len(phase['all_81'])==81
assert phase['best_robust']['phase_code']=='1122'
assert len(list(csv.DictReader((RES/'phase_code_hybrid_search.csv').open())))==81
modal=json.loads((RES/'modal_participation.json').read_text())
assert len(modal['cases'])>=12
assert modal['cases'][3]['mass_row_partition_fraction']['Phi_relative_resonators']>0.95
D=json.loads((RES/'damping_sensitivity.json').read_text())
assert [x['target_modal_damping_ratio'] for x in D['cases']]==[0.01,0.02,0.05]
assert all(any(b['min_dB']>=3 for b in x['bands_ge_3dB']) for x in D['cases'])
ac=json.loads((RES/'graded_buffer_acoustics.json').read_text())
assert ac['max_lossless_energy_balance_error']<1e-10
exp=json.loads((RES/'hybrid_cad_export.json').read_text())
assert exp['hybrid_union_valid'] and exp['hybrid_solid_count']==1
assert exp['cad_export']['step_reimport_valid']
assert not exp['cad_export']['stl_watertight']
figs=['hybrid_topology.png','phi_resonator_transfer.png','damping_band_sensitivity.png','hybrid_mass_budget.png','static_stiffness_tradeoff.png','buffer_reflection_screen.png','modal_participation.png']
assert all((FIG/x).is_file() for x in figs)
# Source syntax and JSON validity.
import py_compile
for p in SRC.glob('*.py'): py_compile.compile(str(p),doraise=True)
for p in RES.glob('*.json'): json.loads(p.read_text())
print('PACKAGE AUDIT: PASS')
print('required results:',len(required),'phase cases:',len(phase['all_81']),'modal cases:',len(modal['cases']),'figures:',len(figs))
