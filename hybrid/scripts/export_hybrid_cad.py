#!/usr/bin/env python3
"""Rebuild normalized B-rep metrics and export a micron-scale STEP/STL."""
from __future__ import annotations
import json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import hybrid_model as hm

out=ROOT/'results'; cad_dir=ROOT/'cad'
cad_unit=hm.build_cad_geometry(hm.CORE_ALPHA)
edge_mm=hm.CORE_EDGE_M*1e3
cad_export=hm.build_cad_geometry(
    hm.CORE_ALPHA, edge_unit=edge_mm, export_dir=cad_dir,
    export_stem='e_sg3_phi_hybrid_core_edge_3p1746um'
)
(out/'hybrid_cad_geometry.json').write_text(json.dumps(cad_unit,indent=2)+'\n')
(out/'hybrid_cad_export.json').write_text(json.dumps(cad_export,indent=2)+'\n')
assert cad_unit['hybrid_union_valid'] and cad_unit['hybrid_solid_count']==1
assert cad_export['hybrid_union_valid'] and cad_export['hybrid_solid_count']==1
assert cad_export['cad_export']['step_reimport_valid']
print(json.dumps({
 'unit_edge_core_density':cad_unit['core_volume']/cad_unit['tetra_volume'],
 'hybrid_volume_over_core_tetra_reference':cad_unit['hybrid_union_volume']/cad_unit['tetra_volume'],
 'step':cad_export['cad_export'],
 'bbox_mm':cad_export['hybrid_bounding_box'],
},indent=2))
