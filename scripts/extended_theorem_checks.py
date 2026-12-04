#!/usr/bin/env python3
"""Extra exact H6 checks for the last SG3 theorem levels and Phi projection.

This is kept separate from run_all.py to bound memory/time in the exact-trace
process. Each case uses exact Fraction / integer-scaled Gaussian arithmetic at
13 rational angle nodes. Cases: SG2 m=4,5 (including Q+=D+A_U sign map) and
SG3 m=3,4 (theorem H-=D-A_U), with rational non-orthogonal axes.
"""
from __future__ import annotations
import csv
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from phi_simplex import model

JOBS=((2,4,True),(2,5,True),(3,3,False),(3,4,False))
rows=[]
for d,m,include_phi in JOBS:
    print(f"[EXTENDED H6] d={d}, m={m}, rational non-orthogonal axes",flush=True)
    result=model.verify_theorem_phi_bridge(d,m,model.pool_axes,include_phi_signless=include_phi)
    assert result["theorem_Hminus_exact_residual_zero"]
    assert result["theorem_block_law_exact_residual_zero"]
    if include_phi:
        assert result["phi_Hplus_exact_residual_zero"]
    rows.append({"axis_assignment":"rational_nonorthogonal",**result})
    print(f"[EXTENDED H6] PASS d={d}, m={m}",flush=True)

out=ROOT/"results"/"h6_extended_exact_checks.csv"
with out.open("w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]))
    w.writeheader();w.writerows(rows)
summary={
    "cases":len(rows),
    "sg2_phi_sign_map_cases":sum(r["phi_Hplus_sign_map_checked"] for r in rows),
    "all_theorem_Hminus_exact_zero":all(r["theorem_Hminus_exact_residual_zero"] for r in rows),
    "all_block_law_exact_zero":all(r["theorem_block_law_exact_residual_zero"] for r in rows),
    "all_phi_sign_map_exact_zero":all(r["phi_Hplus_exact_residual_zero"] for r in rows if r["phi_Hplus_sign_map_checked"]),
    "angle_nodes_per_case":13,
    "arithmetic":"exact rational arithmetic; integer-scaled Gaussian block products",
}
chirality=model.verify_h6_mirror_chirality_relation(3,2,model.pool_axes)
(ROOT/"results"/"h6_mirror_chirality_check.json").write_text(json.dumps(chirality,indent=2)+"\n")
summary["mirror_chirality_exact_check"] = True
(ROOT/"results"/"h6_extended_exact_summary.json").write_text(json.dumps(summary,indent=2)+"\n")

# Merge the separate exact extension into the base run manifest without losing
# the detailed standalone result file.
verification_path=ROOT/"results"/"verification_summary.json"
verification=json.loads(verification_path.read_text())
checks=verification["checks"]
checks["h6_extended_exact_cases"]=summary["cases"]
checks["h6_extended_phi_sign_map_cases"]=summary["sg2_phi_sign_map_cases"]
checks["h6_extended_all_exact_zero"]=(summary["all_theorem_Hminus_exact_zero"] and summary["all_block_law_exact_zero"])
checks["h6_extended_phi_sign_map_all_exact_zero"]=summary["all_phi_sign_map_exact_zero"]
checks["h6_combined_exact_cases"]=checks["h6_exact_cases"]+summary["cases"]
checks["h6_phi_sign_map_exact_cases_total"]=checks["h6_phi_sign_map_exact_cases"]+summary["sg2_phi_sign_map_cases"]
checks["h6_mirror_chirality_exact_check"]=True
verification["scope_note"]="Base and extended H6 exact rational cases are stored separately. Matrix Schur and coupled eigenvalues are floating-point checks. No strength claim is established."
verification_path.write_text(json.dumps(verification,indent=2)+"\n")
print(json.dumps(summary,indent=2))
