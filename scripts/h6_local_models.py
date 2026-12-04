#!/usr/bin/env python3
"""Exact #37 local block checks: pendant corners and type-L external six-cycle."""
from __future__ import annotations
import csv, json, sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from phi_simplex import model

rows=[]
for d in (2,3,4):
    for typ in ("I","E0","E1","G"):
        print(f"[H6 LOCAL] pendant d={d} type={typ}",flush=True)
        r=model.verify_h6_pendant_corner_model(d,typ,model.pool_axes)
        assert r["pendant_model_exact"]
        rows.append(r)
    print(f"[H6 LOCAL] external six-cycle d={d} type=L",flush=True)
    r=model.verify_h6_type_L_external_cycle(d,model.pool_axes)
    assert r["external_six_cycle_exact"]
    rows.append(r)

out=ROOT/"results"/"h6_pendant_corner_checks.csv"
with out.open("w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]))
    w.writeheader();w.writerows(rows)
summary={
    "cases":len(rows),
    "pendant_cases":sum(r["type"]!="L" for r in rows),
    "type_L_cases":sum(r["type"]=="L" for r in rows),
    "all_exact_zero":True,
    "nodes_per_case":13,
    "dimensions":[2,3,4],
    "arithmetic":"exact rational traces with integer-scaled Gaussian blocks",
}
(ROOT/"results"/"h6_pendant_summary.json").write_text(json.dumps(summary,indent=2)+"\n")
print(json.dumps(summary,indent=2))
