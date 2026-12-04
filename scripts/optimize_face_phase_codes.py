#!/usr/bin/env python3
"""Enumerate the 3^4 face phase codes at a selected spectral design point."""
from __future__ import annotations
import csv, itertools, json, math, sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from phi_simplex import model

# The strongest relative shift found in the coarse grid is tested first.
DESIGN={"core_m":2,"surf_m":1,"theta":math.pi,"eta":0.02}

def main():
    K0,M0,meta0=model.build_coupled_system(**DESIGN,control=True)
    control=model.generalized_eigenvalues(K0,M0)
    f0=math.sqrt(max(float(control[0]),0.0))
    rows=[]
    for phase in itertools.product(range(3),repeat=4):
        K,M,meta=model.build_coupled_system(**DESIGN,control=False,face_phase_shifts=phase)
        ev=model.generalized_eigenvalues(K,M)
        f=math.sqrt(max(float(ev[0]),0.0))
        rows.append({
            "face_phase_shifts":"".join(map(str,phase)),
            "lambda_min_xyz":float(ev[0]),
            "lambda_min_common_z":float(control[0]),
            "frequency_min_xyz":f,
            "frequency_min_common_z":f0,
            "frequency_ratio":f/f0,
            "kramers_pair_error":model.kramers_pair_error(ev),
            "min_eigenvalue":float(ev[0]),
        })
    rows.sort(key=lambda x:(x["frequency_ratio"],x["lambda_min_xyz"]),reverse=True)
    out=ROOT/'results'/'face_phase_code_search.csv'
    with out.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)
    summary={"design":DESIGN,"codes_tested":len(rows),"control_frequency":f0,
             "best":rows[0],"worst":rows[-1],
             "top_10":rows[:10],
             "scope_note":"Dimensionless lowest-frequency ratio only; not strength."}
    (ROOT/'results'/'face_phase_code_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))

if __name__=='__main__':main()
