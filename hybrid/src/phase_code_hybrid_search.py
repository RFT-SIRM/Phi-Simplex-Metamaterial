import itertools,json,csv
from pathlib import Path
import numpy as np
import hybrid_model as hm
root=Path(__file__).resolve().parents[1];out=root/'results'
cad=hm.build_cad_geometry(hm.CORE_ALPHA)
f=np.geomspace(70e6,95e6,90)
mech=hm.build_hybrid_physical(hm.CORE_ALPHA,cad,False,hm.THETA,hm.FACE_PHASE_CODE,include_phi_resonators=False)
a=hm.dynamic_inputs_physical(mech);dm=hm.response_sweep_full(mech,*a[:4],a[4],f,zeta=.02)
Hm=np.asarray(dm['transfer_abs_m_per_N'])
rows=[];cache={}
for phases in itertools.product(range(3),repeat=4):
 m=hm.build_hybrid_physical(hm.CORE_ALPHA,cad,False,hm.THETA,phases,phi_stiffness_scale=0.0003,include_phi_resonators=True)
 a=hm.dynamic_inputs_physical(m);d=hm.response_sweep_full(m,*a[:4],a[4],f,zeta=.02)
 H=np.asarray(d['transfer_abs_m_per_N']);db=20*np.log10(np.maximum(Hm,1e-300)/np.maximum(H,1e-300))
 row={'phase_code':''.join(map(str,phases)),'mean_increment_dB':float(db.mean()),'median_increment_dB':float(np.median(db)),'minimum_increment_dB':float(db.min()),'p10_increment_dB':float(np.percentile(db,10)),'maximum_increment_dB':float(db.max()),'points_ge_3dB':int(np.sum(db>=3)),'points_le_minus_3dB':int(np.sum(db<=-3))}
 rows.append(row);cache[phases]=(m,H,db)
# Best robust: max 10th percentile, tie by mean; also best mean.
best_robust=max(rows,key=lambda r:(r['p10_increment_dB'],r['mean_increment_dB']))
best_mean=max(rows,key=lambda r:(r['mean_increment_dB'],r['p10_increment_dB']))
def code_tuple(s):return tuple(int(x) for x in s)
for kind,rec in [('robust',best_robust),('mean',best_mean),('default',next(r for r in rows if r['phase_code']=='0202'))]:
 phases=code_tuple(rec['phase_code']);m,H,db=cache[phases]
 z=hm.build_hybrid_physical(hm.CORE_ALPHA,cad,True,hm.THETA,phases,phi_stiffness_scale=0.0003,include_phi_resonators=True)
 a=hm.dynamic_inputs_physical(z);dz=hm.response_sweep_full(z,*a[:4],a[4],f,zeta=.02)
 Hc=np.asarray(dz['transfer_abs_m_per_N']);zcomp=20*np.log10(np.maximum(Hc,1e-300)/np.maximum(H,1e-300))
 rec[f'{kind}_XYZ_vs_commonZ']={'median_dB_commonZ_over_XYZ':float(np.median(zcomp)),'mean_abs_dB':float(np.mean(np.abs(zcomp))),'p10_dB':float(np.percentile(zcomp,10)),'p90_dB':float(np.percentile(zcomp,90)),'max_abs_dB':float(np.max(np.abs(zcomp)))}
# Save sorted top 15 and complete 81 rows.
rows_sorted=sorted(rows,key=lambda r:(r['p10_increment_dB'],r['mean_increment_dB']),reverse=True)
summary={'scope':'finite enumeration of 81 four-panel phase codes in the reduced-order hybrid, target band 70–95 MHz, 2% modal-damping scenario','theta_rad':hm.THETA,'phi_stiffness_scale':0.0003,'resonator_mass_fraction':hm.RESONATOR_MASS_FRACTION,'mechanical_only_reference':'same core/panel/graded-buffer mass and geometry, with no relative Phi resonator subsystem','target_band_MHz':[70,95],'best_robust':best_robust,'best_mean':best_mean,'default_0202':next(r for r in rows if r['phase_code']=='0202'),'top_15':rows_sorted[:15],'all_81':rows_sorted}
json.dump(summary,open(out/'phase_code_hybrid_search.json','w'),indent=2)
with open(out/'phase_code_hybrid_search.csv','w',newline='') as fcsv:
 fields=['phase_code','mean_increment_dB','median_increment_dB','minimum_increment_dB','p10_increment_dB','maximum_increment_dB','points_ge_3dB','points_le_minus_3dB']
 w=csv.DictWriter(fcsv,fieldnames=fields);w.writeheader();w.writerows([{k:r[k] for k in fields} for r in rows_sorted])
print(json.dumps({'best_robust':best_robust,'best_mean':best_mean,'default':summary['default_0202'],'top3':rows_sorted[:3]},indent=2))
