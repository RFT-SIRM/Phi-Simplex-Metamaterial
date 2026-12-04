import json,csv
from pathlib import Path
import numpy as np, scipy.sparse as sp
import hybrid_model as hm
root=Path(__file__).resolve().parents[1];out=root/'results'
cad=hm.build_cad_geometry(hm.CORE_ALPHA)
f=np.geomspace(8e6,180e6,260)
mech=hm.build_hybrid_physical(hm.CORE_ALPHA,cad,False,hm.THETA,(1,1,2,2),include_phi_resonators=False)
a=hm.dynamic_inputs_physical(mech);dynm=hm.response_sweep_full(mech,*a[:4],a[4],f,zeta=.02)
Hm=np.asarray(dynm['transfer_abs_m_per_N'])
scales=(0.0001,0.0002,0.0003,0.0005,0.00075,0.001,0.0015,0.002,0.003,0.005)
rows=[]; cache={}
for s in scales:
 m=hm.build_hybrid_physical(hm.CORE_ALPHA,cad,False,hm.THETA,(1,1,2,2),phi_stiffness_scale=s,include_phi_resonators=True)
 a=hm.dynamic_inputs_physical(m);d=hm.response_sweep_full(m,*a[:4],a[4],f,zeta=.02)
 H=np.asarray(d['transfer_abs_m_per_N']); db=20*np.log10(np.maximum(Hm,1e-300)/np.maximum(H,1e-300))
 mask=db>=3; bands=[];i=0
 while i<len(mask):
  if mask[i]:
   j=i
   while j+1<len(mask) and mask[j+1]: j+=1
   bands.append({'start_MHz':float(f[i]/1e6),'end_MHz':float(f[j]/1e6),'width_MHz':float((f[j]-f[i])/1e6),'minimum_dB':float(db[i:j+1].min()),'mean_dB':float(db[i:j+1].mean())})
   i=j+1
  else:i+=1
 # isolated Q+ modes
 r0=m['frame_dofs']; nr=m['resonator_dofs']; Krr=m['K'][r0:r0+nr,r0:r0+nr].toarray();Mrr=m['M'][r0:r0+nr,r0:r0+nr].toarray()
 L=np.linalg.cholesky(Mrr); A=np.linalg.solve(L,Krr);A=np.linalg.solve(L,A.T).T;A=(A+A.T)/2
 pf=np.sqrt(np.maximum(np.linalg.eigvalsh(A),0))/(2*np.pi)
 row={'phi_stiffness_scale':s,'phi_isolated_first_mode_MHz':float(pf[0]/1e6),'phi_isolated_first_8_modes_MHz':(pf[:8]/1e6).tolist(),'median_increment_dB':float(np.median(db)),'p10_increment_dB':float(np.percentile(db,10)),'p90_increment_dB':float(np.percentile(db,90)),'max_increment_dB':float(db.max()),'min_increment_dB':float(db.min()),'best_frequency_MHz':float(f[int(np.argmax(db))]/1e6),'points_ge_3dB':int(mask.sum()),'bands_ge_3dB':bands}
 rows.append(row);cache[s]=(m,H,db)
 print(s,'fphi',round(pf[0]/1e6,1),'med',round(row['median_increment_dB'],2),'max',round(row['max_increment_dB'],2),'bands',bands,flush=True)
# Select widest 3dB band; tie-break on its minimum attenuation.
def score(r):return max((b['width_MHz']*b['minimum_dB'] for b in r['bands_ge_3dB']),default=0)
best=max(rows,key=score);s=best['phi_stiffness_scale'];mxyz,Hxyz,dbx=cache[s]
mz=hm.build_hybrid_physical(hm.CORE_ALPHA,cad,True,hm.THETA,(1,1,2,2),phi_stiffness_scale=s,include_phi_resonators=True)
a=hm.dynamic_inputs_physical(mz);dz=hm.response_sweep_full(mz,*a[:4],a[4],f,zeta=.02)
Hz=np.asarray(dz['transfer_abs_m_per_N']); chir=20*np.log10(np.maximum(Hz,1e-300)/np.maximum(Hxyz,1e-300))
summary={'frequency_grid_MHz':(f/1e6).tolist(),'mechanical_only_reference':'same full geometry and total mass; no independent Phi relative-coordinate subsystem; panel retains all panel mass','screened_phi_stiffness_scales':rows,'selected_by_band_score':best,'selected_XYZ_vs_commonZ':{'median_dB_commonZ_over_XYZ':float(np.median(chir)),'p10_dB':float(np.percentile(chir,10)),'p90_dB':float(np.percentile(chir,90)),'max_dB':float(np.max(chir)),'min_dB':float(np.min(chir)),'mean_abs_dB':float(np.mean(np.abs(chir))),'points_abs_difference_ge_3dB':int(np.sum(np.abs(chir)>=3))}}
json.dump(summary,open(out/'phi_increment_sensitivity.json','w'),indent=2)
with open(out/'phi_increment_selected_response.csv','w',newline='') as fcsv:
 w=csv.writer(fcsv);w.writerow(['frequency_hz','mechanical_only_m_per_N','hybrid_XYZ_m_per_N','hybrid_commonZ_m_per_N','Phi_increment_dB','XYZ_vs_commonZ_dB'])
 for i,ff in enumerate(f):w.writerow([ff,Hm[i],Hxyz[i],Hz[i],20*np.log10(max(Hm[i],1e-300)/max(Hxyz[i],1e-300)),chir[i]])
print('SELECT',s,'score',score(best),'xyz-commonZ',summary['selected_XYZ_vs_commonZ'],flush=True)
