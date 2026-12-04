import json
from pathlib import Path
import numpy as np
import hybrid_model as hm
root=Path(__file__).resolve().parents[1]
cad=hm.build_cad_geometry(hm.CORE_ALPHA)
f=np.geomspace(8e6,180e6,420)
mech=hm.build_hybrid_physical(hm.CORE_ALPHA,cad,False,hm.THETA,(1,1,2,2),include_phi_resonators=False)
a=hm.dynamic_inputs_physical(mech)
rows=[]
for zeta in (0.01,0.02,0.05):
 dm=hm.response_sweep_full(mech,*a[:4],a[4],f,zeta=zeta)
 Hm=np.asarray(dm['transfer_abs_m_per_N'])
 active=hm.build_hybrid_physical(hm.CORE_ALPHA,cad,False,hm.THETA,(1,1,2,2),phi_stiffness_scale=0.0003,include_phi_resonators=True)
 aa=hm.dynamic_inputs_physical(active)
 dh=hm.response_sweep_full(active,*aa[:4],aa[4],f,zeta=zeta)
 H=np.asarray(dh['transfer_abs_m_per_N'])
 db=20*np.log10(np.maximum(Hm,1e-300)/np.maximum(H,1e-300))
 mask=db>=3
 bands=[];i=0
 while i<len(mask):
  if mask[i]:
   j=i
   while j+1<len(mask) and mask[j+1]:j+=1
   bands.append({'start_MHz':float(f[i]/1e6),'end_MHz':float(f[j]/1e6),'width_MHz':float((f[j]-f[i])/1e6),'min_dB':float(db[i:j+1].min()),'mean_dB':float(db[i:j+1].mean())})
   i=j+1
  else:i+=1
 rows.append({'target_modal_damping_ratio':zeta,'median_increment_dB':float(np.median(db)),'p10_increment_dB':float(np.percentile(db,10)),'p90_increment_dB':float(np.percentile(db,90)),'max_increment_dB':float(db.max()),'min_increment_dB':float(db.min()),'points_ge_3dB':int(mask.sum()),'bands_ge_3dB':bands})
 print(zeta,rows[-1],flush=True)
json.dump({'scope':'damping sensitivity of Phi resonator contribution relative to the same core/panel/buffer structure without Phi relative DOFs','phi_stiffness_scale':0.0003,'frequency_grid_MHz':(f/1e6).tolist(),'cases':rows},open(root/'results'/'damping_sensitivity.json','w'),indent=2)
