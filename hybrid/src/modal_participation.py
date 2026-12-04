import json
from pathlib import Path
import numpy as np
from scipy.sparse.linalg import eigsh
import hybrid_model as hm
root=Path(__file__).resolve().parents[1]
cad=hm.build_cad_geometry(hm.CORE_ALPHA)
mod=hm.build_hybrid_physical(hm.CORE_ALPHA,cad,False,hm.THETA,(1,1,2,2),phi_stiffness_scale=0.0003,include_phi_resonators=True)
K=mod['K'].tocsr();M=mod['M'].tocsr()
fixed=np.array([6*mod['core']['corners'][1]+d for d in range(6)])
mask=np.ones(K.shape[0],bool);mask[fixed]=False;free=np.where(mask)[0]
Kf=K[free,:][:,free].tocsc();Mf=M[free,:][:,free].tocsc()
vals,vecs=eigsh(Kf,k=20,M=Mf,sigma=0.0,which='LM',return_eigenvectors=True,tol=1e-9)
order=np.argsort(vals);vals=vals[order];vecs=vecs[:,order]
# Normalize modes to unit generalized mass.
for j in range(vecs.shape[1]):
 v=vecs[:,j]; mass=float(np.real(v.conj()@(Mf@v)));vecs[:,j]/=np.sqrt(mass)
# group masks in global DOF indexing
core_dofs=mod['core_dofs']; panel_dofs=mod['panel_dofs'];buffer_dofs=mod['buffer_dofs'];res_dofs=mod['resonator_dofs'];
groups={'core':np.arange(0,core_dofs),'panels':np.arange(core_dofs,core_dofs+panel_dofs),'buffer':np.arange(core_dofs+panel_dofs,core_dofs+panel_dofs+buffer_dofs),'Phi_relative_resonators':np.arange(mod['frame_dofs'],mod['total_dofs'])}
# map global to free local indices
loc={int(g):i for i,g in enumerate(free)}
rows=[]
for j,val in enumerate(vals[:16]):
 v=vecs[:,j]
 Mv=Mf@v;Kv=Kf@v
 mr={};kr={}
 for name,gs in groups.items():
  inds=np.array([loc[int(g)] for g in gs if int(g) in loc],int)
  mr[name]=float(np.real(v[inds].conj()@Mv[inds]))
  kr[name]=float(np.real(v[inds].conj()@Kv[inds]))
 totalM=sum(mr.values());totalK=sum(kr.values())
 rows.append({'mode':j+1,'frequency_MHz':float(np.sqrt(max(val,0))/(2*np.pi)/1e6),'mass_row_partition_fraction':{k:v/totalM for k,v in mr.items()},'stiffness_row_partition_fraction':{k:v/totalK for k,v in kr.items()},'modal_lambda':float(val)})
json.dump({'scope':'modal participation screening based on assembled reduced-order K/M matrices','cases':rows},open(root/'results'/'modal_participation.json','w'),indent=2)
for r in rows[:12]:
 print(r['mode'],round(r['frequency_MHz'],2),{k:round(v,2) for k,v in r['mass_row_partition_fraction'].items()})
