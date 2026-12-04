import json,csv
from pathlib import Path
import numpy as np, scipy.sparse as sp
import hybrid_model as hm
root=Path(__file__).resolve().parents[1]; out=root/'results'
cad=hm.build_cad_geometry(hm.CORE_ALPHA)
alpha_eq,vol_eq,_=hm.solve_equal_mass_alpha(cad['hybrid_union_volume'])
eq_mass=hm.RHO_PARENT*vol_eq*hm.CORE_EDGE_M**3
eq_core=hm.assemble_core(hm.CORE_LEVEL,alpha_eq,hm.CORE_EDGE_M,eq_mass)
Keq=sp.csr_matrix(eq_core['K']); face=hm.core_face_maps(eq_core,1,hm.BUFFER_LENGTH_FRACTION*hm.CORE_EDGE_M)[0]
f=np.geomspace(8e6,180e6,260)
phases=(1,1,2,2)  # best p10-robust code from the 81-code 70-95 MHz screen
dyn_core=hm.response_sweep_core({'K':Keq,'Mdiag':eq_core['Mdiag'],'core':eq_core},face['normal'],f,zeta=.02)
Hcore=np.asarray(dyn_core['transfer_abs_m_per_N'])
# Mechanical-only panel+buffer; same B-rep mass, all panel mass carried by its EB frame.
mech=hm.build_hybrid_physical(hm.CORE_ALPHA,cad,False,hm.THETA,phases,phi_stiffness_scale=1.0,include_phi_resonators=False)
args=hm.dynamic_inputs_physical(mech)
dyn_mech=hm.response_sweep_full(mech,*args[:4],args[4],f,zeta=.02)
Hmech=np.asarray(dyn_mech['transfer_abs_m_per_N'])
# Phi resonators tuned into low-MHz to 100-MHz band based on isolated Q+ eigenvalue scale.
scale=0.0003
xyz=hm.build_hybrid_physical(hm.CORE_ALPHA,cad,False,hm.THETA,phases,phi_stiffness_scale=scale,include_phi_resonators=True)
args=hm.dynamic_inputs_physical(xyz)
dyn_xyz=hm.response_sweep_full(xyz,*args[:4],args[4],f,zeta=.02)
Hxyz=np.asarray(dyn_xyz['transfer_abs_m_per_N'])
com=hm.build_hybrid_physical(hm.CORE_ALPHA,cad,True,hm.THETA,phases,phi_stiffness_scale=scale,include_phi_resonators=True)
args=hm.dynamic_inputs_physical(com)
dyn_com=hm.response_sweep_full(com,*args[:4],args[4],f,zeta=.02)
Hcom=np.asarray(dyn_com['transfer_abs_m_per_N'])

def metrics(ref,resp):
 db=20*np.log10(np.maximum(ref,1e-300)/np.maximum(resp,1e-300))
 mask=db>=3;bands=[];i=0
 while i<len(mask):
  if mask[i]:
   j=i
   while j+1<len(mask) and mask[j+1]:j+=1
   bands.append({'start_MHz':float(f[i]/1e6),'end_MHz':float(f[j]/1e6),'width_MHz':float((f[j]-f[i])/1e6),'min_dB':float(db[i:j+1].min()),'mean_dB':float(db[i:j+1].mean())})
   i=j+1
  else:i+=1
 return {'median_dB':float(np.median(db)),'p10_dB':float(np.percentile(db,10)),'p90_dB':float(np.percentile(db,90)),'max_dB':float(db.max()),'min_dB':float(db.min()),'best_frequency_MHz':float(f[np.argmax(db)]/1e6),'points_ge_3dB':int(mask.sum()),'bands_ge_3dB':bands,'db':db}

m_mech=metrics(Hcore,Hmech);m_xyz=metrics(Hcore,Hxyz);m_com=metrics(Hcore,Hcom);m_phi=metrics(Hmech,Hxyz);m_chiral=metrics(Hcom,Hxyz)
# Stiffness and mode calculations
fixed=np.array([6*xyz['core']['corners'][1]+d for d in range(6)])
fr_xyz=hm.modal_frequencies_full(xyz['K'],xyz['M'],fixed,k=24)[0]
fr_mech=hm.modal_frequencies_full(mech['K'],mech['M'],fixed,k=24)[0]
fr_com=hm.modal_frequencies_full(com['K'],com['M'],fixed,k=24)[0]
eff_xyz=hm.effective_stiffness(xyz['K'],xyz['core'])
eff_mech=hm.effective_stiffness(mech['K'],mech['core'])
eff_eq=hm.effective_stiffness(Keq,eq_core)
base_mass=hm.RHO_PARENT*cad['core_volume']*hm.CORE_EDGE_M**3
base_core=hm.assemble_core(hm.CORE_LEVEL,hm.CORE_ALPHA,hm.CORE_EDGE_M,base_mass)
eff_base=hm.effective_stiffness(sp.csr_matrix(base_core['K']),base_core)

# Positive-definiteness of the full mass matrix M (not just positive diagonal).
_M_dense = xyz['M'].toarray() if hasattr(xyz['M'], 'toarray') else np.asarray(xyz['M'])
try:
    from scipy.linalg import cholesky as _cholesky
    _cholesky(_M_dense, lower=True, check_finite=False)
    _M_cholesky_success = True
except Exception:
    _M_cholesky_success = False
summary={
 'scope':'linear reduced-order harmonic comparison; no transient impact/shock or physical qualification',
 'scenario':{'core_level':1,'panel_level':1,'buffer_steps':hm.BUFFER_STEPS,'buffer_length_fraction':hm.BUFFER_LENGTH_FRACTION,'theta_rad':hm.THETA,'phase_code':''.join(map(str,phases)),'resonator_mass_fraction':hm.RESONATOR_MASS_FRACTION,'phi_stiffness_scale':scale,'damping_ratio':0.02,'frequency_band_MHz':[float(f[0]/1e6),float(f[-1]/1e6)]},
 'equal_total_material_mass_pg':float(xyz['total_mass_kg']*1e15),
 'mass_control':'uniform E-SG3-T core at same core edge length and same total mass; not equal outer envelope because hybrid panels stand proud of core faces',
 'transfer_reference':'same 1 N normal harmonic force and opposite-apex normal displacement; mechanical-only/hybrid forced at panel corner; E-SG3-only forced at corresponding core corner',
 'transfer_metrics_vs_equal_mass_E_SG3':{'mechanical_only_shell_and_buffer':{k:v for k,v in m_mech.items() if k!='db'},'hybrid_Phi_XYZ':{k:v for k,v in m_xyz.items() if k!='db'},'hybrid_Phi_commonZ':{k:v for k,v in m_com.items() if k!='db'}},
 'Phi_increment_vs_mechanical_only':{k:v for k,v in m_phi.items() if k!='db'},
 'XYZ_vs_commonZ_increment':{k:v for k,v in m_chiral.items() if k!='db'},
 'static_finite_cell_Ex_GPa':{'core_20pct':float(eff_base['Ex_Pa']/1e9),'mechanical_only_shell_buffer':float(eff_mech['Ex_Pa']/1e9),'hybrid_Phi':float(eff_xyz['Ex_Pa']/1e9),'equal_mass_uniform_core_same_core_envelope':float(eff_eq['Ex_Pa']/1e9)},
 'first_16_modes_MHz':{'mechanical_only':(fr_mech[:16]/1e6).tolist(),'Phi_XYZ':(fr_xyz[:16]/1e6).tolist(),'Phi_commonZ':(fr_com[:16]/1e6).tolist(),'equal_mass_core':(dyn_core['frequencies_hz'][:16] if 'frequencies_hz' in dyn_core else [])},
 'numerical_checks':{'K_symmetric_XYZ':float(sp.linalg.norm(xyz['K']-xyz['K'].T)),'M_symmetric_XYZ':float(sp.linalg.norm(xyz['M']-xyz['M'].T)),'M_cholesky_success':_M_cholesky_success,'Qplus_min_eigenvalues':xyz['panel_axes']},
}
json.dump(summary,open(out/'hybrid_model_comparison.json','w'),indent=2)
with open(out/'hybrid_model_comparison.csv','w',newline='') as h:
 w=csv.writer(h);w.writerow(['frequency_hz','equal_mass_core_m_per_N','mechanical_only_m_per_N','hybrid_Phi_XYZ_m_per_N','hybrid_Phi_commonZ_m_per_N','mechanical_vs_core_dB','Phi_XYZ_vs_core_dB','Phi_commonZ_vs_core_dB','Phi_XYZ_vs_mechanical_dB','XYZ_vs_commonZ_dB'])
 for i,ff in enumerate(f):
  w.writerow([ff,Hcore[i],Hmech[i],Hxyz[i],Hcom[i],m_mech['db'][i],m_xyz['db'][i],m_com['db'][i],m_phi['db'][i],m_chiral['db'][i]])
print(json.dumps({k:summary[k] for k in ['equal_total_material_mass_pg','transfer_metrics_vs_equal_mass_E_SG3','Phi_increment_vs_mechanical_only','XYZ_vs_commonZ_increment','static_finite_cell_Ex_GPa','first_16_modes_MHz']},indent=2))
