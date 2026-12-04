#!/usr/bin/env python3
"""Generate figures from the final selected hybrid result tables."""
from __future__ import annotations
import csv,json,sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Line3DCollection

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import hybrid_model as hm
OUT=ROOT/'figures'; RES=ROOT/'results'; OUT.mkdir(exist_ok=True)

def read_csv(name):
    with (RES/name).open(newline='') as f:return list(csv.DictReader(f))

# 1. Assembled topology: E-SG3-T core, four SG2 panels, twelve eight-step buffers.
fig=plt.figure(figsize=(12,9));ax=fig.add_subplot(111,projection='3d')
edge=hm.CORE_EDGE_M
V,E,_=hm.sg_simplex_graph(3,1);tet=hm.regular_tetrahedron(edge);P=hm.embed_barycentric(V,1,tet)
for a,b in E:
    ax.plot(*np.array([P[a],P[b]]).T,color='#253858',lw=2.4,zorder=2)
ax.scatter(P[:,0],P[:,1],P[:,2],color='#253858',s=20,depthshade=False)
core=hm.assemble_core(1,hm.CORE_ALPHA,edge,1.0)
faces=hm.core_face_maps(core,1,hm.BUFFER_LENGTH_FRACTION*edge)
seg_len=hm.BUFFER_LENGTH_FRACTION*edge/hm.BUFFER_STEPS
radii=np.geomspace(core['radius'],core['radius']*hm.PANEL_RADIUS_FACTOR,hm.BUFFER_STEPS)
face_cols=['#d97706','#0f766e','#7c3aed','#c2410c']
for fi,face in enumerate(faces):
    pts=face['panel_points'];
    for a,b in face['E']:
        ax.plot(*np.array([pts[a],pts[b]]).T,color=face_cols[fi],lw=2.3,alpha=.95,zorder=3)
    ax.scatter(pts[:,0],pts[:,1],pts[:,2],color=face_cols[fi],s=17,depthshade=False)
    for node in face['port_nodes']:
        ci=face['core_ids'][node];start=P[ci];direction=face['normal']
        for j in range(hm.BUFFER_STEPS):
            p0=start+j*seg_len*direction;p1=start+(j+1)*seg_len*direction
            ax.plot(*np.array([p0,p1]).T,color='#198754',lw=1.3+2.0*radii[j]/radii[0],alpha=.9,zorder=4)
ax.set_title('E-SG3 / Phi-SG2 hybrid topology with 8-stage graded buffers',pad=18)
ax.set_xlabel('x (m)');ax.set_ylabel('y (m)');ax.set_zlabel('z (m)')
ax.set_box_aspect((1,1,1));ax.view_init(elev=22,azim=34)
fig.tight_layout();fig.savefig(OUT/'hybrid_topology.png',dpi=220);plt.close(fig)

# 2. Resonator incremental transfer function: positive dB means less core displacement.
rows=read_csv('hybrid_model_comparison.csv')
f=np.array([float(r['frequency_hz']) for r in rows])/1e6
db=np.array([float(r['Phi_XYZ_vs_mechanical_dB']) for r in rows])
fig,ax=plt.subplots(figsize=(11,6))
ax.plot(f,db,lw=1.9,label='Phi resonators vs same mechanical shell + buffer')
ax.axhline(3,color='black',ls='--',lw=1,label='3 dB attenuation threshold')
ax.axhline(0,color='grey',lw=.8)
ax.axvspan(72.19,83.40,alpha=.16,label='Selected attenuation band')
ax.set_xscale('log');ax.set_xlabel('Frequency (MHz)');ax.set_ylabel('Core transfer reduction (dB)')
ax.set_title('Incremental effect of Phi relative resonators (2% damping scenario)')
ax.grid(True,which='both',alpha=.25);ax.legend();fig.tight_layout()
fig.savefig(OUT/'phi_resonator_transfer.png',dpi=220);plt.close(fig)

# 3. Damping sensitivity for the attenuation window.
d=json.loads((RES/'damping_sensitivity.json').read_text())
fig,ax=plt.subplots(figsize=(10,5.8))
for case in d['cases']:
    z=case['target_modal_damping_ratio']*100
    for j,b in enumerate(case['bands_ge_3dB']):
        ax.plot([b['start_MHz'],b['end_MHz']],[z,z],lw=7,solid_capstyle='butt',alpha=.8,
                label=f'{z:g}% damping' if j==0 else None)
        ax.text((b['start_MHz']+b['end_MHz'])/2,z+0.7,f"{b['min_dB']:.1f} dB",ha='center',fontsize=8)
ax.set_xlabel('Frequency (MHz)');ax.set_ylabel('Assumed modal damping (%)')
ax.set_title('Frequency bands with at least 3 dB additional attenuation from Phi')
ax.set_yticks([1,2,5]);ax.grid(True,axis='x',alpha=.25);ax.legend();fig.tight_layout()
fig.savefig(OUT/'damping_band_sensitivity.png',dpi=220);plt.close(fig)

# 4. Mass budget from the physical B-rep model.
summary=json.loads((RES/'hybrid_model_comparison.json').read_text())
geo=json.loads((RES/'hybrid_summary.json').read_text()) if (RES/'hybrid_summary.json').exists() else {}
# derive directly from current CAD volumes and parent density
cad=json.loads((RES/'hybrid_cad_geometry.json').read_text())
scale=edge**3*hm.RHO_PARENT*1e15
masses=np.array([cad['core_volume'],cad['panel_union_volume'],cad['hybrid_union_volume']-cad['core_volume']-cad['panel_union_volume']])*scale
fig,ax=plt.subplots(figsize=(8,5.2))
labels=['E-SG3 core','Four SG2 panels','12 graded buffers']
ax.bar(labels,masses)
for i,v in enumerate(masses):ax.text(i,v+max(masses)*.02,f'{v:.2f} pg',ha='center')
ax.set_ylabel('Mass (pg)');ax.set_title('Hybrid material mass budget (E=300 GPa parent-density scenario)')
ax.grid(True,axis='y',alpha=.25);fig.tight_layout()
fig.savefig(OUT/'hybrid_mass_budget.png',dpi=220);plt.close(fig)

# 5. Static finite-cell comparison — not periodic homogenization.
static=summary['static_finite_cell_Ex_GPa']
fig,ax=plt.subplots(figsize=(8.5,5.2))
labels=['20% E-SG3 core','Core + panels + buffer','Equal-mass thicker E-SG3 core']
vals=[static['core_20pct'],static['hybrid_Phi'],static['equal_mass_uniform_core_same_core_envelope']]
ax.bar(labels,vals)
for i,v in enumerate(vals):ax.text(i,v+max(vals)*.02,f'{v:.1f} GPa',ha='center')
ax.set_ylabel('Finite-cell apparent Ex (GPa)');ax.set_title('Static stiffness screen under the stated affine-corner boundary conditions')
ax.tick_params(axis='x',labelrotation=10);ax.grid(True,axis='y',alpha=.25);fig.tight_layout()
fig.savefig(OUT/'static_stiffness_tradeoff.png',dpi=220);plt.close(fig)

# 6. Longitudinal buffer reflection screen.
buf=read_csv('graded_buffer_acoustics.csv')
fb=np.array([float(r['frequency_hz']) for r in buf])/1e6
R=np.array([float(r['reflection_energy_fraction']) for r in buf])
fig,ax=plt.subplots(figsize=(9,5.5))
ax.semilogx(fb,100*R,lw=2,label='8-stage buffer')
ax.axhline(36,color='black',ls='--',lw=1,label='Abrupt area-step reference (36%)')
ax.axvspan(15,100,color='orange',alpha=.12,label='Resonator operating band')
ax.set_xlabel('Frequency (MHz)');ax.set_ylabel('Reflected energy (%)')
ax.set_title('Lossless 1-D longitudinal reflection screen')
ax.grid(True,which='both',alpha=.25);ax.legend();fig.tight_layout()
fig.savefig(OUT/'buffer_reflection_screen.png',dpi=220);plt.close(fig)

# 7. Modal partition for the first 16 modes.
mod=json.loads((RES/'modal_participation.json').read_text())
case=mod['cases'];x=np.arange(1,len(case)+1)
names=['core','panels','buffer','Phi_relative_resonators']
keys=names;data=np.array([[r['mass_row_partition_fraction'][k] for r in case] for k in keys])
fig,ax=plt.subplots(figsize=(10,5.5));bottom=np.zeros(len(case))
for name,vals in zip(names,data):
    ax.bar(x,vals,bottom=bottom,label=name);bottom+=vals
ax.set_xlabel('Mode number');ax.set_ylabel('Modal mass partition')
ax.set_title('Where the first 16 hybrid modes reside')
ax.set_xticks(x);ax.set_ylim(0,1);ax.legend(ncol=2);ax.grid(True,axis='y',alpha=.2);fig.tight_layout()
fig.savefig(OUT/'modal_participation.png',dpi=220);plt.close(fig)

print('Figures generated:',len(list(OUT.glob('*.png'))))
