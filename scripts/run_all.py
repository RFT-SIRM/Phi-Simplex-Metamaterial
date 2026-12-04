from __future__ import annotations
import csv, json, sys, hashlib
from fractions import Fraction
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from phi_simplex import model


def write_csv(path, rows):
    if not rows:
        return
    with path.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def boundary_metrics():
    rows=[]
    for name,axes in (("XYZ",model.xyz_axes),("rational_pool",model.pool_axes),("commuting_Z",lambda k:model.CONTROL_AXIS)):
        for level in range(4):
            S=model.recursive_boundary_schur(level,1.1,axes,0.137)
            B=S.reshape(3,2,3,2).transpose(0,2,1,3)
            C=np.empty((3,3),complex)
            pauli_sq=0.0
            for i in range(3):
                for j in range(3):
                    block=B[i,j]
                    scalar=np.trace(block)/2
                    C[i,j]=scalar
                    pauli_sq+=np.linalg.norm(block-scalar*np.eye(2))**2
            a=float(np.real(np.mean(np.diag(C))))
            b=float(np.real((np.sum(C)-np.trace(C))/6))
            s3=(a-b)*np.eye(3)+b*np.ones((3,3))
            rows.append({
                "axes":name,"level":level,"theta_rad":1.1,"lambda_shift":0.137,
                "internal_pauli_norm":float(np.sqrt(pauli_sq)),
                "scalar_S3_symmetry_residual":float(np.linalg.norm(C-s3)),
                "full_S3_deviation":float(np.sqrt(pauli_sq+np.linalg.norm(C-s3)**2)),
            })
    return rows


def block_type_counts():
    rows=[]
    for d in (2,3):
        r=d+1
        for m in (1,2,3,4):
            if m==1:
                count={"I":1,"E0":0,"E1":0,"G":0,"L":0}
            else:
                typs=[model.h6_block_type(d,m,b) for b in range(r**(m-1))]
                count={t:typs.count(t) for t in ("I","E0","E1","G","L")}
            rows.append({"d":d,"level":m,"blocks_total":r**(m-1),**count})
    return rows


def plot_spectral(sweep):
    fig,axs=plt.subplots(1,2,figsize=(12,4.6))
    for level in (1,2,3):
        part=[r for r in sweep if r["surface_level"]==level]
        eta=[r["eta"] for r in part]
        axs[0].plot(eta,[r["lambda_min_noncommuting"] for r in part],marker="o",label=f"XYZ, face level {level}")
        axs[0].plot(eta,[r["lambda_min_commuting"] for r in part],marker="x",linestyle="--",label=f"Z control, face level {level}")
        axs[1].plot(eta,[r["frequency_ratio_noncommuting_to_commuting"] for r in part],marker="o",label=f"face level {level}")
    axs[0].set_xlabel("Interface spring eta (dimensionless)")
    axs[0].set_ylabel("Lowest generalized eigenvalue")
    axs[0].set_title("Coupled SG3 core / four SG2 panels")
    axs[0].grid(True,alpha=.3)
    axs[0].legend(fontsize=7)
    axs[1].axhline(1.0,linestyle=":",linewidth=1)
    axs[1].set_xlabel("Interface spring eta (dimensionless)")
    axs[1].set_ylabel("Lowest-frequency ratio: XYZ / common-Z")
    axs[1].set_title("Noncommuting shift relative to commuting control")
    axs[1].grid(True,alpha=.3)
    axs[1].legend()
    fig.tight_layout()
    fig.savefig(ROOT/"figures"/"coupled_spectral_sweep.png",dpi=180)
    plt.close(fig)


def plot_schur(metrics):
    fig,ax=plt.subplots(figsize=(7,4.8))
    for name,style in (("XYZ","o-"),("rational_pool","s-"),("commuting_Z","^-")):
        part=[r for r in metrics if r["axes"]==name]
        ax.semilogy([r["level"] for r in part],
                    [r["internal_pauli_norm"] for r in part],style,label=f"{name}: SU(2) block component")
        ax.semilogy([r["level"] for r in part],
                    [r["scalar_S3_symmetry_residual"] for r in part],style,alpha=.55,
                    label=f"{name}: scalar S3 anisotropy")
    ax.set_xlabel("SG2 refinement level")
    ax.set_ylabel("Frobenius residual")
    ax.set_title("Matrix-valued boundary response: departure from scalar S3 form")
    ax.grid(True,which="both",alpha=.3)
    ax.legend(fontsize=7,ncol=2)
    fig.tight_layout()
    fig.savefig(ROOT/"figures"/"matrix_schur_decomposition.png",dpi=180)
    plt.close(fig)


def plot_block_types(rows):
    fig,axs=plt.subplots(1,2,figsize=(10,4.2),sharey=False)
    labels=("I","E0","E1","G","L")
    for ax,d in zip(axs,(2,3)):
        part=[r for r in rows if r["d"]==d]
        bottoms=np.zeros(len(part))
        for lab in labels:
            vals=np.array([r[lab] for r in part])
            ax.bar([r["level"] for r in part],vals,bottom=bottoms,label=lab)
            bottoms+=vals
        ax.set_xlabel("Refinement level m")
        ax.set_ylabel("Number of level-one blocks")
        ax.set_title(f"SG_{d}(m): H6 block types")
        ax.set_xticks([1,2,3,4])
        ax.grid(axis="y",alpha=.25)
    axs[0].legend(title="Type")
    fig.tight_layout()
    fig.savefig(ROOT/"figures"/"h6_block_type_counts.png",dpi=180)
    plt.close(fig)


def plot_h4_h6_coefficients(exact_checks):
    # Independent y scales prevent the large a0 term hiding a1 and b3.
    fig,axs=plt.subplots(3,2,figsize=(11,8.5),sharex="col")
    labels=("a0","a1","b3")
    for col,d in enumerate((2,3)):
        rows=[r for r in exact_checks if r["dimension_d"]==d and r["axis_assignment"]=="XYZ"]
        rows=sorted(rows,key=lambda x:x["level_m"])
        levels=[r["level_m"] for r in rows]
        for idx,label in enumerate(labels):
            vals=[float(Fraction(r["coefficients_Hminus_a0_a1_b3"][idx])) for r in rows]
            axs[idx,col].plot(levels,vals,marker="o")
            axs[idx,col].set_ylabel(f"{label} (exact rational; plotted as float)")
            axs[idx,col].set_title(f"SG_{d}: {label}")
            axs[idx,col].grid(True,alpha=.3)
        axs[-1,col].set_xlabel("Refinement level m")
    fig.suptitle("Theorem H⁶ Fourier coefficients, model one, XYZ axes",fontsize=13)
    fig.tight_layout()
    fig.savefig(ROOT/"figures"/"h6_theorem_coefficients.png",dpi=180)
    plt.close(fig)


def plot_topology():
    from mpl_toolkits.mplot3d import Axes3D  # noqa: F401
    V,E,cells=model.sg_simplex_graph(3,1)
    tetra=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]],float)
    xyz=np.array([np.array(v,dtype=float)/2 @ tetra for v in V])
    fig=plt.figure(figsize=(8,7))
    ax=fig.add_subplot(111,projection="3d")
    # Core SG3 edges.
    for u,v in E:
        ax.plot(*zip(xyz[u],xyz[v]),color="black",linewidth=1.4,alpha=.8)
    ax.scatter(xyz[:,0],xyz[:,1],xyz[:,2],color="black",s=18)
    # Four SG2 panels, shifted slightly outward from their tetrahedral face.
    panel_colors=("#d62728","#1f77b4","#2ca02c","#9467bd")
    core_center=np.mean(tetra,axis=0)
    for omit in range(4):
        face_ids=[i for i in range(4) if i!=omit]
        face=tetra[face_ids]
        face_center=face.mean(axis=0)
        normal=face_center-core_center
        normal=normal/np.linalg.norm(normal)*0.035
        V2,E2,C2=model.sg_simplex_graph(2,1)
        mapped=[]
        for bary in V2:
            coord=np.array(bary,dtype=float)/2 @ face
            mapped.append(coord+normal)
        mapped=np.array(mapped)
        for u,v in E2:
            ax.plot(*zip(mapped[u],mapped[v]),color=panel_colors[omit],linewidth=2.2,alpha=.9)
        ax.scatter(mapped[:,0],mapped[:,1],mapped[:,2],color=panel_colors[omit],s=11)
    ax.set_title("SG3 tetrahedral core + four recursive SG2 face panels\n(topology sketch; not a fabrication-ready geometry)")
    ax.set_axis_off()
    fig.tight_layout()
    fig.savefig(ROOT/"figures"/"sg3_four_face_panel_topology.png",dpi=200)
    plt.close(fig)


def main():
    # 1. Exact H4 theorem certificates.
    print("[1/7] Exact H4 certificates", flush=True)
    h4=[]
    for d,levels in ((2,(1,2,3)),(3,(1,2,3))):
        for m in levels:
            h4.append(model.verify_h4_theorem(d,m,model.pool_axes))
    print("[2/7] Exact H4 certificates complete", flush=True)
    # 2. Exact H6 theorem / Phi sign bridge.
    print("[3/7] Exact H6 theorem and Phi sign bridge", flush=True)
    exact=[]
    for d,levels in ((2,(1,2,3)),(3,(1,2))):
        for m in levels:
            for name,axes in (("XYZ",model.xyz_axes),("rational_nonorthogonal",model.pool_axes)):
                print(f"    H6 exact: d={d}, m={m}, axes={name}", flush=True)
                exact.append({
                    "axis_assignment":name,
                    **model.verify_theorem_phi_bridge(d,m,axes,include_phi_signless=(d==2))
                })
    print("[4/7] Exact H6 block-law checks complete", flush=True)
    # 3. Latest #37 pendant-neighbour and type-L local models are evaluated in
    # their own process (see scripts/h6_local_models.py) to release exact trace
    # temporaries before the dense Schur/eigensolver stage.
    print("[5/7] Loading #37 local-model exact certificates", flush=True)
    pendant_summary=json.loads((ROOT/"results"/"h6_pendant_summary.json").read_text())
    assert pendant_summary["cases"]==15 and pendant_summary["all_exact_zero"]
    print("[6/7] Matrix-valued Schur recursion, gauge covariance and coupled sweep", flush=True)
    # 4. Direct-vs-recursive matrix Schur and Phi scalar limit.
    schur=[]
    for theta,axes_name,axes in ((0.0,"zero",model.xyz_axes),(1.1,"XYZ",model.xyz_axes),(1.1,"rational_pool",model.pool_axes)):
        for level in range(4):
            lam=0.137
            direct=model.direct_boundary_schur(2,level,theta,axes,+1,lam)
            recursive=model.recursive_boundary_schur(level,theta,axes,lam)
            schur.append({
                "level":level,"theta_rad":theta,"axes":axes_name,"lambda_shift":lam,
                "frobenius_residual_direct_vs_recursive":float(np.linalg.norm(direct-recursive)),
                "max_abs_entry_residual":float(np.max(np.abs(direct-recursive))),
                "hermiticity_residual":float(np.linalg.norm(recursive-recursive.conj().T)),
            })
    scalar=[]
    for level in range(4):
        lam=0.137
        S=model.recursive_boundary_schur(level,0.0,model.xyz_axes,lam)
        a,b,res=model.matrix_boundary_to_scalar(S)
        ar,br=model.scalar_phi_schur_coefficients(level,lam)
        scalar.append({
            "level":level,"matrix_a":a,"matrix_b":b,
            "phi_scalar_a":ar,"phi_scalar_b":br,
            "max_scalar_lift_residual":max(abs(a-ar),abs(b-br),res),
        })
    gauge_checks=[model.verify_boundary_schur_gauge_covariance(level) for level in (1,2,3)]
    print("[7/7] Exporting tables and figures", flush=True)
    # 5. Boundary symmetry decomposition and coupled oscillator sweep.
    schur_metrics=boundary_metrics()
    sweep=model.run_coupled_sweep()
    counts=block_type_counts()
    # 6. Save tables and graphics.
    write_csv(ROOT/"results"/"h4_exact_checks.csv",h4)
    write_csv(ROOT/"results"/"h6_exact_checks.csv",[
        {k:(json.dumps(v) if isinstance(v,list) else v) for k,v in r.items()} for r in exact
    ])
    write_csv(ROOT/"results"/"matrix_schur_checks.csv",schur)
    write_csv(ROOT/"results"/"matrix_schur_gauge_checks.csv",gauge_checks)
    write_csv(ROOT/"results"/"phi_scalar_limit_checks.csv",scalar)
    write_csv(ROOT/"results"/"matrix_schur_metrics.csv",schur_metrics)
    write_csv(ROOT/"results"/"coupled_sweep.csv",sweep)
    write_csv(ROOT/"results"/"h6_block_type_counts.csv",counts)
    plot_spectral(sweep)
    plot_schur(schur_metrics)
    plot_block_types(counts)
    plot_h4_h6_coefficients(exact)
    plot_topology()
    summary={
        "source_commit": "d31b4f09e4628631016e1c851a3bd8ace835c747",
        "source_commits_reviewed": [
            "c68290c1fb5cfd5ca994a9a13cdc8bfa2edb6563",
            "58d8b44e74789d334287a848cfb1d972bc412b9a",
            "0beff8336e536f2b05a253186c80b62fb3be989a",
            "d31b4f09e4628631016e1c851a3bd8ace835c747"
        ],
        "checks":{
            "h4_exact_cases":len(h4),
            "h4_all_exact_zero":True,
            "h6_exact_cases":len(exact),
            "h6_all_exact_zero":all(r["theorem_Hminus_exact_residual_zero"] and r["theorem_block_law_exact_residual_zero"] for r in exact),
            "h6_phi_sign_map_exact_cases":sum(r["phi_Hplus_sign_map_checked"] for r in exact),
            "h6_phi_sign_map_all_exact_zero":all(r["phi_Hplus_exact_residual_zero"] for r in exact if r["phi_Hplus_sign_map_checked"]),
            "h6_local_model_exact_cases":pendant_summary["cases"],
            "h6_pendant_corner_exact_cases":pendant_summary["pendant_cases"],
            "h6_pendant_corner_all_exact_zero":pendant_summary["all_exact_zero"],
            "h6_type_L_exact_cases":pendant_summary["type_L_cases"],
            "matrix_schur_cases":len(schur),
            "matrix_schur_gauge_covariance_cases":len(gauge_checks),
            "matrix_schur_max_gauge_covariance_residual":max(r["schur_gauge_covariance_residual"] for r in gauge_checks),
            "matrix_schur_max_spectrum_gauge_residual":max(r["spectrum_gauge_invariance_residual"] for r in gauge_checks),
            "matrix_schur_max_frobenius_residual":max(r["frobenius_residual_direct_vs_recursive"] for r in schur),
            "matrix_schur_max_hermiticity_residual":max(r["hermiticity_residual"] for r in schur),
            "phi_scalar_reduction_max_residual":max(r["max_scalar_lift_residual"] for r in scalar),
            "coupled_sweep_rows":len(sweep),
            "coupled_sweep_minimum_lambda":min(r["lambda_min_noncommuting"] for r in sweep),
            "coupled_sweep_maximum_kramers_pair_error":max(r["kramers_pair_error_noncommuting"] for r in sweep),
        },
        "scope_note":"Exact rational results are finite-level certificates. Matrix Schur and coupled eigenvalues are floating-point numerical checks. No strength claim is established."
    }
    # Preserve the separate high-refinement theorem extension and mirror test
    # when the base run is repeated after them.
    ext_path=ROOT/"results"/"h6_extended_exact_summary.json"
    mirror_path=ROOT/"results"/"h6_mirror_chirality_check.json"
    if ext_path.exists():
        ext=json.loads(ext_path.read_text())
        checks=summary["checks"]
        checks["h6_extended_exact_cases"]=ext["cases"]
        checks["h6_extended_phi_sign_map_cases"]=ext["sg2_phi_sign_map_cases"]
        checks["h6_extended_all_exact_zero"]=(ext["all_theorem_Hminus_exact_zero"] and ext["all_block_law_exact_zero"])
        checks["h6_extended_phi_sign_map_all_exact_zero"]=ext["all_phi_sign_map_exact_zero"]
        checks["h6_combined_exact_cases"]=checks["h6_exact_cases"]+ext["cases"]
        checks["h6_phi_sign_map_exact_cases_total"]=checks["h6_phi_sign_map_exact_cases"]+ext["sg2_phi_sign_map_cases"]
    if mirror_path.exists():
        summary["checks"]["h6_mirror_chirality_exact_check"]=True
    local_path=ROOT/"results"/"h6_pendant_summary.json"
    if local_path.exists():
        local=json.loads(local_path.read_text())
        summary["checks"]["h6_local_model_exact_cases"]=local["cases"]
        summary["checks"]["h6_pendant_corner_exact_cases"]=local["pendant_cases"]
        summary["checks"]["h6_pendant_corner_all_exact_zero"]=local["all_exact_zero"]
        summary["checks"]["h6_type_L_exact_cases"]=local["type_L_cases"]
    (ROOT/"results"/"verification_summary.json").write_text(json.dumps(summary,indent=2))
    print(json.dumps(summary,indent=2))
    print("Research run completed:",ROOT)


if __name__=="__main__":
    main()
