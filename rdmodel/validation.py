"""Deterministic extended validation and parameter exploration."""
import argparse
import csv
from pathlib import Path
import numpy as np
from scipy.fft import dctn
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from .models import Oregonator,Turing
from .solver import Grid,solve,initial_fields,laplacian
from .stability import discrete_modes,dispersion,turing_conditions
from .kinetics import KineticConstants,slow_manifold,integrate


def write_csv(path,rows):
    with path.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


def final(model,g,z,dt,t):
    return list(solve(model,g,z,dt,t,10**9))[-1][1]


def smooth_initial(model,g):
    x=(np.arange(g.nx)+.5)*g.dx
    y=(np.arange(g.ny)+.5)*g.dy
    mode=np.cos(2*np.pi*x/g.lx)[None,:]*np.cos(np.pi*y/g.ly)[:,None]
    return model.equilibrium()[:,None,None]+np.array([.01,.005])[:,None,None]*mode


def main(out):
    out=Path(out); out.mkdir(parents=True,exist_ok=True)
    # Exact discrete linear eigenmode growth near equilibrium.
    growth_rows=[]
    for model in (Turing(),Oregonator()):
        g=Grid(50,50); k2,growth=discrete_modes(model,g)
        # For both models use the real eigenmode with largest real eigenvalue.
        iy,ix=np.unravel_index(np.argmax(growth),growth.shape)
        J=model.jacobian()-np.diag(model.diffusion)*k2[iy,ix]
        vals,vecs=np.linalg.eig(J); which=np.argmax(vals.real)
        eig=vals[which]; vec=vecs[:,which].real
        assert abs(eig.imag)<1e-10
        x=(np.arange(g.nx)+.5)*g.dx; y=(np.arange(g.ny)+.5)*g.dy
        phi=np.cos(np.pi*ix*x/g.lx)[None,:]*np.cos(np.pi*iy*y/g.ly)[:,None]
        eq=model.equilibrium()[:,None,None]; z=eq+1e-6*vec[:,None,None]*phi
        dt=.0005; duration=.5
        zz=final(model,g,z,dt,duration)
        ratio=np.linalg.norm(zz-eq)/np.linalg.norm(z-eq)
        measured=np.log(ratio)/duration
        discrete_euler=np.log1p(dt*eig.real)/dt
        growth_rows.append(dict(model=type(model).__name__,mode_x=ix,mode_y=iy,
                                k_squared=k2[iy,ix],theory=eig.real,
                                euler_rate=discrete_euler,measured=measured,
                                abs_error=abs(measured-discrete_euler)))
    write_csv(out/"mode_growth.csv",growth_rows)
    # For a fixed smooth initial condition, estimate temporal convergence
    # on the same mesh, and spatial consistency against a finer reference
    # (averaging nested cell-centred grids, fixed small dt).
    conv=[]
    for model in (Turing(),Oregonator()):
        g=Grid(24,24); z=smooth_initial(model,g); end=.1
        ref=final(model,g,z,.0000625,end)
        for dt in (.004,.002,.001,.0005):
            zz=final(model,g,z,dt,end)
            conv.append(dict(model=type(model).__name__,kind="time",step=dt,
                             rms=np.sqrt(np.mean((zz-ref)**2))))
        nref=96; gr=Grid(nref,nref); zr=final(model,gr,smooth_initial(model,gr),.0000625,.02)
        for n in (12,24,48):
            gg=Grid(n,n); zz=final(model,gg,smooth_initial(model,gg),.0000625,.02)
            ratio=nref//n
            coarse=zr.reshape(2,n,ratio,n,ratio).mean(axis=(2,4))
            conv.append(dict(model=type(model).__name__,kind="space",step=1/n,
                             rms=np.sqrt(np.mean((zz-coarse)**2))))
    write_csv(out/"convergence.csv",conv)
    fig,axs=plt.subplots(1,2,figsize=(9,4),layout="constrained")
    for ax,kind in zip(axs,("time","space")):
        for label in ("Turing","Oregonator"):
            rr=[r for r in conv if r["model"]==label and r["kind"]==kind]
            ax.loglog([r["step"] for r in rr],[r["rms"] for r in rr],"o-",label=label)
        ax.set(xlabel="dt" if kind=="time" else "dx",ylabel="RMS error to fine reference",title=kind.capitalize())
        ax.grid(alpha=.2); ax.legend()
    fig.savefig(out/"convergence.svg"); plt.close(fig)
    # Three-field reconstruction and reduction error.
    m,original_eps2=KineticConstants().dimensionless()
    ts=np.linspace(0,5,501); init=np.array([.3,.2])
    reduced=integrate(m,ts,init)
    rows=[]
    fig,ax=plt.subplots(figsize=(7,4),layout="constrained")
    ax.plot(ts,reduced[0],label="reduced u",lw=2,color="black")
    for eps2 in (original_eps2,.01,.001,.0001):
        full=integrate(m,ts,[*init,slow_manifold(m,*init)],eps2)
        rows.append(dict(epsilon2=eps2,epsilon=m.epsilon,ratio=eps2/m.epsilon,
                         rms_uv=np.sqrt(np.mean((full[:2]-reduced)**2)),
                         max_abs_uv=np.max(abs(full[:2]-reduced))))
        ax.plot(ts,full[0],label=f"full eps2={eps2:g}",ls="--")
    ax.set(xlabel="Nondimensional time",ylabel="u",title="Full vs reduced Oregonator")
    ax.legend();fig.savefig(out/"reduction.svg");plt.close(fig)
    write_csv(out/"reduction.csv",rows)
    # In the historical cubic model vary a effective inhibitor diffusion b/tau
    # through the instability threshold; exact finite-grid growth rates.
    grid=Grid(50,50); scan=[]
    for b in np.geomspace(.00001,.02,100):
        model=Turing(b=float(b)); k2,gr=discrete_modes(model,grid); iy,ix=np.unravel_index(gr.argmax(),gr.shape)
        scan.append(dict(b=b,diffusion_ratio=model.diffusion[1]/model.diffusion[0],
                         max_growth=gr.max(),dominant_k_squared=k2[iy,ix],
                         stationary_instability=turing_conditions(model)["turing_unstable"]))
    write_csv(out/"turing_scan.csv",scan)
    fig,ax=plt.subplots(figsize=(7,4),layout="constrained")
    ax.semilogx([r["diffusion_ratio"] for r in scan],[r["max_growth"] for r in scan])
    ax.axhline(0,c="gray");ax.axvline(Turing().diffusion[1]/Turing().diffusion[0],ls="--",label="historical")
    ax.set(xlabel="Diffusion ratio Dv/Du",ylabel="Maximum discrete growth rate",title="Stationary instability onset")
    ax.legend();fig.savefig(out/"turing_scan.svg");plt.close(fig)
    # Local stability crossings and nonlinear time integrations for a new q,
    # not an experimental fit nor a proof of a Hopf bifurcation.
    q=.02; fgrid=np.linspace(.3,3,136); ode_rows=[]
    for f in fgrid:
        model=Oregonator(q=q,f=float(f)); j=model.jacobian()
        ode_rows.append(dict(q=q,f=f,trace=np.trace(j),det=np.linalg.det(j),
                            max_growth=np.linalg.eigvals(j).real.max()))
    write_csv(out/"oregonator_scan.csv",ode_rows)
    roots=[]
    for a,b in zip(fgrid,fgrid[1:]):
        tr=lambda f: np.trace(Oregonator(q=q,f=f).jacobian())
        if tr(a)*tr(b)<0:
            f=brentq(tr,a,b)
            roots.append(dict(q=q,f=f,det=np.linalg.det(Oregonator(q=q,f=f).jacobian())))
    write_csv(out/"trace_crossings.csv",roots)
    fig,axs=plt.subplots(1,2,figsize=(10,4),layout="constrained")
    axs[0].plot(fgrid,[r["max_growth"] for r in ode_rows]);axs[0].axhline(0,c="gray")
    axs[0].set(xlabel="f",ylabel="Maximum real eigenvalue",title="ODE stability (q=0.02)")
    ode_cases=[]
    for f in (.5,1.4,2.5):
        model=Oregonator(q=q,f=f); times=np.linspace(0,100,4001)
        u=integrate(model,times,model.equilibrium()+[.01,0])[0]
        tail=u[times>=80]
        ode_cases.append(dict(q=q,f=f,tail_min=tail.min(),tail_max=tail.max(),tail_amplitude=tail.max()-tail.min()))
        axs[1].plot(times[times>=80],tail,label=f"f={f:g}")
    axs[1].set(xlabel="Time",ylabel="u",title="Late ODE trajectories");axs[1].legend()
    fig.savefig(out/"oregonator_scan.svg");plt.close(fig);write_csv(out/"ode_cases.csv",ode_cases)
    # Quantitative spatial mode selection on the nonlinear Turing pattern.
    g=Grid(50,50); m=Turing(); z=initial_fields(m,g,42); rows=[]
    for t,fields in solve(m,g,z,.001,20,5000):
        u=fields[0]-fields[0].mean(); p=dctn(u,norm="ortho")**2;p[0,0]=0
        k2,_=discrete_modes(m,g); my,mx=np.unravel_index(p.argmax(),p.shape)
        rows.append(dict(time=t,u_std=u.std(),dominant_mode_x=mx,dominant_mode_y=my,
                         k_squared=k2[my,mx],spectral_centroid=np.sum(p*np.sqrt(k2))/np.sum(p)))
    write_csv(out/"pattern_metrics.csv",rows)
    print("Extended experiments completed", flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--output",default="outputs/validation");main(p.parse_args().output)
