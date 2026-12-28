"""Run the baseline experiments; save quantitative summaries and figures."""
import argparse
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from .models import Oregonator, Turing
from .solver import Grid, initial_fields, solve
from .stability import discrete_modes, dispersion, turing_conditions


def run(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    cases = [
        ("turing_uniform", Turing(), Grid(50,50), .001, 10., "uniform"),
        ("turing_perturbation", Turing(), Grid(50,50), .001, 20., "equilibrium"),
        ("oregonator_uniform", Oregonator(), Grid(150,150,3,3), .0005, 5., "uniform"),
        ("oregonator_perturbation", Oregonator(), Grid(150,150,3,3), .0005, 5., "equilibrium"),
    ]
    rows = []
    for name, m, g, dt, duration, initial in cases:
        z = initial_fields(m, g, seed=42, mode=initial)
        every = round(duration/(4*dt))
        snapshots = list(solve(m,g,z,dt,duration,every))
        fig, axes = plt.subplots(2, len(snapshots), figsize=(12,5), layout="constrained")
        for i in range(2):
            vmin = min(a[i].min() for _, a in snapshots)
            vmax = max(a[i].max() for _, a in snapshots)
            for ax, (t, fields) in zip(axes[i], snapshots):
                im = ax.imshow(fields[i], origin="lower", extent=[0,g.lx,0,g.ly],
                               cmap="magma", vmin=vmin, vmax=vmax, interpolation="nearest")
                ax.set_title(f"t = {t:g}")
                ax.set(xticks=[],yticks=[])
            axes[i,0].set_ylabel(("Activator u","Inhibitor v")[i])
            fig.colorbar(im, ax=axes[i].tolist(), shrink=.8)
        fig.suptitle(name.replace("_"," ").title()+" | seed 42")
        fig.savefig(out/f"{name}.png", dpi=130)
        plt.close(fig)
        for t, fields in snapshots:
            rows.append(dict(case=name,time=t,u_mean=fields[0].mean(),u_std=fields[0].std(),
                             u_min=fields[0].min(),u_max=fields[0].max(),
                             v_mean=fields[1].mean(),v_std=fields[1].std(),
                             v_min=fields[1].min(),v_max=fields[1].max()))
        print(name, "final u std", rows[-1]["u_std"], flush=True)
    with (out/"baseline.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    fig, ax=plt.subplots(figsize=(8,4),layout="constrained")
    for label,m in [("Turing",Turing()),("Oregonator",Oregonator())]:
        k=np.linspace(0,60,1500)
        ax.plot(k,dispersion(m,k*k).real.max(axis=-1),label=label)
    ax.axhline(0,c="#666666",lw=.8)
    ax.set(xlabel="Wavenumber k (nondimensional)",ylabel="Maximum real eigenvalue",
           title="Linear dispersion about the homogeneous equilibrium")
    ax.legend()
    fig.savefig(out/"dispersion.png",dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,default=Path("outputs"))
    run(p.parse_args().output)
