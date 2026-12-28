"""Finite-amplitude excitation of a stable Oregonator equilibrium (new case)."""
import argparse
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from .models import Oregonator
from .solver import Grid,solve


def run(out):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    m=Oregonator(epsilon=.05,q=.002,f=2.5)
    g=Grid(160,160,3.2,3.2)
    x=(np.arange(g.nx)+.5)*g.dx-g.lx/2
    y=(np.arange(g.ny)+.5)*g.dy-g.ly/2
    r=np.hypot(x[None,:],y[:,None])
    z=np.broadcast_to(m.equilibrium()[:,None,None],(2,*g.shape)).copy()
    z[0,r<.18]=.8
    snapshots=list(solve(m,g,z,.0005,1.,500))
    rows=[]
    fig,axes=plt.subplots(1,len(snapshots),figsize=(12,3.4),layout="constrained")
    for ax,(t,a) in zip(axes,snapshots):
        active=a[0]>.3
        rows.append(dict(time=t,max_u=a[0].max(),excited_cells=int(active.sum()),
                         outer_radius=r[active].max() if active.any() else float("nan")))
        im=ax.imshow(a[0],origin="lower",extent=[0,g.lx,0,g.ly],vmin=0,vmax=.8,
                     cmap="magma",interpolation="nearest")
        ax.set(title=f"t={t:g}",xticks=[],yticks=[]);ax.set_aspect("equal")
    fig.colorbar(im,ax=axes.tolist(),label="Activator u")
    fig.suptitle("Finite-amplitude Oregonator pulse | q=0.002, f=2.5")
    fig.savefig(out/"wave.png",dpi=140);plt.close(fig)
    with (out/"wave.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--output",default="outputs/wave");run(p.parse_args().output)
