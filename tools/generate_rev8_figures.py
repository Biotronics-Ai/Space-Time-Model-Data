"""Recreate the three Rev8 figures. Run from the repository root.

fig12 is an exact schematic, fig13 is an analytic model curve,
and fig14 reads the saved Rev6 test results. No training is performed.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, FancyArrowPatch

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "paper" / "figures"
OUT = ROOT / "validation" / "outputs"
FIG.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":10,
                     "pdf.fonttype":42, "axes.spines.top":False,
                     "axes.spines.right":False, "savefig.bbox":"tight"})
blue="#245A78"
teal="#158578"
orange="#B85A29"
ink="#263743"
xy=np.array([[0,0],[1,0],[1,1],[0,1]],float)

def save(fig,name):
    fig.savefig(FIG/name, pad_inches=.13)
    plt.close(fig)

def panel(ax, title):
    ax.set_title(title,loc="left",fontweight="bold",pad=12)
    ax.set_aspect("equal")
    ax.set_xlim(-.28,1.3); ax.set_ylim(-.32,1.27)
    ax.axis("off")

def nodes(ax, labels):
    ax.scatter(*xy.T,s=220,c="white",edgecolors=ink,linewidths=1.6,zorder=5)
    for (x,y),lab in zip(xy,labels):
        ax.text(x,y,lab,ha="center",va="center",color=ink,zorder=6)

def arrow(ax,i,j,color):
    ax.add_patch(FancyArrowPatch(xy[i],xy[j],arrowstyle="-|>",
                 mutation_scale=13,shrinkA=12,shrinkB=12,
                 lw=1.8,color=color,zorder=3))

def topology():
    fig,axs=plt.subplots(1,2,figsize=(7.5,3.15),layout="constrained")
    ax=axs[0]; panel(ax,"(a) Within-phase complex")
    ax.add_patch(Polygon(xy[[0,1,2]],closed=True,facecolor="#B9DED8",edgecolor="none"))
    for i,j in [(0,1),(1,2),(2,3),(3,0),(0,2)]:
        ax.plot(*xy[[i,j]].T,color=teal,lw=1.8,zorder=2)
    nodes(ax,["u","v","w","z"])
    ax.text(.5,-.22,r"Filled face $(u,v,w)$; $b_1=1$",ha="center",color=ink,fontsize=9)
    ax=axs[1]; panel(ax,"(b) Phase-role complex")
    for i,j in [(0,1),(1,2),(2,3)]:
        arrow(ax,i,j,blue)
    arrow(ax,0,3,orange)
    nodes(ax,["0","1","2","3"])
    ax.text(-.13,.51,"skip",ha="right",va="center",color=orange,fontsize=9)
    ax.text(.5,-.22,r"Undirected summary: $b_1=1$",ha="center",color=ink,fontsize=9)
    save(fig,"fig12.pdf")

def channels():
    fig,ax=plt.subplots(figsize=(6.6,3.35),layout="constrained")
    p=np.linspace(0,1,201)
    ax.plot(p,1-p,color=blue,lw=2.5,label="Postulated reverse channel")
    ax.plot(p,np.zeros_like(p),color=orange,lw=2,ls="--",label="Ordered forward process")
    ax.set(xlabel="Depolarizing parameter $p$",ylabel=r"Backward distinguishability $S_{B\to A}$",
           xlim=(0,1),ylim=(-.07,1.06))
    ax.set_xticks([0,.25,.5,.75,1]);ax.grid(alpha=.22)
    ax.legend(loc="upper right",frameon=False,fontsize=9)
    save(fig,"fig13.pdf")

def results():
    scores=pd.read_csv(OUT/"controlled_rev6"/"static_scores.csv")
    sub=scores[(scores.learner=="ridge")].pivot(index="target",columns="features",values="mse")
    keys=["hodge_4.0","entropy_1.5","return_1.5"]
    gain=100*(1-sub.loc[keys,"spectral_top"].to_numpy()/sub.loc[keys,"spectral"].to_numpy())
    fig,axs=plt.subplots(1,2,figsize=(9,3.75),layout="constrained",
                         gridspec_kw={"width_ratios":[.9,1.35]})
    ax=axs[0]; y=np.arange(3)
    ax.barh(y,gain,color=[teal if g>=0 else orange for g in gain],height=.55)
    ax.set_yticks(y,["Heat trace","Mode entropy","Return probability"])
    ax.invert_yaxis();ax.axvline(0,color=ink,lw=.8)
    for yi,g in zip(y,gain):
        ax.text(max(0,g)+2,yi,f"{g:+.1f}%",va="center",fontsize=8,color=ink)
    ax.set_xlim(-8,115);ax.set_xlabel("MSE reduction (%)")
    ax.set_title("(a) Controlled ridge",loc="left",fontweight="bold")
    ax.grid(axis="x",alpha=.18);ax.set_axisbelow(True)
    rows=[]
    for name in ["Beijing","PEMS04","PEMS08"]:
        g=pd.read_csv(OUT/"real_rev6"/name/"gains.csv")
        for learner in ["ridge","histgb"]:
            r=g[(g.learner==learner)&(g.baseline=="base")&(g.candidate=="joint")].iloc[0]
            rows.append((name.replace("PEMS","PeMS"),learner,r.gain_3d,r.lo_3d,r.hi_3d))
    ax=axs[1]; y=np.arange(len(rows))
    v=np.array([r[2] for r in rows])*1000
    lo=np.array([r[3] for r in rows])*1000; hi=np.array([r[4] for r in rows])*1000
    ax.errorbar(v,y,xerr=[v-lo,hi-v],fmt="o",color=blue,ecolor=blue,capsize=3,lw=1.4)
    ax.set_yticks(y,[f"{r[0]} / {'Ridge' if r[1]=='ridge' else 'Boost'}" for r in rows])
    ax.invert_yaxis();ax.axvline(0,color=ink,lw=.9)
    ax.set_xlabel(r"Baseline $-$ joint MSE ($\times 10^3$)")
    ax.set_title("(b) Sensor forecasts",loc="left",fontweight="bold")
    ax.grid(axis="x",alpha=.18);ax.set_axisbelow(True)
    save(fig,"fig14.pdf")

if __name__=="__main__":
    topology();channels();results()
    print("Wrote fig12.pdf, fig13.pdf and fig14.pdf to",FIG)
