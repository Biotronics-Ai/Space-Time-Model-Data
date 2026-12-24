"""Generate schematic graph-fold illustrations (no empirical data)."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch

OUT=Path(__file__).resolve().parents[1]/"paper"/"figures"
OUT.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"axes.titlesize":11,
                     "pdf.fonttype":42,"savefig.bbox":"tight"})
BASE="#708391"; NODE="#27495e"; SP="#087e79"; TM="#b9542e"

def edge(ax,p,q,color=BASE,rad=0,ls="-",lw=1.7):
    ax.add_patch(FancyArrowPatch(p,q,arrowstyle="-",connectionstyle=f"arc3,rad={rad}",
                    color=color,linewidth=lw,linestyle=ls,zorder=1,shrinkA=5,shrinkB=5))
def node(ax,p,label=None):
    ax.scatter(*p,s=60,color=NODE,edgecolor="white",linewidth=.7,zorder=3)
    if label is not None: ax.annotate(label,p,xytext=(0,-15),textcoords="offset points",ha="center",fontsize=9)
def setup(ax,title,xlim,ylim):
    ax.set_title(title,loc="left",fontweight="bold",pad=9)
    ax.set(xlim=xlim,ylim=ylim);ax.set_aspect("equal");ax.axis("off")
def events(ax,s,t,title):
    setup(ax,title,(-.65,2.7),(-.55,2.55))
    for k in range(3):
        edge(ax,(k,0),(k,2))
        ax.text(k,-.38,f"$k={k}$",ha="center",fontsize=9)
    for k in range(2): edge(ax,(k,1),(k+1,1))
    if s: edge(ax,(1,0),(1,2),SP,rad=-.65,lw=2.7)
    if t: edge(ax,(0,1),(2,1),TM,rad=-.55,lw=2.7)
    for k in range(3):
        for a in range(3): node(ax,(k,a))
    for a in range(3): ax.text(-.28,a,f"$a={a}$",ha="right",va="center",fontsize=8)
def projection(ax,on,color,title,kind):
    setup(ax,title,(-.55,2.55),(-.6,1.55))
    pts=[(0,0),(1,0),(2,0)]
    for i in range(2): edge(ax,pts[i],pts[i+1])
    if on: edge(ax,pts[0],pts[2],color,rad=-.65,lw=2.7)
    for i,p in enumerate(pts): node(ax,p,rf"${kind}_{i}$")
    ax.text(1,1.35,rf"$b_1={int(on)}$",ha="center",color=color if on else NODE)
def detail(n,s,t):
    fig,axs=plt.subplots(1,3,figsize=(8.4,2.8),layout="constrained",
                         gridspec_kw={"width_ratios":[1.15,1,1]})
    events(axs[0],s,t,"(a) Event relations")
    projection(axs[1],s,SP,"(b) Spatial slice","a")
    projection(axs[2],t,TM,"(c) Phase projection","k")
    fig.savefig(OUT/f"fig{n}.pdf",pad_inches=.12);plt.close(fig)
def overview():
    fig,axs=plt.subplots(2,2,figsize=(6.6,4.3),layout="constrained")
    for ax,(s,t,name) in zip(axs.flat,[(0,0,"Neither"),(1,0,"Spatial only"),
                                         (0,1,"Temporal only"),(1,1,"Both")]):
        setup(ax,name,(-.4,3.5),(-.6,1.5))
        for shift,on,c,lab in [(0,s,SP,"sp"),(2,t,TM,"tm")]:
            pts=[(shift,0),(shift+.65,0),(shift+1.3,0)]
            edge(ax,pts[0],pts[1]);edge(ax,pts[1],pts[2])
            if on: edge(ax,pts[0],pts[2],c,rad=-.85,lw=2.5)
            for p in pts: node(ax,p)
            ax.text(shift+.65,-.42,rf"$b_1^{{\rm {lab}}}={on}$",ha="center",color=c)
    fig.savefig(OUT/"fig34.pdf",pad_inches=.12);plt.close(fig)
if __name__=="__main__":
    detail(31,1,0);detail(32,0,1);detail(33,1,1);overview()

def quotient():
    """Product of two path quotients; parallel edges are merged."""
    fig,axs=plt.subplots(1,4,figsize=(8.5,2.55),layout="constrained")
    for ax,(sf,tf,title) in zip(axs,[(0,0,"(a) Original"),(1,0,"(b) Space"),
                                       (0,1,"(c) Time"),(1,1,"(d) Both")]):
        ns=2 if sf else 3
        nt=2 if tf else 3
        setup(ax,title,(-.5,2.5),(-.6,2.6))
        for k in range(nt):
            for a in range(ns):
                if a+1<ns: edge(ax,(k,a),(k,a+1),SP,lw=2)
                if k+1<nt: edge(ax,(k,a),(k+1,a),TM,lw=2)
                node(ax,(k,a))
        ax.text(1,-.42,rf"$|V|={ns*nt}$",ha="center",color=NODE)
        ax.text(1,2.42,rf"$n_s={ns},\ n_t={nt}$",ha="center",fontsize=9)
    fig.savefig(OUT/"fig35.pdf",pad_inches=.12);plt.close(fig)

if __name__=="__main__":
    quotient()
