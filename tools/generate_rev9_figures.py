"""Build Rev9 vector figures from stated equations and archived Rev6 results.

Run from any directory with the dependencies in validation/requirements.txt.
Analytic illustrations are not experimental measurements.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from scipy.linalg import expm

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/"paper"/"figures"
DATA=ROOT/"validation"/"outputs"
OUT.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,
 "axes.titlesize":12,"axes.labelsize":11,"legend.fontsize":10,
 "xtick.labelsize":10,"ytick.labelsize":10,"pdf.fonttype":42,"axes.spines.top":False,"axes.spines.right":False,
 "savefig.bbox":"tight"})
BLUE="#245A78"; TEAL="#158578"; ORANGE="#B85A29"; INK="#263743"
def save(fig,n):
 fig.savefig(OUT/f"fig{n}.pdf",pad_inches=.12);plt.close(fig)
def sub(ax,title): ax.set_title(title,loc="left",fontweight="bold",pad=8)
def grid(ax): ax.grid(alpha=.2);ax.set_axisbelow(True)
def cb(fig,im,ax,label): fig.colorbar(im,ax=ax,shrink=.85,label=label)

def datafold():
 u,v=np.meshgrid(np.linspace(-2,2,201),np.linspace(-2,2,201))
 theta=2*u-v
 fig,axs=plt.subplots(1,2,figsize=(7.2,3.05),layout="constrained")
 im=axs[0].pcolormesh(u,v,theta,cmap="coolwarm",shading="auto")
 axs[0].contour(u,v,theta,levels=[-1,1],colors=INK,linestyles="--",linewidths=1.1)
 cb(fig,im,axs[0],r"$\theta=2u_1-u_2$");sub(axs[0],"(a) Derived coefficient")
 im=axs[1].pcolormesh(u,v,np.abs(theta)*np.hypot(u,v),cmap="viridis",shading="auto")
 axs[1].contour(u,v,theta,levels=[-1,1],colors="white",linestyles="--",linewidths=1.1)
 cb(fig,im,axs[1],r"$\|J\|$");sub(axs[1],"(b) Candidate response")
 for ax in axs: ax.set(xlabel=r"$u_1$",ylabel=r"$u_2$")
 save(fig,15)

def timefold():
 k=np.array([0,1,2,1,0,1,2,3]);t=np.arange(len(k))
 fig,ax=plt.subplots(figsize=(7,2.65),layout="constrained")
 for i in range(len(k)-1):
  col=ORANGE if k[i+1]<k[i] else BLUE
  ax.add_patch(FancyArrowPatch((t[i],k[i]),(t[i+1],k[i+1]),
   arrowstyle="-|>",mutation_scale=12,shrinkA=5,shrinkB=5,color=col,lw=1.8))
 ax.scatter(t,k,c=INK,s=22,zorder=4)
 ax.set(xlabel=r"Path index $\lambda$",ylabel=r"Phase label $\gamma(\lambda)$",
        xticks=t,yticks=[0,1,2,3],ylim=(-.35,3.35))
 grid(ax);save(fig,16)

def boundary():
 t=np.linspace(0,1,300)
 fig,ax=plt.subplots(figsize=(6.6,3),layout="constrained")
 for q,c in [(2*np.pi/3,BLUE),(.95*np.pi,ORANGE)]:
  ax.plot(t,np.sin(q*t)/np.sin(q),color=c,lw=2,label=rf"$\omega T={q/np.pi:.2f}\pi$")
 ax.scatter([0,1],[0,1],c=INK,s=23,zorder=4)
 ax.set(xlabel=r"$t/T$",ylabel=r"$x(t)$ for $a=0,\ b=1$")
 ax.legend(frameon=False);grid(ax);save(fig,17)

def entropy():
 fig,axs=plt.subplots(1,2,figsize=(6.9,2.9),layout="constrained")
 vals=np.array([[0,0,0,0],[1,1,0,2]])
 x=np.arange(4);w=.35
 for i,(name,c) in enumerate([("Product",BLUE),("Bell",TEAL)]):
  axs[0].bar(x+(i-.5)*w,vals[i],w,label=name,color=c)
 axs[0].set_xticks(x,[r"$S_A$",r"$S_B$",r"$S_{AB}$",r"$I(A:B)$"])
 axs[0].set_ylabel("Bits");axs[0].legend(frameon=False);sub(axs[0],"(a) State entropies");grid(axs[0])
 axs[1].bar(["Product","Bell"],[0,.5],color=[BLUE,TEAL])
 axs[1].set(ylabel="Bits / assigned unit",ylim=(0,.65))
 sub(axs[1],"(b) Local density, volume 2");grid(axs[1]);save(fig,18)

def rank():
 theta,m=np.meshgrid(np.linspace(0,90,181),np.linspace(0,.95,160))
 o=(1-m)*np.sin(np.deg2rad(theta))**2
 a=np.exp(-2*m-3*o)
 fig,ax=plt.subplots(figsize=(6.5,3.2),layout="constrained")
 im=ax.pcolormesh(theta,m,a,cmap="viridis",shading="auto",vmin=0,vmax=1)
 cb(fig,im,ax,r"$a_{ij}/\kappa_{ij}$")
 ax.set(xlabel="Shared principal angle (degrees)",ylabel=r"Dimension mismatch $m$")
 sub(ax,"Equal-angle coupling law");save(fig,19)

def field():
 x=np.linspace(-1,1,151);u,v=np.meshgrid(x,x)
 fig,axs=plt.subplots(1,2,figsize=(7,3),layout="constrained",gridspec_kw={"width_ratios":[1.5,1]})
 im=axs[0].pcolormesh(u,v,u*v,cmap="coolwarm",shading="auto",vmin=-1,vmax=1)
 cb(fig,im,axs[0],r"$F_1=x_2x_3$")
 axs[0].scatter([-1,-1,1,1],[-1,1,-1,1],c=INK,s=16)
 axs[0].set(xlabel=r"$x_2$",ylabel=r"$x_3$");sub(axs[0],"(a) Nonlinear field")
 axs[1].axis("off");sub(axs[1],"(b) Corner contrast")
 axs[1].text(.02,.78,r"$\mathcal{A}F_1=4$" + "\n"+r"$\mathcal{A}\widetilde F_1=0$" +"\n\n"+r"$4\leq 4\epsilon$" + "\n"+r"$\epsilon\geq 1$",
              transform=axs[1].transAxes,va="top",fontsize=13,color=INK,linespacing=1.6)
 save(fig,20)

def optimum():
 h=lambda p:-p*np.log2(p)-(1-p)*np.log2(1-p)
 loss=np.array([[.25,.5+2/9],[.75*h(1/3)+.25+2/9,0]])
 fig,axs=plt.subplots(1,2,figsize=(6.8,2.8),layout="constrained")
 im=axs[0].imshow(loss,cmap="Blues",vmin=0,vmax=1.2)
 axs[0].set_xticks([0,1],["Fold A","Fold B"]);axs[0].set_yticks([0,1],["Context 0","Context 1"])
 for i in range(2):
  for j in range(2):axs[0].text(j,i,f"{loss[i,j]:.3f}",ha="center",va="center",color="white" if loss[i,j]>.65 else INK)
 sub(axs[0],"(a) Joint losses")
 axs[1].bar(["Adaptive","Fixed"],[1/8,13/36],color=[TEAL,BLUE],width=.55)
 axs[1].set_ylabel("Expected loss");grid(axs[1]);sub(axs[1],"(b) Optimal policies")
 save(fig,21)

def hodge():
 # Oriented complete square with diagonal 0--2, and face 012.
 edges=[(0,1),(0,2),(0,3),(1,2),(2,3)]
 b1=np.zeros((4,5))
 for k,(i,j) in enumerate(edges):b1[i,k]=-1;b1[j,k]=1
 b2=np.array([[1],[-1],[0],[1],[0]])
 assert np.allclose(b1@b2,0)
 lam=np.linalg.eigvalsh(b1.T@b1+b2@b2.T)
 pos=lam[lam>1e-8];s=np.linspace(0,2,201)
 heat=(1+np.exp(-2*s[:,None]*pos).sum(1))/5
 bound=.2+.8*np.exp(-2*s*pos.min())
 fig,ax=plt.subplots(figsize=(6.5,3),layout="constrained")
 ax.plot(s,heat,color=BLUE,lw=2,label="Normalized heat response")
 ax.plot(s,bound,color=ORANGE,ls="--",label="Spectral upper bound")
 ax.axhline(.2,color=TEAL,ls=":",label=r"$b_1/m=1/5$")
 ax.set(xlabel="Relaxation scale $s$",ylabel="Response",ylim=(0,1.04))
 grid(ax);ax.legend(frameon=False);save(fig,22)

def information():
 p=np.linspace(0,.5,201)
 def h(x):
  x=np.clip(x,1e-15,1-1e-15)
  return -x*np.log2(x)-(1-x)*np.log2(1-x)
 gain=h(p+(1-2*p)/4)-h(p)
 fig,ax=plt.subplots(figsize=(6.3,2.9),layout="constrained")
 ax.plot(p,gain,color=TEAL,lw=2.3)
 ax.set(xlabel="Independent label-noise probability $p$",ylabel="Bayes log-loss gain (bits)")
 grid(ax);save(fig,23)

def jumps():
 t=np.linspace(0,3,401);L=.4;r=.05;tj=1.5
 initial=.1*np.exp(L*t)
 residual=r*np.expm1(L*t)/L
 jump=np.where(t>=tj,.2*np.exp(L*(t-tj)),0)
 fig,ax=plt.subplots(figsize=(6.5,3),layout="constrained")
 ax.stackplot(t,initial,residual,jump,labels=["Initial error","Residual","Jump"],
              colors=[BLUE,TEAL,ORANGE],alpha=.85)
 ax.axvline(tj,color=INK,ls=":",lw=1)
 ax.set(xlabel="Time",ylabel="Error upper bound")
 ax.legend(frameon=False,loc="upper left");grid(ax);save(fig,24)

def interfaces():
 fig,ax=plt.subplots(figsize=(7.2,3.4),layout="constrained");ax.axis("off")
 items=[("Minkowski / de Sitter / AdS","Lorentzian metric and curvature"),
        ("Poincaré group","Isometries of Minkowski spacetime"),
        ("Hilbert space","Inner-product state representation"),
        ("Pauli matrices","Operators on a two-level space")]
 for i,(a,b) in enumerate(items):
  y=.86-i*.22
  ax.add_patch(FancyBboxPatch((.01,y-.13),.41,.17,boxstyle="round,pad=.01",
      transform=ax.transAxes,facecolor="#E3F0F1",edgecolor=TEAL))
  ax.text(.215,y-.045,a,transform=ax.transAxes,ha="center",va="center",color=INK,fontsize=10)
  ax.text(.47,y-.045,b,transform=ax.transAxes,va="center",color=INK)
 save(fig,25)

def barrier():
 e=np.linspace(.02,.999,300)
 fig,ax=plt.subplots(figsize=(6.5,3),layout="constrained")
 for a,c in [(.75,BLUE),(1.5,TEAL),(3,ORANGE)]:
  T=1/(1+np.sinh(a*np.sqrt(1-e))**2/(4*e*(1-e)))
  ax.plot(e,T,color=c,lw=2,label=f"Width {a:g}")
 ax.set(xlabel=r"Scaled energy $e=E/V_*$",ylabel="Transmission $\\mathcal{T}$",ylim=(0,1.02))
 grid(ax);ax.legend(frameon=False);save(fig,26)

def doublebarrier():
 def transfer(v,e,a):return expm(a*np.array([[0.,1.],[v-e,0.]]))
 def trans(M,e):
  k=np.sqrt(e)
  return 4*k*k/abs(k*k*M[0,1]-M[1,0]+1j*k*(M[0,0]+M[1,1]))**2
 e=np.linspace(.02,1.2,350);full=[];deleted=[]
 for x in e:
  B=transfer(1,x,.75);W=transfer(0,x,2)
  full.append(trans(B@W@B,x));deleted.append(trans(B@B,x))
 fig,ax=plt.subplots(figsize=(6.5,3.1),layout="constrained")
 ax.plot(e,full,color=BLUE,lw=2,label="Barrier–well–barrier")
 ax.plot(e,deleted,color=ORANGE,lw=1.8,ls="--",label="Well replaced by identity")
 ax.set(xlabel="Scaled energy $e$",ylabel="Transmission",ylim=(0,1.03))
 grid(ax);ax.legend(frameon=False);save(fig,27)

def temporal():
 f=pd.read_csv(DATA/"controlled_rev6/time_scores.csv")
 names=["base","beta","harmonic","random_harmonic"]
 fig,ax=plt.subplots(figsize=(6.7,3.1),layout="constrained")
 x=np.arange(4);w=.35
 for i,(model,c) in enumerate([("ridge",BLUE),("histgb",TEAL)]):
  v=f[f.learner==model].set_index("features").loc[names,"mse"].to_numpy()*1000
  ax.bar(x+(i-.5)*w,v,w,label="Ridge" if i==0 else "Boost",color=c)
 ax.axhline(float(f[f.learner=="exact"].mse.iloc[0])*1000,color=ORANGE,ls="--",label="Exact conditional mean")
 ax.set_xticks(x,["Summary","Betti","Harmonic","Random projector"])
 ax.set_ylabel(r"Test MSE $\times 10^3$");grid(ax);ax.legend(frameon=False);save(fig,28)

def ablations():
 names=["Beijing","PEMS04","PEMS08"];cols=["spatial","temporal","joint","random_faces","raw_top"]
 rows=[];v=[]
 for n in names:
  f=pd.read_csv(DATA/"real_rev6"/n/"gains.csv")
  for l in ["ridge","histgb"]:
   rows.append(n+" / "+("Ridge" if l=="ridge" else "Boost"))
   vals=[]
   for c in cols:
    base="raw_gates" if c=="raw_top" else "base"
    vals.append(float(f[(f.learner==l)&(f.baseline==base)&(f.candidate==c)].gain_3d.iloc[0])*1000)
   v.append(vals)
 v=np.array(v);mx=max(abs(v).max(),1e-9)
 fig,ax=plt.subplots(figsize=(7.4,3.55),layout="constrained")
 im=ax.imshow(v,cmap="RdBu",vmin=-mx,vmax=mx,aspect="auto")
 ax.set_yticks(range(len(rows)),rows)
 ax.set_xticks(range(len(cols)),["Spatial","Temporal","Joint","Random faces","Raw + Betti"])
 for i in range(len(rows)):
  for j in range(len(cols)):
   ax.text(j,i,f"{v[i,j]:+.2f}",ha="center",va="center",
           color="white" if abs(v[i,j])>mx*.6 else INK,fontsize=10)
 cb(fig,im,ax,r"MSE gain $\times 10^3$");sub(ax,"Observed-data ablations")
 save(fig,29)

def negativity():
 f=pd.read_csv(DATA/"entanglement_rev6/scores.csv")
 fig,axs=plt.subplots(1,2,figsize=(7.2,2.9),layout="constrained")
 for ax,l in zip(axs,["ridge","histgb"]):
  q=f[f.learner==l].pivot(index="eta",columns="features",values="mse")
  ax.plot(q.index,1000*(q["base"]-q["top"]),marker="o",color=BLUE,label="Summary + Betti")
  ax.plot(q.index,1000*(q["raw"]-q["raw_top"]),marker="s",color=ORANGE,label="Raw + Betti")
  ax.axhline(0,color=INK,lw=.8);grid(ax)
  ax.set(xlabel=r"Negativity threshold $\eta$",ylabel=r"MSE gain $\times 10^3$")
  sub(ax,"(a) Ridge" if l=="ridge" else "(b) Boosting")
 axs[1].legend(frameon=False,fontsize=8);save(fig,30)

if __name__=="__main__":
 for fn in [datafold,timefold,boundary,entropy,rank,field,optimum,hodge,
            information,jumps,interfaces,barrier,doublebarrier,temporal,ablations,negativity]:
  fn()
 print("Generated fig15.pdf through fig30.pdf")
