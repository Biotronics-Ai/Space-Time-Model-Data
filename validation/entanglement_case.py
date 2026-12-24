"""State-dependent pair negativity topology for the controlled hard-core model.
Pairwise negativity does not certify genuine multipartite entanglement.
"""
from pathlib import Path
from itertools import combinations
import json,time
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
from controlled import N,D,EDGES,TRIS,EI,SEED,pool,quantum_ops,model,group_ci
from real import Complex

OUT=Path(__file__).resolve().parent/'outputs'/'entanglement_rev6'
STATES=list(combinations(range(N),2))
SITE=np.array([[int(i in st) for i in range(N)] for st in STATES])
# For each pair, arrays of density-matrix contributions surviving the trace.
PART=[]
for i,j in EDGES:
 rest=[tuple(k for k in st if k not in (i,j)) for st in STATES]
 loc=[2*int(i in st)+int(j in st) for st in STATES]
 a=[];b=[];ra=[];rb=[]
 for x in range(D):
  for y in range(D):
   if rest[x]==rest[y]:a.append(x);b.append(y);ra.append(loc[x]);rb.append(loc[y])
 PART.append(tuple(map(np.array,(a,b,ra,rb))))

def negativity(psi):
 out=[]
 for a,b,ra,rb in PART:
  rho=np.zeros((4,4),complex)
  np.add.at(rho,(ra,rb),psi[a]*psi[b].conj())
  pt=rho.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
  e=np.linalg.eigvalsh(pt)
  out.append(max(0.,float(-e[e<0].sum())))
 return np.array(out)

def run():
 OUT.mkdir(parents=True,exist_ok=True)
 rng=np.random.default_rng(SEED+800);pair,three,occ=quantum_ops();cx=Complex(N)
 rows={eta:[] for eta in (.005,.02,.05)}
 for group,split,rank,ids in pool():
  H=.15*pair+.45*three[list(ids)].sum(0)
  ev,V=np.linalg.eigh(H);enabled=set(ids)
  # Initial product states and all parameter values are chosen before labels.
  for initial in rng.choice(D,2,replace=False):
   for t in (.5,1.5,3.):
    psi=(V*np.exp(-1j*t*ev))@V[int(initial),:]
    future=(V*np.exp(-1j*(t+.5)*ev))@V[int(initial),:]
    assert abs(np.vdot(psi,psi).real-1)<1e-10
    p=occ@np.abs(psi)**2
    vel=np.array([np.real(1j*np.vdot(psi,(H@np.diag(oc)-np.diag(oc)@H)@psi)) for oc in occ])
    neg=negativity(psi)
    assert np.all(neg>=0) and np.max(neg)<.5+1e-10
    target_site=STATES[int(initial)][0]
    target=float(occ[target_site]@np.abs(future)**2)
    for eta,records in rows.items():
     active=np.flatnonzero(neg>eta).tolist()
     # A filled face requires an enabled three-body term and all three
     # certified pair edges. It is not a certificate of three-way entanglement.
     aset=set(active)
     faces=[k for k in enabled if all(EI[e] in aset for e in combinations(TRIS[k],2))]
     em,fm=cx.encode(active,faces);beta,comp=cx.beta(em,fm)
     base=np.r_[p,vel,np.eye(N)[target_site],np.eye(D)[int(initial)],neg.sum(),neg.max(),np.linalg.norm(neg),len(active),len(faces),comp,t]
     raw=np.r_[neg,[float(em>>k&1) for k in range(D)],
               [float(fm>>k&1) for k in range(len(TRIS))],
               [float(k in enabled) for k in range(len(TRIS))]]
     records.append(dict(group=group,split=split,base=base,raw=raw,beta=beta,y=target))
 scores=[];gains=[];audits=[]
 for eta,records in rows.items():
  tr=np.array([r['split']=='train' for r in records]);te=np.array([r['split']=='test' for r in records])
  gs=np.array([r['group'] for r in records]);y=np.array([r['y'] for r in records])
  Z=np.array([r['base'] for r in records]);R=np.array([r['raw'] for r in records])
  B=np.array([r['beta'] for r in records])
  Xs={'base':Z,'top':np.c_[Z,B],'raw':np.c_[Z,R],'raw_top':np.c_[Z,R,B]}
  for learner in ('ridge','histgb'):
   losses={}
   for feat,X in Xs.items():
    m=model(learner);m.fit(X[tr],y[tr]);p=m.predict(X[te])
    losses[feat]=(p-y[te])**2
    scores.append(dict(eta=eta,learner=learner,features=feat,mse=float(losses[feat].mean())))
   for a,b in [('base','top'),('raw','raw_top')]:
    g,lo,hi=group_ci(losses[a]-losses[b],gs[te])
    gains.append(dict(eta=eta,learner=learner,baseline=a,candidate=b,gain_mse=g,lo=lo,hi=hi))
  audits.append(dict(eta=eta,rows=len(B),nonzero_beta=float(np.mean(B>0)),
                     distinct_beta=np.unique(B).tolist()))
 pd.DataFrame(scores).to_csv(OUT/'scores.csv',index=False)
 pd.DataFrame(gains).to_csv(OUT/'gains.csv',index=False)
 (OUT/'audit.json').write_text(json.dumps(audits,indent=2))
 print(pd.DataFrame(gains).to_string(index=False),flush=True)
if __name__=='__main__':
 with threadpool_limits(limits=1):run()
