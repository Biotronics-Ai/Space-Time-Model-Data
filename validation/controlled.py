"""Controlled higher-order Hamiltonian and lag-channel Hodge experiments.
All groups are selected using combinatorial properties only, before labels.
"""
from pathlib import Path
from itertools import combinations
from collections import defaultdict
import json, time
import numpy as np
from scipy.linalg import expm
import pandas as pd
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.linear_model import Ridge
from sklearn.ensemble import HistGradientBoostingRegressor
from threadpoolctl import threadpool_limits
from topology import gf2_rank

N=7
EDGES=list(combinations(range(N),2))
TRIS=list(combinations(range(N),3))
EI={e:i for i,e in enumerate(EDGES)}
D=len(EDGES)
COL=[sum(1<<EI[e] for e in combinations(t,2)) for t in TRIS]
VI=np.array([[int(i in t) for i in range(N)] for t in TRIS],dtype=np.int16)
EINC=np.array([[int(set(e)<=set(t)) for e in EDGES] for t in TRIS],dtype=np.int16)
SEED=20261226
OUT=Path(__file__).resolve().parent/'outputs'/'controlled_rev6'

def pool():
    rng=np.random.default_rng(SEED)
    groups=defaultdict(lambda:defaultdict(list)); seen=set()
    for _ in range(100_000):
        ids=tuple(sorted(rng.choice(len(TRIS),8,replace=False).tolist()))
        if ids in seen:continue
        seen.add(ids)
        v=VI[list(ids)].sum(0); e=EINC[list(ids)].sum(0)
        key=(tuple(sorted(v.tolist())),tuple(sorted(e.tolist())))
        rank=gf2_rank(COL[i] for i in ids)
        if rank in (7,8):groups[key][rank].append(ids)
    groups=[(k,g) for k,g in groups.items() if len(g[7])>=2 and len(g[8])>=2]
    groups.sort(key=lambda x:x[0])
    order=rng.permutation(len(groups))
    split={}
    for pos,g in enumerate(order):
        split[int(g)]='train' if pos<int(.6*len(groups)) else ('validation' if pos<int(.8*len(groups)) else 'test')
    selected=[]
    for j,(key,g) in enumerate(groups):
        for rank in (7,8):
            for idx in rng.choice(len(g[rank]),2,replace=False):
                selected.append((j,split[j],rank,g[rank][int(idx)]))
    return selected

def boundaries(ids):
    b1=np.zeros((N,D))
    for c,(i,j) in enumerate(EDGES):b1[i,c]=-1;b1[j,c]=1
    b2=np.zeros((D,len(ids)))
    for c,ti in enumerate(ids):
        i,j,k=TRIS[ti]
        for edge,sign in [((j,k),1),((i,k),-1),((i,j),1)]:b2[EI[edge],c]=sign
    assert np.max(np.abs(b1@b2))==0
    return b1,b2

def tetra_count(ids):
    faces={TRIS[i] for i in ids}
    return sum(all(t in faces for t in combinations(q,3)) for q in combinations(range(N),4))

def quantum_ops():
    # Hard-core local modes, restricted to the two-excitation sector.
    states=list(combinations(range(N),2)); si={x:i for i,x in enumerate(states)}
    d=len(states)
    def hop(i,j):
        a=np.zeros((d,d))
        for col,s in enumerate(states):
            if i in s and j not in s:
                out=tuple(sorted((set(s)-{i})|{j}));a[si[out],col]=1
            elif j in s and i not in s:
                out=tuple(sorted((set(s)-{j})|{i}));a[si[out],col]=1
        return a
    occ=np.array([[int(i in s) for s in states] for i in range(N)])
    hops={e:hop(*e) for e in EDGES}
    pair=sum(hops.values())
    triples=[]
    for i,j,k in TRIS:
        w=(np.diag(occ[i])@hops[j,k]+np.diag(occ[j])@hops[i,k]+np.diag(occ[k])@hops[i,j])
        assert np.allclose(w,w.T)
        triples.append(w)
    return pair,np.array(triples),occ

def make_records(selected):
    pair,three,occ=quantum_ops()
    records=[]; cache={}; start=time.perf_counter()
    for group,split,rank,ids in selected:
        b1,b2=boundaries(ids); L=b1.T@b1+b2@b2.T
        ev,V=np.linalg.eigh(L);ev=np.maximum(ev,0)
        harm=ev<1e-9
        assert int(harm.sum())==D-N+1-rank
        assert np.sum(np.linalg.eigvalsh(b2.T@b2)>1e-9)==rank
        P=V[:,harm]@V[:,harm].T
        H=.15*pair+.45*three[list(ids)].sum(0)
        he,hu=np.linalg.eigh(H)
        v=VI[list(ids)].sum(0); e=EINC[list(ids)].sum(0)
        # Histograms of labelled incidences, invariant to relabelling.
        base=np.r_[np.bincount(v,minlength=9),np.bincount(e,minlength=9)]
        tetra=tetra_count(ids)
        # Local spectral moments form a stronger, non-topological summary.
        moments=np.r_[[np.mean(ev**k) for k in (2,3,4,6)],
                      [np.mean(he**k) for k in (2,3,4,6)]]
        rec=dict(group=group,split=split,rank=rank,beta=int(harm.sum()),ids=ids,base=base,
                 tetra=tetra,moments=moments,L=L,ev=ev,V=V,P=P,H=H)
        y={};ref={}
        for s in (.25,1.,4.,16.):
            q=float(np.exp(-2*s*ev).sum()/D)
            bound=(D-harm.sum())/D*np.exp(-2*s*ev[~harm].min())
            assert -1e-12<=q-harm.sum()/D<=bound+1e-12
            key='hodge_'+str(s)
            y[key]=q
            ref[key]=float(np.trace(expm(-2*s*L))/D)
            assert abs(ref[key]-q)<1e-10
        for t in (.5,1.5,3.):
            U=(hu*np.exp(-1j*t*he))@hu.T
            assert np.allclose(U.conj().T@U,np.eye(len(U)),atol=1e-10)
            prob=np.abs(U)**2
            y['return_'+str(t)]=float(np.mean(np.diag(prob)))
            p=occ@prob
            ent=np.clip(p,1e-15,1-1e-15)
            y['entropy_'+str(t)]=float(np.mean(-ent*np.log2(ent)-(1-ent)*np.log2(1-ent)))
            Uref=expm(-1j*t*H);pref=np.abs(Uref)**2
            ep=np.clip(occ@pref,1e-15,1-1e-15)
            ref['return_'+str(t)]=float(np.mean(np.diag(pref)))
            ref['entropy_'+str(t)]=float(np.mean(-ep*np.log2(ep)-(1-ep)*np.log2(1-ep)))
            assert np.max(np.abs(U-Uref))<1e-10
        rec['y']=y;rec['ref']=ref;records.append(rec)
    return records,time.perf_counter()-start

def features(r,kind):
    a=r['base']
    if kind=='base':return a
    if kind=='top':return np.r_[a,r['beta']]
    if kind=='motif':return np.r_[a,r['tetra']]
    if kind=='motif_top':return np.r_[a,r['tetra'],r['beta']]
    if kind=='spectral':return np.r_[a,r['tetra'],r['moments']]
    if kind=='spectral_top':return np.r_[a,r['tetra'],r['moments'],r['beta']]
    raise ValueError(kind)

def group_ci(values,groups,seed=SEED):
    df=pd.DataFrame({'v':values,'g':groups}).groupby('g').v.mean().to_numpy()
    rng=np.random.default_rng(seed)
    draws=df[rng.integers(0,len(df),(2000,len(df)))].mean(1)
    return float(df.mean()),*map(float,np.quantile(draws,[.025,.975]))

def model(kind):
    if kind=='ridge':return make_pipeline(StandardScaler(),Ridge(alpha=10.))
    return HistGradientBoostingRegressor(max_iter=120,max_leaf_nodes=7,min_samples_leaf=12,
          l2_regularization=2.,early_stopping=False,random_state=SEED)

def static_eval(records):
    rows=[]; raw=[]
    tr=np.array([r['split']=='train' for r in records]);te=np.array([r['split']=='test' for r in records])
    gs=np.array([r['group'] for r in records])
    for target in records[0]['y']:
      y=np.array([r['y'][target] for r in records])
      for learner in ('ridge','histgb'):
        losses={}
        for feat in ('base','top','motif','motif_top','spectral','spectral_top'):
          X=np.array([features(r,feat) for r in records])
          m=model(learner);m.fit(X[tr],y[tr]);pred=m.predict(X[te]);loss=(pred-y[te])**2
          losses[feat]=loss
          rows.append(dict(target=target,learner=learner,features=feat,mse=float(loss.mean()),
                           mae=float(np.abs(pred-y[te]).mean())))
        for a,b in [('base','top'),('motif','motif_top'),('spectral','spectral_top')]:
          gain,lo,hi=group_ci(losses[a]-losses[b],gs[te])
          raw.append(dict(target=target,learner=learner,baseline=a,candidate=b,gain_mse=gain,lo=lo,hi=hi))
        # Negative control, shuffle topology within the matched stratum independently.
        for rep in range(8):
          rng=np.random.default_rng(SEED+100+rep);top=np.array([r['beta'] for r in records])
          for g in np.unique(gs):
            ix=np.flatnonzero(gs==g);top[ix]=rng.permutation(top[ix])
          X=np.array([r['base'] for r in records]);X=np.column_stack([X,top])
          m=model(learner);m.fit(X[tr],y[tr]);p=m.predict(X[te])
          rows.append(dict(target=target,learner=learner,features=f'shuffle_{rep}',mse=float(np.mean((p-y[te])**2)),
                           mae=float(np.abs(p-y[te]).mean())))
      ref=np.array([r['ref'][target] for r in records])[te]
      err=ref-y[te]
      rows.append(dict(target=target,learner='exact',features='full_operator_reference',
                       mse=float(np.mean(err**2)),mae=float(np.mean(np.abs(err)))))
    return pd.DataFrame(rows),pd.DataFrame(raw)

def time_eval(records):
    rng=np.random.default_rng(SEED+300)
    by=defaultdict(list)
    for r in records:by[r['group']].append(r)
    rows=[]
    # Each stratum is one independent simulation episode. Its four known regimes
    # are sampled before each transition. No future state enters any feature.
    for group,rs in sorted(by.items()):
      d=D;z=rng.normal(size=d)
      randomP={}
      for j,r in enumerate(rs):
        Q,_=np.linalg.qr(rng.normal(size=(d,r['beta'])))
        randomP[j]=Q@Q.T
      Ds=[(r['V']*np.exp(-4*r['ev']))@r['V'].T for r in rs]
      for t in range(32):
        j=int(rng.integers(len(rs)));r=rs[j];L=r['L'];P=r['P'];M=Ds[j]
        h=float(z@P@z/d);hr=float(z@randomP[j]@z/d)
        oracle=float(np.dot(M@z,M@z)/d+.15**2)
        lam=r['ev'];lp=lam[lam>1e-9].min()
        gap=float(np.dot(M@z,M@z)/d-h)
        assert gap>=-1e-10 and gap<=np.exp(-8*lp)*float(z@z/d)+1e-10
        base=np.r_[r['base'],r['tetra'],z@z/d,z@L@z/d,(L@z)@(L@z)/d,
                   np.trace(L)/d,np.sum(L*L)/d]
        nxt=M@z+.15*rng.normal(size=d);target=float(nxt@nxt/d)
        rows.append(dict(group=group,split=r['split'],t=t,base=base,beta=r['beta'],
                         harmonic=h,random_harmonic=hr,y=target,oracle=oracle))
        z=nxt
    tr=np.array([r['split']=='train' for r in rows]);te=np.array([r['split']=='test' for r in rows])
    gs=np.array([r['group'] for r in rows]);y=np.array([r['y'] for r in rows])
    Z=np.array([r['base'] for r in rows])
    Xs={'base':Z,'beta':np.column_stack([Z,[r['beta'] for r in rows]]),
        'harmonic':np.column_stack([Z,[r['harmonic'] for r in rows]]),
        'random_harmonic':np.column_stack([Z,[r['random_harmonic'] for r in rows]])}
    scores=[];gains=[]
    for learner in ('ridge','histgb'):
      losses={}
      for name,X in Xs.items():
        m=model(learner);m.fit(X[tr],y[tr]);p=m.predict(X[te]);l=(p-y[te])**2
        losses[name]=l;scores.append(dict(learner=learner,features=name,mse=float(l.mean())))
      for name in ('beta','harmonic','random_harmonic'):
        g,lo,hi=group_ci(losses['base']-losses[name],gs[te])
        gains.append(dict(learner=learner,baseline='base',candidate=name,gain_mse=g,lo=lo,hi=hi))
    scores.append(dict(learner='exact',features='conditional_mean_oracle',
                       mse=float(np.mean((np.array([r['oracle'] for r in rows])[te]-y[te])**2))))
    return pd.DataFrame(scores),pd.DataFrame(gains)

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    with threadpool_limits(limits=1):
      sel=pool();records,secs=make_records(sel)
      print('structures',len(records),'strata',len(set(r['group'] for r in records)),'seconds',secs,flush=True)
      meta=[dict(group=r['group'],split=r['split'],rank=r['rank'],beta=r['beta'],
                 tetra=r['tetra'],faces=[TRIS[i] for i in r['ids']]) for r in records]
      (OUT/'structures.json').write_text(json.dumps(meta,indent=2))
      pd.DataFrame([dict(group=r['group'],split=r['split'],beta=r['beta'],tetra=r['tetra'],**r['y'])
                    for r in records]).to_csv(OUT/'static_targets.csv',index=False)
      a,b=static_eval(records);a.to_csv(OUT/'static_scores.csv',index=False);b.to_csv(OUT/'static_gains.csv',index=False)
      c,d=time_eval(records);c.to_csv(OUT/'time_scores.csv',index=False);d.to_csv(OUT/'time_gains.csv',index=False)
      print(b[b.target.isin(['hodge_4.0','return_1.5','entropy_1.5'])].to_string(index=False))
      print(c.to_string(index=False));print(d.to_string(index=False))
      # With K=0 the same pair Hamiltonian applies to every face arrangement.
      pair,_,_=quantum_ops();h0=.15*pair
      assert np.allclose(h0,h0.T)
      (OUT/'manifest.json').write_text(json.dumps(dict(seed=SEED,vertices=N,faces=8,
        groups=len(set(r['group'] for r in records)),structures=len(records),
        split_counts=pd.Series([r['split'] for r in records]).value_counts().to_dict(),
        construction_seconds=secs,null='K=0 removes all face terms; no topology dependence of quantum evolution',
        scope='Synthetic engineered mechanisms, not measured entanglement or real data.'),indent=2))
if __name__=='__main__':main()
