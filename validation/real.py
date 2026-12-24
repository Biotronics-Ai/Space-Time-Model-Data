"""Past-only, regime-gated predictive complexes on non-visual sensor series.
These are learned associations, not measured entanglement or interventions.
"""
from pathlib import Path
from itertools import combinations
from functools import lru_cache
import io, zipfile, json, hashlib, sys
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path, connected_components
from sklearn.linear_model import Ridge
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.ensemble import HistGradientBoostingRegressor
from threadpoolctl import threadpool_limits
from topology import gf2_rank

ROOT=Path(__file__).resolve().parent; DATA=ROOT/'data'
CALENDAR='--past-only' not in sys.argv
OUT=ROOT/'outputs'/('real_rev6' if CALENDAR else 'real_pastonly_rev6')
SEED=20261226; N=8; H=3; LAG=3
COORDS={'Aotizhongxin':(116.397,39.982),'Changping':(116.230,40.217),
'Dingling':(116.220,40.292),'Dongsi':(116.417,39.929),'Guanyuan':(116.339,39.929),
'Gucheng':(116.184,39.914),'Huairou':(116.628,40.328),'Nongzhanguan':(116.461,39.937),
'Shunyi':(116.655,40.127),'Tiantan':(116.407,39.886),'Wanliu':(116.287,39.987),
'Wanshouxigong':(116.352,39.878)}

def load(name):
 if name=='Beijing':
  names=sorted(COORDS);series=[]
  with zipfile.ZipFile(DATA/'beijing.zip') as z:
   with zipfile.ZipFile(io.BytesIO(z.read('PRSA2017_Data_20130301-20170228.zip'))) as zz:
    for n in names:
     path=next(p for p in zz.namelist() if 'PRSA_Data_'+n+'_' in p)
     f=pd.read_csv(zz.open(path));idx=pd.to_datetime(f[['year','month','day','hour']])
     series.append(pd.Series(f['PM2.5'].to_numpy(),index=idx))
  x=pd.concat(series,axis=1).sort_index().asfreq('h').to_numpy(float)
  co=np.deg2rad([COORDS[n] for n in names]);lon=co[:,0];lat=co[:,1]
  a=np.sin((lat[:,None]-lat[None,:])/2)**2+np.cos(lat[:,None])*np.cos(lat[None,:])*np.sin((lon[:,None]-lon[None,:])/2)**2
  d=12742*np.arcsin(np.sqrt(np.clip(a,0,1)));w=np.zeros_like(d)
  for i in range(len(names)):
   near=[j for j in np.argsort(d[i],kind='stable') if j!=i][:3];w[i,near]=d[i,near]
  return x,np.maximum(w,w.T),6,24
 with np.load(DATA/(name+'.npz')) as f:x=f['data'][:,:,0].astype(float)
 w=np.zeros((x.shape[1],x.shape[1]));f=pd.read_csv(DATA/(name+'.csv'))
 for i,j,c in f[['from','to','cost']].itertuples(index=False,name=None):
  i=int(i);j=int(j)
  if i!=j and c>0:w[i,j]=w[j,i]=min(w[i,j],c) if w[i,j]>0 else c
 return x,w,12,288

def choose_patches(w):
 dist=shortest_path(csr_matrix(w),directed=False);A=w>0;eligible=[]
 for i in range(len(w)):
  ix=np.lexsort((np.arange(len(w)),dist[i]))[:N]
  if not np.isfinite(dist[i,ix]).all():continue
  ix=np.array([i]+[j for j in ix if j!=i])
  if len(ix)!=N:continue
  a=A[np.ix_(ix,ix)]
  c=connected_components(csr_matrix(a),directed=False,return_labels=False)
  if c==1 and a.sum()/2-N+1>0:eligible.append((i,ix,a))
 if not eligible:raise ValueError('No cyclic patches')
 use=np.unique(np.linspace(0,len(eligible)-1,min(8,len(eligible))).round().astype(int))
 return [eligible[j] for j in use],len(eligible)

def bits(xs):
 return sum(1<<int(i) for i in xs)

class Complex:
 def __init__(self,n):
  self.n=n;self.edges=list(combinations(range(n),2));self.tris=list(combinations(range(n),3))
  self.ei={e:i for i,e in enumerate(self.edges)}
  self.cols=[bits(self.ei[e] for e in combinations(t,2)) for t in self.tris]
 @lru_cache(maxsize=200000)
 def beta(self,emask,fmask):
  parent=list(range(self.n))
  def root(i):
   while parent[i]!=i:i=parent[i]
   return i
  m=emask.bit_count()
  for k,(i,j) in enumerate(self.edges):
   if emask>>k&1:parent[root(i)]=root(j)
  c=len({root(i) for i in range(self.n)})
  rank=gf2_rank(col for k,col in enumerate(self.cols) if fmask>>k&1)
  b=m-self.n+c-rank
  assert b>=0
  return b,c
 def encode(self,edges,faces):
  fm=bits(faces);em=bits(edges)
  for i in faces:em|=self.cols[i]
  return em,fm
 def controls(self,em,fm,rng):
  avail=[i for i,col in enumerate(self.cols) if col&em==col]
  k=fm.bit_count()
  assert len(avail)>=k
  chosen=rng.choice(avail,size=k,replace=False) if k else []
  cm=bits(chosen)
  return self.beta(em,cm)[0],int(cm==fm)

def features_poly(x,pairs,triples):
 out=[x]
 if pairs:out.append(np.column_stack([x[:,i]*x[:,j] for i,j in pairs]))
 if triples:out.append(np.column_stack([x[:,i]*x[:,j]*x[:,k] for i,j,k in triples]))
 return np.column_stack(out)

def fit_coeff(x,y,alpha):
 m=make_pipeline(StandardScaler(),Ridge(alpha=alpha))
 m.fit(x,y)
 c=m[-1].coef_
 return c/m[0].scale_ if c.ndim==1 else c/m[0].scale_[None,:]

def gate_threshold(a):
 # Fixed 75th percentile of absolute contributions on mechanism training only.
 return float(np.quantile(np.abs(a),.75)) if a.size else float('inf')

def summary(v):
 if not len(v):return [0.,0.,0.]
 return [float(np.abs(v).sum()),float(np.max(np.abs(v))),float(np.linalg.norm(v))]

def build_patch(x,a,center,cut0,cut1,cut2,stride,day,rng):
 # x is T x N standardized on the first, mechanism-only segment.
 ts=np.arange(4*LAG,len(x)-H,stride)
 lags=np.array([0,3,6,9,12])
 ok=np.isfinite(x[ts[:,None]-lags[None,:],:]).all(axis=(1,2))
 ok &= np.isfinite(x[ts+H]).all(axis=1)
 ts=ts[ok]
 hist=x[ts[:,None]-lags[None,:],:]
 target=x[ts+H]
 mech=ts+H<cut0
 fit=(ts>=cut0)&(ts+H<cut1)
 val=(ts>=cut1)&(ts+H<cut2)
 test=ts>=cut2
 if min(mech.sum(),fit.sum(),val.sum(),test.sum())<20:raise ValueError('Too few observations')
 sp=Complex(N);tm=Complex(5)
 pairs=sp.edges;trip=sp.tris
 # Spatial quadratic model for every destination, with predictors only at origin.
 xp=features_poly(hist[:,0,:],pairs,[])
 cs=fit_coeff(xp[mech],target[mech],30.)
 # c[j,i] x_i and c[j,(i,k)] x_i x_k define predictive contributions.
 lin=cs[:,:N]
 quad=cs[:,N:]
 pi={p:k for k,p in enumerate(pairs)}
 allowed_e=[i for i,(u,v) in enumerate(pairs) if a[u,v]]
 allowed_f=[q for q,(u,v,w) in enumerate(trip)
            if int(a[u,v])+int(a[u,w])+int(a[v,w])>=2]
 def sp_scores(xx):
  ec=np.stack([np.maximum(np.abs(lin[u,v]*xx[:,v]),np.abs(lin[v,u]*xx[:,u]))
              for u,v in pairs],axis=1)
  fc=np.stack([np.maximum.reduce([
    np.abs(quad[u,pi[v,w]]*xx[:,v]*xx[:,w]),
    np.abs(quad[v,pi[u,w]]*xx[:,u]*xx[:,w]),
    np.abs(quad[w,pi[u,v]]*xx[:,u]*xx[:,v])])
    for u,v,w in trip],axis=1)
  return ec,fc
 ec,fc=sp_scores(hist[:,0,:])
 se=gate_threshold(ec[mech][:,allowed_e]);sf=gate_threshold(fc[mech][:,allowed_f])
 # Temporal multilinear cubic model for the center's future value.
 tp=tm.edges;tf=tm.tris
 tx=hist[:,:,0]
 ct=fit_coeff(features_poly(tx[mech],tp,tf),target[mech,0],30.)
 tec=np.column_stack([np.abs(ct[5+k]*tx[:,u]*tx[:,v]) for k,(u,v) in enumerate(tp)])
 tfc=np.column_stack([np.abs(ct[5+len(tp)+k]*tx[:,u]*tx[:,v]*tx[:,w])
                      for k,(u,v,w) in enumerate(tf)])
 te=gate_threshold(tec[mech]);tt=gate_threshold(tfc[mech])
 rows=[];same=0;same_top=0;control_n=0
 path=[tm.ei[(i,i+1)] for i in range(4)]
 for z in range(len(ts)):
  es=[i for i in allowed_e if ec[z,i]>se];fs=[i for i in allowed_f if fc[z,i]>sf]
  et=[i for i in range(len(tp)) if tec[z,i]>te]+path;ft=[i for i in range(len(tf)) if tfc[z,i]>tt]
  sm,sfmask=sp.encode(es,fs);tmk,tfmask=tm.encode(set(et),ft)
  bs,cs0=sp.beta(sm,sfmask);bt,ct0=tm.beta(tmk,tfmask)
  rs,ss=sp.controls(sm,sfmask,rng);rt,st=tm.controls(tmk,tfmask,rng)
  same+=ss+st;same_top+=int(rs==bs)+int(rt==bt);control_n+=2
  # Raw values, common summaries, gate counts and connectivity are available
  # to the matched baseline. The detailed raw-gate baseline gets every gate.
  h=hist[z];eset=[ec[z,i] for i in allowed_e];fset=[fc[z,i] for i in allowed_f]
  common=np.r_[h[:,0],h.mean(1),h.std(1),h[0],summary(eset),summary(fset),
      summary(tec[z]),summary(tfc[z]),sm.bit_count(),sfmask.bit_count(),cs0,
      tmk.bit_count(),tfmask.bit_count(),ct0]
  if CALENDAR:
   phase=2*np.pi*ts[z]/day
   common=np.r_[common,np.sin(phase),np.cos(phase),np.sin(phase/7),np.cos(phase/7)]
  detail=np.r_[[float(sm>>i&1) for i in range(len(pairs))],
               [float(sfmask>>i&1) for i in range(len(trip))],
               [float(tmk>>i&1) for i in range(len(tp))],
               [float(tfmask>>i&1) for i in range(len(tf))]]
  rows.append((common,detail,bs,bt,rs,rt))
 meta=dict(mechanism_rows=int(mech.sum()),fit_rows=int(fit.sum()),validation_rows=int(val.sum()),
           test_rows=int(test.sum()),spatial_candidate_edges=len(allowed_e),
           spatial_candidate_faces=len(allowed_f),thresholds=[se,sf,te,tt],
           control_unchanged=same,control_topology_unchanged=same_top,control_total=control_n)
 return ts,target[:,0],fit,val,test,rows,meta

def boot(diff,t,stride,day,seed):
 # Resample contiguous blocks of forecast origins, including all patches.
 f=pd.DataFrame({'t':t,'d':diff}).groupby('t',sort=True).d.mean().to_numpy()
 n=len(f);b=min(n,max(1,round(day/stride)));k=(n+b-1)//b
 rng=np.random.default_rng(seed);starts=rng.integers(0,n-b+1,size=(2000,k))
 c=np.r_[0.,np.cumsum(f)];lengths=np.full(k,b);lengths[-1]=n-(k-1)*b
 q=(c[starts+lengths]-c[starts]).sum(1)/n
 return float(f.mean()),*map(float,np.quantile(q,[.025,.975]))

def run(name):
 x,w,stride,day=load(name);ps,eligible=choose_patches(w)
 T=len(x);c0=int(.4*T);c1=int(.7*T);c2=int(.8*T)
 mu=np.nanmean(x[:c0-H],axis=0);sd=np.nanstd(x[:c0-H],axis=0)
 sd=np.where(sd>1e-9,sd,1);x=(x-mu)/sd
 parts=[];meta=[];rng=np.random.default_rng(SEED)
 for p,(center,ix,a) in enumerate(ps):
  ts,y,tr,va,te,rr,m=build_patch(x[:,ix],a,center,c0,c1,c2,stride,day,rng)
  common=np.array([r[0] for r in rr]);detail=np.array([r[1] for r in rr])
  top=np.array([r[2:4] for r in rr],float);ctrl=np.array([r[4:6] for r in rr],float)
  common=np.column_stack([common,np.tile(np.eye(len(ps))[p],(len(ts),1))])
  parts.append((ts,y,tr,va,te,common,detail,top,ctrl))
  meta.append(dict(center=int(center),nodes=ix.tolist(),**m))
 t,y,tr,va,te,Z,R,S,C=[np.concatenate([p[j] for p in parts],axis=0) for j in range(9)]
 specs={'base':Z,'spatial':np.c_[Z,S[:,0]],'temporal':np.c_[Z,S[:,1]],
        'joint':np.c_[Z,S],'random_faces':np.c_[Z,C],
        'raw_gates':np.c_[Z,R],'raw_top':np.c_[Z,R,S]}
 out=OUT/name;out.mkdir(parents=True,exist_ok=True)
 scores=[];gains=[];losses={}
 with threadpool_limits(limits=1):
  for learner in ('ridge','histgb'):
   for key,X in specs.items():
    if learner=='ridge':m=make_pipeline(StandardScaler(),Ridge(alpha=30.))
    else:m=HistGradientBoostingRegressor(max_iter=100,max_leaf_nodes=15,min_samples_leaf=50,
            l2_regularization=2.,early_stopping=False,random_state=SEED)
    m.fit(X[tr],y[tr]);p=m.predict(X[te]);loss=(p-y[te])**2
    losses[learner+'_'+key]=loss
    mse=float(pd.Series(loss).groupby(t[te]).mean().mean()) if CALENDAR else float(loss.mean())
    ae=np.abs(p-y[te])
    mae=float(pd.Series(ae).groupby(t[te]).mean().mean()) if CALENDAR else float(ae.mean())
    scores.append(dict(learner=learner,features=key,mse=mse,mae=mae,dimensions=X.shape[1]))
   for a,b in [('base','spatial'),('base','temporal'),('base','joint'),
               ('base','random_faces'),('random_faces','joint'),('raw_gates','raw_top')]:
    d=losses[learner+'_'+a]-losses[learner+'_'+b]
    row=dict(learner=learner,baseline=a,candidate=b)
    for days in (1,3,7):
     g,lo,hi=boot(d,t[te],stride,days*day,SEED+days)
     row.update({f'gain_{days}d':g,f'lo_{days}d':lo,f'hi_{days}d':hi})
    gains.append(row)
 persist=Z[:,0] # standardized center at lag 0
 e=(persist[te]-y[te])**2;ae=np.abs(persist[te]-y[te])
 pm=float(pd.Series(e).groupby(t[te]).mean().mean()) if CALENDAR else float(e.mean())
 pa=float(pd.Series(ae).groupby(t[te]).mean().mean()) if CALENDAR else float(ae.mean())
 scores.append(dict(learner='reference',features='persistence',mse=pm,mae=pa,dimensions=1))
 pd.DataFrame(scores).to_csv(out/'scores.csv',index=False)
 pd.DataFrame(gains).to_csv(out/'gains.csv',index=False)
 pd.DataFrame({'origin':t[te],**losses}).to_csv(out/'test_losses.csv',index=False)
 (out/'manifest.json').write_text(json.dumps(dict(name=name,shape=list(x.shape),eligible=eligible,
  selected=len(ps),calendar=CALENDAR,cutoffs=[c0,c1,c2],stride=stride,horizon=H,patches=meta,
  note='Learned predictive associations, not physical entanglement. Shared traffic source.'),indent=2))
 print(name,'rows',len(y),'test',int(te.sum()),'patches',len(ps),flush=True)

if __name__=='__main__':
 OUT.mkdir(parents=True,exist_ok=True)
 for name in ('Beijing','PEMS04','PEMS08'):run(name)
