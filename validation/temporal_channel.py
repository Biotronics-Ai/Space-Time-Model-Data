"""Ordered depolarizing channels and thresholded Choi-transmission graphs.
The graph is a transmission summary, not a claim of temporal entanglement
between physical copies of a system or of a direct bypass.
"""
from pathlib import Path
from itertools import combinations
import json
import numpy as np
import pandas as pd
from controlled import SEED
from topology import adjacency,invariants

OUT=Path(__file__).resolve().parent/'outputs'/'channel_rev6'

def choi(q):
 phi=np.array([1.,0.,0.,1.])/np.sqrt(2)
 return q*np.outer(phi,phi)+(1-q)*np.eye(4)/4

def negativity(q):
 rho=choi(q)
 pt=rho.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
 ev=np.linalg.eigvalsh(pt)
 return float(-ev[ev<0].sum())

def run():
 OUT.mkdir(parents=True,exist_ok=True)
 rng=np.random.default_rng(SEED+901);rows=[];worst=0.
 for episode in range(500):
  # Exogenous conditions set the one-step noise levels before simulation.
  regime=rng.integers(0,2,size=6)
  p=np.where(regime==0,rng.uniform(.01,.15,6),rng.uniform(.25,.55,6))
  neg={}
  for i,j in combinations(range(7),2):
   q=float(np.prod(1-p[i:j]))
   observed=negativity(q);theory=max(0.,(3*q-1)/4)
   worst=max(worst,abs(observed-theory));assert abs(observed-theory)<1e-12
   neg[i,j]=theory
  for eta in (0.,.02,.10):
   edges=[e for e,n in neg.items() if n>eta]
   A=adjacency(7,edges);v=invariants(A)
   assert v['b1']==0
   rows.append(dict(episode=episode,threshold=eta,edges=len(edges),
                    skipped_edges=sum(j-i>1 for i,j in edges),
                    components=v['b0'],flag_b1=v['b1']))
 frame=pd.DataFrame(rows);frame.to_csv(OUT/'episodes.csv',index=False)
 summary=frame.groupby('threshold')[['edges','skipped_edges','components','flag_b1']].mean()
 summary.to_csv(OUT/'summary.csv')
 (OUT/'checks.json').write_text(json.dumps(dict(episodes=500,max_negativity_error=worst,
  note='Ordered depolarizing channels. A skip edge summarizes a composite channel.'),indent=2))
 print(summary.to_string(), 'max_error',worst)
if __name__=='__main__':run()
