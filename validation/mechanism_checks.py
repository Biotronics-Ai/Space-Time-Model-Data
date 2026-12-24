"""Exact physical checks for the energy-conditioned two-mode mechanism."""
from pathlib import Path
import json, csv
import numpy as np
from scipy.linalg import expm

OUT=Path(__file__).resolve().parent/'outputs'/'mechanism_rev6'

def check():
 rows=[];maxerr=0.
 # H = diag(delta/2,-delta/2) + J sigma_x, hbar=1.
 # Delta denotes the difference of the two local excitation energies.
 for delta in (0.,.5,2.,8.):
  for J in (0.,.3):
   H=np.array([[delta/2,J],[J,-delta/2]],float)
   omega=np.sqrt(J*J+(delta/2)**2)
   for t in np.linspace(0,12,121):
    p=float(abs(expm(-1j*t*H)[1,0])**2)
    theory=0. if omega==0 else float((J/omega)**2*np.sin(omega*t)**2)
    err=abs(p-theory);maxerr=max(maxerr,err)
    assert err<2e-12
    if J==0:assert p<1e-14
    assert p<= (0. if omega==0 else (J/omega)**2)+1e-12
    q=np.clip(p,0,1)
    entropy=0. if q in (0.,1.) else float(-q*np.log2(q)-(1-q)*np.log2(1-q))
    rows.append(dict(detuning=delta,coupling=J,time=t,transfer=p,mode_entropy=entropy))
 return rows,maxerr

def null_test():
 from controlled import quantum_ops,pool,TRIS
 pair,three,occ=quantum_ops()
 structures=pool()
 H0=.15*pair
 U0=expm(-1j*1.5*H0)
 worst=0.
 for _,_,_,ids in structures:
  H=.15*pair+0.*three[list(ids)].sum(0)
  worst=max(worst,float(np.max(np.abs(expm(-1j*1.5*H)-U0))))
 assert worst<1e-12
 return dict(structures=len(structures),max_operator_difference=worst)

if __name__=='__main__':
 OUT.mkdir(parents=True,exist_ok=True)
 rows,err=check()
 with (OUT/'dimer.csv').open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
 out=dict(dimer_max_error=err,quantum_mechanism_off=null_test(),
          note='Exact finite mode model; no experimental data.')
 (OUT/'checks.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
