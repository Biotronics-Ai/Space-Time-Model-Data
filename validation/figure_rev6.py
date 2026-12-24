"""Vector figure from exact dimer and Hodge models."""
from pathlib import Path
import itertools, argparse
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from controlled import boundaries,TRIS,D

def main():
 parser=argparse.ArgumentParser()
 parser.add_argument('--out',type=Path,default=Path(__file__).resolve().parent/'outputs'/'fig11.pdf')
 out=parser.parse_args().out;out.parent.mkdir(parents=True,exist_ok=True)
 t=np.linspace(0,12,400);s=np.linspace(0,16,400)
 fs=[[(0,1,6),(0,2,4),(0,2,6),(0,3,6),(0,4,6),(1,3,4),(1,4,6),(2,5,6)],
     [(0,1,4),(0,2,3),(1,2,4),(1,2,5),(1,3,4),(1,3,6),(1,4,5),(2,4,5)]]
 fig,ax=plt.subplots(1,2,figsize=(9.2,3.35),constrained_layout=True)
 for delta in (0.,.5,2.,8.):
  om=np.sqrt(.3**2+(delta/2)**2)
  ax[0].plot(t,(.3/om)**2*np.sin(om*t)**2,label=f'Detuning {delta:g}')
 ax[0].set(xlabel='Time (model units)',ylabel='Transfer probability',title='(a) Two-mode exchange')
 ax[0].legend(fontsize=8);ax[0].grid(alpha=.25)
 for faces,label in zip(fs,['β₁=7','β₁=8']):
  ids=[TRIS.index(t) for t in faces];b,c=boundaries(ids)
  ev=np.maximum(np.linalg.eigvalsh(b.T@b+c@c.T),0)
  q=np.exp(-2*s[:,None]*ev).mean(1)
  ax[1].plot(s,q,label=label)
  ax[1].axhline(np.sum(ev<1e-9)/D,linestyle=':',linewidth=.9,color=ax[1].lines[-1].get_color())
 ax[1].set(xlabel='Relaxation parameter s',ylabel='Normalized heat trace',title='(b) Matched incidence complexes')
 ax[1].legend(fontsize=8);ax[1].grid(alpha=.25)
 fig.savefig(out);plt.close(fig)
 print(out)
if __name__=='__main__':main()
