from pathlib import Path
from urllib.request import urlopen,Request
import hashlib
D=Path(__file__).resolve().parent/'data';D.mkdir(exist_ok=True)
FILES={
'beijing.zip':('https://archive.ics.uci.edu/static/public/501/beijing+multi+site+air+quality+data.zip','b04da438b2f331ac0ffd45aebdfec0d20d2367feb5f6948c4b1f7ce1191e33c4'),
'PEMS04.npz':('https://zenodo.org/records/7816008/files/PEMS04.npz?download=1','95a3c9b720fffdb85f0330d09bfab41b0b3cad0ca86c0d7d5f3accacb4ac999a'),
'PEMS04.csv':('https://zenodo.org/records/7816008/files/PEMS04.csv?download=1','68ffaa80447eb34428a9999dc28363c61406ec0fd714686d0582d2386ac6f5f7'),
'PEMS08.npz':('https://zenodo.org/records/7816008/files/PEMS08.npz?download=1','e1d03ce74e9fb79149e6e7c37c680214822c4a285baa2f42278cacabcd25c075'),
'PEMS08.csv':('https://zenodo.org/records/7816008/files/PEMS08.csv?download=1','859d68e7583ed4e6016588eaaca494d3ece286dae361614c5c1833017f87eaa7')}
def main():
 for name,(url,sha) in FILES.items():
  p=D/name
  if p.exists() and hashlib.sha256(p.read_bytes()).hexdigest()==sha:continue
  with urlopen(Request(url,headers={'User-Agent':'ResearchReproducibility/1.0'}),timeout=120) as r:b=r.read()
  if hashlib.sha256(b).hexdigest()!=sha:raise ValueError('Checksum mismatch: '+name)
  p.write_bytes(b)
if __name__=='__main__':main()
