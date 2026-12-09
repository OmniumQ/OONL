from onl_sort import Model,Source
import numpy as np,csv,time
from pathlib import Path
P=Path(__file__).parent
rows=[]
# Z evolution rotates +/-y on the equator, so all Z moments vanish. Use nearest original six-axis codes.
for n in [128,1024,8192,32768]:
 for t in [0.,np.pi/4,np.pi/2]:
  S=[]
  for j in range(n):
   sign=1 if j%2==0 else -1
   # +/- y rotates by 2t about Z, q=0 remains constant
   x=-sign*np.sin(2*t);y=sign*np.cos(2*t)
   from onl_sort import BLOCH
   state=max(range(6),key=lambda k: BLOCH[k][0]*x+BLOCH[k][1]*y)
   S.append(Source((j//8,0,0),(0,0,0),((j%8)//4,0),state))
  rng=np.random.default_rng(42);S=[S[j] for j in rng.permutation(n)]
  m=Model(S,0);o=m.sort();e=Model(S,0);r=e.eager();assert o==r
  rows.append(dict(n=n,t=t,keys=sum(m.calls),stages=str(m.calls),eager_keys=sum(e.calls),match=True))
with (P/'ties.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
print(rows[-3:])
