import numpy as np, csv
from fractions import Fraction as Q
from pathlib import Path
p=Path(__file__).parent
Z=np.array([[1,0],[0,-1]],complex); X=np.array([[0,1],[1,0]],complex)
rows=[]
for d in [1,2,3,4,5,8,16,32,64,128]:
 E=np.zeros((d,d),complex); F=E.copy(); psi=np.zeros(d,complex)
 for j in range(1,(d+1)//2+1):
  i=2*(j-1); w=2.**(-j)
  psi[i]=np.sqrt(w/2)
  if i+1<d:
   psi[i+1]=1j*np.sqrt(w/2); E[i:i+2,i:i+2]=Z; F[i:i+2,i:i+2]=float(Q(j*j-1,j*j+1))*Z+float(Q(2*j,j*j+1))*X
 psi/=np.linalg.norm(psi); I=np.eye(d); A=2*I+E; B=3*I+F
 # Exact block inverse; odd scalar block is 1/3.
 P=E@E; Bi=(3*P-F)/8+(I-P)/3
 ops=[A+B,A-B,A@B,A@Bi,B@A,Bi@A]; values=[np.vdot(psi,M@psi) for M in ops]
 err=max(np.linalg.norm(B@Bi-I,ord=np.inf),np.linalg.norm((A@Bi)@B-A,ord=np.inf),np.linalg.norm((A+B)-B-A,ord=np.inf),np.linalg.norm((A-B)+B-A,ord=np.inf),np.linalg.norm(E@E-F@F,ord=np.inf))
 rows.append([d,*[str(complex(v)) for v in values],err,np.linalg.norm(A@B-B@A,ord=2)])
with (p/'results.csv').open('w') as f:
 w=csv.writer(f); w.writerow(['d','add','subtract','AB','ABinv','BA','BinvA','max_residual','commutator_norm']); w.writerows(rows)
# Infinite sums: weighted block means, remainder <= 2**-128 since each term unit modulus.
c=sum((Q(1,2**j)*Q(j*j-1,j*j+1) for j in range(1,129)),Q(0)); s=sum((Q(1,2**j)*Q(2*j,j*j+1) for j in range(1,129)),Q(0))
print(*rows[:5],sep='\n'); print('infinity',complex(6+float(c),float(s)),complex((6-float(c))/8,-float(s)/8)); print('max residual',max(r[-2] for r in rows)); print('tail bound',2.**-128)
