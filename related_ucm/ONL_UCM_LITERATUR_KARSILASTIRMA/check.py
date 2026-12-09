import csv,json,sys,time,math
from pathlib import Path
from fractions import Fraction as Q
from itertools import product
import numpy as np
P=Path(__file__).parent;sys.path.insert(0,str(P/'source'))
import core as c, tt_tools as tt
rng=np.random.default_rng(20261208)
def write(name,rows):
 with (P/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
# Cl(2,0,1): e1^2=e2^2=1, n^2=0; pairwise anticommute.
d=8; I=np.eye(d,dtype=np.int64); metric=(1,1,0)
def blade(i,j):
 s=(-1)**sum((i>>k&1)*(j>>l&1) for k in range(3) for l in range(k))
 for k in range(3):
  if i&j&(1<<k):s*=metric[k]
 return i^j,s
M=np.zeros((d,d,d),dtype=np.int64)
for i,j in product(range(d),repeat=2):
 k,s=blade(i,j);M[k,i,j]=s
def mul(a,b):return np.einsum('kij,i,j->k',M,a,b) if a.dtype!=object and b.dtype!=object else np.array([sum(int(M[k,i,j])*a[i]*b[j] for i in range(d) for j in range(d) if M[k,i,j]) for k in range(d)],object)
def eq(a,b):return np.array_equal(a,b)
assoc=sum(eq(mul(mul(I[i],I[j]),I[k]),mul(I[i],mul(I[j],I[k]))) for i,j,k in product(range(d),repeat=3))
# old ONL-AR quadratic formula vs single-generator restriction of Clifford
old=0; olddiv=0; arsing=0
for tau,idx in [(1,1),(0,4),(-1,3)]:
 # bivector e1 e2 squares -1
 for a,b,u,v in product(range(-2,3),repeat=4):
  x=a*I[0]+b*I[idx];y=u*I[0]+v*I[idx]
  assert eq(mul(x,y),(a*u+tau*b*v)*I[0]+(a*v+b*u)*I[idx]);old+=1
  det=u*u-tau*v*v
  if det:
   q=mul(x,(u*I[0]-v*I[idx]).astype(object))/Q(det)
   assert eq(mul(q,y.astype(object)),x);olddiv+=1
  else:arsing+=1
# independently construct exterior creation + metric contraction matrices
G=[]
for k in range(3):
 g=np.zeros((8,8),int)
 for j in range(8):
  sign=(-1)**((j&((1<<k)-1)).bit_count())
  g[j^(1<<k),j]=sign*(metric[k] if j&(1<<k) else 1)
 G.append(g)
B=[]
for i in range(8):
 z=I.copy()
 for k in range(3):
  if i>>k&1:z=z@G[k]
 B.append(z)
B=np.array(B)
rows=[];mr=0;invn=0;sing=0;diff=0
for j in range(500):
 a=rng.integers(-3,4,8);b=rng.integers(-3,4,8);A=np.einsum('i,ijk->jk',a,B);C=np.einsum('i,ijk->jk',b,B)
 for z,ref in [(a+b,A+C),(a-b,A-C),(mul(a,b),A@C)]:assert eq(np.einsum('i,ijk->jk',z,B),ref)
 # scalar+vector inverse exact, nilpotent radical included
 u,v,w,z=map(int,rng.integers(-3,4,4));den=u*u-v*v-w*w;bv=u*I[0]+v*I[1]+w*I[2]+z*I[4]
 if den:
  bi=(u*I[0]-v*I[1]-w*I[2]-z*I[4]).astype(object)/Q(den);q=mul(a.astype(object),bi);assert eq(mul(q,bv.astype(object)),a);invn+=1
 else:sing+=1
 # projection to scalar and e1 cannot preserve arbitrary products
 mask=np.array([1,1,0,0,0,0,0,0]);diff+=not eq(mul(a*mask,b*mask),mul(a,b)*mask)
 rows.append(dict(case=j,old_projection_diff=int(not eq(mul(a*mask,b*mask),mul(a,b)*mask)),denominator=den,division_valid=int(den!=0)))
write('clifford.csv',rows)
# Algebra bundle: local trivialisations by rotations of e1/e2 and null scaling.
def frame(co,si,nu):
 gen=[co*I[1].astype(object)+si*I[2].astype(object),-si*I[1].astype(object)+co*I[2].astype(object),nu*I[4].astype(object)]
 out=[]
 for i in range(8):
  a=I[0].astype(object)
  for k in range(3):
   if i>>k&1:a=mul(a,gen[k])
  out.append(a)
 return np.stack(out,axis=1)
frames=[(Q(1),Q(0),Q(1)),(Q(3,5),Q(4,5),Q(2)),(Q(5,13),Q(12,13),Q(1,3))];U=[frame(*p) for p in frames];V=[frame(a,-b,1/z) for a,b,z in frames];assert all(eq(u@v,I) for u,v in zip(U,V))
# compare same underlying physical/source operation, naive coordinates vs corrected transport
br=[]
for j in range(300):
 a=rng.integers(-3,4,8).astype(object);b=rng.integers(-3,4,8).astype(object);i,jj,k=rng.choice(3,3,replace=False);x=V[i]@a;y=V[jj]@b
 xk=V[k]@U[i]@x;yk=V[k]@U[jj]@y;ref=[a+b,a-b,mul(a,b)];good=[xk+yk,xk-yk,mul(xk,yk)];bad=[x+y,x-y,mul(x,y)]
 for r,s in zip(ref,good):assert eq(U[k]@s,r)
 # division scalar+vector with invertible denominator guaranteed a=5 and 3 components <=1
 b0=5*I[0]+int(rng.integers(-1,2))*I[1]+int(rng.integers(-1,2))*I[2]+int(rng.integers(-1,2))*I[4];den=int(b0[0]**2-b0[1]**2-b0[2]**2);bi=(2*b0[0]*I[0]-b0).astype(object)/Q(den);b0=b0.astype(object);yb=V[jj]@b0;yi=V[jj]@bi;transported=V[k]@U[jj]@yi;assert eq(U[k]@mul(xk,transported),mul(a,bi));assert eq(mul(mul(xk,transported),V[k]@b0),xk)
 br.append(dict(case=j,naive_add_diff=int(not eq(U[k]@bad[0],ref[0])),naive_sub_diff=int(not eq(U[k]@bad[1],ref[1])),naive_mul_diff=int(not eq(U[k]@bad[2],ref[2])),naive_div_diff=int(not eq(U[k]@mul(x,yi),mul(a,bi)))))
write('bundle.csv',br)
# verify all basis-pair automorphism relations and cycle compositions
for u in U:
 for a,b in product(I.astype(object),repeat=2):assert eq(u@mul(a,b),mul(u@a,u@b))
for i,j,k in product(range(3),repeat=3):assert eq(V[k]@U[j]@V[j]@U[i],V[k]@U[i])
summary=dict(clifford_associativity=assoc,old_ar_products=old,old_ar_divisions=olddiv,old_ar_singular=arsing,clifford_full_ops=1500,clifford_divisions=invn,clifford_singular=sing,projection_product_diff=diff,bundle_correct=4*len(br),bundle_naive={key:sum(row[key] for row in br) for key in br[0] if key!='case'},bundle_basis_pairs=192,bundle_composition=27)
(P/'algebra_summary.json').write_text(json.dumps(summary,indent=2));print(summary,flush=True)
