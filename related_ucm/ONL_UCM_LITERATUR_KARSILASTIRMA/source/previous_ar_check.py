from fractions import Fraction as F
from itertools import product
import numpy as np, json
from pathlib import Path
R={}
V=list(product(range(-2,3),repeat=2))
def mul(x,y,t):
 a,b=x;c,d=y;return (a*c+t*b*d,a*d+b*c)
# AR/NULL condition transport with exact rational checks
n=0
for eta,s in product(range(-3,4),[-2,-1,1,2]):
 tau=s*s*eta
 def T(x):return x[0],s*x[1]
 for x,y in product(V,repeat=2):
  assert T(mul(x,y,tau))==mul(T(x),T(y),eta);n+=1
R['AR_transport_exact']=n
# incompatible identity-coefficient transition
n=bad=0
for t,u in product(range(-3,4),repeat=2):
 for x,y in product(V,repeat=2):
  n+=1;bad+=mul(x,y,t)!=mul(x,y,u)
R['AR_untransported']={'tests':n,'fail':bad}
# MT transport all four operations, exact
n=sing=0
for c,d,a,b in product(range(-2,3),range(-2,3),range(-3,4),range(-3,4)):
 a,b=F(a),F(b);T=lambda x:x+c-d
 for op in [lambda x,y,k:x+y+k,lambda x,y,k:x-y-k,lambda x,y,k:(x+k)*(y+k)-k,lambda x,y,k:(x+k)/(y+k)-k]:
  try: v=op(a,b,c)
  except ZeroDivisionError:sing+=1;continue
  assert T(v)==op(T(a),T(b),d);n+=1
R['MT_transport']={'valid':n,'singular':sing}
# same source, AR -> SORT jet: naive E to E, truncation is not homomorphism
n=bad=0
for tau in range(-3,4):
 for x,y in product(V,repeat=2):
  a,b=x;c,d=y; ar=(*mul(x,y,tau),0);jet=(a*c,a*d+b*c,b*d);n+=1;bad+=ar!=jet
R['AR_SORT_naive']={'tests':n,'fail':bad}
# SR-RAD-QD: apply existing channels to same zero-projection AR source E_xi
err=0; rankdrop=0; qerr=0; maxinv=0
for xi in np.linspace(-1,1,401):
 E=np.array([[0,xi],[1,0]],complex); Fm=-1j*E.T; D=np.diag([np.sqrt(max(0,1-xi*xi)),0]); J=np.vstack([Fm,D]);err=max(err,float(np.linalg.norm(J.conj().T@J-np.eye(2))))
 rankdrop+=np.linalg.matrix_rank(Fm)<2
 if xi!=0:
  qerr=max(qerr,abs(np.trace((2*E)@np.linalg.inv(E))/2-2));maxinv=max(maxinv,float(np.linalg.norm(np.linalg.inv(E),2)))
R['SR_RAD_QD']={'tests':401,'rank_drop':int(rankdrop),'max_isometry_error':err,'max_QD_error':float(qerr),'max_inverse_norm':maxinv}
# AS source filtering in same state: scalar projection loses b, bound preserved by orthogonal criterion
n=unsafe=0
for a,b in V:
 for eps in [0,.5,1,2]:
  n+=1;unsafe+=abs(b)>eps
R['AS_scalar_only']={'tests':n,'unsafe':unsafe}
# SIM/SORT exact jet recovery, finite differences at changing condition
n=0
for a,b,c,t,u in product(range(-2,3),repeat=5):
 J=lambda t:(a+b*t+c*t*t,b+2*c*t,c)
 p,q,r=J(t);h=u-t;assert (p+h*q+h*h*r,q+2*h*r,r)==J(u);n+=1
R['SIM_SORT_jet_transport']=n
Path(__file__).with_name('results.json').write_text(json.dumps(R,indent=2));print(json.dumps(R,indent=2))
