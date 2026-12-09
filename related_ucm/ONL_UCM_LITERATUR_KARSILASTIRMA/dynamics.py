"""ONL feedback model, same midpoint scheme; rank-adaptive tensor train (path-tree).
Not the published BUG method. Entrywise nonlinearity and selection use dense sectors."""
import csv,sys,time,math
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
P=Path(__file__).parent;sys.path.insert(0,str(P/'source'))
import core as c,tt_tools as tt
T=.2;O=2*math.pi/T;Z=np.diag([-1.,1.]);G=c.G;KAP=.12
FB=c.FB+O*.1*math.sinh(.75);L=c.L+O*.1*math.sinh(.75)
def geo(K,q):
 r=.65+.1*q;return O*(1-{-1:math.cosh,0:lambda r:1.,1:math.cos}[K](r))/2
def frame(t):return np.exp(np.array([1.,-1.])*.2*np.sin(O*t))
def H(M,t,x,om,K,u=None):
 if u is None:u=x
 v=M.H(t,x,om,u)+geo(K,c.coeff(t,x)[0])*Z@u;v[:,0]-=KAP*Z@u[:,0];return v
def f(M,t,x,om,K):return -1j*(H(M,t,x,om,K)+c.sat(x))
def res(M,t,x,z,om,K,h):
 x=c.pad(x,M.n);z=c.pad(z,M.n);mid=(x+z)/2;v=(z-x)/h;tm=t+h/2;nv=c.nn(v);nm=c.nn(mid)
 r=c.nn(1j*v-H(M,tm,mid,om,K)-c.sat(mid));B=c.nn(H(M,tm,mid,om,K,v))+1.5*G*nv+(7*c.TH+om*(c.m.cb(c.m.bf)+c.m.cb(c.m.cf))+FB*nv)*(nm+h*nv/2)
 return h*r+h*h*B/4
def enc(x,k):return [c.tt_from(v,k) for v in x]
def den(x,k):return np.stack([tt.dense(v,k) for v in x])
def scale(x,s):return [{p:tt.scale(a,s[d]) for p,a in y.items()} for d,y in enumerate(x)]
def add(x,y,a,b):return [tt.sadd((a,u),(b,v)) for u,v in zip(x,y)]
def rnd(x,eps):
 a=[tt.rnd(v,1000000,eps/math.sqrt(2)) for v in x];return [v[0] for v in a],math.sqrt(sum(v[1]**2 for v in a))
def st(x):return sum(tt.storage(v) for v in x)
def tf(t,x,om,K,k):
 Ht=c.tt_H(t,x,om,k);vac=[x[0][0],x[1][0]];q=(abs(vac[1])**2-abs(vac[0])**2)/max(1.,sum(tt.norm(v)**2 for v in x));g=geo(K,q);out=[]
 for d in (0,1):
  s=2*d-1;src={p:tt.scale(a,s*g-(s*KAP if p==0 else 0)) for p,a in x[d].items()};nv={p:tt.fromdense(c.sat(tt.dense_tt(a)),p) for p,a in x[d].items()};out.append(tt.sadd((-1j,Ht[d]),(-1j,src),(-1j,nv)))
 return out
def solve(M,guard,K,case,om,h,delta,eps,new):
 x=M.init(case);Y=rnd(enc(x,M.k),0.)[0] if new else None;old=np.zeros(M.n,bool);old[0]=1
 opts=[(N,k,np.array([len(s)<=k and all(i<N for i in s) for s in M.w])) for N in (1,2,3) for k in range(1,M.k+1)]
 bd=peak=temp=rankmax=roundsum=metricerr=field_error=rankchanges=0;hist=[];pr=None;t0=time.perf_counter()
 for j in range(round(T/h)):
  t=j*h
  if new:
   X=scale(Y,frame(t));x=den(X,M.k);a=tf(t,X,om,K,M.k)
   if j==0:field_error=c.nn(den(a,M.k)-f(M,t,x,om,K))
   p=add(X,a,1,h/2);temp=max(temp,st(a),st(p));p,e0=rnd(p,eps);b=tf(t+h/2,p,om,K,M.k);zz=add(X,b,1,h);temp=max(temp,st(b),st(zz));zz,e1=rnd(zz,eps);z=den(zz,M.k);roundsum+=e0+e1
  else:
   mid=x+h/2*f(M,t,x,om,K);z=x+h*f(M,t+h/2,mid,om,K)
  cand=[]
  for N,k,mask in opts:
   J=c.nn(z[:,~mask])
   if J<=delta:cand.append((mask.sum()+.25*np.count_nonzero(mask!=old),J,N,k,mask))
  _,J,N,k,mask=min(cand,key=lambda v:v[:4]);pre=z.copy();pre[:,~mask]=0
  if new:
   ZZ,e2=rnd(enc(pre,M.k),eps);final=den(ZZ,M.k);roundsum+=e2;Y=scale(ZZ,1/frame(t+h));r=max(tt.rank(v) for v in ZZ);rankmax=max(rankmax,r);rankchanges+=int(pr is not None and pr!=r);pr=r;size=st(ZZ);metricerr=max(metricerr,abs(c.nn(final)**2-np.sum(abs(den(Y,M.k))**2*frame(t+h)[:,None]**2)))
  else:final=pre;size=2*int(mask.sum())
  bd+=res(guard,t,x,z,om,K,h)+c.nn(z-final);x=final;old=mask;peak=max(peak,size);hist.append((N,k,size))
 return x,dict(seconds=time.perf_counter()-t0,peak_storage=peak,mean_storage=float(np.mean([v[2] for v in hist])),peak_temp_storage=temp,peak_rank=rankmax,rank_changes=rankchanges,rounding_sum=roundsum,bound=math.exp(L*T)*bd,norm_drift=abs(c.nn(x)-1),max_degree=max(v[1] for v in hist),metric_error=metricerr,first_rhs_error=field_error)
def main():
 guard=c.Model(6);rows=[];h=.005;delta=2e-5;eps=2e-6
 for K in (-1,0,1):
  for case in (0,1):
   om=(20,80)[case];sol=solve_ivp(lambda t,z:f(guard,t,z.reshape(2,-1),om,K).ravel(),(0,T),guard.init(case).ravel(),method='DOP853',rtol=2e-10,atol=2e-12,max_step=min(.01,.5/om));assert sol.success;ref=sol.y[:,-1].reshape(2,-1)
   for k in (3,5):
    M=c.Model(k);x,a=solve(M,guard,K,case,om,h,delta,eps,False);y,b=solve(M,guard,K,case,om,h,delta,eps,True);er0=c.nn(c.pad(x,guard.n)-ref);er1=c.nn(c.pad(y,guard.n)-ref)
    row=dict(K=K,case=case,omega=om,degree_cap=k,h=h,AS_tol=delta,TT_tol=eps,full_dimension=2*M.n,old_error=er0,new_error=er1,old_new_difference=c.nn(x-y),**{'old_'+key:val for key,val in a.items()},**{'new_'+key:val for key,val in b.items()});rows.append(row)
    assert er0<=a['bound']+1e-8 and er1<=b['bound']+1e-8
    print('case',K,case,k,'errors',er0,er1,'storage',a['peak_storage'],b['peak_storage'],'time',a['seconds'],b['seconds'],'rank',b['peak_rank'],flush=True)
    with (P/'dynamics.csv').open('w',newline='') as ff:w=csv.DictWriter(ff,fieldnames=list(row));w.writeheader();w.writerows(rows)
if __name__=='__main__':main()
