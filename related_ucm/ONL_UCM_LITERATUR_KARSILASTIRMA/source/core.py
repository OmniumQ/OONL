from pathlib import Path
import csv,json,math,itertools,time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import svdvals
import r2_model as m
import tt_tools as tt
from wfa_tools import WA,norm_infty
D=Path(__file__).parent; rng=np.random.default_rng(20261206)
MU=.18; ETA=.2; LAM=.65; G=.25; T=.2; h=.005
AB=m.cb(m.a0)+2*m.gamma*m.cb(m.xcoef)*m.cb(m.ycoef)
TH=m.cb(m.ac)+m.cb(m.as_)+MU
FB=2*(ETA*AB+LAM*TH); L=1.5*G+FB

def save(name,rows):
 with (D/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def nn(x):return float(np.linalg.norm(x))
def sat(x):return G*abs(x)**2/(1+abs(x)**2)*x
def coeff(t,z,mode='B'):
 q=(abs(z[1,0])**2-abs(z[0,0])**2)/max(1.,nn(z)**2)
 return q,1+ETA*q if mode=='B' else 1.,7*t+(LAM*q if mode=='B' else 0.)
class Model:
 def __init__(self,k,kind='full'):
  self.w=m.basis(kind,3,k);self.n=len(self.w);self.k=k;self.deg=np.array([len(w) for w in self.w]);self.en=np.array([sum(j+1 for j in w) for w in self.w]);guard=m.basis(kind,3,k+2);I=m.ids(guard,3,k);self.ops=[m.sub(a,I) for a in m.ops(kind,guard)]
 def H(self,t,z,om,u=None,mode='B'):
  if u is None:u=z
  q,a,th=coeff(t,z,mode);A,Ac,As,B,C=self.ops;out=u*self.en+a*(A@u.T).T+np.cos(th)*(Ac@u.T).T+np.sin(th)*(As@u.T).T
  if om:out+=np.cos(om*t)*(B@u.T).T+np.sin(om*t)*(C@u.T).T
  if mode!='no_center':out[:,0]+=MU*np.array([np.exp(-1j*th)*u[1,0],np.exp(1j*th)*u[0,0]])
  return out
 def f(self,t,z,om,mode='B',linear=False):return -1j*(self.H(t,z,om,mode=mode)+(0 if linear else sat(z)))
 def init(self,c):
  x=np.zeros((2,self.n),complex);x[:,0]=[np.sqrt(.8),1j*np.sqrt(.2)] if c==0 else [np.sqrt(.35),np.sqrt(.65)];return x
 def ref(self,om,c,mode='B'):
  sol=solve_ivp(lambda t,z:self.f(t,z.reshape(2,-1),om,mode).ravel(),(0,T),self.init(c).ravel(),method='DOP853',rtol=2e-11,atol=2e-13,max_step=min(.02,.5/max(1,om)));assert sol.success;return sol.y[:,-1].reshape(2,-1)
def pad(z,n):
 out=np.zeros((2,n),complex);out[:,:z.shape[1]]=z;return out

def residual(guard,t,x,z,om,dt):
 x=pad(x,guard.n);z=pad(z,guard.n);mid=(x+z)/2;v=(z-x)/dt;tm=t+dt/2;r=nn(1j*v-guard.H(tm,mid,om)-sat(mid));K=nn(guard.H(tm,mid,om,v))+1.5*G*nn(v)+(7*TH+om*(m.cb(m.bf)+m.cb(m.cf))+FB*nn(v))*(nn(mid)+dt*nn(v)/2)
 return dt*r+dt*dt*K/4

def choose(z,old,delta,method,pred=None):
 a=np.sum(abs(z)**2,axis=0);target=max(0.,a.sum()-delta**2);ids=np.arange(len(a));old=old.copy();old[0]=True
 if method=='B':
  oi=sorted(ids[old & (ids!=0)],key=lambda i:(-a[i],i));ni=sorted(ids[~old],key=lambda i:(-a[i],i));o=np.r_[0,np.cumsum(a[oi])];n=np.r_[0,np.cumsum(a[ni])];best=None
  for j in range(len(oi)+1):
   k=int(np.searchsorted(n,max(0.,target-a[0]-o[j])-1e-13,side='left'))
   if k>len(ni):continue
   cost=1+j+k+.25*(len(oi)-j+k)
   if best is None or cost<best[0]:best=(cost,j,k)
  if best is None:return np.ones(len(a),bool)
  _,j,k=best;sel=[0]+oi[:j]+ni[:k]
 else:
  w=a if pred is None else np.sum(abs(pred)**2,axis=0);sel=[0];s=a[0]
  for j in sorted(ids[1:],key=lambda i:(-w[i],i)):
   if s>=target-1e-13:break
   sel.append(j);s+=a[j]
 mask=np.zeros(len(a),bool);mask[sel]=True
 if nn(z[:,~mask])>delta+1e-10:return np.ones(len(a),bool)
 return mask

def run(small,guard,om,c,method,param,ref):
 x=small.init(c);old=np.zeros(small.n,bool);old[0]=True;trace=[];total=0.;cost=0;sw=0;peak=0;start=time.perf_counter()
 for j in range(round(T/h)):
  t=j*h;p=x+h/2*small.f(t,x,om);z=x+h*small.f(t+h/2,p,om)
  if method=='fixed':mask=small.deg<=param
  elif method=='schedule':mask=small.deg<=(1 if t<T/4 else 3 if t<3*T/4 else 2)
  else:
   pred=x+h*small.f(t+h/2,x+h/2*small.f(t,x,om,linear=True),om,linear=True) if method=='L' else None;mask=choose(z,old,param,method,pred)
  J=nn(z[:,~mask]);total+=residual(guard,t,x,z,om,h)+J;sw+=int(np.count_nonzero(mask!=old));cost+=2*int(mask.sum());peak=max(peak,2*int(mask.sum()));x=z.copy();x[:,~mask]=0;old=mask
  if j%10==9:trace.append(dict(step=j+1,active=2*int(mask.sum()),q=coeff(t+h,x)[0],theta=coeff(t+h,x)[2],jump=J,bound=math.exp(L*T)*total))
 e=nn(pad(x,guard.n)-ref);b=math.exp(L*T)*total
 return dict(omega=om,case=c,method=method,param=param,error=e,bound=b,dimension_steps=cost,switches=sw,peak=peak,elapsed_s=time.perf_counter()-start,passed=e<=b+1e-9),x,trace

def degree_bound(A,k):
 a=[1.]
 for n in range(1,160):a.append(sum(d*A[d-1]*a[n-d] for d in range(1,min(3,n)+1))/n)
 return sum(a[max(0,k+1):])+2.**(-160)*math.exp(sum(A[d-1]*2.**d for d in range(1,4)))
def terms(t,om,a,th):
 out=[]
 for s,arr in [(a,m.a0),(np.cos(th),m.ac),(np.sin(th),m.as_),(np.cos(om*t),m.bf),(np.sin(om*t),m.cf)]:
  for w,c in arr:out.extend([(s*c,w,()),(s*np.conj(c),(),w)])
 s=a*1j*m.gamma*.2*.17
 return out+[(s,(0,1),()),(-s,(1,0),()),(s,(0,),(1,)),(-s,(1,),(0,)),(s,(),(1,0)),(-s,(),(0,1))]
def tt_from(z,k):return {p:tt.fromdense(z[(3**p-1)//2:(3**(p+1)-1)//2],p) for p in range(k+1)}
def tt_H(t,x,om,k):
 vac=np.array([[x[0][0]],[x[1][0]]]);q=(abs(vac[1,0])**2-abs(vac[0,0])**2)/max(1.,sum(tt.norm(v)**2 for v in x));a=1+ETA*q;th=7*t+LAM*q;out=[]
 for d in (0,1):
  res={p:[(1,tt.energy(v))] for p,v in x[d].items() if p and p<=k};res[0]=[(MU*np.exp((-1j if d==0 else 1j)*th),x[1-d][0])]
  for c,u,v in terms(t,om,a,th):
   for p,A in x[d].items():
    j=p+len(u)-len(v)
    if p>=len(v) and j<=k:res.setdefault(j,[]).append((c,tt.shift(A,p,u,v)))
  out.append({p:tt.add(v) for p,v in res.items()})
 return out
def cross(f,g):
 n,k=f.d,g.d;K=sum(np.kron(B,A.conj()) for A,B in zip(f.M,g.M));X=np.linalg.solve(np.eye(n*k)-K,np.outer(f.b.conj(),g.b).reshape(-1,order='F')).reshape((n,k),order='F');return f.a.conj()@X@g.a
