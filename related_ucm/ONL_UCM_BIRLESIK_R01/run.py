import numpy as np, csv, time, sys
from pathlib import Path
from scipy.integrate import solve_ivp
from itertools import product
P=Path(__file__).parent;sys.path.insert(0,str(P/'source'))
import archived_r05 as old, core, previous_dynamics as pd
from onl_sort import Model as Sort, Source, BLOCH
from onl_as import select
I=np.eye(8); M=np.zeros((8,8,8));metric=(1,1,0)
for i,j in product(range(8),repeat=2):
 s=(-1)**sum((i>>k&1)*(j>>l&1) for k in range(3) for l in range(k))
 for k in range(3):
  if i&j&(1<<k):s*=metric[k]
 M[i^j,i,j]=s
mul=lambda a,b:np.einsum('kij,i,j->k',M,a,b)
left=lambda a:np.einsum('kij,i->kj',M,a)
E=left(I[2]); V=left(I[4]); R=V+V.T
assert np.allclose(E@E,I) and np.allclose(V@V,0) and np.allclose(E,E.T)
Z=np.array([-1,1]*4);edges=old.edges; Q=old.Q;T=old.T
norm=lambda x:float(np.linalg.norm(x))
def source_identity(a,b):
 # LAW-001 candidate: a typed source-identity operation, NOT multiplicative division.
 if a[0]!=b[0] or not np.array_equal(a[1],b[1]):raise ValueError("source identity requires identical operands")
 return a[1].copy()

def frame(th):
 c,s=np.cos(th),np.sin(th);gens=[c*I[1]+s*I[2],-s*I[1]+c*I[2],I[4]];out=[]
 for j in range(8):
  w=I[0]
  for k in range(3):
   if j>>k&1:w=mul(w,gens[k])
  out.append(w)
 return np.array(out).T

def qval(x):return np.sum(abs(x)**2*Z[None,:,None],axis=(1,2))/np.maximum(1,np.sum(abs(x)**2,axis=(1,2)))
class System:
 def __init__(self,p,K,k,g,hol,ar=1.,af=1.,nodes=7):
  self.p=p;self.f=core.Model(p);self.n=self.f.n;self.K=K;self.k=k;self.g=g;self.ar=ar;self.af=af;self.nodes=nodes;self.om=20
  self.edges=edges if nodes==7 else [];self.W=[frame(hol if j==0 else 0.) for j in range(len(self.edges))]
 def init(self,eps,extended=False):
  x=np.zeros((self.nodes,8,self.n),complex);x[:,0,0]=1/np.sqrt(2*self.nodes);x[:,1,0]=1j/np.sqrt(2*self.nodes)
  if self.nodes==7:x[1,0,0]+=eps;x[6,1,0]-=1j*eps
  if extended:x[0,2,0]+=.08;x[-1,4,0]+=.06j
  return x/norm(x)
 def frames(self,t,x):return np.array([frame(.3*np.sin(7*t)+.4*q+.07*i) for i,q in enumerate(qval(x))])
 def loc(self,t,x):
  q=qval(x);r=.65+.1*q;th=7*t+.65*q;fp={-1:np.cosh,0:lambda x:np.ones_like(x),1:np.cos}[self.K];d=(2*np.pi/T)*(1-fp(r))/2-.12;a=(1+.2*q)*np.exp(-1j*th);out=.25*abs(x)**2/(1+abs(x)**2)*x
  if self.ar:
   h=np.empty_like(x);h[:,0::2]=-d[:,None,None]*x[:,0::2]+a[:,None,None]*x[:,1::2];h[:,1::2]=d[:,None,None]*x[:,1::2]+a.conj()[:,None,None]*x[:,0::2];out+=self.ar*h
  if self.af:
   A,Ac,As,B,C=self.f.ops
   for v in range(self.nodes):
    u=x[v];q0=np.sum(Z*abs(u[:,0])**2)/max(1.,norm(u)**2);th0=7*t+.65*q0;aa=1+.2*q0;gg=(2*np.pi/T)*(1-fp(.65+.1*q0))/2
    z=u*self.f.en+aa*(A@u.T).T+np.cos(th0)*(Ac@u.T).T+np.sin(th0)*(As@u.T).T+np.cos(self.om*t)*(B@u.T).T+np.sin(self.om*t)*(C@u.T).T+gg*Z[:,None]*u
    z[:,0]-=.12*Z*u[:,0];z[0::2,0]+=.18*np.exp(-1j*th0)*u[1::2,0];z[1::2,0]+=.18*np.exp(1j*th0)*u[0::2,0];out[v]+=self.af*z
  if self.g:out+=self.g*np.einsum('ab,vbn->van',E+R,x)
  return -1j*out
 def rhs(self,t,x):
  out=self.loc(t,x)
  for (u,v),W in zip(self.edges,self.W):
   d=x[u]-W@x[v];h=self.k*(1+.25*norm(d)**2)*(d+self.g*E@d);out[u]-=1j*h;out[v]+=1j*W.T@h
  return out
 def order(self,t,x):
  v=self.rhs(t,x);hh=1e-6/max(1,self.k);acc=(self.rhs(t+hh,x+hh*v)-self.rhs(t-hh,x-hh*v))/(2*hh);rows=[]
  for (u,w),W in zip(self.edges,self.W):
   d=x[u]-W@x[w];dv=v[u]-W@v[w];da=acc[u]-W@acc[w];a=abs(d)**2;b=2*np.real(d.conj()*dv);c=abs(dv)**2+np.real(d.conj()*da);p=tuple(np.round([a.sum(),b.sum(),c.sum()],12));q=tuple(np.round([np.sum(Z[:,None]*y) for y in (a,b,c)],12));z=np.sum(d[0::2].conj()*d[1::2]);bl=[2*z.real,2*z.imag,-q[0]];rows.append(Source(p,q,(u,w),int(np.argmax(np.array(BLOCH)@bl))))
  m=Sort(rows,0);return m.sort(),sum(m.calls)
 def edge(self,x,j,h,D):
  u,v=self.edges[j];W=self.W[j];a=x[u].copy();b=W@x[v];d=a-b;mid=(a+b)/2;c=self.k*(1+.25*norm(d)**2);chi=.1*float(qval(x)[u]);unit=I[0].astype(complex)
  # unitary Clifford exponentials, MT shifted coordinates, actual AR right quotient
  s=np.exp(-1j*h*c)*(np.cos(h*c*self.g)*unit-1j*np.sin(h*c*self.g)*I[2]);den=s.conj();inv=s
  record=(("Omega0",u,j),s); s=source_identity(record,record); num_coord=s-chi*unit;inv_coord=inv-chi*unit;quot_coord=mul(num_coord+chi*unit,inv_coord+chi*unit)-chi*unit;qq=quot_coord+chi*unit
  D['division']=max(D['division'],norm(mul(den,inv)-unit))
  if norm(d)>1e-14:
   qd=np.vdot(d,left(qq)@d)/norm(d)**2;D['qd_imag']=max(D['qd_imag'],abs(qd.imag))
  dd=left(qq)@d/2;x[u]=mid+dd;x[v]=W.T@(mid-dd);D['null_max']=max(D['null_max'],norm(qq-qq[0]*unit))
  return x
 def step(self,t,x,h,D):
  order,calls=self.order(t,x);D['sort_keys']+=calls
  for j in order:x=self.edge(x,j,h/2,D)
  a=self.loc(t,x);b=self.loc(t+h/2,x+h*a/2);c=self.loc(t+h/2,x+h*b/2);d=self.loc(t+h,x+h*c);x=x+h*(a+2*b+2*c+d)/6
  for j in order[::-1]:x=self.edge(x,j,h/2,D)
  return x,order

def tt_sector(a,d,tol):
 dims=[a.shape[0],8]+[3]*d;v=a.reshape(dims);r=1;cores=[];err2=0.;ranks=[];loc=tol**2/(len(dims)-1)
 for n in dims[:-1]:
  u,s,vh=np.linalg.svd(v.reshape(r*n,-1),full_matrices=False);tail=np.r_[np.cumsum(s[::-1]**2)[::-1],0.];rr=next(i for i in range(1,len(s)+1) if tail[i]<=loc);err2+=tail[rr];cores.append(u[:,:rr].reshape(r,n,rr));v=s[:rr,None]*vh[:rr];r=rr;ranks.append(rr)
 cores.append(v.reshape(r,dims[-1],1));z=cores[0][0]
 for c in cores[1:]:z=np.tensordot(z,c,axes=1)
 return z.reshape(a.shape),sum(c.size for c in cores),max(ranks),np.sqrt(err2)

def solve(S,x0,N,tol,audit=None):
 h=T/N;x=x0.copy();U=S.frames(0,x);local=U.transpose(0,2,1)@x;prev=set(range(S.nodes*S.n));D=dict(division=0.,qd_imag=0.,null_max=0.,sort_keys=0);hist=[];ledger=[];sumcut=loss=frameerr=recovery=0.;last=None;sw=sc=0;t0=time.perf_counter()
 for j in range(N):
  t=j*h;x=U@local;z,order=S.step(t,x.copy(),h,D)
  if last is not None:sc+=sum(a!=b for a,b in zip(order,last))
  last=order;basis=Q if S.nodes==7 else np.eye(1);y=np.einsum('uv,vbw->ubw',basis.T,z);mag=np.linalg.norm(y,axis=1).ravel();budget=max(0.,tol-sumcut)/(2*(N-j));sel=select(dict(enumerate(mag)),prev,budget,.25,'onl') if tol else set(range(len(mag)));sw+=len(sel^prev);prev=sel;mask=np.array([i in sel for i in range(len(mag))]).reshape(S.nodes,S.n);y*=mask[:,None,:];a=np.einsum('uv,vbw->ubw',basis,y);cut1=norm(z-a)
  b=np.zeros_like(a);cnt=0;rank=1;pred=0.
  for d in range(S.p+1):
   i=(3**d-1)//2;k=(3**(d+1)-1)//2;v=a[:,:,i:k]
   if norm(v)==0:continue
   if tol:out,st,rr,er=tt_sector(v,d,budget/np.sqrt(S.p+1));b[:,:,i:k]=out;cnt+=st;rank=max(rank,rr);pred+=er**2
   else:b[:,:,i:k]=v;cnt+=v.size
  cut2=norm(a-b);sumcut+=cut1+cut2;
  if audit is not None:ledger.append(np.stack((b,z-a,a-b)))
  loss+=norm(z)**2-norm(b)**2;recovery=max(recovery,norm(b+(a-b)+(z-a)-z));U=S.frames(t+h,b);local=U.transpose(0,2,1)@b;frameerr=max(frameerr,norm(U@local-b));hist.append(dict(step=j+1,active=len(sel),rank=rank,storage=cnt,cut_as=cut1,cut_rad=cut2,tt_tail=np.sqrt(pred),norm=norm(b),budget=budget,remaining=max(0.,tol-sumcut),sort_order=';'.join(map(str,order))))
 x=U@local;ranks=[r['rank'] for r in hist]
 if audit is not None:np.savez_compressed(P/audit,ledger=np.array(ledger))
 return x,dict(seconds=time.perf_counter()-t0,steps=N,**D,frame_error=frameerr,SR_reconstruction=recovery,sum_cut=sumcut,norm_balance=abs(norm(x)**2+loss-norm(x0)**2),active_mean=float(np.mean([v['active'] for v in hist])),AS_switches=sw,sort_changes=sc,peak_rank=max(ranks),rank_changes=sum(a!=b for a,b in zip(ranks,ranks[1:])),peak_storage=max(v['storage'] for v in hist),max_AS_cut=max(v['cut_as'] for v in hist),max_RAD_cut=max(v['cut_rad'] for v in hist)),hist

def ref(S,x):
 r=solve_ivp(lambda t,y:S.rhs(t,y.reshape(x.shape)).ravel(),(0,T),x.ravel(),method='DOP853',rtol=1e-11,atol=1e-13,max_step=.01);assert r.success;return r.y[:,-1].reshape(x.shape)
def write(name,rows):
 with (P/name).open('w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=='__main__':
 rng=np.random.default_rng(20261208);checks=[]
 for K in (-1,0,1):
  for k in (1,10,100):
   S=System(0,K,k,0,0,af=0);x=S.init(.05);err=norm(S.rhs(.037,x)[:,:2,0]-old.rhs(.037,x[:,:2,0],K,k));checks.append(dict(model='R05',K=K,k=k,field_error=err));assert err<1e-11
  S=System(2,K,0,0,0,ar=0,nodes=1);z=rng.normal(size=(2,S.n))+1j*rng.normal(size=(2,S.n));z/=norm(z);x=np.zeros((1,8,S.n),complex);x[0,:2]=z;err=norm(S.rhs(.037,x)[0,:2]-pd.f(S.f,.037,z,S.om,K));checks.append(dict(model='word-Fock',K=K,k=0,field_error=err));assert err<1e-11
 write('reduction.csv',checks);rows=[];hist=[]
 for val in (np.zeros(8),I[4],I[0]):
  r=(('Omega0',0),val);assert np.array_equal(source_identity(r,r),val)
 assert norm(I[4])==1 and I[4,0]==0 and norm(mul(I[4],I[4]))==0
 U=frame(.2);assert norm(U.T@U-I)<1e-14
 assert max(norm(U@mul(a,b)-mul(U@a,U@b)) for a,b in product(I,repeat=2))<1e-14
 for K in (-1,0,1):
  for p,eps,g,hol,af in [(0,0.,0.,0.,0.),(0,.05,0.,0.,0.),(2,.05,.12,.2,1.)]:
   k=10 if K==0 else 1;S=System(p,K,k,g,hol,af=af);x=S.init(eps,extended=g!=0);r=ref(S,x);a,aa,ha=solve(S,x,40,.001);b,bb,hb=solve(S,x,80,.001,audit=f"SR_K{K}_p{p}_eps{eps}.npz");c,cc,hc=solve(S,x,80,0.);row=dict(K=K,k=k,p=p,eps=eps,g=g,holonomy=hol,dimension=x.size,coarse_error=norm(a-r),fine_error=norm(b-r),uncut_error=norm(c-r),refinement=norm(a-b),cut_difference=norm(b-c),**bb);rows.append(row);hist.extend([dict(K=K,k=k,p=p,eps=eps,**v) for v in hb]);write('results.csv',rows);write('history.csv',hist);print(K,k,p,eps,'err',row['fine_error'],'cut',row['cut_difference'],'rank',bb['peak_rank'],flush=True)
