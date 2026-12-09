import numpy as np, json, csv, time
from pathlib import Path
from r02_model import parts,B,L,edges,T
from onl_sort import Model,Source,BLOCH
from onl_as import select
P=Path(__file__).parent
lam,Q=np.linalg.eigh(L); Ue,Ve=np.array(edges).T; bloch=np.array(BLOCH)
def ar_mul(a,b):return np.array([a[0]*b[0]+a[1]*b[1],a[0]*b[1]+a[1]*b[0]])
def ar_div(a,b):return ar_mul(a,np.array([b[0],-b[1]]))/(b[0]**2-b[1]**2)
def rhs(t,x,K,k):
 a,b,_=parts(t,x,K,k);return -1j*(a+b)
def sort_edges(t,x,K,k):
 v=rhs(t,x,K,k); hh=1e-6/max(1,k)
 acc=(rhs(t+hh,x+hh*v,K,k)-rhs(t-hh,x-hh*v,K,k))/(2*hh)
 d=x[Ue]-x[Ve];dv=v[Ue]-v[Ve];da=acc[Ue]-acc[Ve]
 a=abs(d)**2;b=2*np.real(d.conj()*dv);c=abs(dv)**2+np.real(d.conj()*da)
 p=np.stack([a.sum(1),b.sum(1),c.sum(1)],1);q=np.stack([a[:,1]-a[:,0],b[:,1]-b[:,0],c[:,1]-c[:,0]],1)
 bl=np.stack([2*np.real(d[:,0].conj()*d[:,1]),2*np.imag(d[:,0].conj()*d[:,1]),a[:,0]-a[:,1]],1);st=np.argmax(bl@bloch.T,axis=1)
 m=Model([Source(tuple(np.round(p[j],12)),tuple(np.round(q[j],12)),tuple(edges[j]),int(st[j])) for j in range(len(edges))],0)
 return m.sort(),m.calls
# unchanged R02 local Hamiltonian, midpoint frozen exponential

def locpar(t,x,K):
 q=(abs(x[:,1])**2-abs(x[:,0])**2)/np.maximum(1,np.sum(abs(x)**2,axis=1));r=.65+.1*q;th=7*t+.65*q
 fp={-1:np.cosh,0:lambda x:np.ones_like(x),1:np.cos}[K](r);d=(2*np.pi/T)*(1-fp)/2-.12
 n=.25*abs(x)**2/(1+abs(x)**2);a=(1+.2*q)*np.exp(-1j*th)
 return (n[:,0]+n[:,1])/2,-d+(n[:,0]-n[:,1])/2,a

def locapply(x,h,pars):
 mu,z,a=pars;w=np.sqrt(z*z+abs(a)**2);s=h*np.sinc(h*w/np.pi);c=np.cos(h*w);e=np.exp(-1j*h*mu)
 y=np.stack([z*x[:,0]+a*x[:,1],a.conj()*x[:,0]-z*x[:,1]],1)
 return e[:,None]*(c[:,None]*x-1j*s[:,None]*y)
def local(t,x,h,K):
 mid=locapply(x,h/2,locpar(t,x,K));return locapply(x,h,locpar(t+h/2,mid,K))
def edge_sweep(x,order,h,k):
 # exact nonlinear isolated edge flow: original R02 c=.25*k*||a-b||²
 for j in order:
  u,v=edges[j];a=x[u].copy();b=x[v].copy();d=a-b;m=(a+b)*.5
  c=.25*k*np.vdot(d,d).real;s=np.exp(-1j*h*c);q=ar_div(np.array([s,0j]),np.array([s.conjugate(),0j]));dd=.5*ar_mul(q,d)
  x[u]=m+dd;x[v]=m-dd
 return x

def step(t,x,h,K,k,phase,reverse=False):
 x=Q@(phase[:,None]*(Q.T@x));order,calls=sort_edges(t+h/2,x,K,k)
 if reverse:order=order[::-1]
 x=edge_sweep(x,order,h/2,k);x=local(t,x,h,K);x=edge_sweep(x,order[::-1],h/2,k)
 return Q@(phase[:,None]*(Q.T@x)),order,calls

def solve(K,k,eps,N,tol,trace=False):
 x=np.tile(np.array([1,1j])/np.sqrt(14),(7,1)).astype(complex);x[1,0]+=eps;x[6,1]-=1j*eps;x/=np.linalg.norm(x)
 h=T/N;phase=np.exp(-1j*k*lam*h/2);old=set(range(7));prev=None;sumcut=0.;loss2=0.;sortsw=0;assw=0;modehist=[];rankhist=[];cuts=0;calls=np.zeros(6,int);normerr=0.;history=[];feedback=0.;rankcut=0.;t0=time.perf_counter()
 for j in range(N):
  y,order,cc=step(j*h,x,h,K,k,phase);calls+=cc
  if j==0 and trace:
   rev,_,_=step(0,x,h,K,k,phase,True);feedback=float(np.linalg.norm(y-rev))
  if prev is not None:sortsw+=sum(a!=b for a,b in zip(order,prev))
  prev=order;z=Q.T@y
  if tol>0:
   S=select({i:float(np.linalg.norm(z[i])) for i in range(7)},old,tol/(2*N),.25,'onl');assw+=len(S^old);old=S
   cut=np.array([i not in S for i in range(7)]);a=float(np.linalg.norm(z[cut]));z[cut]=0;loss2+=a*a;sumcut+=a;cuts+=int(a>1e-14);y=Q@z
   uu,ss,vv=np.linalg.svd(y,full_matrices=False)
   if ss[1]<=tol/(2*N):
    b=float(ss[1]);y=(uu[:,:1]*ss[:1])@vv[:1,:];rank=1;sumcut+=b;loss2+=b*b;rankcut+=b
   else:rank=2
  else:a=0.;rank=2;S=set(range(7))
  x=y;modehist.append(len(S));rankhist.append(rank);normerr=max(normerr,abs(1-np.vdot(x,x).real-loss2))
  if trace and (j==0 or j==N-1 or (j+1)%max(1,N//20)==0):history.append(dict(step=j+1,t=(j+1)*h,order=order,active=sorted(S),rank=rank,local_mode_loss=a,accumulated_cut=sumcut))
 return x,dict(N=N,mean_modes=float(np.mean(modehist)),min_modes=min(modehist),max_modes=max(modehist),rank1_steps=rankhist.count(1),mode_switches=assw,sort_changes=sortsw,key_calls=int(sum(calls)),key_stages=calls.tolist(),mode_cut_steps=cuts,sum_cut=sumcut,rank_cut=rankcut,norm_balance=normerr,sort_order_effect=feedback,seconds=time.perf_counter()-t0),history
if __name__=='__main__':
 rows=[];hist=[]
 for K in [-1,0,1]:
  for k in [1,10,100,1000]:
   for eps in [0,.05]:
    N=max(40,int(.2*k*2));x,a,hist0=solve(K,k,eps,N,.01,True);f,b,_=solve(K,k,eps,2*N,.01);ref,c,_=solve(K,k,eps,2*N,0)
    row=dict(K=K,k=k,eps=eps,**a,refinement_difference=float(np.linalg.norm(x-f)),same_grid_no_cut_difference=float(np.linalg.norm(f-ref)),fine_mean_modes=b['mean_modes'],fine_sum_cut=b['sum_cut'],fine_norm_balance=b['norm_balance'],fine_mode_switches=b['mode_switches'],fine_rank1_steps=b['rank1_steps'],fine_seconds=b['seconds'],uncut_seconds=c['seconds'])
    rows.append(row);hist.extend([dict(K=K,k=k,eps=eps,**z) for z in hist0]);print(K,k,eps,'modes',a['mean_modes'],'sort',a['sort_changes'],'ref',row['refinement_difference'],'cut',row['same_grid_no_cut_difference'],flush=True)
 with (P/'results.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
 (P/'history.json').write_text(json.dumps(hist,indent=2));(P/'summary.json').write_text(json.dumps(rows,indent=2))
