import numpy as np, json,csv
from scipy.integrate import solve_ivp
from pathlib import Path
P=Path(__file__).parent
# 7 computational nodes: current ONL, historical triple, directed triple.
# Only the common source is geometric; nodes are representation states.
edges=[(0,2),(0,5),(1,2),(2,3),(4,5),(5,6),(1,4),(2,5),(3,6)]
B=np.zeros((7,len(edges)))
for j,(u,v) in enumerate(edges):B[u,j]=1;B[v,j]=-1
L=B@B.T
# common existing ONL geometry and saturated nonlinearity (finite two-direction reduction)
Z=np.diag([-1.,1.]); T=.2
# choose symmetric edge weights depending on both endpoints and preserve Hermiticity.
def parts(t,x,K,k):
 q=(abs(x[:,1])**2-abs(x[:,0])**2)/np.maximum(1,np.sum(abs(x)**2,axis=1))
 r=.65+.1*q; th=7*t+.65*q
 fp={-1:np.cosh,0:lambda x:np.ones_like(x),1:np.cos}[K](r)
 d=(2*np.pi/T)*(1-fp)/2-.12
 Hx=np.empty_like(x); a=1+.2*q
 Hx[:,0]=-d*x[:,0]+a*np.exp(-1j*th)*x[:,1]
 Hx[:,1]=d*x[:,1]+a*np.exp(1j*th)*x[:,0]
 Hx+=.25*abs(x)**2/(1+abs(x)**2)*x
 diff=B.T@x
 w=1+.25*np.sum(abs(diff)**2,axis=1)
 coupling=k*B@(w[:,None]*diff)
 return Hx,coupling,w

def run(K,k,eps,rtol):
 base=np.array([1.,1j])/np.sqrt(14)
 x=np.tile(base,(7,1)).astype(complex); x[1,0]+=eps;x[6,1]-=1j*eps
 x/=np.linalg.norm(x)
 def rhs(t,v):
  a,b,_=parts(t,v.reshape(7,2),K,k);return (-1j*(a+b)).ravel()
 sol=solve_ivp(rhs,[0,T],x.ravel(),method='DOP853',rtol=rtol,atol=rtol*.01,t_eval=np.linspace(0,T,101))
 assert sol.success
 X=sol.y.T.reshape(-1,7,2); end=X[-1]; mean=end.mean(0)
 # ONL-AR square (tau=1) covariance at final state
 mul=lambda a,b:np.stack((a[...,0]*b[...,0]+a[...,1]*b[...,1],a[...,0]*b[...,1]+a[...,1]*b[...,0]),axis=-1)
 delta=end-mean
 cov=mul(delta,delta).mean(0); res=np.linalg.norm(mul(end,end).mean(0)-mul(mean,mean)-cov)
 # SR/RAD: optimal rank-one truncation of node x direction tensor, exact tail via SVD
 s=np.linalg.svd(end,compute_uv=False); sv=np.linalg.svd(X,compute_uv=False)
 U,S,V=np.linalg.svd(end,full_matrices=False); proj=(U[:,:1]*S[:1])@V[:1,:]
 tail=np.linalg.norm(end-proj)
 a,b,w=parts(T,end,K,k)
 return dict(K=K,k=k,eps=eps,norm_error=float(np.max(abs(np.sum(abs(X)**2,axis=(1,2))-1))),spread=float(np.linalg.norm(delta)),covariance=float(np.linalg.norm(cov)),cov_residual=float(res),rank1_error=float(tail),rank_tail_residual=float(abs(tail-s[1])),rank1_eligible_steps=int(np.sum(sv[:,1]<=.01)),coupling_norm=float(np.linalg.norm(b)),weight_max=float(w.max()),nfev=sol.nfev),end