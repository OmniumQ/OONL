"""R4 sector TT; dense only for validation. Run OPENBLAS_NUM_THREADS=1 python run.py."""
import numpy as np, math, csv, time
from pathlib import Path
import r2_model as m
D=Path(__file__).parent; N=3; g=m.g; L=m.L; T=.4; om=m.omega; deriv=om*(m.cb(m.ac)+m.cb(m.as_))
def scale(a,c):return [a[0]*c]+a[1:] if isinstance(a,list) else c*a
def add(ts):
    if not isinstance(ts[0][1],list):return sum(c*a for c,a in ts)
    a=[scale(v,c) for c,v in ts];p=len(a[0])
    if p==1:return [sum(v[0] for v in a)]
    out=[np.concatenate([v[0] for v in a],2)]
    for j in range(1,p-1):
        x=np.zeros((sum(v[j].shape[0] for v in a),N,sum(v[j].shape[2] for v in a)),complex);i=k=0
        for v in a:
            b=v[j];s,_,t=b.shape;x[i:i+s,:,k:k+t]=b;i+=s;k+=t
        out.append(x)
    return out+[np.concatenate([v[-1] for v in a],0)]
def sadd(*ts):
    out={}
    for c,x in ts:
        for p,a in x.items():out.setdefault(p,[]).append((c,a))
    return {p:add(v) for p,v in out.items()}
def qr(a):
    a=list(a)
    for j in range(len(a)-1):
        l,n,r=a[j].shape;q,b=np.linalg.qr(a[j].reshape(l*n,r),mode='reduced');a[j]=q.reshape(l,n,-1);a[j+1]=np.tensordot(b,a[j+1],axes=1)
    return a
def nt(a):return float(np.linalg.norm(qr(a)[-1])) if isinstance(a,list) else float(abs(a))
def norm(x):return math.sqrt(sum(nt(a)**2 for a in x.values()))
def storage(x):return sum(sum(a.size for a in v) if isinstance(v,list) else 1 for v in x.values())
def rank(x):return max((a.shape[2] for v in x.values() if isinstance(v,list) for a in v),default=1)
def rounded(a,cap,eps):
    if not isinstance(a,list) or len(a)==1:return a,0.
    a=qr(a);err2=0.;local=eps**2/(len(a)-1)
    for j in range(len(a)-1,0,-1):
        l,n,r=a[j].shape;u,s,vh=np.linalg.svd(a[j].reshape(l,n*r),full_matrices=False);tails=np.r_[np.cumsum(s[::-1]**2)[::-1],0.];rr=min(cap,next(q for q in range(1,len(s)+1) if tails[q]<=local));err2+=tails[rr];a[j]=vh[:rr].reshape(rr,n,r);a[j-1]=np.tensordot(a[j-1],u[:,:rr]*s[:rr],axes=1)
    return a,math.sqrt(err2)
def rnd(x,cap,eps):
    out={};e2=0.
    for p,a in x.items():
        b,e=rounded(a,cap,eps/math.sqrt(len(x)));out[p]=b;e2+=e**2
    return out,math.sqrt(e2)
def shift(a,p,u,v):
    row=np.ones(1,complex)
    if p:
        for j,k in enumerate(v):row=row@a[j][:,k,:]
        if len(v)==p:b=complex(row[0]);tail=[]
        else:tail=list(a[len(v):]);tail[0]=np.einsum('a,aib->ib',row,tail[0])[None,:,:];b=1.
    else:b=a;tail=[]
    pre=[]
    for k in u:
        q=np.zeros((1,N,1),complex);q[0,k,0]=1;pre.append(q)
    return scale(pre+tail,b) if pre or tail else b
def energy(a):
    d=[x*np.arange(1,N+1)[None,:,None] for x in a]
    if len(a)==1:return d
    out=[np.concatenate((a[0],d[0]),2)]
    for x,y in zip(a[1:-1],d[1:-1]):out.append(np.concatenate((np.concatenate((x,y),2),np.concatenate((np.zeros_like(x),x),2)),0))
    return out+[np.concatenate((d[-1],a[-1]),0)]
def terms(t):
    result=[]
    for c,arr in [(1,m.a0),(np.cos(om*t),m.ac),(np.sin(om*t),m.as_)]:
        for w,v in arr:result.extend([(c*v,w,()),(c*np.conj(v),(),w)])
    s=1j*m.gamma*.20*.17
    return result+[(s,(0,1),()),(-s,(1,0),()),(s,(0,),(1,)),(-s,(1,),(0,)),(s,(),(1,0)),(-s,(),(0,1))]
def H(t,x,k=None):
    res={p:[(1,energy(a))] for p,a in x.items() if p and (k is None or p<=k)}
    for c,u,v in terms(t):
        for p,a in x.items():
            q=p+len(u)-len(v)
            if p<len(v) or (k is not None and q>k):continue
            res.setdefault(q,[]).append((c,shift(a,p,u,v)))
    return {p:add(a) for p,a in res.items()}
def nv(x):
    a=x.get(0,0j);return {0:g*abs(a)**2/(1+abs(a)**2)*a}
def f(t,x,k):return sadd((-1j,H(t,x,k)),(-1j,nv(x)))
def dense_tt(a):
    if not isinstance(a,list):return np.array([a])
    z=a[0][0,:,:]
    for x in a[1:]:z=np.tensordot(z,x,axes=1)
    return z.reshape(-1)
def dense(x,k):return np.concatenate([dense_tt(x[p]) if p in x else np.zeros(N**p,complex) for p in range(k+1)])
def fromdense(v,p):
    if not p:return complex(v[0])
    a=[];r=1;z=v.copy()
    for j in range(p-1):
        u,s,vh=np.linalg.svd(z.reshape(r*N,-1),full_matrices=False);a.append(u.reshape(r,N,-1));r=len(s);z=s[:,None]*vh
    return a+[z.reshape(r,N,1)]
def dump(name,rows):
    with (D/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
if __name__ == "__main__":
    rng=np.random.default_rng(20261206);checks=[]
    for k in (2,3,4,5):
        for i in range(3):
            x={p:fromdense(rng.normal(size=N**p)+1j*rng.normal(size=N**p),p) for p in range(k+1)};t=float(rng.random());w=m.basis('full',N,k+3);op=m.ops('full',w);diag=np.array([sum(j+1 for j in q) for q in w]);v=dense(x,k+3)
            ref=diag*v+op[0]@v+np.cos(om*t)*(op[1]@v)+np.sin(om*t)*(op[2]@v);err=np.linalg.norm(dense(H(t,x),k+3)-ref)/np.linalg.norm(ref);ne=abs(norm(x)-np.linalg.norm(v))/np.linalg.norm(v)
            y,tail=rnd(x,2,0.);re=np.linalg.norm(dense(y,k+3)-v);te=abs(re-tail)/max(1.,re);assert max(err,ne,te)<1e-11,(err,ne,te)
            checks.append(dict(k=k,case=i,operator_error=err,norm_error=ne,rounding_error=re,rounding_tail=tail,tail_relative_error=te))
    dump('checks.csv',checks);print('checks done',flush=True)
    ref0,_=m.ref('full',6,0);ww=m.basis('full',N,6);ref=np.array([ref0.get(w,0) for w in ww]);ref5,_=m.ref('full',5,0);refine=m.dist(ref0,ref5)
    rows=[];traces=[]
    for k,cap,eps,h in [(3,2,0.,.01),(5,4,0.,.01),(7,4,0.,.01),(7,8,2e-6,.01),(10,8,2e-6,.01),(10,8,2e-6,.005)]:
        x={0:1.+0j};cum=0.;peak=1;mr=1;rrsum=0.;nonlin=0.;begin=time.perf_counter();steps=round(T/h);temp=1
        for j in range(steps):
            t=j*h;mid=t+h/2;pred,er0=rnd(sadd((1,x),(h/2,f(t,x,k))),cap,eps);y,er1=rnd(sadd((1,x),(h,f(mid,pred,k))),cap,eps)
            v=sadd((1/h,y),(-1/h,x));ym=sadd((.5,x),(.5,y));rv=sadd((1j,v),(-1,H(mid,ym)),(-1,nv(ym)));hv=H(mid,v);temp=max(temp,storage(rv),storage(hv))
            omitted=g*norm({p:a for p,a in ym.items() if p})**3;nr=norm(rv);center=nr+omitted;vn=norm(v);slope=norm(hv)+L*vn+deriv*(norm(ym)+h/2*vn)
            loc=h*center+h*h/4*slope;cum+=loc;nonlin+=h*omitted;rrsum+=er0+er1;x=y;peak=max(peak,storage(x));mr=max(mr,rank(x))
            traces.append(dict(k=k,cap=cap,epsilon_round=eps,h=h,step=j+1,storage=storage(x),rank=rank(x),mid_residual=nr,nonlinear_bound=omitted,slope=slope,local_bound=loc,certificate=math.exp(L*T)*cum,rounding_pred=er0,rounding_end=er1))
        elapsed=time.perf_counter()-begin;cert=math.exp(L*T)*cum;err=math.hypot(np.linalg.norm(dense(x,6)-ref),norm({p:a for p,a in x.items() if p>6}));assert err<cert+refine+1e-8
        rows.append(dict(k=k,rank_cap=cap,epsilon_round=eps,h=h,steps=steps,active_dense=(N**(k+1)-1)//(N-1),guard_dense=(N**(k+4)-1)//(N-1),peak_state_storage=peak,peak_state_rank=mr,peak_single_residual_or_Hv_storage=temp,certificate=cert,dense_ref6_error=err,ref6_ref5_difference=refine,rounding_sum=rrsum,nonlinear_integral_bound=nonlin,elapsed_s=elapsed));print(rows[-1],flush=True);dump('results.csv',rows);dump('trace.csv',traces)
    large=[]
    for p in (10,20,40,100,200):
        z=np.array([1,2j,3],complex)/np.sqrt(14);phase=np.exp(-1j*.317*np.arange(1,N+1));b=[(z*phase).reshape(1,N,1).copy() for _ in range(p)];mu=float(np.sum(abs(z)**2*np.arange(1,N+1)));var=float(np.sum(abs(z)**2*(np.arange(1,N+1)-mu)**2));expected=math.sqrt(p*var+(p*mu)**2);en=nt(energy(b));nn=nt(b);assert abs(en-expected)<1e-9 and abs(nn-1)<1e-12
        large.append(dict(p=p,dense_dimension=str(N**p),tt_storage=3*p,norm=nn,energy_norm=en,analytic_energy_norm=expected,absolute_error=abs(en-expected)))
    dump('large_implicit.csv',large);print('all done',len(checks),len(rows),len(large),flush=True)
