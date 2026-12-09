import numpy as np, csv, time, pathlib, json
from onl_sort import Model, Source, BLOCH
P=pathlib.Path(__file__).parent

def write(name,rows):
 with (P/name).open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

def directions(n):
 j=np.arange(1,n+1,dtype=float); return (j*j-1)/(j*j+1),2*j/(j*j+1)
# R01 F_j; dimensionless U=exp(-itF) for |0> per block, then Z evolution.
rows=[]; theta=np.pi/2; weights=2.**(-np.arange(1,129,dtype=float)); c,s=directions(128)
pinf=float(np.sum(weights*s*s));
for n in [1,2,3,4,8,16,24,32,64,128]:
 c,s=directions(n); w=2.**(-np.arange(1,n+1,dtype=float)); w/=w.sum();
 for t in [0,np.pi/8,np.pi/4,np.pi/2,np.pi]:
  a=np.sqrt(w)*(np.cos(t)-1j*c*np.sin(t)); b=-1j*np.sqrt(w)*s*np.sin(t)
  expected=float(np.dot(w,s*s)*np.sin(t)**2); prob=float(np.vdot(b,b).real)
  rows.append(dict(blocks=n,d=2*n,t=t,p_transfer=prob,norm_error=abs(np.vdot(a,a).real+np.vdot(b,b).real-1),formula_error=abs(prob-expected),infinite_error=abs(prob-pinf*np.sin(t)**2),tail_bound=2.**(-n)))
write('quantum.csv',rows)
# Gate order difference E then F or F then E on normalized +y states; exact block formula.
order=[]
for n in [1,2,4,8,16,32,64]:
 c,s=directions(n);w=2.**(-np.arange(1,n+1,dtype=float));w/=w.sum();a=np.sqrt(w/2).astype(complex);b=1j*a
 def F(a,b,t):return np.cos(t)*a-1j*np.sin(t)*(c*a+s*b),np.cos(t)*b-1j*np.sin(t)*(s*a-c*b)
 def E(a,b,t):return np.exp(-1j*t)*a,np.exp(1j*t)*b
 for t in [np.pi/8,np.pi/4,np.pi/2]:
  u=np.stack(E(*F(a,b,t),t));v=np.stack(F(*E(a,b,t),t));fid=abs(np.vdot(u,v))**2
  order.append(dict(blocks=n,t=t,state_distance=float(np.linalg.norm(u-v)),fidelity=float(fid),norm_error=max(abs(np.linalg.norm(u)-1),abs(np.linalg.norm(v)-1))))
write('order.csv',order)
# Scaling: uniform weights, avoids concentrated-tail assumption. Dense matrix is not allocated.
scale=[]
for q in [4,8,12,16,20]:
 d=2**q;n=d//2;c,s=directions(n); a=np.full(n,1/np.sqrt(n),complex);b=np.zeros(n,complex);t=.7
 def step():return np.cos(t)*a-1j*np.sin(t)*(c*a+s*b),np.cos(t)*b-1j*np.sin(t)*(s*a-c*b)
 times=[]
 for _ in range(5):
  start=time.perf_counter();u,v=step();times.append(time.perf_counter()-start)
 dense_err=None
 if q<=8:
  M=np.zeros((d,d),complex);i=np.arange(n)*2;M[i,i]=np.cos(t)-1j*np.sin(t)*c;M[i+1,i+1]=np.cos(t)+1j*np.sin(t)*c;M[i,i+1]=M[i+1,i]=-1j*np.sin(t)*s
  x=np.column_stack([a,b]).ravel();dense_err=float(np.linalg.norm(M@x-np.column_stack([u,v]).ravel()))
 scale.append(dict(qubit_encoding=q,d=d,blocks=n,median_seconds=float(np.median(times)),norm_error=abs(np.vdot(u,u).real+np.vdot(v,v).real-1),dense_check=dense_err,dense_matrix_bytes=16*d*d,state_bytes=16*d,explicit_block_coeff_bytes=16*n))
write('scale.csv',scale)
# Original six-stage SORT, dynamic q jet from quantum F evolution. p is scalar label.
# Two scenarios: distinct labels and repeated groups (8). All exact except float keys.
sortrows=[];rng=np.random.default_rng(20261208)
for n in [128,1024,8192,32768]:
 c,s=directions(n)
 for case in ['distinct','ties8','all_equal']:
  # all_equal label, q still differs; no artificial claim of quantum stage necessity
  labels=np.arange(n) if case=='distinct' else np.arange(n)//8 if case=='ties8' else np.zeros(n,int)
  prev=None
  for t in [0.,.4,1.2]:
   q=1-2*s*s*np.sin(t)**2; q1=-2*s*s*np.sin(2*t); q2=-2*s*s*np.cos(2*t)
   # Bloch state from evolved |0>, quantized to original six-axis schema
   a=np.cos(t)-1j*c*np.sin(t); b=-1j*s*np.sin(t); r=np.stack([2*np.real(a.conj()*b),2*np.imag(a.conj()*b),q],1); states=np.argmax(r@np.array(BLOCH).T,axis=1)
   if prev is None:perm=rng.permutation(n)
   S=[Source((int(labels[j]),0,0),(float(q[j]),float(q1[j]),float(q2[j])),(int(j),0),int(states[j])) for j in perm]
   m=Model(S,0);start=time.perf_counter();o=m.sort();ts=time.perf_counter()-start
   e=Model(S,0);start=time.perf_counter();ref=e.eager();te=time.perf_counter()-start
   assert o==ref
   # cached comparator classical baseline using identical keys
   l=Model(S,0);start=time.perf_counter();ref2=l.lazy_comparator();tl=time.perf_counter()-start;assert o==ref2
   sortrows.append(dict(n=n,case=case,t=t,keys=sum(m.calls),eager_keys=sum(e.calls),cached_keys=sum(l.calls),stages=str(m.calls),onl_seconds=ts,eager_seconds=te,cached_seconds=tl,changed_positions=0 if prev is None else sum(x!=y for x,y in zip(prev,o)),match=True));prev=o
write('sort.csv',sortrows)
print('Pinf',pinf,'norm',max(r['norm_error'] for r in rows),'order',order[-3:]);print('scale',scale);print('sort largest', [r for r in sortrows if r['n']==32768]);print('sort total',sum(r['keys'] for r in sortrows),sum(r['eager_keys'] for r in sortrows),sum(r['cached_keys'] for r in sortrows))
