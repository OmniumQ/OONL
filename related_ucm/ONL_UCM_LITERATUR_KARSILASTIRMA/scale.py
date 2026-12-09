"""Same product-source energy test as archived tt_tools.py, with dense comparison."""
import sys,time,csv,math
from pathlib import Path
import numpy as np
P=Path(__file__).parent;sys.path.insert(0,str(P/'source'));import tt_tools as tt
z=np.array([1,2j,3],complex)/np.sqrt(14);phase=np.exp(-1j*.317*np.arange(1,4));z=z*phase
mu=float(np.sum(abs(z)**2*np.arange(1,4)));var=float(np.sum(abs(z)**2*(np.arange(1,4)-mu)**2));rows=[]
for p in (4,8,12,16,20,40,100):
 a=[z.reshape(1,3,1).copy() for _ in range(p)];truth=math.sqrt(p*var+(p*mu)**2);times=[]
 for _ in range(5):
  t=time.perf_counter();norm=tt.nt(a);energy=tt.nt(tt.energy(a));times.append(time.perf_counter()-t)
 assert abs(energy-truth)<1e-9 and abs(norm-1)<1e-12
 row=dict(degree=p,dense_dimension=str(3**p),tt_state_coefficients=tt.storage({p:a}),tt_energy_coefficients=tt.storage({p:tt.energy(a)}),tt_energy_error=abs(energy-truth),tt_seconds=float(np.median(times)),dense_seconds='',dense_energy_error='',dense_tt_difference='')
 if p<=12:
  times=[]
  for _ in range(5):
   t=time.perf_counter();v=np.ones(1,complex);en=np.zeros(1)
   for _ in range(p):v=np.kron(v,z);en=(en[:,None]+np.arange(1,4)).ravel()
   val=float(np.linalg.norm(en*v));times.append(time.perf_counter()-t)
  row.update(dense_seconds=float(np.median(times)),dense_energy_error=abs(val-truth),dense_tt_difference=abs(val-energy))
 rows.append(row);print(row)
with (P/'scale.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
