import numpy as np, pandas as pd, math, time, itertools, json
from pathlib import Path
D=Path(__file__).parent

def tail(order, v):
    w=np.array([abs(v.get(i,0))**2 for i in order],float)
    return np.r_[np.cumsum(w[::-1])[::-1],0.]
def order_ids(ids,v): return sorted(ids,key=lambda i:(-abs(v.get(i,0)),i))
def select(v,old,delta,w,mode):
    ids=set(v)|set(old); limit=delta**2
    if mode=='prefix':
        # Only nonzero coordinates matter for the tail; retained prefix includes zero entries.
        order=sorted(ids); ts=tail(order,v)
        j=int(np.flatnonzero(ts<=limit)[0]); m=0 if j==0 else order[j-1]+1
        return set(range(m))
    if mode=='magnitude':
        a=order_ids(ids,v); t=tail(a,v); j=int(np.flatnonzero(t<=limit)[0]); return set(a[:j])
    a=order_ids(old,v); b=order_ids(ids-old,v); ta,tb=tail(a,v),tail(b,v)
    best=None
    # scan old counts; minimal new count feasible, found via binary search on decreasing tail.
    for i in range(len(a)+1):
        rem=limit-ta[i]
        if rem<0: continue
        j=int(np.searchsorted(-tb,-rem,side='left'))
        if j>len(b): continue
        # safeguard near rounding boundary
        while j<len(b) and ta[i]+tb[j]>limit: j+=1
        if ta[i]+tb[j]>limit: continue
        key=(i+j+w*(len(a)-i+j), i+j, -i)
        if best is None or key<best[0]: best=(key,i,j)
    assert best is not None
    return set(a[:best[1]])|set(b[:best[2]])
