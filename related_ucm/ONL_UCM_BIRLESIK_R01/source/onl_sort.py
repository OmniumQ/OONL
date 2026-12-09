from dataclasses import dataclass
from collections import defaultdict
from functools import cmp_to_key
OMEGA0='Omega0'
@dataclass(frozen=True)
class Source:
    p: tuple
    q: tuple
    v: tuple
    state: int
    source: str=OMEGA0

def jet(p,t):
    a,b,c=p;return a+b*t+c*t*t,b+2*c*t,c

def mul(x,y):
    return tuple(sum(x[i]*y[k-i] for i in range(k+1)) for k in range(3))
BLOCH=((0,0,1),(0,0,-1),(1,0,0),(-1,0,0),(0,1,0),(0,-1,0))

def components(rows):
    unseen={r.v for r in rows}; labels={}
    while unseen:
        root=unseen.pop();stack=[root];group=[root]
        while stack:
            u=stack.pop()
            for k in range(len(u)):
                for s in (-1,1):
                    v=u[:k]+(u[k]+s,)+u[k+1:]
                    if v in unseen:unseen.remove(v);stack.append(v);group.append(v)
        label=min(group);labels.update((u,label) for u in group)
    return labels

class Model:
    def __init__(self,rows,t):
        self.rows=rows;self.t=t;self.calls=[0]*6;self.labels=None;self.topology_builds=0
        if any(r.source!=OMEGA0 or len(r.p)!=3 or len(r.q)!=3 or len(r.v)<2 or not 0<=r.state<6 for r in rows):raise ValueError('invalid source')
        if len({len(r.v) for r in rows})>1:raise ValueError('common dimension required')
    def key(self,i,k):
        self.calls[k]+=1;r=self.rows[i];t=self.t
        if k==0:return r.p[0]+t*(r.p[1]+t*r.p[2])
        if k==1:return r.p[1]+2*t*r.p[2],r.p[2]
        if k==2:
            p,q=jet(r.p,t),jet(r.q,t);return tuple(x+y for x,y in zip(mul(p,q),mul(q,q)))
        if k==3:
            e=sum(x*x for x in r.v);return e,e-2*r.v[0]**2
        if k==4:
            if self.labels is None:self.labels=components(self.rows);self.topology_builds+=1
            return self.labels[r.v],r.v
        if k==5:return BLOCH[r.state]
        raise ValueError(k)
    def eager(self):return sorted(range(len(self.rows)),key=lambda i:tuple(self.key(i,k) for k in range(6)))
    def lazy_comparator(self):
        cache=[{} for _ in self.rows]
        def get(i,k):
            c=cache[i]
            if k not in c:c[k]=self.key(i,k)
            return c[k]
        def cmp(i,j):
            for k in range(6):
                a,b=get(i,k),get(j,k)
                if a!=b:return (a>b)-(a<b)
            return (i>j)-(i<j)
        return sorted(range(len(self.rows)),key=cmp_to_key(cmp))
    def sort(self):
        groups=[list(range(len(self.rows)))]
        for k in range(6):
            next_groups=[]
            for g in groups:
                if len(g)<2:next_groups.append(g);continue
                buckets=defaultdict(list)
                for i in g:buckets[self.key(i,k)].append(i)
                next_groups.extend(buckets[x] for x in sorted(buckets))
            groups=next_groups
            if all(len(g)<2 for g in groups):break
        return [i for g in groups for i in g]

def onl_sort(rows,condition=0):return Model(rows,condition).sort()
