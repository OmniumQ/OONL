"""R6: finite weighted automata for ONL word series. No SAT experiment.
Run OPENBLAS_NUM_THREADS=1 python run.py. Exact rational tests separate from complex numerical tests.
"""
from pathlib import Path
import csv, json, math, itertools, time
from fractions import Fraction as F
import numpy as np
from scipy.linalg import block_diag, solve_discrete_lyapunov, expm
from scipy.integrate import solve_ivp
import r2_model as r2
D=Path(__file__).parent; rng=np.random.default_rng(20261206)
N=3

def save(name,rows):
    with (D/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

class WA:
    def __init__(self,a,M,b):
        self.a=np.asarray(a,complex).reshape(-1);self.M=np.asarray(M,complex);self.b=np.asarray(b,complex).reshape(-1);self.d=len(self.a)
    def val(self,w):
        v=self.a
        for j in w:v=v@self.M[j]
        return v@self.b
    def scale(self,c):return WA(c*self.a,self.M,self.b)
    def add(self,other):return WA(np.r_[self.a,other.a],[block_diag(a,b) for a,b in zip(self.M,other.M)],np.r_[self.b,other.b])
    def deriv(self,w):
        a=self.a
        for j in w:a=a@self.M[j]
        return WA(a,self.M,self.b)
    def prefix(self,w):
        m=len(w)
        if not m:return self
        M=np.zeros((N,m+self.d,m+self.d),complex);M[:,m:,m:]=self.M
        for i,j in enumerate(w):
            if i+1<m:M[j,i,i+1]=1
            else:M[j,i,m:]=self.a
        return WA(np.r_[1,np.zeros(m+self.d-1)],M,np.r_[np.zeros(m),self.b])
    def T(self,u,v):return self.deriv(v).prefix(u)
    def energy(self):
        M=np.array([np.block([[A,(j+1)*A],[np.zeros_like(A),A]]) for j,A in enumerate(self.M)])
        return WA(np.r_[self.a,np.zeros(self.d)],M,np.r_[np.zeros(self.d),self.b])
    def had(self,other):return WA(np.kron(self.a,other.a),[np.kron(a,b) for a,b in zip(self.M,other.M)],np.kron(self.b,other.b))
    def conj(self):return WA(self.a.conj(),self.M.conj(),self.b.conj())
    def vector(self,words):return np.array([self.val(w) for w in words])
    def phase(self,t):return WA(self.a,[np.exp(-1j*(j+1)*t)*a for j,a in enumerate(self.M)],self.b)
    def first(self,U,t):
        # U is actual first-letter propagator; suffix evolves under h
        M=np.zeros((N,self.d+1,self.d+1),complex);M[:,1:,1:]=self.phase(t).M
        for i in range(N):M[i,0,1:]=self.a@sum(U[i,j]*self.M[j] for j in range(N))
        return WA(np.r_[1,np.zeros(self.d)],M,np.r_[self.val(()),self.b])

def inner_degree(f,g,k):
    # sum conj(f(w))*g(w), exactly length k, via rectangular environment
    X=np.outer(f.b.conj(),g.b)
    for _ in range(k):X=sum(A.conj()@X@B.T for A,B in zip(f.M,g.M))
    return f.a.conj()@X@g.a

def inner_sum(f,g,k):
    X=np.outer(f.b.conj(),g.b);s=X.copy()
    for _ in range(k):X=sum(A.conj()@X@B.T for A,B in zip(f.M,g.M));s+=X
    return f.a.conj()@s@g.a

def qbound(f):return sum(np.linalg.norm(A,2)**2 for A in f.M)
def norm_infty(f):
    # X = b b† + sum A X A†. Use dense transfer for small d, not for direct sums.
    d=f.d;K=sum(np.kron(A.conj(),A) for A in f.M); rhs=np.outer(f.b,f.b.conj()).reshape(-1,order='F')
    X=np.linalg.solve(np.eye(d*d)-K,rhs).reshape((d,d),order='F')
    return float((f.a@X@f.a.conj()).real),float(np.linalg.norm(X-np.outer(f.b,f.b.conj())-sum(A@X@A.conj().T for A in f.M)))

def stable(d):
    M=rng.normal(size=(N,d,d))+1j*rng.normal(size=(N,d,d));M*=math.sqrt(.42/sum(np.linalg.norm(A,2)**2 for A in M))
    a=rng.normal(size=d)+1j*rng.normal(size=d);b=rng.normal(size=d)+1j*rng.normal(size=d)
    f=WA(a,M,b);v,_=norm_infty(f);return f.scale(1/math.sqrt(v))

