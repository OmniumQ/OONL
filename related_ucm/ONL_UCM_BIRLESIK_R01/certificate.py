"""Conservative finite-dimensional defect bound for piecewise-linear reconstruction.
No directed-rounding arithmetic; evaluated formula, not a machine-certified enclosure.
"""
from run import *
import pandas as pd

def bounds(S,R=2.):
 # q(x)=<x,Ax>/max(1,||x||²), ||A||<=1, global Lipschitz <=2.
 dp=(2*np.pi/T)*.1*np.sinh(.75)/2
 dmax=(2*np.pi/T)*(np.cosh(.75)-1)/2+.12
 h=S.ar*(dmax+1.2);lh=S.ar*2*(dp+.2+1.2*.65);ht=S.ar*7*1.2
 if S.af:
  A,Ac,As,B,C=[np.linalg.norm(v.toarray(),2) for v in S.f.ops]
  h+=S.af*(max(S.f.en)+1.2*A+Ac+As+B+C+dmax+.18)
  lh+=S.af*2*(.2*A+.65*(Ac+As+.18)+dp)
  ht+=S.af*(7*(Ac+As+.18)+S.om*(B+C))
 h+=.25+abs(S.g)*np.linalg.norm(E+globals()['R'],2);lh+=.5
 # graph D stacked, norm² <= 2 max degree; each edge D_e norm sqrt(2).
 deg=np.zeros(S.nodes)
 for u,v in S.edges:deg[u]+=1;deg[v]+=1
 d2=2*max(deg,default=0.)
 h+=S.k*(1+abs(S.g))*d2*(1+.5*R**2)
 lh+=S.k*(1+abs(S.g))*d2*R
 return h,lh,ht
rows=[]
for row in pd.read_csv(P/'results.csv').itertuples():
 S=System(row.p,row.K,row.k,row.g,row.holonomy,af=int(row.p>0));x=S.init(row.eps,extended=row.g!=0);ledger=np.load(P/f'SR_K{row.K}_p{row.p}_eps{row.eps}.npz')['ledger'];h=T/len(ledger);H,L,Mt=bounds(S);D=0.;J=0.
 for j,(b,a1,a2) in enumerate(ledger):
  z=b+a1+a2;assert max(norm(x),norm(z),norm(b))<2
  v=(z-x)/h;mid=(z+x)/2;res=norm(v-S.rhs((j+.5)*h,mid));D+=h*res+h*h/4*((H+2*L)*norm(v)+2*Mt);J+=norm(a1)+norm(a2);x=b
 bd=np.exp(L*T)*(D+J);assert row.fine_error<=bd+1e-9
 rows.append(dict(K=row.K,k=row.k,p=row.p,eps=row.eps,L_one_sided=L,H_bound=H,H_t_bound=Mt,defect_integral_upper=D,jump_sum=J,finite_bound=bd,measured_error=row.fine_error,passes_tolerance=int(bd<=.001)))
write('certificate.csv',rows);print(pd.DataFrame(rows).to_string(index=False))
