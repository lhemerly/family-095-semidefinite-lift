"""Exact Laurent-polynomial calculation for Family 095."""
from pathlib import Path
import sys,hashlib,json
HERE=Path(__file__).resolve().parent
from exact import mm,tr,eye
from exact import basis
from exact import rank
from exact import need
# s = i^s, canonical exponents of i are 0 or 1.
names='i w z eta xi tau rho S00 S01 S02 S11 S12 S22'.split()
blank=(0,)*len(names)
class P(dict):
    def __init__(self,v=0):
        super().__init__(({blank:v} if v else {}) if type(v)==int else v)
    def __neg__(self):return P({k:-x for k,x in self.items()})
    def __add__(self,v):
        d=P(self)
        for k,x in P(v).items():
            d[k]=d.get(k,0)+x
            if d[k]==0:del d[k]
        return d
    __radd__=__add__
    def __sub__(self,v):return self+-P(v)
    def __rsub__(self,v):return P(v)+(-self)
    def __mul__(self,v):
        d=P()
        for a,x in self.items():
            for b,y in P(v).items():
                k=tuple(i+j for i,j in zip(a,b))
                if k[0]==2:k=(0,)+k[1:];q=-x*y
                else:q=x*y
                d[k]=d.get(k,0)+q
                if not d[k]:del d[k]
        return d
    __rmul__=__mul__
    def star(self):
        return P({(i,-w,-z,*r):(-x if i else x) for (i,w,z,*r),x in self.items()})
def star(a):return P(a).star()
def twice(a):return P(a)+star(a)
def var(k):return P({tuple(int(i==k) for i in range(len(names))):1})
I,w,z,eta,xi,tau,rho,a,b,c,d,e,f=map(var,range(len(names)))
S=[[a,b,c],[b,d,e],[c,e,f]]
def adj(A):return [[star(x) for x in r] for r in tr(A)]
def Q(y):
    a,b,c=y
    return [[a*a+b*b,-a*b,-a*c],[-a*b,b*b+c*c,-b*c],[-a*c,-b*c,c*c+a*a]]
def angular(w,t,r):
    u=star(w);c=w+u;s=I*(u-w)
    return [t*c,t*s,2*r],[[-2*t*u,-2*t*w],[t*s*u*u+2*I*r,t*s*w*w+2*I*r],[t*c*u*u+2*r,-t*c*w*w+2*r]]
def check(A,B,tag):
    need(len(A)==len(B) and all(len(x)==len(y) for x,y in zip(A,B)))
    for i,row in enumerate(A):
        for j,x in enumerate(row):
            q=P(x)-B[i][j]
            need(not q,(tag,i,j,len(q)))
    print(tag,'OK',sum(len(P(v)) for r in A for v in r),'terms',flush=True)
def prove():
    y,F=angular(w,eta,xi);v,R=angular(z,tau,rho)
    check([[twice(x) for x in r] for r in mm(F,adj(F))],[[4*x for x in r] for r in Q(y)],'angular Gram')
    N=mm(S,R);p,q=[x-I*y for x,y in zip(N[2],N[1])]
    g=p+star(q);h=p-star(q)
    k=z*z*star(w)*star(w);G=g*star(g);H=h*star(h);D=G+H
    A=G+H*k;B=g*h*(1-k)
    M=[[A,star(B)],[-B,star(A)]]
    need(D and star(D)==D and all(j[1]==0 for j in D))
    check(mm(M,adj(M)),[[D*D,0],[0,D*D]],'scaled unitary')
    C=mm(R,M)
    for r in C:
        for h,u in enumerate(r):need({j[1] for j in u}<={0,4*h-2})
    check([[twice(x) for x in row] for row in mm(C,adj(C))],[[4*D*D*x for x in row] for row in Q(v)],'constant Gram')
    left=twice(sum(mm(adj(F),mm(S,C))[i][i] for i in range(2)))
    Y=Q(y);V=Q(v);T=Q([r+s for r,s in zip(y,v)])
    right=2*D*sum(S[i][j]*(T[i][j]-Y[i][j]-V[i][j]) for i in range(3) for j in range(3))
    check([[left]],[[right]],'matching')
    return C,F
def realify(r):
    return [v for x in r for v in (twice(x),I*(star(x)-x))]
def fourier(x):
    # map each nonangular monomial to [1,cos,sin,cos2,sin2,...]
    need(star(x)==x)
    out={}
    for (i,t,*r),c in x.items():
        key=(i,*r);d=out.setdefault(key,{})
        j=2*abs(t)-1 if t else 0
        d[j]=d.get(j,0)+c
        if t:
            f=out.setdefault((1-i,*r),{})
            f[j+1]=f.get(j+1,0)+c*(1 if t>0 else -1)*(1-2*i)
    return {k:{j:x for j,x in d.items() if x} for k,d in out.items() if any(d.values())}
def discover(C):
    rows=[]
    for r in C:
        coeff={}
        for j,x in enumerate(realify(r)):
            for k,d in fourier(x).items():
                v=coeff.setdefault(k,[0]*20)
                for t,a in d.items():v[5*j+t]=a
        rows.extend(coeff.values())
    raw=[list(v) for _,v in basis(rows)]
    # Reduce to a sparse basis by a second reverse sweep.
    rev=basis([v[::-1] for v in sorted(raw,key=lambda v:next(i for i,x in enumerate(v) if x),reverse=True)])
    space=[list(v[::-1]) for _,v in rev]
    need(rank([{i:x for i,x in enumerate(r) if x} for r in space+rows])==len(space))
    print('column space',len(rows),'coefficient vectors, rank',len(space),flush=True)
    return space
if __name__=='__main__':
    C,F=prove();print(discover(C))
