"""Synthesize the full and reduced real pencils over Q."""
from algebra95 import *
from fractions import Fraction as Rat
from collections import defaultdict
from exact import save,read
from itertools import combinations_with_replacement
ij=list(combinations_with_replacement(range(4),2))
coords=[f'{t}{i}{j}' for t in 'XZ' for i,j in ij]+['eta','xi']
targets=[(s,0) for s in coords[:20]]+[('eta',1),('eta',2),('xi',0)]
def kernels(F):
    # The unscaled pencil is conjugated by diag(sqrt(2) I16, I4)
    # and multiplied by 4. Off-diagonal entries are twice Re/Im F'.
    L=defaultdict(dict)
    for i in range(20):
        for j in range(i,20):
            if i//4==j//4:
                b=i//4;t='X' if b<4 else 'Z'
                L[t+str(i%4)+str(j%4)][i,j]=P(8 if b<4 else 4)
    for a,r in enumerate(F):
        for h,v in enumerate(realify(r)):
            for k,m in enumerate([eta,xi]):
                t=P()
                for key,x in v.items():
                    if key[3+k]:
                        need(key[3+k]==1 and sum(key[3:])==1 and key[2]==0)
                        t[key[:3]+blank[3:]]=x
                for i,j,x in [(4*h,17+a,t),(4*h+1+a,16,-t)]:
                    if x:L[coords[k+20]][i,j]=x
    return L
def harmonics():
    return [P(2),w+star(w),I*(star(w)-w),w*w+star(w*w),I*(star(w*w)-w*w)]
def pencil(L):
    out=defaultdict(dict);fs=harmonics()
    for coord,B in L.items():
        for (i,j),v in B.items():
            for a,x in enumerate(fs):
                for b,y in enumerate(fs):
                    if i==j and b<a:continue
                    value=fourier(x*y*v)
                    for k,row in value.items():
                        need(not any(k))
                        for t,z0 in row.items():
                            need(0<=t<15)
                            out[coord,t][5*i+a,5*j+b]=z0
    return out
def push(space):
    need(len(space)==8)
    mat=[[0]*36 for _ in range(100)]
    for i in range(4):
        for j,r in enumerate(space):
            for h,x in enumerate(r):mat[20*(h//5)+5*i+h%5][8*i+j]=x
        mat[5*(16+i)][32+i]=1
    need(rank([dict(enumerate(v)) for v in tr(mat)])==36)
    return mat
def compress(A,M):
    R=defaultdict(int)
    for (i,j),x in A.items():
        for u,v in ([(i,j)] if i==j else [(i,j),(j,i)]):
            for a,y in enumerate(M[u]):
                if y:
                    for b,z0 in enumerate(M[v]):
                        if z0 and a<=b:R[a,b]+=x*y*z0
    return {k:x for k,x in R.items() if x}
def write(name,size,keys,matrices):
    need(len(keys)==len(set(keys)) and set(matrices)<=set(keys))
    rows=[matrices.get(k,{}) for k in keys]
    payload=dict(size=size,keys=keys,upper=[[[i,j,x] for (i,j),x in sorted(r.items())] for r in rows])
    save(HERE/(name+'.json'),payload)
    print(name,'coordinates',len(rows),'auxiliaries',len(rows)-23,'nonzero matrices',sum(map(bool,rows)),'rank',rank(rows),'terms',sum(map(len,rows)))
def build():
    C,F=prove()
    space=discover(C)
    R=push(space)
    save(HERE/'projection.json',R)
    H=pencil(kernels(F))
    K={k:compress(v,R) for k,v in H.items()}
    K={k:v for k,v in K.items() if v}
    full=targets+[(s,k) for s in coords for k in range(15) if (s,k) not in targets]
    small=[k for k in full if k in K]
    need(small[:23]==targets)
    write('original',100,full,H)
    write('reduced',36,small,K)
if __name__=='__main__':build()
