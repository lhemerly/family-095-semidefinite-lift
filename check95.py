"""Independent interpolation and exact replay of the two published pencil files."""
from pathlib import Path
import sys,itertools
root=Path(__file__).resolve().parent
from exact import equal,need,read
from exact import rank
from exact import tr,mm,eye
from collections import Counter,defaultdict
entries=list(itertools.combinations_with_replacement(range(4),2))
coords=[t+str(i)+str(j) for t in 'XZ' for i,j in entries]+['eta','xi']
target=[(s,0) for s in coords[:20]]+[('eta',1),('eta',2),('xi',0)]
def unpack(doc,n):
    need(doc['size']==n and len(doc['keys'])==len(doc['upper'])==(330 if n==100 else 47))
    keys=list(map(tuple,doc['keys']))
    need(keys[:23]==target and len(set(keys))==len(keys))
    out={}
    for (s,k),upper in zip(keys,doc['upper']):
        need(s in coords and type(k)==int and 0<=k<15)
        r={}
        for i,j,v in upper:
            need(all(type(x)==int for x in (i,j,v)) and 0<=i<=j<n and (i,j) not in r and v)
            r[i,j]=v
        out[s,k]=r
    return out
def harmonics(t):
    # Evaluate b^m cos(m theta), b^m sin(m theta) recursively.
    b=1+t*t;c=1-t*t;s=2*t
    r=[1];x,y=1,0
    for _ in range(7):
        x,y=c*x-s*y,s*x+c*y;r.extend([x,y])
    return b,r
def check_at(A,t):
    b,f=harmonics(t)
    c,s,u,v=f[1:5]
    # The unscaled realification of sqrt(2) F, cleared by b^3.
    H=[[-c*b*b,s*b*b,-c*b*b,-s*b*b],
       [s*u,-s*v,s*u,s*v],[c*u,-c*v,-c*u,-c*v]]
    K=[[0]*4,[0,b**3,0,b**3],[b**3,0,b**3,0]]
    for j,coord in enumerate(coords):
        left=Counter()
        for k in range(15):
            m=f[k]*b**(7-(k+1)//2)
            for ij,x in A[coord,k].items():left[ij]+=x*m
        L={}
        if j<20:
            i,h=entries[j%10]
            for offset in ([0,4,8,12] if j<10 else [16]):
                L[offset+i,offset+h]=b**3*(8 if j<10 else 4)
        else:
            for i,r in enumerate(H if j==20 else K):
                for h,x in enumerate(r):
                    L[4*h,17+i]=4*x
                    L[4*h+1+i,16]=-4*x
        q=[2*b*b,2*c*b,2*s*b,2*u,2*v]
        right={(5*i+h,5*l+k):x*y*z for (i,l),x in L.items() if x
               for h,y in enumerate(q) for k,z in enumerate(q) if y*z and (i<l or h<=k)}
        need({ij:v for ij,v in left.items() if v}==right,'angular interpolation failure')
def generators():
    # Basis of (a+b exp(-2i theta), c+d exp(2i theta)) in each of 4 positions.
    for i in range(4):
        for j,sgn in [(0,-1),(2,1)]:
            x=20*j+5*i;y=x+20
            yield {x:1};yield {y:1}
            yield {x+3:1,y+4:sgn};yield {x+4:-sgn,y+3:1}
        yield {80+5*i:1}
def project(A,B,R):
    need(len(R)==100 and all(len(r)==36 and all(type(x)==int for x in r) for r in R))
    columns=[dict(enumerate(v)) for v in tr(R)]
    need(rank(columns)==rank(columns+list(generators()))==36,'wrong test space')
    # Compare each entire matrix as an ordered bilinear form using v30.
    unit=[1]+[0]*35
    for k,old in A.items():
        goal={(i,j,0):v for (i,j),v in B.get(k,{}).items()}
        goal.update({(j,i,0):x for (i,j,_),x in list(goal.items())})
        def terms():
            for (i,j),x in old.items():
                z=[x]+unit[1:]
                yield R[i],R[j],z
                if i!=j:yield R[j],R[i],z
        if old or goal:equal(36,goal,terms(),1)
    need(rank(B.values())==47 and rank(A.values())==204)
def phi():
    # B(r)^T W B(r) summed on an arbitrary symmetric Gram matrix.
    basis=[]
    for i in range(3):
        a=[[0]*4 for _ in range(4)]
        a[0][1+i]=1;a[1+i][0]=-1;basis.append(a)
    for i,j in entries:
        W=[[0]*4 for _ in range(4)];W[i][j]=W[j][i]=1
        for k,l in itertools.combinations_with_replacement(range(3),2):
            G=[[0]*3 for _ in range(3)];G[k][l]=G[l][k]=1
            D=[[0]*4 for _ in range(4)]
            for x,y in {(k,l),(l,k)}:
                V=mm(tr(basis[x]),mm(W,basis[y]))
                D=[[u+v for u,v in zip(a,b)] for a,b in zip(D,V)]
            need(D[0][0]==sum(G[x][y]*W[x+1][y+1] for x in range(3) for y in range(3)))
            for x in range(3):
                need(D[x+1][0]==D[0][x+1]==-sum(G[x][t]*W[0][t+1] for t in range(3)))
                need(D[x+1][1:]==[W[0][0]*z for z in G[x]])
if __name__=='__main__':
    A=unpack(read(root/'original.json'),100);B=unpack(read(root/'reduced.json'),36)
    R=read(root/'projection.json')
    phi()
    for t in range(-7,8):check_at(A,t)
    print('PASS 60 Phi basis pairs and 15 exact interpolation nodes on 22 coordinates')
    project(A,B,R)
    print('PASS 330 projected coefficient matrices, rank 36 test space, 47 independent coefficients')
    def corrupt_check(fn,*args):
        try:fn(*args)
        except ValueError:return
        raise RuntimeError('mutation accepted')
    D={k:r.copy() for k,r in B.items()};D['X00',0][0,0]=D['X00',0].get((0,0),0)+1
    corrupt_check(project,A,D,R)
    D={k:r.copy() for k,r in A.items()};D['X00',0][0,0]+=1
    corrupt_check(check_at,D,0)
    corrupt_check(project,A,B,[[0]*36 for _ in R])
    print('PASS rejected altered original, altered compression and zero projection')
