"""Exact boundary controls, supplemental to the proof of the universal quantifiers."""
from check95 import *
from fractions import Fraction as Q
def psd(M):
    m=[[Q(x) for x in r] for r in M]
    while m:
        row=m.pop();d=row.pop()
        for r in m:r.pop()
        if d<0 or (not d and any(row)):return False
        if d:m=[[x-y*z/d for x,y in zip(r,row)] for r,z in zip(m,row)]
    return True
def test(n,A,x,z):
    M=[[0]*n for _ in range(n)]
    for (s,k),matrix in A.items():
        if k and not k%2:continue
        if s=='eta':a=0
        elif s=='xi':a=1
        else:a=(x if s[0]=='X' else z)[int(s[1])] if s[1]==s[2] else 0
        for (i,j),v in matrix.items():
            M[i][j]+=a*v
            if i!=j:M[j][i]+=a*v
    return psd(M)
if __name__=='__main__':
    for name,n in [('original',100),('reduced',36)]:
        A=unpack(read(root/(name+'.json')),n)
        for x,z,result in [([1,0,1,1],[2,0,1,1],True),([1,0,1,1],[1,0,1,1],False),
                           ([0,0,1,1],[2,0,1,1],False)]:
            need(test(n,A,x,z)==result)
        print('PASS',name,'singular feasible, failed Schur bound, failed range')
