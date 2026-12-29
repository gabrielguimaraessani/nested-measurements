"""Certify equality of the eigenvector and unrestricted flag optima for exact crossings.
Spectral perturbations, dynamic programming and arc elimination use rational arithmetic.
"""
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from collections import defaultdict,Counter
from math import isqrt
import csv,sys
import numpy as np
root=Path(__file__).resolve().parent
T=1<<50
def up(x):return -((-x.numerator)//x.denominator)
def inputs(path):
    with (path/'constants.csv').open() as f,np.load(root/'candidates.npz') as data:
        for row in csv.DictReader(f):
            key=[row[k] for k in ['model','den','image']]
            beta,gamma,L,J,e0,e1,e2,e3,e4=[F(row[k]) for k in 'beta gamma L J e0 e1 e2 U e4'.split()]
            h=F(1,1<<80)
            assert int(row['k0'])<80 and F(row['gap'])>0
            assert abs(beta)+e0+h*(e1+h*(J+L+e2+h*(e3+h*e4)))<h*gamma
            variation=e1+2*(L+J+e2)*h+3*e3*h*h+4*e4*h**3
            assert variation<gamma
            delta=2*variation/gamma
            error=e2+3*e3*h+6*e4*h*h+2*(L+J)*delta
            E=[int(v) for v in data['_'.join(key)][-64:-1]]
            assert E==sorted(E)
            yield key,E,up(T*error)
def solve(job):
    key,E,eps=job
    E=[x for x in E if abs(x)>eps]
    n=len(E)
    assert n==min(int(key[0].split('_')[-1]),64)-1
    gap=min(y-x for x,y in zip(E,E[1:]))
    assert gap>2*eps
    M=n-1
    a=[x for x in E[::-1] if x>0]+[0]
    b=[-x for x in E if x<0]+[0]
    costs=[{p:a[p]+b[m-p] for p in range(max(0,m+1-len(b)),min(m+1,len(a)))} for m in range(n)]
    d=[min(x.values()) for x in costs]
    assert d[-1]>2*eps
    def dp(delta):
        prev={0:(F(1),'')}
        for m in range(1,n):
            curr={}
            for p,x in costs[m].items():
                ratio=max(1,F(x+delta,d[m]-delta))
                curr[p]=min((max(a,ratio),s+c) for j,c in [(p,'N'),(p-1,'P')]
                            if j in prev for a,s in [prev[j]])
            prev=curr
        return min(prev.values())
    L0,_=dp(-2*eps);val,path=dp(0);U0,_=dp(2*eps)
    assert 1<L0<=val<=U0
    pivots=[]; S=[]
    for m,z in enumerate(costs):
        win=[]
        for p,x in z.items():
            if F(x-2*eps,d[m]+2*eps)<=U0:
                if F(x+2*eps,d[m]-2*eps)>=L0:pivots.append((m,p))
                else:win.append(p)
        S.append(win)
    assert len(pivots)==1
    m0,p0=pivots[0]
    assert path[:m0].count('P')==p0
    rest=max(F(costs[m][path[:m].count('P')]+2*eps,d[m]-2*eps) for m in range(n) if m!=m0)
    assert rest<L0
    path+=('P' if path.count('P')<len(a)-1 else 'N')
    assert path.count('P')==len(a)-1
    def output(tag,depth):
        return key+[n,eps,gap,min(map(abs,E)),m0,p0,path,L0,U0,rest,tag,depth]
    den=U0.denominator
    @lru_cache(None)
    def lows(m,p,level=0,part=0):
        T0=(d[m]+2*eps)*U0.numerator
        cl=2*den*max(0,a[p]-eps)-T0
        cr=T0-2*den*max(0,b[m-p]-eps)
        assert cl<cr
        f=1<<level
        cl,cr=f*cl+(cr-cl)*part,f*cl+(cr-cl)*(part+1)
        return [max(cl-f*2*den*(x+eps),f*2*den*(x-eps)-cr,0)**2-(f*T0)**2 for x in E]
    @lru_cache(None)
    def compatible(i,p,j,q):
        # If one can simply extend the deletion schedule, this pair is compatible.
        if 0<=q-p<=j-i:return True
        def explore(level,s,t):
            if not possible(lows(i,p,level,s),lows(j,q,level,t),j):return False
            if level>=depth:return True
            return any(explore(level+1,2*s+r,2*t+w) for r in (0,1) for w in (0,1))
        return explore(0,0,0)
    def possible(u,v,j):
        if sum(x>=0 or y>=0 for x,y in zip(u,v))<=j:return True
        # Count nonnegative diagonal entries of (1-t)u+t v.
        count=sum(x>=0 for x in u)
        enter=defaultdict(int);leave=defaultdict(int)
        for x,y in zip(u,v):
            if x<0<=y:enter[F(-x,y-x)]+=1
            elif y<0<=x:leave[F(x,x-y)]+=1
        for t in sorted(set(enter)|set(leave)):
            count+=enter[t]
            if count>j:return False
            count-=leave[t]
        return True
    # Forward reachability across adjacent budgets before general pruning.
    for depth in (0,2,4,6):
        compatible.cache_clear()
        prev=S[0]
        for j in range(1,n):
            prev=[q for q in S[j] if any(compatible(j-1,p,j,q) for p in prev)]
            if not prev:return output('adjacent',depth)
    changed=True
    while changed:
        changed=False
        for i,j in combinations(range(M+1),2):
            if 0<=min(S[j])-max(S[i]) and max(S[j])-min(S[i])<=j-i:continue
            I=[p for p in S[i] if any(compatible(i,p,j,q) for q in S[j])]
            J=[q for q in S[j] if any(compatible(i,p,j,q) for p in I)]
            if not I or not J:return output('general',depth)
            if len(I)<len(S[i]) or len(J)<len(S[j]):changed=True
            S[i]=I;S[j]=J
    return output('open',depth) 

def run(path):
    from concurrent.futures import ProcessPoolExecutor
    with open(path/'paths.csv','w') as out,ProcessPoolExecutor(3) as pool:
        w=csv.writer(out,lineterminator='\n')
        w.writerow('model den image rank epsilon_e50 gap_e50 last_e50 pivot_m pivot_p order lower upper rest witness depth'.split())
        hist=Counter()
        for index,a in enumerate(pool.map(solve,inputs(path)),1):
            w.writerow(a);hist[a[-2],a[-1]]+=1
            if index%100==0:print(index,hist,flush=True)
        print(index,hist)
        assert index==478 and not any(k[0]=='open' for k in hist)
if __name__=='__main__':
    assert __debug__
    run(Path(sys.argv[1]) if sys.argv[1:] else root.parent/'results')
