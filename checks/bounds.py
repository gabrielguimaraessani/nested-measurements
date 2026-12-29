"""Independent reconstruction of Appendix E inequalities. Total counts include the first measurement."""
from pathlib import Path
from fractions import Fraction as F
import csv,sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
root=Path(__file__).resolve().parent
T=2**50
Z=10**40

def up(x):return -((-x.numerator*Z)//x.denominator)
def down(x):return x.numerator*Z//x.denominator

def case(data):
    row,ev=data
    beta,g,L,J,e0,e1,e2,e3,e4,U,a,c=[F(row[k]) for k in 'beta gamma L J e0 e1 e2 e3 e4 U alpha c'.split()]
    k0=int(row['k0']);rank=int(row['kstar'])
    p=[x for x in ev[::-1] if x>0]+[0]*64
    q=[-x for x in ev if x<0]+[0]*64
    d=[min(p[i]+q[m-i] for i in range(m+1)) for m in range(rank-1)]
    assert d[-1]>0 and d==sorted(d,reverse=True)
    def widths(k):
        h=F(1,1<<k)
        B=abs(beta)+L*h*h
        s=2*B/g
        e=e0+h*(e1+h*(e2+h*h*e4))
        old=e+e3*h**3+J*h*s
        if s>=h or old>=B:return None
        new=e+U*h**3+J*h*s
        A=a*h
        t=2*((1+A)*B+U*h**3)/g
        if A<1 and t<h:
            rem=e+c*t*t+3*U*h*h*t+A*(U*h**3+A*B)
            tight=(1-A)*(h*h-t*t)/(2*T)
        else:
            rem=tight=F(0)
        return (h*h-s*s)/(2*T),h*h/(2*T),old,new,tight,rem
    def pair(k):
        a0,a1,old,new,tight,rem=cache[k]
        return max(0,down(a0*d[-1]-new),down(tight*d[-1]-rem))
    cache={i:widths(i) for i in range(k0,47)}
    best,kk=max((pair(i),-i) for i,b in cache.items() if b)
    assert best>0
    shifts=set(range(9))|{10,12,14}|{x-k0 for x in (21,22,25,28,31,38) if x>=k0}
    rows=[]
    for u in sorted(shifts):
        k=k0+u
        a0,a1,old,new,tight,rem=cache[k]
        oldL=[max(0,down(a0*x-old)) for x in d]+[0]
        oldU=[up(a1*x+old) for x in d]+[0]
        low=[max(best if k<=-kk else 0,down(a0*x-new),down(tight*x-rem)) for x in d]+[0]
        high=[up(a1*x+new) for x in d]+[0]
        assert all(0<=l<=h for l,h in zip(low,high))
        def bracket(f,L,H):
            first=next(i+1 for i,v in enumerate(L) if v*f<=H[0])
            last=next(i+1 for i,v in enumerate(H) if v*f<=L[0])
            return first,last
        for f in (2,4,10,20,100,1000,10000):
            left,right=bracket(f,oldL,oldU)
            lb,ub=bracket(f,low,high)
            assert left<=lb<=ub<=right<=rank
            rows.append([row['model'],row['den'],row['image'],rank,k0,u,k,f,left,right,lb,ub,
                         low[0],high[0],low[lb-2] if lb>1 else 0,high[ub-1],low[-2],high[-2]])
    return rows
def run(p):
    with open(p/'constants.csv') as src,np.load(root/'candidates.npz') as Z:
        jobs=[(r,list(map(int,Z['_'.join(r[s] for s in ('model','den','image'))][-64:-1]))) for r in csv.DictReader(src)]
    with open(p/'thresholds.csv','w') as out,ProcessPoolExecutor(3) as pool:
        w=csv.writer(out,lineterminator='\n')
        w.writerow('model den image rank k0 shift k factor old_min old_max new_min new_max lo1 hi1 before after last_lo last_hi'.split())
        count=0
        for rows in pool.map(case,jobs):
            w.writerows(rows);count+=len(rows)
        assert len(jobs)==478 and count==55951
        print('Thresholds recomputed',count)
if __name__=='__main__':
    assert __debug__
    run(Path(sys.argv[1]) if sys.argv[1:] else root.parent/'results')
