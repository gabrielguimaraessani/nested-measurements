"""Independent finite checks of the ordering and the pair test of Appendix C."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement as CWR,product
from functools import cache
@cache
def upper(n):
    if n<=1:return Q(1)
    a=1<<42;b=2*a
    def sign(k):
        return k**n-sum(k**j*(1<<42)**(n-j) for j in range(n))
    while b-a>1:
        q=(a+b)//2
        if sign(q)<0:a=q
        else:b=q
    assert sign(a)<0<=sign(b)
    return Q(b,1<<42)
@cache
def priority(x,n):
    if not x:return 0
    c=upper(n)
    best=x[0]/c
    den=0;term=1
    for tail in x[1:]+(0,):
        den+=term;term/=c
        best=max(best,(x[0]-term*tail)/den)
    return best
def test_order(E):
    n=(len(E)+1)//2;c=upper(n)
    P=tuple(x for x in E[::-1] if x>0)
    N=tuple(-x for x in E if x<0)
    # Independent optimum by direct enumeration of all interval endpoints.
    best=[10**9]*(len(E)+1)
    for a in set(P+(0,)):
        for b in set(N+(0,)):
            m=sum(not -b<=x<=a for x in E)
            best[m]=min(best[m],a+b)
    for k in range(1,len(best)):best[k]=min(best[k-1],best[k])
    for pref in (True,False):
        p=P;q=N
        for m,d in enumerate(best):
            actual=(p[0] if p else 0)+(q[0] if q else 0)
            assert actual*c.denominator<=c.numerator*d,(E,m,p,q,actual,d,c)
            a=priority(p,n);b=priority(q,n)
            if a>b or (a==b and pref):p=p[1:]
            else:q=q[1:]
def match(left,right):
    if not left or not right:return 0
    return max([match(left[1:],right)]+[1+match(left[1:],right[:j]+right[j+1:]) for j,t in enumerate(right) if left[0]<=t])
@cache
def crossing(x,y):
    return Q(x,x-y)
def test_pair(L):
    common=sum(x<=0 and y<=0 for x,y in L)
    left=[crossing(x,y) for x,y in L if x>0>=y]
    right=[crossing(x,y) for x,y in L if y>0>=x]
    true=common+match(left,right)
    cuts=sorted(set([Q(0),Q(1)]+left+right))
    # Endpoints and one interior sample per open cell resolve the whole pencil.
    tests=cuts+[(x+y)/2 for x,y in zip(cuts,cuts[1:])]
    actual=min(sum((t.denominator-t.numerator)*x+t.numerator*y<=0 for x,y in L) for t in tests)
    assert true==actual
def examples():
    assert 165**2+52**2==173**2
    assert 165**2*12<52**2*123 and 165**2*48>52**2*447
    E=[1,2,-1,-2,-3]
    U=[2*x*x+7*x-4 for x in E];V=[2*x*x-7*x-4 for x in E]
    W=[x*x-1 for x in E]
    assert U[0]==V[2]==5 and U[3]==V[1]==-10
    assert min(U[1],U[4],V[3],V[4])>-10
    assert W==[0,3,0,3,8]
    assert all(a[0]+a[2]<=0 for a in (U,V,W))
    assert all(2*a[0]+a[3]<=0 and 2*a[2]+a[1]<=0 for a in (U,V))
if __name__=='__main__':
    assert __debug__
    count=prefix=pairs=0
    for d in range(1,10):
        for spec in CWR((-6,-3,-2,-1,0,1,2,3,6),d):
            test_order(spec);count+=1;prefix+=2*(d+1)
    for n in range(1,6):
        for L in CWR(list(product(range(-2,3),repeat=2)),n):
            test_pair(L);pairs+=1
    examples()
    print('Spectra',count,'prefix tests',prefix,'diagonal pencils',pairs)
    print('Four-dimensional and five-dimensional examples passed.')
