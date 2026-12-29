"""Finite-radius certificates. Integer and Fraction bounds after exact input conversion."""
from pathlib import Path
import numpy as np
from fractions import Fraction as F
from math import isqrt, comb
import sys,csv
from concurrent.futures import ProcessPoolExecutor
from sklearn.datasets import load_digits
from functools import lru_cache
root=Path(__file__).resolve().parent
T=1<<50; D=1<<132; Z=10**40
def up(x,y):return -((-x)//y)
def ceilnorm(x):return isqrt(sum(v*v for v in x))+1
def op(a):return max(abs(a).sum(1))
def integers(x,k=T):
    v=x.astype(float)*k
    assert np.isfinite(v).all() and (v==np.rint(v)).all() and (abs(v)<2**62).all()
    return v.astype('int64').astype(object)
def derivative(p,k):
    a=[0]*(len(p)+1)
    for j,v in enumerate(p):
        if j:a[j-1]+=j*v
        a[j+1]+=(j-2*k)*v
    return a
def prep(p):
    pp=list(p);out=[]
    for k in range(4,8):
        out.append([c<<(150*(2*k-j)) for j,c in enumerate(pp)])
        pp=derivative(pp,k)
    return out,sum(up(abs(c),isqrt(comb(16,j))) for j,c in enumerate(pp))
def one(u,polys):
    out=[];b=u*u+(1<<300)
    for k,p in enumerate(polys,4):
        a=0
        for v in p[::-1]:a=a*u+v
        out.append((D*a)//(T*b**k*(2 if k==6 else 1)))
    return out
@lru_cache(None)
def teacher(m):
    with np.load(root/'arrays'/f'{m}.npz') as z:
        W=integers(z['W'],T//2);b=integers(z['b'],T//2)
        Q=integers(z['Q']);V=integers(z['V']);d=integers(z['d'])
    assert W.shape==(64,len(Q)) and Q.shape[1]==8
    W=np.ascontiguousarray(W)
    return W,b,[prep(t) for t in Q],V,d,np.array([ceilnorm(u) for u in W.T],dtype=object)
def quad(W,c):return (W*c)@W.T
def invfloor(v):return v.numerator*Z//v.denominator
def invceil(v):return up(v.numerator*Z,v.denominator)
def case(item):
    m,den,index,arr,pix=item
    assert den in [64,128] and arr.dtype==np.int64 and len(arr)==2+64+4096+64+63+1
    z=arr.astype(object)
    a,b=z[:2]; assert 0<=a<10 and 0<=b<10 and a!=b
    x=z[2:66];A=z[66:66+4096].reshape(64,64)
    vh=z[-128:-64];ev=z[-64:-1];gam=z[-1]
    assert gam>0 and np.all(ev[1:]>=ev[:-1])
    M=np.diag(np.r_[vh[0],ev]);M[0,:]=vh;M[:,0]=vh
    assert np.array_equal(M,M.T)
    W,B,pp,V,d,N=teacher(m)
    v=V[:,a]-V[:,b]
    # Lift the proposed center to a finer grid, then take one coordinate Newton step.
    x=x*T
    def sample(x):
        t=x@W+T**2*B
        return np.array([one(u,p[0]) for u,p in zip(t,pp)],dtype=object).T
    f0,f1,_,_=sample(x)
    ng=W@(v*f1)
    j=max(range(64),key=lambda j:abs(ng[j]))
    delta=-((f0@v+(d[a]-d[b])*D)*T**3//ng[j])
    x[j]+=delta
    radius=min(np.minimum(x-np.maximum(0,pix-T//den)*T,np.minimum(T,pix+T//den)*T-x))
    assert radius>0
    f0,f1,f2,f3=sample(x)
    f4=np.array([p[1] for p in pp],dtype=object)
    logits=f0@V+d*D
    beta=F(logits[a]-logits[b],D*T)
    eta=F(op(A.T@A-np.eye(64,dtype=int).astype(object)*T**2),T**2)
    assert eta<F(1,10000)
    # Rotate the polar frame so column zero is parallel to the tabulated gradient.
    G=W@(v*f1)
    gamma=F(isqrt(sum(x*x for x in G)),D*T**2)
    assert gamma>0
    eta=3*eta+2*F(ceilnorm(G-A[:,0]*gam*D),gam*T*D)
    assert eta<F(1,10000)
    L=F(max(abs(ev)),T)
    J=F(abs(vh[0])+2*ceilnorm(vh[1:]),T)
    e0=F(sum(abs(v)),D*T)
    e1=F(sum(abs(v)*N),D*T**2)
    e2=F(op(quad(W,v*f2)-((A@M)@A.T)*D)+sum(abs(v)*N*N),D*T**3)+F(op(M),T)*(2+eta)*eta
    e3=F(op(quad(W,abs(v)*(abs(f3)+1)*N)),6*D*T**4)
    e4=F(op(quad(W,abs(v)*f4*N*N)),24*T**6)
    # Added to the earlier local-compression checker. New signed unfolding
    # and a preactivation separation test with outward arithmetic.
    kstar=min(W.shape)
    R=W*(v*f3)
    gram=R@((W.T@W)**2)@R.T
    assert np.array_equal(gram,gram.T)
    signed=F(isqrt(isqrt(sum(t*t for t in gram.flat)))+1+sum(abs(v)*N**3),6*D*T**4)
    U=min(e3,signed)
    alpha=F(2*ceilnorm(vh[1:]),T)/gamma
    c=F(abs(vh[0]),T)
    t=abs(x@W+T*T*B)
    separation=min(abs(t[i]-t[j])*(1<<80)-(N[i]+N[j])*T**2 for i in range(len(t)) for j in range(i))
    assert separation>0
    def rivals(k):
        G=T<<k
        R=1+np.array([up(x,G) for x in (abs(f1)+1)*N],dtype=object)
        for vals,div in [((abs(f2)+1)*N**2,G**2),((abs(f3)+1)*N**3,6*G**3),(f4*D*N**4,24*T*G**4)]:
            R+=np.array([up(num,div) for num in vals],dtype=object)
        return min(logits[i]-logits[j]-R@abs(V[:,i]-V[:,j]) for i in [a,b] for j in range(10) if j not in [a,b])
    def constants(k):
        h=F(1,1<<k)
        B0=abs(beta)+L*h*h
        S=2*B0/gamma
        E=e0+h*(e1+h*(e2+h*(e3+h*e4)))+J*h*S
        return h,B0,S,E
    k0=1
    while radius*(1<<k0)<T*T:k0+=1
    while k0<44:
        h,B0,S,E=constants(k0)
        if S<h and E<B0 and rivals(k0)>0:break
        k0+=1
    assert k0<44
    base=[m,den,index,a,b,k0]
    gap=F(rivals(k0),D*T)
    assert gap>0
    return base+[kstar,separation,*map(str,(beta,gamma,L,J,e0,e1,e2,e3,e4,eta,gap,U,alpha,c))]
def run(dest,limit):
    assert __debug__
    X=load_digits().data
    pix=integers(X,T//16)
    with (root/'different_labels.csv').open() as f:
        needed={(r['model'],int(r['denominator']),int(r['digits_index'])) for r in csv.DictReader(f)}
    assert len(needed)==478
    jobs=[]
    with np.load(root/'candidates.npz') as store:
        for m,den,i in sorted(needed)[:limit]:
            assert 0<=i<len(pix)
            jobs.append((m,den,i,store[f'{m}_{den}_{i}'],pix[i]))
    dest.mkdir(parents=True,exist_ok=True)
    with (dest/'constants.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('model den image a b k0 kstar separation_e230 beta gamma L J e0 e1 e2 e3 e4 eta gap U alpha c'.split())
        with ProcessPoolExecutor(4) as pool:
            for i,row in enumerate(pool.map(case,jobs),1):
                w.writerow(row)
                if i%100==0:print('Verified',i,flush=True)
    print('Centers checked',len(jobs))
if __name__=='__main__':run(Path(sys.argv[1]) if len(sys.argv)>1 else root.parent/'results',478)
