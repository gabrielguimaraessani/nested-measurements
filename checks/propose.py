"""Exploratory double-precision curvature, one crossing per mixed case, no certificate."""
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.datasets import load_digits
GRID=1<<50
def teacher(x,f):
    w,b,q,v,d=[f[k].astype(float) for k in ('W','b','Q','V','d')]
    t=(x@w+b)/2
    return np.polynomial.polynomial.polyval(t,q.T,tensor=False)/(1+t*t)**4 @ v+d
root=Path(__file__).resolve().parent
def derivative(Q,m):
    # coefficients in ascending order. P/(1+t^2)^m -> numerator of derivative
    A = np.zeros((len(Q),Q.shape[1]+1))
    D=Q[:,1:]*np.arange(1,Q.shape[1])
    A[:,:-2]+=D
    A[:,2:]+=D
    A[:,1:]-=2*m*Q
    return A
def main():
    x=load_digits().data/16
    df=pd.read_csv(root/'different_labels.csv').rename(columns={'denominator':'den'})
    df=df.merge(pd.read_csv(root/'crossings.csv'),on=['model','den','digits_index'],validate='one_to_one')
    assert len(df)==478
    output={}
    vals=[]
    for m,g in df.groupby('model'):
        with np.load(root/'arrays'/f'{m}.npz') as z:
            model={k:z[k].astype(float) for k in ('W','b','Q','V','d')}
        U=model['W']/2
        P1=derivative(model['Q'],4)
        P2=derivative(P1,5)
        X=x[g.digits_index]
        A=g['first'].to_numpy()
        B=g['second'].to_numpy()
        Y=g[[f'x{j}' for j in range(64)]].values/256
        r=1/g.den.to_numpy()[:,None]
        mid=(np.maximum(X-r,0)+np.minimum(1,X+r))/2
        l=X.copy();h=Y.copy()
        A=teacher(X,model).argmax(1)
        B=teacher(Y,model).argmax(1)
        assert (A!=B).all()
        for lam in 2.**(-np.arange(1,33)):
            for z,label,out in [(X,A,l),(Y,B,h)]:
                mask=(out==z).all(1)
                p=z+lam*(mid-z)
                keep=mask&(teacher(p,model).argmax(1)==label)
                out[keep]=p[keep]
        assert np.all(teacher(l,model).argmax(1)==A)
        for _ in range(51):
            t=(l+h)/2
            keep=teacher(t,model).argmax(1)==A
            l[keep]=t[keep]; h[~keep]=t[~keep]
        points=np.rint(GRID*((l+h)/2))/GRID
        scores=teacher(points,model)
        T=points@U+model['b']/2
        df1=np.polynomial.polynomial.polyval(T,P1.T,tensor=False)/(1+T*T)**5
        df2=np.polynomial.polynomial.polyval(T,P2.T,tensor=False)/(1+T*T)**6
        for i,case in enumerate(g.itertuples()):
            key=dict(model=m,den=case.den,digits_index=case.digits_index)
            s=scores[i]; b,a=np.argsort(s)[-2:]
            gap=min(s[a],s[b])-max(np.delete(s,[a,b]))
            assert abs(s[a]-s[b])<1e-9 and gap>1e-8
            V=model['V'][:,a]-model['V'][:,b]
            grad=U@(V*df1[i])
            norm=np.linalg.norm(grad)
            assert norm>1e-6
            tangent=np.linalg.qr(grad[:,None],mode='complete')[0][:,1:]
            proj=tangent.T@U
            H=.5*(proj*(V*df2[i]))@proj.T
            eig,L=np.linalg.eigh((H+H.T)*.5)
            J=np.column_stack([grad/norm,tangent@L])
            G=(U*(V*df2[i]*.5))@U.T
            M=J.T@G@J
            assert np.min(np.minimum(points[i]-np.maximum(X[i]-r[i],0),np.minimum(X[i]+r[i],1)-points[i]))>0
            key=f'{m}_{case.den}_{case.digits_index}'
            output[key]=np.concatenate([[a,b],points[i]*GRID,np.rint(GRID*J).ravel(),np.rint(GRID*M[0]),np.rint(GRID*eig),[round(norm*GRID)]]).astype('int64')
    assert len(output)==478
    np.savez_compressed(root/'candidates.npz',**output)
if __name__=='__main__':main()
