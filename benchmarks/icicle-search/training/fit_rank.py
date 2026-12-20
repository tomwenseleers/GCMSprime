"""Fit simple, regularised conditional-logit scores using the public simulation."""
import numpy as np
from scipy.optimize import minimize
def conditional(x,y,n):
    scale=x.std(0).clip(.05,None)
    x=x/scale
    starts=np.r_[0,np.cumsum(n[:-1])]
    g=np.repeat(np.arange(len(n)),n)
    def loss(b):
        v=x@b
        v-=np.maximum.reduceat(v,starts)[g]
        p=np.exp(v)
        denom=np.add.reduceat(p,starts)
        obj=np.log(denom).sum()-v[y].sum()+3*(b@b)
        grad=x.T@(p/denom[g]-y)+6*b
        return obj,grad
    ans=minimize(loss,np.zeros(x.shape[1]),method='L-BFGS-B',jac=True,options=dict(ftol=5e-10,maxiter=300))
    assert ans.success
    return ans.x/scale

if __name__=='__main__':
    ids=np.fromfile("addresses.i32",'<i4').reshape(-1,8)[:,0]
    n=np.unique(ids,return_counts=True)[1]
    y=np.fromfile('hit.bool',bool)
    x=np.fromfile('features.f32','<f4').reshape(-1,20).astype('f8')
    idf=np.fromfile('idf.f64','<f8')
    assert np.isfinite(x).all() and len(x)==len(y)==len(ids)
    assert np.all(np.add.reduceat(y,np.r_[0,np.cumsum(n[:-1])])==1)
    b=conditional(x,y,n)
    np.savetxt("rank.txt",np.r_[idf,b])
    print(len(n), 'queries',len(y),'pairs',b,flush=True)
