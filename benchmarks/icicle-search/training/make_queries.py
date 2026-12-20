"""Reproduce the training spectra. Input is a GCMSprime index of public ICICLE part 00 only."""
from pathlib import Path
import numpy as np, sqlite3, sys
from numpy.random import default_rng

dtype=np.dtype([('rid','<u4'),('ri','<i4'),('half','<i4'),('spos','<u4'),('npos','<u4'),('nnz','<u2'),
            ('edge','<u2',(5,)),('scale','<f4',(4,)),('code','<u2',(32,))])
def index(where):
    folder=Path(where)
    db=sqlite3.connect((folder/'part00.sqlite').resolve().as_uri()+'?mode=ro',uri=True)
    t=np.memmap(folder/'part00.idx', mode='r',dtype=dtype,offset=64)
    assert len(t)==8726099 and dtype.itemsize==112
    inv=np.empty(len(t),'i4')
    inv[t['rid']]=np.arange(len(t))
    return db,t,inv

def spectra(db,t,rows):
    z=np.zeros((len(rows),518),'f4')
    order=np.argsort(rows)
    block=-1
    for i in order:
        k=int(rows[i])
        if block!=k//1024:
            block=k//1024
            x=db.execute('SELECT x FROM data WHERE id=?',(block,)).fetchone()[0]
        offset=int(t['spos'][k])
        n=int(t['nnz'][k])
        cols=np.unpackbits(np.frombuffer(x,'u1',72,offset),bitorder='little',count=518).view(bool)
        z[i,cols]=np.frombuffer(x,'<f4',n,offset+72)
    return z

def unit(x):
    return x/np.maximum(x.sum(1,keepdims=True),1e-26)

def simulate(s,mu,half,rng):
    # Multiplicative errors shared by neighbours and ion-specific uncertainty.
    n=len(s)
    r=lambda: rng.random((n,1))
    u=unit(s.astype('f8'))
    mz=np.arange(33,551)[None,:]
    scale=.18+.86*r()
    delta=rng.standard_normal(u.shape)
    sm=delta+np.roll(delta,1,1)*.33+np.roll(delta,2,1)*.16
    relative=u/u.max(1,keepdims=True)
    loss=.012+.42*r()*np.exp(-relative*65)
    x=u**(.75+.6*r())*np.exp(scale*sm+.4*rng.standard_normal((n,1))*mz/275)
    x[rng.random(x.shape)<loss]=0
    x[x.sum(1)==0]=u[x.sum(1)==0]
    # Add interfering peaks and vary counting depth and the reporting limit.
    interference=.06*r()**5
    x=unit(x)+interference*unit(u[rng.permutation(n)])
    x=rng.poisson(unit(x)*10**(3.5+2.1*r())).astype('f8')
    x[x<10**(-3.5+1.6*r())*x.max(1,keepdims=True)]=0
    x=unit(x)
    # Use the predicted interval half-width to set the scale of the
    # Student-t error, with additional measurement variation.
    ri=mu+rng.standard_t(3,n)*np.hypot(half/3.182,2.5)
    return x.astype('f4'),np.maximum(ri,200)
def make(where,n=12288):
    db,t,inv=index(where)
    rng=default_rng(241211)
    candidates=np.loadtxt('source_rows.txt',dtype='i4')-1
    assert len(candidates)==n and len(np.unique(candidates))==n
    pos=inv[candidates]
    s=spectra(db,t,pos)
    idf=1+np.log((len(s)+1)/(1+(s>=s.max(1,keepdims=True)*.01).sum(0)))
    idf.astype('<f8').tofile('idf.f64')
    q,ri=simulate(s,t['ri'][pos]*1e-5,t['half'][pos]*1e-5,rng)
    assert (q.sum(1)>0).all() and (ri>0).all() and (ri<1e4).all()
    q.tofile('q.f32')
    ri.astype('<f8').tofile('ri.f64')
    t['rid'][pos].astype('<i4').tofile('truth.i32')
    print(n, np.quantile(ri,[0,.25,.5,.75,1]))
    a=unit(s)
    print('Hellinger affinity',np.quantile(np.sqrt(q*a).sum(1),[0,.05,.1,.25,.5,.75,.9,.95,1]))
if __name__=='__main__':make(sys.argv[1])
