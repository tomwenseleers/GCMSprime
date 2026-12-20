"""Fit GCMSprime's first-stage conditional logit to the public simulation."""
from make_queries import index, np, sys
from scipy.optimize import minimize

def features(s,ri,t,iq,ir):
    mass=np.arange(551,dtype='f4')/550
    norm=lambda z: z/np.maximum(np.sqrt((z*z).sum(1,keepdims=True)),1.e-20)
    x=s**np.float32(.6)
    xx=np.stack((norm(x*mass[33:]**.85),norm(x*mass[33:]**3),norm(s**.5),norm(s)),axis=2)
    strong=np.argsort(-s,axis=1,kind='stable')[:,:3]
    strong=np.where(np.take_along_axis(s,strong,axis=1)>0,strong+33,0)
    edge=np.array([(mass[33:]*550*(s>s.max(1,keepdims=True)*cut)).max(1).round() for cut in (0,.001,.01)],'i4').T
    power=np.array([(k/63.)**2.4 for k in range(64)],'f4')
    root=np.array([(k/63.)**2 for k in range(64)],'f4')
    out=[]
    for i in range(0,len(iq),16000):
        a,b=iq[i:i+16000],ir[i:i+16000]
        rec=t[b]
        m=(rec['code']&1023).astype('i4')
        v=rec['code']>>10
        y=np.stack([power[v]*mass[m]**.85,power[v]*mass[m]**3,root[v],root[v]**2],axis=2)*rec['scale'][:,None,:]
        sim=(y*xx[a[:,None],np.maximum(0,m-33)]).sum(1)
        ret=(y*y).sum(1)
        diff=(edge[a]-rec['edge'][:,[0,3,4]])
        h=abs(diff[:,0])
        shared=((strong[a,:,None]==m[:,None,:5])&(m[:,None,:5]>0)).any(2).sum(1)
        z=np.column_stack([sim,np.log1p(((ri[a]-rec['ri']/1e5)/30.)**2),np.log1p((diff/4.)**2),
           h==0,(h>0)&(h<=2),(h>2)&(h<=4),shared,m[:,0]==strong[a,0],ret[:,0],ret[:,2],ret[:,1]])
        out.append(z.astype('f4'))
    return np.vstack(out)
def fit(X,q,y,lam=.25):
    a=np.flatnonzero(np.r_[True,np.diff(q)!=0])
    assert np.all(np.add.reduceat(y,a)==1)
    n=np.repeat(np.arange(len(a)),np.diff(np.r_[a,len(y)]))
    X=X.astype('f8')
    target=X[y].sum(0)
    def cost(w):
        s=X@w
        z=np.maximum.reduceat(s,a)
        p=np.exp(s-z[n])
        total=np.add.reduceat(p,a)
        den=(z+np.log(total)).sum()
        wll=(den-target@w)+.5*lam*(w@w)
        g=(p/total[n])@X-target+lam*w
        return float(wll),g
    res=minimize(cost,np.zeros(X.shape[1]),jac=True,method='BFGS',options={'gtol':1.e-5,'maxiter':160})
    print('fit',round(res.fun,3),res.message,'grad',abs(res.jac).max(),flush=True)
    assert np.max(abs(res.jac))<.01
    return res.x
def pairs(tag,where):
    db,t,inv=index(where)
    truth=np.fromfile('truth.i32','<i4')
    ri=np.fromfile('ri.f64','<f8')
    a=np.fromfile(tag+'.i32','<i4').reshape(-1,2)
    assert a[:,0].max()==len(truth)-1
    assert a[:,1].min()>=0 and a[:,1].max()<len(t)
    code=np.unique(np.r_[a[:,0].astype('i8')*10**7+a[:,1],np.arange(len(truth),dtype='i8')*10**7+truth])
    iq=(code//10**7).astype('i4')
    rid=(code%10**7).astype('i4')
    ok=abs(t['ri'][inv[truth]]/1e5-ri)<=300
    ir=inv[rid[ok[iq]]]
    iq=iq[ok[iq]]
    hit=t['rid'][ir]==truth[iq]
    assert hit.sum()==ok.sum()
    print(tag,len(iq),hit.sum(),flush=True)
    return t,iq,ir,hit
if __name__=='__main__':
    t,iq,ir,hit=pairs('priority',sys.argv[1])
    s=np.fromfile('q.f32','<f4').reshape(-1,518)
    ri=np.fromfile('ri.f64','<f8')
    X=features(s,ri,t,iq,ir)
    weights=fit(np.delete(X,4,axis=1),iq,hit)
    np.savetxt('priority.txt',weights)
    print(weights)
