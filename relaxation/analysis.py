"""Paired bootstrap of whole disorder realizations. No fitted literature inputs."""
import csv
from pathlib import Path
import numpy as np

DATA=Path('results')


def load(name):
    with np.load(DATA/(name+'.npz')) as file:
        return dict(file)


def weights(n):
    rng=np.random.default_rng(20261228)
    return np.vstack([np.ones(n),rng.multinomial(n,np.full(n,1/n),size=2000)])/n


def blocks(d):
    t=d['times']
    ends=t[-1]*2.**np.arange(-4,1)
    ids=np.searchsorted(t,ends)
    np.testing.assert_allclose(t[ids],ends)
    h=d['samples'][:,:,ids,0]
    v=np.diff(h,axis=-1)/np.diff(ends)
    w2=d['samples'][:,:,ids[1:],2]
    return ends[1:],v,w2


def slope(x,y):
    # Last axis is the regression axis
    dx=x-x.mean()
    return np.sum(y*dx,axis=-1)/(dx@dx)


def indicators(d,trim=0):
    t,v,w2=blocks(d)
    f=d['drive']
    mask=(f>=.885)&(f<=.900)
    f=f[mask]
    def average(data):
        a=data[:,mask,trim:]
        return (weights(len(a))@a.reshape(len(a),-1)).reshape(-1,*a.shape[1:])
    vbar=average(v)
    w=np.sqrt(average(w2))
    t=t[trim:]
    decay=-slope(np.log(t),np.log(vbar))
    growth=slope(np.log(t),np.log(w))
    drift=decay+growth-1
    # Fit the near-zero drift as a linear function of drive on the scan grid.
    grad=slope(f,drift)
    root=f.mean()-drift.mean(-1)/grad
    return f,decay,growth,drift,root


def spectral(d,g,lo,hi):
    i=list(d['drive']).index(g)
    q=d['q']
    use=(q>=lo)&(q<=hi)
    y=d['spectra'][:,i,-1][:,use]
    spectra=weights(len(y))@y
    return (-slope(np.log(q[use]),np.log(spectra))-1)/2


def ci(z):
    return [z[0],*np.percentile(z[1:],[2.5,97.5],axis=0)]


def report():
    with (DATA/'transport.csv').open('w',newline='') as fp:
        wr=csv.writer(fp)
        wr.writerow(['run','N','seeds','dt','F','t_start','t_end','speed','lo95','hi95',
                     'width_at_end','quiet_at_end','quiet_last_quarter'])
        for name in ['pilot','small','wide','half','check','zoom','fine','geometry','long']:
            d=load(name)
            n=len(d['seeds'])
            t,v,w2=blocks(d)
            for i,g in enumerate(d['drive']):
                resid=d['samples'][:,i,:,4]
                late=resid[:,d['times']>=.75*t[-1]]
                wr.writerow([name,int(d['n']),n,float(d['dt']),g,t[-2],t[-1],
                             *ci(weights(n)@v[:,i,-1]),np.sqrt(w2[:,i,-1].mean()),
                             sum(resid[:,-1]<1e-7),sum(late.max(1)<1e-7) if late.shape[1]>1 else ''])
    with (DATA/'estimates.csv').open('w',newline='') as fp:
        wr=csv.writer(fp)
        wr.writerow(['run','quantity','drive','window','estimate','lo95','hi95','bootstrap_outside_grid'])
        for name in ('zoom','fine','geometry','long'):
            d=load(name)
            for trim in (0,1):
                f,decay,growth,drift,root=indicators(d,trim)
                t=blocks(d)[0]
                window=f'{t[trim]:g}-{t[-1]:g}'
                outside=np.mean((root[1:]<f[0])|(root[1:]>f[-1]))
                wr.writerow([name,'zero drift','',window,*ci(root),outside])
                print(name,window,np.round(ci(root),6),'outside',outside)
                for i,g in enumerate(f):
                    for key,z in [('decay',decay),('growth',growth),('drift',drift)]:
                        wr.writerow([name,key,g,window,*ci(z[:,i]),''])
            if name=='geometry':
                for g in d['drive']:
                    for a,b in [(.025,.25),(.04,.4),(.05,.5),(.1,.8)]:
                        wr.writerow([name,'zeta',g,f'{a}-{b}',*ci(spectral(d,g,a,b)),''])


if __name__=='__main__':
    report()
