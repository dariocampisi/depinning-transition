"""Finite-observation-time estimators and independent whole-landscape bootstrap."""
from pathlib import Path
import numpy as np
from relaxation.analysis import slope, ci

DATA=Path('data02')
def read(name):
    with np.load(DATA/(name+'.npz')) as file:
        return dict(file)


def resample(a,seed,reps=2000):
    # Row zero uses all the original realizations once.
    n=len(a)
    rng=np.random.default_rng(seed)
    w=np.vstack([np.ones(n),rng.multinomial(n,np.full(n,1/n),size=reps)])/n
    return (w@a.reshape(n,-1)).reshape(-1,*a.shape[1:])


def dynamic(d,start=512,end=None):
    """Power laws for mean speed over [t/2,t] and global width at t."""
    t=d['times'][1:]
    mask=(t>=start)&(t<=(end or t[-1]))
    a=d['samples']
    y=np.stack([np.diff(a[...,0],axis=2)/np.diff(d["times"]),a[:,:,1:,2]],axis=-1)[:,:,mask,:]
    means=resample(y,int(d['seeds'][0]))
    v,w=means[...,0],np.sqrt(means[...,1])
    if (v<=0).any():
        raise ValueError('Positive mean displacement needed')
    decay=-slope(np.log(t[mask]),np.log(v))
    growth=slope(np.log(t[mask]),np.log(w))
    return t[mask],v,w,decay,growth


def crossing(d,low,high,start=512,end=4096):
    t,v,w,a,b=dynamic(d,start,end)
    f=d['drive']
    mask=(f>=low)&(f<=high)
    f=f[mask]
    drift=(a+b-1)[:,mask]
    roots=f.mean()-drift.mean(1)/slope(f,drift)
    return f,drift,roots


def select(d,force):
    """Select a single force, keeping the force axis."""
    j=list(d['drive']).index(force)
    return dict(d,drive=d['drive'][j:j+1],samples=d['samples'][:,j:j+1],
                spectra=d['spectra'][:,j:j+1])


def roughness(d,low=.05,high=.5,reps=2000):
    q=d['q']
    mask=(q>=low)&(q<=high)
    spectra=resample(d['spectra'][:,0][:,:,mask],int(d['seeds'][0]),reps)
    return (-slope(np.log(q[mask]),np.log(spectra))-1)/2


def scatter(logq,logs,logtau,grid,r,p=None):
    """Interpolate log S on identical scaled wavelengths. Profile amplitude slope."""
    target=grid[None,:]-r*logtau[:,None]
    if target.min()<logq.min() or target.max()>logq.max():
        raise ValueError('Collapse would extrapolate')
    j=np.searchsorted(logq,target).clip(1,len(logq)-1)
    f=(target-logq[j-1])/(logq[j]-logq[j-1])
    i=np.arange(logtau.size)[:,None]
    u=logs[:,i,j-1]*(1-f)+logs[:,i,j]*f
    # q^p S(q,t) at fixed k=q*(t/2048)^r, p=1+2*zeta.
    # After centering over time, the p*log(k) term cancels.
    delta=u-u.mean(axis=1,keepdims=True)
    time=logtau-logtau.mean()
    if p is None:
        p=(delta.mean(axis=2)@time)/(r*(time@time))
    residual=delta-(np.asarray(p)*r).reshape(-1,1,1)*time[None,:,None]
    return np.sqrt(np.mean(residual**2,axis=(1,2))),p


def collapse(d,start=512,end=16384,band=(.006,.16),reps=500):
    """Fit z and zeta using only measured spectra. No target exponents in loss."""
    keep=(d['times']>=start)&(d['times']<=end)
    a=d['spectra'][:,0,keep]
    logtau=np.log(d['times'][keep]/2048)
    y=np.log(resample(a,int(d['seeds'][0]),reps))
    x=np.log(d['q'])
    grid=np.linspace(*np.log(band),48)
    grid_r=np.linspace(.52,.84,161)
    scores=[]; powers=[]
    for r in grid_r:
        rms,p=scatter(x,y,logtau,grid,r)
        scores.append(rms);powers.append(p)
    idx=np.argmin(scores,axis=0)
    ind=(idx,np.arange(len(y)))
    p=np.asarray(powers)[ind]
    z=1/grid_r[idx]
    return dict(z=z,zeta=(p-1)/2,error=np.asarray(scores)[ind],
                edge=((idx==0)|(idx==len(grid_r)-1)),grid=grid,
                theory=scatter(x,y,logtau,grid,1/1.433,3.5)[0],
                static=scatter(x,y,logtau,grid,0,0)[0])


def fixed_score(d,z,zeta,start,end,band=(.006,.16)):
    mask=(d['times']>=start)&(d['times']<=end)
    y=np.log(d['spectra'][:,0,mask].mean(axis=0,keepdims=True))
    return scatter(np.log(d['q']),y,np.log(d['times'][mask]/2048),
                   np.linspace(*np.log(band),48),1/z,1+2*zeta)[0][0]


def transfer(d):
    """Learn scaling at t<=4096, predict two unseen late times, no free offsets."""
    c=collapse(d,end=4096,reps=0)
    def score(z,p):
        t=d['times']; keep=t>=512
        tau=np.log(t[keep]/2048)
        x=np.log(d['q'])
        y=np.log(d['spectra'][:,0,keep].mean(0))+p*x
        aligned=np.stack([np.interp(c['grid'],x+a/z,b) for a,b in zip(tau,y)])
        old=t[keep]<=4096
        return np.sqrt(np.mean((aligned[~old]-aligned[old].mean(0))**2))
    return c['z'][0],c['zeta'][0],score(c['z'][0],1+2*c['zeta'][0]),score(1.433,3.5),score(np.inf,0)


def summary():
    import csv
    rows=[]
    def record(label,what,window,values):
        vals=ci(values)
        rows.append([label,what,window,*vals])
        print(label,what,window,np.round(vals,5))
    for size,levels in [('grid',[(.886,.902),(.940,.956)]),('mid',[(.891,.899),(.944,.952)])]:
        for start,end in ([(512,4096),(1024,4096)] if size=='grid' else [(512,4096),(1024,8192)]):
            roots=[]
            for tag,bound in zip(('u','g'),levels):
                name=tag+size; d=read(name)
                f,s,root=crossing(d,*bound,start=start,end=end)
                record(name,'threshold',f'{start}-{end}',root)
                roots.append(root)
            record(size,'Gaussian minus uniform threshold',f'{start}-{end}',roots[1]-roots[0])
    for name in ['umid','gmid']:
        d=read(name)
        for g in d['drive']:
            a=collapse(select(d,g),end=8192,reps=300)
            for k in ('z','zeta'):
                record(name,k+' at '+str(g),'512-8192',a[k])
    fits=[]
    with (DATA/'prediction.csv').open('w',newline='') as fp:
        wr=csv.writer(fp)
        wr.writerow(['run','early_z','early_zeta','rms_late_fit','rms_late_reference','rms_late_unscaled'])
        for name in ['ularge','glarge']:
            d=read(name)
            pred=transfer(d)
            print('Holdout',name,pred)
            wr.writerow([name,*pred])
            for start in [512,2048]:
                t,v,w,a,b=dynamic(d,start)
                record(name,'decay',f'{start}-16384',a[:,0])
                record(name,'growth',f'{start}-16384',b[:,0])
            for band in [(.05,.5),(.025,.25),(.1,.8)]:
                x=roughness(d,*band)
                record(name,'spectral zeta '+str(band),'16384',x[:,-1])
            for start,band in [(512,(.006,.16)),(1024,(.006,.16)),(512,(.009,.12))]:
                c=collapse(d,start=start,band=band)
                for k in ['z','zeta']:
                    record(name,'collapse '+k+' '+str(band),f'{start}-16384',c[k])
                print('grid edge fraction',c['edge'][1:].mean())
                if start==512 and band[0]==.006:
                    fits.append(c)
                    print('RMS',name,*[c[k][0] for k in ('error','theory','static')])
    for k in ['z','zeta']:
        record('large','Gaussian minus uniform '+k,'512-16384',fits[1][k]-fits[0][k])
    with (DATA/'fits.csv').open('w',newline='') as fp:
        w=csv.writer(fp)
        w.writerow(['run','quantity','time','point','lo95','hi95'])
        w.writerows(rows)


if __name__=='__main__':
    summary()
