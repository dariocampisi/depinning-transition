"""Fixed-seed ensembles of flat-start, unit-RMS random-field lines."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import os, sys, time
import numpy as np
from depinning.disorder import landscape
from relaxation.runner import trajectory, statistics, kernel

OUT=Path('data02')
# law, length, time, step, seed start, count, upper landscape limit, drives
RUNS={
 'gouter':('gaussian',8192,16384,1/16,9500,24,6100,np.array([.957])),
 'uplus':('uniform',8192,16384,1/16,9400,24,6100,np.array([.892,.898])),
 'gplus':('gaussian',8192,16384,1/16,9500,24,6100,np.array([.951,.954])),
 'uhalf':('uniform',2048,4096,1/32,9200,12,1950,np.array([.89,.894,.898])),
 'ghalf':('gaussian',2048,4096,1/32,9100,12,1950,np.array([.944,.948,.952])),
 'umid':('uniform',4096,8192,1/16,9600,24,3350,np.array([.891,.895,.899])),
 'gmid':('gaussian',4096,8192,1/16,9700,24,3350,np.array([.944,.948,.952])),
 'glarge':('gaussian',8192,16384,1/16,9500,24,6100,np.array([.948])),
 'ularge':('uniform',8192,16384,1/16,9400,24,6100,np.array([.895])),
 'ggrid':('gaussian',2048,4096,1/16,9100,36,1950,np.arange(.928,.961,.004)),
 'ugrid':('uniform',2048,4096,1/16,9200,36,1950,np.arange(.886,.905,.004)),
 'scout':('gaussian',1024,1024,1/16,9000,20,1100,np.arange(.85,1.251,.025)),
}


def run(name):
    law,n,T,dt,start,count,hi,forces=RUNS[name]
    forces=np.round(forces,6)
    seeds=np.arange(start,start+count)
    times=2.**np.arange(5,int(np.log2(T))+1)
    edges=np.unique(np.rint(np.geomspace(1,n//2+1,100)).astype(int))
    def binmean(x):
        return np.add.reduceat(x,edges[:-1]-1,axis=-1)/np.diff(edges)
    q=binmean(2*np.pi*np.arange(1,n//2+1)/n)
    def one(seed):
        m=landscape(n,int(seed),law=law,lo=-48,hi=hi)
        obs=[]; spec=[]
        for g in forces:
            h=trajectory(m,g,dt,times)
            s=np.abs(np.fft.rfft(h,axis=-1)[:,1:])**2/n
            np.testing.assert_allclose((2*s.sum(-1)-s[:,-1])/n,h.var(-1),rtol=1.e-10)
            obs.append(statistics(h,m,g))
            spec.append(binmean(s))
        assert np.min(np.diff(np.array(obs)[...,0],axis=0),initial=0)>-1.e-9
        return np.stack(obs),np.stack(spec),m.slope_bound
    tic=time.perf_counter()
    kernel()
    with ThreadPoolExecutor(int(os.environ.get('WORKERS','3'))) as pool:
        a,s,bounds=map(np.asarray,zip(*pool.map(one,seeds)))
    OUT.mkdir(exist_ok=True)
    np.savez_compressed(OUT/(name+'.npz'),samples=a,spectra=s,q=q,edges=edges,n=n,
        law=law,drive=forces,dt=dt,times=times,seeds=seeds,lo=-48,hi=hi,bounds=bounds,
        columns=['height','velocity','width2','rms','maximum'])
    print(name,round(time.perf_counter()-tic,2),'seconds')
    for g,H in zip(forces,a.mean(0)):
        v=np.diff(H[-5:,0])/np.diff(times[-5:])
        w=np.sqrt(H[-4:,2])
        print(g, v.round(5), (w/np.maximum(v,1e-10)/times[-4:]).round(3),flush=True)


if __name__=='__main__':
    for name in sys.argv[1:] or RUNS:
        run(name)
