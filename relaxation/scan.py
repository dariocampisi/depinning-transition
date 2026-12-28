"""Run predefined paired force scans and store per-realization statistics."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os
import time
import numpy as np
from depinning.disorder import landscape
from .runner import kernel, trajectory, statistics

OUT = Path('results')
# N, final time, step, first seed, count, upper knot, drives
RUNS = {
 'long': (4096,8192,.1,7000,48,3200,np.array([.8875,.89,.8925,.895,.8975,.90])),
 'fine': (2048,4096,.05,4000,24,1800,np.array([.885,.89,.895,.90])),
 'zoom': (2048,4096,.1,4000,48,1800,np.array([.865,.875,.88,.885,.89,.895,.90,.91])),
 'half': (1024,1024,.05,2000,16,880,np.array([.80,.86,.88,.90,1.])),
 'check': (1024,1024,.025,2000,16,880,np.array([.80,.86,.88,.90,1.])),
 'wide': (1024,1024,.1,2000,32,880,np.array([.6,.7,.76,.8,.82,.84,.86,.88,.90,.94,1.0])),
 'small': (128,1024,.1,3000,64,880,np.array([.6,.7,.76,.8,.82,.84,.86,.88,.90,.94,1.0])),
 'pilot': (512,128,.1,1000,16,600,np.r_[np.arange(0,1.51,.1),2.25]),
}


def scan(name):
    n,T,dt,start,count,hi,drives = RUNS[name]
    drives = drives.round(6)
    seeds = np.arange(start,start+count)
    times = np.unique(np.r_[0.,np.round(np.geomspace(.1,T,115),1),
                             [T*x/16 for x in range(1,17)]])
    def sample(seed):
        medium = landscape(n,int(seed),lo=-48,hi=hi)
        return np.stack([statistics(trajectory(medium,g,dt,times),medium,g)
                         for g in drives])
    tic = time.perf_counter()
    kernel()
    with ThreadPoolExecutor(int(os.environ.get('WORKERS','6'))) as pool:
        a = np.stack(list(pool.map(sample,seeds)))
    OUT.mkdir(exist_ok=True)
    np.savez_compressed(OUT/(name+'.npz'), samples=a, times=times, drive=drives,
                        n=n, dt=dt, seeds=seeds, lo=-48, hi=hi,
                        columns=['height','velocity','width2','rms','maximum'])
    print(name,round(time.perf_counter()-tic,2),'s',flush=True)
    print('F, mean velocity over successive quarter windows, pinned at end')
    speed = np.diff(a[:,:,np.searchsorted(times,np.linspace(0,T,5)),0],axis=2)/(T/4)
    for g,v,p in zip(drives,speed.mean(0),(a[:,:,-1,4]<1e-7).sum(0)):
        print(f'{g:.5f}',v.round(6),p,flush=True)


if __name__ == '__main__':
    import sys
    for run in sys.argv[1:] or RUNS:
        scan(run)
