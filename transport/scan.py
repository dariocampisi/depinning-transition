"""Matched finite-time force–velocity curves and a size check."""
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from depinning.disorder import landscape
from relaxation.runner import trajectory, kernel

ROOT = Path(__file__).resolve().parent
TIMES = np.array([0,256,512,1024,2048,3072,4096])
STEP = 1/16
F = np.array([.70,.78,.82,.84,.86,.875,.885,.895,.905,.92,.935,.945,.955,.965,.98,1.,1.05,1.10,1.20])
CHECK = np.array([.86,.895,.92,.955,.98,1.05])


def measure(n, law, first, count=16):
    drives = F if n == 1024 else CHECK
    seeds = np.arange(first,first+count)
    def sample(seed):
        m = landscape(n,int(seed),law=law,lo=-48,hi=3700)
        h = np.stack([trajectory(m,float(f),STEP,TIMES) for f in drives])
        assert np.isfinite(h).all() and (h[:,0]==0).all()
        assert np.diff(h,axis=0).min() >= -1e-10
        return h.mean(axis=2)
    with ThreadPoolExecutor(int(os.environ.get('WORKERS','4'))) as pool:
        height = np.stack(list(pool.map(sample,seeds)))
    np.savez_compressed(ROOT/f'{law}{n}.npz',height=height,drive=drives,n=n,law=law,
                        times=TIMES,dt=STEP,seeds=seeds,lo=-48,hi=3700)
    print(law,n,'finished',flush=True)


if __name__ == '__main__':
    kernel()
    for j,n in enumerate([1024,2048]):
        for i,law in enumerate(['uniform','gaussian']):
            measure(n,law,12000+200*j+100*i)
