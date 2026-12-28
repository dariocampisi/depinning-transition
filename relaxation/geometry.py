"""Spectra averaged over logarithmic wavenumber bins, retaining individual seeds."""
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from depinning.disorder import landscape
from .runner import kernel, trajectory, statistics
from .scan import OUT
import os

N = 4096
TIMES = 2.**np.arange(5,13)
SEEDS = np.arange(6000,6048)
DRIVES = np.array([.885,.89,.895,.90])
EDGES = np.unique(np.rint(np.geomspace(1,N//2+1,85)).astype(int))
Q = np.arange(1,N//2+1)*2*np.pi/N


def binmean(x):
    return np.add.reduceat(x,EDGES[:-1]-1,axis=-1)/np.diff(EDGES)


def sample(seed):
    m = landscape(N,int(seed),lo=-48,hi=1700)
    spectra, obs = [], []
    for drive in DRIVES:
        h = trajectory(m,drive,.1,TIMES)
        spec = np.abs(np.fft.rfft(h,axis=1)[:,1:])**2/N
        np.testing.assert_allclose((2*spec.sum(1)-spec[:,-1])/N,h.var(1),rtol=1.e-10)
        spectra.append(binmean(spec))
        obs.append(statistics(h,m,drive))
    return np.stack(spectra),np.stack(obs)


if __name__ == '__main__':
    OUT.mkdir(exist_ok=True)
    kernel()
    with ThreadPoolExecutor(int(os.environ.get('WORKERS','6'))) as pool:
        spectra,obs = zip(*pool.map(sample,SEEDS))
    np.savez_compressed(OUT/'geometry.npz',n=N,drive=DRIVES,times=TIMES,
                        seeds=SEEDS,dt=.1,lo=-48,hi=1700,q=binmean(Q),edges=EDGES,
                        spectra=spectra,samples=obs,
                        columns=['height','velocity','width2','rms','maximum'])
