"""A single paired illustrative trajectory. The forces use exactly the same landscape."""
import numpy as np
from depinning.disorder import landscape
from .runner import trajectory, statistics
from .scan import OUT

if __name__ == '__main__':
    OUT.mkdir(exist_ok=True)
    t = np.arange(0,128.01,.5)
    F = np.array([.55,.88,1.05])
    n, seed, dt = 128, 501, .1
    m = landscape(n,seed,lo=-48,hi=320)
    h = np.stack([trajectory(m,g,dt,t) for g in F])
    obs = np.stack([statistics(line,m,g) for line,g in zip(h,F)])
    np.savez_compressed(OUT/'profiles.npz',times=t,heights=h,drive=F,
                        samples=obs,seed=seed,dt=dt,n=n)
    print(h.min(), h.max(),obs[:,-1])
