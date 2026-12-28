"""Compile one small C kernel in temporary storage. NumPy owns all arrays."""
import ctypes as ct
from functools import lru_cache
import os
from pathlib import Path
import subprocess
import tempfile
import numpy as np


@lru_cache(maxsize=1)
def kernel():
    with tempfile.TemporaryDirectory() as d:
        path = Path(d) / 'kernel.so'
        subprocess.run([os.environ.get('CC', 'cc'), '-O3', '-ffp-contract=off',
                        '-fPIC', '-shared', str(Path(__file__).with_name('kernel.c')),
                        '-o', str(path)], check=True)
        fn = ct.CDLL(str(path)).evolve
    fp = np.ctypeslib.ndpointer(np.float64, flags=('C_CONTIGUOUS','ALIGNED'))
    steps = np.ctypeslib.ndpointer(np.int64, ndim=1, flags='C_CONTIGUOUS')
    fn.argtypes = [ct.c_int]*4 + [ct.c_double]*2 + [fp,fp,ct.c_int,steps,fp,fp,fp]
    fn.restype = ct.c_int
    return fn


def trajectory(medium, drive, dt, times):
    """Flat start. Return the entire line only at specified physical times."""
    if not (0 < dt <= 1 / (2 + medium.slope_bound)) or not np.isfinite(drive):
        raise ValueError('Unsafe step or drive')
    times = np.asarray(times, dtype=float)
    if times.ndim != 1 or not times.size or not np.isfinite(times).all():
        raise ValueError('Need a finite nonempty time vector')
    it = np.ascontiguousarray(np.rint(times/dt), dtype=np.int64)
    if it[0] < 0 or np.any(np.diff(it)<=0) or not np.allclose(it*dt, times, rtol=0, atol=1e-10):
        raise ValueError('Times must increase on the step grid')
    n, m = medium.knots.shape
    if medium.phase.shape != (n,) or not 1 < n < 2**31 or not 1 < m < 2**31:
        raise ValueError('Invalid landscape dimensions')
    out = np.empty((len(it),n))
    if kernel()(n,m,medium.origin,medium.kind=='RB',drive,dt,medium.knots,
                medium.phase,len(it),it,np.zeros(n),np.empty(n),out):
        raise IndexError('Height outside the frozen landscape')
    return out


def statistics(h, medium, drive):
    """Columns are mean height, speed, squared width, RMS and peak residual."""
    x = h + medium.phase - medium.origin
    j = np.floor(x).astype(np.intp)
    cols = np.arange(h.shape[1])
    a, b = medium.knots[cols,j], medium.knots[cols,j+1]
    p = x-j
    f = a+p*(b-a) if medium.kind=='RF' else -6*p*(1-p)*(b-a)
    v = np.roll(h,1,axis=1)+np.roll(h,-1,axis=1)-2*h+drive+f
    return np.column_stack((h.mean(1),v.mean(1),h.var(1),
                            np.sqrt((v*v).mean(1)),np.abs(v).max(1)))
