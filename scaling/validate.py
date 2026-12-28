"""Audit the recorded sample metadata, velocity normalization and paired runs."""
from .estimate import read,dynamic
from .ensemble import RUNS
from .compare import joined
import numpy as np


def audit():
    total=0
    for name,(law,n,T,dt,start,count,hi,f) in RUNS.items():
        d=read(name)
        for k,v in dict(law=law,n=n,dt=dt,hi=hi,lo=-48).items():
            assert d[k].item()==v
        np.testing.assert_array_equal(d['seeds'],np.arange(start,start+count))
        np.testing.assert_array_equal(d['drive'],f.round(6))
        assert np.all((d['bounds']+2)*dt<=1)
        assert np.all(np.isfinite(d['spectra'])) and np.all(d['spectra']>=0)
        obs=d['samples']
        assert np.all(np.abs(obs[...,1])<=obs[...,3]+1.e-11)
        assert np.all(obs[...,3]<=obs[...,4]+1.e-11)
        assert d['times'][-1]==T
        assert np.allclose(np.diff(d['times']),d['times'][:-1])
        # Do not log-fit the broad pilot: some replicates have arrested.
        if name!='scout':
            t,v,w,a,b=dynamic(d)
            net=obs[:,:,-1,0]-obs[:,:,np.searchsorted(d['times'],t[0]/2),0]
            np.testing.assert_allclose((v[0]*t/2).sum(-1),net.mean(0))
        total+=count*len(f)
    for tag in ['u','g']:
        joined(tag,extended=True)
    print(total,'accepted trajectories')


if __name__=='__main__':
    audit()
