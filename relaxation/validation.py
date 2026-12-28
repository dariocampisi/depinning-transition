"""Check archived arrays and quantify paired time-step sensitivity."""
import csv
import numpy as np
from .analysis import DATA, load, blocks, ci, indicators, weights
from .scan import RUNS


def validate():
    for name in [*RUNS,'geometry']:
        d=load(name)
        a=d['samples']
        assert np.isfinite(a).all() and np.all(a[...,2:]>=0)
        # comparison theorem for two forces in the same quenched medium
        assert np.min(np.diff(a[...,0],axis=1))>=-1.e-10
        assert (np.abs(a[...,1])<=a[...,3]+1.e-12).all()
        assert (a[...,3]<=a[...,4]+1.e-12).all()
    with (DATA/'refinement.csv').open('w',newline='') as fp:
        wr=csv.writer(fp)
        wr.writerow(['coarse','fine','drive','seeds','coarse_mean','fine_mean','difference','lo95','hi95'])
        for left,right in [('wide','half'),('half','check'),('zoom','fine')]:
            a,b=load(left),load(right)
            n=len(b['seeds'])
            ids=np.searchsorted(a['drive'],b['drive'])
            np.testing.assert_array_equal(a['drive'][ids],b['drive'])
            np.testing.assert_array_equal(a['seeds'][:n],b['seeds'])
            for key in ('n','lo','hi','times'):
                np.testing.assert_array_equal(a[key],b[key])
            v=blocks(a)[1][:n,ids,-1]
            u=blocks(b)[1][:,:,-1]
            for j,g in enumerate(b['drive']):
                wr.writerow([left,right,g,n,v[:,j].mean(),u[:,j].mean(),*ci(weights(n)@(u[:,j]-v[:,j]))])
            if right=='fine':
                a['samples']=a['samples'][:n]
                x,y=indicators(a)[-1],indicators(b)[-1]
                print('Paired threshold shift',x[0],y[0],ci(y-x))


if __name__=='__main__':
    validate()
