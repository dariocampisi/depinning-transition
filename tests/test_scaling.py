import unittest
import numpy as np
from scaling.estimate import dynamic,crossing,collapse,resample,fixed_score,roughness


class EstimatorChecks(unittest.TestCase):
    def test_synthetic_spectral_collapse(self):
        # Synthetic spectrum has a moving knee and known large-k slope.
        q=np.geomspace(.0001,2,500)
        t=2.**np.arange(5,15)
        inv_z=.662
        p=3.36
        u=q[None,:]*(t[:,None]/2048)**inv_z
        spec=q**(-p)/(1+(.022/u)**p)
        d=dict(q=q,times=t,spectra=spec[None,None],seeds=[1])
        a=collapse(d,reps=2)
        self.assertAlmostEqual(a['z'][0],1/inv_z,places=3)
        self.assertAlmostEqual(a['zeta'][0],(p-1)/2,places=3)
        self.assertLess(fixed_score(d,1/inv_z,(p-1)/2,512,16384),.001)
        self.assertLess(a['error'][0],a['static'][0]/100)
        d['spectra']=np.broadcast_to(q**(-p),d['spectra'].shape)
        np.testing.assert_allclose(roughness(d,reps=3),(p-1)/2)
        with self.assertRaises(ValueError):
            collapse(d,band=(1.e-7,.1),reps=2)

    def test_zero_of_drift(self):
        t=2.**np.arange(5,13)
        f=np.linspace(.78,.82,5)
        h=np.zeros((3,5,len(t),5))
        h[...,0]=t**.8
        h[...,2]=t**(2*(.8+3*(.803-f[:,None])))
        d=dict(times=t,drive=f,samples=h,seeds=[1,2,3])
        np.testing.assert_allclose(crossing(d,.77,.83)[2],.803)

    def test_resample_preserves_pairs(self):
        a=np.arange(20.)
        b=resample(np.column_stack([a,3*a+1]),51)
        np.testing.assert_allclose(3*b[:,0]+1,b[:,1])

    def test_constant_speed_is_displacement_over_actual_interval(self):
        times=2.**np.arange(5,12)
        samples=np.ones((4,2,len(times),5))
        samples[...,0]=times[None,None,:]*.7
        _,v,w,a,b=dynamic(dict(times=times,samples=samples,seeds=np.arange(4)))
        np.testing.assert_allclose(v,.7)
        np.testing.assert_allclose(a,0.,atol=1.e-12)
