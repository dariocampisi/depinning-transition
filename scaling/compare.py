"""Sensitivity to force, step and temporal window at matched system sizes."""
import csv
import numpy as np
from .estimate import DATA,ci,read,dynamic,crossing,slope,collapse,select,roughness,transfer


def joined(tag,extended=False):
    a=read(tag+'large')
    b=read(tag+'plus')
    if tag=='g' and extended:
        more=read('gouter')
        for k in ('n','dt','lo','hi','q','seeds','bounds','law','times','edges'):
            np.testing.assert_array_equal(b[k],more[k])
        for k in ('spectra','samples'):
            b[k]=np.concatenate([b[k],more[k]],axis=1)
        b['drive']=np.r_[b['drive'],more['drive']]
    for key in ('n','dt','lo','hi','q','seeds','bounds','law','times','edges'):
        np.testing.assert_array_equal(a[key],b[key])
    f=np.r_[a['drive'],b['drive']]
    for key in ['spectra','samples']:
        a[key]=np.concatenate([a[key],b[key]],axis=1)[:,np.argsort(f)]
    a['drive']=np.sort(f)
    assert np.min(np.diff(a['samples'][...,0],axis=1))>=-1.e-10
    return a


def analyze():
    rows=[]
    def record(label,what,window,values):
        vals=ci(values)
        rows.append([label,what,window,*vals])
        print(label,what,window,np.round(vals,5))
    result={}
    for tag in ['u','g']:
        half=read(tag+'half')
        coarse=read(tag+'grid')
        n=len(half['seeds'])
        for key in ('n','lo','hi','times','law'):
            np.testing.assert_array_equal(half[key],coarse[key])
        np.testing.assert_array_equal(half['seeds'],coarse['seeds'][:n])
        np.testing.assert_array_equal(half['bounds'],coarse['bounds'][:n])
        coarse['samples']=coarse['samples'][:n]
        limits=half['drive'][[0,-1]]
        change=crossing(half,*limits)[2]-crossing(coarse,*limits)[2]
        record(tag,'step shift','512-4096',change)
        d=joined(tag)
        for start in [512,1024,2048]:
            window=f'{start}-16384'
            t,v,w,a,b=dynamic(d,start)
            f,s,r=crossing(d,0.,2.,start,16384)
            record(tag,'threshold',window,r)
            record(tag,'decay at central drive',window,a[:,1])
            record(tag,'growth at central drive',window,b[:,1])
            # Secant approximation to d log(v)/dF in the linear response region.
            dv=(np.log(v[:,2])-np.log(v[:,0]))/(f[2]-f[0])
            assert (dv>0).all()
            record(tag,'response power',window,slope(np.log(t),np.log(dv)))
            if start==1024:
                result[tag+'root']=r
                print('fraction outside grid',np.mean((r[1:]<f[0])|(r[1:]>f[-1])))
        for i,g in enumerate(f):
            sub=select(d,g)
            c=collapse(sub)
            print('rms at',g,c['error'][0],c['theory'][0],c['static'][0], 'edge',c['edge'].mean())
            for key in ['z','zeta']:
                record(tag+' '+str(g),key,'512-16384',c[key])
                if i==1:
                    result[tag+key]=c[key]
            if i==1:
                record(tag,'spectral zeta (0.05, 0.5)','16384',roughness(sub)[:,-1])
                print('prediction',tag,transfer(sub))
    for k in ['root','z','zeta']:
        record('Gaussian minus uniform',k,'1024-16384' if k=='root' else '512-16384',result['g'+k]-result['u'+k])
    ext=joined('g',extended=True)
    for start in [512,1024,2048]:
        _,_,r=crossing(ext,0.,2.,start,16384)
        record('g extended','threshold',f'{start}-16384',r)
        if start==1024:
            print('extended outside grid',np.mean((r[1:]<.948)|(r[1:]>.957)))
            record('extended Gaussian minus uniform','threshold','1024-16384',r-result['uroot'])
    more=select(ext,.957)
    fit=collapse(more)
    for k in ['z','zeta']:
        record('g 0.957',k,'512-16384',fit[k])
    with (DATA/'sensitivity.csv').open('w',newline='') as fp:
        wr=csv.writer(fp)
        wr.writerow(['run','quantity','time','point','lo95','hi95'])
        wr.writerows(rows)


if __name__=='__main__':
    analyze()
