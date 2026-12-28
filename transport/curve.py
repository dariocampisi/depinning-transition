"""Finite-window velocities. Bootstrap the landscapes, preserving time and force pairs."""
import csv
import numpy as np
from relaxation.style import plt, COLORS, INK
from relaxation.analysis import ci
from scaling.estimate import resample
from .scan import ROOT, TIMES, F, CHECK, STEP

WINDOWS = [(256,512),(512,1024),(1024,2048),(2048,3072),(3072,4096),(2048,4096)]
LAWS = ['uniform','gaussian']


def analyze(law,n):
    with np.load(ROOT/f'{law}{n}.npz') as raw:
        assert raw['law']==law and raw['n']==n and raw['dt']==STEP
        h,t,f = raw['height'],raw['times'],raw['drive']
        np.testing.assert_array_equal(t,TIMES)
        np.testing.assert_array_equal(f,F if n==1024 else CHECK)
        assert h.shape==(16,len(f),len(t)) and np.isfinite(h).all()
        assert len(np.unique(raw['seeds']))==16
        assert np.diff(h,axis=1).min()>=-1e-10
        vel = np.stack([(h[:,:,list(t).index(b)]-h[:,:,list(t).index(a)])/(b-a)
                        for a,b in WINDOWS],axis=-1)
        np.testing.assert_allclose(vel[:,:,-1],vel[:,:,-3:-1].mean(-1),atol=1.e-14)
        return f,resample(vel,int(raw['seeds'][0]),5000)


def make():
    fig,ax=plt.subplots(figsize=(6.55,3.8))
    rows=[]
    for i,law in enumerate(LAWS):
        c=COLORS[2*i]
        mark=['o','s'][i]
        f,v=analyze(law,1024)
        g,w=analyze(law,2048)
        for n,forces,values in [(1024,f,v),(2048,g,w)]:
            for j,(start,end) in enumerate(WINDOWS+[(None,None)]):
                obs=values[:,:,j] if start else values[:,:,-1]-values[:,:,2]
                for x,y,l,u in zip(forces,*ci(obs)):
                    rows.append([law,n,x,'velocity' if start else 'late_minus_previous',start,end,y,l,u])
        delta=w[:,:,-1]-v[:,np.searchsorted(f,g),-1]
        for x,y,l,u in zip(g,*ci(delta)):
            rows.append([law,'2048-1024',x,'size_difference',2048,4096,y,l,u])
        y,l,u=ci(v[:,:,-1])
        ax.errorbar(f,y,yerr=[y-l,u-y],color=c,marker=mark,ms=4.2,lw=1.65,
                    elinewidth=1,capsize=2,label=law.capitalize(),zorder=4-i)
        for x in [.86,.92,1.05]:
            print(law,x,'windows',v[0,list(f).index(x)].round(5))
        print(law,'size effects',np.array(ci(delta)).T.round(5))
    for x,c in zip([.89553,.95337],[COLORS[0],COLORS[2]]):
        ax.axvline(x,color=c,ls='--',lw=1,alpha=.76)
        left = x<.92
        ax.text(x+(-.006 if left else .006),.83,rf'$F_*={x:.4f}$',
                ha='right' if left else 'left',va='center',color=c,fontsize=9)
    ax.set(xlim=(.69,1.21),ylim=(-.024,.88),xlabel='Driving force, $F$',
           ylabel=r'Mean velocity, $\bar{v}$',xticks=np.arange(.7,1.201,.05))
    ax.set_yticks(np.arange(0,.81,.2))
    ax.legend(loc='upper left',fontsize=9)
    fig.tight_layout()
    for ext in ['png','pdf','svg']:
        fig.savefig(ROOT/('11_force_velocity.'+ext),dpi=270,bbox_inches='tight',pad_inches=.08)
    plt.close(fig)
    with (ROOT/'velocity.csv').open('w',newline='') as fp:
        wr=csv.writer(fp,lineterminator='\n')
        wr.writerow(['law','sites','drive','quantity','start','end','mean','lo95','hi95'])
        wr.writerows(rows)


if __name__=='__main__':
    make()
