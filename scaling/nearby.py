"""Near-threshold force sensitivity of the power laws."""
import numpy as np
from .estimate import crossing,collapse,ci,select,dynamic
from .compare import joined
from .plot import pair,hues,laws,label,save,INK


def make():
    fig,(a,b)=pair()
    for i,tag in enumerate(['u','g']):
        d=joined(tag,extended=True)
        f,s,r=crossing(d,0.,2.,1024,16384)
        x=(f-r[0])*1000
        alpha=dynamic(d,start=512)[3]
        zetas=np.stack([collapse(select(d,g))['zeta'] for g in f],axis=1)
        for ax,samples in [(a,alpha),(b,zetas)]:
            center,l,u=ci(samples)
            ax.errorbar(x,center,yerr=[center-l,u-center],color=hues[i],lw=1.4,
                        marker=['o','s'][i],ms=4,capsize=2,label=laws[i])
    for ax,val in [(a,.128),(b,1.25)]:
        ax.axhline(val,color=INK,lw=.8,ls='--')
        ax.axvline(0,color='#9bafc0',lw=.8,ls=':')
        ax.set_xlabel(r'Drive offset, $10^3(F-F_*)$')
        ax.set_xticks(np.arange(-6,6,2))
    a.set_ylabel(r'Effective velocity decay, $\delta$')
    b.set_ylabel(r'Collapse estimate, $\zeta$')
    a.legend(loc='upper right')
    label(a,'a   Decay at neighbouring forces')
    label(b,'b   Roughness from six times')
    save(fig,'09_nearby')


def synthesis():
    """Short-report panel. Use a single pair of reference exponents without fitting."""
    fig,(a,b)=pair()
    a.axhline(0,color=INK,lw=.8,ls='--')
    for i,tag in enumerate(['u','g']):
        d=joined(tag,extended=True)
        f,s,r=crossing(d,0.,2.,1024,16384)
        y,lo,hi=ci(s)
        root,l,u=ci(r)
        color=hues[i]
        a.axvspan(l,u,alpha=.16,color=color,lw=0)
        a.plot(f,np.polyval(np.polyfit(f,y,1),f),color=color,lw=1.3)
        a.errorbar(f,y,yerr=[y-lo,hi-y],color=color,fmt=['o','s'][i],ms=4,capsize=2,lw=1)
        a.text([.06,.94][i],[.07,.92][i],laws[i]+rf'  $F_*={root:.4f}$',color=color,
               va='center',ha=['left','right'][i],transform=a.transAxes,fontsize=9)
        drive=f[np.argmin(abs(f-root))]
        data=select(d,drive)
        q=data['q']
        for j,(t,y) in enumerate(zip(d['times'][-6:],data['spectra'][:,0,-6:].mean(0))):
            k=q*(t/2048)**(1/1.433)
            mask=(k>.004)&(k<.32)&(q<.88)
            b.loglog(k[mask],(q**3.5*y)[mask],color=color,lw=1.1,alpha=.85,
                     ls=['-','--'][i],label=f'{laws[i]}  {drive:.3f}' if j==0 else None)
    a.set(xlim=(.886,.964),ylim=(-.24,.24),xticks=[.89,.91,.93,.95],
          xlabel='Driving force, $F$',ylabel=r'Log slope of $W/(t\,v_t)$')
    b.set(xlabel=r'Scaled wavenumber, $q\,(t/2048)^{1/1.433}$',ylabel=r'$q^{3.5}\,S(q,t)$',
          ylim=(.003,2.4))
    b.legend(loc='lower right',fontsize=8)
    label(a,'a   Two depinning thresholds')
    label(b,'b   Same rescaling for both media')
    save(fig,'10_summary')


if __name__=='__main__':
    make()
    synthesis()
