"""Vector and raster figures. All values are derived from archived ensembles."""
from pathlib import Path
import numpy as np
from matplotlib.lines import Line2D
from relaxation.style import plt, INK, COLORS, label
from .estimate import read,ci,roughness,collapse,crossing,dynamic

OUT=Path('figures02')
OUT.mkdir(exist_ok=True)
hues=['#2458a4','#ce572b']
laws=['Uniform','Gaussian']
tcolors=['#263d85','#317aba','#06998d','#93a526','#e09228','#bd4237']
names=['ularge','glarge']


def save(fig,key):
    for suffix in ('png','svg','pdf'):
        fig.savefig(OUT/(key+'.'+suffix),dpi=270,bbox_inches='tight',pad_inches=.11)
    plt.close(fig)


def pair():
    fig,ax=plt.subplots(1,2,figsize=(8.55,3.55))
    fig.subplots_adjust(left=.085,right=.98,bottom=.18,top=.81,wspace=.31)
    return fig,ax


def thresholds():
    fig,axes=pair()
    for i,(tag,ax,limits) in enumerate(zip(['u','g'],axes,[(.886,.902),(.940,.956)])):
        d=read(tag+'grid')
        f,s,r=crossing(d,*limits)
        m,l,u=ci(r)
        y,lo,hi=ci(s)
        c=hues[i]
        ax.axhline(0,color='#687e90',ls='--',lw=.8)
        ax.axvspan(l,u,color=c,alpha=.12,lw=0)
        ax.plot(f,np.polyval(np.polyfit(f,s[0],1),f),color=c,lw=1.6)
        ax.errorbar(f,y,yerr=[y-lo,hi-y],color=INK,fmt='o',ms=4,capsize=2,lw=1.05)
        ax.set(xticks=f,xticklabels=[f'{g:.3f}' for g in f],xlabel='Driving force, $F$',
               ylim=(-.285,.31),ylabel='Log slope of the scaled width ratio' if i==0 else '')
        ax.text(.955,.93,rf'$F_*={m:.4f}$',color=c,ha='right',va='top',transform=ax.transAxes,fontsize=11)
        label(ax,('a   ' if not i else 'b   ')+laws[i]+' force knots')
    save(fig,'05_disorder')


def spectra():
    fig,ax=plt.subplots(2,2,figsize=(8.5,6.1),sharex='col',sharey='col')
    fig.subplots_adjust(bottom=.13,top=.855,left=.09,right=.98,hspace=.33,wspace=.29)
    for i,name in enumerate(names):
        d=read(name)
        a,b=ax[i]
        fit=collapse(d,reps=0)
        z,zeta=fit['z'][0],fit['zeta'][0]
        q=d['q']
        times=d['times'][-6:]
        s=d['spectra'][:,0,-6:].mean(0)
        for t,y,c in zip(times,s,tcolors):
            k=q*(t/2048)**(1/z)
            mask=(q<.52)&(q>=.001)
            a.loglog(q[mask],y[mask],color=c,lw=1.25)
            show=(k>.003)&(k<.32)&(q<.88)
            b.loglog(k[show],(q**(1+2*zeta)*y)[show],color=c,lw=1.15)
        for edge in (.006,.16):
            b.axvline(edge,ls=':',color=INK,lw=.8)
        b.set(xlim=(.003,.32),ylim=(.00085,2.1))
        a.set(ylabel=r'$S(q,t)$')
        b.set(ylabel=r'$q^{1+2\zeta}\, S(q,t)$')
        if i==1:
            a.set_xlabel(r'Wavenumber, $q$')
            b.set_xlabel(r'Scaled wavenumber, $q\,(t/2048)^{1/z}$')
        label(a,('a' if not i else 'c')+f'   {laws[i]}  ·  $F={d["drive"][0]:.3f}$')
        label(b,('b' if not i else 'd')+rf'   Collapse  ·  $z={z:.2f}$, $\zeta={zeta:.2f}$')
    keys=[Line2D([],[],color=c,lw=2,label=f'{int(t):,}') for t,c in zip(times,tcolors)]
    fig.legend(handles=keys,loc='upper center',ncol=6,bbox_to_anchor=(.52,.991),
               title='Observation time',title_fontsize=9,fontsize=8.5)
    save(fig,'06_collapse')


def exponents():
    fig,(a,b)=pair()
    for i,name in enumerate(names):
        d=read(name)
        t,v,w,decay,growth=dynamic(d)
        mark=['o','s'][i]
        c=hues[i]
        e=roughness(d)[:,-6:]
        y,lo,hi=ci(e)
        a.plot(t,y,marker=mark,color=c,ms=4,label=laws[i])
        a.fill_between(t,lo,hi,color=c,alpha=.14,lw=0)
        y,lo,hi=ci(v[:,0,:])
        b.fill_between(t,lo,hi,color=c,alpha=.14,lw=0)
        b.plot(t,y,marker=mark,color=c,ms=4,label=laws[i])
    a.axhline(1.25,ls='--',color=INK,lw=1)
    a.text(540,1.255,'Reference  1.25',fontsize=8)
    a.set(ylabel=r'Spectral estimate, $\zeta_{\rm eff}$',ylim=(1.07,1.27))
    b.set(ylabel='Mean speed over $[t/2,t]$',yscale='log')
    b.set_yticks([.10,.12,.14,.16,.18,.20,.24,.28,.32],['0.10','0.12','0.14','0.16','0.18','0.20','0.24','0.28','0.32'])
    for x in (a,b):
        x.set_xscale('log',base=2)
        x.set_xticks(t,[str(int(val)) for val in t])
        x.minorticks_off()
        x.tick_params(axis='x',labelsize=8)
        x.set_xlabel('Observation time, $t$')
    a.legend(loc='lower right')
    b.legend(loc='upper right')
    label(a,'a   Roughness at fixed wavelengths')
    label(b,'b   Relaxation near each threshold')
    save(fig,'07_relaxation')



def response():
    from .compare import joined
    from .estimate import slope
    fig,(a,b)=pair()
    for i,tag in enumerate(('u','g')):
        d=joined(tag)
        t,v,w,alpha,beta=dynamic(d)
        f=d['drive']
        c=hues[i]
        # Distinguish the three forces using the same marker for each distribution.
        for j,g in enumerate(f):
            v0=v[0,j]
            a.plot(t,w[0,j]/(t*v0),ls=['--','-',':'][j],marker=['o','s'][i],
                   color=c,lw=1.5,ms=3.0,label=f'{g:.3f}')
        y,lo,hi=ci((np.log(v[:,2])-np.log(v[:,0]))/(f[2]-f[0]))
        b.plot(t,y,marker=['o','s'][i],color=c,ms=4,label=laws[i])
        b.fill_between(t,lo,hi,color=c,alpha=.14,lw=0)
    a.legend(loc='upper left',ncol=2,columnspacing=.8,fontsize=7.4,handlelength=1.6)
    b.legend(loc='upper left')
    for axis in [a,b]:
        axis.set_xscale('log',base=2)
        axis.set_xticks(t,[str(int(val)) for val in t])
        axis.tick_params(axis='x',labelsize=8)
        axis.set_xlabel('Observation time, $t$')
    a.set_ylabel(r'$W(t)/(t\,v_{[t/2,t]})$')
    b.set_yscale('log')
    b.set_ylabel(r'Force sensitivity, $\Delta\ln v\,/\,\Delta F$')
    y0,y1=b.get_ylim()
    ticks=[v for v in [10,15,20,30,40,60,80,100,150,200,300] if y0<v<y1]
    b.set_yticks(ticks,[str(v) for v in ticks])
    b.minorticks_off()
    label(a,'a   Small changes in driving force')
    label(b,'b   Amplification over time')
    save(fig,'08_response')


if __name__=='__main__':
    thresholds()
    spectra()
    exponents()
    response()
