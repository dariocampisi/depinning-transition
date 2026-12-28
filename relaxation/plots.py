"""Regenerate report panels in PDF, SVG and PNG from saved samples."""
from matplotlib.ticker import ScalarFormatter
import numpy as np
from .analysis import blocks, load, weights, ci, indicators, spectral
from .style import plt, save, label, COLORS, INK

blue,teal,red=COLORS
palette=['#2757a3','#4788bd','#078579','#cd8b12','#cc512b','#7c3d6c']


def pair():
    fig,ax=plt.subplots(1,2,figsize=(8,3.55))
    fig.subplots_adjust(left=.085,right=.98,bottom=.18,top=.81,wspace=.31)
    return fig,ax


def transport():
    fig,(ax,bx)=pair()
    d=load('wide')
    t,v,w2=blocks(d)
    f=d['drive']
    for i,c in zip([0,2,3],['#8192ab',teal,blue]):
        y,l,h=ci(weights(len(v))@v[:,:,i])
        ax.errorbar(f,y,yerr=[y-l,h-y],fmt='o-',ms=3.3,capsize=2,color=c,
                    label=f'{t[i]/2:g}–{t[i]:g}',lw=1.35)
    ax.legend(loc='upper left',title='Time interval',title_fontsize=8)
    ax.set(xlabel='Driving force, $F$',ylabel='Mean speed',ylim=(-.013,.51),xlim=(.59,1.015))
    label(ax,'a   Force response at $L=1024$')
    for name,color,marker in [('small',red,'s'),('wide',blue,'o')]:
        d=load(name)
        r=d['samples'][:,:,-1,4]
        n=len(r)
        p=(r<1.e-7).mean(0)
        z=1.96
        a=(p+z*z/(2*n))/(1+z*z/n)
        b=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/(1+z*z/n)
        bx.errorbar(f,p,yerr=[np.maximum(0,p-a+b),np.maximum(0,a+b-p)],capsize=2,
                    marker=marker,color=color,ms=3.6,lw=1.3,label=f'$L={int(d["n"])}$')
    bx.set(xlabel='Driving force, $F$',ylabel='Fraction at rest',ylim=(-.045,1.05),xlim=(.745,.955),xticks=[.76,.8,.84,.88,.92,.95])
    bx.legend(loc='upper right',fontsize=8,handlelength=1.3,frameon=True,framealpha=.95,edgecolor='none')
    label(bx,'b   Arrest at $t=1024$')
    save(fig,'02_transport')


def critical():
    fig,(ax,bx)=pair()
    d=load('long')
    t,v,w2=blocks(d)
    f,decay,growth,drift,root=indicators(d)
    for i in range(len(f)):
        y,l,h=ci(weights(len(v))@v[:,i,:])
        ax.errorbar(t,y,yerr=[y-l,h-y],color=palette[i],fmt='o-',ms=3.3,
                    capsize=2,lw=1.3,label=f'{f[i]:.4f}')
    ax.set(xscale='log',yscale='log',xlabel='Window end, $t$',ylabel=r'Mean speed over $[t/2,t]$',
           xlim=(910,9300))
    ax.set_xticks(t,[str(int(i)) for i in t])
    ax.set_yticks([.08,.1,.12,.15,.18,.21],[.08,.1,.12,.15,.18,.21])
    ax.minorticks_off()
    ax.legend(loc='lower left',ncol=2,columnspacing=.8,fontsize=7.6,handlelength=1.4)
    label(ax,'a   Relaxation at $L=4096$')
    x,y,z=ci(root)
    bx.axvspan(y,z,color=teal,alpha=.12)
    bx.axhline(0,color='#768697',lw=.8,ls='--')
    bx.plot(f,np.polyval(np.polyfit(f,drift[0],1),f),color=teal,lw=1.5)
    vals,low,high=ci(drift)
    bx.errorbar(f,vals,yerr=[vals-low,high-vals],fmt='o',ms=4,capsize=3,color=INK,lw=1.2)
    bx.set(xlabel='Driving force, $F$',ylabel=r'Logarithmic slope of $W/(t\,v_{[t/2,t]})$',
           xticks=[.888,.891,.894,.897,.9])
    bx.text(.96,.93,rf'$F_*={x:.4f}$',ha='right',va='top',transform=bx.transAxes,color=teal,weight='bold')
    label(bx,'b   Where the ratio stops drifting')
    save(fig,'03_threshold')


def geometry():
    d=load('geometry')
    fig,(ax,bx)=pair()
    q=d['q']
    g=.895
    S=d['spectra'][:,list(d['drive']).index(g)].mean(0)
    sel=(q>=.05)&(q<=.5)
    zeta=spectral(d,g,.05,.5)[0]
    ax.axvspan(.05,.5,color='#5d7591',alpha=.11)
    for i,c in zip([0,2,4,6,7],[blue,'#4e9bb8',teal,'#d59a3d',red]):
        ax.loglog(q,S[i],color=c,lw=1.25,label=f'{int(d["times"][i])}')
    anchor=np.exp(np.mean(np.log(S[-1,sel])+(1+2*zeta)*np.log(q[sel])))
    ax.plot(q[sel],anchor*q[sel]**(-1-2*zeta),ls='--',color=INK,lw=1.5)
    ax.set(xlabel='Wavenumber, $q$',ylabel='Structure factor, $S(q,t)$')
    ax.legend(title='Time',title_fontsize=8,loc='lower left',ncol=2,fontsize=7.5,columnspacing=.8,handlelength=1.45)
    label(ax,'a   Spectrum at $F=0.895$')
    for i,c in zip(range(4),[blue,teal,'#cc8416',red]):
        z=d['spectra'][:,i]
        x=np.log(q[sel])
        slopes=-np.polyfit(x,np.log(z.mean(0)[:,sel].T),1)[0]
        bx.semilogx(d['times'][3:],(slopes[3:]-1)/2,'o-',color=c,ms=3.5,lw=1.3,label=f'{d["drive"][i]:.3f}')
    bx.set_xticks(d['times'][3:],[str(int(t)) for t in d['times'][3:]])
    bx.axhline(1.25,color=INK,lw=.9,ls='--')
    bx.text(270,1.26,r'Reference $\zeta=1.25$',fontsize=8)
    bx.set(xlabel='Time, $t$',ylabel=r'Effective roughness exponent, $\zeta_{\rm eff}$',ylim=(1.03,1.29))
    bx.legend(loc='lower right',ncol=2,title='Driving force',title_fontsize=8)
    label(bx,'b   Dependence on observation time')
    save(fig,'04_roughness')


if __name__=='__main__':
    transport()
    critical()
    geometry()
