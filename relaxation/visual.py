"""Single-landscape figure and a silent movie built from the same saved profiles."""
import subprocess
import numpy as np
from matplotlib.lines import Line2D
from .style import plt, save, OUT, DATA, INK, COLORS, label

def make(movie=True):
    d=np.load(DATA/'profiles.npz')
    t,h,F=d['times'],d['heights'],d['drive']
    n=h.shape[-1]
    fig,ax=plt.subplots(1,2,figsize=(8,3.55),gridspec_kw={'width_ratios':[1.18,1]})
    fig.subplots_adjust(left=.085,right=.98,bottom=.18,top=.81,wspace=.31)
    legend=[]
    for j,(g,col) in enumerate(zip(F,COLORS)):
        for k in (64,128,192,256):
            ax[0].plot(h[j,k],color=col,lw=1.1 if k==256 else .68,alpha=1 if k==256 else .32)
        ax[1].plot(t,h[j].mean(1),color=col,lw=1.75)
        legend.append(Line2D([],[],color=col,lw=2,label=f'$F={g:.2f}$'))
    ax[0].set(xlabel='Position along the line, $x$',ylabel='Height, $h$',xlim=(0,n-1),xticks=[0,32,64,96,127],ylim=(-4,80))
    ax[1].set(xlabel='Time, $t$',ylabel=r'Mean height, $\bar h$',xlim=(0,128),xticks=[0,32,64,96,128],ylim=(-4,80))
    for a,title in zip(ax,['a   Interface profiles','b   Centre of mass']):
        label(a,title)
    ax[1].legend(handles=legend,loc='upper left',frameon=False)
    save(fig,'01_motion')
    if not movie:
        return
    fig,ax=plt.subplots(1,2,figsize=(10,5),dpi=140,gridspec_kw={'width_ratios':[1.18,1]})
    fig.subplots_adjust(left=.08,right=.975,bottom=.19,top=.77,wspace=.25)
    fig.text(.08,.897,'One frozen landscape, three driving forces',fontsize=17,weight='bold')
    fig.text(.08,.83,'128 sites   /   flat initial line   /   zero temperature',fontsize=10,color='#536980')
    clock=fig.text(.965,.885,'',ha='right',fontsize=13,weight='bold')
    ax[0].set(xlabel='Position along the line, $x$',ylabel='Height, $h$',xlim=(0,127),xticks=[0,32,64,96,127],ylim=(-4,80))
    ax[1].set(xlabel='Time, $t$',ylabel=r'Mean height, $\bar h$',xlim=(0,128),xticks=[0,32,64,96,128],ylim=(-4,80))
    ax[1].legend(handles=legend,loc='upper left',frameon=False,fontsize=10)
    lines=[ax[0].plot([],[],color=c,lw=1.65)[0] for c in COLORS]
    curves=[ax[1].plot([],[],color=c,lw=2)[0] for c in COLORS]
    dots=[ax[1].plot([],[],marker='o',ms=5,color=c)[0] for c in COLORS]
    heights=h.mean(2)
    width,height=fig.canvas.get_width_height()
    cmd=['ffmpeg','-loglevel','error','-y','-f','rawvideo','-pix_fmt','rgba',
         '-s',f'{width}x{height}','-r','20','-i','-','-vcodec','libx264','-threads','3',
         '-crf','17','-pix_fmt','yuv420p','-movflags','+faststart',str(OUT/'motion.mp4')]
    with subprocess.Popen(cmd,stdin=subprocess.PIPE) as proc:
        for i in range(len(t)):
            clock.set_text(f't = {t[i]:5.1f}')
            for j in range(3):
                lines[j].set_data(np.arange(n),h[j,i])
                curves[j].set_data(t[:i+1],heights[j,:i+1])
                dots[j].set_data([t[i]],[heights[j,i]])
            fig.canvas.draw()
            proc.stdin.write(fig.canvas.buffer_rgba())
        proc.stdin.close()
        if proc.wait():
            raise RuntimeError('ffmpeg failed')
    plt.close(fig)


if __name__=='__main__':
    make()
