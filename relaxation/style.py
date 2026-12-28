from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
DATA,OUT=Path('results'),Path('figures')
OUT.mkdir(exist_ok=True)
INK='#152d44'
COLORS=['#2757a3','#078579','#cc512b']
plt.rcParams.update({'font.size':9,'axes.labelsize':10,'axes.labelcolor':INK,
 'axes.spines.right':False,'axes.spines.top':False,'text.color':INK,
 'axes.edgecolor':'#8494a2','axes.linewidth':.7,'axes.grid':True,'grid.alpha':.23,
 'grid.color':'#95acbd','grid.linewidth':.6,'axes.axisbelow':True,
 'xtick.color':INK,'ytick.color':INK,'xtick.labelsize':8.5,'ytick.labelsize':8.5,
 'legend.fontsize':8,'legend.frameon':False,'pdf.fonttype':42,'svg.fonttype':'none',
 'svg.hashsalt':'anp','mathtext.fontset':'dejavusans'})
def label(ax,title):
    ax.set_title(title,loc='left',pad=11,weight='bold',fontsize=11)
def save(fig,name):
    for ext in ('pdf','svg','png'):
        fig.savefig(OUT/(name+'.'+ext),dpi=240,bbox_inches='tight',pad_inches=.09)
    plt.close(fig)
