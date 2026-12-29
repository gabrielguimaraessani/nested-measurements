"""Rebuild the two publication figures from the archived CSV files only."""
from pathlib import Path
from fractions import Fraction as Q
import csv
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.ticker import PercentFormatter
base=Path(__file__).resolve().parent
plt.switch_backend('Agg')
plt.rcParams.update({'font.size':10,'axes.labelsize':10,'font.family':'DejaVu Sans',
    'text.color':'#0F2940','axes.labelcolor':'#294D5F','axes.edgecolor':'#99A9B2',
    'xtick.color':'#294D5F','ytick.color':'#294D5F','axes.titlelocation':'left',
    'axes.titlesize':11,'axes.titleweight':'bold','axes.titlepad':11,'axes.spines.top':False,
    'axes.spines.right':False,'legend.frameon':False,'pdf.fonttype':42})
navy,teal,gold,gray='#0F2940','#007B72','#B84316','#486878'
def prep():
    fig, ax=plt.subplots(1,2,figsize=(10.45,3.45))
    fig.subplots_adjust(left=.067,right=.976,bottom=.185,top=.84,wspace=.32)
    for a in ax:
        a.set_axisbelow(True)
        a.grid(axis='y',color='#DBE4E8',linewidth=.8)
        a.tick_params(length=2)
    return fig,ax
def save(fig,name):
    fig.savefig(base/'figures'/f'{name}.pdf',bbox_inches='tight',pad_inches=.04,metadata={'CreationDate':None,'ModDate':None})
    plt.close(fig)
def read(name):
    with (base/'results'/f'{name}.csv').open() as f:return list(csv.DictReader(f))
t=read('sharp')
v=[float(Q(x['root_upper'])) for x in t]
fig,(a,b)=prep()
d=np.arange(1,17)
a.set_title('A    Worst factor by dimension')
a.plot(d,np.repeat(v[:8],2),color=teal,marker='o',ms=4.4,linewidth=2)
a.axhline(2,color=gray,lw=1,linestyle='--')
a.set(xlabel='Dimension  $d$',ylabel='Worst relative factor',xticks=[1,2,4,6,8,10,12,14,16],ylim=(.91,2.07))
a.annotate('1.61803',xy=(4,v[1]),xytext=(6.5,1.43),arrowprops=dict(arrowstyle='-',color=navy),weight='bold')
a.text(12.7,1.83,'Limit  2',color=gray)
b.set_title('B    The gap to two')
n=np.arange(1,13)
b.plot(n,(2-np.array(v[:12]))*2**n,color=gold,marker='o',ms=4.4,linewidth=2)
b.axhline(1,color=gray,lw=1,linestyle='--')
b.set(xlabel='Half-dimension index  $n$',ylabel='Scaled gap  $2^n(2-C_n)$',xticks=[1,2,4,6,8,10,12],ylim=(.93,2.07))
b.text(8.3,1.15,'Limit  1',color=gray)
save(fig,'factor')
fig,(a,b)=prep()
x=np.linspace(1.456,1.493,201); r=(1+np.sqrt(513))/16
a.set_title('A    A shared vector constrains two budgets')
a.plot(x,6*(3-2*x)/(2*x-.5),color=gold,label='Budget 1  /  lower bound',lw=2)
a.plot(x,(x-1)/(1.5*(1.5+x)),color=teal,label='Budget 3  /  upper bound',lw=2)
a.scatter([r],[(r-1)/(1.5*(1.5+r))],color=navy,zorder=5,s=35)
a.axvline(r,color=gray,lw=1,ls='--')
a.set(xlabel='Proposed ratio',ylabel='Negative / positive mass',xticks=[1.46,1.47,1.48,1.49],ylim=(0,.29),xlim=(1.456,1.493))
a.legend(loc='upper right',fontsize=9,frameon=True,facecolor='white',framealpha=1,edgecolor='none')
a.text(r-.001,.025,'1.47809',ha='right',color=navy,weight='bold')
prem=np.array([float(Q(x['upper']))-1 for x in read('paths')])
print(len(prem),min(prem),np.median(prem),max(prem))
b.set_title('B    Projection reuse on 478 spectra')
b.hist(prem,bins=np.arange(0,.45,.02),color=teal,edgecolor='white')
b.axvline(np.median(prem),color=gold,lw=1.5,ls='--')
b.text(.16,.84*b.get_ylim()[1],'Median  9.67%',weight='bold',color=gold)
b.set(xlabel='Excess over an independent budget',ylabel='Selected spectra',xlim=(0,.43))
b.xaxis.set_major_formatter(PercentFormatter(1,decimals=0))
save(fig,'rotation')
