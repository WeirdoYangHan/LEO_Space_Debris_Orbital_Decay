from model import *
from orbit_lab import plt
import csv
load=lambda n:np.loadtxt(OUT/(n+'.csv'),delimiter=',',skiprows=1)
def plot(fig,n):
    for ax in fig.axes:
        if ax.get_xlabel():ax.grid(alpha=.18)
        ax.spines[['right','top']].set_visible(False)
    fig.savefig(OUT/(n+'.png'),dpi=180)
def pair():
    return plt.subplots(1,2,figsize=(9.6,3.65),layout='constrained')
blue,green,red='#1e4868','#148678','#cc5734'
f,(a,b)=pair()
for n,c,l in zip(['table','msis','constant'],[blue,green,red],['Piecewise','MSIS profile','Constant']):
    y=load(n)
    a.semilogx(y[:,8],y[:,7]/1000,color=c,lw=2,label=l)
    b.plot(y[:,0]/DAY,y[:,7]/1000,color=c,lw=2,label=l)
    print(n,[(x,y[np.where(y[:,7]<x*1000)[0][0],0]/DAY) for x in [200,150]])
a.set(xlabel='Density (kg/m³)',ylabel='Altitude (km)')
a.legend(fontsize=9)
b.set(xlabel='Elapsed time (days)',ylabel='Altitude (km)')
b.legend(fontsize=9)
plot(f,'profiles')
f,(a,b)=pair()
for n,c in zip(['table','rk4_120','rk4_60','rk4_30'],[blue,red,green,'#ce933d']):
    y=load(n)
    a.plot(y[:,0]/DAY,y[:,7]/1000,color=c,lw=2 if n=='table' else 1.2,ls='--' if n=='rk4_30' else '-',label='DOP853' if n=='table' else 'RK4 '+n[4:]+' s')
a.set(xlabel='Elapsed time (days)',ylabel='Altitude (km)')
a.legend(fontsize=9)
rows=list(csv.DictReader((OUT/'cross.csv').open(encoding='utf-8-sig')))
for name,c in zip(['table','msis','constant'],[blue,green,red]):
    sub=[r for r in rows if r['model']==name]
    b.semilogy([int(x['dt']) for x in sub],[abs(float(x['pct'])) for x in sub],'o-',label=name,color=c)
b.axhline(.1,color='#525661',ls=':',label='0.1% target')
b.legend(fontsize=9)
b.set(xticks=[15,30,60,120],xlabel='RK4 step (s)',ylabel='Absolute lifetime error (%)')
plot(f,'cross')
f,(a,b)=pair()
h,B,t,test,p,e=load('fit').T
im=a.imshow(t.reshape(6,5),cmap='Blues',aspect='auto')
for i,row in enumerate(t.reshape(6,5)):
    for j,v in enumerate(row):
        a.text(j,i,f'{v:.2f}',ha='center',va='center',color='white' if v>5.5 else blue)
a.set(xticks=range(5),xticklabels=[25,40,50,75,100],yticks=range(6),yticklabels=[200,210,220,230,240,250],xlabel='B (kg/m²)',ylabel='Initial altitude (km)',title='Days to 120 km')
for level,c in [(210,blue),(240,red)]:
    k=h==level
    b.plot(B[k],e[k],'o-',label=f'{level} km',color=c)
b.axhline(0,ls=':',color='grey')
b.legend()
b.set(xlabel='B (kg/m²)',ylabel='Signed error (%)',title='Held-out altitudes')
plot(f,'regression')
