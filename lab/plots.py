from pathlib import Path
import numpy as np,matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as p
import csv
from matplotlib.patches import FancyBboxPatch
base=Path(__file__).resolve().parent
dest=base/'graphs'
dest.mkdir(exist_ok=True)
def load(name):return np.loadtxt(base/'results'/(name+'.csv'),delimiter=',',skiprows=1)
def rows(name):return list(csv.DictReader((base/'results'/(name+'.csv')).open(encoding='utf-8-sig')))
blue,green,red,gold='#183957','#087c76','#b54423','#956813'
p.rcParams.update({'font.family':['DejaVu Sans','Noto Sans CJK JP'],'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'text.color':blue,'axes.labelcolor':blue,'axes.titlecolor':blue,'axes.axisbelow':True,'axes.grid':True,'grid.alpha':.2,'legend.frameon':False,'legend.fontsize':8})
def fig(h=2.9):return p.subplots(figsize=(6.05,h),layout='constrained')
def save(f,n):
 f.savefig(dest/(n+'.png'),dpi=360,facecolor='white');p.close(f)
f,a=fig(3.6);a.axis('off');a.set(xlim=(0,6),ylim=(0,4))
for x,y,w,label in [(3,3.62,3.5,'中心力方程式與初始圓軌道'),(3,2.78,3.5,'解析解、收斂階數與守恆量檢查'),(3,1.94,3.5,'三維共轉大氣與 120 km 終止事件'),(1,1.1,1.88,'積分方法與步長'),(3,1.1,1.88,'大氣密度剖面'),(5,1.1,1.88,'初始高度與彈道係數'),(3,.24,4.4,'比較壽命與位置誤差、驗算阻力功、檢驗經驗公式')]:
 a.add_patch(FancyBboxPatch((x-w/2,y-.215),w,.43,boxstyle='round,pad=.018,rounding_size=.055',facecolor=blue if y>3 or y<.5 else '#edf5f5',edgecolor=blue,lw=.85));a.text(x,y,label,va='center',ha='center',color='white' if y>3 or y<.5 else blue,fontfamily='Noto Sans CJK JP',fontsize=9.5)
def arrow(x,y,X,Y):
 a.annotate('',xy=(X,Y),xytext=(x,y),arrowprops=dict(arrowstyle='-|>',color=green,lw=1.15,shrinkA=0,shrinkB=1))
for y in [3.62,2.78]:arrow(3,y-.24,3,y-.60)
for x in [1,3,5]:arrow(3,1.7,x,1.34);arrow(x,.86,3,.48)
save(f,'flow')
table=load('table')
f,a=fig(2.65)
for name,c,ls in [('Euler',red,'o-'),('RK2',gold,'s--'),('Verlet',green,'d:'),('RK4',blue,'^-')]:
 q=[r for r in rows('order') if r['method']==name];a.loglog([float(v['dt']) for v in q],[float(v['max_error_m']) for v in q],ls,color=c,label=name)
a.set(xlabel='時間步長 (s)',ylabel='一圈最大位置誤差 (m)');a.legend(ncol=2);save(f,'order')
f,a=fig(2.75)
for k,c,ls,label in [('constant',gold,':','固定密度'),('msis',green,'--','MSIS 平均剖面'),('table',blue,'-','分段指數')]:
 y=load(k);a.plot(y[:,0]/86400,y[:,7]/1e3,ls,color=c,label=label,lw=1.8)
a.set(xlabel='經過時間 (d)',ylabel='球面高度 (km)',xlim=(0,22),ylim=(115,255));a.legend();save(f,'model')
f,a=fig(2.55)
for k,c,ls in [('table',blue,'-'),('rk4_120',red,'--'),('rk4_30',green,':')]:
 y=load(k);a.plot(y[:,0]/86400,y[:,7]/1e3,ls,color=c,label='DOP853' if k=='table' else 'RK4 '+k[4:]+' s',lw=1.9)
a.axhline(250,c='grey',ls='-.',label='無阻力解析解');a.legend(loc='lower left');a.set(xlabel='經過時間 (d)',ylabel='球面高度 (km)',ylim=(114,259),xlim=(0,5.9));save(f,'height')
f,a=fig(2.5)
for b,c,m in zip([25,40,50,75,100],[red,gold,green,blue,'#684d8b'],'so^dP'):
 h,B,t,mask,pred,e=load('fit').T;s=B==b;a.plot(h[s],t[s],m+'-',color=c,label=str(b))
a.set(xlabel='初始高度 (km)',ylabel='到達 120 km 的時間 (d)');a.legend(ncol=3,title='B (kg/m²)',title_fontsize=8);save(f,'fit')
f,a=fig(2.45)
for name,c,m in [('constant',gold,'s:'),('msis',green,'o--'),('table',blue,'^-')]:
 sub=[r for r in rows('cross') if r['model']==name];a.loglog([float(i['dt']) for i in sub],[abs(float(i['pct'])) for i in sub],m,color=c,label={'constant':'固定密度','msis':'MSIS','table':'分段指數'}[name])
a.axhline(.1,color=red,ls='--',lw=1,label='0.1%');a.set(xlabel='RK4 時間步長 (s)',ylabel='壽命絕對相對誤差 (%)');a.set_xticks([15,30,60,120],['15','30','60','120']);a.xaxis.set_minor_formatter(mpl.ticker.NullFormatter());a.legend(ncol=2);save(f,'cross')

def globe(a,k,caption,tilt=.48,phi=.75):
 a.axis('off');a.set_aspect('equal');a.set(xlim=(-1.13,1.13),ylim=(-1.13,1.13))
 def project(x,y,z):
    u=x*np.cos(phi)-y*np.sin(phi);v=x*np.sin(phi)+y*np.cos(phi)
    return np.array([u,z*np.cos(tilt)+v*np.sin(tilt),v*np.cos(tilt)-z*np.sin(tilt)])
 a.add_patch(p.Circle((0,0),1,facecolor='#e2eef4',ec=blue,lw=.65))
 def grid(lon,lat):
    x,y,z=project(np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)+lon*0)
    a.plot(np.where(z>=0,x,np.nan),y,lw=.38,c='#90adc0')
 for lon in np.arange(0,360,30):grid(np.radians(lon),np.linspace(-1.57,1.57,120))
 for lat in np.arange(-75,90,15):grid(np.linspace(0,6.29,250),np.radians(lat))
 tr=table[max(0,k-45):k+1,1:4].T/6371000
 x,y,z=project(*tr)
 a.plot(x,y,ls=':',lw=.8,c=red)
 a.plot(np.where((z>=0)|(x*x+y*y>=1),x,np.nan),y,lw=1.7,c=red)
 a.plot(x[-1],y[-1],'o',ms=5,mec=red,mfc=red if z[-1]>0 else 'white')
 a.set_title(caption,fontsize=9,pad=0)
f,ax=p.subplots(1,3,figsize=(6.04,2.12),layout='constrained')
for a,k in zip(ax,[720,2880,len(table)-1]):globe(a,k,f'{table[k,0]/86400:.3f} d  /  {table[k,7]/1000:.1f} km')
save(f,'frames')
f=p.figure(figsize=(6,3.25),layout='constrained');a=f.add_subplot(111,projection='3d');x,y,z=table[:46,1:4].T/1e6
a.plot(x,y,z,c=red,lw=2.1,label='Orbit');a.plot(x,y,0*x,c=green,ls='--',label='Projection');a.plot([0,x[0]],[0,0],[0,0],color=blue)
for j in range(0,len(x),5):a.plot([x[j]]*2,[y[j]]*2,[z[j],0],c='#98acb7',lw=.65)
a.scatter([0],[0],[0],c=blue);a.set(xlabel='x (Mm)',ylabel='y (Mm)',zlabel='z (Mm)');a.set_box_aspect((1.4,1,1.15));a.view_init(21,-54);a.legend(loc='upper left',bbox_to_anchor=(1.03,.98));save(f,'orbit')
if (base/'results/timing.csv').exists():
 f,a=fig(2.9)
 for name,c,m in [('RK2',red,'o'),('Split-Verlet',gold,'s'),('RK4',blue,'^'),('RK45',green,'d'),('DOP853','#684d8b','P')]:
    q=[v for v in rows('timing') if v['method']==name]
    v=[]
    for d in set(i['setting'] for i in q):
        r=[i for i in q if i['setting']==d];v.append((np.median([float(i['time_s']) for i in r]),float(r[0]['position_m'])))
    a.semilogy(*zip(*sorted(v)),m,color=c,ms=6,label=name)
 a.set(xlabel='五次執行時間中位數 (s)',ylabel='24 h 末位置誤差 (m)');a.legend(ncol=3,loc='lower center',bbox_to_anchor=(.5,1));save(f,'speed')
