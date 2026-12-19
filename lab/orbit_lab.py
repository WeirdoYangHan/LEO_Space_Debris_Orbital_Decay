from pathlib import Path
from math import pi, sqrt, hypot
from time import perf_counter
import csv
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

R, MU = 6371000., 3.986004418e14
OUT = Path(__file__).resolve().parent/'results'
OUT.mkdir(exist_ok=True)


H = np.array([120,130,140,150,180,200,250,300,350,400])*1000.
LOG = np.log([2.438e-8,8.484e-9,3.845e-9,2.070e-9,5.464e-10,
              2.789e-10,7.248e-11,2.418e-11,9.518e-12,3.725e-12])

def initial(km):
    r=R+1000*km
    return np.array([r,0.,0.,sqrt(MU/r)])

def dynamics(B,scale):

    def f(t,y):
        x,z,u,w=y
        r=hypot(x,z)
        k=MU/r**3
        d=0.
        if scale:
            rho=scale*np.exp(np.interp(r-R,H,LOG))
            d=rho*hypot(u,w)/(2*B)
        return np.array([u,w,-k*x-d*u,-k*z-d*w])
    return f

def stop(t,y):
    return hypot(*y[:2])-R-120000
stop.terminal=True
stop.direction=-1

def reference(y,B,scale,end,strict=False,method='DOP853',tol=None):
    return solve_ivp(dynamics(B,scale),(0,end),y,method=method,
        rtol=tol or (1e-12 if strict else 1e-10),
        atol=np.array([1e-6,1e-6,1e-9,1e-9])*(0.01 if strict else 1),
        max_step=30 if strict else 90,events=stop,dense_output=True)

def fixed(f,y,dt,end,name):

    n=round(end/dt)
    assert n*dt==end
    a=np.empty((n+1,4))
    a[0]=y
    for i in range(n):
        t=i*dt
        k1=f(t,y)
        if name=='Euler':
            y=y+dt*k1
        else:
            k2=f(t+dt/2,y+dt*k1/2)
            if name=='RK2':
                y=y+dt*k2
            else:
                k3=f(t+dt/2,y+dt*k2/2)
                k4=f(t+dt,y+dt*k3)
                y=y+dt*(k1+2*k2+2*k3+k4)/6
        a[i+1]=y
        if stop(t+dt,y)<=0:
            raise ValueError('提前到達 120 km，請縮短共同比較時間')
    return a.T,n*{'Euler':1,'RK2':2,'RK4':4}[name]

def radius(y):
    return np.hypot(y[0],y[1])

def energy(y):
    return (y[2]**2+y[3]**2)/2-MU/radius(y)

def save(name,rows):
    with (OUT/name).open('w',encoding='utf-8-sig',newline='') as file:
        writer=csv.DictWriter(file,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)

def textbook():

    p,q=R+2e6,R+4e6
    a=(p+q)/2
    T=2*pi*sqrt(a**3/MU)
    speed=lambda r:sqrt(MU*(2/r-1/a))
    y=np.array([p,0.,0.,speed(p)])
    s=reference(y,50,0,T,True)
    assert s.success and abs(radius(s.sol(T/2))-q)<0.01 and radius(s.y[:,-1]-y)<0.01
    print('3/31: vp, va, vC (m/s), T (s)',speed(p),speed(q),speed(R+2500000),T)

def benchmark():
    y=initial(250)
    end=86400
    t=np.arange(0,end+1,120)
    omega=y[3]/y[0]
    vacuum=np.array([y[0]*np.cos(omega*t),y[0]*np.sin(omega*t),
                     -y[3]*np.sin(omega*t),y[3]*np.cos(omega*t)])
    rows=[]
    fig,(ax,bx)=plt.subplots(1,2,figsize=(11,4.6),layout='constrained')
    for scale in [0,1]:
        target=vacuum
        if scale:
            s=reference(y,50,1,end,True)
            test=reference(y,50,1,end)
            assert s.status==test.status==0
            target=s.sol(t)
            print('DOP853 max separation (m)',max(radius(target-test.sol(t))))
            ax.plot(t/3600,(radius(target)-R)/1000,label='DOP853 reference',color='black',lw=3)
            save('trajectory.csv',[dict(t_s=ti,x_m=x,y_m=z,vx_ms=u,vy_ms=w,h_km=(hypot(x,z)-R)/1000)
                for ti,(x,z,u,w) in zip(t,target.T)])
        for name in ['Euler','RK2','RK4','RK45']:
            settings=[1e-5,1e-7,1e-9,1e-11] if name=='RK45' else [120,60,30,15]
            points=[]
            for step in settings:
                start=perf_counter()
                if name=='RK45':
                    sol=reference(y,50,scale,end,method=name,tol=step)
                    assert sol.status==0
                    vals=sol.sol(t)
                    cost=sol.nfev
                else:
                    full,cost=fixed(dynamics(50,scale),y,step,end,name)
                    vals=full[:,::120//step]
                elapsed=perf_counter()-start
                error=radius(vals-target)
                de=energy(vals)-energy(target)
                dh=radius(vals)-radius(target)
                rows.append(dict(drag=scale,method=name,dt_s='' if name=='RK45' else step,
                    rtol=step if name=='RK45' else '',nfev=cost,seconds=elapsed,
                    max_position_m=max(error),final_position_m=error[-1],final_h_error_m=dh[-1],
                    final_h_km=(radius(vals)[-1]-R)/1000,max_abs_energy_error_Jkg=max(abs(de)),
                    max_relative_energy_error=max(abs(de))/abs(energy(y))))
                points.append((cost,max(error)))
                if scale and (name,step) in [('RK2',30),('RK4',120)]:
                    ax.plot(t/3600,(radius(vals)-R)/1000,'--',label=name+f' {step} s')
            if scale:
                bx.loglog(*zip(*points),'o-',label=name)
    save('compare.csv',rows)
    ax.set(xlabel='Time (h)',ylabel='Altitude (km)',title='250 km circular start | B = 50 kg/m²')
    bx.set(xlabel='Force evaluations',ylabel='Max position error (m)',title='24 h with drag | sampled every 120 s')
    for axis in (ax,bx):
        axis.legend()
        axis.grid(alpha=.25)
    fig.savefig(OUT/'comparison.png',dpi=180)
    plt.close(fig)

def crossing(t_ref):

    f=dynamics(50,1)
    def advance(y,d):
        a=f(0,y)
        b=f(0,y+d*a/2)
        c=f(0,y+d*b/2)
        k=f(0,y+d*c)
        return y+d*(a+2*b+2*c+k)/6
    rows=[]
    for dt in [120,60,30,15]:
        y=initial(250)
        for t in range(0,30*86400,dt):
            new=advance(y,dt)
            if stop(t+dt,new)<=0:
                lo,hi=0.,float(dt)
                for _ in range(35):
                    mid=(lo+hi)/2
                    if stop(t+mid,advance(y,mid))>0:
                        lo=mid
                    else:
                        hi=mid
                rows.append(dict(dt_s=dt,days=(t+hi)/86400,error_seconds=t+hi-t_ref))
                break
            y=new
        else:
            raise ValueError('超過 30 天')
    save('crossing.csv',rows)

def lifetime():
    rows=[]
    for h in [200,225,250]:
        for B in [25,50,100]:
            for scale in ([0.5,1,2] if (h,B)==(250,50) else [1]):
                s=reference(initial(h),B,scale,30*86400)
                assert s.success
                days=s.t[-1]/86400 if s.status==1 else None
                rows.append(dict(h0_km=h,B_kg_m2=B,density_scale=scale,days_to_120=days,
                                 status='reached' if days else 'over 30 days'))
                print(rows[-1])
                if (h,B,scale)==(250,50,1):
                    tight=reference(initial(h),B,scale,30*86400,True)
                    assert tight.status==s.status==1
                    crossing(tight.t[-1])
                    print('120 km event time difference (s)',abs(tight.t[-1]-s.t[-1]))
    save('lifetime.csv',rows)

if __name__=='__main__':
    textbook()
    benchmark()
    lifetime()
    print(OUT)
