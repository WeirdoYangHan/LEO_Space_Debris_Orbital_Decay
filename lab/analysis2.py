from orbit_lab import *
def conservation():
    y0=initial(250)
    w=y0[3]/y0[0]
    T=2*pi/w
    rows=[]
    fig,ax=plt.subplots(1,2,figsize=(9,3.45),layout='constrained')
    for name in ['Euler','Verlet','RK2','RK4']:
        prev=None
        for n in [128,256,512,1024,2048]:
            dt=T/n
            t=np.arange(n+1)*dt
            y=y0.copy()
            f=dynamics(50,0)
            def accel(x):return -MU*x/np.linalg.norm(x)**3
            def step(y):
                if name=='Verlet':
                    v=y[2:]+dt/2*accel(y[:2])
                    x=y[:2]+dt*v
                    return np.r_[x,v+dt/2*accel(x)]
                k1=f(0,y)
                if name=='Euler':return y+dt*k1
                k2=f(0,y+k1*dt/2)
                if name=='RK2':return y+dt*k2
                k3=f(0,y+k2*dt/2)
                k4=f(0,y+k3*dt)
                return y+dt*(k1+2*k2+2*k3+k4)/6
            path=[y]
            for j in range(n):
                y=step(y)
                path.append(y)
            a=np.array(path).T
            e=max(np.hypot(a[0]-y0[0]*np.cos(w*t),a[1]-y0[0]*np.sin(w*t)))
            order=np.log2(prev/e) if prev else None
            prev=e
            rows.append(dict(method=name,steps=n,dt=dt,max_error_m=e,order=order))
        print(rows[-1],flush=True)
        ax[0].loglog([x['dt'] for x in rows[-5:]],[x['max_error_m'] for x in rows[-5:]],'o-',label=name)
    save('order.csv',rows)
    ax[0].set(xlabel='Step (s)',ylabel='Max error in one orbit (m)')
    ax[0].legend(fontsize=8)
    rows=[]
    n=128
    dt=T/n
    for name in ['Verlet','RK4']:
        y=y0.copy()
        path=[y]
        for i in range(n*100):
            y=step(y)
            path.append(y)
        a=np.array(path).T
        E=(energy(a)-energy(y0))/abs(energy(y0))
        L=(a[0]*a[3]-a[1]*a[2])/(y0[0]*y0[3])-1
        rows.append(dict(method=name,max_abs_dE=max(abs(E)),max_abs_dL=max(abs(L)),final_position_m=radius(y-y0)))
        print(rows[-1],flush=True)
        ax[1].plot(np.arange(len(E))/n,E*1e6,label=name,lw=.65)
    save('long.csv',rows)
    ax[1].set(xlabel='Orbits (128 steps per orbit)',ylabel='Energy change (ppm)')
    ax[1].legend()
    for a in ax:a.grid(alpha=.22)
    fig.savefig(OUT/'order.png',dpi=180)
if __name__=='__main__': conservation()
