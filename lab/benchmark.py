from model import *
from time import perf_counter
def fixed(f,name,dt,limit=8):
    def drag(y,d):
        r=y[:3]
        u=y[3:]-np.array([-f.w*r[1],f.w*r[0],0])
        k=f.density(hypot(*r))*hypot(*u)*d/(2*f.B)
        z=y.copy()
        z[3:]-=u*k/(1+k)
        return z
    def step(y,d):
        if name=='Split-Verlet':
            z=drag(y,d/2)
            x=z[:3]
            v=z[3:]-MU*d/2*x/hypot(*x)**3
            x=x+v*d
            z[:3]=x
            z[3:]=v-MU*d/2*x/hypot(*x)**3
            return drag(z,d/2)
        a=f(0,y)
        if name=='Euler':return y+d*a
        b=f(0,y+d*a/2)
        if name=='RK2':return y+d*b
        c=f(0,y+d*b/2)
        e=f(0,y+d*c)
        return y+d*(a+2*b+2*c+e)/6
    y=start()
    track=[[0,*y]]
    status='timeout'
    for t in range(0,DAY*limit,dt):
        new=step(y,dt)
        if event(0,new)<=0:
            lo,hi=0.,dt
            for _ in range(26):
                mid=(lo+hi)/2
                if event(0,step(y,mid))>0:lo=mid
                else:hi=mid
            track.append([t+hi,*step(y,hi)])
            status='120km'
            break
        y=new
        if ceiling(0,y)<0:
            status='above400'
            break
        if (t+dt)%120==0:track.append([t+dt,*y])
    return status,np.array(track)
def main():
    ref=np.loadtxt(OUT/'table.csv',delimiter=',',skiprows=1)
    f=Force()
    rows=[]
    for name in ['Euler','RK2','Split-Verlet','RK4','RK45','DOP853']:
        for d in ([120,60,30,15] if name not in ['RK45','DOP853'] else [1e-6,1e-8,1e-10]):
            tic=perf_counter()
            if d<1:
                s=solve(f,start(),name,d,180,8*DAY,True)
                assert s.t_events[0].size
                t=np.r_[np.arange(0,s.t[-1],120),s.t[-1]]
                track=np.c_[t,s.sol(t).T]
                status='120km'
            else: status,track=fixed(f,name,d)
            seconds=perf_counter()-tic
            pos=hypot(*(track[720,1:4]-ref[720,1:4])) if len(track)>720 and track[720,0]==DAY else None
            days=track[-1,0]/DAY if status=='120km' else None
            err=track[-1,0]-ref[-1,0] if days else None
            rows.append(dict(method=name,step_or_rtol=d,status=status,days=days,error_s=err,position_24h_m=pos,wall_s=seconds))
            if name=='RK4':
                h=np.linalg.norm(track[:,1:4],axis=1)-R
                np.savetxt(OUT/f'rk4_{d}.csv',np.c_[track,h],delimiter=',',header='t_s,x_m,y_m,z_m,vx_ms,vy_ms,vz_ms,height_m',comments='')
            save('bench.csv',rows)
    out=[]
    for i,w in [(0,0),(51.6,0),(0,W),(51.6,W),(90,W),(128.4,W)]:
        s=solve(Force(w=w),start(i=i))
        assert s.t_events[0].size
        out.append(dict(i=i,w=w,days=s.t[-1]/DAY))
    save('inclination.csv',out)
if __name__=='__main__':main()
