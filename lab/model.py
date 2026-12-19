from orbit_lab import MU,R,H,LOG,OUT,save
from math import sin,cos,radians,sqrt,hypot,exp
import numpy as np
from scipy.integrate import solve_ivp
DAY=86400
W=7.292115e-5
def start(h=250,i=51.6):
    r=R+1000*h
    v=sqrt(MU/r)
    return np.array([r,0.,0.,0.,v*cos(radians(i)),v*sin(radians(i))])
def msis():
    import pymsis

    z=np.arange(120,401,2)
    dates=np.arange('2024-03-20T00','2024-03-21T00',6,dtype='datetime64[h]')
    rho=pymsis.calculate(dates,np.arange(-180,180,15),np.degrees(np.arcsin(np.arange(-11,12,2)/12)),z,
        np.full(4,150.),np.full(4,150.),np.full((4,7),4.),version=2.0,geomagnetic_activity=1)[...,0]
    assert rho.shape==(4,24,12,len(z)) and np.all(rho>0)
    np.savetxt(OUT/'density_msis.csv',np.c_[z,rho.mean(axis=(0,1,2),dtype=float)],delimiter=',',header='h_km,kg_m3',comments='')
class Force:
    def __init__(self,B=50,model='table',w=W):
        self.B,self.model,self.w=B,model,w
        self.h,self.log=H,LOG
        if model=='msis':
            h,rho=np.loadtxt(OUT/'density_msis.csv',delimiter=',',skiprows=1).T
            self.h,self.log=h*1000,np.log(rho)
    def density(self,r):
        if self.model=='vacuum': return 0.
        if self.model=='constant':return 7.248e-11
        return exp(np.interp(r-R,self.h,self.log))
    def __call__(self,t,y):
        x,b,z,u,v,w=y
        r=hypot(x,b,z)
        a,c=u+self.w*b,v-self.w*x
        d=self.density(r)*hypot(a,c,w)/(2*self.B)
        g=MU/r**3
        return np.array([u,v,w,-g*x-d*a,-g*b-d*c,-g*z-d*w])
def event(t,y):return hypot(*y[:3])-R-120000
event.terminal=True
event.direction=-1
def ceiling(t,y):return R+400000-hypot(*y[:3])
ceiling.terminal=True
ceiling.direction=-1
def solve(f,y,method='DOP853',tol=1e-10,cap=90,end=30*DAY,dense=False):
    s=solve_ivp(f,[0,end],y,method=method,rtol=tol,atol=np.array([1e-2]*3+[1e-5]*3)*tol*10000,
        max_step=cap,events=[event,ceiling],dense_output=dense)
    assert s.success
    return s
