from model import *
def E(y):
    return y[3:6]@y[3:6]/2-MU/hypot(*y[:3])
f=Force()
def rhs(y):
    r,v=y[:3],y[3:6]
    u=v-np.array([-W*r[1],W*r[0],0.])
    power=-f.density(hypot(*r))*hypot(*u)*(u@v)/(2*f.B)
    return np.append(f(0,y[:6]),power)
if __name__=='__main__':
    rows=[]
    for dt in [120,60,30,15]:
        y=np.append(start(),0.)
        for _ in range(DAY//dt):
            k1=rhs(y)
            k2=rhs(y+k1*dt/2)
            k3=rhs(y+k2*dt/2)
            k4=rhs(y+k3*dt)
            y+=dt*(k1+2*k2+2*k3+k4)/6
        de=E(y)-E(start())
        rows.append(dict(dt=dt,dE_Jkg=de,work_Jkg=y[6],residual_Jkg=de-y[6],ratio_pct=100*abs((de-y[6])/y[6])))
    save('energy.csv',rows)
