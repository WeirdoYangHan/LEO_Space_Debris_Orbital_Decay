from benchmark import *
import csv
if __name__=='__main__':
    rows=[]
    for name in ['table','msis','constant']:
        f=Force(model=name)
        t=np.loadtxt(OUT/(name+'.csv'),delimiter=',',skiprows=1)[-1,0]
        for dt in [120,60,30,15]:
            status,path=fixed(f,'RK4',dt,30)
            assert status=='120km'
            rows.append(dict(model=name,dt=dt,days=path[-1,0]/DAY,err_s=path[-1,0]-t,pct=(path[-1,0]/t-1)*100))
            save('cross.csv',rows)
    s=solve(Force(),start(),'RK45',1e-12,30)
    print('RK45 minus DOP853 (seconds)',s.t[-1]-np.loadtxt(OUT/'table.csv',delimiter=',',skiprows=1)[-1,0])
