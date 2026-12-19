from model import *
if __name__=='__main__':
    msis()
    rows=[]
    for name in ('table','constant','msis'):
        f=Force(model=name)
        for tol,cap in [(1e-10,90),(1e-12,30)]:
            s=solve(f,start(),tol=tol,cap=cap,dense=True)
            assert s.t_events[0].size
            t=np.r_[np.arange(0,s.t[-1],120),s.t[-1]]
            y=s.sol(t).T
            h=np.linalg.norm(y[:,:3],axis=1)-R
            rho=[f.density(x+R) for x in h]
            print(name,tol,s.t[-1]/DAY,rho[0],flush=True)
            rows.append(dict(model=name,tol=tol,max_step=cap,days=s.t[-1]/DAY,rho250=rho[0]))
            if cap==30:
                np.savetxt(OUT/(name+'.csv'),np.c_[t,y,h,rho],delimiter=',',header='t_s,x_m,y_m,z_m,vx_ms,vy_ms,vz_ms,height_m,density',comments='')
    save('models.csv',rows)
    rows=[]
    for h in range(200,251,10):
        for B in [25,40,50,75,100]:
            s=solve(Force(B),start(h))
            assert s.t_events[0].size
            rows.append([h,B,s.t[-1]/DAY])
    h,b,t=np.array(rows).T
    test=(h==210)|(h==240)
    X=np.stack([np.ones(len(h)),np.log(b/50),h-225],axis=1)
    c=np.linalg.lstsq(X[~test],np.log(t[~test]),rcond=None)[0]
    p=np.exp(X@c)
    err=p[test]-t[test]
    print('C alpha beta MAE MAPE RMSE R2',np.exp(c[0]),*c[1:],np.mean(abs(err)),np.mean(abs(err)/t[test])*100,np.mean(err**2)**.5,1-np.sum(err**2)/np.sum((t[test]-t[test].mean())**2))
    np.savetxt(OUT/'fit.csv',np.c_[h,b,t,test,p,(p/t-1)*100],header='h_km,B,days,is_test,predicted_days,error_pct',comments='',delimiter=',')
