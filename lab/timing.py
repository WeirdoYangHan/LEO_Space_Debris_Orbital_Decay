from benchmark import *
import random,sys,platform
grid=np.arange(0,DAY+1,120)
def trial(name,d):
    f=Force()
    tic=perf_counter()
    if d<1:
        s=solve(f,start(),name,d,180,DAY,True)
        track=s.sol(grid).T
        calls=s.nfev
    else:
        state,path=fixed(f,name,d,1)
        assert state=='timeout'
        track=path[:,1:]
        calls=DAY//d*{'RK2':2,'RK4':4,'Split-Verlet':2}[name]
    elapsed=perf_counter()-tic
    assert len(track)==721
    return elapsed,calls,hypot(*(track[-1,:3]-ref))
if __name__=='__main__':
    print(platform.platform(),sys.version)
    ref=np.loadtxt(OUT/'table.csv',delimiter=',',skiprows=1)[720,1:4]
    cases=[('RK2',15),('Split-Verlet',15),('RK4',120),('RK4',60),('RK4',30),('RK4',15),('RK45',1e-8),('RK45',1e-10),('DOP853',1e-8)]
    rng=random.Random(250)
    rows=[]
    for k in range(6):
        rng.shuffle(cases)
        for m,d in cases:
            sec,n,err=trial(m,d)
            if k:rows.append(dict(rep=k,method=m,setting=d,time_s=sec,density_calls=n,position_m=err))
    save('timing.csv',rows)
    for m,d in sorted(cases):
        subset=[x for x in rows if (x['method'],x['setting'])==(m,d)]
        print(m,d,subset[0]['density_calls'],subset[0]['position_m'],np.percentile([s['time_s'] for s in subset],[25,50,75]))
