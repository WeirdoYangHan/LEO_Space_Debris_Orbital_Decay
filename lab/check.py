import csv
from pathlib import Path
import numpy as np
p=Path(__file__).resolve().parent/'results'
def rows(name):
    with (p/(name+'.csv')).open(encoding='utf-8-sig') as fp:return list(csv.DictReader(fp))
def verify():
    for name in ['table','constant','msis','rk4_15','rk4_30','rk4_60','rk4_120']:
        y=np.loadtxt(p/(name+'.csv'),delimiter=',',skiprows=1)
        assert np.all(np.diff(y[:,0])>0) and abs(y[-1,7]-120000)<.01 and np.all(y[:-1,7]>120000)
        assert np.allclose(np.linalg.norm(y[:,1:4],axis=1)-6371000,y[:,7])
        if name.startswith('rk4'):
            expected=next(float(r['days']) for r in rows('bench') if r['method']=='RK4' and r['step_or_rtol']==name[4:])
        else:
            expected=next(float(r['days']) for r in rows('models') if r['model']==name and r['tol']=='1e-12')
        assert abs(y[-1,0]/86400-expected)<1e-7
    assert len(rows('bench'))==22 and len(rows('cross'))==12
    assert len(rows('fit'))==30 and sum(float(r['is_test']) for r in rows('fit'))==10
    assert len(rows('density_msis'))==141
    assert all((abs(float(r['pct']))<.1)==(int(r['dt'])<=30) for r in rows('cross'))
    print('OK: trajectories, altitude events, comparison grid, regression split and density table')
if __name__=='__main__':verify()
