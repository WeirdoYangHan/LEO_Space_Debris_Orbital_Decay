import subprocess,sys
from pathlib import Path
if __name__=='__main__':
    root=Path(__file__).resolve().parent
    for name in ['orbit_lab','analysis2','sweep','benchmark','cross','energy','figures','viewer','check']:
        print('Running',name,flush=True)
        subprocess.run([sys.executable,'-u',str(root/(name+'.py'))],check=True,cwd=root)
