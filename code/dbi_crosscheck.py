"""Compare the independent GDM and clock-gauge formulations of the same DBI
model. Both use direct full Boltzmann propagation. Achieved accuracy is reported."""
import os,subprocess,json,re,argparse
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from common import EARLY,OUT,ROOT,write_json
from dbi import solve
from joint import measured_features,residuals
def cross(lam,x,tag):
    dest=OUT/'DBI/crosscheck'/tag
    ans={}
    for mode in ['transfer','refined']:
        g=dest/mode/'clock';f=dest/mode/'fluid';f.mkdir(parents=True,exist_ok=True)
        grav=solve(lam,x,mode,g);ph=grav if mode=='transfer' else grav[1]
        opts=dict(s.strip().split(' = ',1) for s in (g/'model.ini').read_text().splitlines())
        opts.update(root=str(f/'spectra'),omega_cdm=ph['Omega_Khronon_today']*(x[0]/100)**2)
        (f/'model.ini').write_text(''.join(f'{k} = {v}\n' for k,v in opts.items()))
        env=dict(os.environ,BS_CHARGE=str(ph['I0_Mpc_inverse_squared']),BS_LAMBDA=str(lam),OMP_NUM_THREADS='1',
                 SCFT_REDSHIFTS=str(EARLY/'boltzmann/redshifts.dat'),SCFT_DISTANCES=str(f/'distance_predictions.dat'))
        env.pop('SCFT_BACKGROUND',None)
        exe=Path(os.environ.get('FLUID_BUILD',ROOT/'build/bs-fluid'))/'class'
        with (f/'solver.log').open('w') as log:
            subprocess.run([str(exe),str(f/'model.ini')],env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
        if mode=='transfer':
            shapes=[]
            for j in [1,2]:
                path=f/f'spectra_z{j}_tk.dat'
                with path.open() as fp:head=next(s for s in fp if '1:k' in s)
                idx={name:int(i)-1 for i,name in re.findall(r'(\d+):([^\s]+)',head)}
                ar=np.loadtxt(path);ks=ar[:,0]*x[0]/100;sel=(ks>.1)&(ks<3.9)
                spl=CubicSpline(np.log(ks[sel]),np.log(abs(ar[sel,idx['t_b']])))
                shapes.append(spl(np.log([.2,1,2,3])))
            d=2*(shapes[1]-shapes[0]);ans['D4_fluid']=np.exp(d-d[0]).tolist();ans['D4_clock']=ph['D4']
        else:
            sp=np.loadtxt(f/'spectra_cl_lensed.dat');base=np.loadtxt(g/'spectra_cl_lensed.dat')
            fs=measured_features(sp,f/'distance_predictions.dat');r,_=residuals(fs,x[6])
            ans.update(D_fluid=sum(float(v@v) for v in r),D_clock=ph['D'],coordinates=list(x))
            use=(sp[:,0]>=30)&(sp[:,0]<=2000)
            ans['max_TT_fractional_difference']=float(max(abs(sp[use,1]/base[use,1]-1)))
            ans['max_EE_fractional_difference']=float(max(abs(sp[use,2]/base[use,2]-1)))
    write_json(dest/'check.json',ans)
if __name__=='__main__':
    x=json.loads((EARLY/'results/fit_GR/fit.json').read_text())['x']
    cross(1.,x,'finite_published_example');cross(1e12,x,'cold_example')
