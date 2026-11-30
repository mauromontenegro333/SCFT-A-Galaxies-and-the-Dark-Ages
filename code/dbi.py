"""Finite Blanchet--Skordis DBI comparison in the zero-extra-operator solver.
Use the analytic charge, density, pressure and susceptibility, and the same
data and primordial spectrum convention as the matched flat GR calculation."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import os
from pathlib import Path
import subprocess
import tempfile
import numpy as np
from scipy.interpolate import CubicSpline
from common import EARLY,OUT,ROOT,write_json
from joint import measured_features,residuals,STEPS,LO,HI
from holdout import bandpowers
from model import GAMMA,photon_load,LIGHT_KMS
from forecast import HIGH
from profile import REFINED

def background(x,lam,nodes,dest):
    inv_mu=22.3 # Mpc, declared finite benchmark
    two_mu2=2/inv_mu**2
    n=np.linspace(-33.,0.,nodes);a=np.exp(n)
    hc=x[0]/LIGHT_KMS
    charge=3*(100/LIGHT_KMS)**2*x[1]/(1+1/np.sqrt(lam))
    F=charge/a**3
    z=F/two_mu2;s=np.hypot(1,np.sqrt(lam)*z)
    Q=1+z/s
    rho=F+two_mu2*z*z/(s+1)
    p=two_mu2*z*z/(s*(s+1))
    rb=3*(100/LIGHT_KMS)**2*x[2]/a**3
    rr=GAMMA*photon_load(x[0])*hc**2*(1+2/3)/a**4
    cosm=3*hc**2-rr[-1]-rb[-1]-rho[-1]
    E2=(rr+rb+rho+cosm)/3
    eps=-(4*rr+3*rb+3*F*Q)/(6*E2)
    vals=np.column_stack([.5*np.log(E2),eps,CubicSpline(n,eps)(n,1),
                       np.log(two_mu2*Q**2*s**3/E2),np.zeros(nodes),np.ones(nodes)])
    np.testing.assert_allclose((rho+p)/(F*Q),1.,rtol=1e-14)
    with (dest/'background_input.dat').open('w') as f:
        f.write(f'{nodes} {n[0]:.17g} {n[1]-n[0]:.17g} {hc:.17g}\n')
        np.savetxt(f,vals,fmt='%.17g')
    return dict(mu_inverse_Mpc=inv_mu,lambda_D=lam,Omega_Khronon_today=rho[-1]/(3*hc**2),
                Omega_Lambda=cosm/(3*hc**2),I0_Mpc_inverse_squared=charge)
def solve(lam,x,mode,dest):
    dest=Path(dest).resolve();dest.mkdir(parents=True,exist_ok=True)
    opts=dict(line.strip().split(' = ',1) for line in (EARLY/'results/validation_GR/nominal/model.ini').read_text().splitlines() if line.strip())
    opts.update(root=str(dest/'spectra'),H0=x[0],omega_b=x[2],omega_cdm=0,
                A_s=np.exp(x[3])*1e-10,n_s=x[4],tau_reio=x[5])
    n=2049
    if mode=='refined':opts.update(REFINED);n=12289
    if mode=='transfer':
        opts.update(HIGH);opts.update(output='tCl,pCl,lCl,dTk,vTk',z_pk='80,50',
               l_max_scalars=60,**{'P_k_max_1/Mpc':3.3,'k_per_decade_for_pk':55});n=4097
    physical=background(x,lam,n,dest)
    ini=dest/'model.ini';ini.write_text(''.join(f'{k} = {v}\n' for k,v in opts.items()))
    env=dict(os.environ,OMP_NUM_THREADS='1',SCFT_REDSHIFTS=str(EARLY/'boltzmann/redshifts.dat'),
             SCFT_DISTANCES=str(dest/'distance_predictions.dat'),SCFT_BACKGROUND=str(dest/'background_input.dat'),SCFT_NEWTON_RATIO='1')
    exe=Path(os.environ.get('BS_BUILD',ROOT/'build/bs-class'))/'class'
    with (dest/'solver.log').open('w') as f:
        subprocess.run([str(exe.resolve()),str(ini)],env=env,stdout=f,stderr=subprocess.STDOUT,check=True)
    if mode=='transfer':
        import re
        shapes=[]
        for j in [1,2]:
            path=dest/f'spectra_z{j}_tk.dat'
            with path.open() as f: header=next(s for s in f if '1:k' in s)
            idx={name:int(i)-1 for i,name in re.findall(r'(\d+):([^\s]+)',header)}
            ar=np.loadtxt(path);ks=ar[:,0]*x[0]/100;sel=(ks>.1)&(ks<3.9)
            vb=ar[sel,idx['t_b']];assert np.all(vb*vb[0]>0)
            spline=CubicSpline(np.log(ks[sel]),np.log(abs(vb)))
            shapes.append(spline(np.log([.2,1.,2.,3.])))
        d=2*(shapes[1]-shapes[0]);return dict(D4=np.exp(d-d[0]).tolist(),**physical)
    sp=np.loadtxt(dest/'spectra_cl_lensed.dat')
    data=measured_features(sp,dest/'distance_predictions.dat')
    parts,mag=residuals(data,x[-1]);bs=[float(b@b) for b in parts]
    rows,chi=bandpowers(sp,x[-1])
    np.savetxt(dest/'holdout.csv',rows,delimiter=',',header='Lmin,Lmax,Lmean,observed,error,raw,response,predicted',comments='')
    return np.concatenate(parts),dict(D=sum(bs),blocks=bs,reconstruction_chi2=chi,MB=mag,**physical)
def objective(job):
    with tempfile.TemporaryDirectory() as td:return solve(*job,td)[0]
def fit(lam,iterations,workers,seed=None,suffix=""):
    x=np.array(json.loads((EARLY/'results/fit_GR/fit.json').read_text())['x'])
    if seed is not None:x=np.asarray(seed).copy()
    dest=OUT/'DBI'/(f'lambda_{lam:g}'+suffix);dest.mkdir(parents=True,exist_ok=True)
    hist=[];base=solve(lam,x,'refined',dest/'matched_coordinates')[1]
    with ProcessPoolExecutor(workers) as pool:
        for it in range(iterations):
            r=objective((lam,x,'refined'))
            cols=list(pool.map(objective,[(lam,x+t*d,'nominal') for d in np.diag(STEPS) for t in [-1,1]]))
            J=np.column_stack([(cols[2*i+1]-cols[2*i])/2 for i in range(7)])
            dx=STEPS*np.linalg.lstsq(J,-r,rcond=None)[0]
            # Stay within the common primary box. Store every tested scale.
            cand=[np.clip(x+s*dx,LO+1e-9,HI-1e-9) for s in [1,.5,.25,.125]]
            ys=list(pool.map(objective,[(lam,t,'refined') for t in cand]))
            scores=[float(t@t) for t in ys];j=int(np.argmin(scores));D=float(r@r)
            hist.append(dict(x=x.tolist(),D=D,candidates=[t.tolist() for t in cand],scores=scores))
            print(lam,it,D,scores,flush=True)
            if min(scores)>=D:break
            x=cand[j]
            if D-min(scores)<.005:break
    results={'initial':base,'x':x.tolist(),'iterations':hist}
    for mode in ['nominal','refined']:results[mode]=solve(lam,x,mode,dest/mode)[1]
    results['forecast']=solve(lam,x,'transfer',dest/'transfer')
    write_json(dest/'summary.json',results)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('lambda_D',type=float);a.add_argument('--iterations',type=int,default=4)
    a.add_argument('--workers',type=int,default=3);p=a.parse_args();fit(p.lambda_D,p.iterations,p.workers)
