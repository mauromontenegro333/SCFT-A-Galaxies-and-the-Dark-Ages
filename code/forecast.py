"""Direct linear forecasts. Each row retains cosmological coordinates, both
transfer spectra, radial-distance predictions, configuration and solver log."""
import argparse
import csv
import json
import math
import os
import re
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from common import EARLY, OUT, write_rows
from joint import rootpars
from run_class import run

NAMES = "H_scale omega_dark omega_b ln10As n_s tau A_cal".split()
HIGH = dict(l_max_g=26, l_max_pol_g=20, l_max_ur=32,
            start_large_k_at_tau_h_over_tau_k=.04, start_small_k_at_tau_c_over_tau_h=.0009,
            tol_perturbations_integration=3e-6)
def one(task):
    model, label, x, folder = task
    dest = OUT/"forecast"/folder/model/label
    opts = dict(output="tCl,pCl,lCl,dTk,vTk",z_pk="80,50",l_max_scalars=60,
                **{"P_k_max_1/Mpc":3.3,"k_per_decade_for_pk":55},**HIGH,
                A_s=math.exp(x[3])*1e-10,n_s=x[4],tau_reio=x[5])
    if not (dest/"spectra_z2_tk.dat").is_file():
        run(os.environ["SCFT_CLASS"],model,dest,rootpars(model,x),opts,nodes=4097,threads=1)
    with (dest/"distance_predictions.dat").open() as f:h0=float(f.readline().split()[4])
    result=dict(model=model,draw=label,**dict(zip(NAMES,x)))
    logshape = []
    for i,z in enumerate([80,50],1):
        file = dest/f"spectra_z{i}_tk.dat"
        with file.open() as f:
            assert f"z={z}" in f.readline()
            line=next(s for s in f if "1:k" in s)
        idx={name:int(n)-1 for n,name in re.findall(r"(\d+):([^\s]+)",line)}
        arr=np.loadtxt(file);ks=arr[:,0]*h0/100;use=(ks>.1)&(ks<3.9)
        vb=arr[use,idx['t_b']]
        assert np.all(vb*vb[0]>0) and ks[use].min()<.2<3<ks[use].max()
        spl=CubicSpline(np.log(ks[use]),np.log(abs(vb)))
        logshape.append(spl(np.log([1.,2.,3.]))-spl(np.log(.2)))
        for k in [.2,1.,2.,3.]:
            result[f"theta_abs_z{z}_k{k:g}"]=float(np.exp(spl(np.log(k))))
    result.update({f"D4_k{k}":float(d) for k,d in zip([1,2,3],np.exp(2*(logshape[1]-logshape[0])))})
    return result
def jobs(mode):
    tasks=[]
    if mode=='posterior':
        # Each of four chains contributes 16 equiprobable eight-step strata
        # in the common 17..144 interval. The seed fixes selection before spectra.
        for m,folder in [('GR','chain_GR'),('SCFT-4096-1000','chain_sharp_refined')]:
            for c in range(1,5):
                rows=list(csv.DictReader((EARLY/'results'/folder/f'chain_{c}.csv').open()))
                rng=np.random.default_rng(np.random.SeedSequence([20261130,3105,c]))
                for j in range(16):
                    s=int(rng.integers(17+8*j,25+8*j))
                    row=rows[s-1];assert int(row['step'])==s
                    x=[float(row[n]) for n in NAMES]
                    tasks.append((m,f'c{c}-s{s}',x,mode))
    elif mode=='refits':
        for path in sorted((OUT/'profile').glob('*/fit.json')):
            d=json.loads(path.read_text())
            tasks.append((d['model'],'refit',d['coordinates'],mode))
    else:
        for m in ['GR','SCFT-1024-1000','SCFT-4096-1000','SCFT-16384-1000','SCFT-65536-1000']:
            src=m if m=='GR' else 'SCFT-4096-1000'
            x=json.loads((EARLY/'results'/('fit_'+src)/'fit.json').read_text())['x']
            tasks.append((m,'frozen',x,mode))
    return tasks
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('mode',choices=['posterior','refits','frozen'])
    a.add_argument('--workers',type=int,default=4);opt=a.parse_args()
    items=jobs(opt.mode)
    with ProcessPoolExecutor(opt.workers) as pool:
        rows=[]
        for r in pool.map(one,items):
            rows.append(r)
            write_rows(OUT/'forecast'/f'{opt.mode}.csv',rows)
            print(r['model'],r['draw'],r['D4_k3'],flush=True)
