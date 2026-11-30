"""At each retained local-fit point evaluate a third interpolation/ODE setting.
This compares differential deviance changes at fixed parameters."""
import json
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from common import OUT,write_json,write_rows
from joint import features,residuals
from profile import REFINED
from holdout import bandpowers
def check(path):
    state=json.loads(path.read_text());m=state['model'];x=state['coordinates']
    cfg={**REFINED,'start_large_k_at_tau_h_over_tau_k':.025,'start_small_k_at_tau_c_over_tau_h':.00055,
         'tol_perturbations_integration':1e-6,'l_max_g':40,'l_max_pol_g':32,'l_max_ur':48,
         'l_linstep':14,'l_logstep':1.045}
    dest=path.parent/'fine'
    fs=features(m,x,dest,cfg,nodes=24577);rs,mag=residuals(fs,x[-1])
    rows,chi=bandpowers(np.loadtxt(dest/'spectra_cl_lensed.dat'),x[-1])
    np.save(dest/'likelihood_features.npy',fs)
    np.savetxt(dest/'lensing.csv',rows,delimiter=',',header='Lmin,Lmax,Lmean,observed,error,raw,response,predicted',comments='')
    v=dict(model=m,D=sum(float(a@a) for a in rs),lensing_chi2=float(chi),nodes=24577,**cfg)
    write_json(dest/'score.json',v);return v
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=3)
    a=p.parse_args();paths=sorted((OUT/'profile').glob('*/fit.json'))
    with ProcessPoolExecutor(a.workers) as pool:rows=list(pool.map(check,paths))
    write_rows(OUT/'profile/accuracy.csv',rows)
