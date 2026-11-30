"""Independent initialization for the finite DBI example. Match its early
enthalpy and geometric distance to z=1089 before restarting the direct fit."""
import json
from pathlib import Path
import os
import argparse
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from common import EARLY,OUT,write_json
from model import photon_load,GAMMA,LIGHT_KMS
from dbi import fit
def seed(lam):
    x=np.array(json.loads((EARLY/'results/fit_GR/fit.json').read_text())['x'])
    norm=3*(100/LIGHT_KMS)**2;Zs=1089
    def distance(h,clock):
        charge=norm*x[1]/(1+1/np.sqrt(lam));mu=2/22.3**2
        def rho(t):
            f=charge*t**3;q=f/mu
            return f+mu*q*q/(1+np.hypot(1,np.sqrt(lam)*q)) if clock else norm*x[1]*t**3
        b=norm*x[2];rad=GAMMA*photon_load(h)*(h/LIGHT_KMS)**2*5/3
        cc=3*(h/LIGHT_KMS)**2-rho(1)-b-rad
        return quad(lambda a:np.sqrt(3)/np.sqrt(b/a**3+rad/a**4+rho(1/a)+cc)/a**2,1/(1+Zs),1.,epsabs=1e-7)[0]
    D=distance(x[0],False);fn=lambda h:distance(h,True)-D
    h_unbounded=brentq(fn,20,220)
    x[0]=np.clip(h_unbounded,30.001,109.999)
    write_json(OUT/'DBI/acoustic_seed.json',dict(unconstrained_H0=h_unbounded,seed=x.tolist(),DM_reference=D))
    return x
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--workers',type=int,default=3);p=a.parse_args()
    fit(1.,5,p.workers,seed(1.),'_acoustic')
