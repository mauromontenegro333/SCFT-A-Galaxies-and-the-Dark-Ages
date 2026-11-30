"""Four-band Gaussian visibility forecast for declared idealized arrays.
This is a sensitivity experiment, not a forecast for a commissioned instrument.
All thermal and sky-model assumptions are exposed in the JSON and the paper."""
import json
import math
import os
import numpy as np
from scipy.constants import c,h,k as kB,G,parsec,proton_mass
from numpy.polynomial.legendre import leggauss,legval
from common import EARLY,OUT,write_rows,write_json
from run_class import run
from joint import rootpars
from forecast import one
OUTDIR=OUT/'survey'
NU=1420.40575e6;A10=2.85e-15;MPC=1.e6*parsec
CHANNEL=1000.;BAND=4000000.;AREA=1000.;RADIUS=50000.;WIDTH=.1
def background(x):
    folder=OUTDIR/'reference'
    if not (folder/'spectra_thermodynamics.dat').exists():
        run(os.environ['SCFT_CLASS'],'GR',folder,rootpars('GR',x),{'output':'tCl,pCl,lCl','l_max_scalars':60,
        'A_s':np.exp(x[3])*1e-10,'tau_reio':x[5],'n_s':x[4]},threads=1,write_extra=True)
    bg=np.loadtxt(folder/'spectra_background.dat')[::-1]
    th=np.loadtxt(folder/'spectra_thermodynamics.dat')
    th=th[np.argsort(th[:,1])]
    base=one(('GR','frozen',x,'frozen'));out={}
    for z in [50,80]:
        X=np.interp(z,bg[:,0],bg[:,4]);Hz=np.interp(z,bg[:,0],bg[:,3]) # H/c, Mpc^-1
        Tg=np.interp(z,th[:,1],th[:,7]);xe=np.interp(z,th[:,1],th[:,3])
        Y=(1+z)**2/(NU*Hz);nu=NU/(1+z);wave=c/nu
        tgamma=2.72548*(1+z)
        nH=(1-.245)*x[2]*3*(1e5/MPC)**2/(8*np.pi*G*proton_mass)*(1+z)**3*(1-xe)
        kHH=3.1e-17*Tg**.357*np.exp(-32/Tg) # m^3/s, neutral H only
        xc=nH*kHH*(h*NU/kB)/(A10*tgamma)
        Ts=(1+xc)/(1/tgamma+xc/Tg)
        mean=3*h*c**3*A10*nH*(1-tgamma/Ts)/(32*np.pi*kB*NU**2*(1+z)*(Hz*c/MPC))
        out[z]=dict(X=X,Y=Y,Hz=Hz,Tg=Tg,xe=xe,Ts=Ts,Tbar_K=mean,frequency_MHz=nu/1e6,
            lambda_m=wave,Tsys_K=180*(nu/180e6)**(-2.6),beam_sr=wave**2/AREA)
        for kval in [.2,3.]:
            theta=base[f'theta_abs_z{z}_k{kval:g}']
            pv=mean**2*(theta*(1+z)/Hz)**2*2*np.pi**2/kval**3*np.exp(x[3])*1e-10*(kval/.05)**(x[4]-1)
            out[z][f'Pv{kval:g}']=pv
    return out
def band(b,k,z,area_km2,hours,mask,isotropic,noise,nquad,bandwidth):
    X,Y,wave=b['X'],b['Y'],b['lambda_m']
    beam=b['beam_sr'];area_sky=X*X*beam;depth=Y*bandwidth
    N=area_km2*1e6/AREA;T=b['Tsys_K'];pv=b[f'Pv{k:g}']
    angle={'clean':0.,'beam':np.arccos(1-beam/(2*np.pi)),'horizon':np.pi/2}[mask]
    slope=X*b['Hz']/(1+z)*np.sin(angle)
    limit=slope/np.sqrt(1+slope*slope)
    low,high=k*np.exp(-WIDTH/2),k*np.exp(WIDTH/2)
    kperp_min=2*np.pi*np.sqrt(AREA)/(X*wave) if noise else 0.
    kperp_max=2*np.pi*2*RADIUS/(X*wave) if noise else np.inf
    pts,weights=leggauss(nquad);design=[];mus=[];pn=[];harmonics=0;modes=0.
    for m in range(1,1+int(high*depth/(2*np.pi))):
        kz=2*np.pi*m/depth
        if kz>np.pi/(CHANNEL*Y):continue
        lo=max(low,np.hypot(kz,kperp_min))
        hi=min(high,np.hypot(kz,kperp_max),kz/limit if limit else np.inf)
        if lo>=hi:continue
        harmonics+=1
        kval=(hi+lo)/2+(hi-lo)*pts/2;mu=kz/kval
        d=X*wave*np.sqrt(kval**2-kz**2)/(2*np.pi)
        t=np.minimum(1.,d/(2*RADIUS))
        overlap=2*RADIUS**2*(np.arccos(t)-t*np.sqrt(1-t*t))
        dens=N*(N-1)/2*wave**2*overlap/(np.pi*RADIUS**2)**2
        pnoise=(X**2*Y*beam**2*T**2/(2*hours*3600*dens) if noise else np.zeros_like(mu))
        window=np.sinc(kz*Y*CHANNEL/(2*np.pi))**2
        dist=(isotropic+mu**2)**2+pnoise/(window*pv)
        poly=np.vstack([legval(mu,[1]),legval(mu,[0,0,1]),legval(mu,[0,0,0,0,1])])
        # Positive line-of-sight Fourier harmonics represent independent complex modes.
        count=area_sky/(2*np.pi)*kval*weights*(hi-lo)/2
        design.append((poly*(np.sqrt(count)/dist)).T)
        modes+=count.sum();mus.extend(mu);pn.extend(pnoise/pv)
    out=dict(z=z,k_Mpc_inverse=k,bandwidth_MHz=bandwidth/1e6,positive_parallel_harmonics=harmonics,
             usable_independent_modes=modes,min_mu=min(mus,default=None),max_mu=max(mus,default=None),
             P_v_K2_Mpc3=pv,median_noise_over_Pv=float(np.median(pn)) if pn else None)
    if design:
        mat=np.vstack(design);_,r=np.linalg.qr(mat,mode='reduced');inv=np.linalg.inv(r)
        cov=inv@inv.T
        out.update(fractional_P4_error=np.sqrt(cov[2,2])/(8/35),angular_condition=np.linalg.cond(mat),
                   covariance00=cov[0,0],covariance02=cov[0,1],covariance04=cov[0,2],
                   covariance22=cov[1,1],covariance24=cov[1,2],covariance44=cov[2,2])
    else:
        for key in ['fractional_P4_error','angular_condition','covariance00','covariance02','covariance04',
                    'covariance22','covariance24','covariance44']:out[key]=None
    return out
def main():
    x=json.loads((EARLY/'results/fit_GR/fit.json').read_text())['x']
    bg=background(x);write_json(OUTDIR/'brightness_and_geometry.json',bg)
    cases=[('sample_variance',10,1000,'clean',False),('compact_noise_clean',10,1000,'clean',True),
           ('compact_beam_wedge',10,1000,'beam',True),('large_noise_clean',100,10000,'clean',True),
           ('large_beam_wedge',100,10000,'beam',True),('large_horizon_wedge',100,10000,'horizon',True)]
    allrows=[];casesout=[]
    weights=np.array([1,-1,-1,1])
    for name,area,hrs,mask,noise in cases:
        for bw,bias in [(BAND,i) for i in [0,1,2]]+[(2e6,1),(5e5,1)]:
            result=[]
            for z,k in [(50,3),(50,.2),(80,3),(80,.2)]:
                args=(bg[z],k,z,area,hrs,mask,bias,noise)
                row=band(*args,64,bw);check=band(*args,32,bw)
                if row['positive_parallel_harmonics']:
                    assert abs(row['fractional_P4_error']/check['fractional_P4_error']-1)<2e-4
                row.update(design=name,beta_iso=bias);result.append(row);allrows.append(row)
            good=all(r['positive_parallel_harmonics'] for r in result)
            var=np.diag([(r['fractional_P4_error'] or 0.)**2 for r in result])
            # Multiplicative common gains at each epoch cancel exactly.
            # Illustrative log-k tilts at each epoch have 0.005 rms and 0.5 correlation.
            T=np.array([[np.log(15),0],[0,0],[0,np.log(15)],[0,0]])
            extra=T@(.005**2*np.array([[1,.5],[.5,1]]))@T.T
            casesout.append(dict(design=name,area_km2=area,hours=hrs,mask=mask,thermal_noise=noise,
                beta_iso=bias,bandwidth_MHz=bw/1e6,all_bins_accessible=good,sigma_log_D4_stat=float(np.sqrt(weights@var@weights)) if good else None,
                sigma_log_D4_including_tilt=float(np.sqrt(weights@(var+extra)@weights)) if good else None,
                sigma_log_D4_tilt_only=float(np.sqrt(weights@extra@weights)),
                ideal_full_sky_sigma=float(np.sqrt(sum(r['fractional_P4_error']**2*bg[r['z']]['beam_sr']/(4*np.pi) for r in result))) if good and not noise else None))
    write_rows(OUTDIR/'bands.csv',allrows);write_rows(OUTDIR/'designs.csv',casesout)
if __name__=='__main__':main()
