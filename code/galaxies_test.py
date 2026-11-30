"""Rebuild the 149 SPARC predictions. Fit any additional population parameters
only on the 120 catalogue-flat-speed systems. Score full curves with one
weight per galaxy. Retain individual data points and every applied prediction.
"""
import csv
from fractions import Fraction
import json
from math import comb
import numpy as np
from scipy.constants import G
from scipy.optimize import brentq, minimize, minimize_scalar
from scipy.stats import chi2
from common import EARLY, OUT, RECOVERY, write_rows, write_json
import galaxies as g
from galaxy_halos import stellar_mass, nfw
from model import DATA
DEST=OUT/"galaxies"
def rms(x):return np.sqrt(np.mean(np.square(x),axis=0))
def paired(a,b,idx):
    return np.sqrt(np.mean(b[idx],axis=1))-np.sqrt(np.mean(a[idx],axis=1))
def lensing():
    from scipy.constants import parsec
    data=np.loadtxt(DATA/'Fig-4-5-C1_RAR-KiDS-isolated_Nobins.txt')
    raw=np.loadtxt(DATA/'Fig-4-5-C1_RAR-KiDS-isolated_covmatrix.txt')
    scale=4*G*g.MSUN/parsec**2
    cov=(raw[:,4]/raw[:,6]).reshape(len(data),len(data))*scale**2
    mask=data[:,0]>=1e-13
    cov=cov[np.ix_(mask,mask)]
    gb=data[mask,0];y=data[mask,1]/data[mask,4]*scale
    def project(a):return np.array([g.projection(x,a) for x in gb])
    def score(a):
        r=project(a)-y
        return float(r@np.linalg.solve(cov,r))
    a,lo,hi,D=g.scale_fit(score)
    pred=project(a);r=pred-y;P=np.linalg.inv(cov)
    t=(P@r)/np.sqrt(np.diag(P))
    rows=[]
    for i in range(len(y)):
        keep=np.arange(len(y))!=i
        c=cov[np.ix_(keep,keep)]
        def sub(a0):
            d=project(a0)[keep]-y[keep]
            return float(d@np.linalg.solve(c,d))
        fit=minimize_scalar(lambda l:sub(np.exp(l)),bounds=(np.log(1e-12),np.log(3e-9)),method='bounded')
        anew=float(np.exp(fit.x))
        res=project(anew)-y
        innovation=float((P@res)[i]/np.sqrt(P[i,i]))
        rows.append(dict(gbar=gb[i],observed=y[i],predicted=pred[i],sigma=np.sqrt(cov[i,i]),
                 marginal_prediction_minus_data_sigma=r[i]/np.sqrt(cov[i,i]),
                 conditional_fixed_a0_sigma=t[i],fixed_a0_deletion_delta_D=t[i]**2,
                 other_six_fitted_a0=anew,other_six_min_chi2=fit.fun,
                 conditional_heldout_residual_sigma=innovation))
    write_rows(DEST/'KiDS_bin_influence.csv',rows)
    np.savetxt(DEST/'KiDS_selected_covariance.csv',cov,delimiter=',')
    return dict(a0=a,lo=lo,hi=hi,D=D,df=6,p_chi2=float(chi2.sf(D,6)))
def main():
    DEST.mkdir(parents=True,exist_ok=True)
    g.S_NEWTON=1000
    from scipy.integrate import quad
    g.TIP_AMPLITUDE=quad(lambda v:g.mu(g.TIP*np.sqrt(v))-g.base_tip(v),0,4,epsabs=1e-22)[0]/quad(lambda v:g.bump(v/4),0,4)[0]
    lk=lensing()
    # For the literal replay retain the originally frozen calibration.
    a=json.loads((EARLY/'results/galaxy_SCFT-4096-1000/prediction.json').read_text())['calibrated']
    aqual=json.loads((EARLY/'results/galaxy_mond/summary.json').read_text())['simple']['calibrated_a0']
    x=json.loads((EARLY/'results/fit_GR/fit.json').read_text())['x']
    fb=x[2]/(x[1]+x[2])
    S=[];curves=[]
    for line in (DATA/'SPARC_Lelli2016c.mrt').read_text().splitlines()[98:]:
        if not line.strip():continue
        s=line.split();name=s[0]
        if float(s[5])<=30 or int(s[17]) not in [1,2]:continue
        train=float(s[15])>0 and float(s[16])>0
        raw=np.loadtxt(DATA/'SPARC_rotmod'/(name+'_rotmod.dat'))
        r=raw[:,0]*g.KPC;v=raw[:,1];e=raw[:,2]
        assert np.all(v>0) and np.all(np.diff(r)>0)
        stars=.5*float(s[7])*1e9;mb=(stars+1.33*float(s[13])*1e9)*g.MSUN
        m200=10**brentq(lambda lm:np.log10(stellar_mass(10**lm)/stars),7,18)
        vk=lambda b:G*mb*r*r/(r*r+(b*g.KPC)**2)**1.5/1e6
        vb=raw[:,3]*abs(raw[:,3])+.5*(raw[:,4]*abs(raw[:,4])+raw[:,5]*abs(raw[:,5]))
        b=minimize_scalar(lambda b:np.mean((vk(b)-vb)**2),bounds=(.01,100),method='bounded').x
        h=np.hypot(r,b*g.KPC);gn=G*mb/h**2
        sc=.001*r*np.sqrt(a*np.array([g.field(n/a) for n in gn])/h)
        # Analytic inversion of s^2/(1+s)=g_N/a0 for simple AQUAL.
        aq=.001*r*np.sqrt((gn+np.sqrt(gn**2+4*gn*aqual))/(2*h))
        vv=vk(b)
        halo=np.sqrt(vv+nfw(m200,r,x[0],fb,0))
        re=float(s[9])*g.KPC
        S.append(dict(name=name,cohort='training120' if train else 'evaluation29',
              Rlast_kpc=raw[-1,0],Vlast=v[-1],eVlast=e[-1],b_kpc=b,Reff_kpc=float(s[9]),
              M200_solar=m200,Vclock=sc[-1],Vnfw=halo[-1],VsimpleAQUAL=aq[-1],
              eclock_dex=np.log10(sc[-1]/v[-1]),enfw_dex=np.log10(halo[-1]/v[-1]),
              eaqual_dex=np.log10(aq[-1]/v[-1]),n_radii=len(v)))
        curves.append(dict(name=name,train=train,r=r,v=v,e=e,sc=sc,aq=aq,halo=halo,m=m200,
                           vb=vb,vk=vv,re=re,gn=gn,height=h))
    train=np.array([c['train'] for c in curves]);test=~train
    assert train.sum()==120 and test.sum()==29
    R=np.concatenate([c['r'] for c in curves]);V=np.concatenate([c['v'] for c in curves])
    owner=np.repeat(np.arange(len(S)),[len(c['r']) for c in curves])
    cnt=np.bincount(owner)
    def stack(key):return np.concatenate([np.broadcast_to(c[key],c['r'].shape) for c in curves])
    vk,mm,re=stack('vk'),stack('m'),stack('re')
    def core(q):
        shift,n=q
        vh2=nfw(mm,R,x[0],fb,shift)*np.tanh(R/(1.75*re))**n
        return np.sqrt(vk+vh2)
    def per_curve(pred):
        return np.bincount(owner,weights=np.log10(pred/V)**2)/cnt
    def loss(q):return np.mean(per_curve(core(q))[train])
    init=[(0,0),(0,.5),(0,1)]
    fits=[minimize(loss,q,method='L-BFGS-B',bounds=[(-.5,.5),(0,1)],options={'ftol':1e-14,'gtol':1e-10}) for q in init]
    best=min(fits,key=lambda z:z.fun)
    assert best.success
    models=dict(clock=stack('sc'),AQUAL=stack('aq'),median_NFW=stack('halo'),
                fully_cored=core((0,1)),trained_core=core(best.x))
    e2={k:per_curve(y) for k,y in models.items()}
    # All positive observed speeds and radii are scored for all prescriptions.
    radial=[];i=0
    for j,c in enumerate(curves):
        for q in range(len(c['r'])):
            row=dict(name=c['name'],cohort=S[j]['cohort'],r_kpc=c['r'][q]/g.KPC,
                     Vobs=c['v'][q],eV=c['e'][q],Vbar_catalogue_signed_squared=c['vb'][q],
                     Vbar_Kuzmin_squared=c['vk'][q])
            row.update({k:y[i] for k,y in models.items()});radial.append(row);i+=1
        S[j].update({k+'_curve_MSE_dex2':v[j] for k,v in e2.items()})
    write_rows(DEST/'observed_and_predicted_curves.csv',radial)
    write_rows(DEST/'galaxy_level.csv',S)
    idx=np.random.default_rng(20261129).integers(29,size=(20000,29))
    point=np.array([[s[k] for k in ['eclock_dex','enfw_dex','eaqual_dex']] for s in S])
    te=point[test];w=int(np.sum(abs(te[:,0])<abs(te[:,1])))
    boot=paired(te[:,0]**2,te[:,1]**2,idx)
    stats=dict(n=29,wins=w,sign_p=str(Fraction(2*sum(comb(29,i) for i in range(30-w)),2**29)),
       rms=rms(te).tolist(),median=np.median(te,axis=0).tolist(),paired_bootstrap=np.quantile(boot,[.025,.975]).tolist(),
       NFW_minus_clock_RMS=float(rms(te[:,1])-rms(te[:,0])))
    # Predictive log density test, fixed mean and fitted intrinsic dispersion;
    # train both error models on the same galaxies, use the same measured speed errors.
    sigma=np.array([s['eVlast']/s['Vlast']/np.log(10) for s in S])
    logp=[];disps=[]
    for d in point.T:
        def nll(s):
            var=sigma[train]**2+s*s
            return np.sum(.5*(np.log(2*np.pi*var)+d[train]**2/var))
        sig=minimize_scalar(nll,bounds=(1.e-6,.6),method='bounded',options={'xatol':1e-12}).x
        var=sigma[test]**2+sig**2
        logp.append(-.5*(np.log(2*np.pi*var)+d[test]**2/var));disps.append(sig)
    diff=logp[0]-logp[1]
    stats.update(mean_log_score_gain=float(diff.mean()),score_interval=np.quantile(diff[idx].mean(1),[.025,.975]).tolist(),
                 training_dispersions=disps)
    orig=json.loads((RECOVERY/'later_run/results/galaxy_test.json').read_text())
    stats['max_archived_RMS_discrepancy']=max(abs(rms(te)-orig['rms_dex']))
    assert stats['max_archived_RMS_discrepancy']<2e-9 and w==orig['clock_smaller_abs_error']
    full={}
    for k,d in e2.items():
        dv=paired(e2['clock'][test],d[test],idx)
        wins=int((d[test]>e2['clock'][test]).sum())
        smaller=min(wins,29-wins)
        sign=Fraction(2*sum(comb(29,t) for t in range(smaller+1)),2**29) if k!='clock' else None
        full[k]=dict(two_sided_sign_p=str(sign) if sign is not None else None,RMS_training=float(np.sqrt(d[train].mean())),RMS_evaluation=float(np.sqrt(d[test].mean())),
          wins_clock=int((d[test]>e2['clock'][test]).sum()),paired_RMS_delta_95=np.quantile(dv,[.025,.975]).tolist())
    write_json(DEST/'summary.json',dict(lensing=lk,reported_calibration_used=a,outer29=stats,
               full_curves=full,training_radii=int(cnt[train].sum()),evaluation_radii=int(cnt[test].sum()),
               core_rule=dict(delta_logc=float(best.x[0]),n=float(best.x[1]),rc_over_Reff=1.75)))
if __name__=='__main__':main()
