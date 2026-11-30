"""Verify the published aggregates from row-level tables and raw solver files.

Run with SCFT_EARLY, or prepare the recovered inputs first. This audit does
not run CLASS or use the optimizer cache.
"""
import csv
from collections import Counter
from fractions import Fraction
import json
from math import comb
import re
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import logsumexp
from common import OUT, write_json, write_rows
from joint import measured_features, residuals
from holdout import bandpowers

def read(path):
    return json.loads((OUT/path).read_text())

def csvrows(path):
    with (OUT/path).open() as f:
        return list(csv.DictReader(f))

def near(measured, stored, *, atol=2e-11, rtol=0):
    np.testing.assert_allclose(measured,stored,rtol=rtol,atol=atol)

def transfer_ratio(folder):
    with (folder/'distance_predictions.dat').open() as f:
        H=float(f.readline().split()[4])
    ratios=[]
    for i,z in enumerate([80,50],1):
        path=folder/f'spectra_z{i}_tk.dat'
        with path.open() as f:
            assert f'z={z}' in f.readline()
            header=next(line for line in f if '1:k' in line)
        col={a:int(b)-1 for b,a in re.findall(r'(\d+):([^\s]+)',header)}['t_b']
        data=np.loadtxt(path);k=data[:,0]*(H/100);keep=(k>.1)&(k<3.9)
        vel=data[keep,col]
        assert np.all(np.sign(vel)==np.sign(vel[0]))
        sp=CubicSpline(np.log(k[keep]),np.log(np.abs(vel)))
        ratios.append(np.exp(sp(np.log([1.,2.,3.]))-sp(np.log(.2))))
    return (ratios[1]/ratios[0])**2

def primary(folder,cal):
    cl=np.loadtxt(folder/'spectra_cl_lensed.dat')
    f=measured_features(cl,folder/'distance_predictions.dat')
    r,_=residuals(f,cal)
    return sum(float(x@x) for x in r),cl

def main():
    report={}
    g=read('galaxies/summary.json')
    members=csvrows('galaxies/galaxy_level.csv')
    curves=csvrows('galaxies/observed_and_predicted_curves.csv')
    assert len(members)==149 and len(curves)==3137
    selected=[r['name'] for r in members if r['cohort']=='evaluation29']
    assert len(selected)==29 and sum(r['name'] in selected for r in curves)==298
    err={}
    for m,stats in g['full_curves'].items():
        vals={row['name']:[] for row in members}
        for row in curves:
            vals[row['name']].append(np.log10(float(row[m])/float(row['Vobs']))**2)
        mse={name:np.mean(v) for name,v in vals.items()}
        for group,result in [(selected,'RMS_evaluation'),([r['name'] for r in members if r['name'] not in selected],'RMS_training')]:
            near(np.sqrt(np.mean([mse[n] for n in group])),stats[result],atol=4e-15)
        err[m]=np.array([mse[n] for n in selected])
    wins=int(np.count_nonzero(err['clock']<err['median_NFW']))
    probability=Fraction(2*sum(comb(29,i) for i in range(wins,30)),2**29)
    assert wins==22 and str(probability)==g['full_curves']['median_NFW']['two_sided_sign_p']
    ki=csvrows('galaxies/KiDS_bin_influence.csv')
    r=np.array([float(x['predicted'])-float(x['observed']) for x in ki])
    C=np.loadtxt(OUT/'galaxies/KiDS_selected_covariance.csv',delimiter=',')
    p=np.linalg.inv(C)
    near(r@p@r,g['lensing']['D'],atol=2e-12)
    near((p@r)/np.sqrt(np.diag(p)),[float(q['conditional_fixed_a0_sigma']) for q in ki])
    report.update(galaxies=len(members),radii=len(curves),evaluation_galaxies=29,evaluation_radii=298,
                 clock_curve_wins_over_median_NFW=wins,exact_two_sided_sign_probability=str(probability),
                 sharp_profile_KiDS_chi2=float(r@p@r))

    fixed={}
    for mode,n in [('frozen',5),('refits',5),('posterior',128)]:
        rows=csvrows('forecast/'+mode+'.csv');assert len(rows)==n
        fixed[mode]=rows
        for row in rows:
            v=transfer_ratio(OUT/'forecast'/mode/row['model']/row['draw'])
            near(v,[float(row[f'D4_k{k}']) for k in [1,2,3]])
    history=csvrows('forecast/historical_position_recovery.csv')
    assert len(history)==128
    for row in history:
        if row['raw_folder']:
            near(transfer_ratio(OUT/'forecast'/row['raw_folder'])[-1],float(row['D4_k3']))
    report['historical_selected_states']=dict(Counter(r['status'] for r in history))
    report['fixed_profile_posterior_forecasts_checked']=len(fixed['posterior'])
    intervals=[]
    for m in ['GR','SCFT-4096-1000']:
        v=[float(r['D4_k3']) for r in fixed['posterior'] if r['model']==m]
        assert len(v)==64
        intervals.append(dict(model=m,n=len(v),**dict(zip(['min','q05','q50','q95','max'],
                              np.quantile(v,[0,.05,.5,.95,1]).tolist()))))
    write_rows(OUT/'forecast/intervals.csv',intervals)

    models={r['model']:float(r['D4_k3']) for r in fixed['refits']}
    comparisons=[]
    for model,d4 in models.items():
        fit=read(f'profile/{model}/fit.json');cal=fit['coordinates'][-1];entry=dict(model=model,D4_k3=d4)
        for precision in ['nominal','refined','fine']:
            path=OUT/'profile'/model/precision
            dev,sp=primary(path,cal)
            bands,lensing=bandpowers(sp,cal)
            scores=fit['checks'][precision] if precision!='fine' else read(f'profile/{model}/fine/score.json')
            near([dev,lensing],[scores['D'],scores['lensing_chi2']])
            np.testing.assert_allclose(bands,np.loadtxt(path/'lensing.csv',delimiter=',',skiprows=1),rtol=2e-13)
            entry[f'D_{precision}']=dev;entry[f'lensing_chi2_{precision}']=lensing
        comparisons.append(entry)
    gr=next(r for r in comparisons if r['model']=='GR')
    for row in comparisons:
        for p in ['nominal','refined','fine']:
            row['delta_D_'+p]=row['D_'+p]-gr['D_'+p]
    write_rows(OUT/'profile/comparison.csv',comparisons)
    report['refit_primary_spectrum_checks']=len(comparisons)*3

    joint=csvrows('continuous/draws.csv');assert len(joint)==64
    dq=[];cw=[]
    for row in joint:
        tag=f"c{row['chain']}-s{row['step']}"
        primary_folder=OUT/'continuous'/tag
        D,_=primary(primary_folder/'primary',float(row['A_cal']))
        near(D,float(row['D']),atol=2e-10)
        lw=(float(row['D_anchor'])-D)/2
        near(lw,float(row['log_weight']),atol=2e-10)
        if row['anchor_replay_difference']:
            d0,_=primary(primary_folder/'anchor',float(row['A_cal']))
            near(d0-float(row['D_anchor']),float(row['anchor_replay_difference']))
        ds=transfer_ratio(OUT/'forecast/continuous'/('Continuous_'+row['inverse_lambda'])/tag)
        near(ds,[float(row[f'D4_k{k}']) for k in [1,2,3]])
        dq.append(ds[-1]);cw.append(lw)
    summary=read('continuous/summary.json')
    for low in [10,12,14]:
        for omit in [0,1,2,3,4]:
            idx=[i for i,r in enumerate(joint) if float(r['log2_inverse_lambda'])>=low and int(r['chain'])!=omit]
            dev=np.array(cw)[idx];z=np.array(dq)[idx]
            w=np.exp(dev-logsumexp(dev))
            s=summary[str(low)]['all'] if not omit else summary[str(low)]['omit_chain'][omit-1]
            near([1/np.dot(w,w),max(w),logsumexp(dev)-np.log(len(w))],[s['weight_ess'],s['max_weight'],s['log_mean_weight']],atol=4e-11)
            order=np.argsort(z);cdf=np.cumsum(w[order])
            near(z[order][np.searchsorted(cdf,[.05,.5,.95])],s['D4_k3_q05_q50_q95'])
    report['continuous_profile_primary_and_velocity_pairs_checked']=len(joint)

    arrays=csvrows('survey/designs.csv')
    assert all(r['all_bins_accessible']=='False' for r in arrays if float(r['bandwidth_MHz'])==.5)
    for case in arrays:
        if case['all_bins_accessible']!='True':continue
        bands=[r for r in csvrows('survey/bands.csv') if r['design']==case['design']
               and r['beta_iso']==case['beta_iso'] and r['bandwidth_MHz']==case['bandwidth_MHz']]
        stat=sum(float(r['fractional_P4_error'])**2 for r in bands)**.5
        near(stat,float(case['sigma_log_D4_stat']),atol=2e-14,rtol=3e-15)
    report['four_band_design_cases_checked']=len(arrays)
    assert set(read('algebra/residuals.json').values())=={'0'}
    for case in read('spin/summary.json'):
        data=csvrows('spin/'+case['galaxy']+'.csv')
        assert len(data)==801
        j=np.array([float(r['jequator_kpc_neg2']) for r in data])
        t=np.array([float(r['odd_optical_ss_kpc_neg2'])+float(r['odd_optical_tt_kpc_neg2']) for r in data])
        near(t,-4*j,atol=1e-27)
        assert case['boundary_flux']==0 and case['continuum_speed_over_c_upper_bound']<.000643
    for tag in ['finite_published_example','cold_example','shape_matched']:
        tagdir=OUT/'DBI/crosscheck'/tag
        rr=read(f'DBI/crosscheck/{tag}/check.json')
        for impl in ['clock','fluid']:
            dd,_=primary(tagdir/'refined'/impl,rr['coordinates'][-1]);near(dd,rr['D_'+impl],atol=1e-8)
            near(transfer_ratio(tagdir/'transfer'/impl),rr['D4_'+impl][1:])
    report['independent_DBI_formulation_pairs_checked']=3
    report['all_checks_passed']=True
    write_json(OUT/'verification.json',report)
    print(json.dumps(report,indent=2))
if __name__=='__main__':
    main()
