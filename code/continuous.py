"""Sample the joint continuous sharpness and cosmological posterior by
reweighting direct likelihoods at stratified draws from the reference chain.
Each draw gets new primary spectra and its own baryon-velocity transfers."""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
import json
import numpy as np
from common import EARLY, OUT,write_rows,write_json
import run_class
import joint
from forecast import one,NAMES
base_coefficients=run_class.coefficients
def coeff(model):
    if model.startswith('Continuous_'):
        den=float(model.split('_')[1])
        return 1/den,1.001
    return base_coefficients(model)
def jobs():
    out=[]
    for c in range(1,5):
        path=EARLY/'results/chain_sharp_refined'/f'chain_{c}.csv'
        chain=list(csv.DictReader(path.open()))
        rng=np.random.default_rng(np.random.SeedSequence([20261130,3105,c]))
        # Independent prior draw with stratification in u in every chain.
        ru=np.random.default_rng(np.random.SeedSequence([20261130,51923,c]))
        us=10+6*(ru.permutation(16)+ru.uniform(size=16))/16
        for j,u in enumerate(us):
            step=int(rng.integers(17+8*j,25+8*j));row=chain[step-1]
            out.append((c,step,float(u),[float(row[k]) for k in NAMES],float(row['deviance'])))
    return out
def solve(task):
    c,s,u,x,d0=task
    joint.coefficients=run_class.coefficients=coeff
    den=2**u;m='Continuous_'+repr(den);tag=f'c{c}-s{s}'
    dest=OUT/'continuous'/tag
    data=joint.features(m,x,out=dest/'primary')
    blocks,mag=joint.residuals(data,x[6]);bs=[float(v@v) for v in blocks];D=sum(bs)
    row=one((m,tag,x,'continuous'))
    out=dict(chain=c,step=s,log2_inverse_lambda=u,inverse_lambda=den,D_anchor=d0,D=D,
             log_weight=-.5*(D-d0),D4_k3=row['D4_k3'],D4_k2=row['D4_k2'],D4_k1=row['D4_k1'],
             **dict(zip(NAMES,x)),MB=mag,rd=data[-2],H0=data[-1])
    out.update(dict(zip(['D_high','D_low','D_CC','D_SN','D_BAO','D_cal'],bs)))
    # Recheck historical anchor score independently once per chain.
    if task in anchor_tasks:
        baseline=joint.features('SCFT-4096-1000',x,out=dest/'anchor')
        b,_=joint.residuals(baseline,x[6])
        out['anchor_replay_difference']=sum(float(v@v) for v in b)-d0
    else:out['anchor_replay_difference']=None
    write_json(dest/'row.json',out);return out
anchor_tasks=jobs()[::16]
def summary(rows):
    l=np.array([r['log_weight'] for r in rows]);w=np.exp(l-l.max());w/=w.sum()
    def quant(k):
        values=np.array([r[k] for r in rows]);order=np.argsort(values);p=np.cumsum(w[order])
        return [float(values[order[np.searchsorted(p,t)]]) for t in [.05,.5,.95]]
    return dict(n=len(w),weight_ess=1/float(w@w),max_weight=float(max(w)),
         log_mean_weight=float(l.max()+np.log(np.exp(l-l.max()).mean())),
         D4_k3_q05_q50_q95=quant('D4_k3'),u_q05_q50_q95=quant('log2_inverse_lambda'),
         D4_k3_mean=float(w@np.array([r['D4_k3'] for r in rows])))
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--workers',type=int,default=4);a=ap.parse_args()
    tasks=jobs()
    with ProcessPoolExecutor(a.workers) as pool:
        rows=[]
        for r in pool.map(solve,tasks):
            rows.append(r);write_rows(OUT/'continuous/draws.csv',rows)
            print(r['chain'],r['step'],r['log2_inverse_lambda'],r['D4_k3'],flush=True)
    by_prior={}
    for low in [10,12,14]:
        rr=[r for r in rows if r['log2_inverse_lambda']>=low]
        by_prior[str(low)]={'all':summary(rr),'omit_chain':[summary([r for r in rr if r['chain']!=c]) for c in range(1,5)]}
    write_json(OUT/'continuous/summary.json',by_prior)
