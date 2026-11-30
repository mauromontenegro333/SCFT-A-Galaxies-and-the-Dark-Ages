"""Direct matched likelihood refits at four fixed sharpnesses and in GR.
Each model gets the same local algorithm at the same numerical precision.
The raw CLASS, likelihood and reconstructed-lensing products at the retained
coordinates are written independently of the optimizer's feature cache.
"""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.linalg import lstsq
from common import EARLY, OUT, write_json
from joint import features, residuals, LO, HI, STEPS
from holdout import bandpowers

REFINED = dict(start_large_k_at_tau_h_over_tau_k=.035, start_small_k_at_tau_c_over_tau_h=.00075,
    tol_perturbations_integration=2.e-6, l_max_g=32, l_max_pol_g=24, l_max_ur=38,
    l_linstep=20, l_logstep=1.07)
MODELS = ["GR", "SCFT-1024-1000", "SCFT-4096-1000", "SCFT-16384-1000", "SCFT-65536-1000"]
def evaluate(task):
    model, x, settings, nodes = task
    data = features(model, x, settings=settings, nodes=nodes)
    blocks, mag = residuals(data, x[6])
    return np.concatenate(blocks)
def fit(model, pool, iterations):
    path = OUT/"profile"/model
    path.mkdir(parents=True, exist_ok=True)
    seed = model if model == "GR" else "SCFT-4096-1000"
    x = np.array(json.loads((EARLY/"results"/("fit_"+seed)/"fit.json").read_text())["x"])
    # Direct high-precision objective; use a nominal Jacobian preconditioner.
    # It is recomputed at each iteration and only a direct decrease is retained.
    def objective(xs):
        return list(pool.map(evaluate, [(model, y, REFINED, 12289) for y in xs]))
    r = objective([x])[0]
    history = []
    for it in range(iterations):
        tasks = [(model, x + s*d, {}, 2049) for d in np.diag(STEPS) for s in [-1,1]]
        jac = list(pool.map(evaluate,tasks))
        J = np.column_stack([(jac[2*i+1]-jac[2*i])/2 for i in range(7)])
        u = lstsq(J,-r)[0]
        dx = STEPS*u
        trials = [np.clip(x+a*dx, LO+1e-10, HI-1e-10) for a in [1,.5,.25]]
        rs = objective(trials)
        base = float(r@r); scores = [float(v@v) for v in rs]
        history.append(dict(x=x.tolist(), deviance=base, step=dx.tolist(),
                         candidates=[y.tolist() for y in trials], trial_scores=scores))
        idx = int(np.argmin(scores))
        print(model,it,base,scores,flush=True)
        if scores[idx]>=base: break
        x,r = trials[idx],rs[idx]
        if base-scores[idx]<.005: break
    out = {"model":model,"coordinates":x.tolist(),"history":history,"checks":{}}
    for name,settings,nodes in [("nominal",{},2049),("refined",REFINED,12289)]:
        dest = path/name
        data = features(model,x,out=dest,settings=settings,nodes=nodes)
        np.save(dest/"likelihood_features.npy",data)
        blocks,mag=residuals(data,x[6])
        sp=np.loadtxt(dest/"spectra_cl_lensed.dat")
        rows,chi=bandpowers(sp,x[6])
        np.savetxt(dest/"lensing.csv",rows,delimiter=",",header="Lmin,Lmax,Lmean,observed,error,raw,response,predicted",comments="")
        bs=[float(v@v) for v in blocks]
        out["checks"][name]=dict(D=sum(bs),blocks=bs,lensing_chi2=float(chi),MB=float(mag),rd=float(data[-2]),H0=float(data[-1]))
    write_json(path/"fit.json",out)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--workers",type=int,default=5);p.add_argument("--iterations",type=int,default=3)
    p.add_argument("--models",nargs="+",choices=MODELS,default=MODELS);a=p.parse_args()
    with ProcessPoolExecutor(a.workers) as pool:
        for m in a.models:fit(m,pool,a.iterations)
