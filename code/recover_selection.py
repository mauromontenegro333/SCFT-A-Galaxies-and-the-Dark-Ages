"""Recover each historical forecast whose selected chain state is present.
Every one of the original 128 positions receives an explicit provenance row.
A raw forecast with identical physical inputs may be directly reused."""
import csv,json
from concurrent.futures import ProcessPoolExecutor
from common import EARLY,RECOVERY,OUT,write_rows
from forecast import NAMES,one
def main():
    fixed=list(csv.DictReader((OUT/'forecast/posterior.csv').open()))
    cache={(r['model'],tuple(float(r[k]) for k in NAMES)):r for r in fixed}
    orig=list(csv.DictReader((RECOVERY/'later_run/results/forecast_posterior/selection.csv').open()))
    pending=[];meta=[];ready=[]
    for s in orig:
        m=s['model'];c=int(s['chain']);step=int(s['chosen_step'])
        folder='chain_GR' if m=='GR' else 'chain_sharp_refined'
        chain=list(csv.DictReader((EARLY/'results'/folder/f'chain_{c}.csv').open()))
        key=f'c{c}-s{step}';label='original-positions'
        status='state unavailable';D=None;raw=None
        if len(chain)>=step:
            x=[float(chain[step-1][k]) for k in NAMES];eq=cache.get((m,tuple(x)))
            if eq:
                status='same parameters in new direct solve';D=float(eq['D4_k3'])
                raw=f"posterior/{m}/{eq['draw']}"
            else:
                pending.append((m,key,x,label));status='direct replay of surviving state'
                raw=f'{label}/{m}/{key}'
        meta.append(dict(model=m,chain=c,original_step=step,status=status,raw_folder=raw,D4_k3=D))
    with ProcessPoolExecutor(3) as pool:
        results={(r['model'],r['draw']):r for r in pool.map(one,pending)}
    for r in meta:
        key=(r['model'],f"c{r['chain']}-s{r['original_step']}")
        if key in results:r['D4_k3']=results[key]['D4_k3']
    write_rows(OUT/'forecast/historical_position_recovery.csv',meta)
if __name__=='__main__':main()
