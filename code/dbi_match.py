"""Match the reference SCFT-A D4 with a finite relativistic khronon coefficient
at the matched GR parameter coordinates. Primary observations are scored only
after the transfer statistic is matched. This is a degeneracy test."""
import json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from common import OUT,EARLY,write_json,write_rows
from dbi import solve
def calc(args):
    u,x,path=args
    return solve(2**u,x,'transfer',path)['D4'][-1]
def main():
    root=OUT/'DBI/shape_match';root.mkdir(parents=True,exist_ok=True)
    x=json.loads((EARLY/'results/fit_GR/fit.json').read_text())['x']
    from csv import DictReader
    rows=list(DictReader((OUT/'forecast/frozen.csv').open()))
    target=float(next(r for r in rows if r['model']=='SCFT-4096-1000')['D4_k3'])
    tests={}
    def put(u,d):
        tests[u]=d
        write_rows(root/'search.csv',[dict(log2_lambda_D=u,lambda_D=2**u,D4=d,difference=d-target) for u,d in sorted(tests.items())])
    zero=json.loads((OUT/'DBI/crosscheck/finite_published_example/check.json').read_text())['D4_clock'][-1]
    high=json.loads((OUT/'DBI/lambda_1e+12/summary.json').read_text())['forecast']['D4'][-1]
    put(0.,zero);put(np.log2(1e12),high)
    with ProcessPoolExecutor(2) as pool:
        grid=[2.,6.,12.,20.]
        for u,d in zip(grid,pool.map(calc,[(u,x,root/f'transfer_{u:.12f}') for u in grid])):put(u,d)
    for _ in range(10):
        best=min(tests,key=lambda u:abs(tests[u]-target))
        if abs(tests[best]-target)<1.e-5:break
        pairs=[(a,b) for a,b in zip(sorted(tests)[:-1],sorted(tests)[1:]) if (tests[a]-target)*(tests[b]-target)<=0]
        a,b=min(pairs,key=lambda ab:ab[1]-ab[0])
        u=a+(b-a)*(target-tests[a])/(tests[b]-tests[a])
        put(u,calc((u,x,root/f'transfer_{u:.12f}')))
    best=min(tests,key=lambda u:abs(tests[u]-target))
    primary=solve(2**best,x,'refined',root/'primary')[1]
    from dbi_crosscheck import cross
    cross(2**best,x,'shape_matched')
    write_json(root/'summary.json',dict(lambda_D=2**best,target=target,D4=tests[best],difference=tests[best]-target,primary=primary))
if __name__=='__main__':main()
