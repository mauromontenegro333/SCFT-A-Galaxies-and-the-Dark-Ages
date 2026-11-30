"""Relate the archived primary-likelihood cache to physical parameters and solver settings."""
import hashlib
import json
import os
from pathlib import Path
import numpy as np
from common import OUT, ROOT, write_rows
from profile import REFINED
from joint import STEPS
from forecast import NAMES
def main():
    cache=Path(os.environ.get("SCFT_CACHE",ROOT/"optimizer_cache"))
    found={}
    def put(model,x,settings,nodes,origin):
        x=np.asarray(x,dtype='<f8')
        key=hashlib.sha256(model.encode()+x[:6].tobytes()+json.dumps(settings,sort_keys=True).encode()+str(nodes).encode()).hexdigest()
        rel=f'{model}/{key}.npy'
        if (cache/rel).is_file() and rel not in found:
            found[rel]=dict(path=rel,model=model,nodes=nodes,settings=json.dumps(settings,sort_keys=True),
                             context=origin,**dict(zip(NAMES[:6],x)))
    for path in (OUT/'profile').glob('*/fit.json'):
        f=json.loads(path.read_text());m=f['model']
        for j,h in enumerate(f['history']):
            x=np.array(h['x'])
            put(m,x,REFINED,12289,f'iteration {j} base')
            for d in np.diag(STEPS):
                for sign in [-1,1]:put(m,x+sign*d,{},2049,f'iteration {j} Jacobian')
            for t in h['candidates']:put(m,t,REFINED,12289,f'iteration {j} line search')
        x=f['coordinates']
        put(m,x,{},2049,'retained nominal');put(m,x,REFINED,12289,'retained refined')
        fine=json.loads((path.parent/'fine/score.json').read_text())
        settings={k:v for k,v in fine.items() if k not in {'model','D','lensing_chi2','nodes'}}
        put(m,x,settings,fine['nodes'],'retained fine')
    for path in (OUT/'continuous').glob('c*/row.json'):
        r=json.loads(path.read_text());x=[r[k] for k in NAMES]
        put('Continuous_'+repr(r['inverse_lambda']),x,{},2049,'continuous '+path.parent.name)
        if r['anchor_replay_difference'] is not None:
            put('SCFT-4096-1000',x,{},2049,'anchor '+path.parent.name)
    missing={p.relative_to(cache).as_posix() for p in cache.glob('*/*.npy')}-found.keys()
    if missing:raise RuntimeError(f'Unindexed features: {sorted(missing)}')
    write_rows(OUT/'profile/feature_cache_index.csv',[found[k] for k in sorted(found)])
    print(len(found),'archived likelihood features indexed')
if __name__=='__main__':main()
