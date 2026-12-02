"""Carry a rotation-only acceleration fit into the seven KiDS lensing bins."""
import json
import math
import numpy as np
from scipy.constants import parsec
from scipy.optimize import brentq
from fields import (INPUT, OUTPUT, KPC, GM_SUN, A_LENS, read_disks, strength, mu,
                    mu_derivative, stack_acceleration, write_csv)


def sample(disks):
    owner = np.repeat(np.arange(len(disks)), [len(d.radii) for d in disks])
    counts = np.bincount(owner)
    s = np.concatenate([np.hypot(d.radii,d.b) for d in disks])
    radius = np.concatenate([d.radii for d in disks])
    gm = np.repeat([d.gm for d in disks],counts)
    observed = np.concatenate([d.vobs for d in disks])
    training = np.array([d.training for d in disks])
    def stats(a0):
        field = strength(gm*1.e6/(KPC*a0*s*s))
        predicted = radius*np.sqrt(a0*KPC*field/(s*1.e6))
        e = np.log10(predicted/observed)
        slope = field*mu_derivative(field)/mu(field)
        d2 = e*slope/((1+slope)*math.log(10))
        return (np.bincount(owner,weights=e*e)/counts,
                np.bincount(owner,weights=d2)/counts)
    return stats,training


def lens_data():
    data=np.loadtxt(INPUT/"Fig-4-5-C1_RAR-KiDS-isolated_Nobins.txt")
    raw=np.loadtxt(INPUT/"Fig-4-5-C1_RAR-KiDS-isolated_covmatrix.txt")
    units=4*GM_SUN/parsec**2
    keep=data[:,0]>=1.e-13
    cov=(raw[:,4]/raw[:,6]).reshape(len(data),len(data))*units**2
    return data[keep,0],data[keep,1]/data[keep,4]*units,cov[np.ix_(keep,keep)]


def main():
    rows=[]; bins=[]; loo=[]; gb,y,cov=lens_data()
    weights=np.linalg.inv(cov)
    for ml in (0.4,0.5,0.6):
        disks=list(read_disks(ml)); stats,training=sample(disks)
        assert len(disks)==149 and sum(training)==120
        def fit(mask):
            def score(logamp): return np.mean(stats(1.e-10*np.exp(logamp))[1][mask])
            return 1.e-10*np.exp(brentq(score,-3,3,xtol=4e-14))
        a=fit(training)
        linked=json.loads((INPUT/"lensing_calibration.json").read_text())["linked"]
        for method,a0 in [("rotation120",a),("lensing7",A_LENS),("linked",linked)]:
            e2,gradient=stats(a0)
            pred=np.array([stack_acceleration(g,a0) for g in gb])
            r=pred-y
            rows.append(dict(stellar_ml=ml,scale_source=method,a0_m_s2=a0,
                         a0_over_cHd=a0/linked,rotation120_RMS_dex=np.sqrt(e2[training].mean()),
                         rotation29_RMS_dex=np.sqrt(e2[~training].mean()),KiDS7_chi2=r@weights@r,
                         mean_gradient_training=np.mean(gradient[training])))
            if ml==0.5:
                def bin_row(i):
                    return dict(scale_source=method,bin=i+1,gbar_m_s2=gb[i],measurement_m_s2=y[i],
                                prediction_m_s2=pred[i],conditional_residual=(weights@r)[i]/np.sqrt(weights[i,i]))
                bins.extend(bin_row(i) for i in range(len(gb)))
        if ml==0.5:
            for i in np.flatnonzero(training):
                mask=training.copy();mask[i]=False
                loo.append(dict(omitted=disks[i].name,rotation119_a0_m_s2=fit(mask)))
    assert abs(next(r["KiDS7_chi2"] for r in rows if r["scale_source"]=="lensing7")-27.75908999701996)<1e-7
    assert abs(next(r["KiDS7_chi2"] for r in rows if r["scale_source"]=="linked")-592.2388336820496)<1e-6
    write_csv("cross_calibration.csv",rows);write_csv("cross_calibration_bins.csv",bins)
    write_csv("rotation_delete_one.csv",loo)
    print(json.dumps(rows,indent=2))

if __name__=="__main__": main()
