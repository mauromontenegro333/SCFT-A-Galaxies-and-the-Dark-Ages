"""Make the three revision figures from the delivered row-level tables."""
import argparse
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from common import ROOT,OUT
FIG=ROOT/'manuscript/figures'
INK='#172a3c';BLUE='#245f8b';TEAL='#008477';RUST='#b65032'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.labelcolor':INK,
                     'text.color':INK,'axes.edgecolor':'#8c979f','axes.spines.top':False,
                     'axes.spines.right':False,'pdf.fonttype':42,'savefig.bbox':'tight'})
def curve():
    a=pd.read_csv(OUT/'galaxies/galaxy_level.csv');a=a[a.cohort=='evaluation29'].copy()
    a['nfw']=a.median_NFW_curve_MSE_dex2-a.clock_curve_MSE_dex2
    a['core']=a.fully_cored_curve_MSE_dex2-a.clock_curve_MSE_dex2
    a=a.sort_values('nfw');y=np.arange(len(a))
    f,ax=plt.subplots(figsize=(6.8,5.5),layout='constrained')
    ax.axvline(0,color=INK,lw=.8)
    ax.hlines(y,a.core,a.nfw,color='#c4cbd1',lw=1)
    ax.scatter(a.nfw,y,s=20,c=BLUE,label='Median NFW',zorder=2)
    ax.scatter(a.core,y,s=19,marker='s',c=RUST,label='Fully cored',zorder=2)
    ax.set_yticks(y,labels=a.name,fontsize=6.7);ax.tick_params(axis='y',length=0)
    ax.set_xlabel('Halo minus clock mean squared log-speed error (dex²)')
    ax.legend(loc='lower right',frameon=False)
    ax.grid(axis='x',alpha=.15);f.savefig(FIG/'curve_audit.pdf');plt.close(f)
def spin():
    a=pd.read_csv(OUT/'spin/DDO154.csv');xx=a.r_kpc/1.48
    f,axes=plt.subplots(1,2,figsize=(7,2.8),layout='constrained')
    ax,b=axes;ax.plot(xx,a.v_phi_kms,color=TEAL,lw=2)
    ax.set_ylabel('Equatorial matter speed (km/s)')
    for key,lab,color in [('odd_optical_ss_kpc_neg2','Radial screen',BLUE),('odd_optical_tt_kpc_neg2','Polar screen',RUST)]:
        b.plot(xx,a[key]*1e13,label=lab,color=color,lw=1.8)
    b.set_ylabel(r'Optical tidal difference ($10^{-13}$ kpc$^{-2}$)')
    b.legend(frameon=False,fontsize=8)
    for ax in axes:
        ax.axhline(0,color=INK,lw=.6);ax.set(xlabel=r'Radius $r/r_c$',xlim=(0,1));ax.grid(axis='y',alpha=.15)
    f.savefig(FIG/'spin_optics.pdf');plt.close(f)
def cosmology():
    ds=pd.read_csv(OUT/'continuous/draws.csv')
    fits={p.parent.name:json.loads(p.read_text()) for p in (OUT/'profile').glob('*/fit.json')}
    fine={p.parents[1].name:json.loads(p.read_text())['D'] for p in (OUT/'profile').glob('*/fine/score.json')}
    f,(a,b)=plt.subplots(1,2,figsize=(7,2.95),layout='constrained')
    m=[f'SCFT-{2**i}-1000' for i in [10,12,14,16]]
    for key,lab,col,mark in [('nominal','Nominal','#979fa6','s'),('refined','Refined',BLUE,'o'),('fine','Fine',RUST,'^')]:
        score=lambda k:fine[k] if key=='fine' else fits[k]['checks'][key]['D']
        a.plot([10,12,14,16],[score(k)-score('GR') for k in m],label=lab,color=col,marker=mark,ms=4)
    a.axhline(0,color=INK,lw=.6);a.set_ylabel(r'Primary $D-D_{\Lambda\mathrm{CDM}}$');a.legend(frameon=False,fontsize=8)
    w=np.exp(ds.log_weight-ds.log_weight.max());b.scatter(ds.log2_inverse_lambda,ds.D4_k3,s=32*w,color=TEAL,alpha=.72,lw=0)
    g=pd.read_csv(OUT/'forecast/refits.csv');g=float(g[g.model=='GR'].D4_k3.iloc[0])
    b.axhline(g,ls='--',color=INK,lw=.85,label='Matched ΛCDM');b.legend(frameon=False,fontsize=8)
    b.set_ylabel(r'21-cm double ratio $\mathcal{D}_4$')
    for ax in (a,b):ax.set(xticks=[10,12,14,16],xlabel=r'$\log_2(1/\lambda)$');ax.grid(axis='y',alpha=.15)
    f.savefig(FIG/'continuous_profile.pdf');plt.close(f)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--partial',action='store_true');args=p.parse_args()
    curve();spin()
    if not args.partial:cosmology()
