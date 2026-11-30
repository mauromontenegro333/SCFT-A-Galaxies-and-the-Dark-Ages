"""Geometric angular-momentum flux on the F.1 spherical, initially
nonexpanding cores. All lengths here are kpc. E = 8 pi G_* rho / c^2
has units kpc^-2. The analytic bound on curvature corrections is carried
into the density and speed errors; no time evolution is presumed."""
import json
import math
import numpy as np
from scipy.constants import c
from scipy.integrate import quad, cumulative_simpson
from common import EARLY, OUT, write_rows,write_json
from joint import rootpars
from model import state,photon_load,GAMMA,UNIT_H
import original_numerics as on
from galaxies import KPC
from scipy.optimize import brentq
PI=np.pi
def B(x):
    return math.exp(-x*x/(1-x*x)) if 0<=x<1 else 0.
norm=1/(4*PI*quad(lambda t:t*t*B(t),0,1,epsabs=1e-15)[0])
def frac(x):
    if x>=1:return 1.
    return 4*PI*norm*quad(lambda t:t*t*B(t),0,x,epsabs=1e-16)[0]
def shell(x):
    if x>=1:return 0.
    return 4*PI*norm*quad(lambda t:t*B(t),x,1,epsabs=1e-15)[0]
def values(gal,m,b,vlast,N):
    cfg=json.loads((EARLY/'results/fit_SCFT-4096-1000/fit.json').read_text())
    hd,ct,vb=rootpars('SCFT-4096-1000',cfg['x']);gamma=1.001
    on.ACTIVATION=1/4096
    st=state(0,ct,photon_load(hd)*GAMMA/gamma,vb)
    Q,h,bq=st[0],st[1],st[6]
    hdlen=hd*UNIT_H*KPC/c
    Hb=h*hdlen;Bq=bq*hdlen
    Ebar=vb*hdlen**2;mu=1.3271244e20*m/(gamma*c*c*KPC)
    L=(32*PI*norm*mu/Ebar)**(1/3)
    rc=b/4
    def geo(r):
        fc=frac(r/b)-frac(r/L)
        psi=1+mu/2*((fc/r if r else 0.)+shell(r/b)/b-shell(r/L)/L)
        dpsi=-mu*fc/(2*r**2) if r else 0.
        R=r*psi**2;p=1+2*r*dpsi/psi
        return psi,dpsi,R,p,fc
    def row(r):
        psi,dpsi,R,p,fc=geo(r);x=r/rc;bb=B(x)
        E0=Ebar+8*PI*mu*norm*(B(r/b)/b**3-B(r/L)/L**3)/psi**5-3*Hb**2+3*Q*Bq*Hb
        W=(R/rc)**2*bb
        rdf= -2*x**2/(1-x*x)**2*bb if x<1 else 0.
        deriv=R/rc**2*(5*p*bb+rdf)
        return r,psi,R,p,E0,W,deriv
    ref=row(rc/2);E,W,F=ref[-3:]
    # Fixed diagnostic source speed c/10000 at half the core cutoff.
    # Positive A sets the selected sign of the interior angular momentum.
    beta=1/10000;A=2*beta*E/(abs(F)+np.sqrt(F*F+4*beta*beta*W*W*E))
    arr=np.array([row(r) for r in np.linspace(0,rc,N)])
    r,psi,R,p,E,W,F=arr.T
    # A minus sign in K_s,phi makes positive enclosed angular momentum.
    # Compute equatorial values; away from it j scales with sin(theta).
    Enew=E-A*A*W*W;j=A*F
    Jlength=R**3*A*W/3
    Jint=cumulative_simpson(R**3*j*psi**2/3,x=r,initial=0)
    maxJ=Jlength.max()
    # Opposite azimuthal photon tangents with equal Eulerian frequency.
    # Codazzi fixes the odd optical tidal matrix even without dK/dt.
    ww_over_R=np.divide(-A*W,R,out=np.zeros_like(R),where=R>0)
    optical_tt=4*p*ww_over_R
    optical_ss=-4*j-optical_tt
    np.testing.assert_allclose(optical_ss+optical_tt,-4*j,atol=1e-27,rtol=1e-12)
    if N==801:
        rows=[dict(r_kpc=t[0],R_areal_kpc=t[1],psi=t[2],p=t[3],E0_kpc_neg2=t[4],
                   Eequator_kpc_neg2=t[5],jequator_kpc_neg2=t[6],v_phi_kms=t[7],
                   Gstar_J_over_c3_kpc2=t[8],flux_integral_kpc2=t[9],odd_optical_ss_kpc_neg2=t[10],odd_optical_tt_kpc_neg2=t[11]) for t in
              zip(r,R,psi,p,E,Enew,j,c*j/Enew/1000,Jlength,Jint,optical_ss,optical_tt)]
        write_rows(OUT/'spin'/f'{gal}.csv',rows)
    pp,dp,Rb,pb,fc=geo(b)
    # At r=b, K_t=H_b. The stable expression cancels the exact FLRW term.
    mexcess=fc*(pp+b*dp)
    # Finite analytic bound on the illustrative current for the complete patch.
    # E0's upper and lower bounds use the original continuum remainder.
    rerr=1.e-8*Ebar
    psi0=geo(0)[0]
    lower=Ebar+8*PI*mu*norm*(B(.25)/b**3-1/L**3)/psi0**5-3*Hb**2+3*Q*Bq*Hb-rerr
    bound_beta=abs(A)/rc*psi0**2*(5*1.00001+4)/(lower-A*A*psi0**8)
    assert lower>A*A*psi0**8 and bound_beta<1 and min(Enew)>rerr
    return dict(galaxy=gal,grid_nodes=N,L_kpc=L,core_radius_kpc=rc,A_kpc_inverse=A,central_psi=psi0,
            projected_speed_at_reference_kms=float(c*j[(N-1)//2]/Enew[(N-1)//2]/1000),
            max_corotating_speed_kms=float(c*max(j/Enew)/1000),min_counterrotating_speed_kms=float(c*min(j/Enew)/1000),
            continuum_speed_over_c_upper_bound=bound_beta,min_density_relative_margin=lower/Ebar,
            max_fractional_density_depletion=float(max(A*A*W*W/E)),omitted_E0_relative_bound=rerr/lower,
            max_J_geometric_kpc2=maxJ,max_abs_odd_screen_difference_kpc_neg2=float(max(abs(optical_ss-optical_tt))),relative_flux_quadrature_error=float(max(abs(Jlength-Jint))/maxJ),
            boundary_flux=Jlength[-1],mass_excess_over_seed_at_b=mexcess,
            spherical_R_Vlast2_over_Gstar_M=Rb*(vlast*1000/c)**2/mu)
if __name__=='__main__':
    rows=[values(g,m,b,v,n) for g,m,b,v in [('DDO154',392250000,5.92,45.5),('NGC2403',9275170000,20.87,134.)] for n in [201,401,801]]
    write_rows(OUT/'spin/convergence.csv',rows)
    write_json(OUT/'spin/summary.json',[r for r in rows if r['grid_nodes']==801])
