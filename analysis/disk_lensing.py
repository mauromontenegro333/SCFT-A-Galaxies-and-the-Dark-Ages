"""Face-on deflections, stable test orbits and the one-orbit clock bound."""
import json
import math
import numpy as np
from scipy.constants import Julian_year
from scipy.integrate import quad, solve_ivp
from numpy.polynomial.legendre import leggauss
from fields import (ROOT, OUTPUT, KPC, C_KMS, ARCSEC, A_LENS, read_disks, strength,
                    mu, mu_derivative, write_csv)

NODES, WEIGHTS = leggauss(64)


def quadrature(fn, a, b):
    x = a+(b-a)*(1+NODES)/2
    return (b-a)*np.dot(WEIGHTS,fn(x))/2


def deflection(d, R, rt):
    """Mass saturates in the spherical comparison beyond rt. Angles in arcseconds."""
    if R >= rt: raise ValueError("The aperture must lie inside the joining radius")
    wt = d.w2(rt)
    boundary = math.acos(R/rt)
    normal = 4*ARCSEC/C_KMS**2
    def shape(t):
        h = R*np.tan(t)
        s = np.hypot(h,d.b)
        return d.b**2/(s*(s+h))
    def interior(t): return d.w2(R/np.cos(t))
    def exterior(t): return wt*rt*np.cos(t)/R
    inner = normal*quadrature(lambda t:interior(t)*shape(t),0,boundary)
    extra = normal*quadrature(lambda t:exterior(t)*shape(t),boundary,math.pi/2)
    sphere = normal*(quadrature(interior,0,boundary)+wt*rt/R*(1-math.sin(boundary)))
    s0 = math.hypot(R,d.b)
    baryons = normal*d.gm*R/(s0*(s0+d.b))
    return dict(disk=baryons+sphere-inner-extra,halo=baryons+sphere,
                gap=inner+extra,interior=inner,baryons=baryons)


def direct_z(d, R, rt, is_halo):
    """Independent line-of-sight integral, including the analytic Newtonian disk."""
    boundary = math.sqrt(rt*rt-R*R) if is_halo else math.sqrt(rt*rt-R*R+d.b*d.b)-d.b
    wt = d.w2(rt)
    def transverse(z):
        h = R*R+z*z+(0 if is_halo else 2*d.b*z)
        r = math.sqrt(h)
        w = d.w2(r) if r<=rt else wt*rt/r
        return R*(w/h + d.gm/(R*R+(z+d.b)**2)**1.5)
    total = sum(quad(transverse,a,b,epsabs=1e-8,epsrel=2e-11)[0] for a,b in [(0,boundary),(boundary,math.inf)])
    return 4*total*ARCSEC/C_KMS**2


def epicycle(d,r):
    s=np.hypot(r,d.b)
    g=strength(d.gm*1.e6/(KPC*A_LENS*s*s))
    slope=g*mu_derivative(g)/mu(g)
    return 4-(1+2/(1+slope))*(r/s)**2


def orbit(d):
    norm=d.v2(d.b)
    def omega2(x): return d.v2(d.b*x)/(norm*x*x)
    def rhs(t,y):
        x,dx,phi=y
        return (dx,1/x**3-x*omega2(x),1/x**2)
    t=np.linspace(0,20*np.pi,2001)
    tr=solve_ivp(rhs,(0,t[-1]),(1.01,0,0),t_eval=t,method="DOP853",rtol=3e-12,atol=1e-13,max_step=0.09)
    if not tr.success: raise RuntimeError(tr.message)
    x,dx,phi=tr.y
    def potential(u):
        return quad(lambda v:v*omega2(v),1,u,epsabs=1.e-14,epsrel=2e-13)[0]
    e=0.5*(dx*dx+1/x**2)+np.array([potential(y) for y in x])
    return [dict(name=d.name,periods=tt/(2*np.pi),radius_over_b=xx,radial_speed_over_Vb=vv,
                 phi_rad=ph,energy_over_Vb_squared=en) for tt,xx,vv,ph,en in zip(t,x,dx,phi,e)],dict(
        min_R_over_b=float(min(x)),max_R_over_b=float(max(x)),max_energy_drift=float(max(abs(e-e[0]))),
        azimuthal_revolutions=float(phi[-1]/(2*np.pi)),kappa2_over_Omega2=float(epicycle(d,d.b)))


def clock_bound(d):
    radius=float(d.radii[-1]); speed=float(d.vobs[-1])
    period=2*math.pi*radius*KPC/(speed*1000)
    qb=83/80; alpha=1001/1000; qa=1001/1000
    # A conditional compact-boundary example. The assumed optical range is independent of the catalogue.
    lighttime=100*KPC/(C_KMS*1000)
    q_needed=qb*(1-2*lighttime/period)/alpha
    gamma=q_needed/qa
    return dict(name=d.name,outer_R_kpc=radius,Vlast_kms=speed,period_Gyr=period/(1e9*Julian_year),
        min_mean_optical_distance_Mpc=(1-alpha*qa/qb)*C_KMS*1000*period/(2*KPC*1000),
        assumed_max_mean_optical_kpc=100,required_mean_Qgamma=q_needed,
        gamma_lower=gamma,sup_tilt_speed_over_c_lower=math.sqrt(1-1/gamma**2) if gamma>1 else 0.,
        upper_plateau_proper_time_fraction_if_Q_le_1p04=min(1.,(1.04-q_needed)/(1.04-qa)))


def main():
    OUTPUT.mkdir(exist_ok=True)
    all_rows=[]; aperture=[]; clock=[]; paths=[]; checks={}; example=[]
    max_z_error=0.; max_v_error=0.
    import csv
    with (ROOT/'measurements/rotation_predictions.csv').open() as f:
        test = {}
        for row in csv.DictReader(f):
            test.setdefault(row["name"],[]).append(float(row["clock"]))
    for d in read_disks():
        ro=d.radii[-1]; ri=d.radii[0]
        max_v_error=max(max_v_error, float(np.max(abs(np.sqrt(d.v2(d.radii))/test[d.name]-1))))
        choices={"inner_third":ri+(ro-ri)/3,"outer_third":ri+2*(ro-ri)/3}
        if ri<=d.b and 2*d.b<ro: choices.update(b=d.b,two_b=2*d.b)
        for factor in (1,2):
            rt=ro*factor
            pred={}
            for tag,r in choices.items():
                val=deflection(d,r,rt); pred[tag]=val
                all_rows.append(dict(name=d.name,cohort="training120" if d.training else "evaluation29",
                    aperture=tag,R_kpc=r,b_kpc=d.b,mass_solar=d.mass,inclination_deg=d.inclination,
                    matching_radius_kpc=rt,Rlast_kpc=ro,
                    model_circular_speed_kms=math.sqrt(d.v2(r)),kappa2_over_Omega2=epicycle(d,r),
                    disk_arcsec=val["disk"],halo_arcsec=val["halo"],difference_arcsec=val["gap"],
                    contribution_inside_matching_radius_arcsec=val["interior"],
                    fraction_relative_to_halo=val["gap"]/val["halo"]))
                if d.name in ("DDO154","NGC2403"):
                    for ish,key in ((True,"halo"),(False,"disk")):
                        independent=direct_z(d,r,rt,ish)
                        max_z_error=max(max_z_error,abs(independent/val[key]-1))
                    if tag=="b" and factor==1: example.append(all_rows[-1])
            for a,b in [("inner_third","outer_third"),("b","two_b")]:
                if a not in pred: continue
                quantity = lambda tag,key: d.b*pred[tag][key]/choices[tag]
                aperture.append(dict(name=d.name,apertures=a+"_"+b,cutoff_factor=factor,
                    R1_kpc=choices[a],R2_kpc=choices[b],
                    compensated_clock_arcsec=quantity(a,"disk")-quantity(b,"disk"),
                    compensated_halo_arcsec=quantity(a,"halo")-quantity(b,"halo"),
                    compensated_difference_arcsec=quantity(a,"gap")-quantity(b,"gap")))
        clock.append(clock_bound(d))
        if d.name in ("DDO154","NGC2403"):
            one,res=orbit(d);paths.extend(one);checks[d.name]=res
    # A displaced logarithmic excess and its matched spherical counterpart have an analytic gap at R=b.
    disk_log=quadrature(lambda t: (1/(1+np.cos(t)**2))*np.sin(t),0,math.pi/2)
    halo_log=quadrature(lambda t: 1/(1+np.cos(t)**2),0,math.pi/2)
    log_check = abs(4*(halo_log-disk_log)-math.pi*(math.sqrt(2)-1))
    assert log_check<2e-14 and max_z_error<5e-9 and max_v_error<1e-10
    assert all(row["difference_arcsec"]>0 for row in all_rows)
    assert all(row["kappa2_over_Omega2"]>1 for row in all_rows)
    for entry in checks.values(): assert entry["max_energy_drift"]<1e-10
    write_csv("deflections.csv",all_rows); write_csv("compensated_lensing.csv",aperture)
    write_csv("radar_bounds.csv",clock);write_csv("test_orbits.csv",paths)
    compact=[r for r in all_rows if r["aperture"]=="b" and r["matching_radius_kpc"]==r["Rlast_kpc"]]
    res=dict(disks=len(clock),n_b_and_2b_in_range=len(compact),
             direct_projection_max_relative_discrepancy=max_z_error,
             max_relative_velocity_replay_error=max_v_error,logarithmic_test_error=log_check,
             median_deficit_fraction_at_b=float(np.median([r["fraction_relative_to_halo"] for r in compact])),
             examples=example,orbits=checks,clock_examples=[r for r in clock if r["name"] in checks])
    (OUTPUT/"disk_summary.json").write_text(json.dumps(res,indent=2)+"\n")
    print(json.dumps(res,indent=2))

if __name__=="__main__": main()
