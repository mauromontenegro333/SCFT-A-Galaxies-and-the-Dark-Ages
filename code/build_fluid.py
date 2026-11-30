"""Independent Newtonian-gauge DBI implementation as a shear-free fluid.
This executable is for the flat, adiabatic Newtonian-gauge comparison only.
Its CLASS 'cdm' columns represent the khronon, not an added CDM species."""
from pathlib import Path
import os
import shutil
import subprocess
from common import EARLY,ROOT
src=EARLY/'build/class_scft/classy-3.3.4.0'
dest=Path(os.environ.get('FLUID_BUILD',ROOT/'build/bs-fluid')).resolve()
if not dest.exists():shutil.copytree(src,dest)
def replace(s,old,new):
    assert s.count(old)==1,old
    return s.replace(old,new)
header=r'''
#ifdef __cplusplus
extern "C" {
#endif
extern double dbi_charge,dbi_lambda;
#ifdef __cplusplus
}
#endif
/* rho is in CLASS units (8 pi G/3) rho, k in inverse Mpc. */
static inline void dbi_fluid(double a,double *rho,double *w,double *ca) {
  const double mu2x2=2./(22.3*22.3);
  const double F=dbi_charge/(a*a*a), Z=F/mu2x2;
  const double R=hypot(1.,sqrt(dbi_lambda)*Z), q=Z/R;
  *rho=(F+mu2x2*Z*Z/(1.+R))/3.;
  *w=mu2x2*Z*Z/(R*(1.+R))/(3.*(*rho));
  *ca=q/((1.+q)*R*R);
}
'''
(dest/'include/dbi_fluid.h').write_text(header)
f=dest/'source/background.c';s=f.read_text()
if '#include "dbi_fluid.h"' not in s:
    s=replace(s,'#include "background.h"','#include "background.h"\n#include "dbi_fluid.h"\ndouble dbi_charge=0.,dbi_lambda=0.;')
    s=replace(s,'  const char* scft_path=getenv("SCFT_BACKGROUND");','''  class_test(!getenv("BS_CHARGE") || !getenv("BS_LAMBDA"),pba->error_message,"Missing DBI parameters");
  dbi_charge=atof(getenv("BS_CHARGE")); dbi_lambda=atof(getenv("BS_LAMBDA"));
  const char* scft_path=getenv("SCFT_BACKGROUND");''')
    s=replace(s,'''pvecback[pba->index_bg_rho_cdm] = pba->Omega0_cdm * pow(pba->H0,2) / pow(a,3);
    rho_tot += pvecback[pba->index_bg_rho_cdm];
    p_tot += 0.;''','''double rho,w,ca;
    dbi_fluid(a,&rho,&w,&ca);
    pvecback[pba->index_bg_rho_cdm]=rho;
    rho_tot+=rho; p_tot+=w*rho; dp_dloga-=3.*ca*(1.+w)*rho;''')
    f.write_text(s)
f=dest/'source/perturbations.c';s=f.read_text()
if '#include "dbi_fluid.h"' not in s:
    s=replace(s,'#include "perturbations.h"','#include "perturbations.h"\n#include "dbi_fluid.h"')
    a=s.index('    /* cdm contribution */\n    if (pba->has_cdm == _TRUE_)')
    b=s.index('    /* idm contribution */',a)
    s=s[:a]+'''    if (pba->has_cdm == _TRUE_) {
      double rho,w,ca;
      dbi_fluid(a,&rho,&w,&ca);
      const double cs=ca/(1.+ca*k*k/(1.5*a*a*rho*(1.+w)));
      const double d=y[ppw->pv->index_pt_delta_cdm],v=y[ppw->pv->index_pt_theta_cdm];
      const double rhop=rho*(1.+w);
      ppw->delta_rho+=rho*d;
      ppw->rho_plus_p_theta+=rhop*v;
      ppw->rho_plus_p_tot+=rhop;
      ppw->delta_p+=rho*cs*d+3.*a_prime_over_a*rhop*(cs-ca)*v/(k*k);
      if (ppt->has_source_delta_m == _TRUE_) { delta_rho_m+=rho*d; rho_m+=rho; }
      if (ppt->has_source_delta_m || ppt->has_source_theta_m) {
        rho_plus_p_theta_m+=rhop*v; rho_plus_p_m+=rhop;
      }
    }
'''+s[b:]
    a=s.index('        dy[pv->index_pt_delta_cdm] = -(y[pv->index_pt_theta_cdm]+metric_continuity);')
    b=s.index('      }',a)
    s=s[:a]+'''        double rho,w,ca;
        dbi_fluid(a,&rho,&w,&ca);
        const double cs=ca/(1.+ca*k*k/(1.5*a*a*rho*(1.+w)));
        const double d=y[pv->index_pt_delta_cdm],v=y[pv->index_pt_theta_cdm],H=a_prime_over_a;
        dy[pv->index_pt_delta_cdm]=-(1.+w)*(v+metric_continuity)-3.*H*(cs-w)*d
             -9.*H*H*(1.+w)*(cs-ca)*v/(k*k);
        dy[pv->index_pt_theta_cdm]=-H*(1.-3.*cs)*v+k*k*cs*d/(1.+w)+metric_euler;
'''+s[b:]
    f.write_text(s)
subprocess.run(['make','-j2','class'],cwd=dest,check=True)
