"""Direction-dependent bending and weak shear, using the catalogue inclinations."""
import json
import math
import numpy as np
from fields import OUTPUT, ARCSEC, C_KMS, read_disks, write_csv
from disk_lensing import NODES, WEIGHTS, deflection


def projected(d, X, Y, inc, rt):
    """Return (Newtonian disk, clock excess) bending vectors, in arcsec."""
    R=math.hypot(X,Y); ci=math.cos(inc); si=math.sin(inc)
    breaks=[-math.pi/2, math.pi/2]
    if ci>1e-12: breaks.append(math.atan2(Y*si,R*ci))
    for side in (-1,1):
        discriminant=(d.b*ci)**2+rt*rt-R*R+2*d.b*side*Y*si
        if discriminant<=0: continue
        for root in (1,-1):
            los=-d.b*side*ci+root*math.sqrt(discriminant)
            if side*(los*ci-Y*si)>=0: breaks.append(math.atan2(los,R))
    breaks=sorted(set(breaks)); result=np.zeros((2,2))
    wt=d.w2(rt)
    for left,right in zip(breaks,breaks[1:]):
        th=(right-left)*NODES/2+(right+left)/2
        los=R*np.tan(th); z=ci*los-Y*si
        r2=R*R+los**2+2*d.b*abs(z); r=np.sqrt(r2)
        # The extension of W beyond rt holds spherical enclosed halo mass fixed.
        w=wt*rt/r
        mask=r<=rt
        if mask.any(): w[mask]=d.w2(r[mask])
        angular=np.stack((np.full_like(los,X),Y-d.b*si*np.sign(z)))
        jacobian=WEIGHTS*(right-left)*R/(2*np.cos(th)**2)
        baryonic=d.gm/(r2+d.b*d.b)**1.5
        result+=np.stack((angular@(baryonic*jacobian),angular@(w/r2*jacobian)))
    return 2*ARCSEC*result/C_KMS**2


def main():
    rows=[]; check_face=0.; step_error=0.; reflected_error=0.
    for d in read_disks():
        if not (d.radii[0]<=d.b and 2*d.b<d.radii[-1]): continue
        inc=math.radians(d.inclination)
        eR=np.array([1.,1.])/math.sqrt(2); ephi=np.array([-1.,1.])/math.sqrt(2)
        pos=d.b*eR
        for factor in (1.,2.):
            rt=factor*d.radii[-1]
            face=projected(d,d.b,0.,0.,rt).sum(axis=0)
            check_face=max(check_face,abs(face[0]/deflection(d,d.b,rt)["disk"]-1),abs(face[1]))
            values=projected(d,*pos,inc,rt)
            mirrored=projected(d,pos[0],-pos[1],inc,rt)
            reflected_error=max(reflected_error,float(np.max(abs(values-mirrored*np.array([1.,-1.])))))
            def scaled_cross(h):
                plus=projected(d,*(pos+h*ephi),inc,rt)
                minus=projected(d,*(pos-h*ephi),inc,rt)
                return -d.b*((plus-minus)@eR)/(2*h)
            coarse=scaled_cross(1e-4*d.b); fine=scaled_cross(5e-5*d.b)
            extrapolated=fine+(fine-coarse)/3
            step_error=max(step_error, float(max(abs(coarse-fine))))
            rows.append(dict(name=d.name,b_kpc=d.b,inclination_deg=d.inclination,source_angle_deg=45,
                  cutoff_factor=factor,Newtonian_disk_cross_arcsec=extrapolated[0],
                  clock_excess_cross_arcsec=extrapolated[1],
                  total_clock_cross_arcsec=extrapolated.sum(),matched_spherical_excess_cross_arcsec=0.,
                  spherical_total_cross_arcsec=extrapolated[0],
                  clock_excess_azimuthal_deflection_arcsec=values[1]@ephi,
                  cross_h_over_b_1e4=coarse[1],cross_h_over_b_5e5=fine[1]))
    assert len(rows)==262 and check_face<1e-9 and reflected_error<1e-9 and step_error<1e-5
    write_csv("inclined_shear.csv",rows)
    first=[r for r in rows if r["cutoff_factor"]==1]
    summary=dict(count_disks=len(first),quadrature_face_on_relative_error=check_face,
        reflection_max_abs_arcsec=reflected_error,step_comparison_max_abs_arcsec=step_error,
        quartiles_cross_abs_arcsec=np.quantile([abs(r["clock_excess_cross_arcsec"]) for r in first],[.25,.5,.75]).tolist(),
        positive=int(sum(r["clock_excess_cross_arcsec"]>0 for r in first)),
        examples=[r for r in rows if r["name"] in ("DDO154","NGC2403")])
    (OUTPUT/"inclined_summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary,indent=2))
if __name__=="__main__": main()
