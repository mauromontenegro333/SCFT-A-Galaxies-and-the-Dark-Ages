"""Render the three figures from the deposited measurements and numerical results."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from fields import ROOT, OUTPUT, ARCSEC, read_disks
from disk_lensing import deflection
from cross_calibration import lens_data

DEST = ROOT / "paper" / "figures"
DEST.mkdir(exist_ok=True)
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8.5,"axes.titleweight":"bold",
                     "axes.spines.top":False,"axes.spines.right":False,"pdf.fonttype":42,
                     "axes.labelcolor":"#122d38","axes.edgecolor":"#75848a","axes.axisbelow":True})
teal, red, dark, gray = "#00776e","#ad4925","#163549","#536b76"
def save(fig, name):
    fig.savefig(DEST/name, bbox_inches="tight",pad_inches=.045,
        metadata={"Author":"Mauro Alfonso Montenegro","Creator":"Matplotlib","CreationDate":None,"ModDate":None})
    plt.close(fig)
def rows(name):
    with (OUTPUT/name).open() as fp:return list(csv.DictReader(fp))
fig, axes=plt.subplots(1,2,figsize=(6.3,2.58),layout="constrained")
a,b=axes; g,y,cov=lens_data()
for method,colour,style,label in [("linked",red,"--",r"$a_0=cH_d$"),("lensing7",dark,":","Lensing fit"),("rotation120",teal,"-","Rotation fit")]:
    selection=[row for row in rows("cross_calibration_bins.csv") if row["scale_source"]==method]
    vals=np.array([float(r["prediction_m_s2"]) for r in selection])
    a.plot(g/1e-12,vals/1e-11,style,color=colour,label=label,lw=1.5)
    if method!="linked":
        b.plot(g/1e-12,[float(r["conditional_residual"]) for r in selection],style,color=colour,lw=1.4)
a.errorbar(g/1e-12,y/1e-11,np.sqrt(np.diag(cov))/1e-11,fmt="o",ms=3,color=dark,label="KiDS isolated lenses")
a.set(xscale="log",yscale="log",xlabel=r"$g_{bar}$  [$10^{-12}$ m s$^{-2}$]",ylabel=r"$4G\Delta\Sigma$  [$10^{-11}$ m s$^{-2}$]",title="Lensing amplitude")
a.legend(fontsize=6.7,frameon=False,loc="upper left")
b.axhline(0,color=gray,lw=.6);b.axhspan(-1,1,color="#edf2f1",zorder=0);b.scatter(g/1e-12,[float(r["conditional_residual"]) for r in selection],color=teal,s=10)
b.set(xscale="log",xlabel=r"$g_{bar}$  [$10^{-12}$ m s$^{-2}$]",ylabel="Conditional residual",title="Shape of the discrepancy")
save(fig,"Calibration.pdf")
fig,axes=plt.subplots(2,2,figsize=(6.3,4.1),sharex="col",layout="constrained")
for col,d in enumerate(d for d in read_disks() if d.name in ["DDO154","NGC2403"]):
    a,b=axes[:,col]; radii=np.geomspace(d.radii.min(),d.radii.max()*.999,110)
    a.scatter(d.radii/d.b,d.vobs,s=9,facecolors="none",edgecolors=gray,lw=.7,label="SPARC")
    a.plot(radii/d.b,np.sqrt(d.v2(radii)),color=teal,label="Both potentials")
    a.set(title={"DDO154":"DDO 154","NGC2403":"NGC 2403"}[d.name],ylabel="Circular speed [km/s]")
    a.legend(fontsize=7,frameon=False)
    angle=[deflection(d,r,d.radii.max()) for r in radii]
    for key,label,c,ls in [("halo","Spherical excess",red,"--"),("disk","Clock disk",teal,"-")]:
        b.plot(radii/d.b,[1000*x[key] for x in angle],ls,color=c,label=label)
    b.axvline(1,color=gray,ls=":",lw=.6);b.set(xlabel=r"Radius $R/b$",ylabel="Face-on deflection [mas]",xscale="log")
    b.legend(fontsize=7,frameon=False)
save(fig,"Matched_Disks.pdf")
fig,axes=plt.subplots(1,2,figsize=(6.3,2.53),layout="constrained")
r=rows("test_orbits.csv")
for name,color,label in [("NGC2403",teal,"NGC 2403"),("DDO154",red,"DDO 154")]:
    sel=[v for v in r if v["name"]==name]
    axes[0].plot([float(x["periods"]) for x in sel],[float(x["radius_over_b"]) for x in sel],color=color,lw=.9,label=label)
axes[0].set(xlabel="Time / circular period",ylabel=r"Radius $R/b$",title="Isolated radial motion",xlim=(0,5))
axes[0].legend(frameon=False,fontsize=7,ncol=2,loc="upper center",bbox_to_anchor=(.5,-.25))
t=np.linspace(0,1.15,100);axes[1].fill_between(t,0,5.245321*t,color="#f4e8df")
axes[1].plot(t,5.245321*t,color=red)
for row in rows("radar_bounds.csv"):
    if row["name"] in {"DDO154","NGC2403"}:
        x=float(row["period_Gyr"]);y=float(row["min_mean_optical_distance_Mpc"])
        axes[1].plot(x,y,"o",ms=3,color=dark)
axes[1].text(.46,.65,"Excluded",fontsize=8,color=red);axes[1].set(xlabel="Boundary radar interval [Gyr]",ylabel="Mean optical distance [Mpc]",title="Low clock rate at a center",xlim=(0,1.15),ylim=(0,6))
save(fig,"Clock_Orbits.pdf")
