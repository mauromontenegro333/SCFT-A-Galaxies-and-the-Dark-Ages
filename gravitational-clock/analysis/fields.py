"""Clock acceleration law and fixed baryonic templates. Disk distances use kpc and speeds km/s."""
from dataclasses import dataclass
from pathlib import Path
import csv
import json
import math
from zipfile import ZipFile

import numpy as np
from scipy.constants import c, parsec
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar
from scipy.special import expit

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "measurements"
OUTPUT = ROOT / "results"
KPC = 1000 * parsec
C_KMS = c / 1000
GM_SUN = 1.3271244e20
ARCSEC = 180 * 3600 / math.pi
SN = 1000.
SIGMA = 1.e-6
A_LENS = json.loads((INPUT / "lensing_calibration.json").read_text())["calibrated"]


def write_csv(name, rows):
    with (OUTPUT / name).open("w", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def mu(s):
    p = s * (1 + s * (1 + s) / SN**2)
    return p / (1 + p)


def mu_derivative(s):
    p = s * (1 + s * (1 + s) / SN**2)
    return (1 + (2*s + 3*s*s) / SN**2) / (1+p)**2


def strength(n):
    """Invert s mu(s) = n on the unmodified part of the acceleration law."""
    s = (n + np.sqrt(n*n + 4*n)) / 2
    for _ in range(6):
        s -= (s * mu(s) - n) / (mu(s) + s * mu_derivative(s))
    if np.any(s < 2 * SIGMA):
        raise ValueError("Use the smooth tip for this acceleration")
    return s


def smooth_step(z):
    if z <= 0: return 0.
    if z >= 1: return 1.
    return expit(1/(1-z) - 1/z)


def bump(w):
    return math.exp(-1/(w*(1-w))) if 0 < w < 1 else 0.


def tip_base(v):
    t = smooth_step((v-1)/3)
    return (1-t)*mu(SIGMA)*v + t*mu(SIGMA*math.sqrt(v))


TIP_AMPLITUDE = (quad(lambda v: mu(SIGMA*math.sqrt(v))-tip_base(v), 0, 4, epsabs=1e-22)[0]
                 / quad(lambda v: bump(v/4), 0, 4)[0])


def tip_mu_slope(s):
    if s >= 2*SIGMA:
        return mu(s), s*mu_derivative(s)
    v = (s/SIGMA)**2
    z = (v-1)/3
    t = smooth_step(z)
    dt = t*(1-t)*(1/z**2+1/(1-z)**2)/3 if 0 < z < 1 else 0.
    w = v/4
    b = bump(w)
    db = b*(1-2*w)/(4*(w*(1-w))**2) if b else 0.
    slope = 2*v*((1-t)*mu(SIGMA)+dt*(mu(s)-v*mu(SIGMA))+TIP_AMPLITUDE*db) + t*s*mu_derivative(s)
    return tip_base(v)+TIP_AMPLITUDE*b, slope


def stack_acceleration(gbar, a0):
    """Return the spherical KiDS estimator 4G DeltaSigma, with the regulated far tail."""
    transition = min(1., math.sqrt(2*SIGMA*mu(2*SIGMA)*a0/gbar))
    def integrand(u):
        n = gbar/a0*u*u
        if n >= 2*SIGMA*mu(2*SIGMA):
            s = brentq(lambda x:x*mu(x)-n, 0, 1+n+math.sqrt(n), xtol=1e-26, rtol=1e-14)
        else:
            s = brentq(lambda x:x*tip_mu_slope(x)[0]-n, 0, 2*SIGMA, xtol=1e-60, rtol=1e-14)
        m, sm = tip_mu_slope(s)
        return a0*s/u*m/(m+sm)
    def tail(y):
        u = transition*y**3
        return integrand(u)*3*transition*y*y/math.sqrt(1-u*u)
    body = quad(lambda t:integrand(math.cos(t)),0,math.acos(transition),epsabs=1e-25,epsrel=2e-10)[0]
    return (4/math.pi)*(body+quad(tail,0,1,epsabs=1e-26,epsrel=1e-9)[0])


@dataclass
class Disk:
    name: str
    training: bool
    mass: float
    b: float
    radii: np.ndarray
    vobs: np.ndarray
    inclination: float

    @property
    def gm(self):
        return GM_SUN*self.mass / (KPC*1.e6)  # kpc (km/s)^2

    def v2(self, r, a0=A_LENS):
        s = np.hypot(r, self.b)
        n = self.gm * 1e6 / (KPC * a0 * s**2)
        return (a0 * KPC / 1e6) * strength(n) * r**2 / s

    def w2(self, r, a0=A_LENS):
        s = np.hypot(r,self.b)
        return self.v2(r,a0) - self.gm*r**2/s**3


def read_disks(ml=0.5):
    with ZipFile(INPUT / "SPARC_rotmod.zip") as bundle:
        for line in (INPUT / "SPARC_Lelli2016c.mrt").read_text().splitlines()[98:]:
            fields = line.split()
            if not fields or int(fields[17]) not in (1,2) or float(fields[5]) <= 30: continue
            name = fields[0]
            with bundle.open(name+"_rotmod.dat") as fp:
                obs = np.loadtxt(fp)
            radii, vobs, _, gas, star, bulge = obs[:, :6].T
            mass = 1e9*(ml*float(fields[7]) + 1.33*float(fields[13]))
            gm = GM_SUN*mass/(KPC*1e6)
            baryons = gas*abs(gas) + ml*(star*abs(star)+bulge*abs(bulge))
            def loss(b):
                return np.mean((gm*radii**2/(radii**2+b*b)**1.5-baryons)**2)
            fit = minimize_scalar(loss,bounds=(0.01,100),method="bounded")
            if not fit.success: raise RuntimeError(name)
            yield Disk(name, float(fields[15])>0 and float(fields[16])>0, mass, fit.x, radii, vobs, float(fields[5]))
