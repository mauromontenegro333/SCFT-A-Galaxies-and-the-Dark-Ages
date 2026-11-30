"""Two scalar graphs in the fitted local plateau; 75-digit direct integration.
Compare the exact independent acceleration counterterm tolerance to each graph.
Fixed-metric visible matter is treated separately in the paper."""
import json
from fractions import Fraction
import mpmath as mp
from common import EARLY, OUT, write_json
mp.mp.dps=75
sig=Fraction(1,10**6)
def ctip(sN):
    return (1-1/((1+sig)*(1+sig**2/sN**2)))/(2*(1+Fraction(1,sN))*sig**2)
def mfrac(z):return mp.mpf(z.numerator)/z.denominator
def integrals(L):
    k=mp.mpf('1e30');d=mp.mpf('1e-140')
    def disp(x):
        y=x*x/k
        return 3+2*k/(d*x*x),1+y,mp.sqrt(d)*x**3/k*mp.sqrt((6+(1+3*d*d)*y)/(2+3*d*y))
    W=max(disp(L)[2],L*mp.sqrt(1+d*d*L**4/k**2))
    def integrand(t,typ):
        x=L*t;K,r,w=disp(x);u=W/w
        if typ==1:return L*x**4*r*r/(K*w)*2/mp.pi*mp.atan(u)
        return L*x**6*r**4/(K*K*w**3)*2/mp.pi*(mp.atan(u)+u/(1+u*u))
    out=[]
    for typ,pref in [(1,-5/(12*mp.pi**2)),(2,-47/(120*mp.pi**2))]:
        ref=integrand(mp.mpf('.75'),typ)
        f=lambda t:integrand(t,typ)/ref
        a=mp.quadts(f,[mp.mpf('.5'),1]);b=mp.quadgl(f,[mp.mpf('.5'),1])
        assert abs(a/b-1)<mp.mpf('1e-55')
        out.append(pref*a*ref)
    return out
def main():
    old=json.loads((EARLY/'results/radiative.json').read_text())
    lfile=EARLY/'results/galaxy_SCFT-4096-1000/prediction.json'
    g=json.loads(lfile.read_text(),parse_float=mp.mpf)
    xi=g['scale_ratio']
    fac=mfrac(ctip(1000))/xi**2
    rows=[]
    for z in [2,5,10,15]:
        vals=integrals(mp.mpf(10)**z)
        arch=old['mixed_frequency_tadpole_and_bubble_over_Hd_over_Mpl_squared'][str(z)]
        assert max(abs(v*mfrac(ctip(10))/mp.mpf(w)-1) for v,w in zip(vals,arch))<mp.mpf('1e-43')
        rows.append(dict(log10_Lambda_over_Hd=z,tadpole_over_Hd_Mpl_squared=mp.nstr(fac*vals[0],48),
                         bubble_fraction_over_Hd_Mpl_squared=mp.nstr(fac*vals[1],48)))
    budgets=[]
    for p in [1,10,10000,10**10,10**15]:
        y=Fraction(p*p,10**30);aa=1+3*Fraction(1,10**280)
        tol=Fraction(1,10)*y*(6+aa*y)/(1+y)**2
        budgets.append(dict(p_over_Hd=p,exact_budget=str(tol),budget=mp.nstr(mfrac(tol),48)))
    write_json(OUT/'radiative/summary.json',dict(c_sigma_fitted=str(ctip(1000)),xi_a=str(xi),
               graph_multiplier_at_fixed_Hd_Mpl=mp.nstr(fac/mfrac(ctip(10)),48),shells=rows,budgets=budgets))
if __name__=='__main__':main()
