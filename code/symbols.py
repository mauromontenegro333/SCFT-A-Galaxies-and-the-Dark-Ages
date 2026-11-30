"""Derive the axial source and signed optical tidal response from the metric.
Check the finite acceleration-coefficient deformation independently."""
import sympy as sy
from common import OUT,write_json
s,t,ph=sy.symbols('s theta phi',real=True);coords=(s,t,ph)
R=sy.Function('R',positive=True)(s);w=sy.Function('w')(s);sn=sy.sin(t)
h=sy.diag(1,R**2,R**2*sn**2);inv=h.inv()
K=sy.zeros(3);K[0,2]=K[2,0]=w*R*sn**2
def G(i,j,k):
    return sum(inv[i,m]*(h[m,j].diff(coords[k])+h[m,k].diff(coords[j])-h[j,k].diff(coords[m]))/2 for m in range(3))
def D(j,k,i):
    return K[k,i].diff(coords[j])-sum(G(m,j,k)*K[m,i]+G(m,j,i)*K[k,m] for m in range(3))
diffs={}
div=[sy.simplify(sum(inv[j,k]*D(j,k,i) for j in range(3) for k in range(3))) for i in range(3)]
p=R.diff(s)
diffs['momentum_r']=div[0]
diffs['momentum_theta']=div[1]
diffs['momentum_phi']=sy.simplify(div[2]-(R*w.diff(s)+3*p*w)*sn**2)
diffs['trace']=sy.trace(inv*K)
diffs['extrinsic_norm']=sy.simplify(sy.trace(inv*K*inv*K)-2*w*w*sn**2)
for i,expected,name in [(0,4*(w.diff(s)+2*p*w/R)*sn,'radial'),(1,4*p*w/R*sn,'polar')]:
    value=4*(D(i,2,i)-D(2,i,i))/(h[i,i]*R*sn)
    diffs['optical_'+name]=sy.simplify(value-expected)
# Exact local lapse reduction, in units Hd=1; only Sigma is deformed.
ss,y,k2,a=sy.symbols('s_A y p2 a')
v0=k2*y*(6+a*y)
v= k2*(1+y)**2/(1+ss)-k2+4*k2*y+(a-1)*k2*y*y
diffs['finite_counterterm']=sy.simplify(v-v0+ss*k2*(1+y)**2/(1+ss))
# Linearized homogeneous charge and lapse constraints for K -> K+epsilon*f
# and B -> B+epsilon*g, at fixed scale factor, charge and visible densities.
H,Bq,D0,f,fq,gq=sy.symbols('H Bq D0 f fq gq',nonzero=True)
dQ=(Bq*f/(2*H)-fq-3*H*gq)/(D0+3*Bq**2/2)
dH=Bq*dQ/2-f/(6*H)
diffs['homogeneous_charge_response']=sy.simplify(D0*dQ+3*Bq*dH+fq+3*H*gq)
diffs['homogeneous_lapse_response']=sy.simplify(6*H*dH-3*H*Bq*dQ+f)
assert all(d==0 for d in diffs.values()),diffs
write_json(OUT/'algebra/residuals.json',{name:str(d) for name,d in diffs.items()})
