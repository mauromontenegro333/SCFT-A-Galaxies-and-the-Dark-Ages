"""Regenerate exact-wavenumber time histories and a finite-band coeval
averaging diagnostic. Integrate the potential independently of theta_b."""
from concurrent.futures import ProcessPoolExecutor
import json,os,re
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import simpson
from common import EARLY,OUT,write_rows,write_json
from joint import rootpars
from run_class import run
from forecast import HIGH
from survey import MPC,NU,A10,kB,G,c,h,proton_mass
def history(model):
    x=json.loads((EARLY/'results'/('fit_'+model)/'fit.json').read_text())['x']
    dest=OUT/'histories'/model
    opts=dict(HIGH,**{'P_k_max_1/Mpc':3.3,'k_per_decade_for_pk':55},
        l_max_scalars=60,output='tCl,pCl,lCl,dTk,vTk',z_pk='80,50',k_output_values='0.2,1,2,3',
        n_s=x[4],A_s=np.exp(x[3])*1e-10,tau_reio=x[5])
    run(os.environ['SCFT_CLASS'],model,dest,rootpars(model,x),opts,nodes=8193,threads=1,write_extra=True)
    bg=np.loadtxt(dest/'spectra_background.dat')[::-1];th=np.loadtxt(dest/'spectra_thermodynamics.dat');th=th[np.argsort(th[:,1])]
    modes=[];checks=[]
    for i,k in enumerate([.2,1,2,3]):
        file=dest/f'spectra_perturbations_k{i}_s.dat'
        with file.open() as f:
            assert abs(float(f.readline().split('=')[1].split()[0])-k)<1e-12
            idx={name:int(n)-1 for n,name in re.findall(r'(\d+):([^\s]+)',f.readline())}
        ar=np.loadtxt(file);a=ar[:,idx['a']];keep=(a>1/121)&(a<1/34)
        ar=ar[keep];t,unique=np.unique(ar[:,idx['tau']],return_index=True);ar=ar[unique]
        a=ar[:,idx['a']];v=ar[:,idx['theta_b']];pot=ar[:,idx['psi']]
        at=CubicSpline(a,t);V=CubicSpline(a,v)
        modes.append(V);integ=CubicSpline(t,a*pot).antiderivative()
        ai,af=1/81,1/51
        rec=(ai*V(ai)+k*k*(integ(at(af))-integ(at(ai))))/af
        checks.append(dict(k=k,theta_initial=float(V(ai)),theta_final=float(V(af)),theta_euler=rec,relative_difference=rec/V(af)-1))
    write_rows(dest/'euler_check.csv',checks)
    def weighted(z0,bw):
        center=NU/(1+z0);nu=np.linspace(center-bw/2,center+bw/2,1001) if bw else np.array([center])
        z=NU/nu-1;aa=1/(1+z);H=np.interp(z,bg[:,0],bg[:,3]);Tg=np.interp(z,th[:,1],th[:,7]);xe=np.interp(z,th[:,1],th[:,3])
        tgamma=2.72548*(1+z)
        nH=(1-.245)*x[2]*3*(1e5/MPC)**2/(8*np.pi*G*proton_mass)*(1+z)**3*(1-xe)
        xc=nH*3.1e-17*Tg**.357*np.exp(-32/Tg)*(h*NU/kB)/(A10*tgamma)
        Ts=(1+xc)/(1/tgamma+xc/Tg)
        temp=3*h*c**3*A10*nH*(1-tgamma/Ts)/(32*np.pi*kB*NU**2*(1+z)*H*c/MPC)
        powers=[(temp*V(aa)/(aa*H))**2 for V in modes]
        if not bw:return np.array([p[0] for p in powers])
        return np.array([simpson(p,x=nu)/bw for p in powers])
    rows=[]
    for bw in [0.,5e5,2e6,4e6]:
        ratio=weighted(50,bw)/weighted(80,bw);ratio/=ratio[0]
        rows.append(dict(model=model,bandwidth_MHz=bw/1e6,D4_k1=ratio[1],D4_k2=ratio[2],D4_k3=ratio[3]))
    write_rows(dest/'coeval_band_average.csv',rows)
    return rows
if __name__=='__main__':
    with ProcessPoolExecutor(2) as pool: groups=list(pool.map(history,['GR','SCFT-4096-1000']))
    write_rows(OUT/'histories/finite_band.csv',[r for g in groups for r in g])
