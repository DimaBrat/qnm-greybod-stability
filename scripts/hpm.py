from core import *
from scipy.optimize import minimize_scalar
import json
def pt_params(l,s):
    f=lambda x:-V0(r_of_x(x),l,s)
    xm=minimize_scalar(f,bracket=(0,1.5,4),tol=1e-12).x
    h=1e-3
    Vm=V0(r_of_x(xm),l,s)
    Vpp=(V0(r_of_x(xm+h),l,s)-2*Vm+V0(r_of_x(xm-h),l,s))/h**2
    return xm,Vm,np.sqrt(-Vpp/(2*Vm))
def hpm(w,l,s,N=10,XL=-60.,XR=600.,eps=0.,x0=10.,sig=2.,ref='PT'):
    xm,Vm,kap=pt_params(l,s)
    if ref=='PT': VPT=lambda x:Vm/np.cosh(kap*(x-xm))**2
    else: VPT=lambda x:0.0*x
    def rhs(x,y):
        u,du=y[0],y[1]
        a=y[2:2+N+1]; b=y[3+N:]
        dV=V0(r_of_x(x),l,s)+bump(x,eps,x0,sig)-VPT(x)
        da=np.zeros(N+1,complex); db=np.zeros(N+1,complex)
        c=dV/(2j*w)
        da[1:]=-c*(a[:-1]*abs(u)**2+b[:-1]*np.conj(u)**2)
        db[1:]= c*(a[:-1]*u**2+b[:-1]*abs(u)**2)
        return np.concatenate([[du,(VPT(x)-w*w)*u],da,db])
    y0=np.zeros(2+2*(N+1),complex)
    y0[0]=np.exp(-1j*w*XL); y0[1]=-1j*w*y0[0]; y0[2]=1.0
    sol=solve_ivp(rhs,[XL,XR],y0,rtol=1e-10,atol=1e-13,method='DOP853')
    y=sol.y[:,-1]; u,du=y[0],y[1]; a=y[2:3+N]; b=y[3+N:]
    psi=a*u+b*np.conj(u); dpsi=a*du+b*np.conj(du)   # order-n contributions
    V=V0(r_of_x(XR),l,s)+bump(XR,eps,x0,sig); k=np.sqrt(w*w-V)
    # psi = k^{-1/2}(B e^{-iS} + ...);  B e^{-iS}= k^{1/2}(psi - dpsi/(ik))/2 ; normalise to plane wave amplitude: |A_in| = |B| / sqrt(w)?  flux: Gamma = w/|B|^2
    Bn=np.sqrt(k)*(psi-dpsi/(1j*k))/2/np.sqrt(w)   # order coefficients, |sum|^2 = 1/Gamma
    return Bn
def pade_at1(c,m,n):
    # [m/n] Pade of sum c_k p^k at p=1
    from scipy.interpolate import pade
    P,Q=pade(c[:m+n+1],n,m)
    return P(1)/Q(1)
if __name__=='__main__':
    out={}
    for l in [1,2]:
        for w in [0.15,0.2,0.3,0.4,0.5,0.6]:
            ex=greybody(w,l,0)
            Bn=hpm(w,l,0)
            Bf=hpm(w,l,0,ref='free')
            TN=[1/abs(np.sum(Bn[:n+1]))**2 for n in range(len(Bn))]
            TF=[1/abs(np.sum(Bf[:n+1]))**2 for n in range(len(Bf))]
            try: Tp=[1/abs(pade_at1(Bn,k,k))**2 for k in range(1,6)]
            except Exception as e: Tp=[]
            out[f'{l}_{w}']=dict(ex=ex,TN=TN,TF=TF,Tp=Tp)
            print(l,w,'exact %.8e'%ex)
            print('  PT  ',' '.join('%.2e'%abs(t/ex-1) for t in TN))
            print('  free',' '.join('%.2e'%abs(t/ex-1) for t in TF))
            print('  pade',' '.join('%.2e'%abs(t/ex-1) for t in Tp),flush=True)
    json.dump(out,open('hpm.json','w'))
