import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import lambertw
M=1.0
def r_of_x(x):
    x=np.asarray(x,dtype=float)
    y=x/(2*M)-1
    yy=np.minimum(y,600.)
    w=lambertw(np.exp(yy)).real
    big=y>600.
    if np.any(big):
        wb=y[big]-np.log(y[big])
        for _ in range(6): wb=wb-(wb+np.log(wb)-y[big])/(1+1/wb)
        w=np.where(big,0,w); w[big]=wb
    out=2*M*(1+w)
    return out if out.ndim else float(out)
def V0(r,l,s):
    f=1-2*M/r
    return f*(l*(l+1)/r**2+(1-s*s)*2*M/r**3)
def bump(x,eps,x0,sig):
    return eps*np.exp(-(x-x0)**2/(2*sig**2))
# ---------- QNM via complex-scaled shooting ----------
TH=np.deg2rad(30.)
def rW(x):
    return 2*M*(1+lambertw(np.exp(x/(2*M)-1)))
def _rhs(t,y,w2,l,s,eps,x0,sig,xa,dirn):
    # y=[r,psi,dpsi/dx]; param t real, x = xa + t*dirn
    r,p,dp=y
    x=xa+t*dirn
    if np.real(x)<20: r=rW(x)
    V=V0(r,l,s)+bump(x,eps,x0,sig)
    f=1-2*M/r
    return [f*dirn, dp*dirn, (V-w2)*p*dirn]
def _r_along(xa,dirn,T,ra):
    sol=solve_ivp(lambda t,y:[(1-2*M/y[0])*dirn],[0,T],[complex(ra)],rtol=1e-12,atol=1e-14,method='DOP853')
    return sol.y[0,-1]
class Shooter:
    def __init__(s_,l,s,eps=0.,x0=10.,sig=2.,XL=-20.,XR=None,T=250.,th=TH):
        s_.l,s_.s,s_.eps,s_.x0,s_.sig=l,s,eps,x0,sig
        s_.XL=XL; s_.XR=XR if XR is not None else max(25.,x0+6*sig)
        s_.T=T
        s_.dR=np.exp(1j*th); s_.dL=-np.exp(1j*th)
        s_.rL=r_of_x(s_.XL); s_.rR=r_of_x(s_.XR)
        s_.rLend=_r_along(s_.XL,s_.dL,T,s_.rL)
        s_.rRend=_r_along(s_.XR,s_.dR,T,s_.rR)
        s_.xm=0.5*(s_.XL+s_.XR)
    def _side(s_,w,side):
        w2=w*w;l,s=s_.l,s_.s
        if side=='R':
            xa,d,T,rend=s_.XR,s_.dR,s_.T,s_.rRend; sgn=1
        else:
            xa,d,T,rend=s_.XL,s_.dL,s_.T,s_.rLend; sgn=-1
        xend=xa+T*d
        Vend=V0(rend,l,s)+bump(xend,s_.eps,s_.x0,s_.sig)
        k=np.sqrt(w2-Vend+0j)
        if np.real(k/w)<0:k=-k
        y0=[rend,1.0+0j,sgn*1j*k]   # outgoing at right (e^{ikx}), ingoing at left (e^{-ikx})
        # integrate inward t: T->0 along ray
        sol=solve_ivp(_rhs,[T,0],y0,args=(w2,l,s,s_.eps,s_.x0,s_.sig,xa,d),rtol=1e-13,atol=1e-30,method='DOP853')
        yr=sol.y[:,-1]
        # then along real axis to xm
        sol2=solve_ivp(_rhs,[0,s_.xm-xa],yr,args=(w2,l,s,s_.eps,s_.x0,s_.sig,xa,1.0),rtol=1e-13,atol=1e-30,method='DOP853')
        return sol2.y[1,-1],sol2.y[2,-1]
    def wronsk(s_,w):
        pl,dpl=s_._side(w,'L');pr,dpr=s_._side(w,'R')
        return (pl*dpr-pr*dpl)/(pl*pr)
    def find(s_,w0,tol=1e-11):
        z0=complex(w0);z1=z0*(1+1e-4)
        f0=s_.wronsk(z0);f1=s_.wronsk(z1)
        for it in range(60):
            z2=z1-f1*(z1-z0)/(f1-f0)
            if abs(z2-z1)<tol: return z2
            z0,f0=z1,f1;z1=z2;f1=s_.wronsk(z1)
        return complex('nan')

# ---------- full eigenfunction on contour, normalization, kernel ----------
def eigfun(sh,w,n=4000):
    """return dict with real-axis grid x, psi(x) (matched), and bilinear norm int psi^2 dx over full contour"""
    w2=w*w;l,s=sh.l,sh.s
    out={}
    pieces={}
    for side in ['L','R']:
        if side=='R': xa,d,T,rend,sgn=sh.XR,sh.dR,sh.T,sh.rRend,1
        else: xa,d,T,rend,sgn=sh.XL,sh.dL,sh.T,sh.rLend,-1
        xend=xa+T*d
        Vend=V0(rend,l,s)+bump(xend,sh.eps,sh.x0,sh.sig)
        k=np.sqrt(w2-Vend+0j)
        if np.real(k/w)<0:k=-k
        y0=[rend,1.0+0j,sgn*1j*k]
        tt=np.linspace(T,0,n)
        s1=solve_ivp(_rhs,[T,0],y0,t_eval=tt,args=(w2,l,s,sh.eps,sh.x0,sh.sig,xa,d),rtol=1e-13,atol=1e-30,method='DOP853')
        xr=np.linspace(0,sh.xm-xa,n)
        s2=solve_ivp(_rhs,[0,sh.xm-xa],s1.y[:,-1],t_eval=xr,args=(w2,l,s,sh.eps,sh.x0,sh.sig,xa,1.0),rtol=1e-13,atol=1e-30,method='DOP853')
        pieces[side]=(tt,s1.y[1],d,xa+xr,s2.y[1],s2.y[2])
    # match at xm
    cL=1.0; cR=pieces['L'][4][-1]/pieces['R'][4][-1]
    from scipy.integrate import simpson as _simp
    trap=lambda y,x:_simp(y,x=x)
    norm=0
    tt,pr,d,xs,pre,dpre=pieces['L']
    norm+=d*trap(pr**2,tt)+trap(pre**2,xs)
    tt,pr,d,xs,pre,dpre=pieces['R']
    norm+=cR**2*(-d*trap(pr**2,tt)-trap(pre**2,xs))
    # real grid
    xL=pieces['L'][3]; pL=pieces['L'][4]*cL
    xR=pieces['R'][3][::-1]; pR=(pieces['R'][4]*cR)[::-1]
    x=np.concatenate([xL,xR[1:]]); p=np.concatenate([pL,pR[1:]])
    return x,p,norm,pieces,cR

# ---------- greybody factor ----------
def greybody(w,l,s,eps=0.,x0=10.,sig=2.,XL=-60.,XR=None):
    """Gamma = |T|^2 for real w; psi ~ e^{-iwx} at horizon."""
    if XR is None: XR=max(600., x0+15*sig)
    def rhs(x,y):
        r=r_of_x(x)
        V=V0(r,l,s)+bump(x,eps,x0,sig)
        return [y[1],(V-w*w)*y[0]]
    y0=[np.exp(-1j*w*XL),-1j*w*np.exp(-1j*w*XL)]
    sol=solve_ivp(rhs,[XL,XR],y0,rtol=1e-10,atol=1e-12,method='DOP853')
    p,dp=sol.y[0,-1],sol.y[1,-1]
    V=V0(r_of_x(XR),l,s)+bump(XR,eps,x0,sig)
    k=np.sqrt(w*w-V)
    B2=k*abs(p-dp/(1j*k))**2/4
    return w/B2

def greybody_kernel(w,l,s,xgrid,XL=-60.,XR=800.,eps=0.,x0=10.,sig=2.):
    def rhs(x,y):
        V=V0(r_of_x(x),l,s)+bump(x,eps,x0,sig)
        return [y[1],(V-w*w)*y[0]]
    yL=[np.exp(-1j*w*XL),-1j*w*np.exp(-1j*w*XL)]
    sL=solve_ivp(rhs,[XL,xgrid[-1]],yL,t_eval=xgrid,rtol=1e-10,atol=1e-12,method='DOP853',dense_output=True)
    V=V0(r_of_x(XR),l,s); k=np.sqrt(w*w-V)
    yR=[1.0+0j,1j*k]
    sR=solve_ivp(rhs,[XR,xgrid[0]],yR,t_eval=xgrid[::-1],rtol=1e-10,atol=1e-12,method='DOP853')
    pL,dpL=sL.y[0],sL.y[1]; pR,dpR=sR.y[0][::-1],sR.y[1][::-1]
    W=pL*dpR-dpL*pR
    Wm=W[len(W)//2]
    # Gamma
    pe,dpe=sL.sol(xgrid[-1])
    G=greybody(w,l,s,eps=eps,x0=x0,sig=sig)
    return 2*G*np.real(pL*pR/Wm),G,np.std(W)/abs(Wm)
