from core import *
from multiprocessing import Pool
import json,sys,itertools
def modes(args):
    l,s,eps,x0,sig,starts=args
    sh=Shooter(l,s,eps=eps,x0=x0,sig=sig,th=np.deg2rad(40))
    found=[]
    for g in starts:
        try: r=sh.find(g,tol=1e-10)
        except Exception: continue
        if not np.isfinite(r) or r.imag>0 or r.real<0.05 or r.imag<-0.6: continue
        if abs(sh.wronsk(r))>1e-6: continue
        if all(abs(r-f)>1e-6 for f in found): found.append(r)
    return found
def spectrum(l,s,eps,x0,sig,re=(0.15,0.85),im=(-0.01,-0.4),n=(15,8),P=None):
    starts=[complex(a,b) for a in np.linspace(*re,n[0]) for b in np.linspace(*im,n[1])]
    chunks=[starts[i::4] for i in range(4)]
    res=P.map(modes,[(l,s,eps,x0,sig,c) for c in chunks])
    allm=[]
    for r in res:
        for m in r:
            if all(abs(m-f)>1e-6 for f in allm): allm.append(m)
    return sorted(allm,key=lambda z:z.real)
if __name__=='__main__':
    with Pool(4) as P:
        out={}
        for x0,eps in [(30,2.5e-4),(30,7.9e-4),(30,2.5e-3),(40,3.6e-4),(40,1.2e-3),(50,1.7e-6),(50,5.2e-6)]:
            m=spectrum(2,0,eps,x0,2.,P=P)
            out[f'{x0}_{eps}']=[[z.real,z.imag] for z in m]
            print(x0,eps,[f'{z:.4f}' for z in m],flush=True)
    json.dump(out,open('spec1.json','w'))
