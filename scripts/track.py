from core import *
from multiprocessing import Pool
import json
w0=0.483643872210713-0.09675877597828786j
def track(args):
    l,s,x0,sig,e0,e1=args
    le=np.log10(e0); path=[(0.0,w0)]
    sh=Shooter(l,s,eps=10**le,x0=x0,sig=sig); w=sh.find(w0); path.append((10**le,w))
    dle=0.05
    while le<np.log10(e1):
        # extrapolate in eps linearly
        (ea,wa),(eb,wb)=path[-2],path[-1]
        en=10**(le+dle); g=wb+(wb-wa)/(eb-ea)*(en-eb)
        sh=Shooter(l,s,eps=en,x0=x0,sig=sig); w=sh.find(g)
        if (not np.isfinite(w)) or abs(w-g)>0.2*abs(wb-wa)+1e-6:
            dle/=2
            if dle<1e-4: break
            continue
        path.append((en,w)); le+=dle; dle=min(dle*1.5,0.05)
    return [(e,w.real,w.imag) for e,w in path]
jobs=[(2,0,30.,2.,1e-6,1e-2),(2,0,40.,2.,1e-7,1e-2),(2,0,50.,2.,1e-8,1e-3),(2,0,20.,2.,1e-5,3e-2)]
with Pool(4) as P: res=P.map(track,jobs)
json.dump({f'{j[2]}':r for j,r in zip(jobs,res)},open('track.json','w'))
for j,r in zip(jobs,res):
    print(j[2],len(r),'last eps %.2e'%r[-1][0],'w=%.4f%+.4fi'%(r[-1][1],r[-1][2]))
    for e,a,b in r[::max(1,len(r)//12)]: print('   %.2e %.5f %.5f'%(e,a,b))
