import json,numpy as np
from core import *
kj=json.load(open('kern.json')); gb=json.load(open('gban.json')); tr=json.load(open('track.json')); hp=json.load(open('hpm.json'))
def coords(xs,ys,fmt='%.4g'):
    return ''.join('('+(fmt%a)+','+(fmt%b)+')' for a,b in zip(xs,ys))
out={}
# Fig kernels: |K_omega(x)| QNM for 20 and 22, x in [-15,90]
for key in ['20','22']:
    x=np.array(kj[key]['x']); K=np.array(kj[key]['Kr'])+1j*np.array(kj[key]['Ki'])
    m=(x>=-15)&(x<=95); xs=x[m]; Ks=abs(K[m])
    idx=np.linspace(0,len(xs)-1,160).astype(int)
    out['kq'+key]=coords(xs[idx],Ks[idx])
# greybody kernel at w ~ 0.48 for l=2 scalar: recompute on fine grid
x=np.linspace(-15,95,1101)
K,G,_=greybody_kernel(0.48,2,0,x)
out['kg20']=coords(x[::5],K[::5])
K2,G2,_=greybody_kernel(0.37,2,2,x)
out['kg22']=coords(x[::5],K2[::5])
# sensitivity vs x0 (sigma=2): QNM |C| and GB plateau for all
for key in ['10','20','30','22','32']:
    rows=kj[key]['lin']['2.0']; X=[r[0] for r in rows if r[0]>=0 and r[0]%5==0]; C=[abs(complex(r[1],r[2])) for r in rows if r[0]>=0 and r[0]%5==0]
    out['q'+key]=coords(X,C)
    g=[r for r in gb[key]['2.0'] if r[0]%5==0]
    out['g'+key]=coords([r[0] for r in g],[r[1] for r in g])
# trajectories
for k in tr:
    p=tr[k]; out['tr'+k]=coords([a[1] for a in p],[a[2] for a in p],'%.5f')
# HPM conv
for l in [1,2]:
    for w in [0.2,0.4,0.6]:
        d=hp[f'{l}_{w}']; ex=d['ex']
        out[f'hpt{l}_{w}']=coords(range(11),[max(abs(t/ex-1),1e-10) for t in d['TN']],'%.3g')
        out[f'hpf{l}_{w}']=coords(range(11),[max(abs(t/ex-1),1e-10) for t in d['TF']],'%.3g')
json.dump(out,open('figdata.json','w'))
for k,v in out.items(): print(k,len(v))
