from core import *
from leaver import qnm
from scipy.integrate import simpson
import json,sys
G={(1,0):0.29-0.098j,(2,0):0.48-0.097j,(3,0):0.675-0.0965j,(2,2):0.37-0.089j,(3,2):0.599-0.0927j}
out={}
for (l,s),g in G.items():
    wL=qnm(l,s,g)
    sh=Shooter(l,s,XR=100.,T=300.); w=sh.find(wL)
    x,p,norm,_,_=eigfun(sh,w,n=60000)
    K=p**2/(2*w*norm)
    res={}
    for sig in [0.5,1.,2.,4.]:
        res[sig]=[[x0,*(lambda c:[c.real,c.imag])(simpson(K*bump(x,1,x0,sig),x=x))] for x0 in np.arange(-10,61,1.0)]
    out[f'{l}{s}']=dict(wL=[wL.real,wL.imag],wS=[w.real,w.imag],lin=res,x=x[::30].tolist(),Kr=K[::30].real.tolist(),Ki=K[::30].imag.tolist())
    print(l,s,wL,w,flush=True)
    for x0 in [5,10,15,20,30,40,50]:
        c=[r for r in res[2.] if r[0]==x0][0]; print('  ',x0,abs(complex(c[1],c[2])),complex(c[1],c[2]))
json.dump(out,open('kern.json','w'))
