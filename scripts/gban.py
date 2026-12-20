from core import *
from scipy.integrate import simpson
import json
res={}
for l,s in [(2,0),(1,0),(3,0),(2,2),(3,2)]:
    d=np.load(f'gbk_{l}{s}.npz'); x,ws,K,G=d['x'],d['w'],d['K'].astype(float),d['G']
    r={}
    for sig in [1.,2.,4.]:
        rows=[]
        for x0 in [0,2.5,5,7.5,10,15,20,25,30,35,40,45,50,55,60]:
            dG=simpson(K*bump(x,1,x0,sig)[None,:],x=x,axis=1)
            i=np.argmax(abs(dG))
            rows.append([x0,float(abs(dG[i])),float(ws[i])])
        r[sig]=rows
    res[f'{l}{s}']=r
    print(l,s,' '.join('%g:%.3f@%.2f'%tuple(a) for a in r[2.]))
json.dump(res,open('gban.json','w'))
