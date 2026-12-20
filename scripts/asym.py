import json,numpy as np
from scipy.integrate import simpson
gb=json.load(open('gban.json')); kj=json.load(open('kern.json'))
for key in ['20','10','30','22','32']:
    d=np.load(f'gbk_{key}.npz'); ws,G=d['w'],d['G']
    print('== l,s',key)
    for sig in ['1.0','2.0','4.0']:
        s=float(sig)
        est=np.sqrt(2*np.pi)*s*np.exp(-2*ws**2*s**2)*G*np.sqrt(np.clip(1-G,0,1))/ws
        num=[r[1] for r in gb[key][sig] if r[0]>=40]
        print('  sig',s,'GB asym %.4f'%est.max(),'at w=%.3f'%ws[est.argmax()],' numeric(x0>=40) %.4f..%.4f'%(min(num),max(num)))
    # QNM
    wr,wi=kj[key]['wL']; w=complex(wr,wi); g=-wi
    for sig in ['0.5','1.0','2.0','4.0']:
        s=float(sig)
        rows=kj[key]['lin'][sig] if sig in kj[key]['lin'] else kj[key]['lin'][str(s)]
        X=np.array([r[0] for r in rows]); C=np.array([complex(r[1],r[2]) for r in rows])
        m=(X>=30)
        # fit |C| = A exp(2 g x0)
        A=np.exp(np.mean(np.log(abs(C[m]))-2*g*X[m]))
        pred=np.sqrt(2*np.pi)*s*abs(np.exp(-2*w*w*s*s))
        print('  sig',s,'QNM: |C|e^{-2g x0} = %.4e (std rel %.3f)'%(A,np.std(np.log(abs(C[m]))-2*g*X[m])),' A/(sqrt(2pi)s|e^{-2w^2s^2}|)= %.4e'%(A/pred), ' |C(50)|=%.3e'%abs(C[X==50][0]))
