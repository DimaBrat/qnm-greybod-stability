from core import *
from multiprocessing import Pool
import json,time
x=np.linspace(-40,130,6801)
def job(a):
    l,s,w=a
    K,G,werr=greybody_kernel(w,l,s,x)
    return K.astype(np.float32),G
if __name__=='__main__':
    ws=np.linspace(0.05,1.2,231)
    out={}
    t=time.time()
    with Pool(4) as P:
        for l,s in [(2,0),(1,0),(3,0),(2,2),(3,2)]:
            r=P.map(job,[(l,s,w) for w in ws])
            K=np.array([a[0] for a in r]); G=np.array([a[1] for a in r])
            np.savez(f'gbk_{l}{s}.npz',x=x,w=ws,K=K,G=G)
            print(l,s,time.time()-t,flush=True)
