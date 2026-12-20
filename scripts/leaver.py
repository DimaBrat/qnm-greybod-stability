import mpmath as mp
mp.mp.dps=30
def cf(w,l,s,N=3000):
    # units 2M=1
    i=mp.mpc(0,1)
    a=lambda n:n*n+(2-2*i*w)*n+1-2*i*w
    b=lambda n:-(2*n*n+(2-8*i*w)*n-8*w*w-4*i*w+l*(l+1)+1-s*s)
    g=lambda n:n*n-4*i*w*n-4*w*w-s*s
    t=mp.mpc(0)
    for n in range(N,0,-1):
        t=g(n)/(b(n)-a(n)*t)
    return b(0)-a(0)*t
def qnm(l,s,guessM1):
    w=mp.findroot(lambda z:cf(z,l,s),mp.mpc(2*guessM1))
    return complex(w)/2
if __name__=='__main__':
    print(qnm(2,0,0.48-0.097j),qnm(2,2,0.37-0.089j))
