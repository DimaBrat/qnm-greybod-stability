import json,numpy as np
from core import *
kj=json.load(open('kern.json')); fd=json.load(open('figdata.json')); tr=json.load(open('track.json'))
def co(xs,ys,f='%.3g'): return ''.join('(%s,%s)'%(f%a,f%b) for a,b in zip(xs,ys))
L=[]
# kernels
kq={}
for key in ['20','22']:
    x=np.array(kj[key]['x']); K=np.array(kj[key]['Kr'])+1j*np.array(kj[key]['Ki'])
    m=(x>=-15)&(x<=90); xs=x[m]; Ks=abs(K[m]); idx=np.linspace(0,len(xs)-1,110).astype(int)
    kq[key]=co(xs[idx],Ks[idx])
x=np.linspace(-15,90,701)
K,_,_=greybody_kernel(0.48,2,0,x); K2,_,_=greybody_kernel(0.37,2,2,x)
kg20=co(x[::4],K[::4]); kg22=co(x[::4],K2[::4])
fig_kern=r'''\begin{figure}[t]
\centering
\begin{tikzpicture}
\begin{axis}[ymode=log, width=0.49\textwidth, height=6cm, xlabel={$x$}, ylabel={$|K^{\rm QNM}_0(x)|$}, grid=major, legend pos=north west, legend style={font=\footnotesize}, xmin=-15, xmax=90]
\addplot[blue, thick] coordinates {%s};
\addlegendentry{scalar, $l=2$}
\addplot[red, thick, dashed] coordinates {%s};
\addlegendentry{axial grav., $l=2$}
\addplot[black, dotted, thick, domain=5:90] {0.02*exp(0.19352*x)};
\addlegendentry{$\propto e^{2\gamma x}$}
\end{axis}
\end{tikzpicture}\hfill
\begin{tikzpicture}
\begin{axis}[width=0.49\textwidth, height=6cm, xlabel={$x$}, ylabel={$K_\omega(x)$ (greybody)}, grid=major, legend pos=north east, legend style={font=\footnotesize}, xmin=-15, xmax=90]
\addplot[blue, thick] coordinates {%s};
\addlegendentry{scalar, $l=2$, $\omega=0.48$}
\addplot[red, dashed] coordinates {%s};
\addlegendentry{axial grav., $l=2$, $\omega=0.37$}
\end{axis}
\end{tikzpicture}
\caption{First-order sensitivity kernels. Left: modulus of the QNM kernel $K^{\rm QNM}_0=\psi_0^2/(2\omega_0\langle\psi_0,\psi_0\rangle)$ of the fundamental mode, Eq.~\eqref{eq:qnmkernel}, on the real axis; it grows as $e^{2\gamma x}$ on both sides of the barrier (dotted line: slope $2\gamma$ for the scalar mode). Right: greybody kernel $K_\omega(x)=2\Tgb\,\mathrm{Re}[u_hu_+/W]$ at a frequency close to the barrier top; outside the barrier it oscillates with period $\pi/\omega$ and bounded amplitude $\Tgb\sqrt{1-\Tgb}/\omega$.}
\label{fig:kernels}
\end{figure}
'''%(kq['20'],kq['22'],kg20,kg22)
# sens all
names={'10':('scalar, $l=1$','green!60!black','triangle*'),'20':('scalar, $l=2$','blue','*'),'30':('scalar, $l=3$','orange','diamond*'),'22':('axial, $l=2$','red','square*'),'32':('axial, $l=3$','violet','pentagon*')}
gb=json.load(open('gban.json'))
pq=[];pg=[]
for k,(n,c,m) in names.items():
    rows=[r for r in kj[k]['lin']['2.0'] if r[0]>=0 and r[0]%5==0]
    pq.append(r'\addplot[%s, mark=%s, mark size=1.5pt] coordinates {%s};'%(c,m,co([r[0] for r in rows],[abs(complex(r[1],r[2])) for r in rows]))+'\n'+r'\addlegendentry{%s}'%n)
    g=[r for r in gb[k]['2.0'] if r[0]%5==0]
    pg.append(r'\addplot[%s, mark=%s, mark size=1.5pt] coordinates {%s};'%(c,m,co([r[0] for r in g],[r[1] for r in g]))+'\n'+r'\addlegendentry{%s}'%n)
fig_all=r'''\begin{figure}[t]
\centering
\begin{tikzpicture}
\begin{axis}[ymode=log, width=0.49\textwidth, height=6.5cm, xlabel={$x_0$}, ylabel={$|\delta\omega_0|/\varepsilon$}, grid=major, legend pos=north west, legend style={font=\scriptsize}, xmin=0, xmax=60]
%s
\end{axis}
\end{tikzpicture}\hfill
\begin{tikzpicture}
\begin{axis}[ymode=log, width=0.49\textwidth, height=6.5cm, xlabel={$x_0$}, ylabel={$\sup_\omega|\delta\Tgb|/\varepsilon$}, grid=major, legend pos=south west, legend style={font=\scriptsize}, xmin=0, xmax=60, ymin=0.03, ymax=30]
%s
\end{axis}
\end{tikzpicture}
\caption{Linear sensitivity of the fundamental QNM (left) and of the greybody factor (right) to a Gaussian bump of width $\sigma=2$ at position $x_0$, for scalar ($l=1,2,3$) and axial gravitational ($l=2,3$) perturbations. Note the different vertical ranges: the QNM coefficients grow by three to four orders of magnitude, the greybody coefficients decrease and saturate.}
\label{fig:sensall}
\end{figure}
'''%('\n'.join(pq),'\n'.join(pg))
# trajectories
cols={'20.0':'green!60!black','30.0':'blue','40.0':'red','50.0':'orange'}
pt=[]
for k,c in cols.items():
    p=tr[k]; idx=np.unique(np.linspace(0,len(p)-1,60).astype(int))
    pt.append(r'\addplot[%s, thick] coordinates {%s};'%(c,co([p[i][1] for i in idx],[p[i][2] for i in idx],'%.5f'))+'\n'+r'\addlegendentry{$x_0=%d$}'%int(float(k)))
cav=[(0.2808,-0.1098),(0.3809,-0.1133),(0.4747,-0.0958),(0.5028,-0.1213),(0.5851,-0.1657),(0.6654,-0.2022)]
fig_tr=r'''\begin{figure}[t]
\centering
\begin{tikzpicture}
\begin{axis}[width=0.75\textwidth, height=7cm, xlabel={$\mathrm{Re}\,\omega$}, ylabel={$\mathrm{Im}\,\omega$}, grid=major, legend pos=south east, legend style={font=\footnotesize}, xmin=0.25, xmax=0.7, ymin=-0.21, ymax=-0.04]
%s
\addplot[only marks, mark=o, black] coordinates {%s};
\addlegendentry{all zeros, $x_0=30$, $\varepsilon=2.5\times10^{-4}$}
\addplot[only marks, mark=x, mark size=4pt, black, thick] coordinates {(0.48364,-0.09676)};
\addlegendentry{$\omega_0$ (no bump)}
\end{axis}
\end{tikzpicture}
\caption{Trajectories of the fundamental scalar $l=2$ mode in the complex plane as the bump amplitude grows from $\varepsilon=0$ to $\varepsilon=10^{-2}$ ($3\times10^{-2}$ for $x_0=20$, $10^{-3}$ for $x_0=50$), $\sigma=2$, obtained by adaptive continuation. The mode moves continuously and becomes less damped. Open circles: all zeros of $A_{\rm in}$ found in the window for $x_0=30$, $\varepsilon=2.5\times10^{-4}$; besides the deformed fundamental mode they form a family of cavity modes.}
\label{fig:traj}
\end{figure}
'''%('\n'.join(pt),co(*zip(*cav),f='%.4f'))
hp=json.load(open('hpm.json'))
ph=[]
for w,c in [(0.2,'blue'),(0.4,'red'),(0.6,'green!60!black')]:
    d=hp[f'2_{w}']; ex=d['ex']
    ph.append(r'\addplot[%s, mark=*, mark size=1.5pt] coordinates {%s};'%(c,co(range(11),[max(abs(t/ex-1),1e-10) for t in d['TN']]))+'\n'+r'\addlegendentry{PT, $\omega=%g$}'%w)
    ph.append(r'\addplot[%s, dashed, mark=o, mark size=1.5pt] coordinates {%s};'%(c,co(range(11),[max(abs(t/ex-1),1e-10) for t in d['TF']]))+'\n'+r'\addlegendentry{free, $\omega=%g$}'%w)
fig_hpm=r'''\begin{figure}[t]
\centering
\begin{tikzpicture}
\begin{axis}[ymode=log, width=0.7\textwidth, height=6.5cm, xlabel={order $N$}, ylabel={$|\Tgb^{(N)}/\Tgb-1|$}, grid=major, legend columns=2, legend pos=south west, legend style={font=\scriptsize}, ymin=1e-10, ymax=1e5]
%s
\end{axis}
\end{tikzpicture}
\caption{Convergence of the homotopy (Volterra) series for the scalar $l=2$ greybody factor. Solid: P\"oschl--Teller reference; dashed: free-wave reference (Born series). The plateau near $10^{-9}$ is the accuracy of the reference solution.}
\label{fig:hpm}
\end{figure}
'''%'\n'.join(ph)
open('fig_kern.tex','w').write(fig_kern); open('fig_all.tex','w').write(fig_all); open('fig_tr.tex','w').write(fig_tr); open('fig_hpm.tex','w').write(fig_hpm)
for f in ['fig_kern','fig_all','fig_tr','fig_hpm']: print(f,len(open(f+'.tex').read()))
