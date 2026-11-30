# Exact linear-acoustic solution in a pressure-release disk (Fourier-Bessel), for the V2 pulse-focusing verification.
# p'(r,th,t)=sum_nm [a_nm cos(w t)+b_nm/w sin(w t)] J_n(k r) cos(n th), k=j_nm/R, w=c k, p'(R)=0.
# Initial data as in sembian_column_stag: p'=A exp(-((x-xp)/w0)^2) W(r), u=p'/(rho c) e_x  ->  p'_t=-c dp'/dx.
import sys, numpy as np
from scipy.special import jv, jn_zeros
R=11e-3; c=1500.80; A=5e5; xp=-5.5e-3; rw=(0.75,0.95)
w0=float(sys.argv[1]); out=sys.argv[2]
kmax=9.0/w0; jmax=kmax*R
def p0(x,y):
    s=np.clip((np.sqrt(x**2+y**2)/R-rw[0])/(rw[1]-rw[0]),0,1)
    return A*np.exp(-((x-xp)/w0)**2)*np.cos(0.5*np.pi*s)**2
Nr=int(12*jmax)+200; Nt=2*int(jmax)+64
r=(np.arange(Nr)+0.5)*R/Nr; th=2*np.pi*np.arange(Nt)/Nt
RR,TT=np.meshgrid(r,th,indexing='ij'); X=RR*np.cos(TT); Y=RR*np.sin(TT)
h=1e-3*w0
f1=p0(X,Y); f2=-c*(p0(X+h,Y)-p0(X-h,Y))/(2*h)
F1=np.fft.rfft(f1,axis=1)/Nt; F2=np.fft.rfft(f2,axis=1)/Nt
modes=[]
nmax=int(jmax)+2
for n in range(0,min(nmax,F1.shape[1])):
    cn1=(F1[:,n].real*(1 if n==0 else 2)); cn2=(F2[:,n].real*(1 if n==0 else 2))
    M=int(jmax/np.pi)+3; z=jn_zeros(n,M); z=z[z<jmax]
    for j in z:
        Jr=jv(n,j*r/R); nrm=0.5*R**2*jv(n+1,j)**2
        a=np.sum(cn1*Jr*r)*(R/Nr)/nrm; b=np.sum(cn2*Jr*r)*(R/Nr)/nrm
        modes.append((n,j/R,a,b))
modes=np.array(modes); print('modes',len(modes),'Nr',Nr,'Nt',Nt)
n=modes[:,0]; k=modes[:,1]; a=modes[:,2]; b=modes[:,3]; om=c*k
# evaluation: a near-axis strip x in [-R,R], y in [0,2 mm], times 0..18 us
xs=np.linspace(3e-3,10e-3,351); ys=np.linspace(0,1e-3,11); ts=np.arange(11e-6,17e-6,0.01e-6)
XX,YY=np.meshgrid(xs,ys,indexing='ij'); rr=np.sqrt(XX**2+YY**2).ravel(); tt=np.arctan2(YY,XX).ravel(); inside=rr<R
phi=np.zeros((len(modes),inside.sum()))
for i in range(len(modes)):
    phi[i]=jv(n[i],k[i]*rr[inside])*np.cos(n[i]*tt[inside])
pmin=[];xmin=[];ymin=[];axis=[]
for t in ts:
    coef=a*np.cos(om*t)+b*np.sin(om*t)/om
    p=coef@phi; i=np.argmin(p)
    pmin.append(p[i]); xmin.append(rr[inside][i]*np.cos(tt[inside][i])); ymin.append(rr[inside][i]*np.sin(tt[inside][i]))
pmin=np.array(pmin); i=np.argmin(pmin)
print("w0=%.2e  focal min p'=%.4f MPa (gain %.3f) at t=%.3f us, x=%.3f mm, y=%.3f mm"%(w0,pmin[i]/1e6,-pmin[i]/A,ts[i]*1e6,xmin[i]*1e3,ymin[i]*1e3))
# initial-data reconstruction check at t=0 on the strip
p_t0=(a@phi); print("reconstruction error at t=0: %.2e of A"%(np.max(abs(p_t0-p0(rr[inside]*np.cos(tt[inside]),rr[inside]*np.sin(tt[inside]))))/A))
np.savetxt(out,np.c_[ts,pmin,xmin,ymin],header="t [s], min p' over |y|<2mm [Pa], x, y")
