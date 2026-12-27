# Errors of the four runs against the conventional and the EOS-density reference. Usage: errors.py <dir with the monitor files>
import sys,numpy as np
run=sys.argv[1]; L=1e5; TI=500.; kv,kl=1.,5.; a0=1e-4; cp=2000.; rl0=50.; r0=5.
G={'hot':(-49.2885680671,5.3787341249),'cold':(-81.8561894984,-5.2263133252)}
from design import conv
from math import erf,erfc,exp,sqrt,pi
def grad(d,T):   # slope at 0 of the parabola through (0,TI),(d1,T1),(d2,T2)
    return ((T[0]-TI)*d[1]**2-(T[1]-TI)*d[0]**2)/(d[0]*d[1]*(d[1]-d[0]))
for c in ('hot','cold'):
    dl=3. if c=='hot' else -3.; lc,llc=conv(TI,60.,dl,L,cp,cp,kv,kl,r0,rl0)
    for nx in (64,128):
        n=f'st2_{c}_nx{nx}'; d=np.loadtxt(f'{run}/{n}_interface.gz',skiprows=2); ms=np.loadtxt(f'{run}/{n}_massstep.gz',skiprows=2)
        t=d[:,1]; I=slice(None,None); end=-1; dx=4e-3/nx
        print(f'== {n}: failed {ms[-1,4]:g} held {ms[-1,5]:g} cells emptied {ms[-1,6]:g}; mixed cells/row max {d[:,22].max():g}; VF y-spread end {d[-1,23]:.1e}; far dT_l max {d[:,24].max():.1e}; p_I-p {d[:,17].min()-1e5:+.0f} to {d[:,17].max()-1e5:+.0f} Pa; interface crosses {(d[-1,2]-d[0,2])/dx:.1f} cells')
        q={'disp':(d[:,2]-d[0,2],d[:,3]-d[0,3],d[:,4]-d[0,4]),'mass':(d[:,5],d[:,6],d[:,7]),'Qv':(d[:,8],d[:,9],d[:,10]),'Ql':(d[:,11],d[:,12],d[:,13]),'Qwall':(d[:,14],d[:,15],d[:,16])}
        print('  end of run, error [%] vs EOS-density / conventional: '+' | '.join(f'{k} {100*(s[-1]/r[-1]-1):+.2f} / {100*(s[-1]/v[-1]-1):+.2f}' for k,(s,r,v) in q.items()))
        print('  offset at start of xI [um]: %.4f; largest |error| in time, in %% of the end value: '%(1e6*(d[0,2]-d[0,3]))+' '.join(f'{k} {100*np.abs(s-r).max()/abs(r[-1]):.2f}' for k,(s,r,v) in q.items()))
        print('  (Qv+Ql)/(M L)-1 = %+.3f %%'%(100*((d[-1,8]+d[-1,11])/(d[-1,5]*L)-1)))
        e=np.searchsorted(t,np.linspace(t[0],t[-1]+1e-15,13)); e[-1]=len(t)-1
        for k in ('mass','Qv','Ql'):
            s,r,v=q[k]; print('  flux %-4s 12 windows [%% EOS]: '%k+' '.join('%+.2f'%(100*((s[b]-s[a])/(r[b]-r[a])-1)) for a,b in zip(e[:-1],e[1:])))
        for m in (2,4,6):
            f=f'{run}/{n}_profile_{m}.txt'; h=open(f).readline().split('=')[1].split(); te=float(h[0]); s=float(h[1]); a=np.loadtxt(f)
            g=a[a[:,3]<=0]; l=a[a[:,3]>=1]; g=g[1:]
            z=2*sqrt(a0*te); ev=100*(g[:,4]-g[:,11])/60; el=100*(l[:,5]-l[:,12])/3; cv=100*(g[:,4]-g[:,13])/60; cl=100*(l[:,5]-l[:,14])/3
            w=l[:,2]<s+3*z*sqrt(.5); R=lambda x:(np.sqrt((x**2).mean()),np.abs(x).max())
            # shape only: compare at equal distance from the interface is not done, positions are those of the run
            gg=g[::-1]; ga=grad(s-gg[:2,1],gg[:2,4]); la=grad(l[:2,2]-s,l[:2,5]); qv,ql=kv*ga,kl*la
            qvr,qlr=-kv*G[c][0]/z,kl*G[c][1]/z
            tc=z; qvc=kv*60*exp(-lc**2)/(sqrt(pi)*erf(lc))*2/z; qlc=kl*dl*exp(-llc**2)/(sqrt(pi)*erfc(llc))*2/(z*sqrt(.5))
            print('  t=%.4f ms T_v rms/max [%% of 60 K] EOS %.2f/%.2f conv %.2f/%.2f | T_l (3 layers) [%% of 3 K] EOS %.2f/%.2f conv %.2f/%.2f | gradient flux [%%] v %+.2f/%+.2f l %+.2f/%+.2f'%((te*1e3,)+R(ev)+R(cv)+R(el[w])+R(cl[w])+(100*(qv/qvr-1),100*(qv/qvc-1),100*(ql/qlr-1),100*(ql/qlc-1))))
