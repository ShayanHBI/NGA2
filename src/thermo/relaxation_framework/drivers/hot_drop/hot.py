# Hot stream drop against Renksizbulut & Yuen 1983 (Nu, eq. 13 and numerical fit 22) and Renksizbulut et al. 1991 (Sh, eq. 22)
import sys,re,numpy as np
src=open('plot_Sh.py').read(); src=src[:src.index('def liquid_frames')+0]
from pathlib import Path
from scipy.optimize import brentq
HERE=Path('.').resolve()
exec(src[src.index('def read_input'):src.index('def sherwood')])
import yt; yt.set_log_level(50)
full=open('plot_Sh.py').read(); i=full.index('def liquid_frames'); j=full.index('def nusselt'); exec(full[i:j])
mu=lambda T:T**1.5/(T+110.4)
def run(c,w):
    s=setup(c);d=read_input(c);cpa=1.4*717.5;cpv=1.47*955.;Ra=.4*717.5;Rv=.47*955.;p=101325.;Pr,Sc=.7,.6;D=s['D']
    m=np.loadtxt(f'monitor/{c}_massstep',skiprows=2);k=np.loadtxt(f'monitor/{c}_conservation',skiprows=2);n=np.loadtxt(f'monitor/{c}_nusselt',skiprows=2)
    tq=D/s['U'];t=m[:,0]
    print(c,'ends at %.2f D/U'%(t[-1]/tq))
    for a,b in w:
        if t[-1]/tq<b-.02: continue
        (ta,Ta),(tb,Tb)=liquid_frames(c,a*tq,b*tq);TL=.5*(Ta+Tb)
        ev=4*np.diff(np.interp([ta,tb],t,m[:,3]))[0]/(tb-ta);ml=4*np.interp(.5*(ta+tb),k[:,1],k[:,3])
        Ql=ml*s['cpl']*(Tb-Ta)/(tb-ta);
        q=(n[:,1]>=ta)&(n[:,1]<=tb)&(n[:,16]>0);Ts=n[q,16].mean()
        for lab,T in(('T_l',TL),('T_I',Ts)):
            Y=s['ys'](T);Tf=.5*(T+s['Tinf']);Yf=.5*Y;muf=mu(Tf)/mu(s['Tinf']);cpf=(1-Yf)*cpa+Yf*cpv;L=s['h'](T)
            Q=ev*s['h'](T)+Ql;kf=s['k']*muf;rDf=s['rhoD']*muf;BM=Y/(1-Y);BH=cpf*(s['Tinf']-T)/L;Bp=BH*(1-Ql/Q);Rm=s['Re']/muf
            Nu=Q/(np.pi*D*kf*(s['Tinf']-T));Sh=ev/(np.pi*D*rDf*BM)
            N13=(2+.57*Rm**.5*Pr**(1/3))/(1+BH)**.7;N25=(2+.57*Rm**.5*Pr**(1/3))/(1+Bp)**.7;N22=(2+.48*Rm**.55*Pr**(1/3))/(1+BH)**.7;S22=(2+.87*Rm**.5*Sc**(1/3))/(1+BM)**.7;S57=(2+.57*Rm**.5*Sc**(1/3))/(1+BM)**.7
            print(' %4.1f-%4.1f D/U %s %.2f K Ql/Q %+.3f ReM %.0f B %.3f BM %.3f | Nu_f %.2f vs exp(13) %.2f %+.1f%%, with liquid heating %.2f %+.1f%%, num(22) %.2f %+.1f%% | Sh_f %.2f vs 1991 %.2f %+.1f%% (0.57: %.2f %+.1f%%)'%(ta/tq,tb/tq,lab,T,Ql/Q,Rm,BH,BM,Nu,N13,100*(Nu/N13-1),N25,100*(Nu/N25-1),N22,100*(Nu/N22-1),Sh,S22,100*(Sh/S22-1),S57,100*(Sh/S57-1)))
for r in('100','1000'): run(f'Re{r}_cpd10_mod_cfm',[(2,4),(4,8),(8,12),(12,16),(16,20)])
