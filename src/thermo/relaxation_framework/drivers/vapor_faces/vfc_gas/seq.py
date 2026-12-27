# Two cells, many steps: owner i (small gas mass, fed by a gas neighbour at Y=.6) and condensing receiver r with a cooled liquid.
import sys
from capC import *
def run(dt,n,rule,TB=290.,Tend=20.,hF=3.,sc=1000):
    Xi,Ci=mk(ag=.1,Yv=.6,Tl=340,Tg=345,pg=1e5,pj=0,TBl=340,TBg=345,YB=.6,sC=sc,sBv=5.)
    Xr,Cr=mk(ag=.5,Yv=.2,Tl=330,Tg=340,pg=1e5,pj=0,TBl=TB,TBg=340,YB=.2,sC=sc,sBv=0.); Cr['Bl']*=2.
    mr0=Xr[5]+Xr[6]; ho=Ci['Bv']; HF=hF*mr0; tot0=Xi[5]+Xr[5]+Xi[2]+Xr[2]; ml0=Xr[2]; mn=9; nh=0; fed=0; bind=0; hist=[]
    N=round(Tend/dt)
    for k in range(N):
        mg=Xr[5]+Xr[6]; Y0=Xr[5]/mg
        h=cap(Xr,Cr,dt,HF*dt,rule!='old')[0]; bind+=h<HF*dt*(1-1e-12)
        Ci['Bv']=h/dt+ho; Ci['YB']=(h/dt*Y0+ho*.6)/(h/dt+ho); 
        Xi2,_,_=substep(Xi,Ci,dt,0.,0.,0.); Yo=Xi2[5]/(Xi2[5]+Xi2[6]); d=h*(Yo-Y0); fed+=dt*ho*(.6-Yo)
        Xr2,nn=step(Xr,Cr,dt,h,n,rule=='hold'); nh+=nn
        if Xr2 is None: return 'receiver gas vanished at step',k
        Xr2[5]+=d; Xr2[6]-=d; Xr2[4]+=Ci['hB']*d; mn=min(mn,Xr2[5]/mr0,Xr2[6]/mr0); Xi,Xr=Xi2,Xr2
        if mn<0: return f'negative mass at step {k}: {mn:.4f}'
        hist.append(Xr[2])
    return f"condensed in r {(Xr[2]-ml0)/mr0:.4f} m_g0, last quarter {(hist[-1]-hist[3*N//4-1])/mr0:.4f}, min mass {mn:.4f}, Y_r={Xr[5]/(Xr[5]+Xr[6]):.4f}, cap binds {bind}/{N}, held {nh}, vapor balance {(Xi[5]+Xr[5]+Xi[2]+Xr[2]-tot0-fed)/mr0:.1e}"
for TB in (290.,320.):
    print('T_l^B',TB)
    for dt in (2.,1.,.25): 
        for rule in ('old','cap only','hold'): print(f'  dt={dt:5} {rule:9s}',run(dt,1,rule,TB))
    print('  reference dt=.005     ',run(.005,1,'hold',TB))
