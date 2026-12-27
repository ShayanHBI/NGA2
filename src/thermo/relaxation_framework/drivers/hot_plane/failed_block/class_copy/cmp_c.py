import numpy as np
H="/private/tmp/claude-501/s594638233470/scratchpad/hotclass"
A=np.loadtxt(H+"/out_c.txt")
I=A[:,:13].astype(int); ix,ip,it,iy,idt,mod,ie1,ierr,oc,nsub,f64,one64,_=I.T
dt,m,dm,Amdt,em,ev,ea,eE,S0,S1,Tl0,Tg0,Tl1,Tg1,Tl64,Tg64,dm64,TI=A[:,13:].T
DX=[1e-5,1e-4];P=[1,20];TT=["300/340","350/600","350/900","350/1800"];Y=[1e-6,.01,.5]
tag=lambda j:"dx=%.0e p=%d T=%s Y=%g dt=%.0e"%(DX[ix[j]-1],P[ip[j]-1],TT[it[j]-1],Y[iy[j]-1],dt[j])
dS=(S1-S0)/abs(S0)
lo=np.minimum(Tl0,Tg0); hi=np.maximum(Tl0,Tg0)
for k,name in ((0,"present"),(1,"get_plane")):
    s=mod==k; main=s&(idt>=5); ok=main&(ie1==0)&(ierr==0)
    print("==",name,"| one-step cases (dt 1e-9..1e-5):",main.sum(),"rate ierr:",(main&(ie1!=0)).sum(),"step fail:",(main&(ie1==0)&(ierr!=0)).sum(),"| outcome both/cond/evap:",(ok&(oc==0)).sum(),(ok&(oc==1)).sum(),(ok&(oc==2)).sum(),"| N_sub doubled:",(ok&(nsub>1)).sum(),"| m<0 at start:",(main&(m<0)).sum()//1)
    print(" conservation max: mass %.1e  vapor+liquid %.1e  air %.1e  energy %.1e"%(em[ok].max(),ev[ok].max(),ea[ok].max(),eE[ok].max()))
    bad=ok&(dS< -1e-13)
    j=np.where(ok)[0][np.argmin(dS[ok])]; print(" dS/|S0| min %.2e (%s) ; dS/|S0|<-1e-13: %d ; S1<S0 at all: %d"%(dS[j],tag(j),bad.sum(),(ok&(S1<S0)).sum()))
    if bad.any():
        for i in range(1,5): print("   T=%s: %d"%(TT[i-1],(bad&(it==i)).sum()),end="")
        print()
    for d in (1,2,3,4,5):
        q=s&(idt==d)&(ie1==0)&(ierr==0)&(Amdt!=0); r=dm[q]/Amdt[q]; j=np.where(q)[0][np.argmax(abs(r-1))]
        print(" dt=%.0e dm/(A m dt): n=%d median|r-1| %.1e max|r-1| %.1e (%s, r=%.6f)"%(dt[s&(idt==d)][0],q.sum(),np.median(abs(r-1)),abs(r-1).max(),tag(j),dm[j]/Amdt[j]))
    # temperatures
    for ph,T1 in (("T_l",Tl1),("T_g",Tg1)):
        q=ok&(T1>0); above=q&(T1>hi+1e-6); below=q&(T1<lo-1e-6)
        ab_un=above&(dm>=0); be_un=below&(dm<=0)
        ex=lambda b,v:(v[b].max() if b.any() else 0.)
        print(" %s above max: %d (dm>=0: %d, largest %.2f K; dm<0: %d, %.2f K)  below min: %d (dm<=0: %d, %.2f K; dm>0: %d, %.2f K)"%(ph,above.sum(),ab_un.sum(),ex(ab_un,T1-hi),(above&~ab_un).sum(),ex(above&~ab_un,T1-hi),below.sum(),be_un.sum(),ex(be_un,lo-T1),(below&~be_un).sum(),ex(below&~be_un,lo-T1)))
    print(" min T_l %.2f max T_l %.2f min T_g %.2f max T_g %.2f"%(Tl1[ok&(Tl1>0)].min(),Tl1[ok&(Tl1>0)].max(),Tg1[ok&(Tg1>0)].min(),Tg1[ok&(Tg1>0)].max()))
    print(" 1 step vs 64: 64-step failures %d, ended single-phase %d"%((main&(f64>0)).sum(),(main&(one64>0)).sum()))
    print(" dt     n  | |dm-dm64|/|dm64| med max | |dT_l| med max [K] | |dT_g| med max [K] | n one-phase in either")
    for d in range(5,10):
        q=s&(idt==d)&(ie1==0)&(ierr==0)&(f64==0); two=q&(one64==0)&(oc==0)&(dm64!=0)
        a=abs(dm[two]-dm64[two])/abs(dm64[two]); b=abs(Tl1-Tl64)[two]; c=abs(Tg1-Tg64)[two]
        print(" %.0e %3d | %.1e %.1e | %.1e %.1e | %.1e %.1e | %d"%(dt[s&(idt==d)][0],two.sum(),np.median(a),a.max(),np.median(b),b.max(),np.median(c),c.max(),(q&~two).sum()))
        if d in (7,9):
            for lab,v in (("dm",a),("T_g",c)):
                j=np.where(two)[0][np.argmax(v)]; print("    worst %s: %s | dm %.3e dm64 %.3e Tl %.2f/%.2f Tg %.2f/%.2f"%(lab,tag(j),dm[j],dm64[j],Tl1[j],Tl64[j],Tg1[j],Tg64[j]))
print("== per case, smallest |dm/(A m dt)-1| over dt; and 1 vs 64 worst entry at dt=1e-6")
for k,name in ((0,"present"),(1,"get_plane")):
    s=mod==k; q=s&(idt<=5); key=(ix*1000+ip*100+it*10+iy)[q]; r=abs(dm[q]/Amdt[q]-1)
    best=np.array([r[key==c].min() for c in np.unique(key)]); print(name,"cases",best.size,"max of best %.1e"%best.max(),"n>1e-3:",(best>1e-3).sum())
    two=np.where(s&(idt==8)&(one64==0))[0]; a=abs(dm[two]-dm64[two])/abs(dm64[two]); j=two[np.argmax(a)]; print("  1e-6 worst: %s | dm %.3e dm64 %.3e"%(tag(j),dm[j],dm64[j]))
