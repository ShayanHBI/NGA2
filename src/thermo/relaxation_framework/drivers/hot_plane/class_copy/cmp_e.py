import numpy as np
H="/private/tmp/claude-501/s594638233470/scratchpad/hotclass/run_e/"
for g in (1,3,4,5):
    A=[l.split() for l in open(H+"cmp_%d_1.txt"%g)]
    cid=np.array([int(a[0]) for a in A]); ok=np.array([[a[1]=="T",a[2]=="T"] for a in A]).T
    R=np.array([[float(v) for v in a[3:]] for a in A]).T
    f64=R[0:2]!=0; one=R[2:4]; dm=R[4:6]; dm64=R[6:8]; Tle=R[8:10]; T64=R[10:12]; Ttr=R[12:14]; st=R[14:16]; Tl,dt,al,Tg=R[16:20]; Tts=R[20:22]
    both=ok[0]&ok[1]&~f64[0]&~f64[1]
    print("== group",g,"cases",len(A),"| 64-step (class) failures present/plane",(ok[0]&f64[0]).sum(),(ok[1]&f64[1]).sum(),"| 64 single steps failed",(ok[0]&(one[0]<0)).sum(),(ok[1]&(one[1]<0)).sum())
    for m,n in ((0,"present"),(1,"plane")):
        q=ok[m]&(Tle[m]>0)&(one[m]>=0); d=Ttr[m]-Tle[m]
        q2=ok[m]&(Tle[m]>0)&(T64[m]>0)&~f64[m]; d2=T64[m]-Tle[m]
        q3=q&(Tts[m]<1e300); d3=Tts[m]-Tle[m]
        print("         item7 against the lowest sub-step T_l without the start value: %d of %d (worst %.2f K)"%((q3&(d3>5)).sum(),q3.sum(),d3[q3].max()))
        e=abs(dm[m]-dm64[m])[both]; rel=e/np.maximum(abs(dm64[m][both]),1e-30)
        s=st[m][ok[m]&(st[m]<1e300)]
        print(" %-7s item7: T_l1 < lowest T_l of the 64-step run - 5 K: %d of %d (worst %.2f K) | against the 64-step END T_l: %d of %d (worst %.2f K)"%(n,(q&(d>5)).sum(),q.sum(),d[q].max(),(q2&(d2>5)).sum(),q2.sum(),d2[q2].max()))
        print("         item8: n=%d |dm-dm64| median %.4e max %.4e | relative median %.3e | sub-step sigma/|S| min %.2e n<-1e-10: %d"%(both.sum(),np.median(e),e.max(),np.median(rel),s.min(),(s<-1e-10).sum()))
        if (q&(d>5)).any():
            j=np.where(q&(d>5))[0][np.argmax(d[q&(d>5)])]; print("         item7 worst case id",cid[j],"T_l start %.1f Tg %.0f al %.3f dt %.0e | T_l 1-step %.2f, 64-run lowest %.2f"%(Tl[j],Tg[j],al[j],dt[j],Tle[m][j],Ttr[m][j]))
        if both.any():
            j=np.where(both)[0][np.argmax(e)]; print("         item8 worst case id",cid[j],"Tg %.0f al %.3f dt %.0e | dm %.5e dm64 %.5e"%(Tg[j],al[j],dt[j],dm[m][j],dm64[m][j]))
