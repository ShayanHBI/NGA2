import numpy as np
H="/private/tmp/claude-501/s594638233470/scratchpad/hotclass"
S=np.loadtxt(H+"/states_a.txt"); O=np.loadtxt(H+"/out_a.txt")
Tl,Tg,Y,p,kap,Ul,Ug,m,TI,Ql,rT,rTC,rCT,rC=S.T
ierr=O[:,1].astype(int); md,Ti,q,Ah,f,invrC,A0=O[:,2:].T
def rel(a,b): return abs(a-b)/np.maximum(abs(b),1e-300)
print("ierr!=0:",(ierr!=0).sum(),"| nonfinite:",(~np.isfinite(O)).sum(),"| Ah<0:",(Ah<0).sum(),"invrC<0:",(invrC<0).sum(),"invrC=0:",(invrC==0).sum(),"| min Ah",Ah.min(),"min invrC",invrC.min(),"| f<0:",(f<0).sum(),"| hotv m<0:",(m<0).sum(),"m=0:",(m==0).sum())
print("five states: Tl Tg | m hotv, m f90 | T_I | Q_l | rel m, T_I, Q_l, Ah, f, 1/r_C")
F=1/rC; Ahh=rT-rTC*rCT/rC; fh=rCT/rC
C={"m":rel(md,m),"T_I":rel(Ti,TI),"Q_l":rel(q,Ql),"f":rel(f,fh),"1/r_C":rel(invrC,F),"Ah":rel(Ah,Ahh),"r_C":rel(1/invrC,rC),"r_CT":rel(f/invrC,rCT),"r_TC":rel(Tl*f/invrC,rTC),"r_T":rel(Ah+Tl*f*f/invrC,rT),"Ah/r_T":abs(Ah-Ahh)/abs(rT),"Q_l/(|Q_l|+Ul*1K)":abs(q-Ql)/(abs(Ql)+Ul*1.0)}
for i in range(5): print(int(Tl[i]),int(Tg[i]),"| %.6f %.6f | %.4f | %.6e |"%(m[i],md[i],Ti[i],q[i])," ".join("%.1e"%C[k][i] for k in ("m","T_I","Q_l","Ah","f","1/r_C")))
print("1000 random: quantity median 99% max (worst row: Tl Tg Y p m)")
for k,v in C.items():
    v=v[5:]; j=5+np.argmax(v); print(k,"%.1e %.1e %.1e"%(np.median(v),np.quantile(v,.99),v.max()),"| %d n>1e-6 | %.1f %.1f %.2e %.2e %.3e"%((v>1e-6).sum(),Tl[j],Tg[j],Y[j],p[j],m[j]))
