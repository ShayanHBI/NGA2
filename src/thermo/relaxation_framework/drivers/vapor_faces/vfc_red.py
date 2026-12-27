# Check of the reduction vfc_ode/vfc_L and the steady state vfc_inf of vapor_faces.tex (sec_vf_C), random matrices.
import numpy as np
rng=np.random.default_rng(1)
idx={'T':0,'C':1,'Bl':2,'Bg':3,'Bv':4}; g=['Bl','Bg','C','Bv']
emax=0.0; smax=0.0; amax=0.0
for it in range(1000):
    Sg=rng.normal(size=(4,4))  # S^B on (Bl,Bg,C,Bv); T row/column from the relations
    S=np.zeros((5,5))
    for i,a in enumerate(g):
        for j,b in enumerate(g): S[idx[a],idx[b]]=Sg[i,j]
    for a in ['C','Bl','Bg','Bv']: S[idx[a],0]=S[idx[a],idx['Bg']]-S[idx[a],idx['Bl']]
    for b in range(5): S[0,b]=S[idx['Bg'],b]-S[idx['Bl'],b]
    Ul,Ug,UC,Tl=rng.uniform(0.5,2,4); sig=rng.uniform(0.5,2); A=1.0
    D=Ul+Ug+Tl*UC*sig**2
    rT=A*Ul*(Ug+Tl*UC*sig**2)/D; rC=A*UC*(Ul+Ug)/D; rCT=A*Ul*UC*sig/D; rTC=Tl*rCT
    rBl,rBg,rBv=rng.uniform(0.1,3,3)
    R=np.zeros((5,5)); R[0,0]=rT;R[0,1]=rTC;R[1,0]=rCT;R[1,1]=rC;R[2,2]=rBl;R[3,3]=rBg;R[4,4]=rBv
    ev5=np.linalg.eigvals(S@R); ev5=ev5[np.argsort(np.abs(ev5))][1:]   # drop the structural zero
    L=np.array([[rBl+rT,-rT,-rTC,0],[-rT,rBg+rT,rTC,0],[-rCT,rCT,rC,0],[0,0,0,rBv]])
    ev4=np.linalg.eigvals(Sg@L)
    d=max(min(abs(e-ev4)) for e in ev5)/max(abs(ev5)); emax=max(emax,d)
    TBl,TBg,YB=rng.uniform(0,1,3)
    b=np.array([rBl*TBl,rBg*TBg,0,rBv*YB]); th=np.linalg.solve(L,b)
    Ah=A*Ul*Ug/(Ul+Ug); dL=rBl*rBg+Ah*(rBl+rBg)
    Tli=((rBg+Ah)*rBl*TBl+Ah*rBg*TBg)/dL; Tgi=(Ah*rBl*TBl+(rBl+Ah)*rBg*TBg)/dL
    FCi=-(rCT/rC)*(Tli-Tgi)
    smax=max(smax,np.abs(th-np.array([Tli,Tgi,-FCi,YB])).max()); amax=max(amax,abs(rT-rTC*rCT/rC-Ah)/Ah)
print('eigenvalues, max rel diff:',emax,' steady state max abs diff:',smax,' rT-rTC*rCT/rC vs Ah rel:',amax)
