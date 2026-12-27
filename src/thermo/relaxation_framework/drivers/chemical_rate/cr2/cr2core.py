import cr1
from cr1 import *
import numpy as np

# ---------- pure-vapour constants ----------
kv=0.0196; P0=p0; rho_v0=P0/(Rv*300.0)
ITER={"max":0,"nonconv":0,"calls":0}

def Tgp(E): return T0+(E/rho_v0-L)/c_l
def Egp(T): return rho_v0*h_v(T)

def init_case2(case):
   """returns Tl0,Tg0,rv0,Tinf,rvinf (rv unused for pure cases)"""
   if case in ("A","B","C"): return init_case(case)
   if case=="D": return 300.,320.,0.0,320.,0.0
   if case=="E": return 290.,300.,0.0,300.,0.0
   raise ValueError(case)
def is_pure(case): return case in ("D","E")

# ---------- plane problem (reference and NL variant) ----------
def plane_ab(Tl,Tg,rv,a,b,kD,beta,pure,pad=50.0,dTl=None,dTg=None):
   """plane problem solved for delta=T_I-T0 (keeps the ulp noise of T_I out of the exponentially sensitive kinetics).
   dTl,dTg: optional exact Tl-T0, Tg-T0. returns T_I,mdot,delta"""
   if dTl is None: dTl=Tl-T0
   if dTg is None: dTg=Tg-T0
   def mdot(d):
      T=T0+d; ex=np.expm1(L/Rv*d/(T0*T))   # psat(T)/p0-1
      if pure: return beta*P0*ex/np.sqrt(2*np.pi*Rv*T)
      A=beta*psat(T)/np.sqrt(2*np.pi*Rv*T); B=beta*Rv*T/np.sqrt(2*np.pi*Rv*T)
      return kD*(A-B*rv)/(kD+B)
   f=lambda d: a*(dTl-d)-b*(d-dTg)-L*mdot(d)
   lo=min(dTl,dTg)-pad; hi=max(dTl,dTg)+pad
   while f(lo)<0: lo-=pad
   while f(hi)>0: hi+=pad
   d=brentq(f,lo,hi,xtol=1e-18,rtol=8.9e-16,maxiter=300)
   return T0+d,mdot(d),d

# ---------- closures ----------
def gsec(T,pvg,rv,dg,beta,pure):
   """series conductance g, secants at temperature T, vapour pressure pvg; also returns Phi=Rv T ln(psat(T)/pvg)"""
   z=np.log(psat(T)/pvg); Phi=Rv*T*z
   e1=np.expm1(z)/z if abs(z)>=1e-8 else 1.0+0.5*z
   gK=beta*pvg*e1/(Rv*T*np.sqrt(2*np.pi*Rv*T))
   if pure: return gK,Phi
   gD=D*rv*e1/(Rv*T*dg)
   return 1.0/(1.0/gD+1.0/gK),Phi

def closure(mode,Tl,Tg,rv,a,b,dg,beta,pure):
   FT=Tl-Tg
   pvg=P0 if pure else rv*Rv*Tg
   FC=Rv*Tg*np.log(psat(Tg)/pvg)
   if mode=="DIAG":
      g,_=gsec(Tg,pvg,rv,dg,beta,pure); return a*b/(a+b)*FT,g*FC
   if mode=="FULL":
      g,_=gsec(Tg,pvg,rv,dg,beta,pure)
      Den=L*L*g/Tg+a+b
      return (a*(b+L*L*g/Tg)*FT+a*L*g*FC)/Den,(a*L*g*FT+g*Tg*(a+b)*FC)/(Tg*Den)
   if mode=="NL":
      TI,md,dl_=plane_ab(Tl,Tg,rv,a,b,D/dg,beta,pure)
      return a*(Tl-T0-dl_),md
   if mode=="TI":
      TI=Tg; conv=False
      for it in range(1,51):
         pvI=P0 if pure else rv*Rv*TI
         g,_=gsec(TI,pvI,rv,dg,beta,pure)
         Den=L*L*g/TI+a+b
         TIn=Tg+(a*FT-L*g*FC)/Den
         done=abs(TIn-TI)<1e-10; TI=TIn
         if done: conv=True; break
      ITER["calls"]+=1; ITER["max"]=max(ITER["max"],it)
      if not conv: ITER["nonconv"]+=1
      pvI=P0 if pure else rv*Rv*TI
      g,_=gsec(TI,pvI,rv,dg,beta,pure)
      Den=L*L*g/TI+a+b
      return (a*(b+L*L*g/TI)*FT+a*L*g*FC)/Den,(a*L*g*FT+g*TI*(a+b)*FC)/(TI*Den)
   raise ValueError(mode)

# ---------- coarse air-vapour ----------
def coarse_air(case,dx,alpha,Nl,Ng,sigma,mode):
   Tl0,Tg0,rv0,Tinf,rvinf=init_case(case); beta=beta_of(sigma)
   a=k_l/(alpha*dx/2); dgi=(1-alpha)*dx/2; b=k_g/dgi
   nL=Nl; iT=Nl; iR=Nl+1; iE=Nl+2; g0=Nl+3; im=g0+2*Ng
   def rhs(t,y):
      Tl=y[:nL]; Tli=y[iT]; rvi=y[iR]; Ei=y[iE]
      rv=y[g0:g0+2*Ng:2]; E=y[g0+1:g0+2*Ng:2]
      Tgi=Tgas(Ei,rvi); Tg=Tgas(E,rv)
      q,md=closure(mode,Tli,Tgi,rvi,a,b,dgi,beta,False)
      dlink=dx*(1+alpha)/2; qlink=k_l*(Tl[-1]-Tli)/dlink
      dTl=liq_chain(Tl,dx,qlink); dTli=(qlink-q)/(alpha*dx*rho_l*c_l)
      dd=dx*(2-alpha)/2
      Fvl=D*(rvi-rv[0])/dd
      Fel=k_g*(Tgi-Tg[0])/dd+h_v(0.5*(Tgi+Tg[0]))*Fvl
      drv,dE,Fv_b,Fe_b=gas_chain(rv,E,dx,Fvl,Fel,dx/2,Tinf,rvinf)
      vg=(1-alpha)*dx
      dy=np.empty_like(y); dy[:nL]=dTl; dy[iT]=dTli
      dy[iR]=(md-Fvl)/vg; dy[iE]=(q+md*h_l(Tli)-Fel)/vg
      dy[g0:g0+2*Ng:2]=drv; dy[g0+1:g0+2*Ng:2]=dE
      dy[im]=md; dy[im+1]=md*h_l(Tli); dy[im+2]=-Fe_b; dy[im+3]=-Fv_b
      return dy
   n=im+4; y0=np.zeros(n); y0[:nL]=Tl0; y0[iT]=Tl0; y0[iR]=rv0; y0[iE]=Egas(Tg0,rv0)
   y0[g0:g0+2*Ng:2]=rv0; y0[g0+1:g0+2*Ng:2]=Egas(Tg0,rv0)
   atol=np.empty(n); atol[:nL+1]=1e-9; atol[iR]=1e-16; atol[iE]=1e-8
   atol[g0:g0+2*Ng:2]=1e-16; atol[g0+1:g0+2*Ng:2]=1e-8
   atol[im]=1e-14; atol[im+1]=1e-9; atol[im+2]=1e-9; atol[im+3]=1e-14
   Hl=(Nl+alpha)*dx; vg_=(1-alpha)*dx
   def diag(Y):
      Tlm=(dx*Y[:nL].sum(axis=0)+alpha*dx*Y[iT])/Hl
      U=rho_l*c_l*(dx*(Y[:nL]-T0).sum(axis=0)+alpha*dx*(Y[iT]-T0))
      Eg=vg_*Y[iE]+dx*Y[g0+1:g0+2*Ng:2].sum(axis=0)
      Mv=vg_*Y[iR]+dx*Y[g0:g0+2*Ng:2].sum(axis=0)
      d=dict(Tl=Tlm,m=Y[im],Etot=U+Eg,Mv=Mv,Wh=Y[im+1],Qb=Y[im+2],Vb=Y[im+3])
      if mode=="FULL":
         lq=np.empty(Y.shape[1]); lm=np.empty(Y.shape[1])
         for j in range(Y.shape[1]):
            Tgi=Tgas(Y[iE,j],Y[iR,j])
            q1,m1=closure("FULL",Y[iT,j],Tgi,Y[iR,j],a,b,dgi,beta,False)
            q2,m2=closure("NL",Y[iT,j],Tgi,Y[iR,j],a,b,dgi,beta,False)
            lq[j]=abs(q1-q2)/abs(q2); lm[j]=abs(m1-m2)/abs(m2)
         d["linq"]=lq; d["linm"]=lm
      return d
   return rhs,y0,None,atol,diag,Hl

# ---------- pure vapour ----------
def gas_chain_pure(E,dc,Fe0,dbc,Tinf,u):
   ng=len(E); Tg=Tgp(E)
   Fe=np.empty(ng+1); Fe[0]=Fe0
   up=Tg[:-1] if u>=0 else Tg[1:]
   Fe[1:ng]=kv*(Tg[:-1]-Tg[1:])/dc+rho_v0*u*h_v(up)
   Tb=Tg[-1] if u>=0 else Tinf
   Fe[ng]=kv*(Tg[-1]-Tinf)/dbc+rho_v0*u*h_v(Tb)
   return (Fe[:-1]-Fe[1:])/dc,Fe[ng]

def ref_pure(case,Hl,Hg,Nmm,sigma):
   Tl0,Tg0,_,Tinf,_=init_case2(case); beta=beta_of(sigma)
   nl=int(round(Hl*Nmm/1e-3)); ng=int(round(Hg*Nmm/1e-3)); dl=Hl/nl; dg=Hg/ng
   def rhs(t,y):
      Tl=y[:nl]; E=y[nl:nl+ng]; Tg=Tgp(E)
      dTg0=(E[0]/rho_v0-L)/c_l
      TI,md,dI=plane_ab(Tl[-1],Tg[0],0.0,k_l/(dl/2),kv/(dg/2),0.0,beta,True,dTl=Tl[-1]-T0,dTg=dTg0)
      ql=k_l*(Tl[-1]-T0-dI)/(dl/2); qg=kv*(dI-dTg0)/(dg/2); u=md/rho_v0
      dTl=liq_chain(Tl,dl,ql)
      dE,Fe_b=gas_chain_pure(E,dg,qg+(L+c_l*dI)*md,dg/2,Tinf,u)
      dy=np.empty_like(y); dy[:nl]=dTl; dy[nl:nl+ng]=dE
      im=nl+ng; dy[im]=md; dy[im+1]=md*c_l*dI; dy[im+2]=-Fe_b; dy[im+3]=-md
      return dy
   n=nl+ng+4; im=nl+ng
   y0=np.zeros(n); y0[:nl]=Tl0; y0[nl:nl+ng]=Egp(Tg0)
   S=sps.lil_matrix((n,n))
   for i in range(nl):
      for j in (i-1,i,i+1):
         if 0<=j<nl: S[i,j]=1
   S[nl-1,nl]=1
   for j in range(ng):
      for jj in (j-1,j,j+1):
         if 0<=jj<ng: S[nl+j,nl+jj]=1
   S[nl:nl+ng,nl-1]=1; S[nl:nl+ng,nl]=1
   for r in (im,im+1,im+3): S[r,nl-1]=1; S[r,nl]=1
   S[im+2,nl-1]=1; S[im+2,nl]=1; S[im+2,nl+ng-1]=1
   atol=np.empty(n); atol[:nl]=1e-9; atol[nl:nl+ng]=1e-8
   atol[im]=1e-14; atol[im+1]=1e-9; atol[im+2]=1e-9; atol[im+3]=1e-14
   def diag(Y):
      U=rho_l*c_l*dl*(Y[:nl]-T0).sum(axis=0); Eg=dg*Y[nl:nl+ng].sum(axis=0)
      return dict(Tl=Y[:nl].mean(axis=0),m=Y[im],Etot=U+Eg,Mv=rho_v0*Hg*np.ones(Y.shape[1]),Wh=Y[im+1],Qb=Y[im+2],Vb=Y[im+3])
   return rhs,y0,S.tocsr(),atol,diag,Hl

def coarse_pure(case,dx,alpha,Nl,Ng,sigma,mode):
   Tl0,Tg0,_,Tinf,_=init_case2(case); beta=beta_of(sigma)
   a=k_l/(alpha*dx/2); dgi=(1-alpha)*dx/2; b=kv/dgi
   nL=Nl; iT=Nl; iE=Nl+1; g0=Nl+2; im=g0+Ng
   def rhs(t,y):
      Tl=y[:nL]; Tli=y[iT]; Ei=y[iE]; E=y[g0:g0+Ng]
      Tgi=Tgp(Ei); Tg=Tgp(E)
      q,md=closure(mode,Tli,Tgi,0.0,a,b,dgi,beta,True); u=md/rho_v0
      dlink=dx*(1+alpha)/2; qlink=k_l*(Tl[-1]-Tli)/dlink
      dTl=liq_chain(Tl,dx,qlink); dTli=(qlink-q)/(alpha*dx*rho_l*c_l)
      dd=dx*(2-alpha)/2
      Fel=kv*(Tgi-Tg[0])/dd+rho_v0*u*h_v(Tgi if u>=0 else Tg[0])
      dE,Fe_b=gas_chain_pure(E,dx,Fel,dx/2,Tinf,u)
      vg=(1-alpha)*dx
      dy=np.empty_like(y); dy[:nL]=dTl; dy[iT]=dTli; dy[iE]=(q+md*h_l(Tli)-Fel)/vg
      dy[g0:g0+Ng]=dE
      dy[im]=md; dy[im+1]=md*h_l(Tli); dy[im+2]=-Fe_b; dy[im+3]=-md
      return dy
   n=im+4; y0=np.zeros(n); y0[:nL+1]=Tl0; y0[iE]=Egp(Tg0); y0[g0:g0+Ng]=Egp(Tg0)
   atol=np.empty(n); atol[:nL+1]=1e-9; atol[iE:g0+Ng]=1e-8
   atol[im]=1e-14; atol[im+1]=1e-9; atol[im+2]=1e-9; atol[im+3]=1e-14
   Hl=(Nl+alpha)*dx; vg_=(1-alpha)*dx; Hg=(Ng+1-alpha)*dx
   def diag(Y):
      Tlm=(dx*Y[:nL].sum(axis=0)+alpha*dx*Y[iT])/Hl
      U=rho_l*c_l*(dx*(Y[:nL]-T0).sum(axis=0)+alpha*dx*(Y[iT]-T0))
      Eg=vg_*Y[iE]+dx*Y[g0:g0+Ng].sum(axis=0)
      return dict(Tl=Tlm,m=Y[im],Etot=U+Eg,Mv=rho_v0*Hg*np.ones(Y.shape[1]),Wh=Y[im+1],Qb=Y[im+2],Vb=Y[im+3])
   return rhs,y0,None,atol,diag,Hl

def save_csv2(fn,d):
   keys=["t","Tl","m","Etot","Mv","Wh","Qb","Vb","dE","dM"]+[k for k in ("linq","linm") if k in d]
   with open(fn,"w") as f:
      w=csv.writer(f); w.writerow(keys)
      for i in range(len(d["t"])): w.writerow(["%.10e"%d[k][i] for k in keys])

VARS=["DIAG","FULL","NL","TI"]
def runname2(job):
   kind,case,sig,dxmm,alpha,opt,tend=job
   if kind=="ref": return "%s_s%g_dx%g_a%g_ref%d"%(case,sig,dxmm,alpha,opt)
   return "%s_s%g_dx%g_a%g_%s"%(case,sig,dxmm,alpha,opt)

def ref_any(case,Hl,Hg,N,sig):
   return ref_pure(case,Hl,Hg,N,sig) if is_pure(case) else ref_setup(case,Hl,Hg,N,sig)

def work2(job):
   kind,case,sig,dxmm,alpha,opt,tend=job
   dx,Nl,Ng,Hl,Hg=geom(dxmm,alpha)
   ITER.update(max=0,nonconv=0,calls=0)
   t0=time.time(); tout=tout_grid(tend)
   if kind=="ref": su=ref_any(case,Hl,Hg,opt,sig)
   elif is_pure(case): su=coarse_pure(case,dx,alpha,Nl,Ng,sig,opt)
   else: su=coarse_air(case,dx,alpha,Nl,Ng,sig,opt)
   d=integrate(su,tout)
   save_csv2(os.path.join(RUNS,runname2(job)+".csv"),d)
   return (runname2(job),time.time()-t0,d["nfev"],abs(d["dE"]).max()/d["Escale"],abs(d["dM"]).max()/d["Mscale"],abs(d["dE"]).max()/d["E0"],ITER["max"],ITER["nonconv"],ITER["calls"])
