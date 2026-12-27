import cr1, cr2core
from cr2core import *

# ---------- isobaric dilute mole-fraction Fick (air cases only) ----------
def gas_chain_p(rv,E,dc,Fv0,Fe0,dbc,Tinf,rvinf):
   ng=len(rv); Tg=Tgas(E,rv); p=rv*Rv*Tg
   Fv=np.empty(ng+1); Fe=np.empty(ng+1); Fv[0]=Fv0; Fe[0]=Fe0
   Tf=0.5*(Tg[:-1]+Tg[1:])
   Fv[1:ng]=D/(Rv*Tf)*(p[:-1]-p[1:])/dc
   Fe[1:ng]=k_g*(Tg[:-1]-Tg[1:])/dc+h_v(Tf)*Fv[1:ng]
   Tfb=0.5*(Tg[-1]+Tinf); pinf=rvinf*Rv*Tinf
   Fv[ng]=D/(Rv*Tfb)*(p[-1]-pinf)/dbc
   Fe[ng]=k_g*(Tg[-1]-Tinf)/dbc+h_v(Tfb)*Fv[ng]
   return (Fv[:-1]-Fv[1:])/dc,(Fe[:-1]-Fe[1:])/dc,Fv[ng],Fe[ng]

def plane_p(Tl,Tg,pv0,a,b,dgd,beta,pad=50.0,dTl=None,dTg=None):
   """plane problem with unknown p_vI eliminated; diffusion D/(Rv T_m dgd)(p_vI-pv0), T_m=(T_I+Tg)/2; solved for delta=T_I-T0"""
   if dTl is None: dTl=Tl-T0
   if dTg is None: dTg=Tg-T0
   def mdot(d):
      T=T0+d; ps=psat(T); kap=beta/np.sqrt(2*np.pi*Rv*T); kD=D/(Rv*0.5*(T+Tg)*dgd)
      return kD*(ps-pv0)/(1.0+kD/kap)
   f=lambda d: a*(dTl-d)-b*(d-dTg)-L*mdot(d)
   lo=min(dTl,dTg)-pad; hi=max(dTl,dTg)+pad
   while f(lo)<0: lo-=pad
   while f(hi)>0: hi+=pad
   d=brentq(f,lo,hi,xtol=1e-18,rtol=8.9e-16,maxiter=300)
   return T0+d,mdot(d),d

def gsec_p(T,pvg,dg,beta):
   z=np.log(psat(T)/pvg); Phi=Rv*T*z
   e1=np.expm1(z)/z if abs(z)>=1e-8 else 1.0+0.5*z
   gK=beta*pvg*e1/(Rv*T*np.sqrt(2*np.pi*Rv*T))
   gD=D*pvg*e1/((Rv*T)**2*dg)
   return 1.0/(1.0/gD+1.0/gK),Phi

def closure_p(mode,Tl,Tg,rv,a,b,dg,beta):
   FT=Tl-Tg; pvg=rv*Rv*Tg; FC=Rv*Tg*np.log(psat(Tg)/pvg)
   if mode=="DIAG":
      g,_=gsec_p(Tg,pvg,dg,beta); return a*b/(a+b)*FT,g*FC
   if mode=="FULL":
      g,_=gsec_p(Tg,pvg,dg,beta); Den=L*L*g/Tg+a+b
      return (a*(b+L*L*g/Tg)*FT+a*L*g*FC)/Den,(a*L*g*FT+g*Tg*(a+b)*FC)/(Tg*Den)
   if mode=="NL":
      TI,md,d=plane_p(Tl,Tg,pvg,a,b,dg,beta); return a*(Tl-T0-d),md
   if mode=="TI":
      TI=Tg; conv=False
      for it in range(1,51):
         g,_=gsec_p(TI,pvg,dg,beta); Den=L*L*g/TI+a+b
         TIn=Tg+(a*FT-L*g*FC)/Den; done=abs(TIn-TI)<1e-10; TI=TIn
         if done: conv=True; break
      ITER["calls"]+=1; ITER["max"]=max(ITER["max"],it)
      if not conv: ITER["nonconv"]+=1
      g,_=gsec_p(TI,pvg,dg,beta); Den=L*L*g/TI+a+b
      return (a*(b+L*L*g/TI)*FT+a*L*g*FC)/Den,(a*L*g*FT+g*TI*(a+b)*FC)/(TI*Den)
   raise ValueError(mode)

def ref_air_p(case,Hl,Hg,Nmm,sigma):
   Tl0,Tg0,rv0,Tinf,rvinf=init_case(case); beta=beta_of(sigma)
   nl=int(round(Hl*Nmm/1e-3)); ng=int(round(Hg*Nmm/1e-3)); dl=Hl/nl; dg=Hg/ng
   def rhs(t,y):
      Tl=y[:nl]; rv=y[nl:nl+2*ng:2]; E=y[nl+1:nl+2*ng:2]; Tg=Tgas(E,rv)
      dTg0=Tg[0]-T0
      TI,md,dI=plane_p(Tl[-1],Tg[0],rv[0]*Rv*Tg[0],k_l/(dl/2),k_g/(dg/2),dg/2,beta,dTl=Tl[-1]-T0,dTg=dTg0)
      ql=k_l*(Tl[-1]-T0-dI)/(dl/2); qg=k_g*(dI-dTg0)/(dg/2)
      dTl_=liq_chain(Tl,dl,ql)
      drv,dE,Fv_b,Fe_b=gas_chain_p(rv,E,dg,md,qg+(L+c_l*dI)*md,dg/2,Tinf,rvinf)
      dy=np.empty_like(y); dy[:nl]=dTl_; dy[nl:nl+2*ng:2]=drv; dy[nl+1:nl+2*ng:2]=dE
      im=nl+2*ng; dy[im]=md; dy[im+1]=md*c_l*dI; dy[im+2]=-Fe_b; dy[im+3]=-Fv_b
      return dy
   su=cr1.ref_setup(case,Hl,Hg,Nmm,sigma)   # reuse y0, sparsity, atol, diag
   return rhs,su[1],su[2],su[3],su[4],su[5]

def coarse_air_p(case,dx,alpha,Nl,Ng,sigma,mode):
   Tl0,Tg0,rv0,Tinf,rvinf=init_case(case); beta=beta_of(sigma)
   a=k_l/(alpha*dx/2); dgi=(1-alpha)*dx/2; b=k_g/dgi
   nL=Nl; iT=Nl; iR=Nl+1; iE=Nl+2; g0=Nl+3; im=g0+2*Ng
   def rhs(t,y):
      Tl=y[:nL]; Tli=y[iT]; rvi=y[iR]; Ei=y[iE]
      rv=y[g0:g0+2*Ng:2]; E=y[g0+1:g0+2*Ng:2]
      Tgi=Tgas(Ei,rvi); Tg=Tgas(E,rv)
      q,md=closure_p(mode,Tli,Tgi,rvi,a,b,dgi,beta)
      dlink=dx*(1+alpha)/2; qlink=k_l*(Tl[-1]-Tli)/dlink
      dTl=liq_chain(Tl,dx,qlink); dTli=(qlink-q)/(alpha*dx*rho_l*c_l)
      dd=dx*(2-alpha)/2; Tf=0.5*(Tgi+Tg[0])
      Fvl=D/(Rv*Tf)*(rvi*Rv*Tgi-rv[0]*Rv*Tg[0])/dd
      Fel=k_g*(Tgi-Tg[0])/dd+h_v(Tf)*Fvl
      drv,dE,Fv_b,Fe_b=gas_chain_p(rv,E,dx,Fvl,Fel,dx/2,Tinf,rvinf)
      vg=(1-alpha)*dx
      dy=np.empty_like(y); dy[:nL]=dTl; dy[iT]=dTli
      dy[iR]=(md-Fvl)/vg; dy[iE]=(q+md*h_l(Tli)-Fel)/vg
      dy[g0:g0+2*Ng:2]=drv; dy[g0+1:g0+2*Ng:2]=dE
      dy[im]=md; dy[im+1]=md*h_l(Tli); dy[im+2]=-Fe_b; dy[im+3]=-Fv_b
      return dy
   su=cr1.coarse_setup(case,dx,alpha,Nl,Ng,sigma,"FULL")   # y0, atol; diag replaced below
   y0,atol=su[1],su[3]; Hl=su[5]; vg_=(1-alpha)*dx
   def diag(Y):
      Tlm=(dx*Y[:nL].sum(axis=0)+alpha*dx*Y[iT])/Hl
      U=rho_l*c_l*(dx*(Y[:nL]-T0).sum(axis=0)+alpha*dx*(Y[iT]-T0))
      Eg=vg_*Y[iE]+dx*Y[g0+1:g0+2*Ng:2].sum(axis=0); Mv=vg_*Y[iR]+dx*Y[g0:g0+2*Ng:2].sum(axis=0)
      d=dict(Tl=Tlm,m=Y[im],Etot=U+Eg,Mv=Mv,Wh=Y[im+1],Qb=Y[im+2],Vb=Y[im+3])
      if mode=="FULL":
         lq=np.empty(Y.shape[1]); lm=np.empty(Y.shape[1])
         for j in range(Y.shape[1]):
            Tgi=Tgas(Y[iE,j],Y[iR,j])
            q1,m1=closure_p("FULL",Y[iT,j],Tgi,Y[iR,j],a,b,dgi,beta); q2,m2=closure_p("NL",Y[iT,j],Tgi,Y[iR,j],a,b,dgi,beta)
            lq[j]=abs(q1-q2)/abs(q2); lm[j]=abs(m1-m2)/abs(m2)
         d["linq"]=lq; d["linm"]=lm
      return d
   return rhs,y0,None,atol,diag,Hl

def work3(job):
   kind,case,sig,dxmm,alpha,opt,tend=job
   dx,Nl,Ng,Hl,Hg=geom(dxmm,alpha)
   ITER.update(max=0,nonconv=0,calls=0); t0=time.time(); tout=tout_grid(tend)
   su=ref_air_p(case,Hl,Hg,opt,sig) if kind=="ref" else coarse_air_p(case,dx,alpha,Nl,Ng,sig,opt)
   d=integrate(su,tout)
   save_csv2(os.path.join(RUNS,runname2(job)+".csv"),d)
   return (runname2(job),time.time()-t0,d["nfev"],abs(d["dE"]).max()/d["Escale"],abs(d["dM"]).max()/d["Mscale"],abs(d["dE"]).max()/d["E0"],ITER["max"],ITER["nonconv"],ITER["calls"])
