import os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","MKL_NUM_THREADS"): os.environ[v]="1"
import sys, time, csv
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import scipy.sparse as sps

T0=300.; rho_l=997.; c_l=4180.; k_l=0.6; rho_a=1.177; c_pa=1005.; k_g=0.026; D=2.5e-5
Rv=461.5; L=2.44e6; p0=3537.
HERE=os.path.dirname(os.path.abspath(__file__)); RUNS=os.path.join(HERE,"runs")

def psat(T): return p0*np.exp(L/Rv*(1.0/T0-1.0/T))
def rhosat(T): return psat(T)/(Rv*T)
def h_l(T): return c_l*(T-T0)
def h_v(T): return L+c_l*(T-T0)
def Tgas(E,rv): return T0+(E-rv*L)/(rho_a*c_pa+rv*c_l)
def Egas(T,rv): return rho_a*c_pa*(T-T0)+rv*h_v(T)
def beta_of(sigma): return 2.0*sigma/(2.0-sigma)

def init_case(case):
    if case=="A": return 300.,300.,0.2*rhosat(300.),300.,0.2*rhosat(300.)
    if case=="B": return 300.,350.,0.2*rhosat(300.),350.,0.2*rhosat(300.)
    if case=="C": return 290.,310.,0.8*rhosat(310.),310.,0.8*rhosat(310.)
    raise ValueError(case)

# ---------- closure rates (coarse model) ----------
def rates(Tl,Tg,rv,a,b,dg,beta,mode):
   z=np.log(psat(Tg)/(rv*Rv*Tg))       # F_C=Rv*Tg*z
   FC=Rv*Tg*z; FT=Tl-Tg
   e1=np.expm1(z)/z if abs(z)>=1e-8 else 1.0+0.5*z      # (rho_sat-rho_v)/(rho_v z)
   gD=D*rv*e1/(Rv*Tg*dg)
   gK=beta*(rv*Rv*Tg)*e1/(Rv*Tg*np.sqrt(2*np.pi*Rv*Tg))
   g=1.0/(1.0/gD+1.0/gK)
   if mode=="FULL":
      Den=L*L*g/Tg+a+b
      q=(a*(b+L*L*g/Tg)*FT+a*L*g*FC)/Den
      md=(a*L*g*FT+g*Tg*(a+b)*FC)/(Tg*Den)
   else:
      q=a*b/(a+b)*FT; md=g*FC
   return q,md,FT,FC,g

# ---------- shared FV pieces ----------
def gas_chain(rv,E,dc,Fv0,Fe0,dbc,Tinf,rvinf):
   """pure gas cells (width dc, centre spacing dc), left face flux (Fv0,Fe0) in +x, Dirichlet at distance dbc from last centre"""
   ng=len(rv); Tg=Tgas(E,rv)
   Fv=np.empty(ng+1); Fe=np.empty(ng+1)
   Fv[0]=Fv0; Fe[0]=Fe0
   Fv[1:ng]=D*(rv[:-1]-rv[1:])/dc
   Tf=0.5*(Tg[:-1]+Tg[1:])
   Fe[1:ng]=k_g*(Tg[:-1]-Tg[1:])/dc+h_v(Tf)*Fv[1:ng]
   Fv[ng]=D*(rv[-1]-rvinf)/dbc
   Fe[ng]=k_g*(Tg[-1]-Tinf)/dbc+h_v(0.5*(Tg[-1]+Tinf))*Fv[ng]
   return (Fv[:-1]-Fv[1:])/dc,(Fe[:-1]-Fe[1:])/dc,Fv[ng],Fe[ng]

def liq_chain(Tl,dc,qR):
   qf=np.concatenate(([0.0],k_l*(Tl[:-1]-Tl[1:])/dc,[qR]))
   return (qf[:-1]-qf[1:])/(dc*rho_l*c_l)

# ---------- reference ----------
def plane(TlN,Tg0,rv0,dl2,dg2,beta):
   kD=D/dg2
   def mdot(T):
      A=beta*psat(T)/np.sqrt(2*np.pi*Rv*T); B=beta*Rv*T/np.sqrt(2*np.pi*Rv*T)
      return kD*(A-B*rv0)/(kD+B)
   def f(T): return k_l*(TlN-T)/dl2-k_g*(T-Tg0)/dg2-L*mdot(T)
   lo=min(TlN,Tg0)-40.0; hi=max(TlN,Tg0)+40.0
   while f(lo)<0: lo-=40.0
   while f(hi)>0: hi+=40.0
   TI=brentq(f,lo,hi,xtol=1e-13,rtol=1e-14,maxiter=200)
   md=mdot(TI)
   return TI,md,k_g*(TI-Tg0)/dg2,k_l*(TlN-TI)/dl2

def ref_setup(case,Hl,Hg,Nmm,sigma):
   Tl0,Tg0,rv0,Tinf,rvinf=init_case(case); beta=beta_of(sigma)
   nl=int(round(Hl*Nmm/1e-3)); ng=int(round(Hg*Nmm/1e-3)); dl=Hl/nl; dg=Hg/ng
   def rhs(t,y):
      Tl=y[:nl]; rv=y[nl:nl+2*ng:2]; E=y[nl+1:nl+2*ng:2]
      Tg=Tgas(E,rv)
      TI,md,qg,ql=plane(Tl[-1],Tg[0],rv[0],dl/2,dg/2,beta)
      dTl=liq_chain(Tl,dl,ql)
      drv,dE,Fv_b,Fe_b=gas_chain(rv,E,dg,md,qg+h_v(TI)*md,dg/2,Tinf,rvinf)
      dy=np.empty_like(y); dy[:nl]=dTl; dy[nl:nl+2*ng:2]=drv; dy[nl+1:nl+2*ng:2]=dE
      im=nl+2*ng; dy[im]=md; dy[im+1]=md*h_l(TI); dy[im+2]=-Fe_b; dy[im+3]=-Fv_b
      return dy
   y0=np.zeros(nl+2*ng+4); y0[:nl]=Tl0; y0[nl:nl+2*ng:2]=rv0; y0[nl+1:nl+2*ng:2]=Egas(Tg0,rv0)
   # sparsity
   n=len(y0); S=sps.lil_matrix((n,n))
   for i in range(nl):
      for j in (i-1,i,i+1):
         if 0<=j<nl: S[i,j]=1
   for c in (nl+0,nl+1): S[nl-1,c]=1
   for j in range(ng):
      for jj in (j-1,j,j+1):
         if 0<=jj<ng:
            for r in (0,1):
               for c in (0,1): S[nl+2*j+r,nl+2*jj+c]=1
   for r in (0,1): S[nl+r,nl-1]=1
   im=nl+2*ng
   for r in (im,im+1):
      S[r,nl-1]=1; S[r,nl]=1; S[r,nl+1]=1
   for r in (im+2,im+3):
      S[r,nl+2*ng-2]=1; S[r,nl+2*ng-1]=1
   atol=np.empty(n); atol[:nl]=1e-9; atol[nl:nl+2*ng:2]=1e-16; atol[nl+1:nl+2*ng:2]=1e-8
   atol[im]=1e-14; atol[im+1]=1e-9; atol[im+2]=1e-9; atol[im+3]=1e-14
   def diag(Y):
      Tl=Y[:nl].T; rv=Y[nl:nl+2*ng:2].T; E=Y[nl+1:nl+2*ng:2].T
      Tlm=Tl.mean(axis=1) if False else Y[:nl].mean(axis=0)
      U=rho_l*c_l*dl*(Y[:nl]-T0).sum(axis=0)
      Eg=dg*Y[nl+1:nl+2*ng:2].sum(axis=0); Mv=dg*Y[nl:nl+2*ng:2].sum(axis=0)
      return dict(Tl=Tlm,m=Y[im],Etot=U+Eg,Mv=Mv,Wh=Y[im+1],Qb=Y[im+2],Vb=Y[im+3])
   return rhs,y0,S.tocsr(),atol,diag,Hl

# ---------- coarse ----------
def coarse_setup(case,dx,alpha,Nl,Ng,sigma,mode):
   Tl0,Tg0,rv0,Tinf,rvinf=init_case(case); beta=beta_of(sigma)
   a=k_l/(alpha*dx/2); dgi=(1-alpha)*dx/2; b=k_g/dgi
   nL=Nl; iT=Nl; iR=Nl+1; iE=Nl+2; g0=Nl+3; im=g0+2*Ng
   def rhs(t,y):
      Tl=y[:nL]; Tli=y[iT]; rvi=y[iR]; Ei=y[iE]
      rv=y[g0:g0+2*Ng:2]; E=y[g0+1:g0+2*Ng:2]
      Tgi=Tgas(Ei,rvi); Tg=Tgas(E,rv)
      q,md,FT,FC,g=rates(Tli,Tgi,rvi,a,b,dgi,beta,mode)
      # liquid pure cells + link to interfacial liquid part
      dlink=dx*(1+alpha)/2
      qlink=k_l*(Tl[-1]-Tli)/dlink
      dTl=liq_chain(Tl,dx,qlink)
      dTli=(qlink-q)/(alpha*dx*rho_l*c_l)
      # gas link: interfacial gas part -> first gas cell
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
   Hl=(Nl+alpha)*dx
   def diag(Y):
      Tlm=(dx*Y[:nL].sum(axis=0)+alpha*dx*Y[iT])/Hl
      U=rho_l*c_l*(dx*(Y[:nL]-T0).sum(axis=0)+alpha*dx*(Y[iT]-T0))
      Eg=vg_*Y[iE]+dx*Y[g0+1:g0+2*Ng:2].sum(axis=0)
      Mv=vg_*Y[iR]+dx*Y[g0:g0+2*Ng:2].sum(axis=0)
      return dict(Tl=Tlm,m=Y[im],Etot=U+Eg,Mv=Mv,Wh=Y[im+1],Qb=Y[im+2],Vb=Y[im+3])
   vg_=(1-alpha)*dx
   return rhs,y0,None,atol,diag,Hl

def geom(dx_mm,alpha):
   dx=dx_mm*1e-3
   Nl=max(1,int(round(1e-3/dx-alpha))); Ng=max(1,int(round(2e-3/dx-(1-alpha))))
   return dx,Nl,Ng,(Nl+alpha)*dx,(Ng+1-alpha)*dx

def tout_grid(tend=40.0):
   t=np.logspace(-4,np.log10(40.0),60); t[-1]=40.0
   t=np.unique(np.concatenate(([0.0],t,[0.1,1.0,10.0])))
   if tend>40.0: t=np.unique(np.concatenate((t,np.logspace(np.log10(40.0),np.log10(tend),40)[1:],[tend])))
   return t

def make_jac(rhs,S,atol):
   """grouped forward-difference Jacobian on pattern S; empty columns (accumulators) are skipped"""
   from scipy.optimize._numdiff import group_columns
   S=sps.csc_matrix(S); S.sort_indices(); n=S.shape[0]
   cnt=np.diff(S.indptr); act=np.where(cnt>0)[0]
   grp=group_columns(S[:,act]); ng=grp.max()+1
   colof=np.repeat(np.arange(n),cnt)
   plan=[]
   for gi in range(ng):
      cols=act[grp==gi]; mask=np.isin(colof,cols)
      plan.append((cols,np.where(mask)[0]))
   def jac(t,y):
      f0=rhs(t,y); h=1e-7*np.maximum(np.abs(y),1e3*atol); data=np.zeros(S.nnz)
      for cols,pos in plan:
         dy=np.zeros(n); dy[cols]=h[cols]
         df=(rhs(t,y+dy)-f0)
         data[pos]=df[S.indices[pos]]/h[colof[pos]]
      return sps.csc_matrix((data,S.indices.copy(),S.indptr.copy()),shape=(n,n))
   return jac

def integrate(setup,tout):
   rhs,y0,S,atol,diag,Hl=setup
   if S is None:
      n=len(y0); S=np.ones((n,n)); S[:,n-4:]=0.0
   kw=dict(method="BDF",rtol=1e-8,atol=atol,t_eval=tout,first_step=1e-9,jac=make_jac(rhs,S,atol))
   sol=solve_ivp(rhs,(0.0,tout[-1]),y0,**kw)
   if sol.status!=0: raise RuntimeError("solve_ivp failed: "+sol.message)
   d=diag(sol.y); d["t"]=sol.t; d["nfev"]=sol.nfev; d["Hl"]=Hl
   d["dE"]=d["Etot"]-d["Etot"][0]-d["Wh"]-d["Qb"]
   d["dM"]=d["Mv"]-d["Mv"][0]-d["m"]-d["Vb"]
   d["Escale"]=max(np.abs(d["Wh"]).max(),np.abs(d["Qb"]).max(),np.abs(d["Etot"]-d["Etot"][0]).max(),1e-30)
   d["Mscale"]=max(np.abs(d["m"]).max(),np.abs(d["Mv"]-d["Mv"][0]).max(),np.abs(d["Vb"]).max(),1e-30)
   d["E0"]=rho_l*c_l*Hl*T0
   return d

def save_csv(fn,d):
   keys=["t","Tl","m","Etot","Mv","Wh","Qb","Vb","dE","dM"]
   with open(fn,"w") as f:
      w=csv.writer(f); w.writerow(keys)
      for i in range(len(d["t"])): w.writerow(["%.10e"%d[k][i] for k in keys])

def load_csv(fn):
   a=np.genfromtxt(fn,delimiter=",",names=True)
   return {k:a[k] for k in a.dtype.names}

def runname(job):
   kind,case,sig,dxmm,alpha,opt,tend=job
   if kind=="ref": return "%s_s%g_dx%g_a%g_ref%d"%(case,sig,dxmm,alpha,opt)
   return "%s_s%g_dx%g_a%g_%s"%(case,sig,dxmm,alpha,opt)

def work(job):
   kind,case,sig,dxmm,alpha,opt,tend=job
   dx,Nl,Ng,Hl,Hg=geom(dxmm,alpha)
   t0=time.time(); tout=tout_grid(tend)
   if kind=="ref": su=ref_setup(case,Hl,Hg,opt,sig)
   else: su=coarse_setup(case,dx,alpha,Nl,Ng,sig,opt)
   d=integrate(su,tout)
   fn=os.path.join(RUNS,runname(job)+".csv"); save_csv(fn,d)
   return runname(job),time.time()-t0,d["nfev"],abs(d["dE"]).max()/d["Escale"],abs(d["dM"]).max()/d["Mscale"],abs(d["dE"]).max()/d["E0"]

if __name__=="__main__":
   job=("ref","A",1.0,0.5,0.5,int(sys.argv[1]) if len(sys.argv)>1 else 500,40.0)
   print(work(job))
