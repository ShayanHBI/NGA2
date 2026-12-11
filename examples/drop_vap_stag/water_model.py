#!/usr/bin/env python3
"""Transient radial model of Pathak & Raessi (2018) Sec. 3, eqs. (15)-(19) (sphere) and App. A (circle), non-isothermal drop.
Dimensionless form: r/R0, t*alpha_g/R0^2, theta=(T-Td0)/(Te-Td0); groups X=rho_l/rho_g, K=k_l/k_g, a_l=alpha_l/alpha_g, Le, Ja.
Body-fitted coordinates as in eq. (31): liquid zeta=r/R, gas zeta=(r-R)/(re-R); method of lines, BDF.
Departure from the paper: uniform zeta grids (not their adaptive grid)."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.sparse import lil_matrix

def psat_if97(T):
   """IAPWS-IF97 region 4 saturation pressure [Pa] (the XSteam routine)."""
   n=[0.11670521452767e4,-0.72421316703206e6,-0.17073846940092e2,0.12020824702470e5,-0.32325550322333e7,
      0.14915108613530e2,-0.48232657361591e4,0.40511340542057e6,-0.23855557567849,0.65017534844798e3]
   th=T+n[8]/(T-n[9])
   A=th**2+n[0]*th+n[1]; B=n[2]*th**2+n[3]*th+n[4]; C=n[5]*th**2+n[6]*th+n[7]
   return (2.0*C/(-B+np.sqrt(B**2-4.0*A*C)))**4*1e6

class Case:
   """Physical data of Tanguy et al. (2007) Table 1 / Pathak & Raessi Table 1 (water drop in air)."""
   def __init__(self,Te=573.0,Td0=353.0,R0=150e-6,re_R0=4.0,p=101325.0,rho_g=1.226,k_g=0.046,cp_g=1000.0,
                rho_l=1000.0,k_l=0.6,cp_l=4180.0,hlg=2.3e6,D=2e-5,Mv=18.0,Ma=29.0,Ye=0.0,m=2,Ysat=None):
      self.__dict__.update(locals()); del self.__dict__['self']
      self.alpha_g=k_g/(rho_g*cp_g); self.alpha_l=k_l/(rho_l*cp_l)
      self.X=rho_l/rho_g; self.K=k_l/k_g; self.a_l=self.alpha_l/self.alpha_g; self.Le=self.alpha_g/D
      self.Ja=cp_g*(Te-Td0)/hlg; self.t_d=R0**2/self.alpha_g
      if Ysat is None:
         def Ysat(T):
            x=min(psat_if97(T)/p,0.999); return x*Mv/(x*Mv+(1.0-x)*Ma)
      self.Ysat=Ysat
   def groups(self):
      return dict(X=self.X,K=self.K,cp_ratio=self.cp_l/self.cp_g,Le=self.Le,Ja=self.Ja,re_R0=self.re_R0,a_l=self.a_l)

class Model:
   def __init__(self,case,Nl=100,Ng=400):
      self.c=case; self.Nl=Nl; self.Ng=Ng; self.dzl=1.0/Nl; self.dzg=1.0/Ng
      self.zl=np.arange(Nl+1)/Nl; self.zg=np.arange(Ng+1)/Ng
      c=case; self.Tmax=brentq(lambda T: psat_if97(T)/c.p-0.99,300.0,400.0)
   def unpack(self,y):
      Nl,Ng=self.Nl,self.Ng
      return y[:Nl],y[Nl:Nl+Ng-1],y[Nl+Ng-1:Nl+2*Ng-2],y[-1]
   def interface(self,thl,thg,Y,R):
      """theta_Gamma from the heat balance (19) with Y_Gamma=Ysat(T_Gamma); returns theta_G, Y_G, dR/dt (scaled)."""
      c=self.c; L=c.re_R0-R
      def parts(th):
         YG=c.Ysat(c.Td0+th*(c.Te-c.Td0))
         Yr=(-3.0*YG+4.0*Y[0]-Y[1])/(2.0*self.dzg*L)
         tg=(-3.0*th+4.0*thg[0]-thg[1])/(2.0*self.dzg*L)
         tl=(3.0*th-4.0*thl[-1]+thl[-2])/(2.0*self.dzl*R)
         return YG,Yr,tg,tl
      def res(th):
         YG,Yr,tg,tl=parts(th)
         return -Yr/((1.0-YG)*c.Le*c.Ja)-tg+c.K*tl
      thhi=(self.Tmax-c.Td0)/(c.Te-c.Td0)
      # lower bracket at T=250 K (the fitted solver curve has ln T)
      th=brentq(res,(250.0-c.Td0)/(c.Te-c.Td0),thhi,xtol=1e-14,rtol=1e-14)
      YG,Yr,tg,tl=parts(th)
      Rdot=Yr/((1.0-YG)*c.Le*c.X)
      return th,YG,Rdot
   def rhs(self,t,y):
      c=self.c; m=c.m
      thl,thg,Y,R=self.unpack(y)
      thG,YG,Rdot=self.interface(thl,thg,Y,R)
      L=c.re_R0-R
      # liquid: zeta=r/R
      Tl=np.append(thl,thG); z=self.zl
      d1=np.zeros_like(Tl); d2=np.zeros_like(Tl)
      d1[1:-1]=(Tl[2:]-Tl[:-2])/(2*self.dzl); d2[1:-1]=(Tl[2:]-2*Tl[1:-1]+Tl[:-2])/self.dzl**2
      lap=np.zeros(self.Nl)
      lap[1:]=(d2[1:-1]+m*d1[1:-1]/z[1:-1])/R**2
      lap[0]=(m+1)*2.0*(Tl[1]-Tl[0])/self.dzl**2/R**2
      dthl=c.a_l*lap+z[:-1]*(Rdot/R)*d1[:-1]
      # gas: zeta=(r-R)/L, u=-(X-1)(R/r)^m dR/dt
      zg=self.zg[1:-1]; r=R+zg*L
      def gas(F,Fb,Fe,diff):
         Ff=np.concatenate(([Fb],F,[Fe]))
         Fz=(Ff[2:]-Ff[:-2])/(2*self.dzg); Fzz=(Ff[2:]-2*Ff[1:-1]+Ff[:-2])/self.dzg**2
         u=-(c.X-1.0)*(R/r)**m*Rdot
         return (1.0-zg)/L*Rdot*Fz-u*Fz/L+diff*(Fzz/L**2+m*Fz/(r*L))
      dthg=gas(thg,thG,1.0,1.0)
      dY=gas(Y,YG,c.Ye,1.0/c.Le)
      return np.concatenate((dthl,dthg,dY,[Rdot]))
   def sparsity(self):
      Nl,Ng=self.Nl,self.Ng; n=Nl+2*Ng-1
      S=lil_matrix((n,n))
      for blk,(o,sz) in enumerate(((0,Nl),(Nl,Ng-1),(Nl+Ng-1,Ng-1))):
         for i in range(sz):
            for j in (i-1,i,i+1):
               if 0<=j<sz: S[o+i,o+j]=1
      for col in (Nl-1,Nl-2,Nl,Nl+1,Nl+Ng-1,Nl+Ng,n-1): S[:,col]=1
      return S
   def solve(self,t_end,nout=400,d2_stop=0.05,rtol=1e-7,atol=1e-9):
      c=self.c
      y0=np.concatenate((np.zeros(self.Nl),np.ones(self.Ng-1),np.full(self.Ng-1,c.Ye),[1.0]))
      ev=lambda t,y: y[-1]**2-d2_stop; ev.terminal=True
      te=np.linspace(0,t_end/c.t_d,nout)
      s=solve_ivp(self.rhs,(0,t_end/c.t_d),y0,method='BDF',t_eval=te,rtol=rtol,atol=atol,jac_sparsity=self.sparsity(),events=ev)
      if s.status<0: raise RuntimeError(s.message)
      self.t=s.t*c.t_d; self.R=s.y[-1]
      TG=[]; YG=[]
      for y in s.y.T:
         thl,thg,Y,R=self.unpack(y); th,yg,_=self.interface(thl,thg,Y,R)
         TG.append(c.Td0+th*(c.Te-c.Td0)); YG.append(yg)
      self.TG=np.array(TG); self.YG=np.array(YG); self.y=s.y
      return self

def read_input(fname):
   """Key : value pairs of an NGA2 input file (comments after '#' or '!' dropped)."""
   d={}
   for line in open(fname):
      line=line.split('#')[0].split('!')[0]
      if ':' in line:
         k,v=line.split(':',1); d[k.strip()]=v.strip()
   return d

def solver_ysat(fname):
   """Y_sat(T) of the NGA2 case: relax_igmix_sg get_pvsat with the liquid at the case pressure, T shifted by S,
   Raoult with the solver's molar masses."""
   d=read_input(fname); g=lambda k: float(d[k])
   p=g('Pressure'); S=g('Temperature shift')
   cvL=g('Liquid cv'); cpL=g('Liquid gamma')*cvL; cvV=g('Vapor cv'); cpV=g('Vapor gamma')*cvV; RV=cpV-cvV
   AS=(cpL-cpV+g('Vapor qp')-g('Liquid qp'))/RV; BS=(g('Liquid q')-g('Vapor q'))/RV; CS=(cpV-cpL)/RV; DS=(cpL-cvL)/RV
   def Ysat(T):
      Tm=T+S; x=min(np.exp(AS+BS/Tm+CS*np.log(Tm)+DS*np.log(p+g('Liquid pinf')))/p,0.999)
      return x*MV/(x*MV+(1.0-x)*MA)
   return Ysat

# Molar masses of relax_igmix_sg_class
MV=0.0180153; MA=0.02897

def scaled_case(fname,**phys):
   """Reference case of the NGA2 input: Te, Td0, R0, r_e/R0, X from the input, real k, cp, h_lg, D (Case defaults unless given
   in phys), solver Y_sat."""
   d=read_input(fname); g=lambda k: float(d[k])
   return Case(Te=g('Gas temperature'),Td0=g('Drop temperature'),R0=g('Drop radius'),re_R0=float(d.get('Outer radius / R0',4.0)),
               rho_l=g('Density ratio')*1.226,Mv=MV,Ma=MA,Ysat=solver_ysat(fname),**phys)

def profiles(M,k,r):
   """Real T and Y at radii r (r/R0 scaled by the caller) of output k: liquid theta(r/R), gas on zeta=(r-R)/(re-R)."""
   c=M.c; thl,thg,Y,R=M.unpack(M.y[:,k]); thG=(M.TG[k]-c.Td0)/(c.Te-c.Td0); YG=M.YG[k]
   th=np.where(r<R,np.interp(r/R,M.zl,np.append(thl,thG)),
               np.interp((r-R)/(c.re_R0-R),M.zg,np.concatenate(([thG],thg,[1.0]))))
   Yr=np.where(r<R,YG,np.interp((r-R)/(c.re_R0-R),M.zg,np.concatenate(([YG],Y,[c.Ye]))))
   return c.Td0+th*(c.Te-c.Td0),Yr

def write_table(M,fname,S,nr=201):
   """Boundary/reference table: line 2 nt nr R0 re X Te Td0 S; line 3 radii [m]; rows t R T_Gamma Y_Gamma T(r)+S Y(r)."""
   c=M.c; r=np.linspace(0.0,c.re_R0,nr)
   with open(fname,'w') as f:
      f.write('# water_model.py table: t [s], R [m], T_Gamma+S [K], Y_Gamma, T(r)+S [K], Y(r)\n')
      f.write(f'{len(M.t)} {nr} {c.R0:.15e} {c.re_R0*c.R0:.15e} {c.X:.15e} {c.Te:.15e} {c.Td0:.15e} {S:.15e}\n')
      f.write(' '.join(f'{v:.15e}' for v in r*c.R0)+'\n')
      for k in range(len(M.t)):
         T,Y=profiles(M,k,r)
         f.write(' '.join(f'{v:.15e}' for v in np.concatenate(([M.t[k],M.R[k]*c.R0,M.TG[k]+S,M.YG[k]],T+S,Y)))+'\n')

if __name__=='__main__' and len(__import__('sys').argv)>1:
   import argparse
   ap=argparse.ArgumentParser(description='Reference model of an NGA2 case input, and its boundary table')
   ap.add_argument('input'); ap.add_argument('--table',default=None)
   ap.add_argument('--tend',type=float,default=0.06); ap.add_argument('--nout',type=int,default=2401)
   ap.add_argument('--Nl',type=int,default=80); ap.add_argument('--Ng',type=int,default=320)
   ap.add_argument('--d2stop',type=float,default=0.15)
   ap.add_argument('--nr',type=int,default=201,help='table radii from 0 to r_e')
   # Real properties of the fictitious fluid (defaults: Tanguy 2007 Table 1)
   for k in ('hlg','D','k_l','cp_l'): ap.add_argument('--'+k,type=float,default=None)
   a=ap.parse_args()
   phys={k:getattr(a,k) for k in ('hlg','D','k_l','cp_l') if getattr(a,k) is not None}
   c=scaled_case(a.input,**phys); S=float(read_input(a.input)['Temperature shift'])
   M=Model(c,Nl=a.Nl,Ng=a.Ng).solve(a.tend,nout=a.nout,d2_stop=a.d2stop)
   print(f"groups {({k2:round(v,5) for k2,v in c.groups().items()})}  t_d={c.t_d:.3e}s  steps {len(M.t)}  t_end={M.t[-1]:.4e}")
   for d2 in (0.9,0.75,0.5,0.25,0.2):
      if M.R[-1]**2<=d2:
         j=np.argmax(M.R**2<=d2); print(f"   (d/d0)^2={d2}: t={M.t[j]:.5f}  TG={M.TG[j]:.3f}  YG={M.YG[j]:.4f}")
   if a.table: write_table(M,a.table,S,nr=a.nr)
elif __name__=='__main__':
   import sys, time
   for Te,tend in ((573.0,1.9),(373.0,5.6)):
      c=Case(Te=Te); t0=time.time()
      M=Model(c,Nl=60,Ng=240).solve(tend,nout=200)
      k=np.argmin(abs(M.t-0.5*tend))
      print(f"Te={Te}: groups {({k2:round(v,5) for k2,v in c.groups().items()})}  t_d={c.t_d:.3e}s  wall {time.time()-t0:.0f}s")
      for tt in (0.01,0.05,0.1,0.2,0.3,0.5,1.0,1.5,1.85,3,4,5,5.5):
         if tt<=M.t[-1]:
            j=np.argmin(abs(M.t-tt)); print(f"   t={M.t[j]:.3f} (d/d0)^2={M.R[j]**2:.4f} TG={M.TG[j]:.2f} YG={M.YG[j]:.4f}")
