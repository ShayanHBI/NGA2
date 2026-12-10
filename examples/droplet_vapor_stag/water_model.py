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
      th=brentq(res,-5.0,thhi,xtol=1e-14,rtol=1e-14)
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

if __name__=='__main__':
   import sys, time
   for Te,tend in ((573.0,1.9),(373.0,5.6)):
      c=Case(Te=Te); t0=time.time()
      M=Model(c,Nl=60,Ng=240).solve(tend,nout=200)
      k=np.argmin(abs(M.t-0.5*tend))
      print(f"Te={Te}: groups {({k2:round(v,5) for k2,v in c.groups().items()})}  t_d={c.t_d:.3e}s  wall {time.time()-t0:.0f}s")
      for tt in (0.01,0.05,0.1,0.2,0.3,0.5,1.0,1.5,1.85,3,4,5,5.5):
         if tt<=M.t[-1]:
            j=np.argmin(abs(M.t-tt)); print(f"   t={M.t[j]:.3f} (d/d0)^2={M.R[j]**2:.4f} TG={M.TG[j]:.2f} YG={M.YG[j]:.4f}")
