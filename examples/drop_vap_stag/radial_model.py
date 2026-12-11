#!/usr/bin/env python3
"""Transient radial evaporation model of Pathak & Raessi (2018), circular drop, isothermal case of Sec. 4.3.

Solves (A.3) with (A.5) and (A.7) in the body-fitted coordinate of eqs. (31)-(38) by the method of lines
(second-order differences, stiff integrator in place of MATLAB's ode23s).
"""
import argparse
import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import lil_matrix

# Sec. 4.3 data: initial diameter, domain diameter, gas density, diffusion coefficient, surface and outer vapor fractions
d0=0.4e-3
de=4.0*d0
rho_g=1.0
D=2.0e-3
Y_G=0.667
Y_e=0.0


class RadialModel:
   """Scaled problem: r*=r/R0, t*=t/t_d, t_d=R0^2/beta_d, Y*=Y/Y_sat(T_d0)."""

   def __init__(self,rho_l,N):
      self.rho_l=rho_l
      self.N=N
      self.R0=0.5*d0
      # beta_d=max(alpha_l,alpha_g,D)=D: only the vapor fraction equation is solved in Sec. 4.3
      self.beta_d=D
      self.t_d=self.R0**2/self.beta_d
      # isothermal drop: Y_sat(T_d0) is the prescribed surface value Y_Gamma
      self.Ysat=Y_G
      self.YsG=Y_G/self.Ysat
      self.Yse=Y_e/self.Ysat
      self.re=0.5*de/self.R0
      # gas nodes zeta in [1,2] (eq. 31), uniform; the paper adapts them (Huang & Russell) instead
      self.zeta=1.0+np.arange(N+1)/N
      self.dz=1.0/N

   def dRdeta(self,Y,R):
      """(A.7) with a one-sided second-order derivative at P_Gamma."""
      dYdr_G=(-3.0*Y[0]+4.0*Y[1]-Y[2])/(2.0*self.dz)/(self.re-R)
      return self.rho_g_D_over_rho_l()/self.beta_d/(1.0/self.Ysat-self.YsG)*dYdr_G

   def rho_g_D_over_rho_l(self):
      return rho_g*D/self.rho_l

   def full(self,y):
      return np.concatenate(([self.YsG],y[:-1],[self.Yse])),y[-1]

   def rhs(self,eta,y):
      Y,R=self.full(y)
      reR=self.re-R
      Rdot=self.dRdeta(Y,R)
      zi=self.zeta[1:-1]
      ri=R+(zi-1.0)*reR
      Yz=(Y[2:]-Y[:-2])/(2.0*self.dz)
      Yzz=(Y[2:]-2.0*Y[1:-1]+Y[:-2])/self.dz**2
      # (A.5)
      ug=-(self.rho_l/rho_g-1.0)*(R/ri)*Rdot
      # (A.3) with d/dt* from (36), d/dr* from (37), d2/dr*2 from (38)
      dYdeta=(2.0-zi)/reR*Rdot*Yz-ug*Yz/reR+D/self.beta_d*(Yzz/reR**2+Yz/(ri*reR))
      return np.append(dYdeta,Rdot)

   def sparsity(self):
      n=self.N
      S=lil_matrix((n,n))
      for i in range(n-1):
         for j in (i-1,i,i+1):
            if 0<=j<n-1:
               S[i,j]=1
      S[:,0]=1
      S[:,1]=1
      S[:,n-1]=1
      return S

   def solve(self,t_end,t_eval,rtol=1e-8,atol=1e-10,R_stop=0.02):
      """Integrate from the uniform initial state Y=Y_e (Sec. 4.1/4.3) up to t_end or R*=R_stop."""
      y0=np.append(np.full(self.N-1,self.Yse),1.0)
      stop=lambda eta,y: y[-1]-R_stop
      stop.terminal=True
      sol=solve_ivp(self.rhs,(0.0,t_end/self.t_d),y0,method='BDF',t_eval=np.asarray(t_eval)/self.t_d,
                    rtol=rtol,atol=atol,jac_sparsity=self.sparsity(),events=stop)
      if sol.status<0:
         raise RuntimeError(sol.message)
      self.t=sol.t*self.t_d
      self.Ystar=np.array([self.full(y)[0] for y in sol.y.T])
      self.Rs=sol.y[-1]
      self.R=self.Rs*self.R0
      self.dRdt=np.array([self.dRdeta(*self.full(y)) for y in sol.y.T])*self.R0/self.t_d
      return self

   def Y_of_r(self,k,r):
      """Dimensional vapor fraction at time index k and radii r [m] in the gas (nan inside the drop)."""
      rn=(self.Rs[k]+(self.zeta-1.0)*(self.re-self.Rs[k]))*self.R0
      Y=np.interp(r,rn,self.Ystar[k]*self.Ysat)
      return np.where(np.asarray(r)<self.R[k],np.nan,Y)

   def psi_of_r(self,k,r):
      """psi=(1-Y)/(1-Y_Gamma), the heat-analogy variable; psi=1 inside the drop."""
      Y=self.Y_of_r(k,r)
      return np.where(np.isnan(Y),1.0,(1.0-Y)/(1.0-Y_G))


def mdot_eq10(R,rho_l=None):
   """Eq. (10): evaporation rate per unit depth of the circular drop."""
   return 2.0*np.pi*rho_g*D*np.log((1.0-Y_e)/(1.0-Y_G))/np.log(de/(2.0*R))


def Y_eq14(r,R):
   """Eq. (14) with mdot from eq. (10)."""
   return 1.0-(1.0-Y_G)*(r/R)**(mdot_eq10(R)/(2.0*np.pi*rho_g*D))


def d_eq12(t,rho_l,t0=0.0,dstart=d0):
   """Eq. (12) solved for d by bisection; started from diameter dstart at time t0."""
   lhs=lambda d: (0.5*np.log(de)+0.25)*(d**2-dstart**2)-0.5*(d**2*np.log(d)-dstart**2*np.log(dstart))
   rhs=-4.0*rho_g*D/rho_l*np.log((1.0-Y_e)/(1.0-Y_G))*(t-t0)
   out=[]
   for target in np.atleast_1d(rhs):
      a,b=1e-12*dstart,dstart
      if lhs(a)>target:
         out.append(0.0)
         continue
      for _ in range(200):
         m=0.5*(a+b)
         if lhs(m)>target:
            b=m
         else:
            a=m
      out.append(0.5*(a+b))
   return np.array(out)


def write_table(m,fname,nr,Td0,Te):
   """T(r,t), Y(r,t) table for the NGA2 outer boundary: header, radii, then t R T_I Y_I T(r_1..r_nr) Y(r_1..r_nr) per time."""
   # Heat analogy in the own vapor: T=Td0+(psi-1)*(Te-Td0)/B_T, B_T=psi_e-1; Y=1
   r=np.linspace(0.0,0.5*de,nr)
   BT=(1.0-Y_e)/(1.0-Y_G)-1.0
   with open(fname,'w') as f:
      f.write('# Pathak & Raessi (2018) Sec. 4.3 radial model (heat analogy, own vapor): nt nr R0 re X Te Td0 S; r; then t R T_I Y_I T(r) Y(r)\n')
      f.write(f'{len(m.t)} {nr} {m.R0:.16e} {0.5*de:.16e} {m.rho_l/rho_g:.16e} {Te:.16e} {Td0:.16e} {0.0:.16e}\n')
      f.write(' '.join(f'{x:.16e}' for x in r)+'\n')
      for k in range(len(m.t)):
         T=Td0+(m.psi_of_r(k,r)-1.0)*(Te-Td0)/BT
         f.write(f'{m.t[k]:.16e} {m.R[k]:.16e} {Td0:.16e} {1.0:.16e} '+' '.join(f'{x:.16e}' for x in T)+' '+' '.join(f'{1.0:.16e}' for x in r)+'\n')


if __name__=='__main__':
   ap=argparse.ArgumentParser(description=__doc__)
   ap.add_argument('--rho-ratio',type=float,default=10.0,help='rho_l/rho_g (10: Figs. 15-16, 100: Fig. 17)')
   ap.add_argument('--N',type=int,default=800,help='gas intervals in zeta')
   ap.add_argument('--tend',type=float,default=1.45e-4)
   ap.add_argument('--dt',type=float,default=2e-7,help='output interval [s]')
   ap.add_argument('--table',default='',help='write the NGA2 boundary table to this file')
   ap.add_argument('--nr',type=int,default=401)
   ap.add_argument('--Td0',type=float,default=500.0,help='drop (saturation) temperature of the NGA2 case [K]')
   ap.add_argument('--Te',type=float,default=505.0,help='far-field vapor temperature of the NGA2 case [K]')
   a=ap.parse_args()
   m=RadialModel(rho_l=a.rho_ratio*rho_g,N=a.N)
   m.solve(a.tend,np.arange(0.0,a.tend*(1.0+1e-12),a.dt))
   print(f'rho_l/rho_g={a.rho_ratio:g} N={a.N}: {len(m.t)} outputs to t={m.t[-1]:.4e} s, R={m.R[-1]:.4e} m')
   for tt in (1.03e-5,6.3e-5,1.4e-4):
      k=np.argmin(abs(m.t-tt))
      print(f'  t={m.t[k]:.4e}  (d/d0)^2={m.Rs[k]**2:.6f}  dR/dt={m.dRdt[k]:.6e}')
   if a.table:
      write_table(m,a.table,a.nr,a.Td0,a.Te)
      print('table written:',a.table)
