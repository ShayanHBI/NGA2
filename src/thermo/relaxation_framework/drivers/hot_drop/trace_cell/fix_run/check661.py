import math
# cell (33,3,1), step 661: gas energy of the coupled step with hg = Ql (own formula of the class) against the stored one (hg = dUBl - hl)
VF0,ml0,mg0,El0,Eg0,mv0,Pj=9.9999999999738942E-01,9.3998783446315360E+02,1.7824243934709133E-12,2.3104904168082750E+08,1.0699812596116709E-06,2.1794422554235850E-13,1.7248410969454784E+04
VF1,mg1,Eg1,mv1=9.9999999999829814E-01,1.8635386926157478E-12,1.0205156147303244E-06,2.9905852468719284E-13
dm,Ql=8.11142991E-14,-6.18548082E-08
g,pinf,b,cvl,q=1.19,3.54e8,4.2194e-4,3610.,-1177788.
W0=VF0-b*ml0; pl=(g-1)*(El0-ml0*q)/W0-g*pinf
v,e=VF0/ml0,El0/ml0
cv=lambda m,mv:mv*955+(m-mv)*717.5
T=lambda E,m,mv:(E-mv*2077616)/cv(m,mv)
R=lambda m,mv:mv*.47*955+(m-mv)*.4*717.5
# gas balance at constant p_g: enthalpy
p0=R(mg0,mv0)*T(Eg0,mg0,mv0)/(1-VF0)
H1=Eg0+p0*(1-VF0)+Ql+(e+(p0+Pj)*v)*dm
cp=mv1*1.47*955+(mg1-mv1)*1.4*717.5
print('p_l %.1f p_g %.1f T_g start %.2f'%(pl,p0,T(Eg0,mg0,mv0)))
print('T_g end with hg=Ql: %.3f   printed by the solver 331.618   stored state %.3f'%((H1-mv1*2077616)/cp,T(Eg1,mg1,mv1)))
Hs=Eg1+p0*R(mg1,mv1)*T(Eg1,mg1,mv1)/p0
Cvl=ml0*cvl; u=math.ulp(132.4)
print('heat error %.3e J/m3 ; Cvl*ulp(132 K) %.3e ; ratio %.2f ; dT_g per unit %.1f K'%(Hs-H1,Cvl*u,(Hs-H1)/(Cvl*u),Cvl*u/cp))
