import sympy as sp
a,b,g,L,T=sp.symbols('a b g L T',positive=True)
FT,FC,TI=sp.symbols('F_T F_C theta')   # F_T=T_l-T_g, F_C=mu_l|g-mu_v, theta=T_I-T_g
ql=a*(FT-TI); qg=b*TI; Phi=FC+L/T*TI; md=g*Phi
th=sp.solve(sp.Eq(ql,qg+L*md),TI)[0]
QL=sp.simplify(ql.subs(TI,th)); MD=sp.simplify(md.subs(TI,th))
M=sp.Matrix([[sp.diff(QL,FT),sp.diff(QL,FC)],[sp.diff(MD,FT),sp.diff(MD,FC)]]).applyfunc(sp.factor)
print('R block [[r_TT,r_TC],[r_CT,r_CC]] =');sp.pprint(M)
C=sp.diag(1/T**2,1/T)
CR=(C*M).applyfunc(sp.simplify); print('C R symmetric:',sp.simplify(CR[0,1]-CR[1,0])==0)
print('det(CR)>0:',sp.factor(CR.det()))
# entropy identity: production of the local model = framework production with fluxes (q_l, mdot)
loc=(a*(FT-th)**2+b*th**2)/T**2+MD*Phi.subs(TI,th)/T
fw=QL*FT/T**2+MD*FC/T
print('local = framework production:',sp.simplify(loc-fw)==0)
print('g->0 r_TT:',sp.simplify(sp.limit(M[0,0],g,0)), ' a->0 offdiag:',sp.limit(M[0,1],a,0))
# water/air numbers, 300 K, d_l=d_g=1e-4 m
v={a:0.6/1e-4,b:0.026/1e-4,L:2.44e6,T:300.0}
pv=3537.;Rv=461.5;T0=300.;rhov=pv/(Rv*T0)
gD=2.5e-5*rhov/(Rv*T0*1e-4); gK=2*pv/(Rv*T0*(2*3.14159265*Rv*T0)**0.5)
for name,gg in [('air-water, diffusion+kinetics',1/(1/gD+1/gK)),('pure vapour, kinetics sigma=1',gK)]:
   Mn=M.subs(v).subs(g,gg); print(name,': g=%.3e  L^2g/T=%.3e  r_CC/g=%.4f  r_TT/h=%.4f  r_TC=%.3e'%(gg,float(v[L]**2*gg/T0),float(Mn[1,1]/gg),float(Mn[0,0]/(0.6e4*260/(0.6e4+260))),float(Mn[0,1])))
