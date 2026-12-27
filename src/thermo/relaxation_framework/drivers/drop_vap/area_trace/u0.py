from radial import *
m=M(Ng=200,Nl=60); a=m.run(m.u0(),0,2e-6,np.array([2e-6])); u=a.y[:,0]
e=M(Ng=200,Nl=60,dens='eos')
def vel(e,u):
    Nl,Ng=e.Nl,e.Ng; Tl=u[:Nl]; T=u[Nl:Nl+Ng]; Y=u[Nl+Ng:Nl+2*Ng]; R=u[-1]; TG,YG,m=e.iface(Tl,T,Y,R); Rd=-m/rhol; L=re-R
    rf=R+e.zf*L; rc=R+e.zc*L; V=np.diff(rf**3)/3
    gr=lambda F,a,b: np.concatenate(([(F[0]-a)/(rc[0]-R)],np.diff(F)/np.diff(rc),[(b-F[-1])/(re-rc[-1])]))
    dT=np.diff(rf**2*kg*gr(T,TG,Te))/V; dY=np.diff(rf**2*rD*gr(Y,YG,0.))/V
    Rm=Y*Rv+(1-Y)*Ra; rho=p/(Rm*T); rG=p/((YG*Rv+(1-YG)*Ra)*TG); cp=Y*cpv+(1-Y)*cpa
    return rf,(R**2*Rd*(1-rhol/rG)+np.concatenate(([0],np.cumsum((dT/(rho*cp*T)+(Rv-Ra)/Rm*dY/rho)*V))))/rf**2,Rd
rf,uf,Rd=vel(e,u); uc=(1-1.5)*Rd*(u[-1]/rf)**2
print('surface u: eos %.3f const %.3f; far u*r^2/R^2: eos %.3f const %.3f'%(uf[0],uc[0],uf[-1]*rf[-1]**2/u[-1]**2,uc[-1]*rf[-1]**2/u[-1]**2))
with open('u0.dat','w') as f:
    f.write('%d\n'%len(rf)); [f.write('%.12e %.12e\n'%x) for x in zip(rf,uf)]
