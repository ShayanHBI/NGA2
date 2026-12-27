import radial as q, numpy as np
te=np.array([2.0,2.35,2.7,3.4,6.2])*1e-6; m=q.M(Ng=200,Nl=60); a=m.run(m.u0(),0,2e-6,np.array([2e-6])); p0=q.p; base=None
for dp in (0,12,30):
    q.p=p0+dp; e=q.M(Ng=200,Nl=60,dens='eos'); b=e.run(a.y[:,0],2e-6,6.2e-6,te); R=b.y[-1]; dm=R[0]**3-R[1:]**3
    f=[e.mdot(b.y[:,i]) for i in range(5)]; md=np.array([x[3]**2*x[2] for x in f])[1:]
    if base is None: base=(dm,md)
    print('dp %d Pa: T_I'%dp,['%.3f'%(x[0]-700) for x in f[1:]],'mass',np.round(dm/base[0],4),'rate',np.round(md/base[1],4))
