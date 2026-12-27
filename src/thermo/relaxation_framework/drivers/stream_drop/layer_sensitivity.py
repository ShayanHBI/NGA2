# area-weighted effect of the layer model on the interfacial-cell gas distance: random planes through a sphere surface in unit cells
import numpy as np
r=np.random.default_rng(1); N=24
g=(np.arange(N)+.5)/N; X=np.stack(np.meshgrid(g,g,g,indexing='ij'),-1).reshape(-1,3)
A=[];D=[]
for _ in range(4000):
    n=r.normal(size=3); n/=np.linalg.norm(n); x0=r.random(3); e=(X-x0)@n     # point uniform in the cell: area-weighted sampling of planes
    p=e[e>0]
    if len(p): D.append(p.mean())
D=np.array(D); G=lambda x:1-(1-np.exp(-x))/x
print('area-weighted dg/dx: mean %.3f, 10-90%% %.3f-%.3f'%(D.mean(),*np.quantile(D,[.1,.9])))
for name,cpl in (('Re100 cpd25',25/6.6),('Re100 cpd10',10/6.6),('Re1000 cpd25',25/18),('Re1000 cpd10',10/18),('Re1e4 cpd10',10/52.6),('Re1e4 cpd25',25/52.6)):
    l=cpl; x=2*D/l; de=l*G(x); 
    # total resistance l when the profile is exact; resolved replaces de by dg, neighbour resistance l-de unchanged
    print('%-13s ell/dx %.2f  2dg/ell mean %.2f  cell-flux ratio modeled/resolved %.2f  total-flux change if the outer part is resolved %+.0f %%'%(name,l,x.mean(),np.mean(D/de),100*(np.mean((l-de+D)/l)-1)))
