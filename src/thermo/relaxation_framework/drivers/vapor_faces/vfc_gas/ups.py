# hold = smaller Upsilon_C: solve the unheld step with 1/UC' and compare with the held state
from capC import *
for nm,k,ch in (('no own vapor faces',dict(ag=.5,Yv=.6,Tl=300,Tg=340,pg=1e5,pj=0,TBl=300,TBg=340,YB=.6,sC=1000,sBv=0),{}),
  ('near eq., cooled',dict(ag=.5,Yv=.0268,Tl=300,Tg=300,pg=1e5,pj=0,TBl=280,TBg=300,YB=.02,sC=1000,sBv=.2),dict(Bl=1e3))):
    X,C=mk(**k)
    for a,v in ch.items(): C[a]*=v
    mg=X[5]+X[6]; h,_,_=cap(X,C,1.,5*mg); Xe,r,held=substep(X,C,1.,0.,h,X[5]/mg)
    end=cell_step(X,C,1.,P,endl=True,scan=True); G=end(r['z'],r['dm'])[0]; inv=1/C['UC']-G/r['dm']; C2=dict(C,UC=1/inv)
    r2=cell_step(X,C2,1.,P,endl=True); print(nm,held,"UC'/UC=%.4g"%(1/inv/C['UC']),'state diff',*(f"{r2[q]/r[q]-1:.0e}" for q in('z','Tl','Tg','pg')))
