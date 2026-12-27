import numpy as np
g=np.random.default_rng(3); u=g.uniform
bern=lambda z: z/np.expm1(z)
w=[0.0]*7
for n in range(20000):
    AUl,AUg=10**u(3,9),10**u(3,9); cpv,qv,Rv=1404.,2.08e6,448.85; Tg0,Tl0,TBl,TBg=u(300,2000),u(300,450),u(300,450),u(300,2000)
    h0=u(-1e6,1e6); m=AUg/cpv*u(-3,3); dt=10**u(-10,-6); Cvl,Cv=10**u(2,6),10**u(1,4); bl,bg=10**u(-3,3)*dt*1e8,10**u(-3,3)*dt*1e7
    z=m*cpv/AUg; b=AUg*bern(z); den=AUl+b+m*cpv; al=AUl*b/den; alp=AUl*(b+m*cpv)/den; Lam=AUl*(cpv*Tg0+qv-h0)/den
    w[0]=max(w[0],abs(den-(AUl+AUg*bern(-z)))/den)
    a,ap=dt*al,dt*alp; A1,A2=Cvl+bl,Cv+bg; dm=m*dt
    r=np.array([Cvl*(Tl0-Tg0)+bl*(TBl-Tg0)-Lam*dm, bg*(TBg-Tg0)+(Lam+u(-1e6,1e6))*dm])
    M=np.array([[A1+ap,-a],[-ap,A2+a]]); x=np.linalg.solve(M,r); det=A1*A2+a*A1+ap*A2
    xs=np.array([(A2+a)*r[0]+a*r[1], ap*r[0]+(A1+ap)*r[1]])/det
    dl=((A2-(ap-a))*r[0]-(A1+(ap-a))*r[1])/det
    w[1]=max(w[1],np.max(abs(xs-x))/np.max(abs(x))); w[2]=max(w[2],abs(dl-(xs[0]-xs[1]))/np.max(abs(x)))
    Tl,Tg=Tg0+x[0],Tg0+x[1]; TI=(AUl*Tl+b*Tg-m*(qv-h0))/den
    Ql=alp*x[0]-al*x[1]+Lam*m
    sc=abs(AUl*Tl)+abs(AUl*TI)+abs(m*cpv*TI)+abs(m*(qv-h0))
    w[3]=max(w[3],abs(Ql-AUl*(Tl-TI))/sc); w[4]=max(w[4],abs(AUl*(Tl-TI)+b*(Tg-TI)-m*(cpv*TI+qv-h0))/(sc+abs(b*Tg)))
    # liquid vanished: Cvl=0, liquid and gas balances solved directly, against the closed elimination
    R2=u(-1e5,1e5); rBl,rBg=bl/dt,bg/dt; y=TBl-Tg0
    M2=np.array([[dt*(rBl+alp),-dt*al],[-dt*alp,Cv+dt*(rBg+al)]]); r2=np.array([dt*rBl*y-dt*Lam*m, dt*rBg*(TBg-Tg0)+R2+dt*Lam*m]); x2=np.linalg.solve(M2,r2)
    Dl=rBl+alp; xg=(dt*rBg*(TBg-Tg0)+R2+dt*rBl*(alp*y+Lam*m)/Dl)/(Cv+dt*(rBg+rBl*al/Dl)); xl=(rBl*y+al*xg-Lam*m)/Dl
    w[5]=max(w[5],abs(xg-x2[1])/np.max(abs(x2))); w[6]=max(w[6],abs(xl-x2[0])/np.max(abs(x2)))
print("max rel: den %.1e | x %.1e | xl-xg %.1e | Q_l=AUl(Tl-TI) %.1e | plane heat balance %.1e | evap x_g %.1e x_l %.1e"%tuple(w))
