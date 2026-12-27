# Offline replay of the supply-step balance of cell (35,1,1): current scheme and the proposed end value on all outflow faces
import re,glob
cv=(955.0,717.5); g=(1.47,1.4); q=(2077616.0,0.0)
cp=[cv[i]*g[i] for i in (0,1)]; R=[cp[i]-cv[i] for i in (0,1)]
mix=lambda a,Y:Y*a[0]+(1-Y)*a[1]
h=lambda T,Y:mix(q,Y)+mix(cp,Y)*T
T_of=lambda E,m,Y:(E/m-mix(q,Y))/mix(cv,Y)
txt=''.join(open(f).read() for f in glob.glob('trace_1130_1140.txt')).split('\n')
print('step   m1/M_in  Mout/m0  Tf(in)  | Y now(trace,replay)  T now(trace,replay) | Y fix   T fix   T fix after p relaxation')
for st in range(1134,1141):
    for n,l in enumerate(txt):
        if re.match(r'SUPPLY +%d +3 +35 +1 +1 '%st,l): break
    else: continue
    vg,m1,E,mv,m0,mv0,dE,dY=[float(x) for x in l.split('ddQ5')[1].split()]
    F=[]
    for r in txt[n+3:n+9]:
        p=r.replace('|',' ').split(); F.append([float(x) for x in p])
    # current: only modelled faces change
    DY=DE=0; NY,NE=mv,E; Mo=0; Min=0; tf=0
    for f in F:
        M,dM,MY,ME,PV,mod=f[1:7]; Yc,Tc=f[13],f[14]
        if M==0: continue
        if M<0:
            Min-=M
            if mod>0:
                DY+=M*Yc-MY; DE+=M*h(Tc,Yc)-ME-PV; tf=Tc
                NY+=MY-M*Yc; NE+=ME+PV-M*h(Tc,Yc)
        else:
            assert mod==0 or f[7]==1; Mo+=M
            if mod>0: DY+=M*Yc-MY; DE+=M*h(Tc,Yc)-ME-PV
            NY+=MY; NE+=ME+PV
    Yn=(mv-DY)/m1; Tn=T_of(E-DE,m1,Yn)
    Yr=(mv+dY)/m1; Tr=T_of(E+dE,m1,Yr)
    # fix: all outflow faces carry the end value: (m1+Mo)Y=NY, m1*e(T)+Mo*h(T)=NE
    Yf=NY/(m1+Mo); Tf=(NE-(m1+Mo)*mix(q,Yf))/(m1*mix(cv,Yf)+Mo*mix(cp,Yf))
    # isobaric return at p of the cell before the supply step: m cp T2 = m cv T1 + p*V1
    Y0=mv/m1; p=m1*mix(R,Y0)*T_of(E,m1,Y0)/vg
    T2=(m1*mix(cv,Yf)*Tf+p*vg)/(m1*mix(cp,Yf))
    print(f'{st} {m1/Min:8.3f} {Mo/m0 if m0 else float("inf"):8.2f} {tf:8.1f}  | {Yr:.4f} {Yn:.4f}   {Tr:8.1f} {Tn:8.1f} | {Yf:.4f} {Tf:7.1f} {T2:7.1f}')
