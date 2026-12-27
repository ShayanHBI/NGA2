# independent V_sec in mpmath from the bin files; compares with the stored V_CB end transfers
import struct,sys
from mpmath import mp,mpf,matrix,expm,log,exp,lu_solve,norm
from concurrent.futures import ProcessPoolExecutor
mp.dps=90
B=1376
def q(b):
    n=int.from_bytes(b,'little'); s=-1 if n>>127 else 1; e=(n>>112)&0x7fff; m=n&((1<<112)-1)
    return mpf(0) if e==0 else s*mpf((1<<112)|m)*mpf(2)**(e-16383-112)
def load(st,want):
    out={}
    for c in range(1,3 if st=='E' else 6):
        d=open(f'{D}/t5d_bins/res_{st}_{c}.bin','rb').read()[60:]
        for i in range(len(d)//B):
            r=d[i*B:(i+1)*B]; n=struct.unpack('<i',r[:4])[0]
            if n in want:
                I=struct.unpack('<14i',r[:56]); V=struct.unpack('<46d',r[56:424]); Q=[q(r[424+16*k:440+16*k]) for k in range(52)]; T=struct.unpack('<15d',r[1256:1376])
                out[n]=(I,V,Q,T)
    return out
def run(a):
    n,(I,V,Q,T)=a
    S=matrix(4,4)
    for j in range(4):
        for i in range(4): S[i,j]=Q[4*j+i]
    rT,rC,rCT,rTC,_,_,rBl,rBg,rBv=[mpf(v) for v in V[25:34]]
    TBl,TBg,YB,Tl,Tg,Yv,FC,mv,ma=[mpf(v) for v in V[37:46]]
    xi=[Q[24+12+k] for k in range(4)]  # variant 4
    L=matrix([[rBl+rT,-rT,-rTC,0],[-rT,rBg+rT,rTC,0],[-rCT,rCT,rC,0],[0,0,0,rBv]])
    JB=matrix([rBl*TBl,rBg*TBg,0,rBv*YB]); X0=matrix([Tl,Tg,-FC,Yv]); a0=JB-L*X0
    Rv=mpf(8.0) ; Rv=mpf(.47*955.0); Rv=mpf(1.47-1.0)*955; Ra=mpf(1.1-1.0)*mpf(1623.38)
    Yq=mv/(mv+ma); mg=mv+ma; RT=Rv*Tg; x=lambda Y:Y*Rv/(Y*Rv+(1-Y)*Ra)
    dmu=RT*(1-x(Yv))/(Yv*(1-Yv))
    def step(Y1):
        s=RT*(log(x(Y1))-log(x(Yq)))/(Y1-Yq) if Y1!=Yq else dmu
        t=[0,0,(1-Y1)/mg,1/mg]; A=S.copy()
        for j in range(4): A[2,j]=S[2,j]-dmu*S[3,j]+s*t[j]; A[3,j]=t[j]
        M=matrix(5,5); P=-L*A
        for i in range(4):
            for j in range(4): M[i,j]=P[i,j]
            M[i,4]=a0[i]
        G=mp.eye(4)-P
        v=lu_solve(G,a0); step.det=mp.det(G); return [v[i] for i in range(4)]
    def R(z):
        Y1=1/(1+exp(-z)); v=step(Y1); return ((1-Y1)*v[2]+v[3])/mg+Yq-Y1,v
    zs=[mpf(z) for z in range(-44,45,4)]; rs=[]; dm=[]; roots=[]
    for z in zs: rs.append(R(z)[0]); dm.append(step.det)
    for i in range(len(zs)-1):
        if rs[i]*rs[i+1]<0:
            a_,b_,fa,fb=zs[i],zs[i+1],rs[i],rs[i+1]
            for it in range(60):
                c=(a_*fb-b_*fa)/(fb-fa) if it%3 else (a_+b_)/2
                f,v=R(c)
                if fa*f<=0: b_,fb=c,f
                else: a_,fa=c,f
                if abs(b_-a_)<mpf(10)**-22 or f==0: break
            A=S.copy(); Y1=1/(1+exp(-c)); s1=RT*(log(x(Y1))-log(x(Yq)))/(Y1-Yq); t=[0,0,(1-Y1)/mg,1/mg]
            X=[X0[i]+sum(S[i,j]*v[j] for j in range(4)) for i in range(4)]
            X[2]+=-dmu*sum(S[3,j]*v[j] for j in range(4))+RT*(log(x(Y1))-log(x(Yq))); X[3]=Yq+Y1-Yq
            J=JB-L*matrix(X); idn=max(abs(v[k]-J[k])/(abs(v[k])+abs(JB[k])+mpf(10)**-40) for k in range(4))
            sc=T[4:8]; e=max(abs(v[k]-xi[k])/sc[k] for k in range(4)); Y1=1/(1+exp(-c))
            roots.append(f"Y1={mp.nstr(Y1,5)} mg1/mg0={mp.nstr(1+v[2]/mg,5)} err_vs_VCB={mp.nstr(e,4)} BE_identity={mp.nstr(idn,2)}")
    e2=max(abs(Q[20+k]-xi[k])/T[4+k] for k in range(4))
    return f"{n} grp{I[1]} ierrCB={I[5]} VF={T[10]:.3g} muC={V[26]*abs(V[6]):.2g} muBv={V[33]*abs(V[24]):.2g} Y0={V[42]:.2g} YB={V[39]:.2g} mgCB={mp.nstr(1+xi[2]/mg,5)} eR2={mp.nstr(e2,3)} | "+f'min det={mp.nstr(min(dm),3)} | '+(' ; '.join(roots) or 'no root')
D=sys.argv[1]
if __name__=='__main__':
    for st,w in (('E',[969,936,31577,18109,13054,3652,9937,542,46780,2266]),('D',[178,9615,12070,3911])):
        d=load(st,w)
        with ProcessPoolExecutor(6) as ex:
            for r in ex.map(run,d.items()): print(st,r,flush=True)
