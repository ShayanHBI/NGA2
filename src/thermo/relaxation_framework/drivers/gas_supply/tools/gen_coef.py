# Coefficients of psi(x)=int_0^x exp(-C t^3) and J(x)=int_0^x t exp(-C t^3) on [1,3.75], local t in [-1,1]
import mpmath as mp
mp.mp.dps=40
C=mp.gamma(mp.mpf(4)/3)**3
A,W,NI,NC=1.0,0.25,11,14
psi=lambda x: mp.gammainc(mp.mpf(1)/3,0,C*x**3,regularized=True)
J=lambda x: mp.gamma(mp.mpf(2)/3)/(3*C**(mp.mpf(2)/3))*mp.gammainc(mp.mpf(2)/3,0,C*x**3,regularized=True)
def table(f):
    out=[]; worst=0
    for i in range(NI):
        xc=mp.mpf(A)+(i+mp.mpf(0.5))*W
        c=mp.chebyfit(lambda t: f(xc+t*W/2),[-1,1],NC)   # highest degree first
        cd=[float(v) for v in c][::-1]
        for k in range(41):
            t=-1+k/20.0
            s=0.0
            for v in cd[::-1]: s=s*t+v
            worst=max(worst,abs(s-f(xc+mp.mpf(t)*W/2))/f(xc+mp.mpf(t)*W/2))
        out.append(cd)
    return out,float(worst)
def block(name,tab):
    L=["   real(WP), dimension(0:%d,0:%d), parameter :: %s=reshape([ &"%(NC-1,NI-1,name)]
    flat=[v for c in tab for v in c]
    for i in range(0,len(flat),5):
        end=", &" if i+5<len(flat) else "],[%d,%d])"%(NC,NI)
        L.append("      "+",".join("%.17e_WP"%v for v in flat[i:i+5])+end)
    return "\n".join(L)
p,wp=table(psi); j,wj=table(J)
print("! max relative error psi %.1e, J %.1e"%(wp,wj))
open("coef.inc","w").write(block("gs_cpsi",p)+"\n"+block("gs_cj",j)+"\n")
print("C=%s"%mp.nstr(C,36)); print("J_inf=%s"%mp.nstr(mp.gamma(mp.mpf(2)/3)/(3*C**(mp.mpf(2)/3)),36))
# series on [0,1]: psi=x*S0(y), J=x^2*S1(y), Ipsi=x^2*S2(y), K2=x^3*S3(y), y=-C x^3
NS=16
def sblock(name,den):
    v=[float(1/(mp.factorial(k)*den(k))) for k in range(NS)]
    L=["   real(WP), dimension(0:%d), parameter :: %s=[ &"%(NS-1,name)]
    for i in range(0,NS,4):
        L.append("      "+",".join("%.17e_WP"%x for x in v[i:i+4])+(", &" if i+4<NS else "]"))
    return "\n".join(L)
open("coef.inc","a").write("\n".join([sblock("gs_s0",lambda k:3*k+1),sblock("gs_s2",lambda k:(3*k+1)*(3*k+2)),sblock("gs_s3",lambda k:(3*k+1)*(3*k+3))])+"\n")
