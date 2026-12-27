import numpy as np, itertools, mpmath as mp
def sub(M,E): return [[M[i,j] for j in E] for i in E]
def ldet(a):
    n=len(a)
    if n==1: return a[0][0]
    return sum((-1)**j*a[0][j]*ldet([r[:j]+r[j+1:] for r in a[1:]]) for j in range(n))
mp.mp.dps=40
rng=np.random.default_rng(1); worst=0
def pm(M,k,n):
    return sum(ldet(sub(M,E)) if k>0 else 1 for E in itertools.combinations(range(n),k))
for it in range(300):
    S=mp.matrix(rng.normal(size=(4,4)).tolist())
    A,Ul,Ug,UC,Tl,sig=[mp.mpf(x) for x in 10**rng.uniform(-2,2,6)]; sig*=int(rng.choice([1,-1]))
    rBl,rBg,rBv=[mp.mpf(x) for x in 10**rng.uniform(-3,3,3)]
    D=Ul+Ug+Tl*UC*sig**2
    rT=A*Ul*(Ug+Tl*UC*sig**2)/D; rC=A*UC*(Ul+Ug)/D; rCT=A*Ul*UC*sig/D; rTC=Tl*rCT
    L=mp.matrix([[rBl+rT,-rT,-rTC,0],[-rT,rBg+rT,rTC,0],[-rCT,rCT,rC,0],[0,0,0,rBv]])
    g=[A*Ul*Ug/D,A*Tl*Ul*UC/D,A*Tl*Ug*UC/D,rBl,rBg,rBv]
    B=mp.matrix([[1,-1,0,0],[sig,-sig,-1,0],[0,0,-1,0],[1,0,0,0],[0,1,0,0],[0,0,0,1]])
    Dg=mp.diag([1,1,1/Tl,1]); P=B*S*Dg*B.T; M=S*L
    for k in range(1,5):
        Ek=sum(mp.fprod([g[e] for e in E])*ldet(sub(P,E)) for E in itertools.combinations(range(6),k))
        ref=pm(M,k,4); worst=max(worst,abs(Ek-ref)/abs(ref))
print("max rel err (mp 40 digits)",mp.nstr(worst,3))
