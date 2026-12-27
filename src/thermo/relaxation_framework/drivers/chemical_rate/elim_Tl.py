import sympy as sp
Ul,Ug,Uc,ds,Tl,Tg,Lam=sp.symbols('U_l U_g U_C Delta_s T_l T_g Lambda',positive=True)
FT,FC,th=sp.symbols('F_T F_C theta')
def block(Lam):
    q=Ul*(FT-th); m=Uc*(FC+ds*th)
    s=sp.solve(sp.Eq(q,Ug*th+Lam*m),th)[0]
    Q=sp.expand(q.subs(th,s)); Md=sp.expand(m.subs(th,s))
    return sp.Matrix([[sp.diff(Q,FT),sp.diff(Q,FC)],[sp.diff(Md,FT),sp.diff(Md,FC)]]).applyfunc(sp.factor)
C=sp.diag(1/(Tl*Tg),1/Tg)
for name,L in [('Lambda=T_g*ds',Tg*ds),('Lambda=T_l*ds',Tl*ds)]:
    R=block(L); CR=(C*R).applyfunc(sp.simplify)
    print(name,' CR asym:',sp.simplify(CR[0,1]-CR[1,0]),'  det(CR) =',sp.factor(CR.det()))
R=block(Tl*ds); print('R (Lambda=T_l ds):'); sp.pprint(R)
# T_g variant: symmetric-part determinant can go negative?
R=block(Tg*ds); CR=C*R; Sym=(CR+CR.T)/2
f=sp.lambdify((Ul,Ug,Uc,ds,Tl,Tg),Sym.det())
import random; random.seed(1); neg=0
for i in range(20000):
    v=(10**random.uniform(1,4),10**random.uniform(0,3),10**random.uniform(-9,-3),random.uniform(1e3,1e4),random.uniform(280,400),random.uniform(280,400))
    neg+= f(*v)<0
print('T_g variant: random states with indefinite symmetric part:',neg,'/ 20000')
