"""Exact layer around the front of a sphere on the 10-cell mesh, Re 1000, Sc 0.6. Front point: Homann, u=a s with a=3U/D (potential flow). Away from it: local thickness from the Leveque-type integral
for u_e=1.5 U sin(th) scaled to the exact front value: 1/ell(th) = C*sqrt(u_e) r / (int sqrt(u_e*r)... ) evaluated with Merk's local similarity through the ratio below. Same cell-selection and gas-volume weights as vel.py."""
import sys, numpy as np
sys.path.insert(0,"/Users/shayanhbi/Repositories/NGA2/src/thermo/relaxation_framework/drivers/profile_shape")
from prof import exact
x,I,g=exact("axisym",0.6); th=np.gradient(I,x,edge_order=2); g1=exact("axisym",1.0)[2]
print("check Homann Pr=1 slope %.4f (literature 0.762)"%g1)
for a in (3.0,2.6,2.2):
    e0=1/(g*np.sqrt(a*1000))                      # ell/D at the front point
    # thickness growth of the layer: thin layer in u=u_e(th), Leveque scaling delta^2 ~ int u_e^.5... use planar-shear free form: ell^2 = 2/(u r^2) int u r^2 ds normalised to e0
    t=np.linspace(1e-4,np.pi/2,4000); f=np.sin(t)**3; J=np.concatenate([[0],np.cumsum(.5*(f[1:]+f[:-1])*np.diff(t))]); el=np.sqrt(4*J/np.sin(t)**4); el[:3]=el[3]; el*=e0/el[3]
    dx=0.1; n=12; s=(np.arange(n)+.5)/n*dx; acc={}
    for ox in (0,.025,.05,.075):
        for i in range(-7,1):
            for j in range(7):
                for k in range(7):
                    X,Y,Z=np.meshgrid(i*dx+ox+s,j*dx+s,k*dx+s,indexing="ij"); r=np.sqrt(X**2+Y**2+Z**2); xc=np.array([i*dx+ox+dx/2,(j+.5)*dx,(k+.5)*dx]); tc=np.degrees(np.arccos(-xc[0]/np.linalg.norm(xc))); b=int(tc//30)
                    if b>1: continue
                    G=r>.5; fr=G.mean()
                    if fr<=1e-3: continue
                    lay="I" if fr<1 else ("L1" if np.linalg.norm(xc)<.5+1.2*dx else None)
                    if lay is None: continue
                    L=np.interp(np.arccos(np.clip(-X/r,-1,1)),t,el); z=np.maximum(r-.5,0)/L; T=np.where(z<x[-1],np.interp(z,x,th),1.0); A=acc.setdefault((lay,b),[0,0]); A[0]+=fr; A[1]+=((1-T)*G).mean()
    print("a=%.1f U/D: 1/ell front %.2f per dx | Yv/Ys exact: interfacial 0-30 %.3f, 30-60 %.3f; first gas 0-30 %.3f, 30-60 %.3f"%(a,.1/e0,*[acc[k][1]/acc[k][0] for k in (("I",0),("I",1),("L1",0),("L1",1))]))
