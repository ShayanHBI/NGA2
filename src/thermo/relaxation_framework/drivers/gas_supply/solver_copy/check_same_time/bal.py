"""Vapor balance of the interfacial cells from the dump, per angle. All in kg/m^3 per step (cell volume divided out)."""
import sys,glob,numpy as np
for d in sys.argv[1:]:
    a=np.vstack([np.loadtxt(f) for f in glob.glob(d+"/bal_*.txt") if __import__("os").path.getsize(f)>0]); a=a[a[:,0]==a[:,0].max()]
    c=dict(cls=a[:,4],st=a[:,5],x=a[:,6:9],VF=a[:,9],m0=a[:,10],m1=a[:,11],q0=a[:,12],q1=a[:,13],DY=a[:,14],YI=a[:,15],RA=a[:,16:20],Yu=a[:,21],W=a[:,22],QY=a[:,23],IV=a[:,24],HU=a[:,26],M=a[:,27:33],dM=a[:,33:39],Y=a[:,39:45],MS=a[:,45:51])
    th=np.degrees(np.arccos(-c["x"][:,0]/np.linalg.norm(c["x"],axis=1))); I=(c["cls"]==2)&(c["VF"]<1-1e-6)&(c["m0"]>0)
    dt=5e-8; ev=c["RA"][:,2]*c["RA"][:,3]*(c["YI"]-c["Yu"])*dt
    print("==",d,"steps",len(np.unique(a[:,0])),"cells",I.sum())
    for lo,hi in ((0,30),(30,60),(60,90),(90,120),(120,180)):
        m=I&(th>=lo)&(th<hi); M=c["M"][m]; Y=c["Y"][m]; S=c["RA"][m,3]; YI=c["YI"][m]
        inn=np.minimum(M,0); out=np.maximum(M,0)
        # deficit form: supply = sum_in |M| (YI-Yf) - sum_out M (YI-Yf)
        dY=(YI[:,None]-Y); f=lambda q:q.sum()/ev[m].sum()
        ms=c["M"][m]-c["dM"][m]
        print("%3d-%3d n %3d | evap %.3e, share %.2f, h=ev/(S dY dt) %.3f, HU %.2f, 1/ell %.2f | Yu/YI gas-wt %.3f, W %.2f | M_in/evap %.1f, Y_in/YI %.3f, Y_out/YI %.3f, net conv out(model)/evap %.2f, solver %.2f | end-value cells %d | gas mass change %.2f"%(lo,hi,m.sum(),ev[m].sum(),ev[m].sum()/ev[I].sum(),ev[m].sum()/(S*(YI-c["Yu"][m])).sum()/dt,c["HU"][m].mean(),c["IV"][m].mean(),(c["m0"][m]*c["Yu"][m]).sum()/(c["m0"][m]*YI).sum(),c["W"][m].mean(),-inn.sum()/ev[m].sum()*YI.mean(),(inn*Y).sum()/inn.sum()/YI.mean(),(out*Y).sum()/out.sum()/YI.mean(),f(M*Y),f(c["MS"][m]),(c["st"][m]==2).sum(),(c["m1"][m]-c["m0"][m]).sum()/c["m0"][m].sum()))
