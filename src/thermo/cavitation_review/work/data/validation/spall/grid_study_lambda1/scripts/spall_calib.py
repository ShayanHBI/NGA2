# Calibrate spall_stag pulse velocity u0 and length L so that the simulated peak W0 (linear extrapolation of the
# unloading to arrival) and the unloading slope dW/dt=2*c0*rate match Bogach & Utkin 2000 Table 1 (4 um, short runs)
import sys, os, re, subprocess, json, numpy as np
ROOT=os.path.dirname(os.path.abspath(__file__))+'/../spallke'
TEMPLATE=ROOT+'/a2_dx4/input_test'
EXE=ROOT+'/nga2.dp.gnu.opt.mpi.exe'
C0=1500.0
TESTS={'2':(413.0,9e4),'3':(403.0,5e4),'5':(200.0,5e4),'6':(542.0,1.4e5),'7':(574.0,1e5)}

FRONT=0.05e-3
def geometry(L,dx):
    # water left of the free surface holds the pulse, the front gap FRONT and 0.5 mm, then 2 mm of air; nx divisible by 8
    # free surface and pulse front on faces of every grid down to 0.5 um (multiples of 4 um)
    xfs=np.ceil((L+FRONT+0.5e-3)/4e-6)*4e-6; Ld=xfs+2.0e-3
    nx=int(np.ceil(Ld/dx/8.0))*8
    return xfs,nx*dx,nx

def write_input(path,u0,L,dx,tmax,label,nout=5e-8):
    s=open(TEMPLATE).read()
    xfs,Ld,nx=geometry(L,dx)
    rep={'Base nx':'%d'%nx,'Domain length':'%.6e'%Ld,'Free surface location':'%.6e'%xfs,'Pulse front location':'%.6e'%(xfs-FRONT),
         'Pulse velocity':'%.6f'%u0,'Pulse length':'%.6e'%L,'Max time':'%.3e'%tmax,'Output period':'%.3e'%nout,'Run label':label}
    for k,v in rep.items():
        s,n=re.subn(r'(?m)^(%s\s*:).*$'%re.escape(k),r'\g<1> '+v,s)
        assert n==1,k
    open(path,'w').write(s)
    return xfs

def analyze(d,win=10e-9):
    a=np.loadtxt(d+'/monitor/surface',skiprows=2); t0,W0r=a[:,1],a[:,3]
    # resample at 1 ns and smooth over win: the surface velocity jumps while the surface crosses cells
    t=np.arange(t0[0],t0[-1],1e-9); Wr=np.interp(t,t0,W0r); n=int(round(win/1e-9))
    W=np.convolve(Wr,np.ones(n)/n,mode='same')
    ta=t[np.argmax(Wr>0.5*np.nanmax(Wr))]
    m=(t>=ta)&(t<ta+60e-9); tp=t[m][np.argmax(W[m])]
    run=np.inf; jm=None; rise=False
    for j in np.where(t>tp)[0]:
        if W[j]<run: run=W[j]; jm=j
        if W[j]>run+5.0: rise=True; break
    tm=t[jm]
    # raw minimum near the smoothed one, unloading slope between the peak and 60% of the way to the minimum
    mm=(t0>tm-15e-9)&(t0<tm+15e-9); Wm=float(W0r[mm].min()) if mm.any() else float(W[jm])
    fit=(t>tp+10e-9)&(t<tp+10e-9+0.6*(tm-tp-10e-9))
    p=np.polyfit(t[fit],W[fit],1)
    return dict(ta=ta,tp=tp,W0=float(np.polyval(p,ta)),Wpk=float(W[m].max()),slope=float(p[0]),Wm=Wm,Wms=float(W[jm]),tm=float(tm),rise=rise)

def run(d,np_=4):
    subprocess.run('mpiexec -n %d %s -i input_test > run.log 2>&1'%(np_,EXE),shell=True,cwd=d)

if __name__=='__main__':
    test=sys.argv[1]; W0t,rate=TESTS[test]; slt=-2*C0*rate
    u0=W0t/2.0*206.5/205.25   # test-2 ratio W0/u0=1.988 from the 4 um run
    L=W0t/(2*rate)            # c0*T with T=W0/(2 c0 rate)
    tmax=float(sys.argv[2]) if len(sys.argv)>2 else 4e-7
    hist=[]
    for it in range(4):
        d=ROOT+'/cal_t%s_%d'%(test,it); os.makedirs(d,exist_ok=True)
        write_input(d+'/input_test',u0,L,4e-6,tmax,'cal_t%s_%d'%(test,it),nout=1.0)
        run(d); r=analyze(d)
        r.update(u0=u0,L=L); hist.append(r)
        print('test %s it %d: u0 %.3f L %.4e | W0 %.2f (target %.1f) slope %.1f m/s/us (target %.1f) | Wm %.2f at %.0f ns rise %s'%(
            test,it,u0,L,r['W0'],W0t,r['slope']*1e-6,slt*1e-6,r['Wm'],r['tm']*1e9,r['rise']),flush=True)
        if abs(r['W0']/W0t-1)<1e-3 and abs(r['slope']/slt-1)<5e-3: break
        u0*=W0t/r['W0']; L*=r['slope']/slt
    json.dump(hist,open(ROOT+'/cal_t%s.json'%test,'w'),indent=1)
