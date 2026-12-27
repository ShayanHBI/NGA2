# Errors of the four runs against the conventional and the EOS-density reference. Usage: errors.py <run dir>
import sys,numpy as np
run=sys.argv[1]
for c in ('evap','cond'):
    for nx in (64,128):
        n=f'{c}_nx{nx}'; d=np.loadtxt(f'{run}/monitor/{n}_interface',skiprows=2); t=d[:,1]
        ms=np.loadtxt(f'{run}/monitor/{n}_massstep',skiprows=2)
        x,xr,xc,m,mr,mc,p,ul,ulr=(d[:,k] for k in (2,3,4,5,6,7,8,9,10)); dr=xr[-1]-xr[0]; dc=xc[-1]-xc[0]
        print(f'== {n}: steps {len(t)-1}, failed {ms[-1,4]:g}, held {ms[-1,5]:g}, evap/cond mixed-cell count max {d[:,13].max():g}')
        print('  displacement end [%% of displ.]: EOS %+.2f conv %+.2f | max|.| EOS %.2f'%(100*(x-xr)[-1]/dr,100*(x-xc)[-1]/dc,100*np.abs(x-xr).max()/abs(dr)))
        print('  mass end [%%]: EOS %+.2f conv %+.2f'%(100*(m[-1]/mr[-1]-1),100*(m[-1]/mc[-1]-1)))
        w=(t[-1]-t[0])/12; q=[]
        for k in range(12):
            a,b=np.searchsorted(t,[t[0]+k*w,t[0]+(k+1)*w-1e-12]); b=min(b,len(t)-1); q.append([(m[b]-m[a])/(mr[b]-mr[a])-1,(m[b]-m[a])/(mc[b]-mc[a])-1])
        q=100*np.array(q); print('  flux over 12 windows, error to EOS [%]:',' '.join('%+.2f'%v for v in q[:,0]),'| mean conv %+.2f'%q[:,1].mean())
        print('  p_I-p max %.0f Pa | min Y_v over all cells and steps %.3e, final %.3e | max y-spread of VF %.1e at t=%.3e'%(np.abs(p-1e5).max(),d[:,14].min(),d[-1,14],d[:,16].max(),t[d[:,16].argmax()]))
        two=np.where(d[:,13]>1)[0]; seg=np.split(two,np.where(np.diff(two)>1)[0]+1) if len(two) else []
        print('  steps with >1 mixed cell per row:',[(int(s[0]),int(s[-1])) for s in seg if len(s)>20][:8],'total',len(two))
        for k in (1,2,3):
            a=np.loadtxt(f'{run}/profiles/{n}_{k}.txt'); g=a[:,2]<1-1e-9; b=a[g]; dT=37.256 if c=='evap' else 26.29; dY=.4 if c=='evap' else .3
            pure=b[:,2]==0
            f=lambda e:(100*np.sqrt((e[pure]**2).mean()),100*np.abs(e[pure]).max(),)
            s='  profile %d: '%k
            for lab,iT,iY in (('EOS',8,9),('conv',10,11)):
                s+=lab+' T rms %.2f max %.2f, Y rms %.2f max %.2f | '%(*f((b[:,3]-b[:,iT])/dT),*f((b[:,4]-b[:,iY])/dY))
            mx=b[~pure]; s+='interf cell(s) VF '+' '.join('%.3f dT %+.2f dY %+.2f;'%(r[2],100*(r[3]-r[8])/dT,100*(r[4]-r[9])/dY) for r in mx)
            print(s,'min Yv %.2e'%b[:,4].min())
