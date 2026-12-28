from spall1d import *
print('mesh, w=20um: e | ref 2,1,.5 | E 2,1,.5')
for e in (5e4,9e4,1e5,1.4e5):
    print('%.1e'%e,*['%.1f'%run(e,'ref',dx=d)[0] for d in (2e-6,1e-6,.5e-6)],'|',*['%.1f'%run(e,'E',dx=d)[0] for d in (2e-6,1e-6,.5e-6)])
print('front width, e=9e4, dx=1um: w | ref | T | E')
for w in (3e-6,10e-6,20e-6,50e-6,100e-6): print('%.0f'%(w*1e6),*['%.1f'%run(9e4,m,w=w)[0] for m in ('ref','T','E')])
print('E multiplied by f, e=9e4:',*['f=%g %.1f'%(f,run(9e4,'E',fac=f)[0]) for f in (.25,.5,1,2,4)])
print('lognormal noise in E:',*['sd=%g %.1f'%(f,run(9e4,'E',noise=f)[0]) for f in (.3,.7,1.)])
print('wide rate range, dx=1um: e | ref | E')
for e in (2e4,5e5,1e6): print('%.0e'%e,*['%.1f'%run(e,m,H=(2.5e-3 if e<3e4 else 1e-3),w=5e-6)[0] for m in ('ref','E')])
