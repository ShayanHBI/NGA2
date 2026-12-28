import sys,glob,numpy as np
d=sys.argv[1]; rho=1.008008; pG1=101325.0; U=50.0
th=np.loadtxt(glob.glob(d+'/monitor/*_theta.txt')[0])
t=th[:,0]; last=th[t==t.max()]
print('t_last',t.max(),'nrows',len(th),'NaN',np.isnan(th).any())
print('sumA',last[:,3].sum(),'pi D',np.pi*1e-3)
for k in (1,18):
    r=last[k-1]; thc=r[2]; exp=pG1+0.5*rho*U**2*(1-4*np.sin(np.radians(thc))**2)
    print('bin',k,'theta',thc,'PG',r[8],'exp',exp,'rel',(r[8]-exp)/exp,'TL',r[6],'TG',r[7],'qact',r[4],'qpre',r[5],'n',r[9])
print('q_act per bin (last):',np.array2string(last[:,4],precision=3,max_line_width=200))
print('q_pre per bin (last):',np.array2string(last[:,5],precision=3,max_line_width=200))
tot=0;n=0;R=[];
for f in sorted(glob.glob(d+'/monitor/*cutcells*')):
    a=np.loadtxt(f,ndmin=2)
    if a.size==0: continue
    n+=len(a); tot+=(a[:,4]*a[:,2]**2).sum(); R.append(a[:,18])
R=np.concatenate(R)
print('cells',n,'sumSDdxdy',tot,'piD',np.pi*1e-3)
print('R_T min/med/max',R.min(),np.median(R),R.max(),'NaN',np.isnan(R).any())
