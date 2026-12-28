import sys,glob,numpy as np
th=np.loadtxt(glob.glob(sys.argv[1]+'/monitor/*_theta.txt')[0]); l=th[th[:,0]==th[:,0].max()]
qa,qp=l[:,4],l[:,5]
np.set_printoptions(precision=3,linewidth=220)
if sys.argv[2]=='hybrid':
    print('qact',qa); print('qpre',qp); print('ratio',np.where(qp!=0,qa/np.where(qp!=0,qp,1),np.nan))
else:
    z=qp==0; print('max|qact| where qpre=0',np.abs(qa[z]).max(),'nbins',z.sum())
    print('bins qpre!=0',np.where(~z)[0]+1); print('qact/qpre',qa[~z]/qp[~z])
