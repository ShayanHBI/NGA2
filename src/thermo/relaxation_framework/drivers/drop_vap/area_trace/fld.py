import numpy as np,glob,sys
for r in sys.argv[1:]:
    a=np.concatenate([np.fromfile(f).reshape(-1,11) for f in glob.glob(r+'/dump/f*.bin')]); print(r)
    for n in (0,1,2,5,10,20,30,40):
        b=a[a[:,0]==n]
        if len(b)==0: continue
        R=0; v=b[:,3]; mix=(v>.02)&(v<.98); R=b[mix,2].mean(); o='step %2d t %.3f us: p-p0 [Pa] mixed gas %.1f'%(n,b[0,1]*1e6,b[mix,5].mean()-1589.164)
        o+=' liq r<.8R %.1f |'%(b[(b[:,2]<.9*R)&(v>.999)][:,4].mean()-1589.164 if ((b[:,2]<.9*R)&(v>.999)).any() else np.nan)
        for x in (1.05,1.1,1.2,1.3):
            s=(abs(b[:,2]/R-x)<.012)&(v==0); o+=' r/R %.2f p %.1f u %.3f;'%(x,b[s,5].mean()-1589.164,b[s,10].mean()) if s.any() else ''
        print(o+' TL mixed %.3f'%(b[mix,6].mean()-700))
