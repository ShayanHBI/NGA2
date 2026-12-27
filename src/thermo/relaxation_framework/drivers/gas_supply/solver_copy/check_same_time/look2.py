import glob,numpy as np,os,re,sys
rd=lambda f:np.array([[float(re.sub(r'(\d)([+-]\d{3})$',r'\1e\2',w)) for w in l.split()] for l in open(f) if 'BAD' not in l])
d=sys.argv[1]; c0=tuple(int(x) for x in sys.argv[2].split(",")); nbr=len(sys.argv)>3
L=lambda k:{q:np.vstack([rd(f) for f in glob.glob(f"{d}/{k}{q}_*.txt") if os.path.getsize(f)>0]) for q in range(3)}
st=L("st"); su=L("sup"); order=sorted(range(3),key=lambda q:st[q][:,0].max()); np.set_printoptions(linewidth=260,precision=4)
off=[(0,0,0)]+([(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)] if nbr else [])
for o in off:
    c=tuple(a+b for a,b in zip(c0,o)); c=tuple(abs(x) for x in c); print("CELL",c)
    for q in order:
        r=st[q][(st[q][:,1:4].astype(int)==c).all(1)]; r2=su[q][(su[q][:,1:4].astype(int)==c).all(1)]
        for it,p in enumerate(r):
            print("  t %.6e it%d cls %d flg %d VF %.3e"%(p[0],it+1,p[4],p[5],p[6]),"Qold",p[7:12],"Q flow",p[12:17],"-DE %.4e -DY %.3e | TG %.2f PG %.4e Y %.4f"%(-p[17],-p[18],*p[19:22]),"RA",p[22:26],"TI %.1f"%p[26])
            m=r2[np.isclose(r2[:,0],p[0],rtol=1e-9)]
            if o==(0,0,0) and it<len(m):
                z=m[it]; print("      st%d Yd %.4f Td %.2f Y0 %.4f T0 %.2f"%(z[5],*z[13:17]),"\n      M ",z[18:24],"\n      dM",z[24:30],"\n      Yf",z[30:36],"\n      Tf",z[36:42],"\n      rT",z[42:48],"\n      mod",z[48:54])
