import numpy as np,glob
rows=[]
for f in ['v1_cases.txt']+['v1_cases_cfg4_b%d.txt'%b for b in (1,2,3)]:
    for l in open(f):
        if l.startswith('#') or 'failed' in l or not l.strip(): continue
        t=l.split(); rows.append([int(x) for x in t[:7]]+[float(x) for x in t[7:14]]+[int(t[14]),int(t[15]),float(t[16]),int(t[17])]+[float(x) for x in t[18:21]])
# 0ib 1ip 2is 3sg 4cfg 5ir 6ierr 7eF 8ex 9eabs 10rd 11dS 12dSref 13cons 14n2 15n3 16dpg 17flg 18.. cons
R=np.array(rows); ok=R[:,6]==0
print('rows',len(R),'failed',(~ok).sum(),'completed',ok.sum())
F=R[~ok]; print('failed by cfg',{c:int((F[:,4]==c).sum()) for c in (1,2,3,4)},'sg',set(F[:,3]),'is',set(F[:,2]),'ir',set(F[:,5]))
print('dS<0',R[ok&(R[:,11]<0)][:,:7].astype(int).tolist())
print('cons max mass,air,energy',R[ok][:,18:21].max(0),'states dS min ratio')
z=['1e-3','1e-2','1e-1','0.5','1']; nm={1:'all finite',2:'I=M',3:'I=MT',4:'sep'}
def tex(x):
    e=int(np.floor(np.log10(x)+1e-12)); m=x/10.**e
    s='%.1f'%m
    if s=='10.0': s='1.0'; e+=1
    return (('$%s$'%('%.2f'%x if x<1 else '%.1f'%x)) if e>=-1 else '$%s\\times10^{%d}$'%(s,e))
flag=lambda k:(k[17]==0)
for c in (1,2,3,4):
    for s in range(1,6):
        out=[]
        for ir in range(1,8):
            m=ok&(R[:,4]==c)&(R[:,2]==s)&(R[:,5]==ir); g=R[m]
            g2=g[g[:,17]==0]
            v=g2[:,8].max() if len(g2) else np.nan; n=g[:,15].max()
            r=g[g[:,12]!=0]; q=(r[:,11]/r[:,12]); 
            out.append((v,int(n),len(g),q.min(),q.max()))
        print(nm[c],z[s-1],' & '.join('%s (%s)'%(tex(o[0]),'$>$64' if o[1]>64 else o[1]) if o[0]==o[0] and o[0]>0 else 'nan' for o in out[2:]))
        print('      n',[o[2] for o in out],'S ratio min',['%.3f'%o[3] for o in out],'max',['%.4f'%o[4] for o in out])
