# Run with the fix against the run without it, common steps
import numpy as np,sys,glob
C='Re'+sys.argv[2]+'_cpd10_mod_cfm_'; N='run'+sys.argv[2]+'/monitor/'+C; R=sys.argv[1]+'/'+C
ld=lambda f:np.genfromtxt(f,skip_header=2,invalid_raise=False)
def two(k,c=0):
    a,b=ld(N+k),ld(R+k); n=int(min(a[-1,c],b[-1,c])); return a[a[:,c]<=n],b[b[:,c]<=n]
a,b=two('simulation'); print('last common step',int(a[-1,0]))
# columns: 14 PGmin 16 TGmin 17 TGmax 20 Yvmax
for nm,x in(('fix',a),('ref',b)):
    cold=x[:,17]<300
    print(f'{nm}: T_g min {x[:,17].min():.1f} (step {int(x[x[:,17].argmin(),0])}) p_g min {x[:,15].min():.4g} (step {int(x[x[:,15].argmin(),0])}) Y_v max {x[:,21].max():.4f} (step {int(x[x[:,21].argmax(),0])}) Y_v min {x[:,20].min():.2e} T_g max {x[:,18].max():.1f}; steps T_g<300: {cold.sum()}',[int(s) for s in x[cold,0]])
    print('   lowest T_g min:',[(int(s),round(t,1)) for s,t in sorted(zip(x[:,0],x[:,17]),key=lambda q:q[1])[:8]])
a,b=two('heatstep',1)
for nm,x in(('fix',a),('ref',b)): print(nm,'failed heat-step cells',int(x[:,6].sum()),'at',[(int(q[1]),int(q[6])) for q in x if q[6]>0])
a,b=two('supply',1)
for nm,x in(('fix',a),('ref',b)):
    print(f'{nm} supply: max|dVapor|/sum|dVapor| {np.max(np.abs(x[:,13])/np.maximum(x[:,15],1e-300)):.2e}  max|dEnergy|/sum|dEnergy| {np.max(np.abs(x[:,14])/np.maximum(x[:,16],1e-300)):.2e}  unconverged {int(x[:,9].sum())}  T out {int(x[:,27].sum())} max {x[:,28].max():.1f}  Y out {int(x[:,25].sum())} max {x[:,26].max():.2e} Tg min I {x[x[:,2]>0,42].min():.1f}  end other mean {x[:,51].mean():.1f}')
a,b=two('conservation')
for c,nm in((3,'liquid mass'),(4,'gas mass'),(5,'vapor'),(7,'gas energy'),(8,'total energy'),(9,'energy drift')):
    print(f'{nm}: end fix {a[-1,c]:.6e} ref {b[-1,c]:.6e} rel {a[-1,c]/b[-1,c]-1:+.2e}  max rel {np.max(np.abs(a[:,c]-b[:,c]))/np.max(np.abs(b[:,c])):.2e}')
a,b=two('massstep',1); print('massstep col3 end fix/ref',a[-1,3],b[-1,3],a[-1,3]/b[-1,3]-1)
