import yt,numpy as np,glob
yt.set_log_level('error')
for c in('Re1000_cpd10_mod_cfm','Re1000_cpd25_mod_cf'):
    fs=sorted(glob.glob(f'amrviz/{c}/plt*'))
    for f in (fs[::3]+[fs[-1]])[:6]:
        ds=yt.load(f); a=ds.all_data(); g=lambda n:np.array(a['boxlib',n]); V=g('VF'); m=V>1e-6; w=V*np.array(a['index','dx'])**3
        x,y,z=(np.array(a['index',k])/1e-3 for k in 'xyz'); b=m&(V>.5); W=w[m]/w[m].sum()
        print(c,'t %.2e vol/V0 %.4f x VF>.5 [%.2f %.2f] ymax %.2f | mean liquid u %.3f v %.3f, max|u_liq| %.2f, axis-cell VF(y~0) x>1: %d cells'%(float(ds.current_time),4*w.sum()/(np.pi/6*1e-9),x[b].min(),x[b].max(),y[b].max(),(W*g('U')[m]).sum(),(W*g('V')[m]).sum(),abs(g('U')[b]).max(),(b&(x>1)).sum()))
