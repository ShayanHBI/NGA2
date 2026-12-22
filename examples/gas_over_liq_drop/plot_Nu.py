# Nu.pdf: advisor's Fig. 2a (drop in still gas) and Figs. 2b + 3d (drop in a stream) with the NGA2 coupled-step (cf) runs
import os,csv,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator,NullFormatter
here=os.path.dirname(os.path.abspath(__file__)); ov=here+'/overlay/'; mon=here+'/monitor/'
plt.style.use(ov+'advisor.mplstyle')
# Advisor's colors (darker = finer mesh), symbols and marker sizes, read from his note's vector figure
blue={'10':'#a9cdf5','25':'#4a94ea','50':'#0050b8','100':'#001a4d'}
orng={'10':'#f9b48f','25':'#f4692a','50':'#a33100','100':'#3a1000'}  # his instantaneous colors, used for NGA2; 100 is ours, at blue 100's lightness
gray={'10':'#c4c4c4','25':'#8c8c8c','50':'#4d4d4d','100':'#111111'}
mk={'10':'o','25':'s','50':'^','100':'D'}
ms={'10':6.6,'25':5.4,'50':5.8,'100':4.0}
filled=dict(mec='white',mew=0.5,ls='none')
opn=lambda k:dict(marker=mk[k],ms=ms[k]+1.0,mfc='none',mec=orng[k],mew=1.0,ls='none',zorder=6)
Pr,Tinf=0.7,303.15
exact=lambda t:2.0+1.0/np.sqrt(np.pi*t)
rm=lambda r:2.0+0.6*np.sqrt(r)*Pr**(1.0/3.0)
wh=lambda r:2.0+(0.4*np.sqrt(r)+0.06*r**(2.0/3.0))*Pr**0.4
fig,ax=plt.subplots(1,2,figsize=(6.5,2.6))
# (a) Drop in still gas: his curves by mesh, NGA2 cf run (Nu referenced to the monitor's Ts)
t=np.logspace(-3,np.log10(3.0),300)
ax[0].plot(t,exact(t),color='k',ls=(0,(1,1.65)),lw=1.5,zorder=5)
adv={}
for r in csv.DictReader(open(ov+'advisor_fig2a.csv')): adv.setdefault(r['cpd'],[]).append((float(r['tstar']),float(r['Nu'])))
for k in ['10','25','50','100']:
    v=np.array(adv[k]); ax[0].plot(v[:,0],v[:,1],color=blue[k],lw=1.3)
for k in [k for k in ['10','25','50','100'] if os.path.exists(mon+'Re0_cpd%s_res_cf_nusselt'%k)]:
    d=np.loadtxt(mon+'Re0_cpd%s_res_cf_nusselt'%k,skiprows=2); m=(d[:,10]>0)&(d[:,17]>0); ts,nu=d[m,10],d[m,17]
    ax[0].plot(ts,nu,color=orng[k],lw=1.3,zorder=4)
ax[0].text(0.95,0.80,'exact (dotted)',transform=ax[0].transAxes,ha='right',color='k')
ax[0].text(0.95,0.68,'resolved flux',transform=ax[0].transAxes,ha='right',color='k')
ax[0].set(xscale='log',xlim=(1e-3,3.0),ylim=(0,20),xlabel=r'$\alpha_g\,t/D^2$',ylabel='Nu')
ax[0].set_title('(a) Drop in still gas')
# (b) Drop in a stream: layer resolved (his Fig. 2b) and modeled flux (his Fig. 3d, axisymmetric), NGA2 3D cf net Nu
r=np.logspace(np.log10(6.0),np.log10(2.2e5),300)
ax[1].plot(r,rm(r),color='k',lw=1.0)
ax[1].plot(r,wh(r),color='k',ls='--',lw=1.0)
for q in csv.DictReader(open(ov+'advisor_fig2b.csv')):
    k=q['cpd']
    if q['method']=='res': ax[1].plot(float(q['Re']),float(q['Nu']),marker=mk[k],ms=ms[k],color=blue[k],zorder=4,**filled)
for q in csv.DictReader(open(ov+'advisor_fig3d.csv')):
    k=q['cpd']
    if q['geom']=='axi': ax[1].plot(float(q['Re']),float(q['Nu']),marker=mk[k],ms=ms[k],color=blue[k],zorder=4,**filled)
def net(fh,fi,t0=1.6e-4,t1=2.0e-4):
    # net Nu: heated-run heat less the isothermal-companion heat at the same step, averaged over t0-t1
    a=np.loadtxt(fh,skiprows=2); b=np.loadtxt(fi,skiprows=2)
    n=min(len(a),len(b)); assert (a[:n,0]==b[:n,0]).all()
    a,b=a[:n],b[:n]; m=(a[:,1]>=t0)&(a[:,1]<=t1)&(a[:,11]!=0)
    return np.mean(a[m,13]*(1.0-b[m,11]/a[m,11]))
for k in [k for k in ['10','25','50','100'] if os.path.exists(mon+'Re1000_cpd%s_mod_cf_iso_nusselt'%k)]:
    nu_cf=net(mon+'Re1000_cpd%s_mod_cf_nusselt'%k,mon+'Re1000_cpd%s_mod_cf_iso_nusselt'%k)
    ax[1].plot(1e3,nu_cf,**opn(k))
    print('NGA2 Re 1000 cpd %s cf: net Nu %.2f (t 1.6-2.0e-4 s)'%(k,nu_cf))
# Re 100, resolved flux: no isothermal companion, so the raw exchange Nu averaged over t0-t1
for k in [k for k in ['10','25','50','100'] if os.path.exists(mon+'Re100_cpd%s_res_cf_nusselt'%k)]:
    d=np.loadtxt(mon+'Re100_cpd%s_res_cf_nusselt'%k,skiprows=2)
    m=(d[:,1]>=1.6e-4)&(d[:,1]<=2.0e-4)&(d[:,11]!=0)
    nu_cf=np.mean(d[m,13])
    ax[1].plot(1e2,nu_cf,**opn(k))
    print('NGA2 Re 100 cpd %s cf: Nu %.2f (t 1.6-2.0e-4 s)'%(k,nu_cf))
# layer resolved (left) and modeled flux (right)
ax[1].axvline(np.sqrt(1e2*1e3),color='0.6',lw=0.8,zorder=0)
ax[1].text(0.35,0.86,'resolved flux',transform=ax[1].transAxes,ha='right',color='k')
ax[1].text(0.405,0.86,'modeled flux',transform=ax[1].transAxes,ha='left',color='k')
ax[1].set(xscale='log',yscale='log',xlim=(6.0,2.2e5),ylim=(2.6,300),xlabel='Re',ylabel='Nu')
ax[1].yaxis.set_major_locator(FixedLocator([3,10,30,100,300])); ax[1].yaxis.set_minor_formatter(NullFormatter())
ax[1].set_yticklabels(['3','10','30','100','300'])
ax[1].set_title('(b) Drop in a stream')
# legend above the panels, filled row by row: lines and codes, then meshes
h=[Line2D([],[],color='k',lw=1.0),Line2D([],[],color='k',ls='--',lw=1.0),
   Line2D([],[],color=blue['25'],lw=1.3,marker='o',ms=6.6,mec='white',mew=0.5),Line2D([],[],color=orng['25'],lw=1.3,marker='o',ms=7.6,mfc='white',mec=orng['25'],mew=1.0)]
h+=[Line2D([],[],marker=mk[k],ms=ms[k],color=gray[k],**filled) for k in ['10','25','50','100']]
lb=['Ranz--Marshall','Whitaker','TORRENS','NGA2']+[r'$D/\Delta x=%s$'%k for k in ['10','25','50','100']]
o=[0,4,1,5,2,6,3,7]
fig.tight_layout(rect=(0,0,1,0.82),w_pad=2.0)
fig.legend([h[j] for j in o],[lb[j] for j in o],loc='upper center',ncol=4,bbox_to_anchor=(0.5,1.0),handlelength=2.2)
fig.savefig(here+'/Nu.pdf')
