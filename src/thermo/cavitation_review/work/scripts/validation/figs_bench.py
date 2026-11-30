# Figures of the spall benchmark (Bogach & Utkin 2000) and the 0D nucleation-and-growth model for cavitation_review.tex
# run: source ~/venv/combustion/bin/activate; python -I figs_bench.py
import os, sys, glob, json, re, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from pltread import readplt
W=os.path.abspath(HERE+'/../../')
B=W+'/data/validation/spall/bench_repo'
OUT=os.path.abspath(W+'/..')
BLUE,ORANGE,TXT,TXT2,GRID='#257de0','#f47230','#191919','#666666','#e6e6e6'
plt.rcParams.update({'font.size':9,'axes.edgecolor':TXT2,'axes.labelcolor':TXT,'xtick.color':TXT2,'ytick.color':TXT2,
                     'axes.spines.top':False,'axes.spines.right':False,'axes.grid':True,'grid.color':GRID,'grid.linewidth':0.6,
                     'legend.frameon':False,'lines.linewidth':1.6,'savefig.bbox':'tight'})
EXP={'2':(413,56,42.0,9e4),'3':(403,55,41.0,5e4),'5':(200,62,46.0,5e4),'6':(542,59,44.0,1.4e5),'7':(574,52,39.0,1e5)}

def surface(d):
    a=np.loadtxt(d+'/monitor/surface',skiprows=2); return a[:,1],a[:,3]

# Fig. 1: free-surface velocity of test 2, and pull-back dW of all tests
bench=json.load(open(B+'/bench_spall.json'))
fig,ax=plt.subplots(1,2,figsize=(7.0,2.6),gridspec_kw={'width_ratios':[1.35,1]})
for d,c,lab,mk in [('viz_CNT_t2_dx2',ORANGE,'CNT threshold','-'),('viz_NAGM_t2_dx2',BLUE,'NAGM (this work)','-')]:
    t,w=surface(B+'/'+d); ax[0].plot(t*1e9,w,mk,color=c,label=lab)
W0,dW=EXP['2'][0],EXP['2'][1]
for y,l in [(W0,'measured $W_0$'),(W0-dW,'measured $W_0-\\Delta W$')]:
    ax[0].axhline(y,color=TXT2,lw=0.9,ls='--'); ax[0].text(395,y+3,l,color=TXT2,ha='right',va='bottom',fontsize=8)
ax[0].set_xlim(0,400); ax[0].set_ylim(330,440); ax[0].set_xlabel('$t$ [ns]'); ax[0].set_ylabel('free-surface velocity $W$ [m/s]')
ax[0].legend(loc='lower left',fontsize=8); ax[0].set_title('(a) test 2, $\\Delta x=2$ µm',fontsize=9,loc='left',color=TXT)
tests=['5','3','2','7','6']; x=np.arange(len(tests))
ax[1].scatter(x,[EXP[t][1] for t in tests],marker='s',s=36,color=TXT,label='measured',zorder=3)
ax[1].scatter(x,[bench[t]['dW'] for t in tests],marker='o',s=36,color=BLUE,edgecolor='white',linewidth=1.5,label='NAGM',zorder=3)
ax[1].scatter(x,[bench[t]['dWc'] for t in tests],marker='^',s=36,color=ORANGE,edgecolor='white',linewidth=1.5,label='CNT threshold',zorder=3)
ax[1].set_xticks(x); ax[1].set_xticklabels(['%s\n%.0e'%(t,EXP[t][3]) for t in tests],fontsize=7.5)
ax[1].set_xlabel('test, $\\dot\\varepsilon$ [1/s]'); ax[1].set_ylabel('pull-back $\\Delta W$ [m/s]'); ax[1].set_ylim(20,70)
ax[1].legend(loc='lower right',fontsize=8); ax[1].set_title('(b) all tests',fontsize=9,loc='left',color=TXT)
fig.savefig(OUT+'/fig_spall_W.pdf'); plt.close(fig)

# Fig. 2: x-t maps of the liquid pressure near the free surface, test 2, with the cavitated region
cm=LinearSegmentedColormap.from_list('div',['#1757ac','#84b9f3','#efefef','#f6a57c','#b8470f'])
fig,ax=plt.subplots(1,2,figsize=(7.0,3.0),sharey=True)
for k,(d,lab) in enumerate([('viz_CNT_t2_dx2','(a) CNT threshold'),('viz_NAGM_t2_dx2','(b) NAGM (this work)')]):
    s=open(B+'/'+d+'/input_test').read()
    Ld=float(re.search(r'(?m)^Domain length\s*:\s*(\S+)',s).group(1)); nx=int(re.search(r'(?m)^Base nx\s*:\s*(\S+)',s).group(1))
    xfs=float(re.search(r'(?m)^Free surface location\s*:\s*(\S+)',s).group(1))
    xc=(np.arange(nx)+0.5)*Ld/nx; m=(xc>xfs-0.6e-3)&(xc<xfs+0.25e-3)
    T=[];P=[];V=[]
    for f in sorted(glob.glob(B+'/'+d+'/amrviz/*/plt.nga2.cell.*')):
        t,F=readplt(f); T.append(t); P.append(F['PL'][m]); V.append(F['VF'][m])
    T=np.array(T); P=np.array(P); V=np.array(V); ok=T<=400e-9
    X=(xc[m]-xfs)*1e3
    Pm=np.where(V>0.999,P,np.nan)*1e-6
    im=ax[k].pcolormesh(X,T[ok]*1e9,Pm[ok],cmap=cm,vmin=-50,vmax=50,shading='nearest',rasterized=True)
    # free surface: outermost cell with liquid volume fraction above 0.5; cavitated cells inside it are grey
    jfs=np.array([np.max(np.where(v>0.5)[0]) for v in V])
    inside=np.arange(V.shape[1])[None,:]<=jfs[:,None]
    cav=np.where(inside&(V<=0.999),1.0,np.nan)
    ax[k].pcolormesh(X,T[ok]*1e9,cav[ok],cmap=LinearSegmentedColormap.from_list('g',['#8c8c8c','#8c8c8c']),shading='nearest',rasterized=True)
    ax[k].plot(X[jfs[ok]],T[ok]*1e9,color=TXT,lw=1.0)
    ax[k].set_title(lab,fontsize=9,loc='left',color=TXT); ax[k].set_xlabel('$x-x_\\mathrm{fs}$ [mm]'); ax[k].grid(False)
ax[0].set_ylabel('$t$ [ns]')
cb=fig.colorbar(im,ax=ax,shrink=0.9,pad=0.02); cb.set_label('$p_l$ in pure liquid [MPa] (clipped at $\\pm50$)')
fig.savefig(OUT+'/fig_spall_xt.pdf',dpi=200); plt.close(fig)

# Fig. 3: 0D peak tension vs strain rate, with spall and ns data
c=np.loadtxt(W+'/data/step3/nag_curve.txt',comments='#')
sth=float(open(W+'/data/step3/nag_curve.txt').readline().split('=')[-1])
fig,axs=plt.subplots(1,2,figsize=(7.0,2.8),gridspec_kw={'width_ratios':[1.4,1]})
for k,ax in enumerate(axs):
    ax.semilogx(c[:,0],c[:,1],color=BLUE,label='NAGM rate law (0D)')
    ax.semilogx(c[:,0],c[:,2],color=ORANGE,label='CNT, unlimited sites (0D)')
    ax.axhline(sth,color=TXT2,ls='--',lw=0.9,label='CNT threshold ($V\\tau=2.4\\times10^{-18}$ m$^3$s)')
    ax.scatter([EXP[t][3] for t in EXP],[EXP[t][2] for t in EXP],marker='s',s=30,color=TXT,label='Bogach & Utkin (2000)',zorder=3)
    ax.scatter([EXP[t][3] for t in EXP],[0.75*bench[t]['dW'] for t in EXP],marker='o',s=34,color=BLUE,edgecolor='white',linewidth=1.2,label='NAGM, 1D spall runs',zorder=4)
    ax.set_xlabel('strain rate $\\dot\\varepsilon$ [1/s]')
axs[0].fill_between([1e7,3e7],137,152,color=TXT2,alpha=0.35,lw=0); axs[0].text(8e6,144,'Stan et al. (2016)',color=TXT2,fontsize=7.5,ha='right')
axs[0].set_xlim(1e2,1e8); axs[0].set_ylim(15,200); axs[0].set_ylabel('spall strength / peak tension [MPa]')
axs[0].legend(loc='upper left',fontsize=7); axs[0].set_title('(a)',fontsize=9,loc='left',color=TXT)
axs[1].set_xlim(3e4,2e5); axs[1].set_ylim(20,50); axs[1].set_xticks([3e4,5e4,1e5,2e5]); axs[1].set_xticklabels(['3e4','5e4','1e5','2e5']); axs[1].minorticks_off(); axs[1].set_title('(b) Bogach range',fontsize=9,loc='left',color=TXT)
fig.savefig(OUT+'/fig_nag0d.pdf'); plt.close(fig)
print('written', OUT+'/fig_spall_W.pdf', OUT+'/fig_spall_xt.pdf', OUT+'/fig_nag0d.pdf')
