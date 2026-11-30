# CNT p_cav(T) of the class (Vtau=2.4e-18) for several lambda vs measured cavitation pressures in water
import sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
a=np.loadtxt(sys.argv[1],usecols=(1,2,3,4,5,6)); Tc=a[:,0]-273.15
fig,ax=plt.subplots(figsize=(4.6,3.4),constrained_layout=True)
for j,lab,c in [(2,r'CNT, $\lambda$=0.97 (fit to Vlaisavljevich at 20 °C)','#257de0'),(3,r'CNT, $\lambda$=0.87 (fit to Herbert at 20 °C)','#f47230')]:
    ax.plot(Tc,a[:,j]/1e6,color=c,lw=2,label=lab)
# Vlaisavljevich 2016 (histotripsy intrinsic threshold, peak negative pressure): 10 C 29.8, 20 C 28.4, 90 C 14.9 MPa
ax.plot([10,20,90],[-29.8,-28.4,-14.9],'s',color='#257de0',mfc='white',ms=7,label='Vlaisavljevich 2016')
# Herbert 2006 (acoustic): 0.1 C -26.4, 20 C -24, 80 C -16.5 MPa
ax.plot([0.1,20,80],[-26.4,-24.0,-16.5],'o',color='#f47230',mfc='white',ms=7,label='Herbert 2006')
ax.set_xlabel('temperature [°C]'); ax.set_ylabel(r'$p_\mathrm{cav}$ [MPa]'); ax.grid(color='0.9',lw=0.6); ax.set_axisbelow(True)
for s in ('top','right'): ax.spines[s].set_visible(False)
ax.legend(fontsize=7,frameon=False,loc='lower right')
fig.savefig(sys.argv[2]); fig.savefig(sys.argv[2].replace('.pdf','.png'),dpi=120)
for T,v in [(10,-29.8),(90,-14.9)]: print('V',T,v,a[np.argmin(abs(Tc-T)),2]/1e6)
for T,v in [(0.1,-26.4),(80,-16.5)]: print('H',T,v,a[np.argmin(abs(Tc-T)),3]/1e6)
