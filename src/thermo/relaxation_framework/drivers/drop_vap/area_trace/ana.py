import numpy as np,glob,sys
def load(d):
    a=np.concatenate([np.fromfile(f).reshape(-1,26) for f in glob.glob(d+'/r*.bin')]); return a
# n t dt dx R i j k VFo VFtr VFr1 VFh VFe SD nx ny nz d Q1 Q2 U- U+ V- V+ W- W+
def main(d,steps):
    a=load(d)
    print('step  R/dx  area  nI | (d-R)/dx mean std by VF bin[0-.02,.02-.2,.2-.8,.8-.98,.98-1] | sphere-cut cells that are pure liq / pure gas | pure cells cut')
    for n in steps:
        b=a[a[:,0]==n]; dx=b[0,3]; R=b[0,4]; vf=b[:,12]
        m=(vf>=1e-12)&(vf<=1-1e-12)
        c=b[m]; v=c[:,12]; dev=(c[:,17]-R)/dx
        out=[]
        for lo,hi in [(0,.02),(.02,.2),(.2,.8),(.8,.98),(.98,1)]:
            s=(v>=lo)&(v<hi)
            out.append('%5d %+.3f %.3f'%(s.sum(),dev[s].mean() if s.any() else 0,dev[s].std() if s.any() else 0))
        # corners
        ijk=b[:,5:8]; rmin=np.sqrt((ijk**2).sum(1)); rmax=np.sqrt(((ijk+1)**2).sum(1)); Rd=R/dx
        cut=(rmin<Rd)&(rmax>Rd)
        depth=np.minimum(Rd-rmin,rmax-Rd)
        print(n,'%.2f'%Rd,'%.4f'%(8*b[:,13].sum()*dx**3/(4*np.pi*R*R)),m.sum(),'|',' | '.join(out),'|',(cut&(vf>.5)&~m).sum(),(cut&(vf<.5)&~m).sum(),
          'max depth %.2f %.2f'%((rmax-Rd)[cut&(vf>.5)&~m].max(initial=0),(Rd-rmin)[cut&(vf<.5)&~m].max(initial=0)),'uncut mixed',(m&~cut).sum(),'std all %.3f'%dev.std())
main(sys.argv[1],[int(x) for x in sys.argv[2].split(',')])
