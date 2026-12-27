# plane speed (dx per step /1e-3) per stage with the end normal held, by VF at the start of the step
import numpy as np,sys
from ana0 import load
from kin import inv
def main(d,ranges):
    a=load(d); e=1e-12
    Rn={int(n):a[a[:,0]==n][0,4] for n in np.unique(a[:,0])}
    for l0,h0 in ranges:
        b=a[(a[:,0]>=l0)&(a[:,0]<=h0)]; dx=b[0,3]
        b=b[(b[:,8]>e)&(b[:,8]<1-e)&(b[:,12]>e)&(b[:,12]<1-e)&(b[:,9]>e)&(b[:,9]<1-e)]
        n=b[:,14:17]; D=[inv(n,b[:,c]) for c in (8,9,10,11,12)]
        dev=(b[:,17]-b[:,4])/dx
        print('%s steps %d-%d dR %.2f'%(d,l0,h0,(Rn[h0]-Rn[l0-1])/dx/(h0-l0+1)*1e3 if l0>1 else 0))
        for lo,hi in [(0,1e-4),(1e-4,.02),(.02,.2),(.2,.5),(.5,.8),(.8,.98),(.98,.999),(.999,.9999),(.9999,1-1e-6),(1-1e-6,1)]:
            s=(b[:,8]>=lo)&(b[:,8]<hi)
            if s.sum()<3: continue
            q=[1e3*(D[i+1]-D[i])[s].mean() for i in range(4)]
            print('  VF %-8.6g-%-9.7g n %5d dev %+.3f | transp %7.2f relax1 %7.2f heat+mass %7.2f relax2 %6.2f | sum %7.2f'%(lo,hi,s.sum(),dev[s].mean(),*q,sum(q)))
main(sys.argv[1],[tuple(map(int,x.split('-'))) for x in sys.argv[2].split(',')])
