import signal; signal.alarm(100)
import sys
from pg import *
mp.dps=22; m=mpf(sys.argv[2])
x0,c=setup(.01,.6,300,340,1e5,0,300,340,.7,sC=1000*m,sl=1000*m,sg=100*m)
n=int(sys.argv[3])
try: o=sub(x0,c,sys.argv[1],n)
except TypeError: o='no state after a sub-step (T<=0)'
print('planes x',sys.argv[2],sys.argv[1],'N',n,o,flush=True)
