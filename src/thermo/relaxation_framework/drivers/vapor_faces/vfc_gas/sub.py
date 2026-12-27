import sys
from pg import *
ag,mode,ns=sys.argv[1],sys.argv[2],[int(v) for v in sys.argv[3:]]
mp.dps=22
x0,c=setup(ag,.6,300,340,1e5,0,300,340,.7)
for n in ns:
    try: print(ag,mode,'N_sub',n,sub(x0,c,mode,n),flush=True)
    except Exception as e: print(ag,mode,n,'ERR',repr(e)[:120],flush=True)
