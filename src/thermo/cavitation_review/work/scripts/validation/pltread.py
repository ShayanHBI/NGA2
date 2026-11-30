import re, numpy as np
def readplt(d):
    H=open(d+'/Header').read().split('\n'); nv=int(H[1]); names=H[2:2+nv]
    ch=open(d+'/Level_0/Cell_H').read(); out={}
    for fn,off in re.findall(r'FabOnDisk: (\S+) (\d+)',ch):
        with open(d+'/Level_0/'+fn,'rb') as f:
            f.seek(int(off)); hdr=f.readline().decode()
            m=re.search(r'\(\((\d+),(\d+),(\d+)\) \((\d+),(\d+),(\d+)\)',hdr); lo,hi=int(m.group(1)),int(m.group(4)); nc=int(hdr.split()[-1]); n=hi-lo+1
            a=np.fromfile(f,dtype='<f8',count=n*nc).reshape(nc,n)
            for c in range(nc): out.setdefault(names[c],{})[lo]=a[c]
    return float(H[2+nv+1]),{k:np.concatenate([v[l] for l in sorted(v)]) for k,v in out.items()}
