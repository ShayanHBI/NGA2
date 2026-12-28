import sys, glob, numpy as np, matplotlib
matplotlib.use('pdf')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import Circle

def read_header(fn):
    L = [l.strip() for l in open(fn)]
    i = 0; i += 1; nv = int(L[i]); i += 1 + nv
    i += 1; i += 1; flev = int(L[i]); i += 1
    lo = np.array(L[i].split(), float); hi = np.array(L[i+1].split(), float); i += 2
    i += 1; i += 1; i += 1
    dx = [np.array(L[i+k].split(), float) for k in range(flev+1)]; i += flev+1
    i += 2
    boxes = []
    for lev in range(flev+1):
        nb = int(L[i].split()[1]); i += 2
        b = []
        for _ in range(nb):
            x = np.array(L[i].split(), float); y = np.array(L[i+1].split(), float); i += 3
            b.append((x[0], x[1], y[0], y[1]))
        boxes.append(b); i += 1
    return lo, hi, dx, boxes

def cell_lines(boxes, dx):
    segs = []
    for (x0, x1, y0, y1) in boxes:
        nx = int(round((x1-x0)/dx[0])); ny = int(round((y1-y0)/dx[1]))
        for k in range(nx+1):
            x = x0+k*dx[0]; segs.append([(x, y0), (x, y1)])
        for k in range(ny+1):
            y = y0+k*dx[1]; segs.append([(x0, y), (x1, y)])
    return segs

opt, nx, ny, L = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
run = f'{sys.argv[5]}'
hdr = glob.glob(f'{run}/amrviz/*/plt.nga2.cell.000001/Header')[0]
lo, hi, dx, boxes = read_header(hdr)
mm = 1e3; D = 1.0; xc, yc = 8.0, 0.0
ncell = [sum(int(round((b[1]-b[0])/dx[l][0]))*int(round((b[3]-b[2])/dx[l][1])) for b in boxes[l]) for l in range(len(boxes))]
cpd = round(1e-3/dx[-1][0])
segs = [[[(p[0]*mm, p[1]*mm) for p in s] for s in cell_lines(boxes[l], dx[l])] for l in range(len(boxes))]

fig = plt.figure(figsize=(11, 9.5))
gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.15], hspace=0.28, wspace=0.22)
axes = [fig.add_subplot(gs[0, :]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])]
wins = [((lo[0]*mm, hi[0]*mm), (lo[1]*mm, hi[1]*mm), 0.15, '(a) full domain'),
        ((xc-1.5, xc+1.5), (yc-1.5, yc+1.5), 0.25, '(b) 3D x 3D around the drop'),
        ((xc-0.62, xc-0.37), (yc-0.125, yc+0.125), 0.5, '(c) 0.25D x 0.25D at the front stagnation point')]
for ax, (xl, yl, lw, ttl) in zip(axes, wins):
    from matplotlib.patches import Rectangle
    for l in range(len(boxes)):
        if l > 0:
            for (x0, x1, y0, y1) in boxes[l]:
                ax.add_patch(Rectangle((x0*mm, y0*mm), (x1-x0)*mm, (y1-y0)*mm, fc='white', ec='none', zorder=2*l))
        ax.add_collection(LineCollection(segs[l], colors='0.25', linewidths=lw, zorder=2*l+1))
    ax.add_patch(Circle((xc, yc), 0.5*D, fill=False, ec='#c0392b', lw=1.2, zorder=100))
    ax.set_xlim(*xl); ax.set_ylim(*yl); ax.set_aspect('equal')
    ax.set_xlabel('x [mm]'); ax.set_ylabel('y [mm]'); ax.set_title(ttl, fontsize=10, loc='left')
for x0, x1, y0, y1, a in [(xc-1.5, xc+1.5, yc-1.5, yc+1.5, axes[0]), (xc-0.62, xc-0.37, yc-0.125, yc+0.125, axes[1])]:
    a.plot([x0, x1, x1, x0, x0], [y0, y0, y1, y1, y0], color='#2471a3', lw=1.0, zorder=101)
it = [f'L{l}: dx={dx[l][0]*1e6:.4g} um, {ncell[l]} cells' for l in range(len(boxes))]
lv = ', '.join(it[:4]) + '\n' + ', '.join(it[4:]) + f'  (total {sum(ncell)})'
fig.suptitle(f'Option {opt}: domain {hi[0]*mm-lo[0]*mm:g} mm x {hi[1]*mm-lo[1]*mm:g} mm, Base nx={nx}, ny={ny}, Max level={L}, CPD={cpd} (t=0)\n{lv}\n'
             'red: drop surface (D = 1 mm); blue boxes: zoom windows of the next panels', fontsize=9)
out = f'{sys.argv[6]}/mesh_option{opt}_cpd{cpd}.pdf'
fig.savefig(out); print(out, 'cells per level', ncell, 'total', sum(ncell))
