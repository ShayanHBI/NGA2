"""Usage: python plot_mesh_PR.py [plotfile index, default last] [levels, default 3 4]  ->  mesh_PR.pdf
Maps of P/p_sat-1 and TG with the PLIC interface for the runs in mesh/lvl<L> (Pathak & Raessi case, base 32)."""
import sys, glob, numpy as np, yt, vtk
from vtk.util.numpy_support import vtk_to_numpy
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
yt.set_log_level(50)
ARGS = [int(a) for a in sys.argv[1:]]
K = ARGS[0] if ARGS else -1
LVLS = ARGS[1:] or [3, 4]
PSAT, TSAT, DT = 4.8995e5, 500.0, 5.0

def plic(fn):
    r = vtk.vtkXMLPolyDataReader(); r.SetFileName(fn); r.Update(); pd = r.GetOutput()
    pts = vtk_to_numpy(pd.GetPoints().GetData()); ids = vtk.vtkIdList(); c = pd.GetPolys(); c.InitTraversal(); segs = []
    while c.GetNextCell(ids):
        p = pts[[ids.GetId(i) for i in range(ids.GetNumberOfIds())]]
        p = p[p[:, 2] <= p[:, 2].min() + 1e-12][:, :2]
        if len(p) >= 2: segs.append(p[:2] * 1e6)
    return segs

fig, axs = plt.subplots(2, len(LVLS), figsize=(4.2 * len(LVLS), 7.6), squeeze=False, constrained_layout=True)
for c, L in enumerate(LVLS):
    d = f'mesh/lvl{L}/amrviz/drp_nx32_lvl{L}_PR_rho10'
    fn = sorted(glob.glob(d + '/plt*'))[K]
    ds = yt.load(fn); t = float(ds.current_time)
    n = ds.domain_dimensions * ds.refine_by**L
    cg = ds.covering_grid(level=L, left_edge=ds.domain_left_edge, dims=[n[0], n[1], 1])
    P, TG, VF = (np.array(cg[('boxlib', q)].v[:, :, 0]) for q in ('P', 'TG', 'VF'))
    Lx = ds.domain_right_edge.v[0] * 1e6; dx = Lx / n[0]
    segs = plic(f'{d}/plic_{int(fn[-6:]):06d}.vtp')
    rows = [(P / PSAT - 1, 'RdBu_r', -0.3, 0.3, r'$P/p_{sat}-1$'),
            (np.where(VF < 1 - 1e-9, TG, np.nan), 'inferno', TSAT - 0.5, TSAT + DT + 5, r'$T_G$ (K)')]
    for r, (a, cm, lo, hi, lab) in enumerate(rows):
        ax = axs[r, c]
        im = ax.imshow(a.T, origin='lower', extent=[0, Lx, 0, Lx], cmap=cm, vmin=lo, vmax=hi, interpolation='nearest')
        for s in segs: ax.plot(s[:, 0], s[:, 1], 'k-', lw=0.5)
        ax.set_aspect('equal'); ax.set_xlabel(r'$x$ ($\mu$m)')
        if c == 0: ax.set_ylabel(r'$y$ ($\mu$m)')
        if r == 0: ax.set_title(f'base 32 + {L} levels, $\\Delta x_f$ = {dx:.2f} $\\mu$m\n$t$ = {t * 1e9:.0f} ns', fontsize=10)
        if c == len(LVLS) - 1: fig.colorbar(im, ax=axs[r, :], shrink=0.85, label=lab)
fig.savefig('mesh_PR.pdf'); fig.savefig('mesh_PR.png', dpi=110)
print('saved mesh_PR.pdf')
