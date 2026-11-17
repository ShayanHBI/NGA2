"""Evaporation front velocity of an evaporation-front run.

Mass method: gas mass per area m_g(t) from the plot files (double precision); with no bulk nucleation it grows only by
evaporation at the interface, so mdot=dm_g/dt and U=u_b-mdot/rho_b (b: liquid ahead of the front, left of the interface).
Jump method (Pelanti 2022 Sec. 8.2.3): U=((rho u)_a-(rho u)_b)/(rho_a-rho_b), a: state right of the interface.
Both averaged over [t0,t1] (400-500 us as in Pelanti 2022). Usage: python front_velocity.py <amrviz case dir> [t0 t1]"""
import sys
import numpy as np
import yt
from pathlib import Path

yt.set_log_level(40)


def frames(case):
    return sorted(Path(case).glob("plt.nga2.cell.*"), key=lambda p: int(p.name.split(".")[-1]))


def load(f):
    ds = yt.load(str(f)); n = int(ds.domain_dimensions[0]); ds.force_periodicity()
    cg = ds.covering_grid(level=0, left_edge=ds.domain_left_edge, dims=ds.domain_dimensions)
    d = {k: np.array(cg["boxlib", k], dtype=np.float64)[:, 0, 0] for k in ["VF", "RHOL", "RHOG", "PL", "PG", "TL", "TG", "U"]}
    L = float(ds.domain_right_edge[0]-ds.domain_left_edge[0])
    return float(ds.current_time), d, L/n


def analyse(case, t0=4.0e-4, t1=5.0e-4, nb=(3, 10), na=(2, 6)):
    rows = []
    for f in frames(case):
        t, d, dx = load(f)
        VF = d["VF"]; rho = VF*d["RHOL"]+(1.0-VF)*d["RHOG"]
        i = int(np.where(VF < 0.5)[0].min())
        b = slice(i-nb[1], i-nb[0]); a = slice(i+na[0], i+na[1])
        mg = np.sum((1.0-VF)*d["RHOG"])*dx
        rb, ub = np.median(rho[b]), np.median(d["U"][b]); ra, ua = np.median(rho[a]), np.median(d["U"][a])
        if abs(d["U"][-1]) > 1.0 or abs(d["U"][0]) > 1.0e-3:
            print(f"WARNING t={t*1e6:.1f}us: flow through a boundary (u_left={d['U'][0]:.3e}, u_right={d['U'][-1]:.3e}), mass method invalid")
        rows.append(dict(t=t, i=i, x=(i+0.5)*dx, mg=mg, rb=rb, ub=ub, pb=np.median(d["PL"][b]), Tb=np.median(d["TL"][b]),
                         ra=ra, ua=ua, pa=np.median(d["PG"][a]), Ujump=(ra*ua-rb*ub)/(ra-rb)))
    t = np.array([r["t"] for r in rows]); mg = np.array([r["mg"] for r in rows])
    w = (t >= t0-1e-12) & (t <= t1+1e-12)
    mdot = np.polyfit(t[w], mg[w], 1)[0]
    rb = np.mean([r["rb"] for r, k in zip(rows, w) if k]); ub = np.mean([r["ub"] for r, k in zip(rows, w) if k])
    res = dict(mdot=mdot, rb=rb, ub=ub, Umass=ub-mdot/rb, Ujump=np.mean([r["Ujump"] for r, k in zip(rows, w) if k]),
               pb=np.mean([r["pb"] for r, k in zip(rows, w) if k]), Tb=np.mean([r["Tb"] for r, k in zip(rows, w) if k]),
               pa=np.mean([r["pa"] for r, k in zip(rows, w) if k]), ua=np.mean([r["ua"] for r, k in zip(rows, w) if k]),
               ra=np.mean([r["ra"] for r, k in zip(rows, w) if k]), xint=[(r["t"], r["x"]) for r in rows])
    return res, rows


if __name__ == "__main__":
    case = sys.argv[1]
    t0, t1 = (float(sys.argv[2]), float(sys.argv[3])) if len(sys.argv) > 3 else (4.0e-4, 5.0e-4)
    res, rows = analyse(case, t0, t1)
    for r in rows[::max(1, len(rows)//10)]+[rows[-1]]:
        print(f"t={r['t']*1e6:7.1f}us x_int={r['x']:.5f} m_g={r['mg']:.6e} b:(rho={r['rb']:.3f},u={r['ub']:.3f},p={r['pb']:.4e},T={r['Tb']:.2f}) "
              f"a:(rho={r['ra']:.4e},u={r['ua']:.2f},p={r['pa']:.4e}) Ujump={r['Ujump']:.4f}")
    print(f"[{t0*1e6:.0f},{t1*1e6:.0f}] us: mdot={res['mdot']:.5e} kg/m2/s  U_mass={res['Umass']:.4f} m/s  U_jump={res['Ujump']:.4f} m/s  "
          f"liquid ahead: p={res['pb']:.4e} T={res['Tb']:.2f}  behind: p={res['pa']:.4e} u={res['ua']:.2f} rho={res['ra']:.4e}")
