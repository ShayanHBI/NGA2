"""Round 5 (SPEC_CF5.md R5c): interfacial cells of gas_over_liq_drop plotfiles, finest level only.
Usage: python extract_cells.py <outdir>   (reads the repo case directory, read only; writes <outdir>/cells_<tag>.bin and .txt)
Binary layout (little endian, Fortran stream): int32 nx,ny,nz (block), i0,j0,k0 (global start index at the finest level),
NX,NY,NZ (finest-level domain size); float64 hdr(64); then float64 VF,PL,PG,TL,TG,RHOL,RHOG,R_T,Yv (nx*ny*nz, Fortran order);
int32 status(nx*ny*nz): 1 covered by the finest level, 2 inside the domain but not covered.
hdr: 1 dx, 2 time, 3 dt, 4 k_g, 5 k_l, 6 gammaV, 7 cvV, 8 qV, 9 qpV, 10 gammaA, 11 cvA, 12 gammaL, 13 pinfL, 14 bL, 15 cvL, 16 qL, 17 qpL,
     18 R_a, 19 R_v, 20 max clip of Y_v, 21 n_uncovered_needed
"""
import os, sys, re
import numpy as np
import yt

yt.set_log_level(50)
CASE = os.path.expanduser("~/Repositories/NGA2/examples/gas_over_liq_drop")
CASES = [("Re0_cpd10_res_imp", [1, 10, 19, 28]), ("Re1000_cpd25_mod_imp", [1, 11, 21])]
VFLO = 1.0e-12
VFHI = 1.0 - 1.0e-12
FIELDS = ["VF", "PL", "PG", "TL", "TG", "RHOL", "RHOG", "R_T"]


def read_input(path):
    d = {}
    for line in open(path):
        line = line.split("#")[0].strip()
        if ":" not in line:
            continue
        k, v = line.split(":", 1)
        d[k.strip()] = v.strip()
    return d


def case_params(inp):
    f = lambda k: float(inp[k])
    P = {}
    P["gammaV"] = f("GammaV"); P["cvV"] = f("Vapor cv"); P["qV"] = f("Vapor q"); P["qpV"] = f("Vapor qp")
    P["gammaA"] = f("GammaA"); P["cvA"] = f("Air cv")
    P["gammaL"] = f("GammaL"); P["pinfL"] = f("Liquid pinf"); P["bL"] = f("Liquid covolume"); P["cvL"] = f("Liquid cv")
    P["qL"] = f("Liquid q"); P["qpL"] = f("Liquid qp")
    # conductivities as simulation.f90 lines 795-835 (constant properties: Sutherland exponent 1, temperature 0)
    D = f("Drop diameter"); Ma = f("Mach number"); Pr = f("Prandtl number")
    Tinf = f("Gas temperature"); pG1 = f("Gas pressure")
    Re = f("Reynolds number")
    Re_mu = Re if Re > 0 else f("Property Reynolds number")
    assert abs(f("Sutherland exponent") - 1.0) < 1e-14 and abs(f("Sutherland temperature")) < 1e-14
    Ra = (P["gammaA"] - 1.0) * P["cvA"]
    rhoG1 = pG1 / (Ra * Tinf)
    cinf = np.sqrt(P["gammaA"] * Ra * Tinf)
    Uref = Ma * cinf
    mu_g = rhoG1 * Uref * D / Re_mu
    cpA = P["gammaA"] * P["cvA"]
    P["k_g"] = cpA * mu_g / Pr
    P["k_l"] = f("Diffusivity ratio") * P["k_g"]
    P["mu_g"] = mu_g; P["rhoG1"] = rhoG1; P["Re_mu"] = Re_mu
    P["Ra"] = Ra; P["Rv"] = (P["gammaV"] - 1.0) * P["cvV"]
    return P


def step_size(case, t):
    rows = []
    for line in open(f"{CASE}/monitor/{case}_simulation"):
        s = line.split()
        if len(s) > 3 and s[0].isdigit():
            rows.append((float(s[1]), float(s[2])))
    rows = np.array(rows)
    i = int(np.argmin(np.abs(rows[:, 0] - t)))
    return rows[i, 1], rows[i, 0]


def main(out):
    os.makedirs(out, exist_ok=True)
    log = open(f"{out}/extract_log.txt", "w")
    def P(*a):
        s = " ".join(str(x) for x in a)
        print(s); log.write(s + "\n")
    for case, idxs in CASES:
        inp = read_input(f"{CASE}/input_{case}")
        par = case_params(inp)
        P(f"## case {case}: k_g={par['k_g']:.8e} k_l={par['k_l']:.8e} mu_g={par['mu_g']:.8e} rhoG1={par['rhoG1']:.8e} Re_mu={par['Re_mu']} R_a={par['Ra']:.6f} R_v={par['Rv']:.6f}")
        for idx in idxs:
            path = f"{CASE}/amrviz/{case}/plt.nga2.cell.{idx:06d}"
            ds = yt.load(path)
            t = float(ds.current_time)
            lev = ds.max_level
            dims = np.array(ds.domain_dimensions) * 2 ** lev
            dx = float((ds.domain_right_edge[0] - ds.domain_left_edge[0]) / dims[0])
            dt, tm = step_size(case, t)
            full = {f: np.full(dims, np.nan) for f in FIELDS}
            cov = np.zeros(dims, dtype=np.int8)
            ng = 0
            for g in ds.index.grids:
                if g.Level != lev:
                    continue
                ng += 1
                s = np.array(g.get_global_startindex(), dtype=int)
                n = np.array(g.ActiveDimensions, dtype=int)
                sl = tuple(slice(s[a], s[a] + n[a]) for a in range(3))
                for f in FIELDS:
                    full[f][sl] = np.asarray(g[("boxlib", f)].d if hasattr(g[("boxlib", f)], "d") else g[("boxlib", f)])
                cov[sl] = 1
            VF = full["VF"]
            inter = (cov == 1) & (VF >= VFLO) & (VF <= VFHI)
            nI = int(inter.sum())
            if nI == 0:
                P(f"## {case} {idx:06d} t={t:.6e}: no interfacial cell")
                continue
            ii = np.argwhere(inter)
            lo = np.maximum(ii.min(axis=0) - 3, 0)
            hi = np.minimum(ii.max(axis=0) + 3, dims - 1)
            sl = tuple(slice(lo[a], hi[a] + 1) for a in range(3))
            nb = hi - lo + 1
            # needed cells: Manhattan distance <= 2 of every interfacial cell (inside the domain)
            need = np.zeros(dims, dtype=bool)
            offs = [(a, b, c) for a in range(-2, 3) for b in range(-2, 3) for c in range(-2, 3) if abs(a) + abs(b) + abs(c) <= 2]
            for (a, b, c) in offs:
                for (x, y, z) in ii:
                    xx, yy, zz = x + a, y + b, z + c
                    if 0 <= xx < dims[0] and 0 <= yy < dims[1] and 0 <= zz < dims[2]:
                        need[xx, yy, zz] = True
            unc_need = int((need & (cov == 0)).sum())
            # interfacial cells with an uncovered needed cell are listed (dropped by the Fortran driver through status 2)
            ndrop = 0
            for (x, y, z) in ii:
                bad = False
                for (a, b, c) in offs:
                    xx, yy, zz = x + a, y + b, z + c
                    if 0 <= xx < dims[0] and 0 <= yy < dims[1] and 0 <= zz < dims[2] and cov[xx, yy, zz] == 0:
                        bad = True; break
                ndrop += bad
            # Y_v from the gas constant of the mixture
            Rmix = full["PG"] / (full["RHOG"] * full["TG"])
            Yv = (Rmix - par["Ra"]) / (par["Rv"] - par["Ra"])
            gas = (cov == 1) & (full["RHOG"] > 0) & (full["TG"] > 0) & np.isfinite(Yv)
            Yraw = np.where(gas, Yv, 0.0)
            clip = float(max(np.max(np.where(gas, np.maximum(-Yraw, Yraw - 1.0), 0.0)), 0.0))
            Yc = np.clip(Yraw, 0.0, 1.0)
            sel = lambda A: np.ascontiguousarray(np.nan_to_num(A[sl], nan=0.0), dtype="<f8")
            status = np.where(cov == 1, 1, 2).astype("<i4")[sl]
            tag = f"{case}_{idx:06d}"
            hdr = np.zeros(64)
            hdr[0] = dx; hdr[1] = t; hdr[2] = dt
            hdr[3] = par["k_g"]; hdr[4] = par["k_l"]
            for j, k in enumerate(["gammaV", "cvV", "qV", "qpV", "gammaA", "cvA", "gammaL", "pinfL", "bL", "cvL", "qL", "qpL"]):
                hdr[5 + j] = par[k]
            hdr[17] = par["Ra"]; hdr[18] = par["Rv"]; hdr[19] = clip; hdr[20] = unc_need
            with open(f"{out}/cells_{tag}.bin", "wb") as fh:
                np.array([nb[0], nb[1], nb[2], lo[0], lo[1], lo[2], dims[0], dims[1], dims[2]], dtype="<i4").tofile(fh)
                hdr.astype("<f8").tofile(fh)
                for f in FIELDS:
                    sel(full[f]).ravel(order="F").tofile(fh)
                sel(Yc).ravel(order="F").tofile(fh)
                status.ravel(order="F").tofile(fh)
            P(f"## {case} {idx:06d} t={t:.6e} (monitor row t={tm:.6e}) dt={dt:.4e} dx={dx:.6e} finest level {lev} grids {ng} dims {tuple(dims)}")
            P(f"   interfacial cells {nI}; block {tuple(nb)} from {tuple(lo)}; needed cells (<=2 faces) not covered by the finest level {unc_need}; interfacial cells with an uncovered needed cell {ndrop}; max clip of Y_v {clip:.3e}")
            P(f"   VF range of the interfacial cells {VF[inter].min():.3e} {VF[inter].max():.3e}; R_T range {full['R_T'][inter].min():.3e} {full['R_T'][inter].max():.3e}")
    log.close()


if __name__ == "__main__":
    main(sys.argv[1])
