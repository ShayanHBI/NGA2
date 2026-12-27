"""tables and CSV from raw_<grid>/ (no verdict). python report.py"""
import glob, os, pickle, csv, sys
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PAIRS = [(5, 100), (10, 400), (20, 1600)]
SPEEDS = ["measured", "0.25", "0.4", "0.65"]
WINS = ["0-60", "60-90", "0-90", "90-180", "0-180"]
ROWS = ["solver", "step", "step, exact ell", "step, exact face values", "exact flux, modeled values", "exact flux, exact values", "exact flux, WENO", "step, profile conduction"]
EXF = ROWS[4:7]

data = {}; infos = []
for fn in sorted(glob.glob(HERE+"/raw_fine/*.pkl")):
    args, rows, info = pickle.load(open(fn, "rb"))
    which = os.path.basename(fn).split("_")[0]; which = "run" if which.startswith("rest") else which; R, Re, k, H, speeds, names, mirror = args
    infos.append((which, args, info))
    for x in rows:
        _, _, _, _, sp, lab, w, e, se, ok, num, den = x
        data[(which, R, k, sp, lab, w)] = (100*e, 100*se, ok, info.get("res", {}).get(lab, np.nan), num, den, Re, H, mirror)

with open(HERE+"/results.csv", "w", newline="") as fh:
    c = csv.writer(fh); c.writerow("set,R,Re,dx_over_R,position,H,gas_speed,mirrored,row,window,flux_error_pct,scalar_error_pct,converged,residual,plane_flux,exact_arc_flux".split(","))
    for (which, R, k, sp, lab, w), v in sorted(data.items()):
        c.writerow([which, R, v[6], 1.0/R, k, v[7], sp, int(v[8]), lab, w, "%.5f" % v[0], "%.5f" % v[1], int(v[2]), "%.3e" % v[3], "%.8e" % v[4], "%.8e" % v[5]])


def cell(which, R, sp, lab, w):
    s = "exact" if lab in EXF else sp
    v = [data[(which, R, k, s, lab, w)] for k in range(8) if (which, R, k, s, lab, w) in data]
    if len(v) < 8: return None
    e = np.array([x[0] for x in v]); return e.mean(), np.abs(e).max(), np.mean([x[1] for x in v]), sum(not x[2] for x in v)


done = [sp for sp in SPEEDS if all(cell("run", R, sp, "step", "0-90") for R, _ in PAIRS)]
L = ["Sphere test, coarse part. Flux error % = sum(plane flux)/sum(exact arc flux)-1. Cell: mean over 8 positions (largest |value|) / scalar error % of the interfacial cells / positions not converged.",
     "Gas speeds complete: %s. The three 'exact flux' rows do not depend on the gas speed. No verdict here." % done]
for sp in done:
    for w in WINS:
        L.append("\n== gas speed %s, window %s deg ==" % (sp, w))
        L.append("%-28s" % "row"+"".join("%30s" % ("dx/R %g, Re %d" % (1.0/R, Re)) for R, Re in PAIRS))
        for lab in ROWS:
            t = "%-28s" % lab
            for R, _ in PAIRS:
                v = cell("run", R, sp, lab, w); t += "%30s" % ("-" if v is None else "%7.2f (%5.2f) /%7.2f / %d" % v)
            L.append(t)
L.append("\n== loss = (4/3)[E(dx/R=0.05) - E(0.2)], points ==")
L.append("%-28s%10s" % ("row", "speed")+"".join("%9s" % w for w in WINS))
for sp in done:
    for lab in ROWS:
        v = [(cell("run", 20, sp, lab, w), cell("run", 5, sp, lab, w)) for w in WINS]
        L.append("%-28s%10s" % (lab, sp)+"".join("%9.2f" % (4.0/3.0*(a[0]-b[0])) for a, b in v))
L.append("\n== E of the rule (row step, speed measured) per pair ==")
for w in WINS:
    L.append("  %-7s " % w+"  ".join("dx/R %g: %6.2f (nc %d)" % (1.0/R, cell("run", R, "measured", "step", w)[0], cell("run", R, "measured", "step", w)[3]) for R, _ in PAIRS))
L.append("\n== dx/ell by window: area mean, exact ell | fitted ell (measured speed), mean over positions ==")
dx = {}
for which, a, i in infos:
    if which == "run" and a[4] == ["measured"]:
        for w, v in i["dxell"].items(): dx.setdefault((a[0], w), []).append(v)
for w in WINS:
    ex = [np.mean([v[0] for v in dx[(R, w)]]) for R, _ in PAIRS]; ft = [np.mean([v[1] for v in dx[(R, w)]]) for R, _ in PAIRS]
    L.append("  %-7s exact " % w+" ".join("%6.3f" % v for v in ex)+" (spread %.0f %%) | fitted " % (100*(max(ex)/min(ex)-1))+" ".join("%6.3f" % v for v in ft)+" (spread %.0f %%)" % (100*(max(ft)/min(ft)-1)))
if cell("h14", 5, "measured", "step", "0-90"):
    L.append("\n== check 7: H=14 against H=10 at dx/R=0.2, measured speed, change of E in points ==")
    for lab in ("solver", "step"):
        L.append("  %-8s " % lab+"  ".join("%s %+.4f" % (w, cell("h14", 5, "measured", lab, w)[0]-cell("run", 5, "measured", lab, w)[0]) for w in WINS))
if cell("sens", 5, "measured", "step", "0-90"):
    L.append("\n== sensitivity (not in SPEC): no mirrored cells across the axis in plane data, outer samples and correction; E without - E with, points ==")
    for lab in ("step", "exact flux, modeled values"):
        for R, Re in PAIRS:
            v = [(cell("sens", R, "measured", lab, w), cell("run", R, "measured", lab, w)) for w in WINS]
            if all(a and b for a, b in v): L.append("  %-28s R=%-3d " % (lab, R)+"  ".join("%s %+.2f" % (w, a[0]-b[0]) for w, (a, b) in zip(WINS, v)))
L.append("\n== solver health (run set) ==")
I = [i for which, a, i in infos if which == "run"]
mx = lambda key: max([i.get(key, 0) for i in I]+[0])
L.append("flow solves %d, first-order fallbacks %d; max net flux of a region cell %.1e" % (len(set((a[0], a[2], a[4][0]) for which, a, i in infos if which == "run" and a[4])), sum(len(i.get("nsflag", [])) for i in I), mx("netflux")))
L.append("fit failures (solver velocity) %d, (exact velocity) %d; largest fit sample count %d (solver bound 3630)" % (sum(i.get("fitfail", 0) for i in I), sum(i.get("fitfail_x", 0) for i in I), mx("nmax")))
L.append("check 4: correction changes a cell's net flux by at most %.1e; correction on dry faces %.1e" % (mx("divchg"), mx("dry")))
L.append("low-gas rule: cells with r=1 forced, max per solve %d; faces kept WENO for lack of plane data, max %d; profile-conduction faces left two-point, max %d" % (mx("lowgas"), mx("nowenokept"), mx("cond_twopoint")))
nc = {}
for (which, R, k, sp, lab, w), v in data.items():
    if which == "run" and w == "0-180" and not v[2]: nc.setdefault((lab, R), []).append(v[3])
L.append("not converged (row, R: count over all speeds and positions, largest face-value residual):")
for key in sorted(nc): L.append("  %-28s R=%-3d %3d  %.1e" % (key+(len(nc[key]), np.nanmax(nc[key]))))
open(HERE+"/results.txt", "w").write("\n".join(L)+"\n")
print("speeds complete:", done, "; csv rows", len(data))

# rule row with converged positions only (added beside the all-position means)
A = ["", "== row step, speed measured: E over converged positions only (all-position values are above) =="]
for w in WINS:
    v = []
    for R, _ in PAIRS:
        e = [data[("run", R, k, "measured", "step", w)] for k in range(8)]; v.append((np.mean([x[0] for x in e if x[2]]), sum(1 for x in e if x[2]), max(x[3] for x in e)))
    A.append("  %-7s " % w+"  ".join("R=%d: %6.2f (%d pos, max residual %.1e)" % (R, a[0], a[1], a[2]) for (R, _), a in zip(PAIRS, v))+"   loss %.2f" % (4.0/3.0*(v[2][0]-v[0][0])))
open(HERE+"/results.txt", "a").write("\n".join(A)+"\n")
print("\n".join(A))
