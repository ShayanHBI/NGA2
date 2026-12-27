"""Summarise the raw mutation output: mutsum.py RAW"""
import sys
acc_eU = [0.21, 0.09, 0.05]
acc_ea = [0.15, 0.15, 0.12]
rows = {}
bmax = {}
order = []
for line in open(sys.argv[1]):
    f = line.split()
    if not f:
        continue
    if f[0] == "MUTDATA":
        lab, dim, R = f[1], int(f[2]), float(f[3])
        d = dict(nproc=int(f[4]), nfb=int(f[5]), eU=float(f[6]), ea=float(f[7]), c1=float(f[8]), c2=int(f[10]))
        rows.setdefault(lab, {})[(dim, R)] = d
        if lab not in order:
            order.append(lab)
    elif f[0] == "BMAX":
        bmax[f[1]] = float(f[2])
Rs = [3.0, 5.0, 8.0]
clean = rows["clean"]
print("=== MUT (round 3): 3D primary final e_U | e_a at R=3,5,8 (no limiter), then discriminators")
print("thresholds: sphere e > max(acceptance, 1.5*clean); fallback > clean; C1 > 1e-8; B max|div|/D > 10*clean; C2 mismatch > 0")
print("label  e_U(3,5,8)             e_a(3,5,8)             S  F  C1 B  C2  caught   [B max, C1 max, C2 #cells]")
for lab in order:
    r = rows[lab]
    eU = [r[(3, R)]["eU"] for R in Rs]
    ea = [r[(3, R)]["ea"] for R in Rs]
    S = any(eU[i] > max(acc_eU[i], 1.5 * clean[(3, Rs[i])]["eU"]) or ea[i] > max(acc_ea[i], 1.5 * clean[(3, Rs[i])]["ea"]) or eU[i] < 0 for i in range(3))
    F = any(r[(3, R)]["nfb"] > clean[(3, R)]["nfb"] for R in Rs)
    C1 = any(r[(d, R)]["c1"] > 1e-8 or r[(d, R)]["c1"] < 0 for d in (3, 2) for R in Rs)
    B = bmax[lab] > 10 * bmax["clean"]
    C2 = any(r[(d, R)]["c2"] > 0 for d in (3, 2) for R in Rs)
    c1m = max(r[(d, R)]["c1"] for d in (3, 2) for R in Rs)
    c2m = sum(r[(3, R)]["c2"] for R in Rs)
    yn = lambda b: "Y" if b else "-"
    caught = S or F or C1 or B or C2
    print("%-5s %s  %s  %s  %s  %s  %s  %s   %-3s  [%.1e %.1e %d]" % (lab, " ".join("%6.3f" % x for x in eU), " ".join("%6.3f" % x for x in ea), yn(S), yn(F), yn(C1), yn(B), yn(C2), "YES" if caught else "NO", bmax[lab], c1m, c2m))
print("--- 2D primary (report only): e_U | e_a at R=3,5,8 ; fallbacks")
for lab in order:
    r = rows[lab]
    print("%-5s %s  %s  fb %s" % (lab, " ".join("%6.3f" % r[(2, R)]["eU"] for R in Rs), " ".join("%6.3f" % r[(2, R)]["ea"] for R in Rs), "/".join(str(r[(2, R)]["nfb"]) for R in Rs)))
