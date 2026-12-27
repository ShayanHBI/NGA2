"""Fault matrix from the raw MUT lines of run_mut.sh: which of U1, U2, T4, T5 fail (catch the fault)."""
import sys
rows = {}
for line in open(sys.argv[1]):
    p = line.split()
    if len(p) >= 4 and p[0] == "MUT":
        label, drv, flag = p[1], p[2], p[-1]
        if drv == "UNITS":
            continue
        rows.setdefault(label, {})[drv] = flag.split("=")[1]
desc = {"clean": "none (baseline)", "F1": "cap with max(C1,C2)", "F2": "cap without /dim", "F3": "Q with 1/Cl only",
        "F4": "face flux, same sign to both cells", "F5": "exchange with start temperatures",
        "F1p": "M4 I-face cap with C of ifc cell", "F2p": "M4 I-face cap without /dim", "F4p": "M4 I-face flux same sign",
        "F4e": "M4 E-face flux same sign", "F6p": "M4 I-face with no cap at all", "F5p": "M4 exchange with T-hat instead of b/a"}
print("== Fault matrix (CAUGHT = the check fails with the fault planted)")
print("%-6s %-38s %-8s %-8s %-8s %-8s %-8s %-8s" % ("fault", "description", "U1", "U2", "T4", "T5", "T4M4", "T5M4"))
for label in ["clean", "F1", "F2", "F3", "F4", "F5", "F1p", "F2p", "F4p", "F4e", "F5p", "F6p"]:
    r = rows.get(label, {})
    out = []
    for d in ["U1", "U2", "T4", "T5", "T4M4", "T5M4"]:
        v = r.get(d, "?")
        out.append("pass" if v == "T" else ("CAUGHT" if v == "F" else "?"))
    print("%-6s %-38s %-8s %-8s %-8s %-8s %-8s %-8s" % (label, desc[label], *out))
