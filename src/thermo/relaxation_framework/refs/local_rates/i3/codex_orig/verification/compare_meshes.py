import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def monitor_rows(run, name):
    path, = (run / "monitor").glob(f"*_{name}")
    return [
        [float(value) for value in line.split()]
        for line in path.read_text().splitlines()
        if line.split() and line.split()[0].isdigit()
    ]


def compare():
    case = Path(__file__).resolve().parents[1]
    results = []
    for cpd in (128, 256, 1024):
        run = case / "runs" / f"cpd{cpd}"
        nusselt = monitor_rows(run, "nusselt")
        conservation = monitor_rows(run, "conservation")
        step, time, reynolds, nu_drop, nu_ref, coverage, heat = nusselt[-1]
        if time != conservation[-1][1] or any(row[-1] for row in conservation):
            raise ValueError(f"Check conservation and MT failures at {cpd} CPD")
        results.append((cpd, int(step), time, reynolds, nu_drop, nu_ref, nu_drop / nu_ref, coverage, heat))
    if len({row[2] for row in results}) != 1:
        raise ValueError("Meshes ended at different physical times")
    with (case / "verification" / "mesh_comparison.csv").open("w", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(("CPD", "steps", "time_s", "Re_D", "Nu_D", "Nu_CB", "Nu_D/Nu_CB", "active_area_fraction", "heat_W"))
        writer.writerows(results)
    figure, axes = plt.subplots(figsize=(5.2, 3.4), layout="constrained")
    cpd = [row[0] for row in results]
    axes.semilogy(cpd, [row[4] for row in results], "o-", label="MT heat exchange")
    axes.semilogy(cpd, [row[5] for row in results], "--", label="Churchill–Bernstein (steady)")
    axes.set_xscale("log", base=2)
    axes.set_xticks(cpd, labels=[str(value) for value in cpd])
    axes.set(xlabel="Cells per drop diameter", ylabel="Perimeter-averaged Nusselt number",
             title=f"Impulsive crossflow at t = {results[0][2]:.2g} s")
    axes.legend(frameon=False)
    figure.savefig(case / "verification" / "mesh_comparison.pdf")


if __name__ == "__main__":
    compare()
