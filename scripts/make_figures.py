"""Draw the README figures from the CSV files in data/.  Usage: python scripts/make_figures.py"""
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIG = os.path.join(ROOT, "docs", "figures")
os.makedirs(FIG, exist_ok=True)
BLUE, GREY, LIGHT, RED = "#2563eb", "#6b7280", "#d1d5db", "#dc2626"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})


def rows(path):
    with open(os.path.join(ROOT, path), newline="") as f:
        return list(csv.DictReader(f))


# 1. Drag error at 10 deg through the debugging steps -------------------------------------
d = rows("data/validation/drag_debugging_10deg.csv")
fig, ax = plt.subplots(figsize=(7.5, 3.6))
err = [float(r["drag_error_vs_nasa_pct"]) for r in d]
labels = [r["setup"] for r in d]
y = range(len(d))[::-1]
ax.barh(list(y), err, color=[LIGHT] * (len(d) - 1) + [BLUE], height=0.6)
for yi, e in zip(y, err):
    ax.text(e + 0.6, yi, f"+{e:.1f}%", va="center")
ax.set_yticks(list(y))
ax.set_yticklabels(labels)
ax.axvline(4, color=GREY, ls="--", lw=1)
ax.text(4.6, 0.5, "NASA code-to-code spread (4%)", color=GREY, fontsize=8)
ax.set_xlabel("Drag error vs NASA SA reference at 10° (%)")
ax.set_title("Drag error at 10° from +40% to +3.7%", loc="left")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "drag_debugging.png"), dpi=160)

# 2. Mach 0.15 validation -------------------------------------------------------------------
v = rows("data/validation/mach015_vs_nasa.csv")
fig, axs = plt.subplots(1, 2, figsize=(8, 3.3))
styles = {("NASA SA reference (CFL3D)", "897x257"): dict(marker="s", color=GREY, ms=8, label="NASA SA reference"),
          ("SU2 (this project)", "449x129"): dict(marker="o", color=BLUE, ms=6, mfc="white", label="SU2, 449×129 grid"),
          ("SU2 (this project)", "897x257"): dict(marker="o", color=BLUE, ms=6, label="SU2, 897×257 grid")}
for key, st in styles.items():
    pts = [r for r in v if (r["source"], r["grid"]) == key]
    for ax, q in zip(axs, ("CL", "CD")):
        ax.plot([float(r["aoa"]) for r in pts], [float(r[q]) for r in pts], ls="none", **st)
axs[0].set_ylabel("CL")
axs[1].set_ylabel("CD")
for ax in axs:
    ax.set_xlabel("Angle of attack (°)")
axs[1].legend(frameon=False, fontsize=8)
fig.suptitle("Mach 0.15, Re 6 million: lift within 1%, drag within 4% of NASA on the fine grid", x=0.02, ha="left")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "validation_mach015.png"), dpi=160)

# 3. Sampling region and stall evidence -----------------------------------------------------
fig, ax = plt.subplots(figsize=(9.5, 4.2))
cases = rows("data/cases.csv")
ax.scatter([float(r["mach"]) for r in cases], [float(r["aoa"]) for r in cases], s=6, color=LIGHT,
           label="800 dataset cases (Sobol)", zorder=1)
ms = [0.15, 0.45, 0.60]
ax.plot(ms, [8, 8, 5], color=BLUE, lw=2, label="angle limit used", zorder=2)
pts = []
for r in rows("data/sweeps/stall_sweep_M030_M045_Re6M.csv") + rows("data/sweeps/stall_boundary_Re3_6_9M.csv"):
    pts.append((float(r["mach"]), float(r["aoa"]), float(r["CD"])))
for r in rows("data/validation/mach060_alpha_sweep.csv"):
    pts.append((0.6, float(r["aoa"]), float(r["CD"])))
att = [(m, a) for m, a, cd in pts if cd <= 0.02]
sep = [(m, a) for m, a, cd in pts if cd > 0.02]
ax.scatter(*zip(*att), marker="o", facecolor="white", edgecolor=GREY, s=36, label="SU2 run: attached (CD ≤ 0.02)", zorder=3)
ax.scatter(*zip(*sep), marker="x", color=RED, s=40, label="SU2 run: shock / separated (CD > 0.02)", zorder=3)
ax.set_xlabel("Mach number")
ax.set_ylabel("Angle of attack (°)")
ax.set_ylim(-0.3, 16)
ax.set_title("Dataset stays below the Mach-dependent stall boundary", loc="left")
ax.legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1.0))
fig.tight_layout()
fig.savefig(os.path.join(FIG, "sampling_region.png"), dpi=160)

# 4. Convergence: drag vs wall-clock time, standard vs fast settings (Mach 0.3) -------------
h = rows("data/convergence/histories_897_aoa6_Re6M.csv")
sec = {"standard": 136.0 * 60 / 8000, "fast": 100.0 * 60 / 3000}   # measured seconds per iteration
fig, ax = plt.subplots(figsize=(7, 3.4))
for tmpl, col, lab in (("standard", GREY, "standard settings"), ("fast", BLUE, "fast settings (CFL 2000, stronger linear solver)")):
    pts = [r for r in h if r["template"] == tmpl and r["mach"] == "0.30" and int(r["iteration"]) * sec[tmpl] / 60 >= 20]
    ax.plot([int(r["iteration"]) * sec[tmpl] / 60 for r in pts], [float(r["CD"]) for r in pts], color=col, lw=2, label=lab)
ax.set_xlabel("Wall-clock time on the laptop (minutes)")
ax.set_ylabel("CD")
ax.set_title("Mach 0.3, 6°, 897×257 grid: drag is still creeping down after 2 hours", loc="left")
ax.legend(frameon=False, fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "convergence.png"), dpi=160)
print("figures written to", FIG)
