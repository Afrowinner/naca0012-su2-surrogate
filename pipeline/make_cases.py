"""make_cases.py - write cases.csv for the Phase 1 dataset (NACA 0012, NASA 897x257 grid).

Points are spread evenly through the attached-flow region with a scrambled Sobol sequence:
  Mach number      0.15 to 0.60 (uniform)
  angle of attack  0 deg to alpha_max(Mach) (uniform over the allowed region)
  Reynolds number  3 to 9 million (uniform in log Re)
alpha_max(Mach) = 8 deg up to Mach 0.45, then falls 20 deg per unit Mach to 5 deg at Mach 0.60
(from the stall-boundary sweeps of 23 and 25 Nov 2026; it does not depend on Re in this range).
Negative angles are not needed: the airfoil is symmetric, so CL(-a) = -CL(a), CD(-a) = CD(a).
The file is in Sobol order, so any first part of it is itself spread evenly: stopping the run
early still leaves a balanced dataset.

Usage: python make_cases.py [number_of_cases] [seed]     (defaults 800, 2026)
"""
import csv, math, sys
from scipy.stats import qmc

N = int(sys.argv[1]) if len(sys.argv) > 1 else 800
SEED = int(sys.argv[2]) if len(sys.argv) > 2 else 2026
M_MIN, M_MAX, A_CAP, RE_MIN, RE_MAX = 0.15, 0.60, 8.0, 3e6, 9e6


def alpha_max(m):
    return A_CAP if m <= 0.45 else A_CAP - 20.0 * (m - 0.45)


sob = qmc.Sobol(d=3, scramble=True, seed=SEED)
rows, seen = [], set()
while len(rows) < N:
    for u in sob.random(256):
        m = round(M_MIN + u[0] * (M_MAX - M_MIN), 3)
        a = round(u[1] * A_CAP, 2)
        if a > alpha_max(m):
            continue                       # outside the attached-flow region
        re_num = round(math.exp(math.log(RE_MIN) + u[2] * math.log(RE_MAX / RE_MIN)), -4)
        key = (m, a, round(re_num / 1e6, 2))
        if key in seen:
            continue
        seen.add(key)
        rows.append((m, a, re_num))
        if len(rows) == N:
            break

with open("cases.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["mach", "aoa", "re"])
    for m, a, r in rows:
        w.writerow([f"{m:.3f}", f"{a:.2f}", f"{r:.0f}"])
print(f"wrote cases.csv: {len(rows)} cases")
