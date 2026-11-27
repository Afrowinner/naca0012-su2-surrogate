# Validation: how the SU2 setup was checked, step by step

This is the condensed record of how the solver setup was validated before generating any training
data (13 to 26 November 2026). Each step changed one thing and was judged against a reference.

## 1. Install check: turbulent flat plate

SU2's turbulent flat plate tutorial (Mach 0.2, Re 5 million per metre, SA model) reproduced NASA's
skin-friction reference within about 1% along the plate. Lesson: small meshes parallelise poorly
(4 cores gave about 1.6× speed-up), so later work runs several cases side by side on 2 cores each.

## 2. The test case

NASA TMR case 2DN00: NACA 0012 (sharp trailing edge), Mach 0.15, Re 6 million, 0°, 10° and 15°,
fully turbulent. Target: NASA's SA results from seven codes on the 897×257 grid (CFL3D: CL 1.0909
and CD 0.01231 at 10°). Wind-tunnel data (Ladson, tripped) is used for validation only; SA is known
to over-predict lift near stall (about 1.55 against 1.49 at 15°).

## 3. Finding the drag error

| # | What changed | Result | Lesson |
| --- | --- | --- | --- |
| 1 | Own Gmsh hybrid mesh (quad boundary layer, triangles), Roe scheme with limiter | 0°: CD 0.0144, 75% high, residual stalled | Something systematic is wrong |
| 2 | Same run, 30,000 more iterations | CD 0.0139 and steady; a wake momentum check gave the same | Converged is not correct: the extra drag is in the flow |
| 3 | Two settings changed at once | Diverged | Change one thing at a time |
| 4 | Inviscid run on the same mesh (drag must be zero) | Roe gave CD 0.0069; with `LOW_MACH_CORR` 0.0014 | At Mach 0.15 the Roe scheme adds artificial drag |
| 5 | Own structured C-mesh generator, low-Mach correction | 0°: CD 0.00847 (+3%), mesh-independent | 0° fixed, but 10° and 15° still 18 to 30% high |
| 6 | NASA's own grid (449×129, made from 897×257), same settings | 10°: CD 0.01423 (+16%) | The settings, not just the mesh, were wrong |
| 7 | NASA grid, slope limiter off | 10°: CL 1.094, CD 0.01346, residual to −7.5 | The limiter was adding drag; our own mesh could not run without it |
| 8 | NASA 897×257 grid | 10°: CL 1.1015, CD 0.01276 (+3.7%) | Inside NASA's 4% code-to-code drag spread |

The 449×129 grid was made by taking every other point of the 897×257 grid; repeating the step
reproduced NASA's official 225×65 grid exactly, confirming the method.

## 4. Higher Mach and the stall boundary

At Mach 0.6 the setup still converged without a limiter. Lift rose about 1.3× faster per degree than
at Mach 0.15 (compressibility theory predicts about 1.25×), but shock-induced separation set in near
6°. Sweeps at Mach 0.3, 0.45, 0.55 and 0.6 and at Re 3, 6 and 9 million gave the dataset's angle
limit: 8° up to Mach 0.45, falling to 5° at Mach 0.6, the same at every Reynolds number in range.

## 5. Convergence and cost

| Check | Finding |
| --- | --- |
| 449×129 grid, 3,000 vs 8,000 iterations | Lift changed ≤ 0.15%, drag fell 0.5 to 1% |
| 897×257 grid, 8,000 iterations | Drag still falling; 2% above its 8,000-iteration value at 3,000 |
| Multigrid | Diverged within 300 iterations without a limiter |
| Larger CFL ceiling + stronger linear solver | Same drag about 1.35× sooner on the fine grid, stable to Mach 0.6 |
| Warm start from a neighbouring case | Only about 15% fewer iterations |

Decision: the fine grid with the faster settings, every case run for exactly 3,000 iterations. The
remaining drag bias (about 1% high) is the same direction in every case, which matters more for
training than its size.

## 6. Dataset design

800 points from a scrambled Sobol sequence inside the attached-flow region, uniform in Mach and angle
and in log(Re). The list is in Sobol order, so any first part of it is itself evenly spread. At about
400 cases a first surrogate will show where errors are largest; the remaining cases may then be
redirected to those regions.
