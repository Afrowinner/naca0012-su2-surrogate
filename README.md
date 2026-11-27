# Airfoil aerodynamics surrogate: validated SU2 data pipeline

A machine-learning surrogate that predicts an airfoil's lift, drag and pitching moment from
**Mach number, angle of attack and Reynolds number** in milliseconds, instead of the 1 to 2 hours
a full CFD simulation takes on a laptop.

A surrogate can only be as accurate as the data it learns from. So this repository is mostly
about getting the data right: validating the CFD solver against NASA's published results, finding
where steady CFD stops being trustworthy, and generating an evenly spread dataset automatically.

**Status (November 2026):** solver validated, pipeline built, 800-case Phase 1 dataset running.
Surrogate training starts once the first ~400 cases are done.

## Phase 1 scope

| Input | Range |
| --- | --- |
| Airfoil | NACA 0012 (NASA's sharp-trailing-edge definition) |
| Mach number | 0.15 to 0.60 |
| Angle of attack | 0° up to a Mach-dependent stall limit (8° up to Mach 0.45, falling to 5° at Mach 0.60) |
| Reynolds number | 3 to 9 million |

Outputs: lift (CL), drag (CD) and pitching moment (CM) coefficients, plus surface pressure.

## Method

- **Solver:** [SU2](https://su2code.github.io/), compressible RANS with the Spalart-Allmaras
  turbulence model, fully turbulent.
- **Grid:** NASA Turbulence Modeling Resource 897×257 C-grid, far field 500 chords away.
- **Numerics:** Roe scheme with low-Mach correction, no slope limiter, adaptive CFL up to 2,000.
- **Dataset:** 800 points from a scrambled Sobol sequence, uniform in Mach, angle (inside the stall
  limit) and log(Re). The airfoil is symmetric, so negative angles come free by mirroring.
- **Automation:** `run_cases.py` builds a folder and config per case from one validated template,
  runs a queue (4 cases × 2 cores), collects results into one CSV, and supports pause and resume.

## Validation

### Getting drag right

The first runs over-predicted drag by 40 to 70%. Changing one thing at a time against NASA's
reference isolated three causes: our own mesh, numerical dissipation of the Roe scheme at low Mach,
and a slope limiter that added error in smooth flow.

![Drag error through the debugging steps](docs/figures/drag_debugging.png)

### Against NASA's reference (Mach 0.15, Re 6 million)

| Angle | Grid | SU2 CL | NASA CL | SU2 CD | NASA CD |
| --- | --- | --- | --- | --- | --- |
| 0° | 449×129 | 0.000 | 0 | 0.00822 | 0.00819 |
| 10° | 449×129 | 1.0955 | 1.0909 | 0.01351 | 0.01231 |
| 10° | 897×257 | 1.1015 | 1.0909 | 0.01276 | 0.01231 |
| 15° | 449×129 | 1.532 | 1.5461 | 0.02434 | 0.02124 |

NASA values are CFL3D from the [TMR NACA 0012 validation case](https://turbmodels.larc.nasa.gov/naca0012_val.html);
seven independent codes agree within 1% in lift and 4% in drag.

![Mach 0.15 validation](docs/figures/validation_mach015.png)

### Where steady CFD can be trusted

Sweeps at Mach 0.3 to 0.6 and Reynolds numbers 3 to 9 million found where shocks and separation
set in (drag doubling, a sharp nose-down moment). Steady RANS is unreliable past that point, so the
dataset stays below it. The limit turned out to depend on Mach but not on Reynolds number in this range.

![Sampling region and stall boundary](docs/figures/sampling_region.png)

### Convergence and cost

On the fine grid, drag keeps creeping down for thousands of iterations. Multigrid diverged without
a limiter; a larger CFL ceiling with a stronger linear solver reached the same drag about 1.35×
sooner and stayed stable up to Mach 0.6. Every dataset case runs exactly 3,000 iterations, so the
remaining bias (about 1% high) is consistent across cases.

![Convergence on the fine grid](docs/figures/convergence.png)

## Known limitations

- The surrogate learns SU2, not reality: drag is about 2 to 4% high from the grid and about 1% from
  the fixed iteration count. SA turbulence modelling is weakest near stall, which is excluded.
- Validated against NASA's CFD reference only at Mach 0.15; higher-Mach results pass plausibility
  checks (lift-slope rise close to compressibility theory) but are not yet compared with wind-tunnel data.
- One airfoil. Varying the shape needs a new meshing approach (our own generator was retired because
  its meshes could not run without a limiter).

## Repository layout

```
pipeline/
    run_cases.py          create, run and collect SU2 cases (queue, pause, resume)
    make_cases.py         write the Sobol case list
    configs/              validated SU2 templates (standard and fast)
    tools/coarsen.py      make NASA's 449x129 grid from the 897x257 one
    tools/get_grid.py     download NASA's 897x257 grid in SU2 format
    grids/                grid files go here (not committed)
data/
    cases.csv             the 800 Phase 1 cases
    validation/           Mach 0.15 and Mach 0.6 results, debugging steps
    sweeps/               stall-boundary sweeps
    convergence/          convergence checks (histories thinned to every 10th iteration)
docs/
    validation.md         the full validation story, step by step
    figures/              figures in this README
scripts/make_figures.py   regenerates the figures from data/
```

## Running it

Needs SU2 with MPI (8.x), Microsoft MPI on Windows, and Python 3.8+ with numpy, scipy and matplotlib.

```
python pipeline/tools/get_grid.py
python pipeline/run_cases.py --mach 0.3 --aoa 2 4 --max-iter 200 --runs-dir test_runs --results test_results.csv
python pipeline/run_cases.py --cases data/cases.csv --template pipeline/configs/naca0012_template_fast.cfg --fixed-iter 3000
```

To pause, create a file named `STOP` in `pipeline/`; running cases finish and the script exits.
Run the same command again to continue. `python pipeline/run_cases.py --help` lists every option.

## Roadmap

1. Finish the 800-case dataset; check surrogate errors at ~400 cases and target the rest where errors are largest.
2. XFOIL baseline at the same points, the speed and accuracy bar to beat.
3. Train and evaluate the surrogate on held-out cases.
4. Extend to Mach 0.7+ (transonic) and to other airfoil shapes.

## References

- NASA Turbulence Modeling Resource, 2D NACA 0012 airfoil validation case: https://turbmodels.larc.nasa.gov/naca0012_val.html
- SU2 TestCases repository (NASA grids in SU2 format): https://github.com/su2code/TestCases
- McCroskey, W. J., *A Critical Assessment of Wind Tunnel Results for the NACA 0012 Airfoil*, AGARD CP-429, 1987.
