"""
run_cases.py (v2) - create, run and collect SU2 cases for the NACA 0012 surrogate dataset.

What it does
  1. Builds a list of cases (Mach, angle of attack, Reynolds number) from the command line
     or from a CSV file.
  2. Makes one folder per case under runs/, with a run.cfg written from the template.
     Only MACH_NUMBER, AOA, REYNOLDS_NUMBER, MESH_FILENAME and OUTPUT_FILES change (plus the
     iteration settings if you ask); everything else comes from the validated template.
  3. Runs the cases as a queue: several at once (--jobs), each on a few cores (--np).
  4. Optionally warm-starts a case from the converged solution of the nearest finished case
     (--warm-start), which can cut the iterations a lot.
  5. Reads each finished case's history.csv and log.txt and writes one line to results.csv.
  6. Skips cases already in results.csv, so stopping and running again simply continues.

Pausing
  - Clean pause: create a file called STOP in this folder (for example: type nul > STOP).
    No new cases start; the script exits once the running cases finish. Delete STOP and run
    the same command again to carry on.
  - Immediate stop: Ctrl+C. Running cases are killed. With --fixed-iter, a killed case resumes
    from its last saved solution (saved every OUTPUT_WRT_FREQ iterations, 1,000 in the template)
    the next time you run the command; otherwise it starts again from scratch.

Needs: Python 3.8+ (standard library only), SU2_CFD and mpiexec on PATH.
Works the same from Command Prompt and PowerShell.

Examples (run from the folder that holds this script)
  Quick test, 2 short cases:
      python run_cases.py --mach 0.3 --aoa 2 4 --max-iter 200 --runs-dir test_runs --results test_results.csv
  Sweep over Mach, angle and Reynolds number (every combination):
      python run_cases.py --mach 0.3 0.45 --aoa 2 4 6 8 --re 3e6 9e6
  Fixed-length runs for a convergence check (8,000 iterations, no early stop):
      python run_cases.py --mach 0.3 --aoa 6 --max-iter 8000 --start-iter 8000 --runs-dir long_runs --results long_results.csv
  Cases from a file (columns: mach,aoa,re - optional fourth column: grid):
      python run_cases.py --cases cases.csv --warm-start
  The Phase 1 dataset (every case runs exactly 3,000 iterations):
      python run_cases.py --cases cases.csv --template naca0012_template_fast.cfg --fixed-iter 3000
  Show the plan without running anything:
      python run_cases.py --mach 0.3 --aoa 2 4 --dry-run
"""
import argparse
import csv
import datetime
import math
import os
import re
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))

RESULT_FIELDS = ["case_id", "mach", "aoa", "re", "grid", "status", "iterations", "CL", "CD", "CMz",
                 "rms_rho", "nonphysical_states", "warm_start_from", "wall_time_min", "flags",
                 "finished_at"]

# The volume file flow.vtu is left out by default to save disk space; --full-output adds it.
OUTPUT_DEFAULT = "(RESTART, SURFACE_CSV, SURFACE_PARAVIEW)"
OUTPUT_FULL = "(RESTART, PARAVIEW, SURFACE_PARAVIEW, SURFACE_CSV)"

DONE = ("completed", "converged", "max_iter")   # statuses that count as finished

HIGH_DRAG = 0.03   # CD above this at the end of a run is flagged "high drag - likely separated"

# Scales used to measure "nearest finished case" for warm starts
SCALE = {"mach": 0.15, "aoa": 2.0, "logre": math.log(3.0)}


# ----------------------------------------------------------------------------- cases
def case_id(mach, aoa, re_num, grid, default_grid):
    cid = f"M{mach:.3f}_A{aoa:+06.2f}_R{re_num / 1e6:05.2f}M"
    if os.path.abspath(grid) != os.path.abspath(default_grid):
        cid += "_" + os.path.splitext(os.path.basename(grid))[0]
    return cid


def build_cases(args, template_re):
    cases = []
    if args.cases:
        with open(args.cases, newline="") as f:
            for row in csv.DictReader(f):
                row = {k.strip().lower(): (v or "").strip() for k, v in row.items() if k}
                if not row.get("mach"):
                    continue
                re_num = float(row["re"]) if row.get("re") else template_re
                grid = os.path.abspath(row.get("grid") or args.grid)
                cases.append((float(row["mach"]), float(row["aoa"]), re_num, grid))
    if args.mach or args.aoa:
        if not (args.mach and args.aoa):
            sys.exit("Give both --mach and --aoa (every combination is run).")
        for m in args.mach:
            for a in args.aoa:
                for r in (args.re or [template_re]):
                    cases.append((m, a, r, args.grid))
    if not cases:
        sys.exit("No cases. Use --mach and --aoa (and --re), or --cases file.csv")
    seen, unique = set(), []
    for m, a, r, g in cases:
        cid = case_id(m, a, r, g, args.grid)
        if cid not in seen:
            seen.add(cid)
            unique.append({"id": cid, "mach": m, "aoa": a, "re": r, "grid": g})
    return unique


# ----------------------------------------------------------------------------- config
def get_option(text, key):
    m = re.search(rf"^[ \t]*{re.escape(key)}[ \t]*=[ \t]*(.*)$", text, re.MULTILINE)
    return m.group(1).strip() if m else None


def set_option(text, key, value):
    pattern = re.compile(rf"^[ \t]*{re.escape(key)}[ \t]*=.*$", re.MULTILINE)
    line = f"{key}= {value}"
    if pattern.search(text):
        return pattern.sub(lambda _: line, text, count=1)
    return text.rstrip("\n") + "\n" + line + "\n"


def write_cfg(template_text, case, folder, args, warm_from=None, resume_done=0):
    try:
        grid_rel = os.path.relpath(os.path.abspath(case["grid"]), folder)
    except ValueError:                      # grid on another drive (Windows): use the full path
        grid_rel = os.path.abspath(case["grid"])
    grid_rel = grid_rel.replace("\\", "/")
    text = template_text
    text = set_option(text, "MACH_NUMBER", f"{case['mach']:.4f}")
    text = set_option(text, "AOA", f"{case['aoa']:.4f}")
    text = set_option(text, "REYNOLDS_NUMBER", f"{case['re']:.6E}")
    text = set_option(text, "MESH_FILENAME", grid_rel)
    text = set_option(text, "OUTPUT_FILES", OUTPUT_FULL if args.full_output else OUTPUT_DEFAULT)
    if args.max_iter:
        text = set_option(text, "ITER", str(args.max_iter))
    if args.start_iter:
        text = set_option(text, "CONV_STARTITER", str(args.start_iter))
    if args.fixed_iter:                     # every case runs exactly this many iterations in total
        left = args.fixed_iter - resume_done
        text = set_option(text, "ITER", str(left))
        text = set_option(text, "CONV_STARTITER", str(left))
    if resume_done:
        text = set_option(text, "RESTART_SOL", "YES")
        text = set_option(text, "SOLUTION_FILENAME", "solution_flow")
    elif warm_from:
        text = set_option(text, "RESTART_SOL", "YES")
        text = set_option(text, "SOLUTION_FILENAME", "solution_flow")
        text = set_option(text, "CONV_STARTITER", str(args.warm_start_iter))
    else:
        text = set_option(text, "RESTART_SOL", "NO")
    with open(os.path.join(folder, "run.cfg"), "w") as f:
        f.write(text)


# ----------------------------------------------------------------------------- results
def read_results(path):
    if not os.path.exists(path):
        return {}
    with open(path, newline="") as f:
        return {r["case_id"]: r for r in csv.DictReader(f)}


def write_results(path, rows):
    tmp = path + ".tmp"
    with open(tmp, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=RESULT_FIELDS, extrasaction="ignore")
        w.writeheader()
        for r in sorted(rows.values(), key=lambda r: (float(r.get("re") or 0), float(r["mach"]),
                                                        float(r["aoa"]), r["grid"])):
            w.writerow(r)
    os.replace(tmp, path)


def last_history_row(folder):
    path = os.path.join(folder, "history.csv")
    if not os.path.exists(path):
        return None
    with open(path, newline="") as f:
        rows = list(csv.reader(f))
    if len(rows) < 2:
        return None
    head = [h.strip().strip('"').strip() for h in rows[0]]
    for cand in (rows[-1], rows[-2] if len(rows) > 2 else None):
        if cand is not None and len(cand) == len(head):
            return dict(zip(head, [v.strip() for v in cand]))
    return None


def parse_case(case, folder, returncode, minutes, warm_from, fixed_iter=None):
    log = ""
    log_path = os.path.join(folder, "log.txt")
    if os.path.exists(log_path):
        with open(log_path, errors="replace") as f:
            log = f.read()
    tail = log.rsplit("===== resumed from iteration", 1)[-1]   # judge only the latest part of the run
    log_all, log = log, tail
    if "All convergence criteria satisfied" in log:
        status = "converged"
    elif "Maximum number of iterations reached" in log:
        status = "max_iter"
    elif "diverged" in log:
        status = "diverged"
    else:
        status = f"error(code {returncode})"
    nonphys = [int(n) for n in re.findall(r"(\d+) reconstructed states for upwinding are non-physical", log_all)]
    hist = last_history_row(folder) or {}

    def num(key):
        try:
            return float(hist[key])
        except (KeyError, ValueError):
            return None

    it, cl, cd, cm, rho = num("Inner_Iter"), num("CL"), num("CD"), num("CMz"), num("rms[Rho]")
    total_it = None if it is None else read_done(folder) + int(it) + 1
    if fixed_iter and status in ("max_iter", "converged") and total_it == fixed_iter:
        status = "completed"                # ran its fixed number of iterations, as intended
    flags = []
    if status == "max_iter":
        flags.append("hit iteration cap")
    if status not in ("converged", "max_iter", "completed"):
        flags.append("FAILED - see log.txt")
    if nonphys:
        flags.append(f"non-physical states (max {max(nonphys)})")
    if cd is not None and cd > HIGH_DRAG:
        flags.append("high drag - likely separated")
    return {
        "case_id": case["id"], "mach": f"{case['mach']:.4f}", "aoa": f"{case['aoa']:.3f}",
        "re": f"{case['re']:.4E}", "grid": os.path.basename(case["grid"]), "status": status,
        "iterations": "" if total_it is None else str(total_it),
        "CL": "" if cl is None else f"{cl:.6f}", "CD": "" if cd is None else f"{cd:.6f}",
        "CMz": "" if cm is None else f"{cm:.6f}", "rms_rho": "" if rho is None else f"{rho:.2f}",
        "nonphysical_states": str(max(nonphys)) if nonphys else "0",
        "warm_start_from": warm_from or "",
        "wall_time_min": f"{minutes:.1f}", "flags": "; ".join(flags),
        "finished_at": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"),
    }


# ----------------------------------------------------------------------------- warm starts
def distance(case, row):
    try:
        return math.sqrt(((case["mach"] - float(row["mach"])) / SCALE["mach"]) ** 2
                         + ((case["aoa"] - float(row["aoa"])) / SCALE["aoa"]) ** 2
                         + ((math.log(case["re"]) - math.log(float(row["re"]))) / SCALE["logre"]) ** 2)
    except (KeyError, ValueError, TypeError):
        return float("inf")


def pick_warm_start(case, results, args):
    """Nearest converged case on the same grid that still has its restart file."""
    best, best_d = None, float("inf")
    for row in results.values():
        if row.get("status") != "converged" or row.get("grid") != os.path.basename(case["grid"]):
            continue
        src = os.path.join(args.runs_dir, row["case_id"], "restart_flow.dat")
        if not os.path.exists(src):
            continue
        d = distance(case, row)
        if d < best_d:
            best, best_d = row["case_id"], d
    return best if best_d <= args.warm_start_dist else None


# ----------------------------------------------------------------------------- running
def kill_tree(proc):
    if proc.poll() is not None:
        return
    if os.name == "nt":   # mpiexec starts child SU2_CFD processes; /T kills the whole tree
        subprocess.run(["taskkill", "/F", "/T", "/PID", str(proc.pid)],
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    else:
        proc.terminate()


def write_freq(template_text):
    try:
        return int(float(get_option(template_text, "OUTPUT_WRT_FREQ") or 0))
    except ValueError:
        return 0


def read_done(folder):
    try:
        with open(os.path.join(folder, "progress.txt")) as f:
            return int(f.read().strip() or 0)
    except (OSError, ValueError):
        return 0


def prepare_folder(case, args, template_text, results):
    """Set up a case folder. With --fixed-iter, an interrupted case resumes from its last restart file."""
    folder = os.path.join(args.runs_dir, case["id"])
    os.makedirs(folder, exist_ok=True)
    resume_done = 0
    freq = write_freq(template_text)
    hist = os.path.join(folder, "history.csv")
    restart = os.path.join(folder, "restart_flow.dat")
    failed_before = case["id"] in results and results[case["id"]].get("status") not in DONE
    if (args.fixed_iter and not args.rerun and not failed_before and freq > 0
            and os.path.exists(hist) and os.path.exists(restart)):
        last = last_history_row(folder)
        try:
            ran = int(float(last["Inner_Iter"])) + 1 if last else 0
        except (KeyError, ValueError):
            ran = 0
        saved = (ran // freq) * freq            # iterations covered by the last restart file written
        done_before = read_done(folder)
        if saved > 0 and done_before + saved < args.fixed_iter:
            resume_done = done_before + saved
            part = 1
            while os.path.exists(os.path.join(folder, f"history_part{part}.csv")):
                part += 1
            os.replace(hist, os.path.join(folder, f"history_part{part}.csv"))
            shutil.copyfile(restart, os.path.join(folder, "solution_flow.dat"))
            with open(os.path.join(folder, "progress.txt"), "w") as f:
                f.write(str(resume_done))
    if not resume_done:
        for old in ("history.csv", "log.txt", "solution_flow.dat", "progress.txt"):   # fresh start
            if os.path.exists(os.path.join(folder, old)):
                os.remove(os.path.join(folder, old))
        for name in os.listdir(folder):
            if name.startswith("history_part"):
                os.remove(os.path.join(folder, name))
    warm_from = None
    if args.warm_start and not resume_done:
        warm_from = pick_warm_start(case, results, args)
        if warm_from:
            shutil.copyfile(os.path.join(args.runs_dir, warm_from, "restart_flow.dat"),
                            os.path.join(folder, "solution_flow.dat"))
    write_cfg(template_text, case, folder, args, warm_from, resume_done)
    return folder, warm_from, resume_done


def start_case(case, folder, args, su2, mpiexec, warm_from, resume_done=0):
    cmd = [su2, "run.cfg"] if args.np <= 1 else [mpiexec, "-n", str(args.np), su2, "run.cfg"]
    log = open(os.path.join(folder, "log.txt"), "a" if resume_done else "w")
    if resume_done:
        log.write(f"\n===== resumed from iteration {resume_done} =====\n")
        log.flush()
    proc = subprocess.Popen(cmd, cwd=folder, stdout=log, stderr=subprocess.STDOUT)
    return {"case": case, "folder": folder, "proc": proc, "log": log, "t0": time.time(),
            "warm_from": warm_from}


def summary(results):
    """Per Reynolds number and Mach: CL and CD against angle, marking where lift stops rising."""
    groups = {}
    for r in results.values():
        if r["CL"]:
            groups.setdefault((r.get("re") or "", r["mach"]), []).append(r)
    if not groups:
        return
    print("\nSummary (* = lift no longer rising: at or past maximum lift)")
    for (re_s, m) in sorted(groups, key=lambda k: (float(k[0] or 0), float(k[1]))):
        rows = sorted(groups[(re_s, m)], key=lambda r: float(r["aoa"]))
        re_txt = f"Re {float(re_s) / 1e6:.2f} million, " if re_s else ""
        print(f"  {re_txt}Mach {float(m):.3f}")
        prev_cl, first_slope = None, None
        for i, r in enumerate(rows):
            cl, a = float(r["CL"]), float(r["aoa"])
            mark = ""
            if prev_cl is not None:
                slope = (cl - prev_cl) / max(a - float(rows[i - 1]["aoa"]), 1e-9)
                if first_slope is None:
                    first_slope = slope
                elif slope <= 0 or slope < 0.5 * first_slope:
                    mark = " *"
            prev_cl = cl
            print(f"    {a:6.2f} deg   CL {cl:8.4f}   CD {float(r['CD']):.5f}   {r['status']}{mark}"
                  + (f"   [{r['flags']}]" if r["flags"] else ""))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--mach", type=float, nargs="+", help="Mach numbers")
    p.add_argument("--aoa", type=float, nargs="+", help="angles of attack in degrees")
    p.add_argument("--re", type=float, nargs="+", help="Reynolds numbers, e.g. 3e6 6e6 9e6 (default: template value)")
    p.add_argument("--cases", help="CSV file with columns mach,aoa,re[,grid]")
    p.add_argument("--template", default=os.path.join(HERE, "configs", "naca0012_template.cfg"))
    p.add_argument("--grid", default=os.path.join(HERE, "grids", "n0012_897-257.su2"))
    p.add_argument("--runs-dir", default=os.path.join(HERE, "runs"))
    p.add_argument("--results", default=os.path.join(HERE, "results.csv"))
    p.add_argument("--jobs", type=int, default=4, help="cases running at once (default 4)")
    p.add_argument("--np", type=int, default=2, help="cores per case (default 2; 1 = no mpiexec)")
    p.add_argument("--max-iter", type=int, help="override ITER (iteration cap)")
    p.add_argument("--start-iter", type=int, help="override CONV_STARTITER (earliest allowed stop)")
    p.add_argument("--fixed-iter", type=int,
                   help="run every case for exactly this many iterations (no early stop); enables resume")
    p.add_argument("--warm-start", action="store_true",
                   help="start each case from the nearest converged case's solution")
    p.add_argument("--warm-start-iter", type=int, default=1500,
                   help="earliest allowed stop for warm-started cases (default 1500)")
    p.add_argument("--warm-start-dist", type=float, default=1.5,
                   help="only warm-start from a case this close (scaled distance, default 1.5)")
    p.add_argument("--full-output", action="store_true", help="also write the volume file flow.vtu")
    p.add_argument("--rerun", action="store_true", help="run cases again even if already in results.csv")
    p.add_argument("--dry-run", action="store_true", help="show the plan, run nothing")
    p.add_argument("--su2", default="SU2_CFD", help="SU2_CFD executable (default: found on PATH)")
    args = p.parse_args()

    args.grid = os.path.abspath(args.grid)
    args.runs_dir = os.path.abspath(args.runs_dir)
    with open(args.template) as f:
        template_text = f.read()
    template_re = float(get_option(template_text, "REYNOLDS_NUMBER") or 6e6)
    cases = build_cases(args, template_re)
    for c in cases:
        if not os.path.exists(c["grid"]):
            sys.exit(f"Grid file not found: {c['grid']}\n"
                     "Put n0012_897-257.su2 in the grids folder, or point to a grid with --grid.")

    su2 = shutil.which(args.su2)
    mpiexec = shutil.which("mpiexec")
    if not args.dry_run:
        if not su2:
            sys.exit("SU2_CFD not found on PATH. Check the SU2_RUN / Path setup.")
        if args.np > 1 and not mpiexec:
            sys.exit("mpiexec not found. Install MS-MPI, or use --np 1.")

    results = read_results(args.results)
    # finished cases are skipped; cases that failed (for example after a power cut) are retried
    todo = [c for c in cases if args.rerun or results.get(c["id"], {}).get("status") not in DONE]
    os.makedirs(args.runs_dir, exist_ok=True)
    print(f"{len(cases)} cases: {len(todo)} to run, {len(cases) - len(todo)} already finished in "
          f"{os.path.basename(args.results)}")
    print(f"{args.jobs} at a time, {args.np} cores each, grid {os.path.basename(args.grid)}"
          + (", warm starts on" if args.warm_start else "") + f". Results: {args.results}")
    if args.dry_run:
        for c in todo:
            print(f"  would run {c['id']}  (Mach {c['mach']}, {c['aoa']} deg, Re {c['re']:.3g}, "
                  f"{os.path.basename(c['grid'])})")
        return

    stop_file = os.path.join(HERE, "STOP")
    if os.path.exists(stop_file):
        sys.exit("A STOP file is present in the pipeline folder. Delete it to run cases.")
    print(f"To pause cleanly: create a file called STOP in {HERE} "
          "(running cases finish, then the script exits).")
    queue, running, done = list(todo), [], 0
    t_start = time.time()
    stopping = False
    try:
        while queue or running:
            if not stopping and os.path.exists(stop_file):
                stopping = True
                print(f"  STOP file found: no new cases will start; waiting for {len(running)} running case(s).")
            while queue and len(running) < args.jobs and not stopping:
                c = queue.pop(0)
                folder, warm_from, resume_done = prepare_folder(c, args, template_text, results)
                running.append(start_case(c, folder, args, su2, mpiexec, warm_from, resume_done))
                print(f"  started  {c['id']}" + (f"  (warm start from {warm_from})" if warm_from else "")
                      + (f"  (resuming at iteration {resume_done})" if resume_done else ""))
            if stopping and not running:
                print(f"\nPaused: {done} case(s) finished this session, {len(queue)} left. "
                      "Delete the STOP file and run the same command to continue.")
                return
            time.sleep(5)
            for job in list(running):
                code = job["proc"].poll()
                if code is None:
                    continue
                job["log"].close()
                running.remove(job)
                done += 1
                row = parse_case(job["case"], job["folder"], code, (time.time() - job["t0"]) / 60,
                                 job["warm_from"], args.fixed_iter)
                results[row["case_id"]] = row
                write_results(args.results, results)
                print(f"  [{done}/{len(todo)}] {row['case_id']}: {row['status']}, {row['iterations']} it, "
                      f"CL {row['CL']}, CD {row['CD']}, {row['wall_time_min']} min"
                      + (f"  <-- {row['flags']}" if row["flags"] else ""))
    except KeyboardInterrupt:
        print("\nStopping: killing running cases."
              + (" They resume from their last saved solution next time." if args.fixed_iter
                 else " They start again from scratch next time."))
        for job in running:
            kill_tree(job["proc"])
            job["log"].close()
        sys.exit(1)

    print(f"\nAll done in {(time.time() - t_start) / 60:.1f} min.")
    summary({k: v for k, v in results.items() if k in {c["id"] for c in cases}})


if __name__ == "__main__":
    main()
