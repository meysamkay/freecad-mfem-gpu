"""Compare complete structural, Coulomb contact and thermoelastic jobs."""

import argparse
import copy
import json
import math
import os
from pathlib import Path
import shutil
import signal
import statistics
import subprocess
import sys
import threading
import time


ROOT = Path(__file__).resolve().parents[1]
CASE_NAMES = ("structure", "friction", "thermal")
FRICTION = ROOT / "results/w20d4-cuda-38JVPH/cuda-host/history.job.json"
THERMAL = ROOT / "results/w32d4-host-fix-WWtOQX/cpu-tests/curved-diffusion.job.json"


def read(path):
    return json.loads(path.read_text())


def write(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def thermal_tiles(base, count):
    """Repeat the qualified curved transient cell as independent subdomains."""
    result = copy.deepcopy(base)
    keys = ("nodes", "elements", "boundary_faces", "dirichlet", "loads")
    for key in keys:
        result[key] = []
    heat = result["thermoelastic"]["heat_loads_W"] = []
    for tile in range(count):
        offset = tile * len(base["nodes"])
        result["nodes"].extend([x + 2 * tile, y, z] for x, y, z in base["nodes"])
        for key in ("elements", "boundary_faces"):
            result[key].extend(dict(row, nodes=[n + offset for n in row["nodes"]]) for row in base[key])
        for key in ("dirichlet", "loads"):
            result[key].extend(dict(row, node=row["node"] + offset) for row in base[key])
        heat.extend(dict(row, node=row["node"] + offset) for row in base["thermoelastic"]["heat_loads_W"])
    return result


def prepare(directory):
    sys.path.insert(0, str(ROOT / "examples"))
    from generate import block

    directory.mkdir(parents=True, exist_ok=False)
    jobs = (block(n=12, mode="tension", stretch=1.1), read(FRICTION), thermal_tiles(read(THERMAL), 64))
    for name, job in zip(CASE_NAMES, jobs, strict=True):
        for mode in ("cpu", "cuda"):
            write(directory / f"{name}-{mode}.json",
                  dict(job, device=mode) if name != "thermal" else job)


def physical_cores():
    available = os.sched_getaffinity(0)
    cores = {}
    rows = subprocess.check_output(["lscpu", "-p=CPU,CORE,SOCKET"], text=True)
    for row in rows.splitlines():
        if not row.startswith("#"):
            cpu, core, socket = (int(field) for field in row.split(","))
            if cpu in available:
                cores.setdefault((socket, core), cpu)
    assert len(cores) >= 2, "The benchmark requires two available physical CPU cores"
    return list(cores.values())


def monitor_process(pid, executable_name, state, stopped):
    status_file = Path(f"/proc/{pid}/status")
    while not stopped.is_set():
        try:
            status = dict(line.split(":", 1) for line in status_file.read_text().splitlines()
                          if ":" in line)
            if status["Name"].strip() == executable_name[:15] and "VmHWM" in status:
                state[0] = max(state[0], int(status["Threads"]))
                state[1] = max(state[1], int(status["VmHWM"].split()[0]))
        except (FileNotFoundError, ProcessLookupError, StopIteration):
            return
        stopped.wait(0.001)


def monitor_gpu(process, usage):
    for line in process.stdout:
        fields = line.strip().split(",")
        if len(fields) == 2 and all(field.strip().isdigit() for field in fields):
            pid, mib = map(int, fields)
            usage[pid] = max(usage.get(pid, 0), mib)


def measure(executable, name, mode, threads, cores, job, run_directory, gpu_usage):
    run_directory.mkdir(parents=True)
    result_file = run_directory / "result.json"
    env = os.environ.copy()
    for key in ("MFEM_DEVICE", "MFEM_MEMORY", "OMP_DYNAMIC", "OMP_PROC_BIND",
                "OMP_PLACES", "OMP_NUM_THREADS", "GOMP_CPU_AFFINITY"):
        env.pop(key, None)
    if threads:
        env.update(MFEM_DEVICE="omp", OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="FALSE",
                   OMP_PROC_BIND="close", OMP_PLACES="cores")
    command = [shutil.which("taskset"), "-c", ",".join(map(str, cores)), str(executable)]
    if name == "thermal":
        command.append(mode)
    command.extend(map(str, (job, result_file)))
    stopped = threading.Event()
    observed = [0, 0]
    with (run_directory / "solver.log").open("w") as log:
        start = time.perf_counter()
        process = subprocess.Popen(command, close_fds=False, env=env, stdout=log, stderr=subprocess.STDOUT)
        worker = threading.Thread(target=monitor_process,
                                  args=(process.pid, executable.name, observed, stopped))
        timeout = threading.Timer(120, os.kill, args=(process.pid, signal.SIGKILL))
        worker.start()
        timeout.start()
        # wait4 reports memory and CPU time for this exact trial, rather than
        # the cumulative high-water mark of all children of the harness.
        _, status, usage = os.wait4(process.pid, 0)
        elapsed = time.perf_counter() - start
        timeout.cancel()
        process.returncode = os.waitstatus_to_exitcode(status)
        stopped.set()
        worker.join()
    assert process.returncode == 0, (process.returncode, run_directory / "solver.log")
    if mode == "cuda":
        # Polling is a lower bound on peak per-process framebuffer use.
        for _ in range(5):
            if gpu_usage.get(process.pid, 0) > 0:
                break
            time.sleep(0.02)
        assert gpu_usage.get(process.pid, 0) > 0, f"No CUDA memory sample for pid {process.pid}"
    result = read(result_file)
    assert result.get("device", result.get("backend")) == mode
    if name != "thermal":
        assert result["status"] == "converged"
        device_line = next(line for line in (run_directory / "solver.log").read_text().splitlines()
                           if line.startswith("Device configuration:"))
        assert ("omp" in device_line if threads else mode in device_line), device_line
    if threads > 1:
        assert observed[0] >= threads, (name, threads, observed[0])
    stages = stage_backends(name, result, mode, bool(threads))
    sample = dict(wall_seconds=elapsed, host_peak_rss_KiB=usage.ru_maxrss,
                  sampled_solver_peak_rss_KiB=observed[1] or None,
                  host_cpu_seconds=usage.ru_utime + usage.ru_stime, max_threads_observed=observed[0],
                  sampled_device_peak_MiB=gpu_usage.get(process.pid) if mode == "cuda" else None,
                  solve_wall_seconds=result.get("wall_seconds"), stages=stages,
                  result=str(result_file), command=command)
    write(run_directory / "measurement.json", sample)
    return sample


def stage_backends(name, result, mode, omp):
    if name == "thermal":
        stages = dict(result["stage_backend"])
        assert result["tangent_actions"] > 0 and result["residual_evaluations"] > 0
        assert stages["block_tangent"] == stages["block_residual"] == mode
        if omp:
            for key in ("block_tangent", "block_residual", "linear_solve", "energy"):
                stages[key] = "cpu with OpenMP sparse matvec"
        return stages
    stages = dict(result.get("stage_backends", {}))
    if name == "friction":
        assert stages["coulomb_residual"] == stages["coulomb_tangent_samples"] == mode
        if mode == "cuda":
            assert all(result["contact_cuda_batches"][key] > 0 for key in ("residual", "tangent_samples"))
    stages.update(geometry_and_output="cpu", bulk_residual="OpenMP" if omp else mode,
                  bulk_tangent="OpenMP" if omp else mode, newton_control="cpu")
    if omp:
        stages["krylov_vectors"] = "cpu with OpenMP vector kernels"
    elif name == "structure":
        stages.update(krylov_control="cpu", krylov_vectors=mode)
    return stages


LIMITS = {"mm": 1e-9, "N": 1e-7, "MPa": 1e-7, "K": 1e-8, "J": 1e-9}


def parity(name, reference, result):
    errors = {}

    def numbers(field, before, after, unit):
        if isinstance(before, list):
            for a, b in zip(before, after, strict=True):
                numbers(field, a, b, unit)
        else:
            assert math.isfinite(before) and math.isfinite(after), field
            delta = abs(before - after)
            errors[field] = max(errors.get(field, 0.), delta)
            assert delta <= LIMITS[unit], (field, delta, LIMITS[unit])

    def reactions(before, after):
        for a, b in zip(before, after, strict=True):
            assert (a["node"], a["component"]) == (b["node"], b["component"])
            numbers("reactions", a["value"], b["value"], "N")

    def interfaces(before, after):
        for a, b in zip(before, after, strict=True):
            assert a["id"] == b["id"] and a["active_points"] == b["active_points"]
            for field, unit in (("slave_force_N", "N"), ("master_force_N", "N"),
                                ("max_slip_mm", "mm"), ("max_pressure_MPa", "MPa")):
                assert (field in a) == (field in b), (a["id"], field)
                if field in a:
                    numbers(field, a[field], b[field], unit)

    if name == "thermal":
        assert reference["schema"] == result["schema"] and reference["node_ids"] == result["node_ids"]
        for a, b in zip(reference["frames"], result["frames"], strict=True):
            assert a["time_s"] == b["time_s"]
            for field, unit in (("temperature_K", "K"), ("displacement_mm", "mm"),
                                ("conductive_loss_J", "J"), ("availability_balance_J", "J")):
                numbers(field, a[field], b[field], unit)
            reactions(a["reactions"], b["reactions"])
    else:
        for key in ("schema_version", "units", "nodes", "elements"):
            assert reference[key] == result[key]
        for field, unit in (("displacement", "mm"), ("support_reaction_N", "N"),
                            ("contact_force_N", "N"), ("nodal_cauchy_stress_MPa", "MPa")):
            numbers(field, reference[field], result[field], unit)
        reactions(reference["reactions"], result["reactions"])
        if name == "friction":
            interfaces(reference["contact_interfaces"], result["contact_interfaces"])
            recorded = ([row for row in item["history"] if "contact_interfaces" in row]
                        for item in (reference, result))
            for a, b in zip(*recorded, strict=True):
                assert all(a[key] == b[key] for key in ("step", "load_step", "increment", "load_factor"))
                interfaces(a["contact_interfaces"], b["contact_interfaces"])
    return errors


def benchmark(args):
    mode = args.mode
    args.output.mkdir(parents=True, exist_ok=False)
    cores = physical_cores()
    choices = sorted({1, 2, min(4, len(cores)), min(6, len(cores))}) if mode == "cpu" else [0]
    usage = {}
    sampler, thread = None, None
    if mode == "cuda":
        inventory = subprocess.check_output(
            ["nvidia-smi", "--query-gpu=name,driver_version,memory.total", "--format=csv"], text=True)
        (args.output / "gpu-inventory.txt").write_text(inventory)
        sampler = subprocess.Popen(
            ["stdbuf", "-oL", "nvidia-smi", "--query-compute-apps=pid,used_gpu_memory",
             "--format=csv,noheader,nounits", "-lms", "20"],
            stdout=subprocess.PIPE, text=True)
        thread = threading.Thread(target=monitor_gpu, args=(sampler, usage))
        thread.start()
    summary = {"mode": mode, "physical_cpu_list": cores,
               "process_wall_includes": "exec, preprocessing, solve and JSON output",
               "trials_per_setting": args.repeats, "tolerances": LIMITS, "cases": {}}
    try:
        for name in CASE_NAMES:
            job = args.inputs / f"{name}-{mode}.json"
            model = read(job)
            executable = args.bin_dir / ("mfem-thermoelastic" if name == "thermal" else "mfem-solid")
            if mode == "cpu":
                rows = {threads: [] for threads in choices}
                reference = None
            else:
                cpu_summary = read(args.cpu_summary)
                baseline = cpu_summary["cases"][name]["tuned_multicore"]
                reference = read(Path(baseline["trials"][0]["result"]))
                rows = {0: []}
            for trial in range(args.repeats):
                for threads in choices:
                    label = f"omp{threads}" if mode == "cpu" else "cuda"
                    sample = measure(executable, name, mode, threads, cores, job,
                                     args.output / name / label / str(trial), usage)
                    result = read(Path(sample["result"]))
                    if reference is None:
                        reference = result
                    sample["parity_max_error"] = parity(name, reference, result)
                    rows[threads].append(sample)
            measurements = [
                {"threads": threads, "median_wall_seconds": statistics.median(
                    row["wall_seconds"] for row in trials), "trials": trials}
                for threads, trials in rows.items()
            ]
            case = {"nodes": len(model["nodes"]), "elements": len(model["elements"]),
                    "measurements": measurements}
            if mode == "cpu":
                case["tuned_multicore"] = min((row for row in measurements if row["threads"] > 1),
                                               key=lambda row: row["median_wall_seconds"])
            else:
                case["cpu_over_cuda_wall_ratio"] = (baseline["median_wall_seconds"] /
                                                     measurements[0]["median_wall_seconds"])
            summary["cases"][name] = case
            print(name, [(row["threads"], round(row["median_wall_seconds"], 6))
                         for row in measurements], flush=True)
        write(args.output / "summary.json", summary)
    finally:
        if sampler:
            sampler.terminate()
            sampler.wait()
            thread.join()
    print(f"PASS {mode} structural, frictional contact and thermal benchmark")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    staging = sub.add_parser("prepare")
    staging.add_argument("inputs", type=lambda value: Path(value).resolve())
    run = sub.add_parser("run")
    run.add_argument("mode", choices=("cpu", "cuda"))
    for name in ("bin_dir", "inputs", "output"):
        run.add_argument(name, type=lambda value: Path(value).resolve())
    run.add_argument("--cpu-summary", type=Path)
    run.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    if args.command == "prepare":
        prepare(args.inputs)
    else:
        if args.repeats < 3 or (args.mode == "cuda" and args.cpu_summary is None):
            parser.error("Use at least three trials and supply the tuned CPU summary for CUDA")
        benchmark(args)


if __name__ == "__main__":
    main()
