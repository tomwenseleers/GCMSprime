"""Run fit.R and monitor process-tree resident and Windows private memory."""

import argparse
import csv
from datetime import datetime, timezone
import os
from pathlib import Path
import subprocess
import sys
import time

import psutil


def measure(cdfs, standard, output, memory_mib=None):
    output.mkdir(parents=True, exist_ok=True)
    if (output / "analysis").exists():
        raise FileExistsError("Use a fresh output directory.")
    rscript = os.environ.get("RSCRIPT", "Rscript")
    cmd = [
        rscript,
        "--vanilla",
        str(Path(__file__).with_name("fit.R")),
        str(cdfs),
        str(standard),
        str(output),
    ]
    if memory_mib is not None:
        if memory_mib <= 0:
            raise ValueError("The planning budget must be positive.")
        cmd.append(str(memory_mib))
    started = datetime.now(timezone.utc)
    clock = time.monotonic()
    peak = 0
    peak_private = None
    cpu = {}  # Last sample per worker, including workers that have since exited.
    with (output / "run.log").open("w") as log, (output / "memory.csv").open("w", newline="") as f:
        samples = csv.writer(f)
        samples.writerow(["seconds", "processes", "working_set_bytes", "cpu_seconds", "host_cpu_percent", "private_bytes"])
        with subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT) as job:
            parent = psutil.Process(job.pid)
            while job.poll() is None:
                try:
                    tree = [parent, *parent.children(recursive=True)]
                except psutil.NoSuchProcess:
                    break
                sizes = []
                private = []
                for process in tree:
                    try:
                        info = process.memory_info()
                        sizes.append(info.rss)
                        if hasattr(info, "private"):
                            private.append(info.private)
                        times = process.cpu_times()
                        cpu[process.pid, process.create_time()] = times.user + times.system
                    except (psutil.NoSuchProcess, psutil.AccessDenied):
                        continue
                total = sum(sizes)
                peak = max(peak, total)
                private_sum = sum(private) if private and len(private) == len(sizes) else None
                if private_sum is not None:
                    peak_private = max(peak_private or 0, private_sum)
                samples.writerow([round(time.monotonic() - clock, 3), len(sizes), total,
                                  round(sum(cpu.values()), 4), psutil.cpu_percent(), private_sum])
                f.flush()
                time.sleep(0.5)
            job.wait()
    with (output / "process.csv").open("w", newline="") as f:
        record = csv.writer(f)
        record.writerow(
            ["exit_code", "wall_seconds", "peak_tree_GiB", "started_utc", "finished_utc", "peak_private_GiB"]
        )
        record.writerow(
            [
                job.returncode,
                round(time.monotonic() - clock, 3),
                peak / 2**30,
                started.isoformat(timespec="seconds"),
                datetime.now(timezone.utc).isoformat(timespec="seconds"),
                None if peak_private is None else peak_private / 2**30,
            ]
        )
    return job.returncode


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("cdfs", "standard", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--memory-mib", type=int, help="Lower the fit planning budget, in MiB")
    options = parser.parse_args()
    sys.exit(measure(options.cdfs, options.standard, options.output, options.memory_mib))
