"""Run queued tasks on the CPUs this job may use, one CPU (or n CPUs) per task, pinned with taskset.

Tasks are JSON files in pool/queue: {"id", "cmd", "cpus", "priority", "deps", "env"}. A task starts when
its dependencies have a marker in pool/done and enough CPUs are free. CPU 14 is always allowed; CPUs 48-54
are allowed only while the unit nlive-calib is not active. Markers: pool/done/ID, pool/failed/ID.
Stop it by stopping its systemd unit. Tasks are not restarted if this script is restarted.
"""

import json
import os
import subprocess
import time
from pathlib import Path

POOL = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/HAT-P-30b_checks/pool")
ALWAYS_CPUS = [14]
EXTRA_CPUS = list(range(48, 55))  # 7 + CPU 14 = 8 tasks, so tasks plus this supervisor stay within 9 processes
POLL_S = 10
ENV_DEFAULT = {
    "TMPDIR": "/home/imalsky/tmp",
    "MPLBACKEND": "Agg",
    "OMP_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
}


def nlive_active() -> bool:
    """Return whether the nlive-calib unit, which owns the extra CPUs, is running."""
    r = subprocess.run(["systemctl", "--user", "is-active", "nlive-calib"], capture_output=True, text=True, timeout=30)
    return r.stdout.strip() != "inactive"


def main() -> None:
    """Poll the queue forever, starting each ready task on free CPUs and recording the exit status of finished ones."""
    running: dict[str, tuple[subprocess.Popen, list[int]]] = {}
    while True:
        for tid, (proc, cpus) in list(running.items()):
            rc = proc.poll()
            if rc is not None:
                (POOL / ("done" if rc == 0 else "failed") / tid).write_text(f"{rc}\n")
                (POOL / "running" / tid).unlink(missing_ok=True)
                del running[tid]
        allowed = ALWAYS_CPUS + ([] if nlive_active() else EXTRA_CPUS)
        busy = {c for _, cpus in running.values() for c in cpus}
        free = [c for c in allowed if c not in busy]
        tasks = []
        for f in (POOL / "queue").glob("*.json"):
            t = json.loads(f.read_text())
            if t["id"] in running or (POOL / "done" / t["id"]).exists() or (POOL / "failed" / t["id"]).exists():
                continue
            if all((POOL / "done" / d).exists() for d in t["deps"]):
                tasks.append(t)
        for t in sorted(tasks, key=lambda t: (t["priority"], t["id"])):
            n = t.get("cpus", 1)
            if len(free) < n:
                continue
            mine, free = free[:n], free[n:]
            env = {**os.environ, **ENV_DEFAULT, **t.get("env", {})}
            log = open(POOL / "logs" / f"{t['id']}.log", "a")
            proc = subprocess.Popen(
                ["taskset", "-c", ",".join(map(str, mine)), "/bin/bash", "-c", t["cmd"]],
                stdout=log,
                stderr=subprocess.STDOUT,
                env=env,
            )
            running[t["id"]] = (proc, mine)
            (POOL / "running" / t["id"]).write_text(f"pid {proc.pid} cpus {mine} start {time.strftime('%F %T')}\n")
        time.sleep(POLL_S)


if __name__ == "__main__":
    main()
