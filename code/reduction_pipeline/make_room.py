"""Keep the reductions out of the way of the machine's other users (used by run_queue.py).

The queue and all it starts run at idle priority: they get only the CPU time nobody else wants. They still slow others
through shared cores and memory, so once a minute the queue reads how many CPUs others use and leaves them those and
SPARE_CPUS more. It gives up lanes at once: its processes are squeezed onto the lanes left and no job starts that does
not fit. When the machine has been that busy for READINGS minutes, the newest jobs are cancelled until the rest fit;
they are done again later. Lanes come back after READINGS quieter minutes. Memory below MIN_FREE_GIB cancels the newest
job at once.
"""

import os
import time
from collections import deque
from collections.abc import Iterable
from pathlib import Path

MACHINE_CPUS = os.cpu_count() or 1
SPARE_CPUS = 32  # left free beside what others use; the system's own services take about 15
READINGS = 10
READ_S = 60.0
MIN_FREE_GIB = 100.0  # memory


def be_idle() -> None:
    """Give this process, and all it starts, the lowest CPU and disk priority."""
    os.sched_setscheduler(0, os.SCHED_IDLE, os.sched_param(0))


def cpu_seconds() -> float:
    """Return the CPU time all other users' processes have taken since boot, s."""
    users = Path("/sys/fs/cgroup/user.slice")
    everyone, own = (
        int((folder / "cpu.stat").read_text().split()[1]) / 1e6  # its first line is "usage_usec N"
        for folder in (users, users / f"user-{os.getuid()}.slice")
    )
    return everyone - own


def free_memory_gib() -> float:
    """Return the memory that can be had without swapping, GiB."""
    lines = Path("/proc/meminfo").read_text().splitlines()
    return next(int(line.split()[1]) for line in lines if line.startswith("MemAvailable")) / 2**20


class Room:
    """How many lanes the queue may use, from what others have used in the last READINGS readings."""

    def __init__(self, most: int, lane_cpus: int) -> None:
        self.most, self.lane_cpus = most, lane_cpus
        self.lanes = deque([most] * READINGS, maxlen=READINGS)
        self.others, self.free_memory = 0.0, float("inf")
        self.at, self.total = time.monotonic(), cpu_seconds()

    @property
    def now(self) -> int:
        """Lanes the queue may use now: the fewest of the last readings."""
        return min(self.lanes)

    @property
    def lasting(self) -> int:
        """Lanes the queue could have used in the quietest of the last readings: jobs beyond them are cancelled."""
        return max(self.lanes)

    @property
    def memory_short(self) -> bool:
        """Whether memory is short."""
        return self.free_memory < MIN_FREE_GIB

    def read(self) -> bool:
        """Take a reading when one is due; return whether it was."""
        elapsed = time.monotonic() - self.at
        if elapsed < READ_S:
            return False
        total = cpu_seconds()
        self.others, self.free_memory = (total - self.total) / elapsed, free_memory_gib()
        self.at, self.total = time.monotonic(), total
        self.lanes.append(self.lanes_beside(self.others))
        return True

    def lanes_beside(self, others: float) -> int:
        """Return the lanes that leave SPARE_CPUS free beside the CPUs others use; one always stays."""
        return max(1, min(self.most, int((MACHINE_CPUS - SPARE_CPUS - others) // self.lane_cpus)))


def place(groups: dict[int, list[int]], allowed: Iterable[int] | None) -> None:
    """Move the processes of each process group onto the allowed CPUs, or with None back onto the group's own."""
    for folder in Path("/proc").iterdir():
        if not folder.name.isdigit():
            continue
        try:
            group = os.getpgid(int(folder.name))
            if group in groups:
                for thread in (folder / "task").iterdir():
                    os.sched_setaffinity(int(thread.name), groups[group] if allowed is None else allowed)
        except (ProcessLookupError, FileNotFoundError):
            continue  # it ended meanwhile
