"""Reduce every visit of ORDER, any mode, in parallel: the systemd user unit "reductions" (CLAUDE.md "Reductions").

The visits of TRIAL, one a mode, go first. Until trial_check.py has passed them the others are only downloaded and
extracted, on CPUs the trial leaves free; if it refuses, the queue ends there. A visit goes through these jobs, and a
planet's visits meet at its shared orbit:

    download   raw files, once the disk has room for the visit's peak
    extract    Stages 1-3; the Stage 1 and 2 files it writes are deleted once they are read, the raw files never
    white      Stage 4 on both grids and each detector's white-light fit
    orbit      one job a planet, when all its visits have their white-light fit: planet_orbit.py
    fit        Stage 5, the comparison with the published spectrum and the added errors

A failed job stops its visit, its planet's orbit and the fits after it; one cancelled to make room for other users
(make_room.py) is done again. Products of an earlier pass are moved aside, not deleted. The markers in queue/markers/
let a restarted queue go on (CLAUDE.md); the log is queue/queue.log.
"""

import csv
import json
import os
import shutil
import subprocess
import sys
import time
from collections.abc import Callable
from concurrent.futures import FIRST_COMPLETED, Future, ThreadPoolExecutor, wait
from pathlib import Path
from typing import NamedTuple

from compare import FAILED_BAR
from make_room import MIN_FREE_GIB, Room, be_idle, place
from planet_orbit import visits_of
from reduce import PAPER, detectors, dir_bytes, load_targets, newest_dir, revision_of
from trial_check import missing_references

DRIVER = Path(__file__).resolve().parent
REDUCTIONS = PAPER / "data" / "inhouse_reductions"
QUEUE = REDUCTIONS / "queue"
MARKERS = QUEUE / "markers"
ACCEPTED = REDUCTIONS / "accepted_comparisons.csv"
EXOTEDRF_PYTHON = "/home/imalsky/VULCAN_Project/.exotedrf-env-baseline/bin/python"  # SOSS Stages 1-3
ENVIRONMENT = {
    "CRDS_PATH": "/scratch/imalsky/crds_cache",
    "CRDS_SERVER_URL": "https://jwst-crds.stsci.edu",
    "CRDS_CONTEXT": "jwst_1535.pmap",
    "MPLBACKEND": "Agg",
    "TMPDIR": "/home/imalsky/tmp",
}

TRIAL = ("WASP-39b_SOSS", "WASP-39b_F322W2", "WASP-39b_MIRI_LRS", "WASP-39b")
# After the trial: the visits that need the most disk and the longest fits first
ORDER = (
    *TRIAL,
    "HD189733b_F322W2", "GJ3470b_F322W2", "WASP-107b_F322W2", "WASP-107b_F444W", "WASP-80b_F444W",
    "HD209458b_F322W2", "HD189733b_F444W", "HD209458b_F444W", "HD209458b_MIRI_LRS",
    "WASP-166b_SOSS", "TOI-1130b_SOSS", "WASP-107b_SOSS", "WASP-96b_SOSS", "HAT-P-12b_SOSS",
    "WASP-80b_F322W2", "GJ3470b_F444W", "WASP-107b_MIRI_LRS", "WASP-80b_MIRI_LRS", "HAT-P-12b_MIRI_LRS",
    "TOI-1130b", "WASP-166b", "WASP-107b_G395H", "WASP-15b", "HAT-P-30b", "HAT-P-26b", "NGTS-2b", "HAT-P-1b",
    "WASP-96b", "HAT-P-12b", "TrES-4b",
    "HAT-P-11b_visit1", "HAT-P-11b_visit2", "LTT9779b", "LTT9779b_SOSS",
)  # fmt: skip
# CPUs of each lane. Two while other work runs beside the queue; with the machine free, add range(40, 56),
# [*range(56, 64), *range(72, 80)] and range(80, 96), where 72-95 are the second threads of cores 8-31.
LANES = (range(8, 24), range(24, 40))
WIDE = 16  # CPUs of a job: a whole lane
NARROW = 4  # of a white job (one process a detector) and of SOSS Stages 1-3 (exoTEDRF runs one process a segment)
MAX_DOWNLOADS = 2
FLOOR_GIB = 30.0  # home quota left free beside what the running visits still need at their peak: others write there too
PAUSE_GIB = 20.0  # no job starts below this
POLL_S = 60
PAUSE_LOG_S = 3600
DOWNLOAD_WAITS_S = (120, 600, 1800, *[3600] * 5)  # between attempts: an archive outage can last hours
HOURS = 3600.0
# Raw files of the NIRISS visits, GiB (records/reduction_checks/visit_sizes/raw_sizes.log): their extraction leaves no
# record of its peak. Beside the raw files, the jump files are 4.5 times their size (measured), and the first pass
# leaves up to about 4 GiB
SOSS_RAW_GIB = {
    "WASP-39b_SOSS": 4.8, "WASP-96b_SOSS": 3.9, "WASP-107b_SOSS": 3.4, "WASP-166b_SOSS": 3.6, "TOI-1130b_SOSS": 2.6,
    "HAT-P-12b_SOSS": 3.7,
}  # fmt: skip
SOSS_PEAK_OVER_RAW, SOSS_FIRST_PASS_GIB = 5.5, 4.0
# Peaks of visits with no earlier run, GiB: the raw files and what a visit with as many integrations wrote
FIRST_RUN_PEAK_GIB = {
    "TrES-4b": 14.0, "HAT-P-11b_visit1": 25.0, "HAT-P-11b_visit2": 25.0, "LTT9779b": 14.0,
    "LTT9779b_SOSS": 25.0,  # two groups an integration: its rate images, not its raw files, set the size
}  # fmt: skip
SOSS_LARGE_FILES = ("*jump.fits", "*gainscalestep.fits", "*badpixstep.fits")  # soss_stage123.py deletes them at its end
TRANSIENT = ("Stage1", "Stage2", "exotedrf")  # what an extraction writes before its Stage 3
KIND_ORDER = ("orbit", "extract", "white", "fit")  # what frees disk or unblocks other jobs goes first


class StepError(RuntimeError):
    """A step that ended with an error; `code` is its exit code."""

    def __init__(self, text: str, code: int) -> None:
        super().__init__(text)
        self.code = code


class CancelledError(RuntimeError):
    """A job ended by the queue itself, to make room for the machine's other users."""


class Job(NamedTuple):
    """One unit of work: its kind (module docstring), its visit or planet, and the CPUs it takes."""

    kind: str
    name: str
    cpus: int


class Cpus:
    """Hands out the CPUs of LANES: a wide job takes a whole lane, a narrow one a quarter of a lane already broken."""

    def __init__(self) -> None:
        self.free = [[list(lane)[k : k + NARROW] for k in range(0, WIDE, NARROW)] for lane in LANES]

    def take(self, n: int) -> list[int] | None:
        """Return n free CPUs, or None."""
        parts = n // NARROW
        fits = [lane for lane in self.free if len(lane) >= parts]
        if not fits:
            return None
        lane = min(fits, key=len)
        return [cpu for _ in range(parts) for cpu in lane.pop(0)]

    def give_back(self, cpus: list[int]) -> None:
        """Return the CPUs of a finished job."""
        for lane, whole in zip(self.free, LANES, strict=True):
            if cpus[0] in whole:
                lane += [cpus[k : k + NARROW] for k in range(0, len(cpus), NARROW)]
                lane.sort()


class Plan:
    """What each visit and planet has reached, and which jobs may start.

    Parameters
    ----------
    order : tuple of str
        Visits, first to last.
    trial : tuple of str
        Those that go first.
    mode : dict of str to str
        Mode of each visit.
    planet : dict of str to str
        Planet of each visit.
    """

    def __init__(self, order: tuple[str, ...], trial: tuple[str, ...], mode: dict[str, str], planet: dict[str, str]):
        self.order, self.trial, self.mode, self.planet = order, trial, mode, planet
        self.reached = dict.fromkeys(order, "new")  # then downloaded, extracted, white, done or failed
        self.orbits: set[str] = set()
        self.failed_orbits: set[str] = set()
        self.trial_passed = False
        self.running: set[Job] = set()

    def of_planet(self, planet: str) -> list[str]:
        """Return the planet's visits."""
        return [v for v in self.order if self.planet[v] == planet]

    def busy(self, name: str) -> bool:
        """Return whether a job of this visit or planet is running."""
        return any(j.name == name for j in self.running)

    def ready(self) -> list[Job]:
        """Return the jobs that could start, most urgent first."""
        jobs = []
        for v in self.order:
            at, planet = self.reached[v], self.planet[v]
            if at == "downloaded":
                jobs.append(Job("extract", v, NARROW if self.mode[v] == "SOSS" else WIDE))
            elif at == "extracted":
                jobs.append(Job("white", v, NARROW))
            elif at == "white" and planet in self.orbits:
                jobs.append(Job("fit", v, WIDE))
            elif at == "white" and planet not in self.failed_orbits:
                job = Job("orbit", planet, NARROW)
                if job not in jobs and all(self.reached[x] == "white" for x in self.of_planet(planet)):
                    jobs.append(job)
        if not self.trial_passed:
            own = {*self.trial, *(self.planet[v] for v in self.trial)}
            early = [j for j in jobs if j.name not in own and j.kind == "extract"]
            jobs = [j for j in jobs if j.name in own] + early
            return [j for j in jobs if not self.busy(j.name)]
        return sorted((j for j in jobs if not self.busy(j.name)), key=lambda j: KIND_ORDER.index(j.kind))

    def to_download(self) -> list[str]:
        """Return the visits whose download could start, first to last."""
        return [v for v in self.order if self.reached[v] == "new" and not self.busy(v)]

    def finish(self, job: Job, ok: bool) -> None:
        """Record a finished job."""
        self.running.discard(job)
        if job.kind == "orbit":
            (self.orbits if ok else self.failed_orbits).add(job.name)
        else:
            after = {"download": "downloaded", "extract": "extracted", "white": "white", "fit": "done"}
            self.reached[job.name] = after[job.kind] if ok else "failed"

    def put_back(self, job: Job) -> None:
        """Return a cancelled job to those that could start; its visit was not moved on when the job started."""
        self.running.discard(job)

    def trial_finished(self) -> bool:
        """Return whether every trial visit is done."""
        return all(self.reached[v] == "done" for v in self.trial)

    def trial_failed(self) -> bool:
        """Return whether a trial visit, or its planet's orbit, has failed."""
        return any(self.reached[v] == "failed" or self.planet[v] in self.failed_orbits for v in self.trial)


class Disk:
    """Room on home for the raw files and the Stage 1-2 output of the visits being downloaded or extracted.

    Parameters
    ----------
    peak_gib : dict of str to float
        Largest size of each visit's folder in Stages 1-3, GiB.
    used_gib : callable
        Returns what a visit already holds of its peak, GiB, given its name and whether it is being extracted.
    """

    def __init__(self, peak_gib: dict[str, float], used_gib: Callable[[str, bool], float]) -> None:
        self.peak, self.used_gib = peak_gib, used_gib

    def has_room(self, visit: str, admitted: dict[str, bool], free: float) -> bool:
        """Return whether free GiB hold a visit beside those admitted (True: being extracted), each at its peak."""
        owed = sum(max(0.0, self.peak[v] - self.used_gib(v, on)) for v, on in (admitted | {visit: False}).items())
        return free - owed >= FLOOR_GIB


def say(text: str) -> None:
    """Add a line to the queue's log."""
    with (QUEUE / "queue.log").open("a") as f:
        f.write(f"{time.strftime('%F %T')} {text}\n")


def free_gib() -> float:
    """Return the free home quota, GiB, from `quota -w` (blocks of 1 KiB)."""
    device = subprocess.run(
        ["df", "--output=source", "/home/imalsky"], capture_output=True, text=True, check=True, timeout=60
    ).stdout.split()[-1]
    lines = subprocess.run(["quota", "-w"], capture_output=True, text=True, check=False, timeout=60).stdout.splitlines()
    for words in map(str.split, lines):
        if words and words[0] == device:
            return (int(words[2]) - int(words[1].rstrip("*"))) / 2**20
    raise RuntimeError(f"quota -w names no filesystem {device}")


def used_gib(visit: str, extracting: bool) -> float:
    """Return what a visit's raw files hold of home, GiB, and while it is being extracted its Stages 1-2 too.

    Raw files behind a link are not on home. Stage output from before this extraction does not count: it is not reused.
    """
    top = REDUCTIONS / visit
    folders = [] if (top / "uncal").is_symlink() else [top / "uncal"]
    if extracting:
        folders += [p for name in TRANSIENT for p in (top / name, *(top / d / name for d in detectors(visit)))]
    return sum(dir_bytes(p) for p in folders) / 2**30


def peak_gib(visit: str) -> float:
    """Return the disk a visit needs in Stages 1-3, GiB: its folder's largest size in an earlier run."""
    if visit in FIRST_RUN_PEAK_GIB:
        return FIRST_RUN_PEAK_GIB[visit]
    if visit in SOSS_RAW_GIB:
        return SOSS_PEAK_OVER_RAW * SOSS_RAW_GIB[visit] + SOSS_FIRST_PASS_GIB
    lines = (REDUCTIONS / visit / "stage_log.jsonl").read_text().splitlines()
    return max(json.loads(line)["peak_topdir_bytes"] for line in lines) / 2**30


def stage3_kept(visit: str) -> bool:
    """Return whether every detector's newest Stage 3 run is finished and of the mode's present revision."""
    try:
        for det in detectors(visit):
            newest_dir(REDUCTIONS / visit, det, "Stage3", revision_of(visit))
    except (FileNotFoundError, RuntimeError):
        return False
    return True


def in_manifest(visit: str) -> bool:
    """Return whether manifest.csv holds exactly one accepted transit row for the visit."""
    t = load_targets()[visit]
    with (REDUCTIONS / "manifest.csv").open() as f:
        rows = [
            r for r in csv.DictReader(f)
            if (r["program"], r["obs"], r["reduce"]) == (str(t["program"]), str(t["obs"]), "yes")
            and r["event"] in ("transit", "partial transit, orbit fixed")
        ]  # fmt: skip
    return len(rows) == 1


CANCELLED: set[str] = set()  # visits whose job is being cancelled
RUNNING: dict[str, tuple[subprocess.Popen[bytes], list[int]]] = {}  # each visit's present step, and its CPUs


def cancel(visit: str) -> None:
    """End a visit's job: its present step now, and no further step starts."""
    CANCELLED.add(visit)
    if visit in RUNNING:
        RUNNING[visit][0].terminate()  # `timeout` passes it on to all it started


def step(visit: str, name: str, hours: float, cpus: list[int] | None, *command: str) -> None:
    """Run one step of a visit on its CPUs, its output added to logs/<name>.log; raise when it fails."""
    logfile = REDUCTIONS / visit / "logs" / f"{name}.log"
    logfile.parent.mkdir(parents=True, exist_ok=True)
    threads = str(len(cpus) if cpus else 1)
    env = dict(os.environ, **ENVIRONMENT) | {
        f"{lib}_NUM_THREADS": threads for lib in ("OMP", "MKL", "OPENBLAS", "NUMEXPR")
    }
    pin = ["taskset", "-c", ",".join(map(str, cpus))] if cpus else []
    say(f"{visit} {name} start" + (f" (CPUs {pin[2]})" if cpus else ""))
    t0 = time.monotonic()
    with logfile.open("a") as f:
        process = subprocess.Popen(
            ["timeout", f"{hours}h", *pin, sys.executable, *command], stdout=f, stderr=subprocess.STDOUT, env=env
        )
        if cpus:
            RUNNING[visit] = process, cpus
        if visit in CANCELLED:  # since before it was listed
            process.terminate()
        code = process.wait()
        RUNNING.pop(visit, None)
    minutes = (time.monotonic() - t0) / 60
    if visit in CANCELLED:
        raise CancelledError(f"{name} cancelled after {minutes:.0f} min to make room for others")
    if code:
        tail = "\n    ".join(logfile.read_text(errors="replace").splitlines()[-5:])
        raise StepError(f"{name} ended with code {code} after {minutes:.0f} min; {logfile} ends:\n    {tail}", code)
    say(f"{visit} {name} ok ({minutes:.0f} min)")


def script(name: str) -> tuple[str, ...]:
    """Return the Python arguments that run a script of this folder."""
    return ("-E", "-s", str(DRIVER / name))


def set_aside(visit: str, names: tuple[str, ...]) -> None:
    """Move earlier products (glob patterns, tried in the visit's folder and in each detector's) aside."""
    top = REDUCTIONS / visit
    old = top / time.strftime("superseded_%Y%m%d_%H%M%S")
    for folder in (top, *(top / d for d in detectors(visit))):
        for p in sorted(p for name in names for p in folder.glob(name)):
            to = old / p.relative_to(top)
            to.parent.mkdir(parents=True, exist_ok=True)
            p.rename(to)
    if old.exists():
        say(f"{visit} earlier products moved to {old}")


def download(visit: str) -> None:
    """Fetch a visit's raw files; files already on disk are kept."""
    t = load_targets()[visit]
    if not in_manifest(visit):
        raise RuntimeError(f"manifest.csv has no single accepted transit row for {t['program']} obs {t['obs']}")
    files = "nis" if t["mode"] == "SOSS" else "+".join(detectors(visit))  # both SOSS orders are on one detector
    segments = ["+".join(map(str, t["segments"]))] if t.get("segments") else []
    for pause in (*DOWNLOAD_WAITS_S, None):
        try:
            step(
                visit, "download", 3, None, "-I", str(DRIVER / "query_mast.py"), str(t["program"]), str(t["obs"]),
                str(REDUCTIONS / visit / "uncal"), "download", files, *segments,
            )  # fmt: skip
        except RuntimeError as problem:
            if pause is None:
                raise
            say(f"{visit} download failed, trying again in {pause / 60:.0f} min: {problem}")
            time.sleep(pause)
        else:
            return


def extract(visit: str, cpus: list[int]) -> None:
    """Run Stages 1-3, deleting the Stage 1 and 2 files once every detector is through them; the raw files stay."""
    dets = detectors(visit)
    if load_targets()[visit]["mode"] == "SOSS":
        for p in [p for name in SOSS_LARGE_FILES for p in (REDUCTIONS / visit / "exotedrf").rglob(name)]:
            p.unlink()  # left by an extraction that was cut short; its raw files are still there
        set_aside(visit, ("exotedrf",))
        step(visit, "soss_stage123", 10, cpus, *script("soss_stage123.py"), visit, "--exotedrf-python", EXOTEDRF_PYTHON)
        return
    for folder in (REDUCTIONS / visit / det / f"Stage{k}" for det in dets for k in (1, 2)):
        if folder.exists():  # left by an extraction that was cut short; its raw files are still there
            shutil.rmtree(folder)
    for stage in ("1", "2", "3"):
        for det in dets:
            step(visit, f"{det}_stage{stage}", 4, cpus, *script("reduce.py"), visit, det, "stage", stage)
        if stage != "1":
            for det in dets:
                shutil.rmtree(REDUCTIONS / visit / det / f"Stage{int(stage) - 1}")


def white(visit: str, cpus: list[int]) -> None:
    """Bin the light curves and fit each detector's white light curve."""
    set_aside(visit, ("Stage4_*", "Stage5_*", "bins_*.txt", "orbit.json", "compare.json", "compare.png", "spectrum"))
    for det in detectors(visit):
        newest_dir(REDUCTIONS / visit, det, "Stage3", revision_of(visit))  # refuses a Stage 3 of another revision
        for grid in ("sci", "pub"):
            step(visit, f"{det}_stage4_{grid}", 1, cpus, *script("reduce.py"), visit, det, "s4", grid)
    step(visit, "white_fit", 6, cpus, *script("white_fit.py"), visit)


def new_failures(visit: str) -> list[str]:
    """Return the failed checks of compare.json that accepted_comparisons.csv does not list for this visit."""
    groups = json.loads((REDUCTIONS / visit / "compare.json").read_text())["groups"]
    with ACCEPTED.open() as f:
        accepted = {(r["target"], r["detector"], r["check"]) for r in csv.DictReader(f)}
    return [
        f"{det} {check}" for det, g in groups.items() for check, passed in g["checks"].items()
        if not passed and (visit, det, check) not in accepted
    ]  # fmt: skip


def fit(visit: str, cpus: list[int]) -> None:
    """Fit the channels, compare with the published spectrum and add the errors outside the light curves."""
    set_aside(visit, ("Stage5_sci", "Stage5_pub", "compare.json", "compare.png", "spectrum"))
    for grid in ("sci", "pub"):
        step(visit, f"stage5_{grid}", 12, cpus, *script("reduce.py"), visit, "s5", grid)
    refused = False
    try:
        step(visit, "compare", 0.5, cpus, *script("compare.py"), visit)
    except StepError as problem:
        if problem.code != FAILED_BAR:
            raise
        refused = True
    step(visit, "extra_errors", 0.2, cpus, *script("extra_errors.py"), visit)
    new = new_failures(visit)
    if new:
        raise RuntimeError(f"the comparison fails checks not accepted before: {', '.join(new)}")
    if refused:
        say(f"{visit} fails only checks accepted before; the new comparison needs its own acceptance")


def run(job: Job, cpus: list[int]) -> None:
    """Run one job to its end; raise when it fails."""
    if job.kind == "download":
        download(job.name)
    elif job.kind == "orbit":
        first = next(v for v in ORDER if v in visits_of(job.name))
        step(first, "planet_orbit", 0.5, cpus, *script("planet_orbit.py"), job.name)
    else:
        {"extract": extract, "white": white, "fit": fit}[job.kind](job.name, cpus)


def resume(plan: Plan) -> None:
    """Set a plan from the markers and the Stage 3 output on disk; refuse a set that this queue did not write."""
    for v in plan.order:
        if (MARKERS / f"{v}.done").exists():
            before = [MARKERS / f"{v}.white", MARKERS / f"{plan.planet[v]}.orbit"]
            if not all(m.exists() for m in before):
                raise ValueError(f"{MARKERS} holds {v}.done without {[m.name for m in before]}: move the folder aside")
            if not stage3_kept(v):
                raise ValueError(
                    f"{v} is marked done, but its Stage 3 output is not finished at its mode's present stage3_revision: "
                    f"to redo it, delete {v}.white, {v}.done and {plan.planet[v]}.orbit in {MARKERS}"
                )
            plan.reached[v] = "done"
        elif (MARKERS / f"{v}.white").exists():
            plan.reached[v] = "white"
        elif stage3_kept(v):
            plan.reached[v] = "extracted"
    plan.orbits = {p for p in plan.planet.values() if (MARKERS / f"{p}.orbit").exists()}
    passed = MARKERS / "trial.passed"
    if passed.exists() and not plan.trial_finished():  # a trial visit is being redone, so it is checked again
        passed.unlink()
    plan.trial_passed = passed.exists()


def main() -> int:
    """Run the queue; return 0 when every visit is done."""
    MARKERS.mkdir(parents=True, exist_ok=True)
    targets = load_targets()
    plan = Plan(ORDER, TRIAL, {v: targets[v]["mode"] for v in ORDER}, {v: v.split("_")[0] for v in ORDER})
    for planet in set(plan.planet.values()):
        if sorted(plan.of_planet(planet)) != visits_of(planet):
            raise ValueError(f"ORDER lists {plan.of_planet(planet)} of {planet}, targets.toml {visits_of(planet)}")
    resume(plan)
    if not plan.trial_passed and (missing := missing_references()):
        raise FileNotFoundError(f"trial_check.py needs the expected spectra {missing}")
    os.sched_setaffinity(0, {c for lane in LANES for c in lane})  # downloads inherit it; other jobs get their own CPUs
    be_idle()
    room = Room(len(LANES), WIDE)
    disk = Disk({v: peak_gib(v) for v in ORDER}, used_gib)
    cpus, futures = Cpus(), {}  # type: ignore[var-annotated]
    say(f"queue start (pid {os.getpid()}): {plan.reached}")
    waiting_since, refused = None, False
    with ThreadPoolExecutor(max_workers=len(LANES) * WIDE // NARROW + MAX_DOWNLOADS) as pool:
        try:
            while True:
                if plan.trial_finished() and not plan.trial_passed and not refused:
                    plan.trial_passed = trial_passes()
                    refused = not plan.trial_passed
                    if plan.trial_passed:
                        (MARKERS / "trial.passed").touch()
                stopped = refused or (plan.trial_failed() and not plan.trial_passed)
                most = make_room(room, futures)
                short = "" if stopped else start_jobs(plan, disk, cpus, futures, pool, most)
                if not futures and not short:
                    break
                if short and (waiting_since is None or time.monotonic() - waiting_since > PAUSE_LOG_S):
                    say(f"PAUSED: {short}")
                    waiting_since = time.monotonic()
                elif not short:
                    waiting_since = None
                if not futures:
                    time.sleep(POLL_S)
                    continue
                for f in wait(futures, timeout=POLL_S, return_when=FIRST_COMPLETED).done:
                    job, taken = futures[f]
                    end_job(plan, job, f)
                    del futures[f]
                    cpus.give_back(taken) if taken else None
        finally:  # after an error in this loop, the jobs still running are waited for and keep their markers
            for f, (job, _) in futures.items():
                end_job(plan, job, f)
    if stopped:
        say("TRIAL FAILED: no other visit starts")
    left = [v for v in ORDER if plan.reached[v] != "done"]
    say(f"queue end: {len(ORDER) - len(left)} visits done" + (f", not done: {', '.join(left)}" if left else ""))
    return 1 if left else 0


def make_room(room: Room, futures: dict[Future[None], tuple[Job, list[int]]]) -> int:
    """Give other users the CPUs and memory they need; return the CPUs the queue's jobs may take, 0 for no new job."""
    before = room.now
    due = room.read()
    if room.now != before:
        say(f"others use {room.others:.0f} CPUs: this queue may use {room.now * WIDE}, before {before * WIDE}")
    if room.now < room.most or before < room.most:
        groups = {process.pid: own for process, own in list(RUNNING.values())}
        place(groups, None if room.now == room.most else [c for lane in LANES[: room.now] for c in lane])
    if due:
        jobs = [j for j, taken in futures.values() if taken and j.kind != "orbit" and j.name not in CANCELLED]
        used, gone = sum(j.cpus for j in jobs), 0
        for j in reversed(jobs):  # the newest first: it loses the least
            if used <= room.lasting * WIDE and not (room.memory_short and gone == 0):
                break
            say(f"{j.name} {j.kind} cancelled: others use {room.others:.0f} CPUs, {room.free_memory:.0f} GiB free")
            cancel(j.name)
            used, gone = used - j.cpus, gone + 1
    return 0 if room.memory_short else room.now * WIDE


def start_jobs(
    plan: Plan, disk: Disk, cpus: Cpus, futures: dict[Future[None], tuple[Job, list[int]]], pool: ThreadPoolExecutor,
    most: int,
) -> str:  # fmt: skip
    """Start the jobs that have their CPUs, `most` in all, and the downloads that have their disk; return what lacks."""
    ready, to_download = plan.ready(), plan.to_download()
    if not ready and not to_download:
        return ""
    try:
        free = free_gib()
    except (OSError, subprocess.SubprocessError, RuntimeError, ValueError, IndexError) as problem:
        return f"the free quota cannot be read, so no job starts ({problem!r})"
    if free < PAUSE_GIB:
        return f"home has {free:.0f} GiB free, under {PAUSE_GIB:.0f}: no job starts"
    if not most:
        return f"under {MIN_FREE_GIB:.0f} GiB of memory is free on the machine: no job starts"
    used, started = sum(len(taken) for _, taken in futures.values()), []
    for job in ready:
        if used + job.cpus <= most and (taken := cpus.take(job.cpus)):
            started.append((job, taken))
            used += job.cpus
    extracting = {j.name for j in plan.running if j.kind == "extract"} | {j.name for j, _ in started}
    admitted = {j.name: False for j in plan.running if j.kind == "download"}
    downloading = len(admitted)
    admitted |= {v: v in extracting for v in plan.order if plan.reached[v] == "downloaded"}
    short = ""
    for v in to_download:
        if downloading >= MAX_DOWNLOADS:
            break
        if not disk.has_room(v, admitted, free):
            short = f"{v} needs {disk.peak[v]:.0f} GiB and {FLOOR_GIB:.0f} left over; home has {free:.0f} GiB free"
            if admitted:  # their disk comes back, and a smaller visit passing now would keep this one waiting
                break
            continue  # nothing here will free disk, so a smaller visit may pass
        started.append((Job("download", v, 0), []))
        downloading += 1
        admitted[v] = False
    for job, taken in started:
        plan.running.add(job)
        futures[pool.submit(run, job, taken)] = (job, taken)
    return short


def end_job(plan: Plan, job: Job, future: Future[None]) -> None:
    """Record how a job ended, with its marker and its line in the log."""
    problem = future.exception()
    CANCELLED.discard(job.name)
    if isinstance(problem, CancelledError):
        plan.put_back(job)
        say(f"{job.name} {job.kind} will be done again: {problem}")
        return
    plan.finish(job, ok=problem is None)
    if problem is not None:
        say(f"{job.name} {job.kind} FAILED: {problem}")
        (MARKERS / f"{job.name}.failed").write_text(f"{job.kind}: {problem}\n")
        return
    say(f"{job.name} {job.kind} done")
    (MARKERS / f"{job.name}.failed").unlink(missing_ok=True)
    marker = {"white": "white", "orbit": "orbit", "fit": "done"}.get(job.kind)
    if marker:
        (MARKERS / f"{job.name}.{marker}").touch()


def trial_passes() -> bool:
    """Return whether trial_check.py passes the finished trial visits; its report goes to the log."""
    r = subprocess.run(
        [sys.executable, *script("trial_check.py")], capture_output=True, text=True, check=False, timeout=HOURS,
        env=dict(os.environ, **ENVIRONMENT),
    )  # fmt: skip
    say("trial check:\n    " + (r.stdout + r.stderr).strip().replace("\n", "\n    "))
    return r.returncode == 0


if __name__ == "__main__":
    sys.exit(main())
