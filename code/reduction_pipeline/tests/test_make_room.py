"""How the queue makes room for the machine's other users, on stand-in readings and real processes."""

import os
import subprocess
import threading
import time

import make_room as m
import pytest
import run_queue as q


@pytest.fixture
def room(monkeypatch):
    """Return a Room whose clock, CPU use of others and free memory the test sets through the dict beside it."""
    state = {"t": 0.0, "cpu": 0.0, "memory": 700.0}
    monkeypatch.setattr(m.time, "monotonic", lambda: state["t"])
    monkeypatch.setattr(m, "cpu_seconds", lambda: state["cpu"])
    monkeypatch.setattr(m, "free_memory_gib", lambda: state["memory"])
    monkeypatch.setattr(m, "MACHINE_CPUS", 128)
    return m.Room(5, 16), state


def minute(state, others):
    state["t"] += 60.0
    state["cpu"] += 60.0 * others


def test_lanes_go_at_once_and_come_back_after_ten_quiet_minutes(room):
    r, state = room
    assert not r.read()  # none is due yet
    assert [r.lanes_beside(x) for x in (0, 16, 17, 33, 60, 500)] == [5, 5, 4, 3, 2, 1]
    minute(state, 40)
    assert r.read()
    assert (r.now, r.lasting) == (3, 5)
    for k in range(10):
        assert r.now == (3 if k < 10 else 5)
        minute(state, 0)
        r.read()
    assert r.now == 5


def running(*jobs):
    return {k: (job, list(range(job.cpus))) for k, job in enumerate(jobs)}


@pytest.fixture
def cancelled(monkeypatch):
    """Record the visits that are cancelled, and the processes that are moved, instead of doing it."""
    gone = []
    monkeypatch.setattr(q, "CANCELLED", set())
    monkeypatch.setattr(q, "cancel", lambda v: (gone.append(v), q.CANCELLED.add(v)))
    monkeypatch.setattr(q, "place", lambda *_a: None)
    monkeypatch.setattr(q, "say", lambda _text: None)
    return gone


def test_the_newest_jobs_go_once_others_have_needed_the_cpus_for_ten_minutes(room, cancelled):
    r, state = room
    jobs = running(*(q.Job("fit", v, 16) for v in "ABC"), q.Job("orbit", "P", 4), q.Job("white", "D", 4))
    for k in range(10):
        assert cancelled == []
        minute(state, 60)  # two lanes are left
        assert q.make_room(r, jobs) == 32
        assert k == 9 or cancelled == []
    assert cancelled == ["D", "C"]


def test_short_memory_cancels_one_job_a_minute_and_stops_new_ones(room, cancelled):
    r, state = room
    jobs = running(q.Job("fit", "A", 16), q.Job("fit", "B", 16))
    state["memory"] = 50.0
    minute(state, 0)
    assert q.make_room(r, jobs) == 0
    assert cancelled == ["B"]
    assert q.make_room(r, jobs) == 0
    assert cancelled == ["B"]
    state["memory"] = 700.0
    minute(state, 0)
    assert q.make_room(r, jobs) == 80


def test_a_step_is_moved_and_then_cancelled_with_all_it_started(tmp_path, monkeypatch):
    monkeypatch.setattr(q, "REDUCTIONS", tmp_path)
    monkeypatch.setattr(q, "say", lambda _text: None)
    monkeypatch.setattr(q, "CANCELLED", set())
    cpus = sorted(os.sched_getaffinity(0))[:3]
    child = "import subprocess, sys; print(subprocess.Popen(['sleep', '60']).pid, flush=True); sys.stdin.close(); "
    seen = []

    def run():
        try:
            q.step("B", "stand-in", 1, cpus[:2], "-c", child + "import time; time.sleep(60)")
        except q.CancelledError as end:
            seen.append(end)

    thread = threading.Thread(target=run)
    thread.start()
    log, until = tmp_path / "B" / "logs" / "stand-in.log", time.monotonic() + 30
    while not (log.exists() and log.read_text().endswith("\n")) and time.monotonic() < until:
        time.sleep(0.05)
    pid = int(log.read_text())
    group, own = q.RUNNING["B"][0].pid, q.RUNNING["B"][1]
    m.place({group: own}, cpus[2:])
    assert os.sched_getaffinity(pid) == {cpus[2]}
    m.place({group: own}, None)
    assert os.sched_getaffinity(pid) == set(cpus[:2])
    q.cancel("B")
    thread.join(30)
    assert len(seen) == 1
    assert subprocess.run(["ps", "-o", "stat=", "-p", str(pid)], capture_output=True, text=True, check=False).stdout[
        :1
    ] in ("", "Z")
    with pytest.raises(q.CancelledError):  # and the job starts no further step
        q.step("B", "next", 1, cpus[:2], "-c", "import time; time.sleep(60)")


def test_the_real_readings_can_be_taken():
    first = m.cpu_seconds()
    assert first >= 0
    assert m.cpu_seconds() >= first - 1
    assert 0 < m.free_memory_gib() < 10_000
