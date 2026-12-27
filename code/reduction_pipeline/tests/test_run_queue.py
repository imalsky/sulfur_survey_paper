"""The queue: the order of jobs, the trial gate, the CPUs, the disk rule, and what is deleted, on stand-in folders."""

import itertools
import json

import planet_orbit
import pytest
import reduce
import run_queue as q
import trial_check

MODE = {"A_SOSS": "SOSS", "A_MIRI_LRS": "MIRI_LRS", "B": "G395H", "C_F322W2": "F322W2"}
ORDER = tuple(MODE)
TRIAL = ORDER[:2]


def a_plan():
    return q.Plan(ORDER, TRIAL, MODE, {v: v.split("_")[0] for v in ORDER})


def names(plan):
    return [(j.kind, j.name) for j in plan.ready()]


def test_every_visit_of_the_survey_is_in_the_order_once():
    not_in_the_sample = ("defaults", "excluded", "WASP-127b", "WASP-94Ab")
    targets = [t for t in reduce.load_targets() if t not in not_in_the_sample]
    assert sorted(q.ORDER) == sorted(targets)
    assert set(q.TRIAL) == set(planet_orbit.visits_of(trial_check.PLANET))
    assert {reduce.load_targets()[v]["mode"] for v in q.TRIAL} == {"SOSS", "F322W2", "MIRI_LRS", "G395H"}


def test_the_trial_holds_back_the_others_and_an_orbit_waits_for_all_visits_of_its_planet():
    plan = a_plan()
    plan.reached.update(dict.fromkeys(ORDER, "extracted"))
    assert names(plan) == [("white", "A_SOSS"), ("white", "A_MIRI_LRS")]
    plan.finish(q.Job("white", "A_SOSS", 4), ok=True)
    assert names(plan) == [("white", "A_MIRI_LRS")]
    plan.finish(q.Job("white", "A_MIRI_LRS", 4), ok=True)
    assert names(plan) == [("orbit", "A")]
    plan.finish(q.Job("orbit", "A", 4), ok=True)
    assert names(plan) == [("fit", "A_SOSS"), ("fit", "A_MIRI_LRS")]
    assert not plan.trial_finished()
    for v in TRIAL:
        plan.finish(q.Job("fit", v, 16), ok=True)
    assert plan.trial_finished()
    assert names(plan) == []
    plan.reached.update(A_SOSS="new", B="new")
    assert plan.to_download() == ["A_SOSS", "B"]
    plan.reached.update(A_SOSS="downloaded", B="downloaded")
    assert names(plan) == [("extract", "A_SOSS"), ("extract", "B")]  # C is extracted, and its fits wait
    plan.reached["A_SOSS"] = "done"
    plan.trial_passed = True
    assert names(plan) == [("extract", "B"), ("white", "C_F322W2")]


def test_a_failed_job_stops_its_visit_and_its_planets_orbit_and_the_trial():
    plan = a_plan()
    plan.reached.update(A_SOSS="extracted", A_MIRI_LRS="white")
    plan.finish(q.Job("white", "A_SOSS", 4), ok=False)
    assert names(plan) == []
    assert plan.trial_failed()


def test_a_lane_is_whole_for_a_wide_job_and_no_cpu_is_given_twice():
    cpus = q.Cpus()
    small = cpus.take(q.NARROW)
    wide = [cpus.take(q.WIDE) for _ in q.LANES[1:]]
    assert cpus.take(q.WIDE) is None
    more = [cpus.take(q.NARROW) for _ in range(3)]
    given = [c for part in (small, *wide, *more) for c in part]
    assert sorted(given) == sorted(c for lane in q.LANES for c in lane)
    assert len(given) <= 80  # the most this account may use
    assert not set(given) & {*range(8), *range(64, 72)}  # another job's cores
    for part in (more[1], small, more[0], more[2]):
        cpus.give_back(part)
    assert sorted(cpus.take(q.WIDE)) == list(q.LANES[0])


def test_a_visit_is_admitted_at_its_peak_beside_what_the_others_still_need():
    def used(visit, extracting):
        return 10.0 if visit == "A" and extracting else 0.0

    disk, free = q.Disk({"A": 30.0, "B": 20.0}, used), q.FLOOR_GIB + 41
    assert disk.has_room("B", {"A": True}, free)  # (30 - 10) + 20 = 40 still to come
    assert not disk.has_room("B", {"A": False}, free)


def test_every_niriss_visit_has_a_peak_from_its_raw_files():
    targets = q.load_targets()
    soss = {v for v in q.ORDER if targets[v]["mode"] == "SOSS"}
    assert set(q.SOSS_RAW_GIB) == soss - set(q.FIRST_RUN_PEAK_GIB)
    assert q.peak_gib("WASP-39b_SOSS") == pytest.approx(30.4)


@pytest.fixture
def folders(tmp_path, monkeypatch):
    """Set up a reductions folder and a parked folder, with every step recorded instead of run."""
    home, parked, ran = tmp_path / "home", tmp_path / "parked", []
    monkeypatch.setattr(q, "REDUCTIONS", home)
    monkeypatch.setattr(q, "detectors", lambda _v: ["d1", "d2"])
    monkeypatch.setattr(q, "load_targets", lambda: {v: {"mode": m} for v, m in MODE.items()})
    monkeypatch.setattr(q, "say", lambda _text: None)

    def step(visit, name, _hours, _cpus, *_command):
        ran.append(name)
        if "_stage" in name:
            det, stage = name.split("_stage")
            (home / visit / det / f"Stage{stage}").mkdir(parents=True)

    monkeypatch.setattr(q, "step", step)
    return home, parked, ran


def test_only_files_on_home_that_will_be_used_count_towards_a_peak(folders):
    home, parked, _ = folders
    for folder in (home / "B" / "uncal", home / "B" / "d1" / "Stage1", parked / "C_F322W2" / "uncal"):
        folder.mkdir(parents=True)
        (folder / "a").write_bytes(b"x" * 2**20)
    (home / "C_F322W2").mkdir()
    (home / "C_F322W2" / "uncal").symlink_to(parked / "C_F322W2" / "uncal")
    assert q.used_gib("B", False) == pytest.approx(2**-10, rel=0.1)
    assert q.used_gib("B", True) == pytest.approx(2 * 2**-10, rel=0.1)
    assert q.used_gib("C_F322W2", False) == 0.0


def test_an_extraction_deletes_its_stage_1_and_2_files_and_no_raw_file(folders):
    home, parked, ran = folders
    (parked / "C_F322W2" / "uncal").mkdir(parents=True)
    (home / "C_F322W2").mkdir(parents=True)
    (home / "C_F322W2" / "uncal").symlink_to(parked / "C_F322W2" / "uncal")
    for v in ("A_MIRI_LRS", "A_SOSS", "B"):
        (home / v / "uncal").mkdir(parents=True)
    (home / "C_F322W2" / "d1" / "Stage1").mkdir(parents=True)  # left by an extraction that was cut short
    for v in ("C_F322W2", "A_MIRI_LRS", "B", "A_SOSS"):
        raw = home / v / "uncal" / "raw_uncal.fits"
        raw.write_text(v)
        q.extract(v, [8])
        assert raw.read_text() == v
        if v != "A_SOSS":
            assert sorted(p.name for p in (home / v / "d1").iterdir()) == ["Stage3"]
    assert ran[:6] == [f"{d}_stage{k}" for k in "123" for d in ("d1", "d2")]
    assert ran[-1] == "soss_stage123"


def test_earlier_products_are_moved_aside_whole(folders):
    home, _, _ = folders
    top = home / "B"
    (top / "d1" / "Stage4_sci").mkdir(parents=True)
    (top / "d1" / "Stage4_sci" / "a").write_text("x")
    (top / "orbit.json").write_text("{}")
    q.set_aside("B", ("Stage4_*", "orbit.json"))
    (old,) = top.glob("superseded_*")
    assert (old / "d1" / "Stage4_sci" / "a").read_text() == "x"
    assert (old / "orbit.json").exists()
    assert not (top / "orbit.json").exists()


def test_only_checks_not_accepted_before_fail_a_visit(folders, tmp_path, monkeypatch):
    home, _, _ = folders
    (home / "B").mkdir(parents=True)
    accepted = tmp_path / "accepted.csv"
    accepted.write_text("target,detector,check\nB,d1,slope\n")
    monkeypatch.setattr(q, "ACCEPTED", accepted)
    ran, d1, code = [], {}, q.FAILED_BAR

    def step(_visit, name, _hours, _cpus, *_command):
        ran.append(name)
        if name == "compare":
            groups = {"d1": {"checks": d1}, "d2": {"checks": {"slope": True}}}
            if code == q.FAILED_BAR:
                (home / "B" / "compare.json").write_text(json.dumps({"groups": groups}))
            raise q.StepError("stand-in", code)

    monkeypatch.setattr(q, "step", step)
    d1.update(slope=False, median=True)
    q.fit("B", [8])
    assert ran == ["stage5_sci", "stage5_pub", "compare", "extra_errors"]
    d1.update(median=False)
    with pytest.raises(RuntimeError, match="d1 median"):
        q.fit("B", [8])
    d1.update(median=True)
    code = 1  # compare.py broke down: the verdict of the last pass must not stand in for it
    with pytest.raises(q.StepError):
        q.fit("B", [8])
    assert not (home / "B" / "compare.json").exists()


@pytest.fixture
def loop(tmp_path, monkeypatch):
    """Stand in for every job and check of the whole loop; return the jobs run, the ones to break, and the log."""
    ran, broken, said = [], set(), []
    monkeypatch.setattr(q, "QUEUE", tmp_path)
    monkeypatch.setattr(q, "MARKERS", tmp_path / "markers")
    monkeypatch.setattr(q, "ORDER", ORDER)
    monkeypatch.setattr(q, "TRIAL", TRIAL)
    monkeypatch.setattr(q, "visits_of", lambda p: sorted(v for v in ORDER if v.split("_")[0] == p))
    monkeypatch.setattr(q, "load_targets", lambda: {v: {"mode": m} for v, m in MODE.items()})
    monkeypatch.setattr(q, "stage3_kept", lambda v: (q.MARKERS / f"{v}.white").exists())
    monkeypatch.setattr(q, "missing_references", list)
    monkeypatch.setattr(q, "used_gib", lambda _v, _on: 0.0)
    monkeypatch.setattr(q, "peak_gib", lambda _v: 1.0)
    monkeypatch.setattr(q, "free_gib", lambda: 100.0)
    monkeypatch.setattr(q, "trial_passes", lambda: ("trial", "check") not in broken)
    monkeypatch.setattr(q, "POLL_S", 0.01)
    monkeypatch.setattr(q, "say", said.append)
    monkeypatch.setattr(q.os, "sched_setaffinity", lambda _pid, _cpus: None)
    monkeypatch.setattr(q, "be_idle", lambda: None)

    def run(job, _cpus):
        ran.append((job.kind, job.name))
        if (job.kind, job.name) in broken:
            raise RuntimeError("stand-in failure")

    monkeypatch.setattr(q, "run", run)
    return ran, broken, said


def test_a_failed_trial_starts_no_fit_of_another_visit(loop):
    ran, broken, _ = loop
    broken.add(("fit", "A_SOSS"))
    assert q.main() == 1
    assert {k for k, n in ran if n.split("_")[0] != "A"} <= {"download", "extract"}
    broken.clear()  # and a restart goes on from the markers, to the end
    ran.clear()
    assert q.main() == 0
    assert ("extract", "A_SOSS") not in ran
    assert ran.index(("fit", "A_SOSS")) < ran.index(("white", "B"))
    assert {n for k, n in ran if k == "fit"} >= {"A_SOSS", "B", "C_F322W2"}


def test_a_cancelled_job_is_done_again_and_is_no_failure(loop, monkeypatch):
    ran, _, said = loop
    run, once = q.run, [("fit", "A_SOSS"), ("extract", "B")]

    def cancelled_once(job, cpus):
        run(job, cpus)
        if (job.kind, job.name) in once:
            once.remove((job.kind, job.name))
            raise q.CancelledError("for others")

    monkeypatch.setattr(q, "run", cancelled_once)
    assert q.main() == 0
    assert ran.count(("fit", "A_SOSS")) == ran.count(("extract", "B")) == 2
    assert not list(q.MARKERS.glob("*.failed"))
    assert not any("TRIAL FAILED" in line for line in said)


def test_a_refused_trial_is_checked_again_on_a_restart_and_a_redone_one_too(loop):
    ran, broken, _ = loop
    broken.add(("trial", "check"))
    for _ in range(2):
        assert q.main() == 1
        assert {k for k, n in ran if n.split("_")[0] != "A"} <= {"download", "extract"}
    broken.clear()
    assert q.main() == 0
    (q.MARKERS / "A_SOSS.done").unlink()
    (q.MARKERS / "B.done").unlink()
    broken.add(("trial", "check"))
    ran.clear()
    assert q.main() == 1
    assert ran == [("fit", "A_SOSS")]


def test_markers_of_another_queue_are_refused(loop):
    q.MARKERS.mkdir()
    (q.MARKERS / "B.done").touch()
    with pytest.raises(ValueError, match="move the folder aside"):
        q.main()
    assert loop[0] == []


def test_a_visit_marked_done_on_an_older_recipe_is_refused(loop, monkeypatch):
    q.MARKERS.mkdir()
    for name in ("B.white", "B.orbit", "B.done"):
        (q.MARKERS / name).touch()
    monkeypatch.setattr(q, "stage3_kept", lambda _v: False)
    with pytest.raises(ValueError, match="B is marked done"):
        q.main()
    assert loop[0] == []


def test_the_queue_waits_when_the_disk_is_short_and_goes_on_when_it_is_not(loop, monkeypatch):
    free = itertools.chain([5.0, 5.0], itertools.repeat(100.0))
    monkeypatch.setattr(q, "free_gib", lambda: next(free))
    assert q.main() == 0
    assert sum("PAUSED" in line for line in loop[2]) == 1


def test_an_unread_quota_only_pauses_and_an_error_in_the_loop_keeps_the_markers_of_running_jobs(loop, monkeypatch):
    replies = itertools.chain([IndexError("no reply")], itertools.repeat(100.0))

    def free():
        reply = next(replies)
        if isinstance(reply, Exception):
            raise reply
        return reply

    monkeypatch.setattr(q, "free_gib", free)
    assert q.main() == 0
    assert any("cannot be read" in line for line in loop[2])
    (q.MARKERS / "B.done").unlink()
    (q.MARKERS / "C_F322W2.done").unlink()
    monkeypatch.setattr(q, "wait", lambda *_a, **_k: 1 / 0)
    with pytest.raises(ZeroDivisionError):
        q.main()
    assert (q.MARKERS / "B.done").exists()
    assert (q.MARKERS / "C_F322W2.done").exists()


@pytest.mark.usefixtures("folders")
def test_a_download_is_tried_again_for_hours_and_then_fails(monkeypatch):
    waits = []

    def refuse(*_a):
        raise q.StepError("no archive", 1)

    monkeypatch.setattr(q, "load_targets", lambda: {"B": {"mode": "G395H", "program": 1, "obs": 2}})
    monkeypatch.setattr(q, "in_manifest", lambda _v: True)
    monkeypatch.setattr(q, "step", refuse)
    monkeypatch.setattr(q.time, "sleep", waits.append)
    with pytest.raises(q.StepError):
        q.download("B")
    assert sum(waits) > 5 * q.HOURS


def test_only_the_listed_segments_of_a_phase_curve_are_downloaded(monkeypatch):
    calls = []
    monkeypatch.setattr(
        q, "load_targets", lambda: {"B": {"mode": "SOSS", "program": 1, "obs": 2, "segments": [12, 13]}}
    )
    monkeypatch.setattr(q, "in_manifest", lambda _v: True)
    monkeypatch.setattr(q, "step", lambda *a: calls.append(a))
    q.download("B")
    assert calls[0][-3:] == ("download", "nis", "12+13")


def test_a_niriss_extraction_cut_short_leaves_no_large_file(folders):
    home, _, _ = folders
    stage1 = home / "A_SOSS" / "exotedrf" / "Stage1"
    stage1.mkdir(parents=True)
    (home / "A_SOSS" / "uncal").mkdir()
    for name in ("a_jump.fits", "a_deepframe.fits"):
        (stage1 / name).touch()
    q.extract("A_SOSS", [8])
    assert [p.name for p in (home / "A_SOSS").rglob("*.fits")] == ["a_deepframe.fits"]


def test_a_visit_too_large_for_the_disk_holds_up_no_other(loop, monkeypatch):
    peak = {"B": 1000.0}
    monkeypatch.setattr(q, "peak_gib", lambda v: peak.get(v, 1.0))

    def pause(_seconds):
        raise InterruptedError  # everything else is done, and the queue would now wait for room

    monkeypatch.setattr(q.time, "sleep", pause)
    with pytest.raises(InterruptedError):
        q.main()
    assert ("fit", "C_F322W2") in loop[0]
    assert ("download", "B") not in loop[0]
