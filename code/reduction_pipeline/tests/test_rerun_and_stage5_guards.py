"""Guards of a rerun and of Stage 5: another Eureka! release, earlier output, failed chunks."""

import json
import subprocess
import sys

import eureka
import numpy as np
import pytest
import reduce
import soss_stage123
import white_fit
from driver_helpers import settings


def test_every_eureka_step_refuses_another_release(tmp_path, monkeypatch):
    monkeypatch.setattr(eureka, "__version__", "1.5")
    # the guard comes before the settings are read: no target is touched, and NIRCam and MIRI (no repairs) meet it
    for stage, variant in ((1, ""), (3, ""), (4, "sci")):
        with pytest.raises(RuntimeError, match=r"Eureka! 1\.5 is installed"):
            reduce.run_stage("No-such-target", "mirimage", stage, variant)
    with pytest.raises(RuntimeError, match=r"Eureka! 1\.5 is installed"):
        reduce.run_s5("No-such-target", "sci")
    with pytest.raises(RuntimeError, match=r"Eureka! 1\.5 is installed"):
        reduce.run_s5_chunk(str(tmp_path), "test_nrs1", "1000")


def test_reduce_loads_as_the_stage5_chunks_run_it():
    """run_s5 starts each chunk as `python -I reduce.py`, with the driver's folder off sys.path."""
    load = f"import runpy; runpy.run_path({str(reduce.DRIVER / 'reduce.py')!r}, run_name='chunk')"
    done = subprocess.run([sys.executable, "-I", "-c", load], capture_output=True, text=True, check=False)
    assert done.returncode == 0, done.stderr


def fake_target(monkeypatch, topdir, s: dict) -> None:
    """Point reduce and white_fit at one detector "nrs1" of a test target whose products are in topdir."""
    for module in (reduce, white_fit):
        monkeypatch.setattr(module, "topdir_of", lambda _t: topdir)
        monkeypatch.setattr(module, "detectors", lambda _t: ["nrs1"])
        monkeypatch.setattr(module, "load_settings", lambda _t, _det: s)


@pytest.mark.parametrize("step", ["stage5", "white_fit", "exotedrf"])
def test_a_rerun_refuses_to_mix_with_earlier_output(tmp_path, monkeypatch, step):
    """Stage 5, the white-light fit and exoTEDRF's Stages 1-3 stop before they write or delete anything."""
    fake_target(monkeypatch, tmp_path, settings([]) | {"mode": "G395H", "not_compared": ""})
    (tmp_path / "orbit.json").write_text(json.dumps({"detectors": {}, "planet_orbit": {}}))
    old, run = {
        "stage5": (tmp_path / "nrs1" / "Stage5_sci", lambda: reduce.run_s5("Test-1b", "sci")),
        "white_fit": (tmp_path / "nrs1" / "Stage5_white", white_fit.main),
        "exotedrf": (
            tmp_path / "exotedrf",
            lambda: soss_stage123.run_visit(
                "Test-1b",
                {"defaults": {"SOSS": {}}, "Test-1b": {"mode": "SOSS", "uncal_dir": "uncal"}},
                tmp_path,
                sys.executable,
            ),
        ),
    }[step]
    old.mkdir(parents=True)
    (old / "earlier").write_text("earlier")
    before = sorted(tmp_path.rglob("*"))
    monkeypatch.setattr("sys.argv", ["white_fit.py", "Test-1b"])
    with pytest.raises(FileExistsError, match="would mix with this run's"):
        run()
    assert sorted(tmp_path.rglob("*")) == before  # orbit.json and the earlier output stand


@pytest.mark.parametrize(
    ("case", "message"),
    [("complete", None), ("chunk_fails", r"chunks \[1\] failed"), ("channel_missing", "2 fitted channels, expected 3")],
)
def test_stage5_refuses_a_failed_chunk_or_a_missing_channel(tmp_path, monkeypatch, case, message):
    """Every chunk must exit 0 and every bin must have its fit; with both, the fakes reach the stage log."""
    fake_target(monkeypatch, tmp_path, settings([]) | {"not_compared": ""})
    (tmp_path / "orbit.json").write_text(json.dumps({"detectors": {"nrs1": {"steps": []}}, "planet_orbit": {}}))
    (tmp_path / "logs").mkdir()
    (tmp_path / "nrs1").mkdir()
    np.savetxt(tmp_path / "nrs1" / "bins_sci.txt", [[3.0, 3.02], [3.02, 3.04], [3.04, 3.06]])
    monkeypatch.setattr(reduce, "channel_fit", lambda *_a: {})
    monkeypatch.setattr(reduce, "render_s5", lambda *_a: tmp_path / "ecf")

    class Chunk:  # chunk k (its seed is 1000 + k) fits channel k, as three channels deal over three chunks
        def __init__(self, args, **_kw):
            self.k = int(args[-1].split()[-1]) - 1000
            if not (case == "channel_missing" and self.k == 1):
                run = tmp_path / "nrs1" / "Stage5_sci" / f"chunk{self.k:02d}" / "S5_test" / "ap4_bg8"
                run.mkdir(parents=True)
                (run / f"S5_emcee_fitparams_ch{self.k:02d}.csv").write_text("fit")

        def wait(self) -> int:
            return int(case == "chunk_fails" and self.k == 1)

    monkeypatch.setattr(reduce.subprocess, "Popen", Chunk)
    if message is None:
        reduce.run_s5("Test-1b", "sci")
        assert json.loads((tmp_path / "stage_log.jsonl").read_text())["stage"] == 5
    else:
        with pytest.raises(RuntimeError, match=message):
            reduce.run_s5("Test-1b", "sci")
        assert not (tmp_path / "stage_log.jsonl").exists()
