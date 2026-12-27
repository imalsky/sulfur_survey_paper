"""targets.toml and the manifest: modes, detectors and spot windows are known and checked."""

import pytest
import reduce


def test_every_target_and_default_mode_is_known_to_the_manifest():
    import manifest

    table = reduce.load_targets()
    modes = {t["mode"] for name, t in table.items() if name not in ("defaults", "excluded")}
    modes |= {k for k, v in table["defaults"].items() if isinstance(v, dict)}
    assert modes <= set(manifest.MODES), sorted(modes - set(manifest.MODES))


def test_the_manifest_window_is_the_visit_of_the_named_mode():
    import manifest

    rows = [
        {"obs_id": "jw01234-o001_t1_nirspec_g395h", "filters": "F290LP;G395H", "t_min": "1.0", "t_max": "1.1"},
        {"obs_id": "jw01234-o001_t1_nirspec_prism", "filters": "CLEAR;PRISM", "t_min": "1.3", "t_max": "1.4"},
    ]
    assert manifest.visit_window(rows, "1234", 1, "G395H")[:2] == (1.0, 1.1)
    with pytest.raises(ValueError, match="not in that mode"):
        manifest.visit_window(rows, "1234", 1, "F322W2")


def test_a_spot_window_out_of_order_or_without_a_source_is_refused(monkeypatch):
    table = reduce.load_targets()
    w = table["WASP-80b_MIRI_LRS"]["spot_windows"][0]
    for bad in (dict(w, end_bmjd=w["start_bmjd"]), dict(w, source=" ")):
        table["WASP-80b_MIRI_LRS"]["spot_windows"] = [bad]
        monkeypatch.setattr(reduce, "load_targets", lambda t=table: t)
        with pytest.raises(ValueError, match="spot window"):
            reduce.load_settings("WASP-80b_MIRI_LRS", "mirimage")


def test_every_target_lists_its_modes_detectors():
    table = reduce.load_targets()
    for target, t in table.items():
        if not isinstance(t, dict) or "mode" not in t:
            continue
        mode = table["defaults"][t["mode"]]
        want = sorted(k for k, v in mode.items() if isinstance(v, dict))
        got = reduce.detectors(target)
        if t["mode"] == "SOSS" and got == ["order1"]:
            continue  # a SUBSTRIP96 visit holds order 1 only
        if want:
            assert got == want, target


@pytest.mark.parametrize(
    ("changes", "message"),
    [
        ({"pub_file": ""}, "pub_file is empty"),
        ({"spec_hw": 5}, "spec_hw"),  # set in the NIRSpec template, so a value here would be ignored
        ({"gain_from_stage1": True}, "gain_from_stage1"),
        ({"start_trimm_s": 60}, "start_trimm_s"),
    ],
)
def test_a_visit_with_no_published_table_or_a_setting_nothing_reads_is_refused(monkeypatch, changes, message):
    table = reduce.load_targets()
    table["WASP-39b"]["nrs1"].update(changes)
    monkeypatch.setattr(reduce, "load_targets", lambda: table)
    with pytest.raises((KeyError, ValueError), match=message):
        reduce.load_settings("WASP-39b", "nrs1")
