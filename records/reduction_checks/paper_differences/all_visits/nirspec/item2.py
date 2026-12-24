"""Item 2: HAT-P-30b NRS2 (paper Stagger LD + paper orbit) and WASP-107b G395H NRS1 (Sing recipe) on current light curves."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nirspec")
from score import score, line
import lib as L
which = sys.argv[1]
S = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/depth_offsets/"
if which == "hatp30b":
    t, det = "HAT-P-30b", "nrs2"
    v = L.our_visit(t, det)
    paper = dict(t0=60380.139345, a=6.7989, inc=82.7175)
    ld = np.loadtxt(S + "hatp30b/HAT-P-30b_nrs2_their_ld.csv", delimiter=",", comments="#")
    a = (v["time"], v["flux"], v["err"], v["mask"]); kw = dict(steps=v["steps"], ramp=False)
    orb = dict(v["orbit"], **paper)
    print("baseline from compare:", line(score(t, det, v["lo"], v["hi"], v["d_emcee"], v["e_ours"])))
    for name, o, l in (("our orbit, our MPS LD (refit)", v["orbit"], v["ld"]), ("paper Stagger LD only", v["orbit"], ld),
                       ("paper orbit only", orb, v["ld"]), ("paper Stagger LD + paper orbit", orb, ld)):
        d, e, u, chi = L.fit_all(*a, o, l, **kw)
        print(f"{name:34s}:", line(score(t, det, v["lo"], v["hi"], d, e)), flush=True)
    print("LD du1,du2 (ours - paper) median", np.median(v["ld"][:, 0] - ld[:, 0]), np.median(v["ld"][:, 1] - ld[:, 1]))
else:
    sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/WASP-107b_checks/g395h_slope")
    import fitlib as fl
    fl.NPROC = 2
    t, det = "WASP-107b_G395H", "nrs1"
    lc = fl.load(det)
    ldc = pd.read_csv(fl.LOGS / "ld_coeffs.csv"); ldc = ldc[ldc.det == det].reset_index(drop=True)
    wave = 0.5 * (lc["wave_low"] + lc["wave_hi"])
    print("ld_coeffs wave vs current bins, max diff um:", np.abs(ldc.wave.to_numpy() - wave).max(), len(ldc), len(wave))
    THEIRS = fl.their_orbit()
    ours = fl.OURS[det]
    print("our current orbit", ours, "\ntheir orbit [E]", THEIRS)
    cases = {
        "base (our current orbit/LD, production clip)": dict(u=lc["ld_quad"], orbit=ours, keep=fl.keep_mask(len(lc["t"]))),
        "Sing LD (mu_min 0) + their orbit [E] + trim 3": dict(u=ldc[["sing_mu00_u1", "sing_mu00_u2"]].to_numpy(), orbit=THEIRS, keep=fl.keep_mask(len(lc["t"]), (fl.CLIP_PROD,), fl.TRIM)),
        "same + spot template, no clip (their recipe)": dict(u=ldc[["sing_mu00_u1", "sing_mu00_u2"]].to_numpy(), orbit=THEIRS, keep=fl.keep_mask(len(lc["t"]), [], fl.TRIM), spot=True),
        "Sing LD (mu_min 0.1) + their orbit + trim + spot": dict(u=ldc[["sing_mu01_u1", "sing_mu01_u2"]].to_numpy(), orbit=THEIRS, keep=fl.keep_mask(len(lc["t"]), [], fl.TRIM), spot=True),
    }
    for name, c in cases.items():
        spot = fl.spot_template(lc, c["orbit"]) if c.get("spot") else None
        res = fl.run_case(det, c["u"], c["orbit"], c["keep"], spot=spot, lc=lc)
        d = res.d.to_numpy() * 1e-6
        e = 2 * res.rp.to_numpy() * res.rp_err.to_numpy()
        print(f"{name:50s}:", line(score(t, det, lc["wave_low"], lc["wave_hi"], d, e)), flush=True)
