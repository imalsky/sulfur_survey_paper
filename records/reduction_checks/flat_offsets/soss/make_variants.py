"""Write one yaml per Stage 2-3 variant of the WASP-39b SOSS second pass, from the production yaml, one change each."""
import json, re
S = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/flat_offsets/soss"
base = open(f"{S}/production_secondpass.yaml").read()
sc = json.load(open(f"{S}/scales.json"))
P_SCALE = 0.88731  # production second-pass Stage 2 scale (logs/soss_secondpass_2.log)
def sub(text, key, val):
    new, k = re.subn(rf"^{key}\s*:.*$", f"{key} : {val}", text, flags=re.M)
    assert k == 1, key
    return new
V = {
    "V0_control": {},
    "V1_ers_region": {"stage2_kwargs": "{'BackgroundStep': {'background_coords1': [210, 250, 300, 500]}}"},
    "V2_ers_order": {"soss_background_file": f"'{S}/M_over_flat.npy'",
                     "stage2_kwargs": "{'BackgroundStep': {'scale1': [%r]}}" % sc["raw_ers_median"]},
    "V3_no_int_oof": {"OneOverFStep_int": "'skip'"},
    "V6_scale_x1.0107": {"stage2_kwargs": "{'BackgroundStep': {'scale1': [%r]}}" % (P_SCALE * 1.0107)},
    "V7_scale_0.909": {"stage2_kwargs": "{'BackgroundStep': {'scale1': [0.909]}}"},
}
for name, ch in V.items():
    t = base
    for k, v in ch.items():
        t = sub(t, k, v)
    open(f"{S}/{name}.yaml", "w").write(t)
    print(name, ch)
t = sub(base, "extract_width", "25"); open(f"{S}/V4_box25.yaml", "w").write(t); print("V4_box25 extract_width 25")
