"""Apply one setting change to a copy of the driver. usage: apply.py DRIVER_DIR NAME"""

import pathlib
import sys

d, name = pathlib.Path(sys.argv[1]), sys.argv[2]
CHANGES = {  # name: (file, old text, new text, expected count)
    "base": None,
    "expand8": ("templates/S1.ecf", "expand_mask         10", "expand_mask         8", 1),
    "p3s1": ("templates/S1.ecf", "p3thresh            3", "p3thresh            4", 1),
    "skipsat": ("templates/S1.ecf", "skip_saturation     False", "skip_saturation     True", 1),
    "ignlow": ("targets.toml", "ignore_low = -1", "ignore_low = 600", 1),
    "slity": (
        "templates/S2.ecf",
        "skip_extract_1d         True",
        "skip_extract_1d         True\nslit_y_low None\nslit_y_high None",
        1,
    ),
    "bgstd": ("templates/S3.ecf", "bg_method           median", "bg_method           std", 1),
    "ywin": ("targets.toml", "ywindow = [0, 32]", "ywindow = [1, 30]", 3),
    "med3": ("templates/S3.ecf", "median_thresh   5 ", "median_thresh   3 ", 1),
    "gainonly": ("reduce.py", "        repair_median_frame_clip()\n", "        pass\n", 1),
    "minmu": ("templates/S4.ecf", "minmu\t\t\t0.2", "minmu\t\t\t0.1", 1),
}
change = CHANGES[name]
if change:
    file, old, new, count = change
    p = d / file
    s = p.read_text()
    if s.count(old) != count:
        raise SystemExit(f"{name}: expected {count} of {old!r} in {file}, found {s.count(old)}")
    p.write_text(s.replace(old, new))
