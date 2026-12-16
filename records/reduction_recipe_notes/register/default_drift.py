"""Print each Eureka! default that differs between two source trees, for the NIRSpec settings of Stages 1-5."""

import ast
import pathlib
import sys

META = {
    1: "S1_detector_processing/s1_meta.py",
    2: "S2_calibrations/s2_meta.py",
    3: "S3_data_reduction/s3_meta.py",
    4: "S4_generate_lightcurves/s4_meta.py",
    5: "S5_lightcurve_fitting/s5_meta.py",
}
SKIP = ("WFC3", "Photometry", "photometric", "MIRI", "NIRCam", "NIRISS")


def defaults(root: pathlib.Path, stage: int) -> dict[str, str]:
    """Return the getattr defaults of the non-excluded functions of one stage's meta file, as source text."""
    out: dict[str, str] = {}
    tree = ast.parse((root / META[stage]).read_text())
    for func in (n for n in ast.walk(tree) if isinstance(n, ast.FunctionDef)):
        if any(word in func.name for word in SKIP):
            continue
        for node in ast.walk(func):
            if (
                isinstance(node, ast.Call)
                and getattr(node.func, "id", "") == "getattr"
                and len(node.args) == 3
                and isinstance(node.args[1], ast.Constant)
            ):
                out[node.args[1].value] = ast.unparse(node.args[2])
    return out


old, new = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
for stage in META:
    a, b = defaults(old, stage), defaults(new, stage)
    for key in sorted(set(a) | set(b)):
        if a.get(key) != b.get(key):
            print(f"S{stage} {key:28s} old={a.get(key, '<absent>')[:40]:42s} new={b.get(key, '<absent>')[:40]}")
