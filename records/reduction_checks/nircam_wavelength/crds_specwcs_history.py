"""History of the NIRCam TSGRISM wavelength reference (specwcs) in CRDS, for F322W2 and F444W, module A, GRISMR.

usage: crds_specwcs_history.py DOWNLOAD_DIR > crds_specwcs_history.log

1. Every operational context in the CRDS context history from 2022-06-01 on: its NIRCam imap, specwcs rmap and the
   TSGRISM F322W2 and F444W specwcs files. Printed only where the pair changes.
2. Each specwcs file met in 1., with its CRDS delivery and activation dates, pedigree and description.
3. Downloads those specwcs files to DOWNLOAD_DIR (read them with python -I).
Needs CRDS_SERVER_URL; CRDS_PATH is only touched by the history call.
"""

import re
import sys
import urllib.request
from pathlib import Path

from crds.client import api

SERVER = "https://jwst-crds.stsci.edu"
START = "2022-06-01"  # science operations began in July 2022
FILTERS = ("F322W2", "F444W")
_cache: dict[str, str] = {}


def mapping_text(name: str) -> str:
    """Text of one CRDS mapping, fetched once."""
    if name not in _cache:
        with urllib.request.urlopen(f"{SERVER}/unchecked_get/mappings/jwst/{name}", timeout=120) as r:
            _cache[name] = r.read().decode()
    return _cache[name]


def child(text: str, key: str) -> str:
    """The mapping a pmap or imap names for KEY (e.g. 'NIRCAM', 'SPECWCS')."""
    m = re.search(rf"'{key}'\s*:\s*'([^']+)'", text)
    if m is None:
        raise SystemExit(f"no {key} entry")
    return m.group(1)


def tsgrism_files(rmap: str) -> tuple[str, ...]:
    """The specwcs file of each filter for NRC_TSGRISM, GRISMR, module A (detector A or NRCALONG)."""
    text = mapping_text(rmap)
    out = []
    for filt in FILTERS:
        pat = rf"\('GRISMR',\s*'(?:A|NRCALONG)',\s*'[^']*NRC_TSGRISM[^']*',\s*'{filt}'\)\s*:\s*UseAfter\(\{{([^}}]*)\}}"
        m = re.search(pat, text)
        if m is None:
            out.append("none")
            continue
        files = re.findall(r"'([^']+\.asdf)'", m.group(1))
        out.append("+".join(files))
    return tuple(out)


def main() -> None:
    """Print the history and fetch the files."""
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    dl = Path(sys.argv[1])
    dl.mkdir(parents=True, exist_ok=True)
    history = [tuple(r) for r in api.get_context_history("jwst")]
    print("1. Operational contexts (CRDS context history) and the TSGRISM specwcs of F322W2 and F444W")
    print("   date (UTC)            context          nircam imap            specwcs rmap                F322W2 / F444W")
    last, seen = None, []
    for date, ctx, _ in history:
        if date[:10] < START or not ctx.endswith(".pmap"):
            continue
        imap = child(mapping_text(ctx), "NIRCAM")
        rmap = child(mapping_text(imap), "SPECWCS")
        files = tsgrism_files(rmap)
        if files != last:
            print(f"   {date[:19]}  {ctx:15s}  {imap:21s}  {rmap:27s} {files[0]} / {files[1]}")
            last = files
            for f in files:
                for one in f.split("+"):
                    if one != "none" and one not in seen:
                        seen.append(one)
    print(f"   (last context in the history: {history[-1][1]}, {history[-1][0][:19]})")
    for extra in ("jwst_1535.pmap",):  # the context of our reductions
        imap = child(mapping_text(extra), "NIRCAM")
        rmap = child(mapping_text(imap), "SPECWCS")
        print(f"   our context {extra}: {imap}, {rmap}, F322W2 / F444W = {' / '.join(tsgrism_files(rmap))}")
    print("\n2. The specwcs files")
    for name in seen:
        info = api.get_file_info("jwst_1535.pmap", name)
        print(
            f"   {name}: delivered {info['delivery_date'][:10]}, activated {info['activation_date'][:10]}, "
            f"pedigree {info['pedigree']}, rejected {info['rejected']}, replaced by {info['replaced_by_filename']}"
        )
        print(f"      description: {info['description'][:400]}")
        print(f"      history: {info['history'][:300]}")
        target = dl / name
        if not target.exists():
            with urllib.request.urlopen(f"{SERVER}/unchecked_get/references/jwst/{name}", timeout=120) as r:
                target.write_bytes(r.read())
    print(f"\n3. Downloaded to {dl.name}/: {', '.join(seen)}")


if __name__ == "__main__":
    main()
