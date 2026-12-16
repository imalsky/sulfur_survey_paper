"""Change the Stage 4 column masking of one driver copy: m7 (Eureka! default test) or m7dq (that, plus DQ columns).

usage: column_rule_apply.py DRIVER_DIR m7|m7dq [DQ_LIST XLO XHI]
DQ_LIST is the output of static_dq_columns.py; its columns inside [XLO, XHI) are widened by one column each side.
"""

import pathlib
import re
import sys

driver, name = pathlib.Path(sys.argv[1]), sys.argv[2]
path = driver / "templates" / "S4.ecf"
text = path.read_text()


def sub(old: str, new: str) -> None:
    """Replace the one occurrence of a string in the control file text, or stop if it is not found once."""
    global text
    if text.count(old) != 1:
        raise SystemExit(f"{path}: expected one {old!r}, found {text.count(old)}")
    text = text.replace(old, new)


sub("mad_sigma           15 ", "mad_sigma           7 ")
sub("mad_box_width       20 ", "mad_box_width       21 ")
if name == "m7dq":
    dq_list, xlo, xhi = sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
    flagged = [int(m.group(1)) for m in re.finditer(r"^column (\d+) ", pathlib.Path(dq_list).read_text(), re.M)]
    columns = sorted({c + d for c in flagged if xlo <= c < xhi for d in (-1, 0, 1) if xlo <= c + d < xhi})
    sub("# mask_columns  []", f"mask_columns  {columns}".replace(" ", "").replace("mask_columns", "mask_columns  "))
    print(f"{len(columns)} columns from {len([c for c in flagged if xlo <= c < xhi])} flagged")
elif name != "m7":
    raise SystemExit(f"unknown variant {name!r}")
path.write_text(text)
