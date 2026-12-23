"""Print the status of every reduced visit against its published spectrum.

Run from this folder: python comparison_status.py. "passes" and "FAILS" are the driver's pass bar (compare.py). A
failed comparison is "differs, known explanation" or "differs, accepted, cause open" when every failed check has a row
in accepted_comparisons.csv made on this very comparison (methods.md "Accepting a spectrum").
"""

from build_survey import REDUCED, comparison_status


def main() -> None:
    """Print one line per visit that has a compare.json."""
    for record in sorted(REDUCED.glob("*/compare.json")):
        print(f"{record.parent.name:22s} {comparison_status(record.parent.name)}")


if __name__ == "__main__":
    main()
