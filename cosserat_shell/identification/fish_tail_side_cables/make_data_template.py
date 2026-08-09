"""Create the CSV header expected by ``fit_parameters.py``."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

from case_definitions import CABLE_NAMES
from marker_layout import REFERENCE_MARKERS, SHELL_MARKERS


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("data_template.csv"))
    args = parser.parse_args()

    columns = ["trial_id", "repeat_id", "time_s"]
    columns.extend(f"{name}_mass_kg" for name in CABLE_NAMES)
    columns.extend(f"{name}_tension_N" for name in CABLE_NAMES)
    for name in (*REFERENCE_MARKERS, *SHELL_MARKERS):
        columns.extend(f"{name}_{axis}_m" for axis in "xyz")
    with args.output.open("w", newline="", encoding="utf-8") as stream:
        csv.DictWriter(stream, fieldnames=columns).writeheader()
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
