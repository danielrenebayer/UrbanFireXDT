"""Compare electricity costs per unit, independent of CSV row and column order."""

import csv
import sys


def costs(path):
    with open(path, newline="") as stream:
        rows = csv.reader(stream)
        header = next(rows, [])
        unit = header.index("UnitID")
        cost = header.index("Actual electricity costs [CU]")
        return sorted((row[unit], row[cost]) for row in rows if row)


actual, expected = sys.argv[1:]
if costs(actual) != costs(expected):
    sys.exit(f"Electricity costs per UnitID differ between {actual} and {expected}")
