"""Compare regenerated research outputs with a preserved reference directory.

Numeric differences use documented reproducibility tolerances, not continuum
accuracy bounds. Changed metadata, images and structural mismatches require
review. Only the absence of tracked reference outputs fails the command;
numerical discrepancies are reported for explicit scientific disposition.
"""
import argparse
import csv
import hashlib
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np
from PIL import Image

ROOTS = ("results", "results-offset", "results-coupled", "results-t6")
RTOL = 1e-8
ATOL = 1e-12
FLUX_ATOL = 2e-11


def inventory(root):
    return {
        p.relative_to(root).as_posix(): p
        for name in ROOTS for p in (root / name).rglob("*") if p.is_file()
    }


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class Differences:
    def __init__(self):
        self.counts = Counter()
        self.examples = []
        self.max_abs = 0.0

    def record(self, kind, location, old, new):
        self.counts[kind] += 1
        if len(self.examples) < 20:
            safe = lambda value: str(value) if isinstance(value, float) and not math.isfinite(value) else value
            self.examples.append({"kind": kind, "location": location,
                                  "reference": safe(old), "regenerated": safe(new)})

    def value(self, old, new, location, field="", *, csv_value=False):
        if old == new and type(old) is type(new):
            if isinstance(old, float) and not math.isfinite(old):
                self.record("nonfinite_difference", location, str(old), str(new))
            elif csv_value and isinstance(old, str) and old.strip().lower() in {"nan", "inf", "+inf", "-inf", "infinity", "+infinity", "-infinity"}:
                self.record("nonfinite_difference", location, old, new)
            return
        if field == "elapsed_wall_s":
            try:
                valid = all(math.isfinite(float(x)) and float(x) >= 0 for x in (old, new))
            except (TypeError, ValueError, OverflowError):
                valid = False
            if valid:
                self.counts["runtime_difference"] += 1
                return
        if isinstance(old, bool) or isinstance(new, bool) or old is None or new is None:
            self.record("metadata_difference", location, str(old), str(new))
            return
        if not csv_value and (isinstance(old, str) or isinstance(new, str)):
            self.record("metadata_difference", location, str(old), str(new))
            return
        # Integral identifiers, counts and indices require exact agreement.
        if (type(old) is int and type(new) is int) or (csv_value and all(isinstance(x, str) and x.lstrip("+-").isdigit() for x in (old, new))):
            if int(old) != int(new):
                self.record("structure_difference", location, old, new)
            return
        try:
            a, b = float(old), float(new)
        except (TypeError, ValueError, OverflowError):
            self.record("metadata_difference", location, old, new)
            return
        if not (math.isfinite(a) and math.isfinite(b)):
            self.record("nonfinite_difference", location, str(old), str(new))
            return
        delta = abs(a-b)
        if not math.isfinite(delta):
            self.record("numeric_difference", location, str(old), str(new))
            return
        self.max_abs = max(self.max_abs, delta)
        atol = FLUX_ATOL if field in ("heat_flux_x_W_per_m2", "heat_flux_y_W_per_m2") else ATOL
        if delta > atol + RTOL*abs(a):
            self.record("numeric_difference", location, old, new)
        elif delta:
            self.counts["numeric_within_tolerance"] += 1

    def tree(self, old, new, location="$", field=""):
        if isinstance(old, dict) and isinstance(new, dict):
            for key in sorted(old.keys() | new.keys()):
                loc = f"{location}.{key}"
                if key not in old or key not in new:
                    self.record("structure_difference", loc, key in old, key in new)
                else:
                    self.tree(old[key], new[key], loc, key)
        elif isinstance(old, list) and isinstance(new, list):
            if len(old) != len(new):
                self.record("structure_difference", location, len(old), len(new))
            for i, (a, b) in enumerate(zip(old, new)):
                self.tree(a, b, f"{location}[{i}]", field)
        elif isinstance(old, (dict, list)) or isinstance(new, (dict, list)):
            self.record("structure_difference", location, type(old).__name__, type(new).__name__)
        else:
            self.value(old, new, location, field)

    def summary(self):
        review = any(self.counts[key] for key in (
            "numeric_difference", "metadata_difference", "structure_difference", "nonfinite_difference"))
        return {"status": "review_required" if review else "within_tolerance",
                "counts": dict(self.counts), "max_absolute_numeric_difference": self.max_abs,
                "examples": self.examples}


def compare_file(old, new):
    identical = digest(old) == digest(new)
    d = Differences()
    if old.suffix == ".csv":
        with old.open(encoding="utf-8", newline="") as f:
            a = list(csv.reader(f))
        with new.open(encoding="utf-8", newline="") as f:
            b = list(csv.reader(f))
        if not a or not b or a[0] != b[0] or len(a) != len(b):
            return {"status": "review_required", "reason": "CSV header or row count differs",
                    "reference_rows": len(a), "regenerated_rows": len(b)}
        for row, (ar, br) in enumerate(zip(a[1:], b[1:]), 2):
            if len(ar) != len(a[0]) or len(br) != len(a[0]):
                d.record("structure_difference", f"row {row}", len(ar), len(br))
                continue
            for field, x, y in zip(a[0], ar, br):
                d.value(x, y, f"row {row}, {field}", field, csv_value=True)
        result = d.summary()
        if identical and result["status"] == "within_tolerance":
            result["status"] = "byte_identical"
        return result
    if old.suffix == ".json":
        d.tree(json.loads(old.read_text(encoding="utf-8")),
               json.loads(new.read_text(encoding="utf-8")))
        result = d.summary()
        if identical and result["status"] == "within_tolerance":
            result["status"] = "byte_identical"
        return result
    if old.suffix == ".png":
        with Image.open(old) as a, Image.open(new) as b:
            if a.size != b.size:
                return {"status": "review_required", "reason": "image dimensions differ",
                        "reference_size": a.size, "regenerated_size": b.size}
            ar = np.asarray(a.convert("RGBA"))
            br = np.asarray(b.convert("RGBA"))
            changed = int(np.count_nonzero(np.any(ar != br, axis=2)))
        return {"status": "review_required" if changed else ("byte_identical" if identical else "pixel_identical"),
                "changed_pixels": changed, "total_pixels": int(ar.shape[0]*ar.shape[1])}
    return {"status": "byte_identical"} if identical else {"status": "review_required", "reason": "unsupported changed file type"}


def compare_outputs(reference, candidate):
    a, b = inventory(reference), inventory(candidate)
    if not a:
        raise ValueError("reference output inventory is empty")
    entries = {}
    for name in sorted(a.keys() | b.keys()):
        if name not in a:
            entries[name] = {"status": "new_output", "sha256_regenerated": digest(b[name])}
        elif name not in b:
            entries[name] = {"status": "missing_output", "sha256_reference": digest(a[name])}
        else:
            entries[name] = compare_file(a[name], b[name])
            entries[name].update(sha256_reference=digest(a[name]), sha256_regenerated=digest(b[name]))
    counts = Counter(x["status"] for x in entries.values())
    return {"reference_files": len(a), "regenerated_files": len(b),
            "relative_tolerance": RTOL, "absolute_tolerance": ATOL,
            "heat_flux_component_absolute_tolerance_W_per_m2": FLUX_ATOL,
            "excluded_nondeterministic_field": "elapsed_wall_s",
            "counts": dict(counts), "files": entries}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--candidate", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    report = compare_outputs(args.reference, args.candidate)
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in report.items() if k != "files"}, indent=2))
    return 1 if report["counts"].get("missing_output") else 0


if __name__ == "__main__":
    raise SystemExit(main())
