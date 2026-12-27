"""Recalculate the published CSV files in a fresh working directory."""
import argparse
import csv
import hashlib
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent

def references():
    files = sorted((ROOT / "results").glob("*.csv"))
    digest = hashlib.sha256()
    for f in files:
        digest.update(f.name.encode("ascii") + bytes(1) + hashlib.sha256(f.read_bytes()).digest())
    if len(files) != 32 or digest.hexdigest() != "8358c8b8297d49147e67dad70eb7d9cdbfa9cd22e24be2fc8d045b7d016281d4":
        raise ValueError("The 32 archived reference tables have changed")
    return files


def same(left, right):
    if left == right:
        return True
    if isinstance(right, str) and left.lstrip("-").isdigit() and right.lstrip("-").isdigit():
        return int(left) == int(right)
    try:
        v, w = float(left), float(right)
        return math.isfinite(v) and math.isfinite(w) and math.isclose(v, w, rel_tol=1e-7, abs_tol=1e-8)
    except ValueError:
        return False


def compare(actual, reference, projections=None):
    """Check ordinary cells directly and duration-dependent cells both ways."""
    old, new = projections or ({}, {})
    historical = old.get(reference.name)
    refitted = new.get(reference.name)
    differences = 0
    with actual.open(newline="") as a, reference.open(newline="") as b:
        x, y = csv.reader(a), csv.reader(b)
        columns = next(y)
        if next(x) != columns or len(set(columns)) != len(columns):
            raise ValueError(f"{actual.name}: invalid header")
        n = 0
        for n, (fresh, archived) in enumerate(zip(x, y, strict=True), 1):
            checks = {} if historical is None else historical[n-1]
            if not checks.keys() <= set(columns):
                raise ValueError(f"{actual.name}: missing projected columns")
            for field, left, right in zip(columns, fresh, archived, strict=True):
                location = f"{actual.name} row {n+1}, {field}"
                if field in checks:
                    if not same(right, checks[field]):
                        raise ValueError(f"{location}: archived propagation mismatch")
                    if not same(left, refitted[n-1][field]):
                        raise ValueError(f"{location}: independent Decimal comparison failed")
                    differences += int(not same(left, right))
                elif not same(left, right):
                    raise ValueError(f"{location}: {left} != {right}")
        if historical is not None and n != len(historical):
            raise ValueError(f"{actual.name}: wrong row count")
    return differences


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figures", action="store_true", help="Render seven PDFs after validation")
    parser.add_argument("--strict-archive", action="store_true",
                        help="Also require direct numerical agreement with every historical coefficient and derived field")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run without Python optimization so the statistical assertions are enabled.")
    files = references()
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        for line in (ROOT / "data/SHA256SUMS").read_text().splitlines():
            expected, name = line.split()
            source = ROOT / "data" / name
            if hashlib.sha256(source.read_bytes()).hexdigest() != expected:
                raise ValueError(f"Input checksum failed for {name}")
            if source.suffix==".npz" and source.parent.name=="data":
                shutil.copyfile(source, work / name)
        shutil.copyfile(ROOT / "data/blobs.json", work / "blobs.json")
        scripts = ["checks", "verify", "review", "stress", "profile_check", "landmarks", "window_audit", "endings", "uncertainty",
                   "timing", "validate_timing", "timing_u", "move_profiles", "mate_clock",
                   "timing_profile", "timing_scales"]
        if args.figures:
            scripts.append("figures")
        for script in scripts:
            print(f"Running {script}.py", flush=True)
            result = subprocess.run([sys.executable, "-B", str(ROOT / "analysis" / (script + ".py"))] + ([str(ROOT)] if "timing" in script else []),
                                    cwd=work, stdout=subprocess.PIPE, check=True)
            (work / (script + ".txt")).write_bytes(result.stdout)
        from analysis.decimal_audit import audit, verify_summaries
        print("Running independent Decimal fits...", flush=True)
        projections = audit(ROOT / "results", work)
        changed = {}
        for ref in files:
            differences = compare(work / ref.name, ref, projections)
            if differences:
                changed[ref.name] = differences
        print("Direct differences outside tolerance vs historical duration fields:", changed)
        verify_summaries(ROOT / "results")
        verify_summaries(work)
        print("Supplement A fit counts, medians and transfer summaries agree.")
        if args.strict_archive:
            for ref in files:
                compare(work / ref.name, ref)
        if args.figures and len(list(work.glob("Figure_*.pdf"))) != 7:
            raise ValueError("Expected seven figures")
        destination = ROOT / "build"
        destination.mkdir(exist_ok=True)
        for f in work.iterdir():
            if f.suffix in {".csv", ".txt", ".pdf"}:
                shutil.copyfile(f, destination / f.name)
        print("Verified 32 tables (25 direct, 7 with independent duration checks). Outputs are in build/.")

if __name__ == "__main__":
    main()
