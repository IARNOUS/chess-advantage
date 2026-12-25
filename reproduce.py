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

def compare(actual, reference):
    with actual.open(newline="") as a, reference.open(newline="") as b:
        for i, (x, y) in enumerate(zip(csv.reader(a), csv.reader(b), strict=True), 1):
            for left, right in zip(x, y, strict=True):
                if left == right:
                    continue
                try:
                    v, w = float(left), float(right)
                    if math.isclose(v, w, rel_tol=1e-7, abs_tol=1e-8):
                        continue
                except ValueError:
                    pass
                raise ValueError(f"{actual.name} row {i}: {left} != {right}")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figures", action="store_true", help="Render seven PDFs after validation")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run without Python optimization so the statistical assertions are enabled.")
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
        files = sorted((ROOT / "results").glob("*.csv"))
        if len(files) != 32:
            raise ValueError("Expected 32 reference tables")
        for ref in files:
            compare(work / ref.name, ref)
        if args.figures and len(list(work.glob("Figure_*.pdf"))) != 7:
            raise ValueError("Expected seven figures")
        destination = ROOT / "build"
        destination.mkdir(exist_ok=True)
        for f in work.iterdir():
            if f.suffix in {".csv", ".txt", ".pdf"}:
                shutil.copyfile(f, destination / f.name)
        print("Verified all 32 CSV files. Outputs are in build/.")

if __name__ == "__main__":
    main()
