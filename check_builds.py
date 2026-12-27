"""Compare the 32 generated CSVs in two build directories, cell for cell."""
import argparse
from pathlib import Path

from reproduce import compare, references
from analysis.decimal_audit import verify_summaries


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", type=Path)
    parser.add_argument("second", type=Path)
    args = parser.parse_args()
    if args.first.samefile(args.second):
        parser.error("Specify two different directories")
    for ref in references():
        a, b = args.first / ref.name, args.second / ref.name
        if a.samefile(b):
            raise ValueError(f"{a.name} is the same file on both sides")
        compare(a, b)
    for folder in (args.first, args.second):
        verify_summaries(folder)
    print("32/32 tables agree directly. Supplement A duration summaries verified.")


if __name__ == "__main__":
    main()
