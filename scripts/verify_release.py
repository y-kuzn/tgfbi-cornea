#!/usr/bin/env python3
"""Check the unpacked archive or the regenerated tables."""
import argparse
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", action="store_true", help="check all original files")
    args = parser.parse_args()
    name = "SHA256SUMS" if args.archive else "RESULTS.sha256"
    failures, total = [], 0
    for line in (ROOT / name).read_text(encoding="utf-8").splitlines():
        digest, rel = line.split("  ", 1)
        path = ROOT / rel
        if not path.is_file():
            failures.append(f"Missing: {rel}")
            continue
        data = path.read_bytes()
        if not args.archive:
            data = data.replace(b"\r\n", b"\n")
        if hashlib.sha256(data).hexdigest() != digest:
            failures.append(f"Changed: {rel}")
        total += 1
    if failures:
        raise SystemExit("\n".join(failures))
    print(f"Verified {total} files against {name}.")


if __name__ == "__main__":
    main()
