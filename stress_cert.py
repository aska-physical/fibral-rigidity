"""Replay stress certificates or reproduce the committed examples."""

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from prestress.certificate import MAX_BYTES, export, verify
from prestress.examples import examples


def read(path):
    with path.open("rb") as stream:
        return stream.read(MAX_BYTES + 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--emit", metavar="NAME", help="write one example to stdout")
    group.add_argument(
        "--check", nargs="+", metavar="FILE", type=Path, help="verify self-contained certificates"
    )
    args = parser.parse_args()
    if args.emit:
        for name, case in examples():
            if name == args.emit:
                sys.stdout.buffer.write(export(*case))
                return
        parser.error("unknown example")
    if args.check:
        files = args.check
    else:
        files = []
        for name, case in examples():
            path = ROOT / "results" / "prestress" / f"{name}.cert"
            if read(path) != export(*case):
                raise ValueError(f"{name} differs from recomputation")
            files.append(path)
    for path in files:
        report = verify(read(path))
        result = "positive" if report.stable else report.witness
        if report.mechanisms == 0:
            result = "first-order rigid"
        if report.energy:
            a, b, root = report.energy
            result += f" checker=({a},{b}) root={root if b else 'flat'}"
        print(
            f"PASS {path.name} rank={report.rank} m={report.mechanisms} "
            f"s={report.stresses} inertia={report.inertia} {result}"
        )


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as exc:
        sys.exit(f"FAIL {exc}")
