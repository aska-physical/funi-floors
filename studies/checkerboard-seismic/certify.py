"""Emit or verify an exact canonical certificate. No general JSON parser needed."""

from fractions import Fraction as Q
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from arch import arch
from connections import connections
from seismic import CASES, seismic
from tied import tied


def certificate(rotation):
    fields = {"version": 1, "rotation_kNm": rotation}
    for block in (arch(), connections(), tied(), seismic(rotation)):
        if fields.keys() & block.keys():
            raise ValueError("duplicate field")
        fields.update(block)
    rows = []
    for name, value in fields.items():
        if type(value) not in (int, Q) or not name.isascii() or not name.isidentifier():
            raise ValueError("unexpected field type")
        n, d = value.numerator, value.denominator
        if not (-(1 << 127) <= n < 1 << 127 and 0 < d < 1 << 127):
            raise ValueError("outside signed integer range")
        rows.append(f'"{name}":[{n},{d}]')
    return ("{\n" + ",\n".join(rows) + "\n}\n").encode("ascii")


def verify(raw):
    # The language has two members. Match canonical bytes after fresh evaluation.
    if type(raw) is not bytes or not any(raw == certificate(k) for k in CASES):
        raise ValueError("certificate mismatch")


def main():
    if sys.argv[1:] == ["--check"]:
        try:
            verify(sys.stdin.buffer.read(32769))
        except ValueError:
            print("REJECT", file=sys.stderr)
            return 2
        print("OK")
    elif len(sys.argv) == 3 and sys.argv[1] == "--emit" and sys.argv[2] in map(str, CASES):
        sys.stdout.buffer.write(certificate(int(sys.argv[2])))
    else:
        raise SystemExit("usage: certify.py --check | --emit {20000,200000}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
