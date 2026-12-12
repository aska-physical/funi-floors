"""Read one exact floor or stock request from standard input and emit JSON."""

import argparse
from dataclasses import asdict
from fractions import Fraction
import json
from pathlib import Path
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import stock
from checkerboard import Slab, certify
from fabrication import Spec, Tolerance, detect, order
from verify_guards import strict_parse_json_bytes


def rational(x):
    if type(x) is int:
        return x
    if type(x) is str and len(x) <= 64 and re.fullmatch(r"[0-9]+([./][0-9]+)?", x):
        return Fraction(x)
    raise ValueError("use an integer or quoted decimal or fraction for slab inputs")


def solve(action, data, optimize=stock.optimize):
    if type(data) is not dict:
        raise ValueError("expected a JSON object")
    if action == "slab":
        slab = Slab(**{key: rational(value) for key, value in data.items()})
        result = certify(slab)
        return result.safe, dict(slab=asdict(slab), safe=result.safe,
                                 failed_spans=result.failed_spans, **asdict(result))
    if action == "order":
        if data.keys() != {"spec", "tolerance"}:
            raise ValueError("supply both spec and tolerance")
        decision = detect(Spec(**data["spec"]), Tolerance(**data["tolerance"]), optimize)
        output = asdict(decision)
        if decision.witness:
            output["orders"] = [asdict(order(point, optimize)) for point in decision.witness]
        return decision.status == "CERTIFIED_INVARIANT", output
    if action == "stock":
        if type(data.get("pieces")) is not list or type(data.get("prices", [])) is not list:
            raise ValueError("supply cuts and prices as arrays")
        plan = optimize(**data)
        return True, dict(counts=plan.counts, **asdict(plan))
    raise ValueError("unknown request")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("slab", "order", "stock"))
    parser.add_argument("--library", type=Path, help="trusted shared library built from stock.c")
    args = parser.parse_args()
    try:
        data = strict_parse_json_bytes(sys.stdin.buffer.read(65537), max_bytes=65536)
        optimize = stock.Native(args.library).optimize if args.library else stock.optimize
        passed, output = solve(args.action, data, optimize)
    except (TypeError, ValueError, ZeroDivisionError, OSError, AttributeError) as exc:
        parser.error(str(exc))
    print(json.dumps(output, sort_keys=True, default=str, allow_nan=False))
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
