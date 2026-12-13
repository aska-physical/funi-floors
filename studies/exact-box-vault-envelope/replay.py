"""Print the reproducible certificate and optionally save all rows for C replay."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
import sys

# Isolated Python deliberately omits the script directory.
sys.path.insert(0, str(Path(__file__).resolve().parent))
import controls
import modes
from vault import Box, catalogue_box, envelope, failure_mask


def pareto(candidates):
    """In ascending material order, keep all ties at strictly better thrusts."""
    best = None
    for (material, thrust), group in groupby(sorted(candidates), key=lambda r: r[:2]):
        if best is None or thrust < best:
            yield from group
            best = thrust


def sweep(emit):
    nominal, robust = Counter(), Counter()
    crossings = Counter()
    clearances = None
    candidates = []
    for t in range(50, 101, 2):
        for f in range(210, 421, 5):
            box = catalogue_box(t, f)
            centre = box.midpoint()
            point = Box(centre, centre)
            roots = controls.catalogue_roots(box)
            nominal_roots = controls.catalogue_roots(point)
            crossings[roots] += 1
            for s in range(400, 901, 25):
                worst = envelope(box, s)
                n = failure_mask(point, envelope(point, s))
                b = failure_mask(box, worst)
                controls.require(n | b == b, "nominal failure absent from box")
                controls.require((b & 1) == (roots == 2) and (n & 1) == (nominal_roots == 2),
                                 "kern decision differs from root test")
                nominal[n] += 1
                robust[b] += 1
                emit(f"{t} {f} {s} {n} {b}")
                if not b:
                    material = 24 + Q(300*(t - 24), s)
                    candidates.append((material, worst.thrust, t, f, s))
                    margins = (box.low.thickness/6 - worst.eccentricity,
                               box.low.mu - worst.shear_ratio,
                               box.low.capacity - worst.edge_stress)
                    clearances = tuple(map(min, clearances or margins, margins))

    front = list(pareto(candidates))
    controls.require(clearances and min(clearances) > 0, "non-strict joint margin")
    total = sum(robust.values())
    emit(f"total {total} {nominal[0]} {robust[0]} {len(front)}")
    for m, h, t, f, s in front:
        emit(f"front {t} {f} {s} {m} {h}")
    return {"designs": total, "nominal_pass": nominal[0], "box_pass": robust[0],
            "nominal_mask_counts": dict(nominal), "box_mask_counts": dict(robust),
            "critical_half_root_counts_by_geometry": dict(crossings),
            "minimum_passing_margins": dict(zip(("mm", "friction", "MPa"), map(str, clearances))),
            "pareto_count": len(front), "pareto_columns": ["t", "f", "s", "mm", "N"],
            "pareto": [[t, f, s, str(m), str(h)] for m, h, t, f, s in front]}


def certificate(stream=None):
    digest = sha256()

    def emit(row):
        data = (row + "\n").encode("ascii")
        digest.update(data)
        if stream is not None:
            stream.write(data)

    static = controls.report()
    modal = modes.report()
    bounds = (modes.NOMINAL_LOWER, modes.NOMINAL_UPPER, modes.LOWER, modes.UPPER)
    emit("folds " + " ".join(str(x*10**9) for x in bounds))
    counts = [sum(r) for r in modal["perfect"]["binary64"]["by_index"]]
    failures = [int(static["root_tests"][k]["sturm"] == 2)
                for k in ("below", "tangent", "above")]
    emit("controls " + " ".join(map(str, [static["corner_pass"], *failures, *counts])))
    catalogue = sweep(emit)
    return {"static": static, "modes": modal, "catalogue": catalogue,
            "replay_sha256": digest.hexdigest()}


if __name__ == "__main__":
    if len(sys.argv) == 1:
        result = certificate()
    elif len(sys.argv) == 3 and sys.argv[1] == "--rows":
        with open(sys.argv[2], "xb") as output:
            result = certificate(output)
    else:
        raise SystemExit("usage: replay.py [--rows NEW_FILE]")
    print(json.dumps(result, indent=2, sort_keys=True))
