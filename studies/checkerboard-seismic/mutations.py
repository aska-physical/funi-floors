"""Differential rejection tests over the same byte strings in both languages."""

from fractions import Fraction as Q
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import certify


def mutants(raw):
    rows = raw.splitlines(keepends=True)
    data = json.loads(raw)

    def replace(**changes):
        result = raw
        for name, value in changes.items():
            old = json.dumps(data[name], separators=(",", ":"))
            key = f'"{name}":'.encode()
            if isinstance(value, bytes):
                new = value
            else:
                v = Q(value)
                new = f'[{v.numerator},{v.denominator}]'.encode()
            result = result.replace(key + old.encode(), key + new, 1)
        return result

    # Change each field once in reduced, well-formed JSON. Flip binary gates.
    for name, (n, d) in data.items():
        wrong = 1-n if d == 1 and n in (0, 1) else Q(n+1, d)
        yield name, replace(**{name: wrong})

    # Plausible but wrong assumptions and correlated edits.
    attacks = [
        dict(rotation_kNm=200000),
        dict(half_M1_kNm=0, half_M3_kNm=0, half_e1_mm=0, half_e3_mm=0),
        dict(half_RA_kN=Q(8991, 100), half_RB_kN=Q(4779, 25)),
        dict(rib_limit_mm=Q(380, 6), rib_ok=1),
        dict(shell_first_kPa=0, shell_ok=1),
        dict(shell_critical_q_over_g=Q(44, 149)+Q(1, 10**18)),
        dict(three_residual_M_kNm=0, three_residual_e_mm=0),
        dict(key_reference_kN=Q(405, 4), pair_half_min_keys=3),
        dict(web_min_area_mm2=49, web_min_area_legs_only_mm2=55),
        dict(web_concrete_ok=1, web_local_fit=1),
        dict(end_uniform_nominal_peak_kN=175, end_uniform_nominal_ok=1),
        dict(end_graded_limit_kN=736, end_graded_rigid_ok=1),
        dict(tied_left_e_mm_lo=Q(*data["tied_left_e_mm_hi"])),
        dict(tied_right_kern_ok=1, tied_right_e_mm_hi=0),
        dict(drift=Q(1, 50)-Q(1, 10**18), at_trigger=0),
        dict(ratio_trigger=Q(2, 5), reinforcement_required=0),
        dict(ratio_hi=Q(*data["ratio_lo"]), ratio_lo=Q(*data["ratio_hi"])),
        dict(gamma_v=Q(3, 5), transferred_M_kNm=240),
        dict(collector_kN=400, collector_ok=0),
        dict(ecc_drift_hi=Q(*data["ecc_drift_lo"]), eccentric_first=1),
        dict(switch_K_lo=Q(*data["switch_K_hi"]), switch_K_hi=Q(*data["switch_K_lo"])),
        dict(chord_kN=100, chord_flow_kN_per_m=Q(400, 9)),
    ]
    for j, attack in enumerate(attacks):
        yield f"coupled {j}", replace(**attack)

    for token in (b"true", b"null", b"1", b"[]", b"[9,0]", b"[18,2]", b"[9,-1]",
                  b"[-9,-1]", b"[9,1,1]", b"[09,1]", b"[+9,1]", b"[9,01]",
                  b"[9.0,1]", b"[9e0,1]", b"[NaN,1]", b"[Infinity,1]", b"[true,1]",
                  b'["9",1]', b"[9, 1]", b"["*5000+b"]"*5000,
                  b"["+b"9"*40000+b",1]", b"[9,"+b"9"*100+b"]"):
        yield "token " + repr(token[:20]), replace(span_m=token)
    for n in (2**127-1, 2**127, -2**127, -2**127-1, 2**128+9):
        yield f"range {n}", replace(span_m=n)
    yield "negative zero", replace(half_M2_kNm=b"[-0,1]")
    for j, altered in enumerate((
        b"", b"{}\n", raw[:-1], raw[:-20], raw + b" ", raw + raw, raw + b"\0",
        b"\xef\xbb\xbf" + raw, raw.replace(b"\n", b"\r\n"), raw.replace(b"width", b"\xff"),
        raw.replace(rows[3], b""), raw.replace(rows[3], rows[3]*2),
        raw.replace(rows[3], rows[3]+b'"other":[1,1],\n'),
        raw.replace(rows[3]+rows[4], rows[4]+rows[3]), raw.replace(b"span", br"\u0073pan"),
    )):
        yield f"structure {j}", altered


def exercise(executable, raw, valid, label):
    try:
        certify.verify(raw)
        accepted = True
    except ValueError:
        accepted = False
    if accepted != valid:
        raise ValueError(f"Python verdict for {label}")
    result = subprocess.run([executable], input=raw, capture_output=True, check=False)
    if valid:
        correct = (result.returncode, result.stdout, result.stderr) == (0, b"OK\n", b"")
    else:
        # Never count signals, sanitizer diagnostics or parser crashes as kills.
        lines = result.stderr.splitlines()
        correct = (result.returncode == 2 and result.stdout == b"" and
                   (lines == [b"REJECT"] or (len(lines) == 2 and lines[0].startswith(b"Mismatch in ")
                                              and lines[1] == b"REJECT")))
    if not correct:
        raise ValueError(f"C verdict for {label}: {result!r}")


def run(executable):
    valid = [(HERE / f"case-{k}.json").read_bytes() for k in certify.CASES]
    if len(set(valid)) != 2:
        raise ValueError("expected two distinct controls")
    for k, raw in zip(certify.CASES, valid):
        if certify.certificate(k) != raw:
            raise ValueError("stale certificate")
        exercise(executable, raw, True, k)
    seen = set(valid)
    for label, raw in mutants(valid[0]):
        if raw in seen:
            raise ValueError(f"duplicate mutation {label}")
        exercise(executable, raw, False, label)
        seen.add(raw)
    count = len(seen)-len(valid)
    if count < 50:
        raise ValueError("too few mutations")
    print(f"Accepted {len(valid)} valid certificates each. Rejected Python {count}/{count}, C {count}/{count}.")


if __name__ == "__main__":
    run(sys.argv[1])
