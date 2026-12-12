# Checkerboard and drift certificates

**MODEL / CHECKER** for [#1](https://github.com/aska-physical/funi-floors/issues/1),
[#2](https://github.com/aska-physical/funi-floors/issues/2) and
[#7](https://github.com/aska-physical/funi-floors/issues/7). Based on
[the main calculation](../../verify.py) at `f67a037` and the
[earlier audit](../checkerboard-bracing-and-interlock-audit/).
An accepted file verifies calculations, including adverse results. The assemblies remain untested.

| Question | Result under the stated assumptions |
| --- | --- |
| Can uniform pressure stand in for 15/0 kPa? | No. Crown-hinge offset goes from zero to ±35625/694 mm. The 55 mm shell loses even the physical thrust line. |
| Does the 115 mm rib stay in compression? | No. Both local T-section kern limits are exceeded. Using the 380 mm corner depth here would hide tension. |
| Can a key restore compression? | One trial 44 kN key per half is insufficient. Equalizing three panels still leaves a 10/5 kPa pattern. |
| Can the web and end details carry load? | The braced web passes the shear model but lacks local duct clearance. Graded pins pass with the compatible tie and fail with rigid thrust. |
| What changes at 2% drift? | The nonprestressed detailing trigger is active in both scenarios. The stiffer joint also exceeds the hypothetical eccentric punching resistance. |

Read the [arch and key derivation](arch.md), [web, anchor and compatible tie checks](connections.md)
and [seismic assumptions and switches](seismic.md) before using any values.

## Reproduction

From the repository root with Python 3.11+, SymPy for the existing verifier, GCC with
`__int128`, its sanitizer runtimes and `sha256sum` on PATH, run

```sh
studies/checkerboard-seismic/check_all.sh
sha256sum -c SHA256SUMS
```

The new Python calculations use only the standard library. To check a single
certificate from this directory, run

```sh
python3 -I -B certify.py --emit 20000 | cmp - case-20000.json
python3 -I -B certify.py --check < case-20000.json
gcc -std=c11 -O3 -Wall -Wextra -Werror check.c -o /tmp/check-floor
/tmp/check-floor < case-20000.json
```

The two supported cases have rotational stiffness 20000 and 200000 kN·m per unit
drift. Each file is an ordered ASCII JSON object with one field per line, LF
terminators and no spaces. All values are reduced integer pairs `[numerator,denominator]`
with positive denominator. Gate values are 0 or 1 over 1. The `_ok` suffix means
the check passes at 1. A 1 for `reinforcement_required` means the requirement
applies. Units appear in the names. Suffixes `lo` and `hi` enclose a quantity,
and `kN2` and `MPa2` denote squares.

Python matches bounded input to freshly computed bytes. C recognizes the same
grammar in order, checks decimal accumulations, recomputes every field independently,
and requires EOF. Its only input to arithmetic beyond parsing is the validated
stiffness choice. It compares fractions by continued fractions and checks signed
arithmetic after cancellation. Neither verifier reads reference files or digests.
The suite perturbs every field, then tries coordinated changes, equality errors,
overflow, duplicates, malformed encodings and trailing data. A C crash or sanitizer
report fails the suite. The manifest covers the repository files other than itself.

## Open physical work

* [#3](https://github.com/aska-physical/funi-floors/issues/3) needs pull tests
  before sizing the carbon sleeve and wedge. Record slip, peak load and the
  failure sequence. Sudden failure disqualifies a joint.
* [#4](https://github.com/aska-physical/funi-floors/issues/4) needs the four
  panel builds, even, rack and rolling tests, thermal comparisons and destructive
  testing. Verify restraint, seam slip and the assumed hinge behavior experimentally.
* [#5](https://github.com/aska-physical/funi-floors/issues/5) needs coating and
  adhesion trials, a patent review and a full furnace test before any fire rating.
* [#6](https://github.com/aska-physical/funi-floors/issues/6) needs the column
  joint and mould drawings, casting sequence and a source for the recovery strips.
  Connection detailing and cyclic qualification remain open.
