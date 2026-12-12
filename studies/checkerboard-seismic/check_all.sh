#!/bin/sh
# Run from any directory with Python (including SymPy) and GCC on PATH.
set -eu
export CUDA_VISIBLE_DEVICES="" LC_ALL=C
cd "$(dirname "$0")/../.."
study=studies/checkerboard-seismic
prior=studies/checkerboard-bracing-and-interlock-audit
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
flags="-std=c11 -O3 -Wall -Wextra -Werror"
sanitize="-fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -fno-inline -no-pie"
for target in check test_rational; do
    gcc $flags "$study/$target.c" -o "$tmp/$target"
    gcc $flags $sanitize "$study/$target.c" -o "$tmp/$target-san"
done

for exe in "$tmp/test_rational" "$tmp/test_rational-san"; do
    "$exe"
    for n in 1 2 3 4 5 6 7 8 9 10 11 12; do
        rc=0
        "$exe" "$n" > "$tmp/out" 2> "$tmp/err" || rc=$?
        test "$rc" = 2 && test ! -s "$tmp/out" && test "$(cat "$tmp/err")" = REJECT || {
            cat "$tmp/err" >&2
            exit 1
        }
    done
done
echo "Checked arithmetic passed both builds, including 12 expected rejections."

# unittest writes timing and intentional negative-test diagnostics to stderr.
# Retain the raw stdout of every command, and show full diagnostics on failure.
suite() {
    python3 "$@" 2> "$tmp/tests" || { cat "$tmp/tests" >&2; exit 1; }
    grep -q '^OK$' "$tmp/tests" || { cat "$tmp/tests" >&2; exit 1; }
    awk '/^Ran [0-9]+ tests/ {print $2 " tests passed"}' "$tmp/tests"
}

run_mode() {
    python3 "$@" verify.py
    suite "$@" -m unittest discover -s tests
    python3 "$@" "$prior/funi_floors_bio_audit.py" --check "$prior/funi_floors_bio_certificate.json"
    suite "$@" "$prior/test_funi_floors_bio_r5.py"
    suite "$@" "$study/test_mechanics.py"
    for k in 20000 200000; do
        python3 "$@" "$study/certify.py" --emit "$k" > "$tmp/emitted"
        cmp "$study/case-$k.json" "$tmp/emitted"
        python3 "$@" "$study/certify.py" --check < "$tmp/emitted"
        "$tmp/check" < "$tmp/emitted"
    done
    python3 "$@" "$study/mutations.py" "$tmp/check"
}

run_mode -I -B > "$tmp/plain"
run_mode -I -O -B > "$tmp/optimized"
run_mode -I -B -W error > "$tmp/warnings"
cmp "$tmp/plain" "$tmp/optimized"
cmp "$tmp/plain" "$tmp/warnings"
cat "$tmp/plain"
printf 'Three identical stdout streams, SHA-256 '
sha256sum < "$tmp/plain" | cut -d' ' -f1
echo "Sanitized verifier"
python3 -I -B -W error "$study/mutations.py" "$tmp/check-san"
