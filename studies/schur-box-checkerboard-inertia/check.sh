#!/bin/sh
# Run from any directory. PYTHON selects the interpreter with SymPy and NumPy.
set -eu
cd "$(dirname "$0")"
export CUDA_VISIBLE_DEVICES="" HF_HUB_OFFLINE=1 WEIGHTS=0 PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python=${PYTHON:-python3}
cc_bin=${CC:-cc}
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

for flags in "-I -B" "-I -O -B" "-I -B -W error"; do
    echo "Python $flags: tests + receipt check"
    "$python" $flags test_schur_box.py
    "$python" $flags benchmark.py --check
done

echo "Compiling independent ISO C11 oracle (-O3 and ASan/UBSan)"
"$cc_bin" -std=c11 -O3 -Wall -Wextra -Werror \
    schur_box_oracle.c -o "$tmp/oracle_O3"
"$cc_bin" -std=c11 -O2 -Wall -Wextra -Werror \
    -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer \
    schur_box_oracle.c -o "$tmp/oracle_asan"

echo "Running 5-way exact byte-parity replay (3x Python -I + C11 -O3 + C11 ASan/UBSan)"
"$python" -I -B replay.py > "$tmp/py_IB.json" 2> "$tmp/py_IB.err"
"$python" -I -O -B replay.py > "$tmp/py_IOB.json" 2> "$tmp/py_IOB.err"
"$python" -I -B -W error replay.py > "$tmp/py_IW.json" 2> "$tmp/py_IW.err"
"$tmp/oracle_O3" > "$tmp/c_O3.json" 2> "$tmp/c_O3.err"
"$tmp/oracle_asan" > "$tmp/c_asan.json" 2> "$tmp/c_asan.err"

for errfile in "$tmp/py_IB.err" "$tmp/py_IOB.err" "$tmp/py_IW.err" "$tmp/c_O3.err" "$tmp/c_asan.err"; do
    if [ -s "$errfile" ]; then
        echo "FAIL: non-empty stderr in $errfile" >&2
        cat "$errfile" >&2
        exit 1
    fi
done

for candidate in "$tmp/py_IOB.json" "$tmp/py_IW.json" "$tmp/c_O3.json" "$tmp/c_asan.json"; do
    if ! cmp -s "$tmp/py_IB.json" "$candidate"; then
        echo "FAIL: 5-way parity mismatch between py_IB.json and $candidate" >&2
        exit 1
    fi
done

replay_sha=$(sha256sum "$tmp/py_IB.json" | awk '{print $1}')
receipt_sha=$("$python" -I -B -W error -c 'import pathlib, sys; sys.path.insert(0, str(pathlib.Path("../..").resolve())); import verify_guards; print(verify_guards.strict_read_json(pathlib.Path("verification_receipt.json"))["replay_sha256"])')
if [ "$replay_sha" != "$receipt_sha" ]; then
    echo "FAIL: replay sha256 $replay_sha != receipt replay_sha256 $receipt_sha" >&2
    exit 1
fi
echo "5-way exact byte parity verified: sha256=$replay_sha (0 B stderr)"

echo "Running live float64-vs-exact benchmark report"
"$python" -I -B -W error benchmark.py --report --c-bin "$tmp/oracle_O3"

echo "Checking SHA256SUMS manifest"
sha256sum -c SHA256SUMS
echo "All schur-box-checkerboard-inertia checks passed"
