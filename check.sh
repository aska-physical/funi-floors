#!/bin/sh
# Run from any directory. PYTHON selects the interpreter with SymPy and NumPy.
set -eu
cd "$(dirname "$0")"
export CUDA_VISIBLE_DEVICES="" WEIGHTS=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python=${PYTHON:-python3}
study=studies/checkerboard-bracing-and-interlock-audit
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

for flags in "-I -B" "-I -O -B" "-I -B -W error"; do
    echo "Python $flags"
    "$python" $flags verify.py
    "$python" $flags -m unittest discover -s tests
    "$python" $flags "$study/funi_floors_bio_audit.py" --check "$study/funi_floors_bio_certificate.json"
    "$python" $flags "$study/test_funi_floors_bio_r5.py"
done

set -- -std=c11 -O3 -Wall -Wextra -Werror
cc "$@" stock.c tests/stock_test.c -o "$tmp/stock-test"
"$tmp/stock-test"
cc "$@" -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer \
    stock.c tests/stock_test.c -o "$tmp/sanitized"
"$tmp/sanitized"
echo "C11 and ASan/UBSan passed"
cc "$@" -fPIC -shared stock.c -o "$tmp/stock.so"
"$python" -I -B -W error benchmark.py "$tmp/stock.so"
