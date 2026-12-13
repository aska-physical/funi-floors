#!/bin/sh
set -eu
cd "$(dirname "$0")"
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for flags in "-I -B" "-I -O -B" "-I -B -W error"; do
    echo "python3 $flags"
    python3 $flags replay.py --rows "$tmp/rows" > "$tmp/report"
    cmp certificate.json "$tmp/report"
    if test -f "$tmp/reference"; then
        cmp "$tmp/reference" "$tmp/rows"
        rm "$tmp/rows"
    else
        mv "$tmp/rows" "$tmp/reference"
    fi
done

set -- -std=c11 -pedantic-errors -Wall -Wextra -Werror -Wshadow -Wconversion
gcc "$@" -O3 sweep.c -o "$tmp/optimised"
gcc "$@" -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all \
    -fno-omit-frame-pointer -no-pie sweep.c -o "$tmp/sanitised"
for build in optimised sanitised; do
    "$tmp/$build" > "$tmp/native"
    cmp "$tmp/reference" "$tmp/native"
    printf '%s ' "$build"
    "$tmp/$build" --bench
done
grep '^total ' "$tmp/reference"
echo "All three certificates and all five catalogue replays agree."
