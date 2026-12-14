#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
cd "$here"
dest=${1:-rerun}
mkdir -p "$dest/bin"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}
cxx=${CXX:-g++}
compile() {
    "$cxx" -O3 -std=c++17 -fopenmp "${@:3}" "code/$1.cpp" -lgmpxx -lgmp -o "$dest/bin/$2"
}
# Fail early if GMP integer-root boundary behavior differs from expectations.
compile root_boundaries root_boundaries
"$dest/bin/root_boundaries" > "$dest/root_boundaries.log"
diff -u logs/root_boundaries.log "$dest/root_boundaries.log"
for kind in "" audit_; do
    compile "${kind}batch" "${kind}b10"
    "$dest/bin/${kind}b10" 3 10000 > "$dest/${kind}prefix.log"
    if [[ -n "$kind" ]]; then next=audit_sources; else next=source_full; fi
    "$dest/bin/${kind}b10" 10001 393216 > "$dest/$next.log"
    compile "${kind}targets" "${kind}t10"
    "$dest/bin/${kind}t10" > "$dest/${kind}targets.log"
    for spec in '11 2200' '12 2304' '13 48' '14 12'; do
        read -r k cap <<< "$spec"
        compile "${kind}batch" "${kind}b$k" -DLEVEL="$k"
        "$dest/bin/${kind}b$k" 3 "$cap" > "$dest/${kind}source$k.log"
        compile "${kind}targets" "${kind}t$k" -DLEVEL="$k" -DCAP="$cap"
        "$dest/bin/${kind}t$k" > "$dest/${kind}target$k.log"
    done
done
for name in square square_replay pairs pair_replay pairs11; do
    compile "$name" "$name"
    "$dest/bin/$name" > "$dest/$name.log"
done
python3 code/pairs11_replay.py > "$dest/pairs11_replay.log"
python3 code/independent_lemma7.py > "$dest/independent_lemma7.log"
compile check_collision_filters filter_primary
"$dest/bin/filter_primary" > "$dest/filter_primary.log"
compile check_collision_filters filter_replay -DCHECK_REPLAY
"$dest/bin/filter_replay" > "$dest/filter_replay.log"
python3 verify.py "$dest"
