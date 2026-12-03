#!/usr/bin/env bash
set -euo pipefail
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
mode=$1
repo=$(git -C "$2" rev-parse --show-toplevel)
out=$3
prefix="$repo/docs/verification/IM-03/vmulti-harmonic-v1"
record="$prefix/dihedral-m64-even-chord-v1"
support="$prefix/positive-core-observable-m32-v1"
( cd "$repo" && sha256sum -c "$here/input-SHA256SUMS" )
mkdir -p "$out"
out=$(realpath "$out")
if [[ "$out/" == "$repo/"* ]]; then
    printf '%s\n' 'Supply an output directory outside the source checkout' >&2
    exit 2
fi
source "$support/environment.sh" "$repo"
export PYTHONPATH="$out/derived:$support:$record:$prefix/dihedral-m16n64-continuous-v1:$PYTHONPATH"
export OPENBLAS_NUM_THREADS=1

prepare() {
    python3 -B "$prefix/dihedral-m64-product-case-v1/prepare_case.py" "$repo" "$out/case"
    python3 -B "$here/prepare_ages.py" "$repo" "$out" > "$out/age-plan.json"
    python3 -B "$here/prepare_positive.py" "$repo" "$out/derived"
    python3 -B "$record/materialize_proof.py" \
        "$prefix/dihedral-m16n64-continuous-v1/certify_dihedral.py" "$out/derived/half_proof.py"
}

memory_available() {
    local required=$1
    awk -v minimum="$required" '/^MemAvailable:/ { if ($2 < minimum) exit 1; found=1 }
        END { if (!found) exit 1 }' /proc/meminfo
}

case "$mode" in
    prepare)
        prepare
        ;;
    sample|product)
        product=$(git -C "$4" rev-parse --show-toplevel)
        build=$(realpath "$5")
        test "$(git -C "$product" rev-parse HEAD)" = 4d9b4aed9f91c35252727efa6d7ce77ac35633f6
        git -C "$product" diff --quiet HEAD -- src include tests
        directory="$out/$mode"
        mkdir -p "$directory"
        test ! -e "$directory/progress.log"
        exec 8>"$directory/campaign.lock"
        flock -n 8
        if [[ "$mode" = sample ]]; then
            cp "$here/sample_case.cpp" "$directory/formal_case.cpp"
            instrument=sample_stages.py
        else
            cp "$here/formal_case.cpp" "$directory/formal_case.cpp"
            instrument=telemetry.py
        fi
        git -C "$product" show HEAD:src/coupling/discrete_nonpenetration.cpp > "$directory/timed_discrete.cpp"
        python3 -B "$here/$instrument" "$directory/timed_discrete.cpp"
        python3 -B "$here/build_probe.py" "$build" "$directory"
        memory_available $((16 * 1024 * 1024))
        ulimit -Sv 10485760
        export UVLAS_FORMAL_MIRRORED_CASE="$out/case/d5-m64-n128-mirror.json"
        export UVLAS_FORMAL_MIRRORED_CHORD=64 UVLAS_FORMAL_AGES="$out/ages.txt"
        export UVLAS_FORMAL_OUTPUT="$directory/result.pending.json"
        {
            date -Is
            awk '/MemAvailable|MemTotal|SwapFree/ {print}' /proc/meminfo
            cat /proc/loadavg
            sha256sum "$directory/formal_probe" "$UVLAS_FORMAL_MIRRORED_CASE" "$UVLAS_FORMAL_AGES"
        } > "$directory/start.txt"
        /usr/bin/time -v -o "$directory/time.log" "$directory/formal_probe" \
            '[.formal-mirrored-admission]' > "$directory/progress.log" 2>&1
        if [[ "$mode" = product ]]; then
            mv "$directory/result.pending.json" "$directory/result.json"
            python3 -B "$here/verify_product_output.py" "$directory/result.json" \
                --start-record "$directory/start.txt" --input-case "$UVLAS_FORMAL_MIRRORED_CASE" \
                --age-starts "$UVLAS_FORMAL_AGES" > "$directory/observations.json"
        fi
        ;;
    checkpoint-control)
        product=$(git -C "$4" rev-parse --show-toplevel)
        build=$(realpath "$5")
        test "$(git -C "$product" rev-parse HEAD)" = 4d9b4aed9f91c35252727efa6d7ce77ac35633f6
        git -C "$product" diff --quiet HEAD -- src include tests
        directory="$out/checkpoint-control"
        mkdir -p "$directory"
        cp "$here/checkpoint_case.cpp" "$directory/formal_case.cpp"
        git -C "$product" show HEAD:src/coupling/discrete_nonpenetration.cpp > "$directory/timed_discrete.cpp"
        python3 -B "$here/telemetry.py" "$directory/timed_discrete.cpp"
        python3 -B "$here/prepare_checkpoint_probe.py" "$directory/timed_discrete.cpp"
        python3 -B "$here/build_probe.py" "$build" "$directory"
        python3 -B "$prefix/dihedral-m64-product-case-v1/prepare_case.py" "$repo" "$directory/case" --m 2 --n 8
        export UVLAS_FORMAL_MIRRORED_CASE="$directory/case/d5-m2-n8-mirror.json"
        export UVLAS_FORMAL_MIRRORED_CHORD=2 UVLAS_FORMAL_AGES="$out/ages.txt"
        mkdir "$directory/checkpoint"
        UVLAS_FORMAL_OUTPUT="$directory/fresh.json" UVLAS_HARMONIC_SAVE="$directory/checkpoint"             "$directory/formal_probe" '[.formal-mirrored-admission]'
        (
            cd "$directory/checkpoint"
            sha256sum "$UVLAS_FORMAL_MIRRORED_CASE" "$UVLAS_FORMAL_AGES" "$directory/formal_probe"                 wake-coefficients.bin folded-real-base.bin original-cross-products.bin circulation-high.bin circulation-low.bin > SHA256SUMS
            sha256sum -c SHA256SUMS
        )
        UVLAS_FORMAL_OUTPUT="$directory/restored.json" UVLAS_HARMONIC_RESTORE="$directory/checkpoint"             "$directory/formal_probe" '[.formal-mirrored-admission]'
        cmp "$directory/fresh.json" "$directory/restored.json"
        ;;
    archive|proof)
        memory_available $((12 * 1024 * 1024))
        ulimit -Sv 8388608
        if [[ "$mode" = archive ]]; then
            python3 -B -u "$out/derived/half_archive.py" "$repo" "$out/positive"
        else
            python3 -B -u "$out/derived/half_proof.py" "$repo" "$out/positive" "$out/proof-positive"
        fi
        ;;
    ideal|positive)
        export OPENBLAS_NUM_THREADS=2
        if [[ "$mode" = ideal ]]; then
            ideal=$(realpath "$4")
            ulimit -Sv 6291456
            python3 -B -u "$here/even_all_observations.py" "$repo" "$ideal/ideal" "$ideal/proof-ideal" \
                "$out/ideal-observations" --reuse-inverse "$ideal/even-inverse.json"
        else
            memory_available $((15 * 1024 * 1024))
            ulimit -Sv 14680064
            python3 -B -u "$here/even_all_observations.py" "$repo" "$out/positive" "$out/proof-positive" \
                "$out/positive-observations"
        fi
        ;;
    independent-contrast)
        python3 -B "$here/compare_independent.py" "$out/positive-observations/observations.json" \
            "$out/ideal-observations/observations.json"
        ;;
    compare)
        python3 -B "$here/compare_u.py" "$out/product/result.json" \
            "$out/positive-observations/observations.json" "$out/ideal-observations/observations.json"
        ;;
    *)
        printf '%s\n' 'Expected prepare, sample, product, checkpoint-control, archive, proof, ideal, positive, independent-contrast, or compare' >&2
        exit 2
        ;;
esac
