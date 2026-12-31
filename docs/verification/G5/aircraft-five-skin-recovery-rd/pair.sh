#!/usr/bin/env bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH=../aircraft-five-skin-rank-rd:../aircraft-five-stiffness-rd:../aircraft-five-tail-rd:../aircraft-five-assembly-rd:../aircraft-five-bond-inertia-rd:../aircraft-five-inertia-rd:../aircraft-five-root-rd:../wing-root-action-rd:../spar-elastic-inertia-rd:../spar-shared-trace-rd:../spar-trace-coeff-rd:../spar-supported-basis-rd:../spar-all-pg-rd:../spar-sparse-rd:../spar-bay-rd:../spar-mixed-rd:../spar-tangent-rd:../spar-overlap-rd:../spar-space-rd:../spar-global-rd:../spar-curved-rd:../aircraft-five-strip-rd:../wing-root-beam-rd:../wing-web-action-rd:../wing-total-action-rd:../wing-web-interior-rd:../wing-edge-rd:..
ulimit -v 2097152
export ASSEMBLY="$assembly" BUILD="$build"
bash evaluate.sh
bash contrast.sh
for wing in rear main;do
    SKINRANK="$paired/18" timeout 2400 python -B ../aircraft-five-skin-rank-rd/interface_rank.py \
        "$wing" > "$paired/18/$wing-rank.json"
    bash observe.sh 8 "$wing"
    bash rebuild.sh "$wing"
    python -B collect.py "$paired" "$wing" > "$paired/$wing-orders.json"
done
timeout 2400 python -B overlap.py "$paired" > "$paired/overlap.json"
