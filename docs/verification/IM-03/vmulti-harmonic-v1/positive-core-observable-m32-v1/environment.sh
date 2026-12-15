#!/usr/bin/env bash
base="$1/docs/verification/IM-03/vmulti-harmonic-v1"
export PYTHONPATH="$base/m64-qualification-probe-v1:$base/dihedral-axis-extension-v1:$base/continuous-age-phase-pilot-v1:$base/grid-axes-v1:$base/static-all-mirror-roundoff-v1:$base/stored-inverse-defect-v1:$base/dynamic-all-mirror-continuous-v1:$base/gauss48-roundoff-bridge-v1:$base/gauss48-batch-roundoff-v1:$base/gauss48-eight-row-roundoff-v1:$base/grouped-age-remainder-pilot-v1:$base/near-far-original-rows-v1:$base/individual-age-roots-pilot-v1:$base/closed-edge-reuse-pilot-v1:$base/observable-dual-phase-pilot-v1${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS="${UVLAS_M32_POS_BLAS_THREADS:-1}" OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
