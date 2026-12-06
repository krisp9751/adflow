#!/usr/bin/env bash
# Activate commercial-clean ADflow runtime/build environment (zero ParMETIS / METIS-4)
_ADFLOW_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
_CONDA_ROOT="${HANGAR_CONDA:-/home/krisp/.miniforge}"
_SLIP_ENV="${HANGAR_SLIPSTREAM_ENV:-slipstream}"
source "${_CONDA_ROOT}/etc/profile.d/conda.sh"
conda activate "${_SLIP_ENV}"
if [ -n "${HANGAR_PETSC_DIR:-}" ] && [ -d "${HANGAR_PETSC_DIR}/lib" ]; then
    export PETSC_DIR="${HANGAR_PETSC_DIR}"
elif [ -d "${_ADFLOW_DIR}/deps/petsc-install/lib" ]; then
    export PETSC_DIR="${_ADFLOW_DIR}/deps/petsc-install"
else
    export PETSC_DIR="/home/krisp/Projects/CFD/ADflow/deps/petsc-install"
fi
unset PETSC_ARCH
export LD_LIBRARY_PATH="${PETSC_DIR}/lib:${_CONDA_ROOT}/envs/${_SLIP_ENV}/lib:${LD_LIBRARY_PATH}"
export PYTHONPATH="${_ADFLOW_DIR}:${PYTHONPATH}"
export OMP_NUM_THREADS=1
