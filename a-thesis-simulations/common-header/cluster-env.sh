#!/usr/bin/env bash
# Source this file before building or running on the selected cluster.
case "$1" in
  perlmutter)
    module load PrgEnv-gnu/8.6.0 || return 1
    module load craype-accel-nvidia80 || return 1
    module load cray-mpich/9.0.1 || return 1
    module load cudatoolkit/13.0 || return 1
    module load nccl/2.29.2-cu13 || return 1
    module load cray-libsci/25.09.0 || return 1
    export MPICH_GPU_SUPPORT_ENABLED=0
    export DVS_MAXNODES=24
    export MPICH_MPIIO_DVS_MAXNODES=24
    export NCCL_NET_GDR_LEVEL=PHB
    export NCCL_NET="AWS Libfabric"
    export NCCL_CROSS_NIC=1
    export FI_CXI_DISABLE_HOST_REGISTER=1
    export FI_CXI_RDZV_GET_MIN=0
    export FI_CXI_RDZV_THRESHOLD=0
    export FI_CXI_RDZV_EAGER_SIZE=0
    ;;
  stellar-ai)
    : "${PS1:=}"
    module purge || return 1
    module load nvhpc/26.5 || return 1
    module load cudatoolkit/13.3 || return 1
    module load openmpi/nvhpc-26.5/5.0.10 || return 1
    module load openblas/0.3.x || return 1
    export LD_LIBRARY_PATH="${NVHPC_ROOT:?}/comm_libs/nccl/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
    export NCCL_DEBUG=WARN UCX_LOG_LEVEL=warn UCX_TLS=self,sm,cuda
    ;;
  *) echo "Unknown cluster: $1" >&2; return 2 ;;
esac
