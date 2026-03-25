#!/bin/bash
 
# Clear modules if requested
if [[ $1 == "-p" ]]; then :
        module purge
fi
 
# Modules for compiling OpenFOAM (using dbcg partition)
module load profile/base
module load nvhpc/24.3                  
module load zlib/1.2.13--gcc--11.3.0    
module load openmpi/4.1.6--nvhpc--24.3  
#module load boost/1.85.0--hpcx-mpi--2.19--nvhpc--24.5

# Set the correct CUDA version
export CUDA_HOME=${NVHPC_HOME}/Linux_x86_64/2024/cuda/12.3
export PATH=${NVHPC_HOME}/Linux_x86_64/2024/cuda/bin:${PATH}
export CPATH=${NVHPC_HOME}/Linux_x86_64/2024/cuda/include:${CPATH}
export LD_LIBRARY_PATH=${NVHPC_HOME}/Linux_x86_64/2024/cuda/lib64:${LD_LIBRARY_PATH}
 
export NVHPC_CUDA_HOME=${CUDA_HOME}
export have_cuda=true
 
source /leonardo/pub/userinternal/apiccol2/SPUMA-GAMG/spuma/etc/bashrc

export AMGX_HOME=/leonardo/pub/userinternal/ggiaquin/dev/AMGX
export AMGX_LIB="${AMGX_HOME}/build/"
export AMGX_INC="${AMGX_HOME}/include/"
export CPP_INCLUDE_PATH="$AMGX_INC:$CPP_INCLUDE_PATH"
export C_INCLUDE_PATH=$AMGX_INC:$C_INCLUDE_PATH
export LD_LIBRARY_PATH=$AMGX_LIB:$LD_LIBRARY_PATH

# To compile: ./Allwmake > log.make 2>&1 &
