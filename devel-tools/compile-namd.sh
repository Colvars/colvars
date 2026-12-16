#!/bin/bash

source $(dirname $0)/load-recent-git.sh

source $(dirname $0)/load-openmpi.sh

source $(dirname $0)/set-ccache.sh

if [ -e /opt/tcl/8.6/include/tcl.h ] ; then
    export TCL_HOME=/opt/tcl/8.6
fi


compile_namd_target() {

    local arch_string=$(arch)
    local charm_arch_string=$(arch)
    if [ "$arch_string" == "aarch64" ]; then
        arch_string="ARM64"
        charm_arch_string="arm8"
    fi

    local source_dir=""
    local dirname_prefix="Linux-${arch_string}-g++"

    local label="multicore"
    if hash mpicxx >& /dev/null ; then
        label="mpi"
    fi

    local use_cmake='no'

    while [ $# -ge 1 ]; do
        if [ -f "${1}/src/NamdTypes.h" ] ; then
            source_dir="${1}"
            pushd "${source_dir}"
            shift
        elif [ "${1}" == "debug" ] ; then
            dirname_prefix="Linux-${arch_string}-g++-debug"
            shift
        elif [ "${1}" == "cmake" ] ; then
            use_cmake='yes'
            shift
        else
            label="${1}"
            shift
        fi
    done

    if [ ! -f "src/NamdTypes.h" ] ; then
        echo "Error: ${source_dir:-${PWD}} is not a NAMD worktree." >& 2
        if [ -n "${source_dir}" ] ; then
            popd
        fi
        return 1
    fi

    local dirname="${dirname_prefix}.${label}"

    if [ "${use_cmake}" == "yes" ] && [ ! -f CMakeLists.txt ] ; then
        echo "Error: no CMakeLists.txt in ${PWD}; this NAMD version cannot be built with CMake." >& 2
        return 1
    fi

    # Set explicit path for non-CMake targets
    if [ "${use_cmake}" == "no" ] && [ -n "${CCACHE_HOME}" ] ; then
        export PATH=${CCACHE_HOME}:${PATH}
    fi

    if [ -z "${CHARM_HOME}" ] ; then
        if  [ -d /opt/charm ] ; then
            # Location in the CI container
            export CHARM_HOME=/opt/charm
        fi
        # The CMake build downloads and builds Charm++ when it finds none
        if [ -z "${CHARM_HOME}" ] && [ ! -d charm ] && [ "${use_cmake}" == "no" ] ; then
            echo "Error: Missing charm folder." >& 2
            return 1
        fi
    fi

    # Configuration script for traditional make
    local -a cmd=(./config ${dirname})

    # CMake equivalents of the config options and of the Make.config edits
    local -a cmake_opts=()
    local cmake_build_type="Release"
    local cmake_cxx_flags="-DRANDOM_USE_DRAND48"

    if [ "${dirname_prefix}" = "Linux-${arch_string}-g++-debug" ] ; then
        cmake_build_type="Debug"
        cmake_cxx_flags="${cmake_cxx_flags} -DCOLVARS_DEBUG -DDEBUGM -DMIN_DEBUG_LEVEL=4"
        if [ "${use_cmake}" == "no" ] ; then
            cat > arch/Linux-${arch_string}-g++-debug.arch <<EOF
NAMD_ARCH = Linux-${arch_string}
CHARMARCH = multicore-linux-${charm_arch_string}

CXX = g++ -m64 -std=c++17
CXXOPTS = -Wno-register -O0 -g -DCOLVARS_DEBUG -DDEBUGM -DMIN_DEBUG_LEVEL=4
CC = gcc -m64
COPTS = \$(CXXOPTS)
EOF
        fi
    fi

    if [ "${label}" = "multicore" ] ; then
        CHARM_ARCH="multicore-linux-${charm_arch_string}"
    fi

    if [ "${label}" = "multicore-cuda" ] ; then
        CHARM_ARCH="multicore-linux-${charm_arch_string}"
        if [ -z "${CUDA_HOME}" ] ; then
            if hash nvcc >& /dev/null ; then
                CUDA_HOME=$(which nvcc)
                CUDA_HOME="${CUDA_HOME%/bin/nvcc}"
            else
                CUDA_HOME="/usr/local/cuda"
            fi
        fi
        if [ -x "${CUDA_HOME}/bin/nvcc" ] ; then
            export PATH="${CUDA_HOME}/bin:${PATH}"
        else
            echo "Error: no CUDA compiler found under directory ${CUDA_HOME}/bin" >& 2
            return 1
        fi
        cmd+=(--with-cuda --cuda-prefix ${CUDA_HOME})
        cmake_opts+=(-DNAMD_CUDA=ON -DCUDAToolkit_ROOT=${CUDA_HOME} -DCMAKE_CUDA_COMPILER=${CUDA_HOME}/bin/nvcc)
        if [ -f src/SequencerCUDA.C ] ; then
            # NAMD >= 3.0
            cmd+=(--with-single-node-cuda)
            cmake_opts+=(-DNAMD_GPU_RESIDENT=ON)
            if [ -f colvars/namd/cudaglobalmaster/CMakeLists.txt ] ; then
                cmake_opts+=(-DNAMD_COLVARS_CUDAGM_PLUGIN=ON)
            fi
        fi
        if [ -n "${CCACHE}" ] ; then
            if [ "${use_cmake}" == "yes" ] ; then
                cmake_opts+=(-DCMAKE_CUDA_COMPILER_LAUNCHER=${CCACHE})
            else
                sed -i 's/CUDACC=$(CUDADIR)\/bin\/nvcc/CUDACC=$(CCACHE) $(CUDADIR)\/bin\/nvcc/' arch/Linux-${arch_string}.cuda
                sed -i 's/-Xptxas -v//' arch/Linux-${arch_string}.cuda
            fi
        fi
    fi

    if [ "${label}" = "mpi" ] ; then
        CHARM_ARCH="mpi-linux-${charm_arch_string}-smp"
    fi

    if [ "${label}" = "netlrts" ] ; then
        CHARM_ARCH="netlrts-linux-${charm_arch_string}-smp"
    fi

    if [ -n "${CHARM_HOME}" ] ; then
        cmd+=(--charm-base ${CHARM_HOME})
        cmake_opts+=(-DCHARM_BASE=${CHARM_HOME})
    fi
    if [ -n "${CHARM_ARCH}" ] ; then
        cmd+=(--charm-arch ${CHARM_ARCH})
        cmake_opts+=(-DCHARM_ARCH=${CHARM_ARCH})
    fi

    if [ -z "${TCL_HOME}" ] ; then
        if [ -f /usr/local/include/tcl.h ] ; then
            export TCL_HOME=/usr/local
        else
            export TCL_HOME=/usr
        fi
    fi

    if [ -n "${TCL_HOME}" ] ; then
        cmd+=(--tcl-prefix ${TCL_HOME})
        cmake_opts+=(-DTCL_ROOT=${TCL_HOME})
    fi

    cmd+=(--with-fftw3 --fftw-prefix ${FFTW_HOME:-/usr})
    cmake_opts+=(-DNAMD_FFT=FFTW3 -DFFTW_ROOT=${FFTW_HOME:-/usr})

    local python_version=$(python3 --version 2> /dev/null | cut -d' ' -f 2)
    python_version=${python_version%.*}
    if [ "x${python_version}" == "x3.6" ] || [ "x${python_version}" == "x3.7" ] || \
        [ "x${python_version}" == "x3.8" ] ; then
        # Currently does not build with >= 3.9 API
        cmd+=(--with-python)
        cmake_opts+=(-DNAMD_PYTHON=ON)
    fi

    if [ -d "/opt/libtorch" ] ; then
        cmd+=(--with-colvars-torch --torch-prefix /opt/libtorch)
        cmake_opts+=(-DNAMD_COLVARS_TORCH=ON -DTORCH_ROOT=/opt/libtorch)
    fi

    local ret_code

    if [ "${use_cmake}" == "yes" ] ; then

        local CMAKE=cmake
        if [ -x /opt/cmake/bin/cmake ] ; then
            CMAKE=/opt/cmake/bin/cmake
        fi

        cmake_opts+=(-DCMAKE_C_COMPILER=gcc -DCMAKE_CXX_COMPILER=g++)
        if [ -n "${CCACHE}" ] ; then
            cmake_opts+=(-DCMAKE_C_COMPILER_LAUNCHER=${CCACHE} -DCMAKE_CXX_COMPILER_LAUNCHER=${CCACHE})
        fi
        cmake_opts+=(-DCMAKE_BUILD_TYPE=${cmake_build_type} "-DCMAKE_CXX_FLAGS=${cmake_cxx_flags}")

        # Don't build NAMD with AVX512
        cmake_opts+=(-DNAMD_AVX512_TILES=OFF)

        # Not ${dirname}: config makes its Makefile a symlink to NAMD's own
        local build_dir="${dirname}"

        ${CMAKE} -S . -B "${build_dir}" "${cmake_opts[@]}" && \
            ${CMAKE} --build "${build_dir}" --parallel $(nproc --all)
        ret_code=$?

    else

        eval ${cmd[@]}

        if ! grep -q RANDOM_USE_DRAND48 < ${dirname}/Make.config ; then
            echo "CXXOPTS += -DRANDOM_USE_DRAND48" >> ${dirname}/Make.config
        fi

        # Don't build NAMD with AVX512
        if grep -q "\-DNAMD_AVXTILES" < ${dirname}/Make.config ; then
            sed 's/[[:space:]]*-DNAMD_AVXTILES//g' ${dirname}/Make.config > ${dirname}/Make.config.new
            mv ${dirname}/Make.config.new ${dirname}/Make.config
        fi

        if pushd ${dirname} ; then
            make -j$(nproc --all)
            ret_code=$?
            if [ ${ret_code} == 0 ] && [ -d colvars/namd/cudaglobalmaster ] && echo "${label}" | grep -q "cuda" ; then
                make -j$(nproc --all) libcudaglobalmastercolvars.so
                ret_code=$?
            fi
            popd
        else
            ret_code=1
        fi

    fi

    if [ -n "${source_dir}" ] ; then
        popd
    fi

    return ${ret_code}
}


compile_namd_target "${@}"
