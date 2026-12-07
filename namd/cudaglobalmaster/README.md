# NAMD CudaGlobalMaster Interface with Colvars

This is an experimental Colvars plugin that can be loaded using the NAMD's new CudaGlobalMaster interface. In the GPU-resident mode, although this plugin requires to copy the data from GPU to CPU due to Colvars' CPU-only code, it still runs Colvars significantly faster than the NAMD's bundled Colvars using the traditional GlobalMaster interface, mainly because it avoids the multiple memory copies in the traditional GlobalMaster code path and only copies the atoms that requested by Colvars.

## Compilation

This plugin depends on the source code of [NAMD](https://gitlab.com/tcbgUIUC/namd) (the [`opt_cudagm` branch](https://gitlab.com/tcbgUIUC/namd/-/tree/opt_cudagm?ref_type=heads)), [the CUDA compiler](https://developer.nvidia.com/cuda-downloads) (or [the AMD ROCm/HIP compiler](https://rocm.docs.amd.com/projects/install-on-linux/en/latest/install/quick-start.html)) and libraries and optionally the [TCL library](https://www.tcl-lang.org) (if your NAMD is built with TCL support). To compile this plugin you also need [cmake version 3.23 or above](https://cmake.org/download/).

The plugin also includes headers that a NAMD build generates from NAMD's `.ci` files, so NAMD must be built first: `NAMD_INC_DIR` must be set to the `inc` directory of the NAMD build directory (`<your_namd_build_directory>/inc` below). If the Charm++ build used by NAMD is not in `<your_namd_git_directory>/charm`, also set `CHARM_HEADER_DIR` to its `include` directory (e.g. `-DCHARM_HEADER_DIR=<charm_directory>/multicore-linux-x86_64/include`).

### CUDA (NVIDIA GPUs)

Commands to compile the plugin under this directory:
```sh
mkdir build
cd build
cmake -DNAMD_DIR=<your_namd_git_directory>/ -DNAMD_INC_DIR=<your_namd_build_directory>/inc -DCMAKE_BUILD_TYPE=Release -DUSE_CUDA=on -DUSE_HIP=off ../
make -j4
```
By default, CMake will detect the native CUDA architecture for compilation. However, if you compile the plugin on a machine without GPUs, you might also need to specify `-DCMAKE_CUDA_ARCHITECTURES=XX` (see https://cmake.org/cmake/help/latest/variable/CMAKE_CUDA_ARCHITECTURES.html for more information). The default CUDA architectures for NAMD can be found in `<your_namd_git_directory>/arch/Linux-x86_64.cuda12`, which can be interpreted as `70;80;90`. You can use `-DCMAKE_CUDA_ARCHITECTURES=70;80;90` if you are uncertain about the CUDA architectures.

#### Notes for developers

If you built your NAMD with `-DNAMD_NVTX_ENABLED`, then you also need to switch that on in the CMake command by `-DNAMD_NVTX_ENABLED=on`.

### HIP (AMD GPUs)

If you are using AMD GPUs with the ROCm/HIP compiler, you need to the clone the [`opt_cudagm_hip` branch](https://gitlab.com/tcbgUIUC/namd/-/tree/opt_cudagm_hip), and the following commands to compile the plugin:
```sh
mkdir build
cd build
cmake -DNAMD_DIR=<your_namd_git_directory>/ -DNAMD_INC_DIR=<your_namd_build_directory>/inc -DCMAKE_BUILD_TYPE=Release -DUSE_CUDA=off -DUSE_HIP=on -DCMAKE_PREFIX_PATH=<your_rocm_installation_directory> -DCMAKE_CXX_COMPILER:PATH=<your_rocm_installation_directory>/bin/amdclang++ ../
make -j4
```
By default, CMake will detect the native HIP architecture for compilation. However, if you compile the plugin on a machine without GPUs, you might also need to specify `-DCMAKE_HIP_ARCHITECTURES=XX` (see https://cmake.org/cmake/help/latest/variable/CMAKE_HIP_ARCHITECTURES.html for more information). The default HIP architectures for NAMD can be found in `<your_namd_git_directory>/arch/Linux-x86_64.hip`, which are `gfx906,gfx908,gfx90a,gfx1030`. You can use `-DCMAKE_HIP_ARCHITECTURES=gfx906,gfx908,gfx90a,gfx1030` if you are uncertain about the HIP architectures.

After the compilation, you will get a shared library named `libcudaglobalmastercolvars.so`.

## Example usage

This plugin is incompatible with the traditional way of using Colvars in NAMD, so you cannot use `colvars on` in your NAMD configuration and `numSteps` with it. Instead, please use the following TCL command in your NAMD configuration file before `run`:
```tcl
gpuGlobal on
gpuGlobalCreateClient <the_absolute_path_to_this_dir>/build/libcudaglobalmastercolvars.so COLVARS <colvars_config_file>
```

The example NAMD input file can be found in `<the_absolute_path_to_this_dir>/example/alad.namd`, which dynamically loads the shared library built above and runs an OPES simulation along the two dihedral angles of the alanine dipeptide.

## Limitations

This plugin is still in its early stage, and has the following limitations:
- Limited scripting support. You can call Colvars between `run`s by `gpuGlobalUpdateClient COLVARS cv <command>`. For example, you can reset Colvars by `gpuGlobalUpdateClient COLVARS cv reset`, and then load another configuration file by `gpuGlobalUpdateClient COLVARS cv configfile <new_config_file>`. However, you cannot use scripted Colvars force, and since this plugin uses an independent interpreter for the Colvars instance, so you cannot call NAMD's TCL procedures in the calculation of scripted CVs;
- `volmap` is not available;
- GaMD energy histograming/reweighting is not available (GaMD is not currently available in GPU-resident NAMD);
- Minimization is not supported since `minimize` in the NAMD GPU-resident mode actually calls the GPU-offload code path;
- SMP is not available.
