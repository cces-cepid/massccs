# MassCSS: A high performance collision cross-section software

Massive Collision Cross Section calculations for large macromolecular assemblies (MassCCS). MassCCS is an efficient parallel software for calculating Collision Cross Section (CCS) under the trajectory method (TM) for any macromolecular structure regardless of its size, shape and surface rugosity, without significant loss of accuracy or performance.

MassCCS relies on the linked-cell algorithm for computing intermolecular forces, ellipsoid projection approximation and efficient parallelization techniques that greatly enhance its performance in comparison to available TM CCS codes.

MassCCS is written in C++ and supports OpenMP. Extensive tests on calculation accuracy, speed up gains, and scalability with system size were performed. MassCCS efficiency is particularly scalable for multiple CPU cores.

If you use MassCCS in your research please, cite the following papers:

["S. Cajahuaringa, D. L. Z. Caetano, L. N. Zanotto, G. Araujo and M. S. Skaf, MassCCS: A high performance collision cross-section software for large macromolecular assemblies, J. Chem. Inf. Model. 2023, 63, 11, 3557–3566"](https://doi.org/10.1021/acs.jcim.3c00405)

["S. Cajahuaringa, L. N. Zanotto, D. L. Z. Caetano, S. Rigo, H. Yviquel, M. S. Skaf and G. Araujo, Ion-Molecule Collision Cross-Section Simulation using Linked-cell and Trajectory Parallelization, 2022 IEEE 34th International Symposium on Computer Architecture and High Performance Computing (SBAC-PAD), Bordeaux, France, 2022, pp. 150-159."](https://ieeexplore.ieee.org/abstract/document/9980906)

### The repository contents:
[`src`](src): This directory contains massccs source codes.

[`inputs`](inputs): This directory contains the molecules, the force fields and the JSON files of the calculations.

[`results`](results): This directory contains the results of the calculations, with reference outputs of C60 and ubiquitin.

[`tests`](tests): This directory contains the automated tests.

[`massccs-recipe.py`](massccs-recipe.py): Recipe of the Docker image with the build environment.

[`RELEASE_NOTES.md`](RELEASE_NOTES.md): Changes of each version.

[`docs`](docs): This directory contains an updated user manual.

[`data`](data): This directory contains information of data set of CCS calculations performed in this work.

## Installation 

Download the MassCCS or clone the repository on your computer:

```bash
git clone https://github.com/cces-cepid/massccs.git
```
## Required Software

MassCCS depends on the following software:

* A C++17 compiler: GCC 9.3+ (tested up to GCC 16)
* CMake 3.13+ (tested up to 4.5)
* Python 3.7+ (optional, only for the tests)

On Ubuntu/Debian, you can simply run the following commands to install them with the package manager:
```bash
sudo apt install g++
sudo apt-get install cmake
```

## Installing

This software uses CMake as its build system generator. On your terminal,
run the following commands to compile the source code:

```bash
cd massccs
mkdir build # Create build directory
cd build
cmake .. # Generate Makefiles
make  # Compile the program
```

There are optional compilation option that can be used, to see a list of all of them run `cmake -LH ..`.

## Tests

```bash
cd build
ctest -j4 --output-on-failure
```

The tests check the forces, the input files, all the combinations of options and the CCS of C60 in N2 against HPCCS. They need Python 3.7+ (`-DBUILD_TESTING=OFF` disables them).

## Run

```bash
cd .. # need to execute massccs from root dir
./build/massccs inputs/configs/input.json > results/c60_CO2.log
```

## Docker image

The recipe [`massccs-recipe.py`](massccs-recipe.py) generates a Docker image with everything needed to compile and test MassCCS (Ubuntu 26.04, GCC 16, CMake 3.31.9 and Python 3). The image has the tools only: MassCCS is compiled from your copy of the repository.

You need [Docker](https://docs.docker.com/get-docker/) and [HPC Container Maker](https://github.com/NVIDIA/hpc-container-maker) (`hpccm`), which converts the recipe into a Dockerfile:

```bash
pip install hpccm
```

Build the image from the root of the repository. It uses about 2.4 GB of disk:

```bash
hpccm --recipe massccs-recipe.py --format docker > Dockerfile
docker build -t massccs - < Dockerfile
```

Compile and test MassCCS in the container. The repository is mounted in `/massccs`, so the files stay on your computer, and `-u` makes you their owner:

```bash
docker run --rm -u $(id -u):$(id -g) -v "$PWD":/massccs -w /massccs massccs \
  bash -c "cmake -S . -B build-docker && cmake --build build-docker -j4 && cd build-docker && ctest -j4"
```

Run a calculation:

```bash
docker run --rm -u $(id -u):$(id -g) -v "$PWD":/massccs -w /massccs massccs \
  ./build-docker/massccs inputs/configs/input.json > results/c60_CO2.log
```

The molecules and the JSON files must be inside of the repository directory, because the container only sees that directory. To work inside of the container, use `docker run --rm -it` with the same options and `bash` as the command.

For more information about the software installation and used review the ["MassCCS doc"](https://massccs.readthedocs.io/en/latest/)

Author & Contact:
--------------
Samuel Cajahuaringa - samuelcm@unicamp.br
Leandro Zanotto     - leandro.zanotto@gmail.com

