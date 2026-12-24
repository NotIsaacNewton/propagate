# <u>propagate</u>
1D TDSE close-coupling Strang split-operator FFT wavepacket propagation program, used for dynamical quantum calculations. A small variety of propagation options is included.

---
### Details
**Language:** C++23

**Machine requirements:** ARM64 or Intel x86_64 (see build details below). RAM usage varies with run settings, and the programs use standard OpenMP threads wherever possible.

**External dependencies:** ArmPL or imkl. These include FFTW, LAPACK, and BLAS routines used by the programs. 

**Compiler used and version:** gcc (Apple clang version 17.0.0 (clang-1700.0.13.5)) or g++ (Ubuntu 13.3.0-6ubuntu2~24.04.1) 13.3.0

---

To configure build on x86_64 systems (Intel), use

```bash
cmake -B build -DBUILD_INTEL=ON
cmake --build build
```
*NOTE: OpenMP flags may need to be changed*

To configure build on HPC (Intel-based supercomputers), try

```bash
cmake -B build -DBUILD_HPC=ON
cd build
make -j8
```
*NOTE: It is highly likely that the above fails. Make sure necessary dependencies are loaded and exposed in your $PATH. The above has been tested with GCC 14.2.0. You may need to edit some directories in CMakeLists.txt.*

For ARM64 processors,

```bash
cmake -B build
cmake --build build
```

[![License: MITNC-1.1](https://img.shields.io/badge/License-MITNC--1.1-red.svg)](https://github.com/the-shop/mitnc/blob/v1.1/LICENSE)