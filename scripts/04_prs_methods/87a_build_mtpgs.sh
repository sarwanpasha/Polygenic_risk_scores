#!/bin/bash
# Compiles a private copy of mtPGS (Xu et al. 2024) against the cluster's armadillo 14.4.0 (the installed binary needs
# libarmadillo.so.11, which is not present). The original installation in /path/to/apps is not modified.
set -euo pipefail
R=/path/to/project; A=/path/to/apps/2404/Packages/armadillo-14.4.0; T=$R/tools/mtpgs
mkdir -p $T; cp /path/to/apps/2404/mtPGS/src/*.cpp /path/to/apps/2404/mtPGS/src/*.hpp $T/
cd $T
F="-O2 -std=c++11 -fopenmp -I$A/include -DARMA_DONT_USE_WRAPPER"
L="-L$A -larmadillo -llapack -lblas -fopenmp -Wl,-rpath,$A"
g++ $F -c mtPGS_function.cpp mtPGS_model_int_only.cpp mtPGS_int_only.cpp main_software_int_only.cpp 2>&1 | grep -v warning | head -30
g++ mtPGS_function.o mtPGS_model_int_only.o mtPGS_int_only.o main_software_int_only.o -o mtPGS_int_only $L 2>&1 | head -30 || true
[ -x mtPGS_int_only ] || g++ mtPGS_function.o mtPGS_model_int_only.o mtPGS_int_only.o main_software_int_only.o -o mtPGS_int_only -L$A -larmadillo -fopenmp -Wl,-rpath,$A
ldd mtPGS_int_only | grep -E 'armadillo|not found'; ./mtPGS_int_only 2>&1 | head -5; echo BUILD_DONE
