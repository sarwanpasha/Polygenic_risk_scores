#!/bin/bash
# Install MTAG (Turley et al. 2018; requires Python 2.7) in a private micromamba env under Code/PRS/tools
#SBATCH -p ondemand
#SBATCH --constraint=cpu4mem16a
#SBATCH -c 4
#SBATCH -t 2:00:00
set -euo pipefail
T=/path/to/project/tools; mkdir -p $T; cd $T
[ -x bin/micromamba ] || curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xvj bin/micromamba
export MAMBA_ROOT_PREFIX=$T/mamba
./bin/micromamba create -y -p $T/py27 -c conda-forge python=2.7 numpy scipy "pandas<0.25" bitarray joblib
[ -d mtag ] || git clone https://github.com/JonJala/mtag.git
$T/py27/bin/python mtag/mtag.py --help | head -5
ls mtag/ld_ref_panel/eur_w_ld_chr | head -3
echo DONE
