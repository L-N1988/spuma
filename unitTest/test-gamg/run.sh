#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH -p boost_usr_prod
#SBATCH --gres=gpu:1
#SBATCH -A cin_staff
#SBATCH --mem=10GB
#SBATCH -t 00:05:00 
##SBATCH --exclusive

source env-load-to-run-2512.sh

# Clean previous run
rm -rf GAMGVectorDiag

# Self-contained test: solve Laplacian(U) with GAMG + compare dumps
Test-GAMGVectorDiagCheck -pool dummyMemoryPool
