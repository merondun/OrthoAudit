#!/usr/bin/env bash
#SBATCH --job-name=orthoaudit
#SBATCH --nodes=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=128G
#SBATCH --time=2-00:00:00
#SBATCH --partition=sapphire
#SBATCH --account=uom00009

set -euo pipefail
# activate your orthoaudit environment before submitting this script
orthoaudit scan --inputs inputs --outdir audit --threads "${SLURM_CPUS_PER_TASK:-24}"
