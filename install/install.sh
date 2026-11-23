#!/bin/bash
# Build (or rebuild) the cDNA Display Studio environment by SUBMITTING A JOB. Safe to run on a login node:
# it only calls sbatch.   Usage: install/install.sh <slurm-account> [partition]
set -euo pipefail
ACCOUNT="${1:?usage: install/install.sh <slurm-account> [partition]}"
PARTITION="${2:-short}"
case "$ACCOUNT" in a9009|e*) echo "Account $ACCOUNT is not allowed for this tool."; exit 1;; esac
REPO="$(cd "$(dirname "$(readlink -f "$0")")/.." && pwd)"
mkdir -p "$REPO/install/logs"
JOB=$(sbatch --parsable <<SBATCH
#!/bin/bash
#SBATCH --account=$ACCOUNT
#SBATCH --partition=$PARTITION
#SBATCH --time=1:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --job-name=ngs-studio-install
#SBATCH --output=$REPO/install/logs/install_%j.log
set -euo pipefail
MAMBA=/hpc/software/mamba/23.1.0/bin/mamba
# conda environments cannot be moved after creation, so build in place
rm -rf "$REPO/env"
\$MAMBA env create -p "$REPO/env" -f "$REPO/install/environment.yml"
"$REPO/env/bin/python" -c "import fastapi, uvicorn, yaml, pandas, matplotlib; print('imports ok')"
\$MAMBA list -p "$REPO/env" --explicit > "$REPO/install/env.lock.txt"
echo "INSTALL OK"
SBATCH
)
echo "Submitted environment build as job ${JOB%%;*}. Log: $REPO/install/logs/install_${JOB%%;*}.log"
