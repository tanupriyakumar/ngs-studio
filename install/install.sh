#!/bin/bash
# Build (or rebuild) the cDNA Display Studio environment by SUBMITTING A JOB. Safe to run on a login node:
# it only calls sbatch.   Usage: install/install.sh <slurm-account> [partition]
set -euo pipefail
ACCOUNT="${1:?usage: install/install.sh <slurm-account> [partition]}"
PARTITION="${2:-short}"
case "$ACCOUNT" in a9009|e*) echo "Account $ACCOUNT is not allowed for this tool."; exit 1;; esac
REPO="$(cd "$(dirname "$(readlink -f "$0")")/.." && pwd)"
ENV="${NGS_STUDIO_ENV:-$REPO/env}"          # only change this to test a build somewhere else
mkdir -p "$REPO/install/logs"
if [ "$ENV" = "$REPO/env" ] && [ -n "$(squeue -u "$USER" -n ngs-studio -h -o %i 2>/dev/null | head -1)" ]; then
  echo "Your ngs-studio session is running and uses this environment. Type 'ngs-studio stop' first, then run this again."; exit 1
fi
# the ngs-studio command: a link in ~/.local/bin (nothing is copied, so 'git pull' updates it)
mkdir -p "$HOME/.local/bin"
ln -sfn "$REPO/bin/ngs-studio" "$HOME/.local/bin/ngs-studio"
case ":$PATH:" in *":$HOME/.local/bin:"*) ;; *) echo "Note: add this line to your ~/.bashrc so the ngs-studio command is found:  export PATH=\"\$HOME/.local/bin:\$PATH\"";; esac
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
rm -rf "$ENV"
\$MAMBA env create -p "$ENV" -f "$REPO/install/environment.yml"
"$ENV/bin/python" -c "import fastapi, uvicorn, yaml, pandas, matplotlib, tqdm; print('imports ok')"
"$ENV/bin/cutadapt" --version
[ "$ENV" != "$REPO/env" ] || \$MAMBA list -p "$ENV" --explicit > "$REPO/install/env.lock.txt"
cd "$REPO" && "$ENV/bin/python" -c "
from ngsflow import manifest, tools
m = manifest.load()
for name in tools.PROGRAMS: print(name, '->', m['tools'][name])
for name, how in tools.missing(m['tools_listed']): print('NOT FOUND:', name, '-', how)"
echo "INSTALL OK"
SBATCH
)
echo "The ngs-studio command is set up."
echo "Submitted environment build as job ${JOB%%;*}. Log: $REPO/install/logs/install_${JOB%%;*}.log"
