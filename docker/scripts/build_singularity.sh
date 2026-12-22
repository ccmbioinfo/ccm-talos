#!/usr/bin/env bash
#SBATCH --job-name=talos_build_sif
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err

set -euo pipefail

# Usage:
#   sbatch docker/scripts/build_singularity.sh /path/to/containers
#   (also works directly with `bash` in an interactive HPF compute session)

OUTPUT_DIR="${1:?Usage: sbatch docker/scripts/build_singularity.sh /path/to/containers}"

# Load Singularity on HPF
module load Singularity/3.11.3

# Create directories
mkdir -p "$OUTPUT_DIR" \
    "$OUTPUT_DIR/singularity/cache" \
    "$OUTPUT_DIR/singularity/tmp"

export SINGULARITY_CACHEDIR="$OUTPUT_DIR/singularity/cache"
export SINGULARITY_TMPDIR="$OUTPUT_DIR/singularity/tmp"

# Build Singularity image from Docker archive
singularity build \
    "$OUTPUT_DIR/talos_13.0.0.sif" \
    "docker-archive://$OUTPUT_DIR/talos_13.0.0_amd64.tar"

# Check installed tools
singularity exec --cleanenv "$OUTPUT_DIR/talos_13.0.0.sif" bash -euc '
    python -c "import talos, cyvcf2"
    bcftools --version
    tabix --version
    echtvar --version
    svafotate annotate -h >/dev/null
'

echo "Saved to $OUTPUT_DIR/talos_13.0.0.sif"
echo "[SUCCESS] TALOS Singularity image passed validation."
