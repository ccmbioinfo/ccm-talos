#!/usr/bin/env bash
set -euo pipefail

# Usage: bash docker/scripts/build_docker.sh /path/to/output

OUTPUT_DIR="$1"
mkdir -p "$OUTPUT_DIR"

# Build Docker image from repository root
docker build \
    --platform linux/amd64 \
    -t talos:13.0.0 \
    .

# Check installed tools
docker run --rm --platform linux/amd64 talos:13.0.0 bash -euc '
    python -c "import talos, cyvcf2"
    command -v bcftools
    command -v tabix
    command -v echtvar
    command -v svafotate
'

# Export Docker image
docker save -o "$OUTPUT_DIR/talos_13.0.0_amd64.tar" talos:13.0.0

echo "Saved to $OUTPUT_DIR/talos_13.0.0_amd64.tar"
