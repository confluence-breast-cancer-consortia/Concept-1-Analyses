#!/bin/bash
# build.sh
#
# Build the DNAnexus applet, staging the shared R script into resources/.
# Run from the dnanexus/ directory:
#   cd dnanexus && bash build.sh
#
# Or from the repo root:
#   bash dnanexus/build.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"

R_SCRIPT="$REPO_ROOT/identify_independent_loci.R"
if [[ ! -f "$R_SCRIPT" ]]; then
  echo "ERROR: R script not found at: $R_SCRIPT"
  exit 1
fi

# Stage R script into DNAnexus resources directory
RESOURCES_DIR="$SCRIPT_DIR/resources/home/dnanexus"
mkdir -p "$RESOURCES_DIR"
cp "$R_SCRIPT" "$RESOURCES_DIR/identify_independent_loci.R"
echo "Staged R script into: $RESOURCES_DIR/"

# Build the applet
dx build -f "$SCRIPT_DIR"
echo "Applet built successfully."

# Clean up staged copy to avoid stale copies in the repo
rm "$RESOURCES_DIR/identify_independent_loci.R"
rmdir -p "$RESOURCES_DIR" 2>/dev/null || true
echo "Cleaned up staged files."
