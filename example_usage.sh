#!/bin/bash
# =============================================================================
# Example: Run the 3-state MD analysis
# =============================================================================
#
# Prerequisites:
#   1. Install dependencies:  pip install -r requirements.txt
#   2. Place trajectory files in a directory (see README.md for file list)
#
# Usage:
#   bash example_usage.sh /path/to/data /path/to/output
# =============================================================================

DATA_DIR="${1:-./data}"
OUTPUT_DIR="${2:-./figures}"

echo "Running Ni2+ ROS Sensor 3-State MD Analysis"
echo "  Data:   ${DATA_DIR}"
echo "  Output: ${OUTPUT_DIR}"
echo ""

python analysis_3state.py \
    --data-dir "${DATA_DIR}" \
    --output-dir "${OUTPUT_DIR}" \
    --sim-ns 50 \
    --save-ps 10

echo ""
echo "Done! Figures saved to ${OUTPUT_DIR}/"
