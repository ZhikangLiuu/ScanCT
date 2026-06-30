#!/bin/bash
#
# Step 1 (run before compute_metrics.py) — apply every GUIDE pred.R to its held-out test.csv.
# Orchestrates the two helpers (fix_pred_r.py, update_pred_files.py) then runs each pred.R,
# writing test_results.csv into every fold directory.

# Base directory
BASE_DIR="/path/to/project/2026_work/26.1.27/GUIDE2"
RSCRIPT="/path/to/conda/envs/part1_rf/bin/Rscript"

echo "Step 1: Fixing variable names with hyphens in pred.R files..."
cd "$BASE_DIR"
python fix_pred_r.py

echo ""
echo "Step 2: Adding output code to pred.R files..."
python update_pred_files.py

echo ""
echo "Step 3: Running all pred.R scripts..."

# Find all pred.R files and run them
find "$BASE_DIR" -name "pred.R" | while read -r file; do
    dir=$(dirname "$file")
    script_name=$(basename "$file")
    
    echo "Processing $dir..."
    
    cd "$dir" || continue
    
    # Run the R script
    $RSCRIPT "$script_name"
    
    if [ $? -eq 0 ]; then
        echo "  Success."
    else
        echo "  Failed."
    fi
done

echo ""
echo "All tasks finished."

