
import os
import pandas as pd
import numpy as np
import argparse
import re

def parse_metrics_file(file_path):
    metrics = {}
    with open(file_path, 'r') as f:
        for line in f:
            line = line.strip()
            if ": " in line:
                key, value = line.split(": ", 1)
                if key in ["Accuracy", "Precision", "Recall", "F1", "AUC"]:
                    try:
                        metrics[key] = float(value)
                    except ValueError:
                        metrics[key] = None
    return metrics

def main():
    parser = argparse.ArgumentParser(description="Extract RF Results")
    parser.add_argument("--results_dir", default="results_rf", help="Directory containing results")
    parser.add_argument("--out_prefix", default="rf_results", help="Prefix for output CSV files")
    args = parser.parse_args()

    results_dir = args.results_dir
    data = []

    print(f"Scanning {results_dir} for metrics...")

    # Expected structure: results_dir/CellType/Group/foldX/rf_metrics.txt
    for root, dirs, files in os.walk(results_dir):
        if "rf_metrics.txt" in files:
            path_parts = root.strip(os.sep).split(os.sep)
            # Try to identify CellType, Group, Fold from path
            # Assuming standard structure relative to results_dir
            # We can find the relative path from results_dir
            rel_path = os.path.relpath(root, results_dir)
            rel_parts = rel_path.split(os.sep)
            
            # Simple heuristic: last part is fold, second to last is Group, third to last is CellType
            if len(rel_parts) >= 3:
                fold = rel_parts[-1]
                group = rel_parts[-2]
                cell_type = rel_parts[-3]
            else:
                # Fallback or skip
                continue

            # Filter for G1, G2, G3 only
            if group not in ["G1", "G2", "G3"]:
                continue

            metrics_path = os.path.join(root, "rf_metrics.txt")
            metrics = parse_metrics_file(metrics_path)
            
            row = {
                "CellType": cell_type,
                "Group": group,
                "Fold": fold,
                "Accuracy": metrics.get("Accuracy"),
                "Precision": metrics.get("Precision"),
                "Recall": metrics.get("Recall"),
                "F1": metrics.get("F1"),
                "AUC": metrics.get("AUC")
            }
            data.append(row)

    if not data:
        print("No metrics files found!")
        return

    df = pd.DataFrame(data)
    
    # Sort for cleaner output
    df = df.sort_values(["CellType", "Group", "Fold"])
    
    # Save Detailed Report
    detailed_file = f"{args.out_prefix}_detailed.csv"
    df.to_csv(detailed_file, index=False)
    print(f"Saved detailed results to {detailed_file}")

    # Compute Summary (Mean/Std)
    summary = df.groupby(["CellType", "Group"]).agg({
        "Accuracy": ["mean", "std"],
        "Precision": ["mean", "std"],
        "Recall": ["mean", "std"],
        "F1": ["mean", "std"],
        "AUC": ["mean", "std"]
    }).reset_index()

    # Flatten columns
    summary.columns = ['_'.join(col).strip() if col[1] else col[0] for col in summary.columns.values]
    
    # Round to 4 decimal places
    numeric_cols = summary.select_dtypes(include=[np.number]).columns
    summary[numeric_cols] = summary[numeric_cols].round(4)

    summary_file = f"{args.out_prefix}_summary.csv"
    summary.to_csv(summary_file, index=False)
    print(f"Saved summary results to {summary_file}")
    
    # Print summary to console
    print("\nSummary Results:")
    print(summary.to_string())

if __name__ == "__main__":
    main()
