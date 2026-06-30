#!/usr/bin/env python3
"""
Step 2 (run after run_preds.sh) — aggregate the per-fold predictions into a metrics table.

Compute classification metrics (F1, AUC, Precision, Recall) for GUIDE2 predictions.
Aggregates results across all folds for each cell type and group (G1-G3) into
results/metrics_summary.csv.
"""

import os
import pandas as pd
import numpy as np
from sklearn.metrics import f1_score, roc_auc_score, precision_score, recall_score
from pathlib import Path

# Base directory
BASE_DIR = "/path/to/project/2026_work/26.1.27/GUIDE2"

# Cell types and groups to process
CELL_TYPES = ["B", "CD4T", "CD8T", "Mononuclear", "T"]
GROUPS = ["G1", "G2", "G3"]
FOLDS = ["fold1", "fold2", "fold3", "fold4", "fold5"]

# Threshold for converting probabilities to binary predictions
THRESHOLD = 0.5

def load_fold_results(cell_type, group, fold):
    """Load test_results.csv for a specific cell type, group, and fold."""
    file_path = os.path.join(BASE_DIR, cell_type, group, fold, "test_results.csv")
    
    if not os.path.exists(file_path):
        print(f"Warning: {file_path} not found")
        return None
    
    try:
        df = pd.read_csv(file_path)
        # Convert actual to int and predicted to float
        df['actual'] = df['actual'].astype(int)
        df['predicted'] = df['predicted'].astype(float)
        return df
    except Exception as e:
        print(f"Error loading {file_path}: {e}")
        return None

def compute_metrics(y_true, y_pred_proba, threshold=0.5):
    """
    Compute classification metrics.
    
    Parameters:
    -----------
    y_true : array-like
        True binary labels (0 or 1)
    y_pred_proba : array-like
        Predicted probabilities
    threshold : float
        Threshold for converting probabilities to binary predictions
    
    Returns:
    --------
    dict : Dictionary containing F1, AUC, Precision, Recall
    """
    # Convert probabilities to binary predictions
    y_pred = (y_pred_proba >= threshold).astype(int)
    
    # Compute metrics
    try:
        f1 = f1_score(y_true, y_pred, zero_division=0)
        precision = precision_score(y_true, y_pred, zero_division=0)
        recall = recall_score(y_true, y_pred, zero_division=0)
        
        # AUC requires at least one positive and one negative sample
        if len(np.unique(y_true)) > 1:
            auc = roc_auc_score(y_true, y_pred_proba)
        else:
            auc = np.nan
            
    except Exception as e:
        print(f"Error computing metrics: {e}")
        return {
            'F1': np.nan,
            'AUC': np.nan,
            'Precision': np.nan,
            'Recall': np.nan
        }
    
    return {
        'F1': f1,
        'AUC': auc,
        'Precision': precision,
        'Recall': recall
    }

def process_cell_type_group(cell_type, group):
    """
    Process all folds for a specific cell type and group.
    Aggregate results and compute metrics.
    """
    all_results = []
    
    # Load all folds
    for fold in FOLDS:
        df = load_fold_results(cell_type, group, fold)
        if df is not None:
            all_results.append(df)
    
    if not all_results:
        print(f"No data found for {cell_type}/{group}")
        return None
    
    # Concatenate all folds
    combined = pd.concat(all_results, ignore_index=True)
    
    # Extract true labels and predictions
    y_true = combined['actual'].values
    y_pred_proba = combined['predicted'].values
    
    # Compute metrics
    metrics = compute_metrics(y_true, y_pred_proba, threshold=THRESHOLD)
    
    # Add metadata
    metrics['CellType'] = cell_type
    metrics['Group'] = group
    metrics['N_samples'] = len(y_true)
    metrics['N_positive'] = int(y_true.sum())
    metrics['N_negative'] = int(len(y_true) - y_true.sum())
    
    return metrics

def main():
    """Main function to compute metrics for all cell types and groups."""
    print("Computing metrics for GUIDE2 predictions...")
    print(f"Base directory: {BASE_DIR}")
    print(f"Threshold: {THRESHOLD}")
    print()
    
    results = []
    
    # Process each cell type and group
    for cell_type in CELL_TYPES:
        for group in GROUPS:
            print(f"Processing {cell_type}/{group}...")
            metrics = process_cell_type_group(cell_type, group)
            
            if metrics is not None:
                results.append(metrics)
                print(f"  N_samples: {metrics['N_samples']}, "
                      f"F1: {metrics['F1']:.4f}, "
                      f"AUC: {metrics['AUC']:.4f}, "
                      f"Precision: {metrics['Precision']:.4f}, "
                      f"Recall: {metrics['Recall']:.4f}")
    
    # Create DataFrame with results
    df_results = pd.DataFrame(results)
    
    # Reorder columns
    column_order = ['CellType', 'Group', 'N_samples', 'N_positive', 'N_negative',
                    'F1', 'AUC', 'Precision', 'Recall']
    df_results = df_results[column_order]
    
    # Save results
    output_file = os.path.join(BASE_DIR, "metrics_summary.csv")
    df_results.to_csv(output_file, index=False)
    print(f"\nResults saved to: {output_file}")
    
    # Print summary statistics
    print("\n=== Summary Statistics ===")
    print(df_results.to_string(index=False))
    
    # Compute average metrics per cell type
    print("\n=== Average Metrics by Cell Type ===")
    avg_by_celltype = df_results.groupby('CellType')[['F1', 'AUC', 'Precision', 'Recall']].mean()
    print(avg_by_celltype.to_string())
    
    # Compute average metrics per group
    print("\n=== Average Metrics by Group ===")
    avg_by_group = df_results.groupby('Group')[['F1', 'AUC', 'Precision', 'Recall']].mean()
    print(avg_by_group.to_string())
    
    # Overall average
    print("\n=== Overall Average Metrics ===")
    overall_avg = df_results[['F1', 'AUC', 'Precision', 'Recall']].mean()
    print(overall_avg.to_string())
    
    print("\nDone!")

if __name__ == "__main__":
    main()
