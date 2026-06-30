
import pandas as pd
import numpy as np
import os
from sklearn.metrics import f1_score, roc_auc_score, precision_score, recall_score

def compute_metrics():
    base_dir = "/path/to/project/GUIDEII/py_random_forest_prediction"
    
    # Define cell types and groups to process
    cell_types = ["B", "CD4T", "CD8T", "Mononuclear", "T"]
    groups = ["G1", "G2", "G3"]
    
    results = []
    
    for cell_type in cell_types:
        for group in groups:
            # Construct path to nods_infor.txt
            file_path = os.path.join(base_dir, cell_type, group, "nods_infor.txt")
            
            if not os.path.exists(file_path):
                print(f"Skipping {cell_type} {group}: File not found at {file_path}")
                continue
            
            print(f"Processing {cell_type} {group}...")
            
            try:
                # Read using whitespace delimiter
                df = pd.read_csv(file_path, sep=r'\s+')
                
                # Check for required columns
                if 'observed' not in df.columns or 'predicted' not in df.columns:
                    print(f"Error: Missing columns in {cell_type} {group}")
                    print(f"Columns found: {df.columns.tolist()}")
                    continue
                
                y_true = df['observed']
                y_score = df['predicted']
                
                # Ensure y_true is binary (0/1) for metrics
                y_true = y_true.astype(int)
                
                # Threshold predicted probabilities to get binary predictions (default 0.5)
                y_pred = (y_score > 0.5).astype(int)
                
                # Compute Metrics
                try:
                    auc = roc_auc_score(y_true, y_score)
                except ValueError as e:
                    print(f"Error computing AUC for {cell_type} {group}: {e}")
                    auc = np.nan
                
                f1 = f1_score(y_true, y_pred, zero_division=0)
                precision = precision_score(y_true, y_pred, zero_division=0)
                recall = recall_score(y_true, y_pred, zero_division=0)
                
                results.append({
                    'CellType': cell_type,
                    'Group': group,
                    'AUC': auc,
                    'F1': f1,
                    'Precision': precision,
                    'Recall': recall
                })
                
            except Exception as e:
                print(f"Error processing {cell_type} {group}: {e}")
                continue

    # Save results
    if results:
        results_df = pd.DataFrame(results)
        output_file = os.path.join(base_dir, "guideii_metrics.csv")
        results_df.to_csv(output_file, index=False)
        print(f"\nMetrics saved to {output_file}")
        print(results_df)
    else:
        print("No results computed.")

if __name__ == "__main__":
    compute_metrics()
