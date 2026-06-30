
import os
import pandas as pd
import glob
import sys

# Configuration
RF_RESULTS_DIR = "/path/to/project/2026_work/26.1.27/results_rf"
GUIDE2_DIR = "/path/to/project/2026_work/26.1.27/GUIDE2"

def update_train_files():
    print("Starting update of train.csv in GUIDE2 folder...")
    count = 0
    
    # Walk through RF results to find predictions
    # Structure: results_rf/CellType/Group/foldX/rf_predictions_train.csv
    for root, dirs, files in os.walk(RF_RESULTS_DIR):
        if "rf_predictions_train.csv" in files:
            # Determine logic path parts
            rel_path = os.path.relpath(root, RF_RESULTS_DIR)
            
            # Construct corresponding path in GUIDE2
            guide2_train_path = os.path.join(GUIDE2_DIR, rel_path, "train.csv")
            rf_pred_path = os.path.join(root, "rf_predictions_train.csv")
            
            if not os.path.exists(guide2_train_path):
                print(f"Warning: Corresponding GUIDE2 file not found: {guide2_train_path}")
                continue
                
            try:
                # Load RF Predictions
                # We need proba_1. check if it exists.
                df_pred = pd.read_csv(rf_pred_path)
                
                # Check for proba_1 column
                # Some multiclass might not have it named exactly proba_1 if classes are different
                # But request asks for proba_1 specifically.
                
                # Handling binary vs multiclass column naming in predictions
                # Our previous script names them f"proba_{cls}"
                # So if class is 1, it's proba_1.
                
                if "proba_1" not in df_pred.columns:
                     # Fallback logic if class 1 is not named "1" or for multiclass
                     # If multiclass G4, we might have proba_0, proba_1, proba_2...
                     # Request specifically asks for proba_1.
                     print(f"Skipping {rel_path}: 'proba_1' column not found in predictions. Columns: {df_pred.columns.tolist()}")
                     continue
                
                proba_1 = df_pred["proba_1"]
                
                # Load Target Train CSV
                df_train = pd.read_csv(guide2_train_path)
                
                # Validation
                if len(df_train) != len(proba_1):
                    # Data mismatch!
                    # This is critical. The rows must align.
                    # run_rf_cv.py used the same train.csv (from data folder which was copied from same source as GUIDE2 likely)
                    # but alignment relies on no shuffling or matching indices.
                    # RF script creates y_pred_train by predicting on X_train derived from train.csv
                    # It preserves order of rows *after* dropping NAs.
                    # If NAs were dropped in run_rf_cv, lengths might differ if GUIDE2 train.csv still has them.
                    
                    print(f"Length mismatch for {rel_path}: Train={len(df_train)}, Preds={len(proba_1)}. Checking for alignment strategy.")
                    
                    # If lengths differ, we cannot blindly append.
                    # Strategy: 
                    # 1. Re-simulate the cleaning step (drop NAs) to align indices?
                    # 2. Or assume NAs were rare/handled. 
                    # If mismatch is small, it's likely NAs.
                    # Since we can't easily map back without an ID if not index-aligned, we should be careful.
                    
                    # However, users run_rf_cv.py *does* drop NAs:
                    # mask = ~X.isna().any(axis=1) & ~y.isna()
                    # X = X.loc[mask]
                    
                    # If rows were dropped, we can't simply add column to original file without alignment.
                    # Ideally, we key off "patient_id" if unique, or index if not dropped.
                    
                    # For now, let's report mismatch and Skip to be safe, or try to merge if alignment possible.
                    continue

                # Add Column
                # Check if already exists to avoid duplication
                if "RF_prob" in df_train.columns:
                    # overwrite or skip? Let's overwrite.
                    df_train["RF_prob"] = proba_1
                else:
                    df_train["RF_prob"] = proba_1
                
                # Save back to GUIDE2
                df_train.to_csv(guide2_train_path, index=False)
                print(f"Updated {guide2_train_path} with RF_prob (len={len(df_train)})")
                count += 1
                
            except Exception as e:
                print(f"Error updating {rel_path}: {e}")

    print(f"Update complete. Processed {count} files.")

if __name__ == "__main__":
    update_train_files()