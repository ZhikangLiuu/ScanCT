
import pandas as pd
import numpy as np
import os
from sklearn.metrics import f1_score, roc_auc_score, precision_score, recall_score

def sigmoid(x):
    return 1 / (1 + np.exp(-x))

def compute_metrics():
    base_dir = "/path/to/project/naive1/naive1_new"
    coeff_file = os.path.join(base_dir, "logistic_regression_coefficients.csv")
    
    # Check if coeff file exists
    if not os.path.exists(coeff_file):
        print(f"Error: Coefficient file not found at {coeff_file}")
        return

    coeffs_df = pd.read_csv(coeff_file)
    
    true_data_base_dir = "/path/to/project/87sub5000"
    
    results = []
    
    cell_types = ["B", "CD4T", "CD8T", "Mononuclear", "T"]
    groups = ["G1", "G2", "G3"]
    
    for cell_type in cell_types:
        for group in groups:
            # Construct paths
            group_dir = os.path.join(base_dir, cell_type, group)
            nod_info_path = os.path.join(group_dir, "nod_infor.txt")
            
            # True data path
            true_group_dir = os.path.join(true_data_base_dir, cell_type, group)
            
            data_file = None
            if group == "G1":
                data_file = "G1heal0_nonheal1.csv"
            elif group == "G2":
                data_file = "G2heal0_asy+mil1.csv"
            elif group == "G3":
                data_file = "G3heal0_cri+sev1.csv"
            
            true_data_path = os.path.join(true_group_dir, data_file)
            
            if not os.path.exists(nod_info_path) or not os.path.exists(true_data_path):
                print(f"Skipping {cell_type} {group}: Files missing. Checked {true_data_path}")
                continue
                
            print(f"Processing {cell_type} {group}...")
            
            # Read Data
            try:
                # Read true data for Y, Sex, Age_interval (and potentially index matching)
                # Assuming first column is index matching the GUIDE output if generated from it.
                # However, GUIDE typically outputs in the same order as input.
                # The 87sub5000 CSV is the input to the whole pipeline.
                
                # We only need specific columns to save memory/time
                # But we need to know where they are. 
                # Pandas read_csv can iterate or we just read it. 480MB is okay.
                # Specifying usecols is better if possible, but names might vary?
                # We verified Y, Sex, Age_interval exist.
                
                data_df = pd.read_csv(true_data_path, usecols=lambda x: x in ['Y', 'Sex', 'Age_interval'])
                
                # Assuming whitespace separated for nod_infor.txt
                nod_df = pd.read_csv(nod_info_path, sep=r'\s+')
            except Exception as e:
                print(f"Error reading files for {cell_type} {group}: {e}")
                continue

            # Check alignment
            if len(data_df) != len(nod_df):
                print(f"Warning: Length mismatch for {cell_type} {group}. Data: {len(data_df)}, Nod: {len(nod_df)}")
                # We will truncate to the shorter length to avoid crashing, assuming order is preserved
                min_len = min(len(data_df), len(nod_df))
                data_df = data_df.iloc[:min_len]
                nod_df = nod_df.iloc[:min_len]

            
            # Get Coefficients
            # Filter coeffs for this cell type and group
            # Column names in coeff file: Subtype, Group, File, Intercept, Sex, Age_interval
            subset_coeffs = coeffs_df[(coeffs_df['Subtype'] == cell_type) & (coeffs_df['Group'] == group)]
            
            if subset_coeffs.empty:
                print(f"No coefficients found for {cell_type} {group}")
                continue
            
            intercept = subset_coeffs.iloc[0]['Intercept']
            coef_sex = subset_coeffs.iloc[0]['Sex']
            coef_age = subset_coeffs.iloc[0]['Age_interval']
            
            # Calculate p_Z
            # Ensure Sex and Age_interval columns exist
            if 'Sex' not in data_df.columns or 'Age_interval' not in data_df.columns:
                print(f"Missing columns Sex or Age_interval in data for {cell_type} {group}")
                continue
                
            z = intercept + coef_sex * data_df['Sex'] + coef_age * data_df['Age_interval']
            p_z = sigmoid(z)
            
            # Get epsilon from nod_infor.txt
            # Column 'predicted' has the residual
            epsilon = nod_df['predicted']
            
            # Reconstruct probability
            p_final = p_z.values + epsilon.values
            
            # Get true labels
            if 'Y' not in data_df.columns:
                print(f"Missing Y column in data for {cell_type} {group}")
                continue
            
            y_true = data_df['Y']
            
            # Ensure y_true is binary (0/1) for sklearn
            try:
                y_true = y_true.astype(int)
            except ValueError:
                print(f"Error: Y column contains non-numeric values for {cell_type} {group}")
                continue
                
            # Thresholding
            y_pred = (p_final > 0.5).astype(int)
            
            # Compute Metrics
            try:
                # roc_auc_score needs probabilities or binary scores
                auc = roc_auc_score(y_true, p_final)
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
            
    # Save results
    results_df = pd.DataFrame(results)
    output_file = os.path.join(base_dir, "naive1_metrics.csv")
    results_df.to_csv(output_file, index=False)
    print(f"\nMetrics saved to {output_file}")
    print(results_df)

if __name__ == "__main__":
    compute_metrics()
