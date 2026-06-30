
import os
import sys
import glob
import argparse
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import (
    accuracy_score,
    precision_score,
    recall_score,
    f1_score,
    roc_auc_score,
    confusion_matrix,
    classification_report
)

# Set global seeds for reproducibility
SEED = 42
np.random.seed(SEED)

def normalize_adt_columns(df, adt_substring="adt"):
    """
    Map '+' to 1 and '-' to 0 for ADT columns (if present), mimicking CART script logic.
    """
    adt_cols = [c for c in df.columns if adt_substring in c]
    if not adt_cols:
        return df
    df = df.copy()
    # Replace + with 1, - with 0. 
    # Note: We rely on string replacement. 
    # If the columns are mixed types, we might need to be careful, 
    # but pandas replace dictionary usually handles it well for object cols.
    df[adt_cols] = df[adt_cols].replace({"+": 1, "-": 0})
    return df

def prepare_xy(df, target_variable="Y"):
    """
    Prepare X and y from dataframe.
    - Drops target variable from X
    - Drops 'patient_id' if present
    - One-hot encodes categorical variables
    - Drops rows with NaNs
    """
    if target_variable not in df.columns:
        raise ValueError(f"Target column '{target_variable}' not found.")

    y = df[target_variable]
    X = df.drop(columns=[target_variable])

    # Explicitly drop patient_id if present to avoid using it as a feature
    if "patient_id" in X.columns:
        # print("Dropping 'patient_id' from predictors.")
        X = X.drop(columns=["patient_id"])

    # Handle categorical predictors by one-hot encoding.
    cat_cols = [c for c in X.columns if (X[c].dtype == object or str(X[c].dtype) == "category")]
    if cat_cols:
        X = pd.get_dummies(X, columns=cat_cols, drop_first=False, dummy_na=True)

    # Clean y
    if y.dtype == object:
        y = y.astype(str)
    # try to coerce to int if it looks numeric
    try:
        y = y.astype(int)
    except Exception:
        pass

    # Drop rows with NA
    mask = ~X.isna().any(axis=1) & ~y.isna()
    if mask.sum() != len(mask):
        print(f"Dropping NA rows: {len(mask) - mask.sum()} of {len(mask)}")
    X = X.loc[mask]
    y = y.loc[mask]

    return X, y

def align_prob_columns(classes, clf_classes, proba):
    """
    Align predicted probabilities to the global classes list.
    Returns an array of shape (n_samples, n_classes).
    """
    n_samples = proba.shape[0]
    n_classes = len(classes)
    proba_aligned = np.zeros((n_samples, n_classes), dtype=float)
    
    for i, cls in enumerate(clf_classes):
        if cls in classes:
            target_idx = np.where(classes == cls)[0][0]
            proba_aligned[:, target_idx] = proba[:, i]
            
    return proba_aligned

def process_fold(fold_dir, output_root, rel_path, n_estimators=100, max_depth=None, min_samples_leaf=1):
    print(f"Processing: {fold_dir} -> {os.path.join(output_root, rel_path)}")
    train_path = os.path.join(fold_dir, "train.csv")
    test_path = os.path.join(fold_dir, "test.csv")
    
    # Create Output Directory
    output_dir = os.path.join(output_root, rel_path)
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)

    if not (os.path.exists(train_path) and os.path.exists(test_path)):
        print(f"Skipping {fold_dir}: train.csv or test.csv missing.")
        return

    # Load Data
    df_train = pd.read_csv(train_path)
    df_test = pd.read_csv(test_path)
    
    # Normalize ADT
    df_train = normalize_adt_columns(df_train)
    df_test = normalize_adt_columns(df_test)
    
    # Prepare X, y
    # Training alignment is tricky if One-Hot Encoding produces different columns in Train vs Test
    # We must enforce alignment.
    
    # Strategy: Concat, get dummies, then split back? 
    # Or align columns after getting dummies. Aligning columns is safer/standard.
    
    target_var = "Y"
    X_train, y_train = prepare_xy(df_train, target_var)
    X_test, y_test = prepare_xy(df_test, target_var)
    
    # Align columns: Test must have same columns as Train
    # 1. Add missing cols to Test (with 0)
    # 2. Drop extra cols from Test
    # 3. Reorder Test cols to match Train
    
    train_cols = X_train.columns
    test_cols = X_test.columns
    
    # Missing columns in test
    missing_cols = set(train_cols) - set(test_cols)
    for c in missing_cols:
        X_test[c] = 0
        
    # Extra columns in test (ignore them)
    extra_cols = set(test_cols) - set(train_cols)
    if extra_cols:
        # print(f"Ignoring extra columns in test set: {extra_cols}")
        pass
        
    X_test = X_test[train_cols]
    
    # Train RF
    clf = RandomForestClassifier(
        n_estimators=n_estimators,
        max_depth=max_depth,
        min_samples_leaf=min_samples_leaf,
        random_state=SEED,
        n_jobs=-1  # Use parallel processing
    )
    
    clf.fit(X_train, y_train)
    
    # Predict
    # Definition of classes needed for alignment
    classes = np.unique(np.concatenate([y_train, y_test]))
    # Ensure classes are sorted for consistent AUC calculation
    classes.sort()

    # Predict on Test
    y_pred = clf.predict(X_test)
    y_proba = clf.predict_proba(X_test)
    y_proba_aligned = align_prob_columns(classes, clf.classes_, y_proba)
    
    # Predict on Train
    y_pred_train = clf.predict(X_train)
    y_proba_train = clf.predict_proba(X_train)
    y_proba_aligned_train = align_prob_columns(classes, clf.classes_, y_proba_train)

    # Metrics
    
    acc = accuracy_score(y_test, y_pred)
    
    # Binary metrics if 2 classes
    if len(classes) == 2:
        # Assume 1 is positive
        pos_label = 1
        if 1 not in classes:
            pos_label = classes[1] # Use second class if not 0/1
            
        prec = precision_score(y_test, y_pred, pos_label=pos_label, zero_division=0)
        rec = recall_score(y_test, y_pred, pos_label=pos_label, zero_division=0)
        f1 = f1_score(y_test, y_pred, pos_label=pos_label, zero_division=0)
        
        # AUC
        # Find index of pos_label
        pos_idx = np.where(classes == pos_label)[0][0]
        try:
            auc = roc_auc_score(y_test, y_proba_aligned[:, pos_idx])
        except Exception:
            auc = np.nan
            
    else:
        # Multiclass: use macro average
        prec = precision_score(y_test, y_pred, average='macro', zero_division=0)
        rec = recall_score(y_test, y_pred, average='macro', zero_division=0)
        f1 = f1_score(y_test, y_pred, average='macro', zero_division=0)
        try:
            auc = roc_auc_score(y_test, y_proba_aligned, multi_class='ovr', average='macro')
        except Exception:
            auc = np.nan
            
    cm = confusion_matrix(y_test, y_pred, labels=classes)
    cm_train = confusion_matrix(y_train, y_pred_train, labels=classes)
    
    # Save Metrics
    metrics_file = os.path.join(output_dir, "rf_metrics.txt")
    with open(metrics_file, "w") as f:
        f.write(f"Random Forest Metrics (Seed={SEED})\n")
        f.write(f"Params: n_estimators={n_estimators}, max_depth={max_depth}, min_samples_leaf={min_samples_leaf}\n")
        f.write(f"Training Rows: {len(X_train)}\n")
        f.write(f"Test Rows: {len(X_test)}\n")
        f.write(f"Accuracy: {acc:.4f}\n")
        f.write(f"Precision: {prec:.4f}\n")
        f.write(f"Recall: {rec:.4f}\n")
        f.write(f"F1: {f1:.4f}\n")
        f.write(f"AUC: {auc:.4f}\n")
        f.write("\nTest Confusion Matrix:\n")
        f.write(str(cm))
        f.write("\n\nTrain Confusion Matrix:\n")
        f.write(str(cm_train))
        f.write("\n")
        
    print(f"Saved metrics to {metrics_file}")
    
    # Save Test Predictions
    preds_df = pd.DataFrame({
        "y_true": y_test.values,
        "y_pred": y_pred
    })
    
    # Add probabilities
    for i, cls in enumerate(classes):
        preds_df[f"proba_{cls}"] = y_proba_aligned[:, i]
        
    preds_file = os.path.join(output_dir, "rf_predictions_test.csv")
    preds_df.to_csv(preds_file, index=False)

    # Save Train Predictions
    preds_train_df = pd.DataFrame({
        "y_true": y_train.values,
        "y_pred": y_pred_train
    })
    
    # Add probabilities
    for i, cls in enumerate(classes):
        preds_train_df[f"proba_{cls}"] = y_proba_aligned_train[:, i]
        
    preds_train_file = os.path.join(output_dir, "rf_predictions_train.csv")
    preds_train_df.to_csv(preds_train_file, index=False)
    
    # Save Feature Importance (Top 50)
    importances = clf.feature_importances_
    indices = np.argsort(importances)[::-1]
    
    top_n = 50
    imp_df = pd.DataFrame({
        "Feature": [train_cols[i] for i in indices[:top_n]],
        "Importance": importances[indices[:top_n]]
    })
    imp_file = os.path.join(output_dir, "rf_feature_importance.csv")
    imp_df.to_csv(imp_file, index=False)

def main():
    parser = argparse.ArgumentParser(description="Run Random Forest CV")
    parser.add_argument("--cell_type", help="Filter by Cell Type")
    parser.add_argument("--group", help="Filter by Group")
    parser.add_argument("--limit", type=int, help="Limit number of folds to process")
    parser.add_argument("--out_dir", default="results_rf", help="Output directory for results")
    args = parser.parse_args()

    # Absolute path for output to avoid confusion
    output_root = os.path.abspath(args.out_dir)
    if not os.path.exists(output_root):
        os.makedirs(output_root)
    print(f"Results will be saved to: {output_root}")

    root_dir = "data"
    
    count = 0
    # Walk through logical structure
    # Expected: CellType/Group/foldX
    
    for cell_type in sorted(os.listdir(root_dir)):
        ct_path = os.path.join(root_dir, cell_type)
        if not os.path.isdir(ct_path) or cell_type.startswith("."):
            continue
        
        if args.cell_type and args.cell_type != cell_type:
            continue
            
        for group in sorted(os.listdir(ct_path)):
            grp_path = os.path.join(ct_path, group)
            if not os.path.isdir(grp_path):
                continue

            if args.group and args.group != group:
                continue
                
            for fold in sorted(os.listdir(grp_path)):
                fold_path = os.path.join(grp_path, fold)
                if not os.path.isdir(fold_path):
                    continue
                    
                if "train.csv" in os.listdir(fold_path):
                    if args.limit and count >= args.limit:
                        print(f"Limit of {args.limit} reached. Stopping.")
                        return

                    try:
                        rel_path = os.path.join(cell_type, group, fold)
                        process_fold(fold_path, output_root, rel_path)
                        count += 1
                    except Exception as e:
                        print(f"Error processing {fold_path}: {e}")
                        import traceback
                        traceback.print_exc()

if __name__ == "__main__":
    main()
