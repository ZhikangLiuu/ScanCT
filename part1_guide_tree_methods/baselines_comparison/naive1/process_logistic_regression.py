import os
import glob
import argparse

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression


def _encode_covariates(df: pd.DataFrame) -> pd.DataFrame:
    """
    Ensure Sex and Age_interval are numeric.
    - If Sex is already numeric: keep it
    - If Sex is strings like '+', '-', 'M', 'F': map to 1/0
    """
    X = df[["Sex", "Age_interval"]].copy()

    # Coerce Age_interval to numeric
    X["Age_interval"] = pd.to_numeric(X["Age_interval"], errors="coerce")

    # Coerce Sex to numeric if needed
    if not pd.api.types.is_numeric_dtype(X["Sex"]):
        sex_map = {
            "+": 1,
            "-": 0,
            "M": 1,
            "F": 0,
            "Male": 1,
            "Female": 0,
            "1": 1,
            "0": 0,
        }
        X["Sex"] = X["Sex"].astype(str).map(sex_map)
    else:
        X["Sex"] = pd.to_numeric(X["Sex"], errors="coerce")

    # Fill NAs with column means (matches original intent)
    X = X.fillna(X.mean(numeric_only=True))
    return X


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--input-root",
        default="/path/to/project/87sub5000",
        help="Path to 87sub5000 folder",
    )
    ap.add_argument(
        "--output-root",
        default="/path/to/project/naive1/naive1_new",
        help="Where to write residualized CSVs + coefficients",
    )
    ap.add_argument("--chunk-size", type=int, default=10000)
    ap.add_argument("--max-files", type=int, default=None, help="Debug: only process first N CSVs per (subtype, group)")
    args = ap.parse_args()

    source_dir = os.path.abspath(args.input_root)
    dest_dir = os.path.abspath(args.output_root)

    print(f"Source directory: {source_dir}")
    print(f"Destination directory: {dest_dir}")

    os.makedirs(dest_dir, exist_ok=True)

# Create a file to store all coefficients
    coef_file = os.path.join(dest_dir, "logistic_regression_coefficients.csv")
    coef_data = []

    # Subtypes and groups (include G4 for 87sub5000)
    subtypes = ["B", "T", "CD4T", "CD8T", "Mononuclear"]
    groups = ["G1", "G2", "G3"]

    for subtype in subtypes:
        print(f"Processing subtype: {subtype}")
        subtype_dest_dir = os.path.join(dest_dir, subtype)
        os.makedirs(subtype_dest_dir, exist_ok=True)

        for group in groups:
            print(f"  Processing group: {group}")
            group_dest_dir = os.path.join(subtype_dest_dir, group)
            os.makedirs(group_dest_dir, exist_ok=True)

            search_path = os.path.join(source_dir, subtype, group, f"{group}*heal*.csv")
            csv_files = sorted(glob.glob(search_path))
            if args.max_files is not None:
                csv_files = csv_files[: int(args.max_files)]
            print(f"  Found {len(csv_files)} CSV files")

            for csv_file in csv_files:
                print(f"Processing {csv_file}...")
                try:
                    first_chunk = True
                    model = None

                    for chunk in pd.read_csv(csv_file, chunksize=args.chunk_size):
                        if first_chunk:
                            print(f"  Processing first chunk, columns: {chunk.columns.tolist()}")
                            if "Y" not in chunk.columns or "Sex" not in chunk.columns or "Age_interval" not in chunk.columns:
                                print(f"Warning: Required columns not found in {csv_file}. Skipping.")
                                break

                            X = _encode_covariates(chunk)
                            y = pd.to_numeric(chunk["Y"], errors="coerce")
                            if y.isna().any():
                                y = y.fillna(y.mode().iloc[0] if not y.mode().empty else 0)

                            model = LogisticRegression(max_iter=1000, solver="liblinear")
                            try:
                                model.fit(X, y)
                                print("  Model fitted successfully")

                                intercept = float(model.intercept_[0])
                                coef_sex = float(model.coef_[0][0])
                                coef_age = float(model.coef_[0][1])

                                filename = os.path.basename(csv_file)
                                coef_data.append(
                                    {
                                        "Subtype": subtype,
                                        "Group": group,
                                        "File": filename,
                                        "Intercept": intercept,
                                        "Sex": coef_sex,
                                        "Age_interval": coef_age,
                                    }
                                )

                                coef_txt_file = os.path.join(group_dest_dir, f"{os.path.splitext(filename)[0]}_coefficients.txt")
                                with open(coef_txt_file, "w") as f:
                                    f.write(f"Logistic Regression Coefficients for {filename}\n")
                                    f.write(f"Intercept: {intercept}\n")
                                    f.write(f"Sex: {coef_sex}\n")
                                    f.write(f"Age_interval: {coef_age}\n")
                                    f.write("\nOdds Ratios:\n")
                                    f.write(f"Sex: {np.exp(coef_sex)}\n")
                                    f.write(f"Age_interval: {np.exp(coef_age)}\n")

                            except Exception as e:
                                print(f"Error fitting model: {str(e)}")
                                if len(np.unique(y)) < 2:
                                    print("Warning: Only one class present in the data. Using dummy model.")

                                    class DummyModel:
                                        def __init__(self, prob=0.5):
                                            self.prob = prob
                                            self.intercept_ = [0]
                                            self.coef_ = [[0, 0]]

                                        def predict_proba(self, X_):
                                            return np.column_stack((1 - self.prob, np.ones(X_.shape[0]) * self.prob))

                                    model = DummyModel(prob=float(np.mean(y)))
                                    filename = os.path.basename(csv_file)
                                    coef_data.append(
                                        {
                                            "Subtype": subtype,
                                            "Group": group,
                                            "File": filename,
                                            "Intercept": 0,
                                            "Sex": 0,
                                            "Age_interval": 0,
                                            "Note": "Dummy model - only one class present",
                                        }
                                    )
                                else:
                                    raise

                            y_pred_proba = model.predict_proba(X)[:, 1]
                            residuals = y - y_pred_proba

                            chunk_modified = chunk.copy()
                            chunk_modified["Y"] = residuals

                            filename = os.path.basename(csv_file)
                            output_file = os.path.join(group_dest_dir, filename)
                            print(f"  Saving to: {output_file}")
                            chunk_modified.to_csv(output_file, index=False, mode="w")
                            first_chunk = False
                        else:
                            X = _encode_covariates(chunk)
                            y = pd.to_numeric(chunk["Y"], errors="coerce")
                            if y.isna().any():
                                y = y.fillna(y.mode().iloc[0] if not y.mode().empty else 0)

                            y_pred_proba = model.predict_proba(X)[:, 1]
                            residuals = y - y_pred_proba

                            chunk_modified = chunk.copy()
                            chunk_modified["Y"] = residuals

                            filename = os.path.basename(csv_file)
                            output_file = os.path.join(group_dest_dir, filename)
                            chunk_modified.to_csv(output_file, index=False, mode="a", header=False)

                    print(f"Completed processing {csv_file}")
                except Exception as e:
                    print(f"Error processing {csv_file}: {str(e)}")

    if coef_data:
        pd.DataFrame(coef_data).to_csv(coef_file, index=False)
        print(f"Saved all coefficients to {coef_file}")

    print("All files processed successfully!")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())


# /path/to/conda/envs/part1_rf/bin/python /path/to/project/naive1/process_logistic_regression.py \
#   --input-root /path/to/project/87sub5000 \
#   --output-root /path/to/project/naive1/naive1_new \
#   --chunk-size 1000000