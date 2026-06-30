
import os
import pandas as pd
import glob

# Configuration
GUIDE2_DIR = "/path/to/project/2026_work/26.1.27/GUIDE2"

def remove_patient_id():
    print(f"Scanning {GUIDE2_DIR} to remove 'patient_id' from csv files...")
    count = 0
    
    # Walk through GUIDE2 directory
    for root, dirs, files in os.walk(GUIDE2_DIR):
        for f in files:
            if f.endswith(".csv"):
                file_path = os.path.join(root, f)
                try:
                    df = pd.read_csv(file_path)
                    
                    if "patient_id" in df.columns:
                        df.drop(columns=["patient_id"], inplace=True)
                        df.to_csv(file_path, index=False)
                        count += 1
                        # print(f"Removed patient_id from {file_path}")
                    else:
                        # print(f"Skipped {file_path} (no patient_id)")
                        pass
                
                except Exception as e:
                    print(f"Error processing {file_path}: {e}")

    print(f"Complete. Removed 'patient_id' from {count} files.")

if __name__ == "__main__":
    remove_patient_id()
