
import os
import shutil
from pathlib import Path

SOURCE_ROOT = "/path/to/project/12.29_cart/data_cv3_folds"
TARGET_ROOT = "/path/to/project/26.1.27_RF_CV"

def copy_data():
    print(f"Starting data transmission from {SOURCE_ROOT} to {TARGET_ROOT}")
    
    if not os.path.exists(TARGET_ROOT):
        os.makedirs(TARGET_ROOT)
        print(f"Created target directory: {TARGET_ROOT}")

    count = 0
    # Walk through the directory structure
    for root, dirs, files in os.walk(SOURCE_ROOT):
        # Check if we are in a 'fold' directory or close to it
        # Based on file listing, files are in CellType/Group/foldX
        
        # Filter for train.csv and test.csv
        files_to_copy = [f for f in files if f in ["train.csv", "test.csv"]]
        
        if files_to_copy:
            # Determine relative path to maintain structure
            rel_path = os.path.relpath(root, SOURCE_ROOT)
            if rel_path == ".":
                continue # Should not happen based on structure, but safely skip
            
            target_dir = os.path.join(TARGET_ROOT, rel_path)
            
            if not os.path.exists(target_dir):
                os.makedirs(target_dir)
            
            for f in files_to_copy:
                src_file = os.path.join(root, f)
                dst_file = os.path.join(target_dir, f)
                
                # Check if exists to avoid re-copying if run multiple times (optional, but good for speed if re-running)
                if not os.path.exists(dst_file):
                    shutil.copy2(src_file, dst_file)
                    print(f"Copied {f} to {target_dir}")
                else:
                    # print(f"Skipped {f} (already exists)")
                    pass
                count += 1
                
    print(f"Data transmission complete. Copied {count} files.")

if __name__ == "__main__":
    copy_data()
