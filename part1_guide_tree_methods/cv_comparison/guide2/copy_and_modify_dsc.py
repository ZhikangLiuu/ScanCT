
import os
import shutil
import glob

# Configuration
SOURCE_BASE = "/path/to/project/2026_work/26.1.7_rerun_naive1_GUIDEII/GUIDEII/py_random_forest_prediction"
DEST_BASE = "/path/to/project/2026_work/26.1.27/GUIDE2"

def copy_and_modify_dsc():
    print(f"Starting DSC file copy and modification...")
    
    count = 0
    # Iterate through potential Cell Types in Destination
    for cell_type in os.listdir(DEST_BASE):
        ct_path = os.path.join(DEST_BASE, cell_type)
        if not os.path.isdir(ct_path) or cell_type.startswith("."):
            continue
            
        # Iterate through Groups
        for group in os.listdir(ct_path):
            grp_path = os.path.join(ct_path, group)
            if not os.path.isdir(grp_path):
                continue
                
            # Construct Source DSC Path
            # Expected: SOURCE/CellType/Group/Group.dsc
            src_dsc_path = os.path.join(SOURCE_BASE, cell_type, group, f"{group}.dsc")
            
            if not os.path.exists(src_dsc_path):
                print(f"Warning: Source DSC not found: {src_dsc_path}")
                continue
                
            # Read Source Content
            try:
                with open(src_dsc_path, "r") as f:
                    lines = f.readlines()
            except Exception as e:
                print(f"Error reading {src_dsc_path}: {e}")
                continue
                
            # Modify First Line: filename
            if lines:
                lines[0] = '"train.csv"\n'
            else:
                print(f"Warning: Source DSC is empty: {src_dsc_path}")
                continue

            # Modify Last Columns:
            # Source DSC ends with: Index "prob_1" "e"
            # User wants: REPLACE "prob_1" with "RF_prob "n"
            # (patient_id was removed from CSV, so we don't add it)
            
            # Find the last non-empty line to replace
            target_idx = -1
            if lines:
                for i in range(len(lines) - 1, -1, -1):
                    if lines[i].strip():
                        target_idx = i
                        break
            
            import re
            if target_idx != -1:
                last_line = lines[target_idx].strip()
                # pattern: number "name" "type"
                match = re.match(r'^(\d+)\s+"([^"]+)"\s+"([^"]+)"', last_line)
                if match:
                    idx = int(match.group(1))
                    name = match.group(2)
                    
                    # We assume the last line is the one to be replaced (prob_1)
                    # Even if name isn't exactly prob_1 (e.g. if different source), we replace the LAST column to align with added column
                    # But safest to check or just overwrite last line.
                    
                    lines[target_idx] = f'{idx} "RF_prob" "e"\n'
                    print(f"Updated line {target_idx} for {cell_type}/{group}: {lines[target_idx].strip()}")
                else:
                    print(f"Warning: Could not parse last line of DSC: {last_line}")
            else:
                print(f"Warning: DSC file appears empty or invalid: {src_dsc_path}")

            
            # Iterate through Folds in Destination
            for fold in os.listdir(grp_path):
                fold_path = os.path.join(grp_path, fold)
                if not os.path.isdir(fold_path):
                    continue
                    
                dest_dsc_path = os.path.join(fold_path, "train.dsc")
                
                try:
                    with open(dest_dsc_path, "w") as f:
                        f.writelines(lines)
                    # print(f"Created {dest_dsc_path}")
                    count += 1
                except Exception as e:
                    print(f"Error writing to {dest_dsc_path}: {e}")

    print(f"Completed. Processed {count} folds.")

if __name__ == "__main__":
    copy_and_modify_dsc()
