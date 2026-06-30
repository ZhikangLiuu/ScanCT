import os
import re

root_dir = "/path/to/project/2026_work/26.1.27/GUIDE2"

# Line to add after reading CSV to fix column names with hyphens
column_fix_line = 'names(newdata) <- gsub("-", ".", names(newdata), fixed=TRUE)\n'

lines_to_add = """
test_results <- data.frame(node_id = node, actual = newdata$Y, predicted = pred)
write.csv(test_results,"test_results.csv",row.names=FALSE)
"""

count_updated = 0
count_skipped = 0

for dirpath, dirnames, filenames in os.walk(root_dir):
    if "pred.R" in filenames:
        filepath = os.path.join(dirpath, "pred.R")
        with open(filepath, 'r') as f:
            content = f.read()
            
        if "test_results <- data.frame" in content:
            print(f"Skipping {filepath} (already updated)")
            count_skipped += 1
            continue
        
        # Insert column name fix right after reading the CSV
        # Find the line: newdata <- read.csv(...)
        pattern = r'(newdata\s*<-\s*read\.csv\([^)]+\)\s*\n)'
        match = re.search(pattern, content)
        
        if match:
            # Insert the column fix line after the read.csv line
            insert_pos = match.end()
            content = content[:insert_pos] + column_fix_line + content[insert_pos:]
        else:
            print(f"Warning: Could not find read.csv line in {filepath}")
            
        # Append output lines at the end
        # Ensure we start on a new line
        if not content.endswith('\n'):
            content += '\n'
        
        new_content = content + lines_to_add
        
        with open(filepath, 'w') as f:
            f.write(new_content)
        
        print(f"Updated {filepath}")
        count_updated += 1

print(f"Total updated: {count_updated}")
print(f"Total skipped: {count_skipped}")
