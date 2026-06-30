import os
import re

ROOT_DIR = "/path/to/project/2026_work/26.1.27/GUIDE2"

def fix_content(content):
    # Fix 1: newdata$Column-Name -> newdata$Column.Name
    # Matches newdata$Something-Something...
    def repl_col(match):
        return match.group(0).replace('-', '.')
    
    content = re.sub(r'newdata\$[\w\d]+(?:-[\w\d]+)+', repl_col, content)
    
    # Fix 2: Variable names with hyphens -> dots
    # Avoid scientific notation replacements
    def replacer(match):
        left = match.group(1)
        right = match.group(2)
        full = match.group(0)
        
        # Check for Scientific Notation (e.g. 1.23E-4)
        if left.endswith('e') or left.endswith('E'):
             if len(left) > 1:
                pre_char = left[-2]
                if pre_char.isdigit() or pre_char == '.':
                    return full
        
        return f"{left}.{right}"

    pattern = r'([a-zA-Z0-9_]+)-([a-zA-Z0-9_]+)'
    
    new_content = content
    # Apply repeatedly to handle multiple hyphens (e.g. Gene-Name-2 -> Gene.Name.2)
    for _ in range(5):
        prev = new_content
        new_content = re.sub(pattern, replacer, new_content)
        if new_content == prev:
            break
            
    return new_content

def main():
    print(f"Scanning {ROOT_DIR} for pred.R files to fix...")
    count = 0
    for dirpath, _, filenames in os.walk(ROOT_DIR):
        if "pred.R" in filenames:
            filepath = os.path.join(dirpath, "pred.R")
            with open(filepath, 'r') as f:
                content = f.read()
            
            fixed_content = fix_content(content)
            
            if fixed_content != content:
                with open(filepath, 'w') as f:
                    f.write(fixed_content)
                print(f"Fixed: {filepath}")
                count += 1
            else:
                # print(f"No changes needed: {filepath}")
                pass
    
    print(f"Total files fixed: {count}")

if __name__ == "__main__":
    main()
