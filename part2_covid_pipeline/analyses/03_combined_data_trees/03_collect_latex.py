import os
import shutil

base_dir = '/path/to/project/2026_work/covid_data_fromtian/03_combined_data_trees'
out_dir  = os.path.join(base_dir, 'tree')

analyses       = ['between', 'within_g1']
cell_type_dirs = ['CD4T', 'CD8T', 'Monocytes', 'Bcells', 'AllT']

for analysis in analyses:
    for ct in cell_type_dirs:
        src = os.path.join(base_dir, analysis, ct, 'latex.tex')
        if not os.path.exists(src):
            print(f'[SKIP] {analysis}/{ct}/latex.tex not found')
            continue

        dst_dir = os.path.join(out_dir, analysis, ct)
        os.makedirs(dst_dir, exist_ok=True)
        shutil.copy2(src, os.path.join(dst_dir, 'latex.tex'))
        print(f'[OK]   {analysis}/{ct}/latex.tex')

print('\nDone.')
