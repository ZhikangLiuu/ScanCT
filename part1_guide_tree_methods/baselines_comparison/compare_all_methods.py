
import pandas as pd
import os

def combine_metrics():
    # Base directory: the shipped per-method metric CSVs live in ./results next to this script.
    base_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")

    # Input files
    combined_519_path = os.path.join(base_dir, "combined_metrics_5.19.csv")
    guideii_path = os.path.join(base_dir, "guideii_metrics.csv")
    naive1_path = os.path.join(base_dir, "naive1_metrics.csv")
    
    # 1. Read combined_metrics_5.19.csv
    # It contains multiple methods. We need to filter and rename.
    # Methods in file: Classification (which is Naive 2?), Logistic Regression (Naive 3?), GUIDE I?
    # Let's read and see unique methods first.
    
    df_519 = pd.read_csv(combined_519_path)
    # The file has a 'Method' column.
    # Based on user request, we need:
    # GUIDE 2 (from guideii_metrics.csv)
    # naive1 (from naive1_metrics.csv)
    # naiv2(classification) -> Likely 'Classification' in df_519?
    # naive 3(logistic) -> Likely 'Logistic Regression' in df_519?
    # GUIDE 1 -> Likely 'GUIDE I' in df_519?
    
    # Let's inspect available methods in df_519
    available_methods = df_519['Method'].unique()
    print(f"Methods in 5.19 file: {available_methods}")
    
    # Map for standardization
    # Based on print output: ['Classification' 'GUIDE_I' 'Logistic']
    method_map = {
        'Classification': 'Naive 2 (Classification)',
        'Logistic': 'Naive 3 (Logistic)',
        'GUIDE_I': 'GUIDE 1'
    }
    
    # Filter and rename 5.19 data
    df_compare = df_519[df_519['Method'].isin(['Classification', 'Logistic', 'GUIDE_I'])].copy()
    df_compare['Method'] = df_compare['Method'].replace(method_map)
    
    # 2. Read GUIDE II metrics
    df_guide2 = pd.read_csv(guideii_path)
    df_guide2['Method'] = 'GUIDE 2'
    
    # 3. Read Naive 1 metrics
    df_naive1 = pd.read_csv(naive1_path)
    df_naive1['Method'] = 'Naive 1'
    
    # 4. Combine all
    # Ensure columns match: Method, CellType, Group, AUC, F1, Precision, Recall
    common_cols = ['Method', 'CellType', 'Group', 'AUC', 'F1', 'Precision', 'Recall']
    
    final_df = pd.concat([
        df_compare[common_cols], 
        df_guide2[common_cols], 
        df_naive1[common_cols]
    ], ignore_index=True)
    
    # 5. Sort for readability
    # Sort by CellType, Group, then Method
    final_df = final_df.sort_values(by=['CellType', 'Group', 'Method'])
    
    # 6. Save combined data
    output_path = os.path.join(base_dir, "all_methods_comparison.csv")
    final_df.to_csv(output_path, index=False)
    print(f"Comparison saved to {output_path}")
    
    # 7. Generate Box Plots
    import seaborn as sns
    import matplotlib.pyplot as plt
    
    print("Generating plots...")
    
    # Set style
    sns.set_style("whitegrid")
    sns.set_palette("Set2")
    
    metrics = ['AUC', 'F1', 'Precision', 'Recall']
    
    # Create a figure with 2x2 subplots
    fig, axes = plt.subplots(2, 2, figsize=(16, 12))
    axes = axes.flatten()
    
    for i, metric in enumerate(metrics):
        ax = axes[i]
        
        # Create box plot
        sns.boxplot(x='Method', y=metric, data=final_df, ax=ax, showfliers=False)
        
        # Overlay individual points (swarmplot or stripplot) for detail
        sns.stripplot(x='Method', y=metric, data=final_df, ax=ax, color='black', alpha=0.3, jitter=True)
        
        # Calculate and annotate medians
        medians = final_df.groupby(['Method'])[metric].median()
        
        # Get x-tick positions (0 to N-1)
        # Note: boxplot sorts methods alphabetically by default unless order is specified. 
        # We should specify order to match labels.
        methods_order = sorted(final_df['Method'].unique())
        
        # Re-draw boxplot with fixed order to ensure alignment
        ax.clear()
        sns.boxplot(x='Method', y=metric, data=final_df, order=methods_order, ax=ax, showfliers=False)
        sns.stripplot(x='Method', y=metric, data=final_df, order=methods_order, ax=ax, 
                     hue='Group', palette='bright', dodge=False, alpha=0.6, jitter=True)
        # Handle legend: remove from individual plots, we can rely on colors being self-explanatory or add global legend later
        # Since hue adds a legend automatically, we remove it here to avoid clutter in subplots.
        if ax.get_legend():
            ax.get_legend().remove()
        
        # Add median text
        for xtick in ax.get_xticks():
            method_name = methods_order[xtick]
            median_val = medians[method_name]
            
            # Place text above the median line
            ax.text(xtick, median_val, f'{median_val:.3f}', 
                    horizontalalignment='center', 
                    verticalalignment='bottom', 
                    fontweight='bold', 
                    color='blue',
                    fontsize=10,
                    bbox=dict(facecolor='white', alpha=0.5, edgecolor='none', pad=1))
        
        ax.set_title(f'Comparison of {metric}', fontsize=14)
        ax.set_xlabel('')
        ax.set_ylabel(metric, fontsize=12)
        ax.tick_params(axis='x', rotation=45)
    
    plt.tight_layout()
    plot_path = os.path.join(base_dir, "methods_comparison_boxplot.png")
    plt.savefig(plot_path, dpi=300)
    print(f"Plot saved to {plot_path}")

    # --- New Plot: GUIDE 1 vs GUIDE 2 (Baseline) ---
    print("\nGenerating GUIDE 1 vs GUIDE 2 baseline plot...")
    
    guide_subset = final_df[final_df['Method'].isin(['GUIDE 1', 'GUIDE 2'])].copy()
    
    fig2, axes2 = plt.subplots(2, 2, figsize=(14, 12))
    axes2 = axes2.flatten()
    
    for i, metric in enumerate(metrics):
        ax = axes2[i]
        # Pivot: index=[CellType, Group], columns=Method, values=Metric
        pivoted = guide_subset.pivot_table(index=['CellType', 'Group'], columns='Method', values=metric)
        
        if 'GUIDE 1' in pivoted.columns and 'GUIDE 2' in pivoted.columns:
            # Calculate Difference (GUIDE 1 - GUIDE 2)
            diff = pivoted['GUIDE 1'] - pivoted['GUIDE 2']
            # Prepare data for plotting with hue
            diff_df = diff.reset_index(name='Difference')
            
            sns.boxplot(y='Difference', data=diff_df, ax=ax, width=0.3, color='lightskyblue', showfliers=False)
            sns.stripplot(y='Difference', x=[0]*len(diff_df), hue='Group', data=diff_df, 
                         palette='bright', ax=ax, alpha=0.8, jitter=True)
            
            # Clean up x-axis since we faked it
            ax.set_xticks([])
            
            ax.axhline(0, color='red', linestyle='--', linewidth=1.5, label='GUIDE 2 (Baseline)')
            
            median_val = diff.median()
            ax.text(0.95, 0.95, f'Median Diff: {median_val:.4f}\n(G1 - G2)', 
                    transform=ax.transAxes, ha='right', va='top', 
                    bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))
            
            ax.set_title(f'{metric}: GUIDE 1 vs GUIDE 2', fontsize=14)
            ax.set_ylabel(f'Difference (GUIDE 1 - GUIDE 2)', fontsize=12)
            ax.legend()
        else:
            ax.text(0.5, 0.5, "Data missing", ha='center', va='center')
            
    # Add a single legend for the Groups to the figure
    handles, labels = axes2[0].get_legend_handles_labels()
    # Filter for Group labels if necessary, but stripplot handles usually contain the hue info
    fig2.legend(handles, labels, loc='upper right', title='Group')
    
    plt.suptitle("GUIDE 1 Performance Relative to GUIDE 2 Baseline", fontsize=16)
    plt.tight_layout(rect=[0, 0.03, 1, 0.95])
    
    plot_path2 = os.path.join(base_dir, "guide1_vs_guide2_baseline.png")
    plt.savefig(plot_path2, dpi=300)
    print(f"Baseline plot saved to {plot_path2}")

if __name__ == "__main__":
    combine_metrics()
