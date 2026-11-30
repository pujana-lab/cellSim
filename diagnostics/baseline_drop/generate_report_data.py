import pandas as pd
import numpy as np

# Load the four experimental runs
exp_std_cap = pd.read_csv('diagnostics/baseline_drop/exp_std_alpha_cap1000.csv')
exp_zero_cap = pd.read_csv('diagnostics/baseline_drop/exp_zero_alpha_cap1000.csv')
exp_zero_nocap = pd.read_csv('diagnostics/baseline_drop/exp_zero_alpha_nocap.csv')
exp_std_nocap = pd.read_csv('diagnostics/baseline_drop/exp_std_nocap.csv')
fig3_data = pd.read_csv('experiments/exp_101_cs_xi_contour/results_1000cells_final/stage_trajectories_1000.csv')

years = [0, 1, 2, 10, 20, 40, 60, 80]

print("=== TABLE: B(t) / B(0) ACROSS CONDITIONS ===")
print("t\tFig3(Graph)\tFig3(RawCSV)\tPureBranch(a=0,nocap)\tWithDrift(a=1e-5,nocap)\tTheoryExact")
theory = {0: 1.0, 1: 1.0000, 2: 1.0000, 10: 1.0000, 20: 0.9997, 40: 0.9974, 60: 0.9923, 80: 0.9837}

fig3_b = fig3_data.groupby('year')['baseline'].mean()

for y in years:
    if y == 0:
        f3_graph = 1000.0 / 1000.0
        f3_csv = "N/A"
    else:
        f3_graph = fig3_b.loc[y] / 1000.0
        f3_csv = f"{fig3_b.loc[y]:.2f}"
    
    b_zero_nocap = exp_zero_nocap.groupby('year')['baseline'].mean().loc[y] / 1000.0
    b_std_nocap = exp_std_nocap.groupby('year')['baseline'].mean().loc[y] / 1000.0
    th = theory[y]
    
    print(f"{y}\t{f3_graph:.4f}\t\t{f3_csv}\t\t{b_zero_nocap:.4f}\t\t\t{b_std_nocap:.4f}\t\t\t{th:.4f}")

