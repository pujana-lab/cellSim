import pandas as pd
import numpy as np

# Let's inspect features_1000.csv and see what onset years and healthy cell dynamics were recorded during calibration
df_feat = pd.read_csv('experiments/exp_101_cs_xi_contour/results_1000cells_final/features_1000.csv')
print("Features 1000 summary:")
print(df_feat.describe())

