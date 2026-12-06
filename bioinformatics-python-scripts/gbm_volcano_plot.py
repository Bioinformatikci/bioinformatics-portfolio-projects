import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

df1 = pd.read_csv("gbm_expression_results.csv",index_col=0)
gbm_cols = df1.iloc[:, 0:5]
sur_cols = df1.iloc[:, 5:12]

df1["p_value"] = -np.log10(df1["p_value"])

plt.figure(figsize=(10, 8))
plt.scatter(x=df1["Fold_Change_Log2"],y=df1["p_value"], c="red", alpha=0.6, s=20)
plt.xlabel("log2 fold change (GBM / normal tissue)")
plt.ylabel("-log10 p-value")
plt.title("GBM volcano plot")
plt.savefig("gbm_volcano_plot.png", dpi=150)
plt.show()
