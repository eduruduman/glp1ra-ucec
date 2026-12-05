import os
import warnings
from pathlib import Path
import pandas as pd
import numpy as np

warnings.filterwarnings("ignore", category=UserWarning, module="pandas")
warnings.filterwarnings("ignore", category=FutureWarning)

PROJECT_DIR = Path(__file__).resolve().parent if "__file__" in locals() else Path(os.getcwd())
df = pd.read_csv(PROJECT_DIR / "Master_ML_Survival_281.tsv", sep="\t", index_col=0)

sub = df.dropna(subset=["bmi_group_bin", "GLP1R", "PFI_days", "PFI_status"]).copy()
glp_med = sub["GLP1R"].median()

sub["BMI_label"] = np.where(sub["bmi_group_bin"] == 1, "Obese", "Normal")
sub["GLP1R_group"] = np.where(sub["GLP1R"] > glp_med, "GLP1R_High", "GLP1R_Low")
sub["Stratum"] = sub["BMI_label"] + " | " + sub["GLP1R_group"]

rows = []
for st, grp in sub.groupby("Stratum"):
    rows.append({
        "Stratum": st,
        "n": len(grp),
        "PFI_events": int(grp["PFI_status"].sum()),
        "PFI_event_rate_pct": round(float(grp["PFI_status"].mean() * 100), 1),
        "median_PFI_days": round(float(grp["PFI_days"].median()), 1),
        "mean_tumor_purity": round(float(grp["tumor_purity"].mean()), 3) if "tumor_purity" in grp.columns else np.nan
    })

out = pd.DataFrame(rows).sort_values(["PFI_events", "n"], ascending=[False, False])
out.to_csv(PROJECT_DIR / "GLP1R_BMI_PFI_Strata.tsv", sep="\t", index=False)

print(f"Toplam analiz edilen örnek: {len(sub)} (GLP1R medyan eşiği: {glp_med:.4f})\n")
print(out.to_string(index=False))