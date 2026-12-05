import os
import warnings
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import mannwhitneyu, chi2_contingency

warnings.filterwarnings("ignore", category=UserWarning, module="pandas")
warnings.filterwarnings("ignore", category=FutureWarning)

PROJECT_DIR = Path(__file__).resolve().parent if "__file__" in locals() else Path(os.getcwd())
ml_path = PROJECT_DIR / "Master_ML_Survival_281.tsv"

df = pd.read_csv(ml_path, sep="\t", index_col=0)
print(f"Yüklenen tablo: {ml_path.name} -> {df.shape}")

# 1. Reseptör paneli dağılım özeti
receptor_cols = [c for c in ["GLP1R", "GIPR", "GCGR", "INSR", "IGF1R", "LEPR", "ADIPOR1", "ADIPOR2", "ESR1", "PGR"] if c in df.columns]
if receptor_cols:
    rec_stats = []
    for col in receptor_cols:
        s = pd.to_numeric(df[col], errors="coerce").dropna()
        zero_or_near_zero = (s <= 0.01).mean() * 100
        rec_stats.append({
            "Receptor": col,
            "n": len(s),
            "pct_near_zero_<=0.01": round(float(zero_or_near_zero), 1),
            "median": round(float(s.median()), 4),
            "mean": round(float(s.mean()), 4),
            "IQR": round(float(s.quantile(0.75) - s.quantile(0.25)), 4)
        })
    rec_df = pd.DataFrame(rec_stats)
    print("\n--- 10 Genlik Reseptör Paneli Dağılımı ---")
    print(rec_df.to_string(index=False))

# 2. PFI ve OS olay dağılımları (Obese vs. Normal)
print("\n--- PFI ve OS Dağılımları (Obese=1 vs. Normal=0) ---")
for grp_val, grp_name in [(1, "Obese"), (0, "Normal")]:
    sub = df[df["bmi_group_bin"] == grp_val]
    pfi_ev = int(sub["PFI_status"].sum()) if "PFI_status" in sub.columns else np.nan
    os_ev = int(sub["OS_status"].sum()) if "OS_status" in sub.columns else np.nan
    med_pfi = float(sub["PFI_days"].median()) if "PFI_days" in sub.columns else np.nan
    print(f"  {grp_name} (n={len(sub)}): PFI olay={pfi_ev} (medyan PFI={med_pfi:.1f} gün) | OS olay={os_ev}")

# 3. GLP1R medyan bölünmesine göre PFI kıyaslaması
summary_rows = []
if "GLP1R" in df.columns and "PFI_status" in df.columns:
    glp_med = df["GLP1R"].median()
    high_glp = df[df["GLP1R"] > glp_med]
    low_glp = df[df["GLP1R"] <= glp_med]

    try:
        from lifelines.statistics import logrank_test
        lr = logrank_test(high_glp["PFI_days"], low_glp["PFI_days"],
                          event_observed_A=high_glp["PFI_status"], event_observed_B=low_glp["PFI_status"])
        pfi_p = float(lr.p_value)
        test_name = "Log-rank (lifelines)"
    except ImportError:
        ct = pd.crosstab(df["GLP1R"] > glp_med, df["PFI_status"])
        _, pfi_p, _, _ = chi2_contingency(ct)
        test_name = "Chi2 PFI event rate (lifelines yok)"

    print(f"\n--- GLP1R (> medyan {glp_med:.4f} vs <= medyan) PFI Kıyaslaması [{test_name}] ---")
    print(f"  GLP1R High (n={len(high_glp)}): PFI olay={int(high_glp['PFI_status'].sum())}")
    print(f"  GLP1R Low  (n={len(low_glp)}): PFI olay={int(low_glp['PFI_status'].sum())}")
    print(f"  p-değeri: {pfi_p:.4g}")

    summary_rows.append({
        "Analysis": "GLP1R_median_split_PFI",
        "n_high": len(high_glp),
        "events_high": int(high_glp["PFI_status"].sum()),
        "n_low": len(low_glp),
        "events_low": int(low_glp["PFI_status"].sum()),
        "p_value": pfi_p,
        "method": test_name
    })

if summary_rows:
    out_df = pd.DataFrame(summary_rows)
    out_df.to_csv(PROJECT_DIR / "GLP1R_PFI_Baseline_Summary.tsv", sep="\t", index=False)
    print("\nKaydedildi -> GLP1R_PFI_Baseline_Summary.tsv")