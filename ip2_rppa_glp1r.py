import os
import warnings
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import mannwhitneyu
import matplotlib.pyplot as plt
import seaborn as sns

warnings.filterwarnings("ignore", category=UserWarning, module="pandas")
warnings.filterwarnings("ignore", category=FutureWarning)

PROJECT_DIR = Path(__file__).resolve().parent if "__file__" in locals() else Path(os.getcwd())

# ==============================================================================
# 1. RPPA VERİSİNİ YÜKLEME VE MASTER_ML_SURVIVAL_281 İLE EŞLEŞTİRME
# ==============================================================================
print("[1/3] RPPA ve klinik/GLP1R tabloları hazırlanıyor...")
ml_path = PROJECT_DIR / "Master_ML_Survival_281.tsv"
if not ml_path.exists():
    raise FileNotFoundError("Master_ML_Survival_281.tsv bulunamadı; önce checkpoint0_veribirlestirme.py çalıştırılmalı.")

ml_df = pd.read_csv(ml_path, sep="\t", index_col=0)
ml_df.index = [str(i)[:15] for i in ml_df.index]
ml_df = ml_df[~ml_df.index.duplicated(keep="first")]

rppa_candidates = [
    PROJECT_DIR / "TCGA.UCEC.RPPA.tsv.gz",
    PROJECT_DIR / "TCGA-UCEC.protein.tsv.gz",
    PROJECT_DIR / "TCGA-RPPA-pancan-clean.xena.gz"
]

rppa_raw = None
for p in rppa_candidates:
    if p.exists() and p.stat().st_size > 1000:
        rppa_raw = pd.read_csv(p, sep="\t", index_col=0)
        print(f"      Kullanılan RPPA dosyası: {p.name} {rppa_raw.shape}")
        break

if rppa_raw is None:
    raise FileNotFoundError("Okunabilir RPPA dosyası bulunamadı.")

rppa_t = rppa_raw.copy()
rppa_t.columns = [str(c)[:15] for c in rppa_t.columns]
rppa_t = rppa_t.loc[:, ~rppa_t.columns.duplicated()].T
rppa_t.index.name = "sampleID"

candidate_markers = [
    "AMPKALPHA", "AMPKALPHA_pT172",
    "AKT", "AKT_pS473", "AKT_pT308",
    "MTOR", "MTOR_pS2448",
    "P70S6K1", "P70S6K_pT389",
    "S6", "S6_pS235S236", "S6_pS240S244",
    "X4EBP1", "X4EBP1_pS65", "X4EBP1_pT37T46", "X4EBP1_pT70",
    "PTEN"
]
available_markers = [m for m in candidate_markers if m in rppa_t.columns]
print(f"      Eşleşen hedef RPPA belirteç sayısı: {len(available_markers)} -> {available_markers}")

clin_cols = [c for c in ["bmi", "bmi_group_bin", "age", "figo_stage_num", "tumor_grade_num",
                         "tumor_purity", "GLP1R", "GLP1R_detected", "PFI_days", "PFI_status",
                         "OS_days", "OS_status"] if c in ml_df.columns]

merged_rppa = ml_df[clin_cols].join(rppa_t[available_markers], how="inner").dropna(subset=["bmi_group_bin"])
merged_rppa.to_csv(PROJECT_DIR / "Master_RPPA_Phospho_Matched.tsv", sep="\t")

print(f"      Eşleşen toplam RPPA örnek sayısı: {len(merged_rppa)}")
print(f"      BMI dağılımı -> Obese (1): {(merged_rppa['bmi_group_bin']==1).sum()} | Normal (0): {(merged_rppa['bmi_group_bin']==0).sum()}")
if "GLP1R_detected" in merged_rppa.columns:
    print(f"      GLP1R_detected dağılımı -> Detected (1): {(merged_rppa['GLP1R_detected']==1).sum()} | Undetected (0): {(merged_rppa['GLP1R_detected']==0).sum()}")

# ==============================================================================
# 2. GRUP KIYASLAMALARI (OBESE VS NORMAL & GLP1R DETECTED VS UNDETECTED)
# ==============================================================================
print("\n[2/3] Fosfoprotein ve sinyal belirteçleri test ediliyor...")

def compare_groups(df, group_col, val1, val0, label_1, label_0, markers):
    rows = []
    g1 = df[df[group_col] == val1]
    g0 = df[df[group_col] == val0]
    for m in markers:
        s1 = pd.to_numeric(g1[m], errors="coerce").dropna()
        s0 = pd.to_numeric(g0[m], errors="coerce").dropna()
        if len(s1) < 3 or len(s0) < 3:
            continue
        stat, pval = mannwhitneyu(s1, s0, alternative="two-sided")
        pooled_sd = np.sqrt(((len(s1)-1)*s1.var(ddof=1) + (len(s0)-1)*s0.var(ddof=1)) / max(len(s1)+len(s0)-2, 1))
        cohens_d = (s1.mean() - s0.mean()) / pooled_sd if pooled_sd > 0 else 0.0
        rows.append({
            "Comparison": f"{label_1}_vs_{label_0}",
            "Marker": m,
            f"n_{label_1}": len(s1),
            f"n_{label_0}": len(s0),
            f"mean_{label_1}": round(float(s1.mean()), 4),
            f"mean_{label_0}": round(float(s0.mean()), 4),
            "mean_diff": round(float(s1.mean() - s0.mean()), 4),
            "cohens_d": round(float(cohens_d), 3),
            "p_value": float(pval)
        })
    res = pd.DataFrame(rows)
    if not res.empty:
        # Benjamini-Hochberg FDR (sıralı değerleri orijinal satırlara geri yaz)
        n_tests = len(res)
        p = res["p_value"].values
        order = np.argsort(p)
        q_sorted = p[order] * n_tests / np.arange(1, n_tests + 1)
        q_sorted = np.minimum.accumulate(q_sorted[::-1])[::-1]
        fdr_bh = np.empty(n_tests, dtype=float)
        fdr_bh[order] = np.clip(q_sorted, 0, 1)
        res["fdr_bh"] = fdr_bh
        res = res.sort_values("p_value")
    return res

res_bmi = compare_groups(merged_rppa, "bmi_group_bin", 1, 0, "Obese", "Normal", available_markers)
print("\n--- Obese vs. Normal RPPA Karşılaştırması ---")
print(res_bmi[["Marker", "mean_Obese", "mean_Normal", "cohens_d", "p_value", "fdr_bh"]].to_string(index=False))

all_comp = [res_bmi]
if "GLP1R_detected" in merged_rppa.columns:
    n_pos = int((merged_rppa["GLP1R_detected"] == 1).sum())
    n_neg = int((merged_rppa["GLP1R_detected"] == 0).sum())
    if n_pos >= 3 and n_neg >= 3:
        res_glp = compare_groups(merged_rppa, "GLP1R_detected", 1, 0, "GLP1R_Pos", "GLP1R_Neg", available_markers)
        if not res_glp.empty:
            all_comp.append(res_glp)
            print("\n--- GLP1R Detected vs. Undetected RPPA Karşılaştırması ---")
            print(res_glp[["Marker", "mean_GLP1R_Pos", "mean_GLP1R_Neg", "cohens_d", "p_value", "fdr_bh"]].to_string(index=False))
    else:
        print(f"\n[Bilgi] GLP1R_detected grubunda karşılaştırma için yeterli alt grup yok (Pos={n_pos}, Neg={n_neg}).")
        if "GLP1R" in merged_rppa.columns:
            print("GLP1R özeti:", merged_rppa["GLP1R"].describe().to_dict())

summary_df = pd.concat(all_comp, ignore_index=True)
summary_df.to_csv(PROJECT_DIR / "RPPA_Phospho_Comparison_Summary.tsv", sep="\t", index=False)

# ==============================================================================
# 3. ÖZET GRAFİK (EFFECT SIZE / COHEN'S D)
# ==============================================================================
print("\n[3/3] Karşılaştırma grafiği oluşturuluyor...")
if not res_bmi.empty:
    plot_bmi = res_bmi.sort_values("cohens_d")
    colors = ["#DC2626" if d > 0 else "#2563EB" for d in plot_bmi["cohens_d"]]

    plt.figure(figsize=(8, 5.5), dpi=300)
    plt.barh(plot_bmi["Marker"], plot_bmi["cohens_d"], color=colors, alpha=0.85)
    plt.axvline(0, color="#334155", linewidth=1)
    plt.title("TCGA-UCEC RPPA: Obese vs. Normal Etki Büyüklüğü (Cohen's d)", fontsize=11, fontweight="bold")
    plt.xlabel("Cohen's d (Pozitif = Obez grupta yüksek)", fontsize=10)
    plt.ylabel("RPPA Protein / Fosfoprotein", fontsize=10)
    plt.tight_layout()
    plt.savefig(PROJECT_DIR / "RPPA_Phospho_Profiles.png", dpi=300)
    plt.close()
    print("      Grafik kaydedildi -> RPPA_Phospho_Profiles.png")

print("\n=== İP 2 RPPA FOSFOPROTEİN ANALİZİ TAMAMLANDI ===")