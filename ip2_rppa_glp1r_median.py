import os
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, fisher_exact

warnings.filterwarnings("ignore", category=UserWarning, module="pandas")
warnings.filterwarnings("ignore", category=FutureWarning)

PROJECT_DIR = Path(__file__).resolve().parent if "__file__" in locals() else Path(os.getcwd())

RPPA_MARKERS = [
    "AMPKALPHA", "AMPKALPHA_pT172",
    "AKT", "AKT_pS473", "AKT_pT308",
    "MTOR", "MTOR_pS2448",
    "P70S6K1", "P70S6K_pT389",
    "S6", "S6_pS235S236", "S6_pS240S244",
    "X4EBP1", "X4EBP1_pS65", "X4EBP1_pT37T46", "X4EBP1_pT70",
    "PTEN"
]


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR düzeltmesi (orijinal satır sırasına doğru hizalı)."""
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    if n == 0:
        return np.array([], dtype=float)
    order = np.argsort(p)
    q_sorted = p[order] * n / np.arange(1, n + 1)
    q_sorted = np.minimum.accumulate(q_sorted[::-1])[::-1]
    out = np.empty(n, dtype=float)
    out[order] = np.clip(q_sorted, 0.0, 1.0)
    return out


def compare_glp1r_groups(df: pd.DataFrame, stratum_label: str, cutoff: float, markers: list) -> pd.DataFrame:
    g_high = df[df["GLP1R_group"] == "GLP1R_High"]
    g_low = df[df["GLP1R_group"] == "GLP1R_Low"]

    rows = []
    for m in markers:
        s_high = pd.to_numeric(g_high[m], errors="coerce").dropna()
        s_low = pd.to_numeric(g_low[m], errors="coerce").dropna()
        if len(s_high) < 3 or len(s_low) < 3:
            continue
        _, pval = mannwhitneyu(s_high, s_low, alternative="two-sided")
        denom = max(len(s_high) + len(s_low) - 2, 1)
        pooled_sd = np.sqrt(((len(s_high) - 1) * s_high.var(ddof=1) + (len(s_low) - 1) * s_low.var(ddof=1)) / denom)
        cohens_d = (s_high.mean() - s_low.mean()) / pooled_sd if pooled_sd > 0 else 0.0
        rows.append({
            "Cohort_Stratum": stratum_label,
            "Comparison": "GLP1R_High_vs_GLP1R_Low",
            "GLP1R_median_cutoff": round(float(cutoff), 6),
            "Marker": m,
            "n_High": int(len(s_high)),
            "n_Low": int(len(s_low)),
            "mean_High": round(float(s_high.mean()), 4),
            "mean_Low": round(float(s_low.mean()), 4),
            "median_High": round(float(s_high.median()), 4),
            "median_Low": round(float(s_low.median()), 4),
            "mean_diff": round(float(s_high.mean() - s_low.mean()), 4),
            "cohens_d": round(float(cohens_d), 3),
            "p_value": float(pval),
        })

    res = pd.DataFrame(rows)
    if not res.empty:
        res["fdr_bh"] = bh_fdr(res["p_value"].values)
        res = res.sort_values("p_value").reset_index(drop=True)
    return res


def main():
    rppa_path = PROJECT_DIR / "Master_RPPA_Phospho_Matched.tsv"
    if not rppa_path.exists():
        raise FileNotFoundError(f"Girdi dosyası bulunamadı: {rppa_path}")

    df = pd.read_csv(rppa_path, sep="\t", index_col=0)
    available_markers = [m for m in RPPA_MARKERS if m in df.columns]
    print(f"[1/3] {rppa_path.name} yüklendi -> {df.shape} | Mevcut RPPA belirteçleri: {len(available_markers)}")

    sub = df.dropna(subset=["GLP1R", "bmi_group_bin"]).copy()
    sub["GLP1R"] = pd.to_numeric(sub["GLP1R"], errors="coerce")
    sub = sub.dropna(subset=["GLP1R"]).copy()
    n_missing = len(df) - len(sub)
    print(f"      Analize dahil örnek: n={len(sub)} (GLP1R eksik olan: {n_missing})")

    glp_med = float(sub["GLP1R"].median())
    sub["GLP1R_group"] = np.where(sub["GLP1R"] > glp_med, "GLP1R_High", "GLP1R_Low")
    sub["BMI_label"] = np.where(sub["bmi_group_bin"] == 1, "Obese", "Normal")

    # BMI x GLP1R dağılım kontrolü
    ct = pd.crosstab(sub["BMI_label"], sub["GLP1R_group"])
    ct_pct = ct.div(ct.sum(axis=1), axis=0) * 100.0
    _, fisher_p = fisher_exact(ct.loc[["Obese", "Normal"], ["GLP1R_High", "GLP1R_Low"]])

    print(f"\n[2/3] GLP1R medyan eşiği (tüm RPPA kohortu): {glp_med:.6f}")
    print("\n--- BMI x GLP1R Dağılımı (Sayı) ---")
    print(ct.to_string())
    print("\n--- BMI x GLP1R Dağılımı (Satır %) ---")
    print(ct_pct.round(1).to_string())
    print(f"      Fisher exact testi (BMI vs. GLP1R_High/Low): p = {fisher_p:.4g}")

    # 17 RPPA belirteci için karşılaştırmalar: Tüm kohort, Obese içi, Normal içi
    results = []
    for label, grp_df in [
        ("All_Matched", sub),
        ("Obese_Only", sub[sub["BMI_label"] == "Obese"]),
        ("Normal_Only", sub[sub["BMI_label"] == "Normal"]),
    ]:
        res_df = compare_glp1r_groups(grp_df, label, glp_med, available_markers)
        results.append(res_df)
        print(f"\n--- {label} (n_High={res_df['n_High'].iloc[0]}, n_Low={res_df['n_Low'].iloc[0]}) ilk 6 belirteç ---")
        print(res_df[["Marker", "mean_High", "mean_Low", "cohens_d", "p_value", "fdr_bh"]].head(6).to_string(index=False))

    out_df = pd.concat(results, ignore_index=True)
    out_path = PROJECT_DIR / "RPPA_GLP1R_Median_Summary.tsv"
    out_df.to_csv(out_path, sep="\t", index=False)
    print(f"\n[3/3] Kaydedildi -> {out_path.name} ({len(out_df)} satır)")


if __name__ == "__main__":
    main()
