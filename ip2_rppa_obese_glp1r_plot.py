import os
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches

warnings.filterwarnings("ignore", category=UserWarning, module="pandas")
warnings.filterwarnings("ignore", category=FutureWarning)

PROJECT_DIR = Path(__file__).resolve().parent if "__file__" in locals() else Path(os.getcwd())

RPPA_PRETTY_LABELS = {
    "AKT_pS473": "AKT (pS473)",
    "AKT_pT308": "AKT (pT308)",
    "AKT": "AKT (total)",
    "S6_pS235S236": "S6 (pS235/S236)",
    "S6_pS240S244": "S6 (pS240/S244)",
    "S6": "S6 (total)",
    "P70S6K1": "p70S6K1 (total)",
    "P70S6K_pT389": "p70S6K (pT389)",
    "X4EBP1_pT37T46": "4E-BP1 (pT37/T46)",
    "X4EBP1_pS65": "4E-BP1 (pS65)",
    "X4EBP1_pT70": "4E-BP1 (pT70)",
    "X4EBP1": "4E-BP1 (total)",
    "MTOR": "mTOR (total)",
    "MTOR_pS2448": "mTOR (pS2448)",
    "AMPKALPHA": "AMPKα (total)",
    "AMPKALPHA_pT172": "AMPKα (pT172)",
    "PTEN": "PTEN (total)",
}


def main():
    rppa_data_path = PROJECT_DIR / "Master_RPPA_Phospho_Matched.tsv"
    summary_path = PROJECT_DIR / "RPPA_GLP1R_Median_Summary.tsv"

    for p in (rppa_data_path, summary_path):
        if not p.exists():
            raise FileNotFoundError(f"Gerekli dosya bulunamadı: {p}")

    df = pd.read_csv(rppa_data_path, sep="\t", index_col=0)
    summary = pd.read_csv(summary_path, sep="\t")

    obese_sum = summary[summary["Cohort_Stratum"] == "Obese_Only"].copy()
    cutoff = float(obese_sum["GLP1R_median_cutoff"].iloc[0])

    # Obese_Only hasta düzeyi veri (ip2_rppa_glp1r_median.py ile aynı eşik)
    sub_all = df.dropna(subset=["GLP1R", "bmi_group_bin"]).copy()
    sub_all["GLP1R"] = pd.to_numeric(sub_all["GLP1R"], errors="coerce")
    sub_all = sub_all.dropna(subset=["GLP1R"]).copy()
    glp_med = float(sub_all["GLP1R"].median())

    obese_df = sub_all[sub_all["bmi_group_bin"] == 1].copy()
    obese_df["GLP1R_group"] = np.where(obese_df["GLP1R"] > glp_med, "GLP1R_High", "GLP1R_Low")

    n_high = int((obese_df["GLP1R_group"] == "GLP1R_High").sum())
    n_low = int((obese_df["GLP1R_group"] == "GLP1R_Low").sum())
    print(f"[1/2] Obese_Only RPPA verisi hazırlandı: n={len(obese_df)} (GLP1R_High={n_high}, GLP1R_Low={n_low}, cutoff={glp_med:.6f})")

    # --- FİGÜR TASARIMI ---
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "axes.edgecolor": "#334155",
        "axes.linewidth": 0.9,
    })

    fig = plt.figure(figsize=(16.8, 8.8), dpi=300)
    fig.patch.set_facecolor("white")

    outer = gridspec.GridSpec(1, 2, width_ratios=[1.14, 1.04], wspace=0.24, left=0.11, right=0.97, top=0.87, bottom=0.175)

    # ==========================================================================
    # PANEL A: 17 RPPA BELİRTECİ ETKİ BÜYÜKLÜĞÜ (OBESE_ONLY)
    # ==========================================================================
    ax_a = fig.add_subplot(outer[0])
    plot_a = obese_sum.sort_values("cohens_d", ascending=True).reset_index(drop=True)
    plot_a["Pretty"] = plot_a["Marker"].map(lambda m: RPPA_PRETTY_LABELS.get(m, m))

    colors_a = []
    for _, row in plot_a.iterrows():
        d_val, p_val, fdr_val = row["cohens_d"], row["p_value"], row["fdr_bh"]
        if fdr_val < 0.05:
            colors_a.append("#154360")       # BH-FDR < 0.05 (koyu lacivert)
        elif p_val < 0.05:
            colors_a.append("#2E86C1")       # Nominal p < 0.05 (orta mavi)
        elif p_val < 0.10 and d_val < 0:
            colors_a.append("#85C1E9")       # Eğilim p < 0.10 negatif (açık mavi)
        elif p_val < 0.10 and d_val > 0:
            colors_a.append("#E59866")       # Eğilim p < 0.10 pozitif (PTEN)
        else:
            colors_a.append("#CBD5E1")       # Anlamsız (nötr gri)

    y_pos = np.arange(len(plot_a))
    ax_a.barh(y_pos, plot_a["cohens_d"], color=colors_a, height=0.72, edgecolor="#1E293B", linewidth=0.55)
    ax_a.axvline(0, color="#0F172A", linewidth=1.0)
    ax_a.grid(axis="x", linestyle="--", alpha=0.35, color="#94A3B8")
    ax_a.set_axisbelow(True)

    ax_a.set_yticks(y_pos)
    ax_a.set_yticklabels(plot_a["Pretty"], fontsize=9.5, color="#0F172A")
    for tick in ax_a.get_yticklabels():
        txt = tick.get_text()
        if txt in ("AKT (pS473)", "AKT (pT308)"):
            tick.set_fontweight("bold")
            tick.set_color("#154360")
        elif txt in ("S6 (pS235/S236)", "p70S6K1 (total)"):
            tick.set_fontweight("bold")
            tick.set_color("#1F618D")

    for idx, (_, row) in enumerate(plot_a.iterrows()):
        d_val, p_val, fdr_val = row["cohens_d"], row["p_value"], row["fdr_bh"]
        if fdr_val < 0.05:
            lbl = f"d={d_val:+.2f} | p={p_val:.4f} | FDR={fdr_val:.3f}*"
            fw, col = "bold", "#154360"
        elif p_val < 0.05:
            lbl = f"d={d_val:+.2f} | p={p_val:.3f} (FDR={fdr_val:.2f})"
            fw, col = "bold", "#1F618D"
        elif p_val < 0.10:
            lbl = f"d={d_val:+.2f} | p={p_val:.3f}† (FDR={fdr_val:.2f})"
            fw, col = "normal", "#334155"
        else:
            lbl = f"d={d_val:+.2f}"
            fw, col = "normal", "#64748B"

        if d_val < 0:
            ax_a.text(d_val - 0.015, idx, lbl, va="center", ha="right", fontsize=7.8, fontweight=fw, color=col)
        else:
            ax_a.text(d_val + 0.015, idx, lbl, va="center", ha="left", fontsize=7.8, fontweight=fw, color=col)

    ax_a.set_xlim(-1.24, 0.88)
    ax_a.set_xlabel(
        "Etki Büyüklüğü (Cohen's d)\n← GLP1R_High Grubunda Düşük  |  GLP1R_High Grubunda Yüksek →",
        fontsize=9.6,
        fontweight="bold",
        color="#1E293B",
    )
    ax_a.set_title(
        f"A. Obese_Only RPPA Profili (17 Belirteç)\nGLP1R_High (n={n_high}) vs. GLP1R_Low (n={n_low})",
        fontsize=11.2,
        fontweight="bold",
        color="#0F172A",
        pad=10,
    )
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)

    leg_a = [
        mpatches.Patch(facecolor="#154360", edgecolor="#1E293B", linewidth=0.5, label="BH-FDR < 0.05 (AKT_pS473, AKT_pT308)"),
        mpatches.Patch(facecolor="#2E86C1", edgecolor="#1E293B", linewidth=0.5, label="Nominal p < 0.05 (mTORC1 aşağı akış)"),
        mpatches.Patch(facecolor="#85C1E9", edgecolor="#1E293B", linewidth=0.5, label="Eğilim p < 0.10 (GLP1R_High ↓)"),
        mpatches.Patch(facecolor="#E59866", edgecolor="#1E293B", linewidth=0.5, label="Eğilim p < 0.10 (GLP1R_High ↑, PTEN)"),
        mpatches.Patch(facecolor="#CBD5E1", edgecolor="#1E293B", linewidth=0.5, label="Anlamsız (p ≥ 0.10)"),
    ]
    ax_a.legend(handles=leg_a, loc="upper left", frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", fontsize=7.7)

    # ==========================================================================
    # PANEL B: ÖNE ÇIKAN 4 BELİRTEÇ İÇİN DAĞILIM (VİOLİN + BOX + JİTTER)
    # ==========================================================================
    inner_b = gridspec.GridSpecFromSubplotSpec(2, 2, subplot_spec=outer[1], hspace=0.40, wspace=0.28)
    featured_markers = ["AKT_pS473", "AKT_pT308", "S6_pS235S236", "P70S6K1"]

    rng = np.random.default_rng(42)
    color_low = "#D97706"    # Warm amber (GLP1R_Low)
    color_high = "#1F618D"   # Deep steel blue (GLP1R_High)

    for i, marker in enumerate(featured_markers):
        ax = fig.add_subplot(inner_b[i // 2, i % 2])
        stat_row = obese_sum[obese_sum["Marker"] == marker].iloc[0]

        vals_low = pd.to_numeric(obese_df.loc[obese_df["GLP1R_group"] == "GLP1R_Low", marker], errors="coerce").dropna().values
        vals_high = pd.to_numeric(obese_df.loc[obese_df["GLP1R_group"] == "GLP1R_High", marker], errors="coerce").dropna().values

        # Violin plot
        parts = ax.violinplot([vals_low, vals_high], positions=[0, 1], widths=0.62, showmeans=False, showmedians=False, showextrema=False)
        for body, col in zip(parts["bodies"], [color_low, color_high]):
            body.set_facecolor(col)
            body.set_edgecolor(col)
            body.set_alpha(0.22)
            body.set_linewidth(1.0)

        # Jittered individual sample points
        x_low = rng.normal(0.0, 0.065, size=len(vals_low))
        x_high = rng.normal(1.0, 0.065, size=len(vals_high))
        ax.scatter(x_low, vals_low, s=13, color=color_low, alpha=0.48, edgecolors="none", zorder=2)
        ax.scatter(x_high, vals_high, s=13, color=color_high, alpha=0.48, edgecolors="none", zorder=2)

        # Crisp overlay boxplot
        bp = ax.boxplot(
            [vals_low, vals_high],
            positions=[0, 1],
            widths=0.22,
            patch_artist=True,
            showfliers=False,
            zorder=3,
            medianprops={"color": "#0F172A", "linewidth": 2.0},
            whiskerprops={"color": "#334155", "linewidth": 1.1},
            capprops={"color": "#334155", "linewidth": 1.1},
        )
        for patch, col in zip(bp["boxes"], [color_low, color_high]):
            patch.set_facecolor(col)
            patch.set_alpha(0.55)
            patch.set_edgecolor("#0F172A")
            patch.set_linewidth(1.0)

        # Medyan nokta değerlerini altta/yanda temiz göster
        med_low = float(np.median(vals_low))
        med_high = float(np.median(vals_high))

        y_min = min(vals_low.min(), vals_high.min())
        y_max = max(vals_low.max(), vals_high.max())
        y_span = y_max - y_min if y_max > y_min else 1.0

        # Üstte istatistik köprüsü (bracket)
        y_br = y_max + 0.08 * y_span
        y_tip = y_br + 0.03 * y_span
        ax.plot([0, 0, 1, 1], [y_br, y_tip, y_tip, y_br], color="#1E293B", linewidth=1.0)

        d_val = float(stat_row["cohens_d"])
        p_val = float(stat_row["p_value"])
        fdr_val = float(stat_row["fdr_bh"])
        is_fdr_sig = fdr_val < 0.05
        p_str = f"p={p_val:.4f}" if p_val < 0.01 else f"p={p_val:.3f}"
        fdr_str = f"FDR={fdr_val:.3f}*" if is_fdr_sig else f"FDR={fdr_val:.2f}"
        stat_txt = f"d={d_val:+.2f} | {p_str} | {fdr_str}"

        ax.text(
            0.5,
            y_tip + 0.03 * y_span,
            stat_txt,
            ha="center",
            va="bottom",
            fontsize=8.2,
            fontweight="bold" if is_fdr_sig else "normal",
            color="#154360" if is_fdr_sig else "#1E293B",
            bbox=dict(
                boxstyle="round,pad=0.22",
                facecolor="#EBF5FB" if is_fdr_sig else "#F8FAFC",
                edgecolor="#154360" if is_fdr_sig else "#CBD5E1",
                linewidth=0.8,
            ),
        )

        ax.set_ylim(y_min - 0.12 * y_span, y_max + 0.34 * y_span)
        ax.set_xlim(-0.52, 1.52)
        ax.set_xticks([0, 1])
        ax.set_xticklabels(
            [f"GLP1R_Low\n(n={len(vals_low)}, med={med_low:+.2f})", f"GLP1R_High\n(n={len(vals_high)}, med={med_high:+.2f})"],
            fontsize=8.1,
            color="#0F172A",
        )
        ax.set_ylabel("RPPA Protein / Fosfo Düzeyi", fontsize=8.5, color="#334155")
        ax.grid(axis="y", linestyle="--", alpha=0.35, color="#94A3B8")
        ax.set_axisbelow(True)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

        panel_prefix = ["B1.", "B2.", "B3.", "B4."][i]
        title_col = "#154360" if is_fdr_sig else "#0F172A"
        ax.set_title(f"{panel_prefix} {RPPA_PRETTY_LABELS.get(marker, marker)}", fontsize=10.3, fontweight="bold", color=title_col, pad=6)

    # Genel başlık ve alt not
    fig.suptitle(
        "TCGA-UCEC Obez Alt Grubu (Obese_Only, n=163): GLP1R İfadesine Göre AKT / mTORC1 Fosfoprotein Profili",
        fontsize=13.2,
        fontweight="bold",
        color="#0F172A",
        y=0.965,
    )
    fig.text(
        0.5,
        0.015,
        f"GLP1R medyan eşiği = {cutoff:.4f} (tüm eşleşmiş RPPA kohortu, n=209); iki yönlü Mann-Whitney U + 17 belirteç içi BH-FDR. Semboller: * BH-FDR < 0.05, † eğilim p < 0.10.\n"
        "Ana Bulgu: Obez endometrioid tümörlerde GLP1R_High grubu anlamlı derecede DAHA DÜŞÜK AKT fosforilasyonu (AKT_pS473 FDR=0.024, AKT_pT308 FDR=0.027) ve aşağı akış S6/p70S6K1 baskılanması göstermektedir (total AKT değişmemiştir: d=+0.015, p=0.556).",
        ha="center",
        va="bottom",
        fontsize=8.2,
        color="#334155",
        style="italic",
    )

    out_path = PROJECT_DIR / "RPPA_Obese_GLP1R_AKT_Subgroup.png"
    plt.savefig(out_path, dpi=300)
    plt.close(fig)
    print(f"[2/2] Yüksek çözünürlüklü alt-grup figürü kaydedildi -> {out_path.name}")


if __name__ == "__main__":
    main()
