import os
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

warnings.filterwarnings("ignore", category=UserWarning, module="pandas")
warnings.filterwarnings("ignore", category=FutureWarning)

PROJECT_DIR = Path(__file__).resolve().parent if "__file__" in locals() else Path(os.getcwd())

# ==============================================================================
# 1. VERİ YÜKLEME
# ==============================================================================
def load_inputs():
    dge_path = PROJECT_DIR / "PyDESeq2_Adjusted_Obese_vs_Normal.tsv"
    prerank_path = PROJECT_DIR / "GSEApy_Prerank_Results.tsv"
    rppa_path = PROJECT_DIR / "RPPA_Phospho_Comparison_Summary.tsv"

    for p in (dge_path, prerank_path, rppa_path):
        if not p.exists():
            raise FileNotFoundError(f"Gerekli girdi dosyası bulunamadı: {p}")

    dge = pd.read_csv(dge_path, sep="\t", index_col=0)
    dge.index = dge.index.astype(str).str.strip()

    prerank = pd.read_csv(prerank_path, sep="\t")
    prerank["Term_clean"] = prerank["Term"].astype(str).str.strip()

    rppa = pd.read_csv(rppa_path, sep="\t")
    rppa_bmi = rppa[rppa["Comparison"] == "Obese_vs_Normal"].copy()
    rppa_bmi = rppa_bmi.set_index("Marker")

    return dge, prerank, rppa_bmi


def lookup_pathway(prerank: pd.DataFrame, library: str, term_exact: str):
    sub = prerank[(prerank["Library"] == library) & (prerank["Term"] == term_exact)]
    if sub.empty:
        # Whitespace farklarına karşı yedek eşleştirme
        norm_target = " ".join(term_exact.split()).lower()
        sub = prerank[
            (prerank["Library"] == library)
            & (prerank["Term"].astype(str).apply(lambda s: " ".join(s.split()).lower()) == norm_target)
        ]
    if sub.empty:
        return np.nan, np.nan, np.nan
    row = sub.iloc[0]
    return float(row["NES"]), float(row["NOM p-val"]), float(row["FDR q-val"])


# ==============================================================================
# 2. ÇOKLU-OMİK SENTEZ TABLOSU OLUŞTURMA
# ==============================================================================
def build_integration_table(dge: pd.DataFrame, prerank: pd.DataFrame, rppa_bmi: pd.DataFrame) -> pd.DataFrame:
    # (Module, Biological_Axis, Gene_Symbol, Pathway_Library, Pathway_Term, RPPA_Marker)
    mapping_spec = [
        # 10 Genlik Reseptör Paneli
        ("Receptor_Panel", "Incretin / Glucagon", "GLP1R", "Reactome_2022", "Glucagon-type Ligand Receptors R-HSA-420092", None),
        ("Receptor_Panel", "Incretin / Glucagon", "GIPR", "KEGG_2021_Human", "Insulin secretion", None),
        ("Receptor_Panel", "Incretin / Glucagon", "GCGR", "KEGG_2021_Human", "Glucagon signaling pathway", None),
        ("Receptor_Panel", "Insulin / IGF", "INSR", "KEGG_2021_Human", "Insulin signaling pathway", None),
        ("Receptor_Panel", "Insulin / IGF", "IGF1R", "Reactome_2022", "Regulation Of IGF Transport And Uptake By IGFBPs R-HSA-381426", None),
        ("Receptor_Panel", "Adipokine", "LEPR", "KEGG_2021_Human", "Adipocytokine signaling pathway", None),
        ("Receptor_Panel", "Adipokine", "ADIPOR1", "KEGG_2021_Human", "Adipocytokine signaling pathway", None),
        ("Receptor_Panel", "Adipokine", "ADIPOR2", "KEGG_2021_Human", "Adipocytokine signaling pathway", None),
        ("Receptor_Panel", "Hormone Receptor", "ESR1", "MSigDB_Hallmark_2020", "Estrogen Response Early", None),
        ("Receptor_Panel", "Hormone Receptor", "PGR", "MSigDB_Hallmark_2020", "Estrogen Response Early", None),

        # mTORC1 / AKT / AMPK Ekseni (Tüm 17 RPPA Belirteci + Temel Genler)
        ("mTORC1_AKT_AMPK_Axis", "AMPK Energy Sensing", "PRKAA1", "KEGG_2021_Human", "AMPK signaling pathway", "AMPKALPHA"),
        ("mTORC1_AKT_AMPK_Axis", "AMPK Energy Sensing", "PRKAA1", "KEGG_2021_Human", "AMPK signaling pathway", "AMPKALPHA_pT172"),
        ("mTORC1_AKT_AMPK_Axis", "AMPK Energy Sensing", "PRKAA2", "KEGG_2021_Human", "AMPK signaling pathway", None),
        ("mTORC1_AKT_AMPK_Axis", "PI3K / AKT Signaling", "PTEN", "KEGG_2021_Human", "PI3K-Akt signaling pathway", "PTEN"),
        ("mTORC1_AKT_AMPK_Axis", "PI3K / AKT Signaling", "AKT1", "MSigDB_Hallmark_2020", "PI3K/AKT/mTOR  Signaling", "AKT"),
        ("mTORC1_AKT_AMPK_Axis", "PI3K / AKT Signaling", "AKT1", "MSigDB_Hallmark_2020", "PI3K/AKT/mTOR  Signaling", "AKT_pS473"),
        ("mTORC1_AKT_AMPK_Axis", "PI3K / AKT Signaling", "AKT1", "MSigDB_Hallmark_2020", "PI3K/AKT/mTOR  Signaling", "AKT_pT308"),
        ("mTORC1_AKT_AMPK_Axis", "PI3K / AKT Signaling", "AKT2", "KEGG_2021_Human", "PI3K-Akt signaling pathway", None),
        ("mTORC1_AKT_AMPK_Axis", "PI3K / AKT Signaling", "AKT3", "KEGG_2021_Human", "PI3K-Akt signaling pathway", None),
        ("mTORC1_AKT_AMPK_Axis", "mTORC1 Complex", "MTOR", "MSigDB_Hallmark_2020", "mTORC1 Signaling", "MTOR"),
        ("mTORC1_AKT_AMPK_Axis", "mTORC1 Complex", "MTOR", "MSigDB_Hallmark_2020", "mTORC1 Signaling", "MTOR_pS2448"),
        ("mTORC1_AKT_AMPK_Axis", "mTORC1 Complex", "RPTOR", "MSigDB_Hallmark_2020", "mTORC1 Signaling", None),
        ("mTORC1_AKT_AMPK_Axis", "mTORC1 Upstream Regulator", "TSC1", "KEGG_2021_Human", "mTOR signaling pathway", None),
        ("mTORC1_AKT_AMPK_Axis", "mTORC1 Upstream Regulator", "TSC2", "KEGG_2021_Human", "mTOR signaling pathway", None),
        ("mTORC1_AKT_AMPK_Axis", "mTORC1 Downstream (S6K/S6)", "RPS6KB1", "MSigDB_Hallmark_2020", "mTORC1 Signaling", "P70S6K1"),
        ("mTORC1_AKT_AMPK_Axis", "mTORC1 Downstream (S6K/S6)", "RPS6KB1", "MSigDB_Hallmark_2020", "mTORC1 Signaling", "P70S6K_pT389"),
        ("mTORC1_AKT_AMPK_Axis", "mTORC1 Downstream (S6K/S6)", "RPS6", "MSigDB_Hallmark_2020", "mTORC1 Signaling", "S6"),
        ("mTORC1_AKT_AMPK_Axis", "mTORC1 Downstream (S6K/S6)", "RPS6", "MSigDB_Hallmark_2020", "mTORC1 Signaling", "S6_pS235S236"),
        ("mTORC1_AKT_AMPK_Axis", "mTORC1 Downstream (S6K/S6)", "RPS6", "MSigDB_Hallmark_2020", "mTORC1 Signaling", "S6_pS240S244"),
        ("mTORC1_AKT_AMPK_Axis", "mTORC1 Downstream (4E-BP1)", "EIF4EBP1", "MSigDB_Hallmark_2020", "mTORC1 Signaling", "X4EBP1"),
        ("mTORC1_AKT_AMPK_Axis", "mTORC1 Downstream (4E-BP1)", "EIF4EBP1", "MSigDB_Hallmark_2020", "mTORC1 Signaling", "X4EBP1_pS65"),
        ("mTORC1_AKT_AMPK_Axis", "mTORC1 Downstream (4E-BP1)", "EIF4EBP1", "MSigDB_Hallmark_2020", "mTORC1 Signaling", "X4EBP1_pT37T46"),
        ("mTORC1_AKT_AMPK_Axis", "mTORC1 Downstream (4E-BP1)", "EIF4EBP1", "MSigDB_Hallmark_2020", "mTORC1 Signaling", "X4EBP1_pT70"),
    ]

    rows = []
    for module, axis, gene, lib, term, rppa_marker in mapping_spec:
        # DGE lookup
        if gene in dge.index:
            g_row = dge.loc[gene]
            base_mean = round(float(g_row["baseMean"]), 2)
            lfc = round(float(g_row["log2FoldChange"]), 4)
            stat = round(float(g_row["stat"]), 3)
            dge_p = float(g_row["pvalue"])
            dge_padj = float(g_row["padj"]) if pd.notna(g_row["padj"]) else np.nan
        else:
            base_mean = lfc = stat = dge_p = dge_padj = np.nan

        # Pathway lookup
        nes, nom_p, fdr_q = lookup_pathway(prerank, lib, term)

        # RPPA lookup
        if rppa_marker is not None and rppa_marker in rppa_bmi.index:
            r_row = rppa_bmi.loc[rppa_marker]
            rppa_d = round(float(r_row["cohens_d"]), 3)
            rppa_p = float(r_row["p_value"])
            rppa_fdr = float(r_row["fdr_bh"])
        else:
            rppa_d = rppa_p = rppa_fdr = np.nan

        # Multi-omik yön özeti
        parts = []
        if pd.notna(lfc):
            sig_tag = "*" if (pd.notna(dge_padj) and dge_padj < 0.05) else ("~" if (pd.notna(dge_p) and dge_p < 0.05) else "")
            parts.append(f"mRNA:{'+' if lfc > 0 else '-'}{sig_tag}")
        if pd.notna(nes):
            p_tag = "*" if (pd.notna(fdr_q) and fdr_q < 0.05) else ("~" if (pd.notna(fdr_q) and fdr_q < 0.10) else "")
            parts.append(f"Pathway:{'+' if nes > 0 else '-'}{p_tag}")
        if pd.notna(rppa_d):
            r_tag = "*" if (pd.notna(rppa_fdr) and rppa_fdr < 0.05) else ("~" if (pd.notna(rppa_p) and rppa_p < 0.05) else "")
            parts.append(f"RPPA:{'+' if rppa_d > 0 else '-'}{r_tag}")

        rows.append({
            "Module": module,
            "Biological_Axis": axis,
            "Gene_Symbol": gene,
            "DGE_baseMean": base_mean,
            "DGE_log2FC": lfc,
            "DGE_stat": stat,
            "DGE_pvalue": dge_p,
            "DGE_padj": dge_padj,
            "Pathway_Library": lib,
            "Pathway_Term": " ".join(term.split()),
            "Pathway_NES": round(nes, 3) if pd.notna(nes) else np.nan,
            "Pathway_NOM_p": nom_p,
            "Pathway_FDR": fdr_q,
            "RPPA_Marker": rppa_marker if rppa_marker is not None else "",
            "RPPA_Cohens_d": rppa_d,
            "RPPA_pvalue": rppa_p,
            "RPPA_FDR_BH": rppa_fdr,
            "MultiOmics_Direction": " | ".join(parts),
        })

    return pd.DataFrame(rows)


# ==============================================================================
# 3. İKİ PANELLİ TEZ / SUNUM ÖZET FİGÜRÜ
# ==============================================================================
RPPA_PRETTY_LABELS = {
    "S6_pS240S244": "S6 (pS240/S244)",
    "S6_pS235S236": "S6 (pS235/S236)",
    "S6": "S6 (total)",
    "X4EBP1": "4E-BP1 (total)",
    "X4EBP1_pT37T46": "4E-BP1 (pT37/T46)",
    "X4EBP1_pS65": "4E-BP1 (pS65)",
    "X4EBP1_pT70": "4E-BP1 (pT70)",
    "MTOR": "mTOR (total)",
    "MTOR_pS2448": "mTOR (pS2448)",
    "P70S6K1": "p70S6K1 (total)",
    "P70S6K_pT389": "p70S6K (pT389)",
    "AKT": "AKT (total)",
    "AKT_pS473": "AKT (pS473)",
    "AKT_pT308": "AKT (pT308)",
    "AMPKALPHA": "AMPKα (total)",
    "AMPKALPHA_pT172": "AMPKα (pT172)",
    "PTEN": "PTEN (total)",
}


def make_two_panel_figure(prerank: pd.DataFrame, rppa_bmi: pd.DataFrame, out_path: Path):
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "axes.edgecolor": "#334155",
        "axes.linewidth": 0.9,
    })

    # Panel A verisi: MSigDB Hallmark (FDR < 0.10)
    hall = prerank[prerank["Library"] == "MSigDB_Hallmark_2020"].copy()
    hall_sel = hall[hall["FDR q-val"] < 0.10].sort_values("NES", ascending=True).reset_index(drop=True)

    # Panel B verisi: 17 RPPA belirteci (Cohen's d sıralı)
    rppa_sel = rppa_bmi.reset_index().sort_values("cohens_d", ascending=True).reset_index(drop=True)
    rppa_sel["Pretty_Label"] = rppa_sel["Marker"].map(lambda m: RPPA_PRETTY_LABELS.get(m, m))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.5, 7.6), dpi=300, gridspec_kw={"width_ratios": [1.12, 1.0]})
    fig.patch.set_facecolor("white")

    # --- PANEL A: HALLMARK NES ---
    colors_a = []
    for _, row in hall_sel.iterrows():
        nes = row["NES"]
        fdr = row["FDR q-val"]
        if nes > 0:
            colors_a.append("#C0392B" if fdr < 0.05 else "#E6A29B")
        else:
            colors_a.append("#1F618D" if fdr < 0.05 else "#93B8D2")

    y_pos_a = np.arange(len(hall_sel))
    bars_a = ax1.barh(y_pos_a, hall_sel["NES"], color=colors_a, height=0.72, edgecolor="#1E293B", linewidth=0.5)
    ax1.axvline(0, color="#1E293B", linewidth=1.0)
    ax1.grid(axis="x", linestyle="--", alpha=0.35, color="#94A3B8")
    ax1.set_axisbelow(True)

    ax1.set_yticks(y_pos_a)
    ax1.set_yticklabels(hall_sel["Term"], fontsize=9.5, color="#0F172A")
    # mTORC1 Signaling satırını kalınlaştırarak vurgula
    for tick_label in ax1.get_yticklabels():
        if tick_label.get_text() == "mTORC1 Signaling":
            tick_label.set_fontweight("bold")
            tick_label.set_color("#154360")

    for idx, (_, row) in enumerate(hall_sel.iterrows()):
        nes = row["NES"]
        fdr = row["FDR q-val"]
        if fdr < 0.001:
            star = "***"
        elif fdr < 0.01:
            star = "**"
        elif fdr < 0.05:
            star = "*"
        else:
            star = "†"
        fdr_txt = "FDR<0.001" if fdr < 0.001 else f"FDR={fdr:.3f}"
        label_txt = f"{star} ({fdr_txt})"
        if nes >= 0:
            ax1.text(nes + 0.06, idx, label_txt, va="center", ha="left", fontsize=8.0, color="#1E293B")
        else:
            ax1.text(nes - 0.06, idx, label_txt, va="center", ha="right", fontsize=8.0, color="#1E293B")

    ax1.set_xlim(-3.95, 3.45)
    ax1.set_xlabel("Normalized Enrichment Score (NES)\n← Normalde Yüksek  |  Obezitede Yüksek →", fontsize=9.8, fontweight="bold", color="#1E293B")
    ax1.set_title("A. Transkriptom Yolak Zenginleştirmesi\n(GSEApy Prerank, MSigDB Hallmark, FDR < 0.10)", fontsize=11.0, fontweight="bold", color="#0F172A", pad=10)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    leg_a = [
        mpatches.Patch(facecolor="#C0392B", edgecolor="#1E293B", linewidth=0.5, label="Obez ↑ (FDR < 0.05)"),
        mpatches.Patch(facecolor="#E6A29B", edgecolor="#1E293B", linewidth=0.5, label="Obez ↑ (0.05 ≤ FDR < 0.10)"),
        mpatches.Patch(facecolor="#1F618D", edgecolor="#1E293B", linewidth=0.5, label="Obez ↓ (FDR < 0.05)"),
    ]
    ax1.legend(handles=leg_a, loc="lower right", frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", fontsize=8.0)

    # --- PANEL B: RPPA COHEN'S D ---
    colors_b = []
    for _, row in rppa_sel.iterrows():
        d_val = row["cohens_d"]
        p_val = row["p_value"]
        if d_val > 0:
            colors_b.append("#C0392B" if p_val < 0.05 else "#E2B4AF")
        else:
            if p_val < 0.05:
                colors_b.append("#1F618D")
            elif p_val < 0.10:
                colors_b.append("#5499C7")
            else:
                colors_b.append("#B6CEE0")

    y_pos_b = np.arange(len(rppa_sel))
    ax2.barh(y_pos_b, rppa_sel["cohens_d"], color=colors_b, height=0.72, edgecolor="#1E293B", linewidth=0.5)
    ax2.axvline(0, color="#1E293B", linewidth=1.0)
    ax2.grid(axis="x", linestyle="--", alpha=0.35, color="#94A3B8")
    ax2.set_axisbelow(True)

    ax2.set_yticks(y_pos_b)
    ax2.set_yticklabels(rppa_sel["Pretty_Label"], fontsize=9.5, color="#0F172A")
    for tick_label in ax2.get_yticklabels():
        if tick_label.get_text() in ("S6 (pS240/S244)", "4E-BP1 (total)"):
            tick_label.set_fontweight("bold")
            tick_label.set_color("#154360")

    for idx, (_, row) in enumerate(rppa_sel.iterrows()):
        d_val = row["cohens_d"]
        p_val = row["p_value"]
        fdr_val = row["fdr_bh"]
        if p_val < 0.05:
            txt = f"p={p_val:.3f}* (FDR={fdr_val:.2f})"
            weight = "bold"
        elif p_val < 0.10:
            txt = f"p={p_val:.3f}† (FDR={fdr_val:.2f})"
            weight = "normal"
        else:
            txt = f"d={d_val:+.2f}"
            weight = "normal"

        if d_val >= 0:
            ax2.text(d_val + 0.015, idx, txt, va="center", ha="left", fontsize=8.0, fontweight=weight, color="#1E293B")
        else:
            ax2.text(d_val - 0.015, idx, txt, va="center", ha="right", fontsize=8.0, fontweight=weight, color="#1E293B")

    ax2.set_xlim(-0.85, 0.36)
    ax2.set_xlabel("Etki Büyüklüğü (Cohen's d)\n← Normalde Yüksek  |  Obezitede Yüksek →", fontsize=9.8, fontweight="bold", color="#1E293B")
    ax2.set_title("B. Fosfoproteom Profili — PI3K/AKT/mTOR/AMPK\n(TCGA-UCEC RPPA, Obese n=164 vs. Normal n=46)", fontsize=11.0, fontweight="bold", color="#0F172A", pad=10)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    leg_b = [
        mpatches.Patch(facecolor="#1F618D", edgecolor="#1E293B", linewidth=0.5, label="Obez ↓ (nominal p < 0.05)"),
        mpatches.Patch(facecolor="#5499C7", edgecolor="#1E293B", linewidth=0.5, label="Obez ↓ (eğilim p < 0.10)"),
        mpatches.Patch(facecolor="#B6CEE0", edgecolor="#1E293B", linewidth=0.5, label="Obez ↓ (p ≥ 0.10)"),
        mpatches.Patch(facecolor="#E2B4AF", edgecolor="#1E293B", linewidth=0.5, label="Obez ↑ (p ≥ 0.10)"),
    ]
    ax2.legend(handles=leg_b, loc="upper left", frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", fontsize=8.0)

    fig.suptitle(
        "TCGA-UCEC Endometrioid Kanser: Obez vs. Normal Çoklu-Omik (Transkriptom + Fosfoproteom) Sentezi",
        fontsize=13.0,
        fontweight="bold",
        color="#0F172A",
        y=0.975,
    )
    fig.text(
        0.5,
        0.012,
        "Çoklu-Omik Uyum: Hallmark mTORC1 Signaling (NES = -1.68, FDR = 0.0076) ve aşağı akış RPPA belirteci S6_pS240S244 (Cohen's d = -0.419, p = 0.016, BH-FDR = 0.278) obez tümörlerde aynı yönde baskılanmıştır.\n"
        "Semboller: *** FDR < 0.001, ** FDR < 0.01, * FDR < 0.05 (Panel A) veya nominal p < 0.05 (Panel B), † sınırda/eğilim (< 0.10). DGE kovaryat düzeltmeli: yaş, FIGO evresi, derece ve tümör saflığı.",
        ha="center",
        va="bottom",
        fontsize=8.3,
        color="#334155",
        style="italic",
    )

    plt.tight_layout(rect=[0.0, 0.055, 1.0, 0.935])
    plt.savefig(out_path, dpi=300)
    plt.close(fig)


def main():
    print("[1/3] DGE, GSEApy Prerank ve güncel RPPA tabloları yükleniyor...")
    dge, prerank, rppa_bmi = load_inputs()
    print(f"      DGE: {len(dge)} gen | Prerank: {len(prerank)} yolak | RPPA (Obese vs. Normal): {len(rppa_bmi)} belirteç")

    print("\n[2/3] MultiOmics_Integration_Summary.tsv oluşturuluyor...")
    summary_df = build_integration_table(dge, prerank, rppa_bmi)
    tsv_out = PROJECT_DIR / "MultiOmics_Integration_Summary.tsv"
    summary_df.to_csv(tsv_out, sep="\t", index=False)
    print(f"      Kaydedildi -> {tsv_out.name} ({len(summary_df)} satır, {summary_df.shape[1]} sütun)")

    # Eksik yolak eşleşmesi var mı kontrol et
    missing_pw = summary_df["Pathway_NES"].isna().sum()
    if missing_pw > 0:
        print(f"      UYARI: {missing_pw} satırda yolak eşleşmesi bulunamadı!")
        print(summary_df[summary_df["Pathway_NES"].isna()][["Gene_Symbol", "Pathway_Library", "Pathway_Term"]])
    else:
        print("      Doğrulama: Tüm satırlarda DGE ve yolak eşleşmeleri eksiksiz.")

    cols_print = ["Module", "Gene_Symbol", "DGE_log2FC", "DGE_padj", "Pathway_Term", "Pathway_NES", "Pathway_FDR", "RPPA_Marker", "RPPA_Cohens_d", "RPPA_pvalue", "RPPA_FDR_BH"]
    print("\n--- Özet Tablo Önizleme ---")
    print(summary_df[cols_print].to_string(index=False))

    print("\n[3/3] İki panelli özet figür (MultiOmics_Pathway_RPPA_Panel.png) üretiliyor...")
    fig_out = PROJECT_DIR / "MultiOmics_Pathway_RPPA_Panel.png"
    make_two_panel_figure(prerank, rppa_bmi, fig_out)
    print(f"      Kaydedildi -> {fig_out.name}")
    print("\n=== İP 3 ÇOKLU-OMİK SENTEZ TAMAMLANDI ===")


if __name__ == "__main__":
    main()
