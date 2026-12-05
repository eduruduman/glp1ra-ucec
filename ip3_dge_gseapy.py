import os
import warnings
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

warnings.filterwarnings("ignore", category=UserWarning, module="pandas")
warnings.filterwarnings("ignore", category=FutureWarning)

from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
import gseapy as gp

PROJECT_DIR = Path(__file__).resolve().parent if "__file__" in locals() else Path(os.getcwd())

# ==============================================================================
# 1. METADATA VE HAM STAR-COUNTS VERİSİNİ YÜKLEME & EŞLEŞTİRME
# ==============================================================================
print("[1/4] Master_DGE_Metadata_282 ve STAR-Counts matrisi yükleniyor...")
meta = pd.read_csv(PROJECT_DIR / "Master_DGE_Metadata_282.tsv", sep="\t")
meta["sampleID_15"] = meta["sampleID"].astype(str).str[:15]
meta = meta.drop_duplicates(subset=["sampleID_15"]).set_index("sampleID_15")

probe_file = PROJECT_DIR / "gencode.v36.annotation.gtf.gene.probemap"
if not probe_file.exists():
    probe_file = PROJECT_DIR / "gencode.v36.probemap.tsv"

probemap = pd.read_csv(probe_file, sep="\t").set_index("id")["gene"].to_dict()

counts_df = pd.read_csv(PROJECT_DIR / "TCGA-UCEC.star_counts.tsv.gz", sep="\t", index_col=0)
counts_df.columns = [str(c)[:15] for c in counts_df.columns]
counts_df = counts_df.loc[:, ~counts_df.columns.duplicated()]

# Ortak hastaları bul
common_samples = [s for s in meta.index if s in counts_df.columns]
meta = meta.loc[common_samples].copy()
counts_sub = counts_df[common_samples].copy()

# Ensembl ID -> Gene Symbol eşleştirme ve tekrarlayan genleri toplama
counts_sub["gene_symbol"] = counts_sub.index.map(probemap)
counts_sub = counts_sub.dropna(subset=["gene_symbol"])

# Sayımlar log2(count + 1) veya ham tamsayı olabilir; tamsayıya çevirip en yüksek kütüphane/gen varyansını tutalım
num_cols = common_samples
counts_sub[num_cols] = counts_sub[num_cols].apply(pd.to_numeric, errors="coerce").fillna(0)

# Eğer değerler log2 dönüşümlü görünüyorsa (maksimum < 30 ise) ters dönüşüm yapalım
if counts_sub[num_cols].values.max() < 30:
    print("      Uyari: Sayimlar log2 olceginde gorunuyor, ham sayima cevrilerek tam sayiya yuvarlaniyor...")
    counts_sub[num_cols] = np.round((2 ** counts_sub[num_cols]) - 1).clip(lower=0)
else:
    counts_sub[num_cols] = np.round(counts_sub[num_cols]).clip(lower=0)

gene_counts = counts_sub.groupby("gene_symbol")[num_cols].sum().astype(int)

# Düşük ifadeli genleri filtrele (en az 20 örnekte >= 10 okuma)
keep_genes = (gene_counts >= 10).sum(axis=1) >= 20
gene_counts = gene_counts.loc[keep_genes]

# PyDESeq2 (samples x genes) formatına çevir
counts_for_deseq = gene_counts.T
print(f"      Analize giren örnek: {counts_for_deseq.shape[0]} | Filtrelenmiş gen: {counts_for_deseq.shape[1]}")

# ==============================================================================
# 2. KOVARYAT DÜZELTMELİ PyDESeq2 ÇALIŞTIRMA
# ==============================================================================
print("[2/4] PyDESeq2 modeli (age + figo_stage + tumor_grade_num + tumor_purity + bmi_group) çalıştırılıyor...")
meta["bmi_group"] = pd.Categorical(meta["bmi_group"], categories=["Normal", "Obese"])
meta["figo_stage"] = pd.Categorical(meta["figo_stage"])
meta["age_z"] = (meta["age"] - meta["age"].mean()) / (meta["age"].std() + 1e-8)
meta["purity_z"] = (meta["tumor_purity"] - meta["tumor_purity"].mean()) / (meta["tumor_purity"].std() + 1e-8)

design_formula = "~ age_z + purity_z + tumor_grade_num + figo_stage + bmi_group"

dds = DeseqDataSet(
    counts=counts_for_deseq,
    metadata=meta,
    design="~ age_z + purity_z + tumor_grade_num + figo_stage + bmi_group",
    n_cpus=4
)
dds.deseq2()

stat_res = DeseqStats(dds, contrast=["bmi_group", "Obese", "Normal"], n_cpus=4)
stat_res.summary()

res_df = stat_res.results_df.sort_values("padj")
res_df.to_csv(PROJECT_DIR / "PyDESeq2_Adjusted_Obese_vs_Normal.tsv", sep="\t")

sig_up = res_df[(res_df["padj"] < 0.05) & (res_df["log2FoldChange"] >= 0.58)]
sig_down = res_df[(res_df["padj"] < 0.05) & (res_df["log2FoldChange"] <= -0.58)]
print(f"      Anlamlı gen (padj < 0.05 & |log2FC| >= 0.58): Toplam {len(sig_up) + len(sig_down)} (Artan: {len(sig_up)}, Azalan: {len(sig_down)})")

# ==============================================================================
# 3. VOLCANO PLOT ÇİZİMİ
# ==============================================================================
print("[3/4] Volcano Plot oluşturuluyor...")
plot_df = res_df.dropna(subset=["log2FoldChange", "padj"]).copy()
plot_df["neg_log10_padj"] = -np.log10(plot_df["padj"].clip(lower=1e-300))

cond_up = (plot_df["padj"] < 0.05) & (plot_df["log2FoldChange"] >= 0.58)
cond_down = (plot_df["padj"] < 0.05) & (plot_df["log2FoldChange"] <= -0.58)
plot_df["Durum"] = np.where(cond_up, "Obezitede Artan (Up)",
                   np.where(cond_down, "Obezitede Azalan (Down)", "Anlamsız / Eşik Altı"))

plt.figure(figsize=(9, 6), dpi=300)
sns.scatterplot(
    data=plot_df, x="log2FoldChange", y="neg_log10_padj",
    hue="Durum", palette={"Obezitede Artan (Up)": "#DC2626", "Obezitede Azalan (Down)": "#2563EB", "Anlamsız / Eşik Altı": "#CBD5E1"},
    alpha=0.75, s=18, edgecolor=None
)
plt.axhline(-np.log10(0.05), color="#475569", linestyle="--", linewidth=1)
plt.axvline(0.58, color="#475569", linestyle=":", linewidth=1)
plt.axvline(-0.58, color="#475569", linestyle=":", linewidth=1)

# İlk 8 anlamlı geni etiketle
top_genes = plot_df[cond_up | cond_down].head(8)
for gene, row in top_genes.iterrows():
    plt.text(row["log2FoldChange"], row["neg_log10_padj"], str(gene), fontsize=8, fontweight="bold")

plt.title("TCGA-UCEC Saf Endometrioid (n=282): Obez vs. Normal Volcano Plot\n(Yaş, Evre, Derece ve Tümör Saflığı Düzeltmeli PyDESeq2)", fontsize=11, fontweight="bold")
plt.xlabel("log2 Kat Değişimi (Obese / Normal)", fontsize=10)
plt.ylabel("-log10(Düzeltilmiş p-değeri / padj)", fontsize=10)
plt.tight_layout()
plt.savefig(PROJECT_DIR / "Volcano_Plot_Adjusted_Obese_vs_Normal.png", dpi=300)
plt.close()

# ==============================================================================
# 4. GSEApy YOLAK ZENGİNLEŞTİRMESİ (KEGG, REACTOME, HALLMARK)
# ==============================================================================
print("[4/4] GSEApy (KEGG, Reactome, MSigDB Hallmark) yolak zenginleştirmesi çalıştırılıyor...")
deg_list = list(plot_df[cond_up | cond_down].index)
if len(deg_list) < 10:
    # Anlamlı gen azsa en düşük nominal p-değerine sahip ilk 250 geni al
    deg_list = list(plot_df.sort_values("pvalue").head(250).index)

gene_sets_to_run = [
    "KEGG_2021_Human",
    "Reactome_2022",
    "MSigDB_Hallmark_2020"
]

all_enrich = []
for gs in gene_sets_to_run:
    try:
        enr = gp.enrichr(
            gene_list=deg_list,
            gene_sets=gs,
            organism="human",
            outdir=str(PROJECT_DIR / f"gseapy_{gs}"),
            no_plot=True
        )
        if enr.res2d is not None and not enr.res2d.empty:
            df_enr = enr.res2d.copy()
            df_enr["Library"] = gs
            all_enrich.append(df_enr)
            print(f"      {gs}: {len(df_enr)} yolak tarandı, en iyi yolak -> {df_enr.iloc[0]['Term']} (p_adj={df_enr.iloc[0]['Adjusted P-value']:.4g})")
    except Exception as e:
        print(f"      {gs} çalıştırılırken uyarı: {e}")

if all_enrich:
    combined_enr = pd.concat(all_enrich, ignore_index=True).sort_values("Adjusted P-value")
    combined_enr.to_csv(PROJECT_DIR / "GSEApy_Pathway_Enrichment_All.tsv", sep="\t", index=False)
    print("\nİlk 10 zenginleşen yolak kaydedildi -> GSEApy_Pathway_Enrichment_All.tsv")
    print(combined_enr[["Library", "Term", "Overlap", "P-value", "Adjusted P-value"]].head(10).to_string(index=False))

print("\n=== İP 3 DGE & YOLAK ANALİZİ TAMAMLANDI ===")