import os
import urllib.request
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

# PyDESeq2 ve GSEApy kütüphaneleri
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
import gseapy as gp

PROJECT_DIR = Path(__file__).resolve().parent if "__file__" in locals() else Path(os.getcwd())

# ==============================================================================
# ADIM 1: PYCHARM'DA OLUŞTURDUĞUNUZ TEMİZ KOHORTU OKUMA
# ==============================================================================
cohort_path = PROJECT_DIR / "clean_cohort_pycharm.tsv"
clin_df = pd.read_csv(cohort_path, sep="\t")
clin_df = clin_df.drop_duplicates(subset=["sampleID"]).set_index("sampleID")
print(f"[1/5] Temiz kohort yüklendi: {len(clin_df)} hasta ({clin_df['bmi_group'].value_counts().to_dict()})")

# ==============================================================================
# ADIM 2: TCGA-UCEC RNA-SEQ VERİSİNİ OTOMATİK İNDİRME VE FİLTRELEME
# ==============================================================================
# UCSC Xena GDC Hub üzerindeki resmi TCGA-UCEC STAR-Counts ve Gene Map dosyaları
counts_url = "https://gdc-hub.s3.us-east-1.amazonaws.com/download/TCGA-UCEC.star_counts.tsv.gz"
tpm_url = "https://gdc-hub.s3.us-east-1.amazonaws.com/download/TCGA-UCEC.star_tpm.tsv.gz"
probe_url = "https://gdc-hub.s3.us-east-1.amazonaws.com/download/gencode.v36.annotation.gtf.gene.probemap"

counts_file = PROJECT_DIR / "TCGA-UCEC.star_counts.tsv.gz"
tpm_file = PROJECT_DIR / "TCGA-UCEC.star_tpm.tsv.gz"
probe_file = PROJECT_DIR / "gencode.v36.probemap.tsv"

if not probe_file.exists():
    print("[2/5] Gen isim haritası (Ensembl -> Gene Symbol) indiriliyor...")
    urllib.request.urlretrieve(probe_url, probe_file)

if not tpm_file.exists():
    print("[2/5] TCGA-UCEC STAR-TPM matrisi indiriliyor (~45 MB, birkaç dakika sürebilir)...")
    urllib.request.urlretrieve(tpm_url, tpm_file)

if not counts_file.exists():
    print("[2/5] TCGA-UCEC STAR-Counts matrisi indiriliyor (~35 MB)...")
    urllib.request.urlretrieve(counts_url, counts_file)

# Ensembl ID (ENSG...) -> Gen Sembolü (GLP1R, AKT1 vb.) sözlüğü
probemap = pd.read_csv(probe_file, sep="\t").set_index("id")["gene"].to_dict()

# ==============================================================================
# ADIM 3: RESEPTÖR MANZARASI (GLP1R, INSR, IGF1R, ESR1, PIK3CA, AKT1, PTEN)
# ==============================================================================
print("[3/5] STAR-TPM matrisi okunuyor ve Reseptör Manzarası çıkarılıyor...")
tpm_log2 = pd.read_csv(tpm_file, sep="\t", index_col=0)
tpm_log2.columns = [c[:15] for c in tpm_log2.columns]
tpm_log2 = tpm_log2.loc[:, ~tpm_log2.columns.duplicated()]

common_samples = [s for s in clin_df.index if s in tpm_log2.columns]
tpm_sub = tpm_log2[common_samples].copy()
clin_matched = clin_df.loc[common_samples].copy()

tpm_sub["gene_symbol"] = tpm_sub.index.map(probemap)
tpm_sub = tpm_sub.dropna(subset=["gene_symbol"]).drop_duplicates(subset=["gene_symbol"]).set_index("gene_symbol")

target_genes = [g for g in ["GLP1R", "GIPR", "GCGR", "INSR", "IGF1R", "LEPR", "ESR1", "PGR", "PIK3CA", "AKT1", "MTOR", "PTEN"] if g in tpm_sub.index]
receptor_df = tpm_sub.loc[target_genes].T
receptor_df["BMI_Group"] = clin_matched["bmi_group"]
receptor_df.to_csv(PROJECT_DIR / "Receptor_Landscape_TPM_Log2.tsv", sep="\t")
print(f"      Reseptör Manzarası tablosu kaydedildi ({len(common_samples)} hasta).")

# Reseptör Manzarası Kutu Grafiğini (Boxplot) Çiz ve Kaydet
plt.figure(figsize=(12, 6), dpi=300)
melted_rec = receptor_df.melt(id_vars="BMI_Group", value_vars=target_genes, var_name="Gene", value_name="Log2_TPM")
sns.boxplot(data=melted_rec, x="Gene", y="Log2_TPM", hue="BMI_Group", palette={"Normal": "#10B981", "Obese": "#EF4444"}, showfliers=False)
plt.axhline(1.0, color="gray", linestyle="--", linewidth=1, label="TPM = 1 eşiği [log2(TPM+1) = 1]")
plt.title("TCGA-UCEC Saf Endometrioid Kohortta (n=282) Reseptör ve PI3K/AKT Manzarası", fontweight="bold")
plt.ylabel("Ekspresyon Düzeyi [log2(TPM + 1)]")
plt.xlabel("Hedef Reseptörler ve PI3K/AKT/mTOR Yolağı Genleri")
plt.legend(title="BMI Grubu", loc="upper left")
plt.tight_layout()
plt.savefig(PROJECT_DIR / "Receptor_Landscape_Boxplot.png", dpi=300)
plt.close()
print("      Grafik kaydedildi: Receptor_Landscape_Boxplot.png")

# ==============================================================================
# ADIM 4: PYDESEQ2 İLE DİFERANSİYEL GEN İFADESİ (DGE)
# ==============================================================================
print("[4/5] PyDESeq2 ile Obez vs Normal Diferansiyel Gen İfadesi (DGE) çalıştırılıyor...")
counts_log2 = pd.read_csv(counts_file, sep="\t", index_col=0)
counts_log2.columns = [c[:15] for c in counts_log2.columns]
counts_log2 = counts_log2.loc[:, ~counts_log2.columns.duplicated()]

# Ortak hastaları seç
common_samples_counts = [s for s in common_samples if s in counts_log2.columns]
counts_log2 = counts_log2[common_samples_counts].copy()
clin_dge = clin_matched.loc[common_samples_counts, ["bmi_group"]].copy()

counts_log2["gene_symbol"] = counts_log2.index.map(probemap)
counts_log2 = counts_log2.dropna(subset=["gene_symbol"]).drop_duplicates(subset=["gene_symbol"]).set_index("gene_symbol")

# Xena log2(count + 1) verisini tam sayı (integer) okuma sayısına geri çevir
raw_counts = np.round((2 ** counts_log2) - 1).clip(lower=0).astype(int)

# En az 20 hastada >= 10 okuma olan genleri tut
keep_genes = (raw_counts >= 10).sum(axis=1) >= 20
counts_filtered = raw_counts.loc[keep_genes].T

dds = DeseqDataSet(
    counts=counts_filtered,
    metadata=clin_dge,
    design_factors="bmi_group",
    refit_cooks=True
)
dds.deseq2()

stat_res = DeseqStats(dds, contrast=["bmi_group", "Obese", "Normal"])
stat_res.summary()

res_df = stat_res.results_df.dropna(subset=["padj", "log2FoldChange"]).sort_values("padj")
res_df.to_csv(PROJECT_DIR / "PyDESeq2_Obese_vs_Normal_Results.tsv", sep="\t")

sig_genes_strict = res_df[(res_df["padj"] < 0.05) & (res_df["log2FoldChange"].abs() >= 1.0)]
sig_genes_moderate = res_df[(res_df["padj"] < 0.05) & (res_df["log2FoldChange"].abs() >= 0.58)]  # |FC| >= 1.5
print(f"      Anlamlı Gen Sayısı (padj < 0.05, |log2FC| >= 1.0):  {len(sig_genes_strict)}")
print(f"      Anlamlı Gen Sayısı (padj < 0.05, |log2FC| >= 0.58): {len(sig_genes_moderate)}")

# Volcano Plot Çiz ve Kaydet
plt.figure(figsize=(8, 6), dpi=300)
res_df["neg_log10_padj"] = -np.log10(res_df["padj"].clip(lower=1e-300))
plt.scatter(res_df["log2FoldChange"], res_df["neg_log10_padj"], c="#94A3B8", alpha=0.4, s=12, label="Anlamsız")
up = res_df[(res_df["padj"] < 0.05) & (res_df["log2FoldChange"] >= 0.58)]
down = res_df[(res_df["padj"] < 0.05) & (res_df["log2FoldChange"] <= -0.58)]
plt.scatter(up["log2FoldChange"], up["neg_log10_padj"], c="#EF4444", alpha=0.8, s=18, label=f"Obezde Artan (n={len(up)})")
plt.scatter(down["log2FoldChange"], down["neg_log10_padj"], c="#3B82F6", alpha=0.8, s=18, label=f"Obezde Azalan (n={len(down)})")
plt.axhline(-np.log10(0.05), color="black", linestyle="--", linewidth=0.8)
plt.axvline(0.58, color="black", linestyle="--", linewidth=0.8)
plt.axvline(-0.58, color="black", linestyle="--", linewidth=0.8)
plt.title("PyDESeq2 Volcano Plot: Obez (n=227) vs Normal (n=55)", fontweight="bold")
plt.xlabel("log2 Fold Change (Obez / Normal)")
plt.ylabel("-log10(Adjusted P-value)")
plt.legend()
plt.tight_layout()
plt.savefig(PROJECT_DIR / "Volcano_Plot_Obese_vs_Normal.png", dpi=300)
plt.close()
print("      Grafik kaydedildi: Volcano_Plot_Obese_vs_Normal.png")

# ==============================================================================
# ADIM 5: GSEAPY İLE KEGG VE REACTOME YOLAK ANALİZİ
# ==============================================================================
target_deg_list = list(sig_genes_moderate.index) if len(sig_genes_strict) < 30 else list(sig_genes_strict.index)
if len(target_deg_list) > 0:
    print(f"[5/5] GSEApy ile {len(target_deg_list)} gen üzerinden KEGG ve Reactome yolak analizi yapılıyor...")
    enr = gp.enrichr(
        gene_list=target_deg_list,
        gene_sets=["KEGG_2021_Human", "Reactome_2022"],
        organism="human",
        outdir=str(PROJECT_DIR / "enrichment_results")
    )
    print("\n--- En Anlamlı İlk 10 Yolak ---")
    print(enr.results[["Gene_set", "Term", "Adjusted P-value", "Overlap"]].head(10).to_string(index=False))
