import os
import warnings
from pathlib import Path
import pandas as pd
import numpy as np
import gseapy as gp

warnings.filterwarnings("ignore", category=UserWarning, module="pandas")
warnings.filterwarnings("ignore", category=FutureWarning)

PROJECT_DIR = Path(__file__).resolve().parent if "__file__" in locals() else Path(os.getcwd())

res_path = PROJECT_DIR / "PyDESeq2_Adjusted_Obese_vs_Normal.tsv"
res_df = pd.read_csv(res_path, sep="\t", index_col=0)

# Sıralama metriği: PyDESeq2 Wald 'stat' varsa onu kullan, yoksa işaretli -log10(pvalue)
if "stat" in res_df.columns:
    ranked_series = res_df["stat"].dropna()
elif "log2FoldChange" in res_df.columns and "pvalue" in res_df.columns:
    p_safe = res_df["pvalue"].clip(lower=1e-300)
    ranked_series = (np.sign(res_df["log2FoldChange"]) * (-np.log10(p_safe))).dropna()
else:
    raise ValueError("Sıralama için 'stat' veya 'log2FoldChange' + 'pvalue' sütunları bulunamadı.")

# Tekrarlayan gen sembollerini en yüksek mutlak skora göre tekilleştir
ranked_df = ranked_series.to_frame(name="score")
ranked_df["abs_score"] = ranked_df["score"].abs()
ranked_df = ranked_df.sort_values("abs_score", ascending=False)
ranked_df = ranked_df[~ranked_df.index.duplicated(keep="first")]
rnk = ranked_df["score"].sort_values(ascending=False)

print(f"Prerank için hazırlanan gen sayısı: {len(rnk)} (En yüksek: {rnk.index[0]} [{rnk.iloc[0]:.2f}], En düşük: {rnk.index[-1]} [{rnk.iloc[-1]:.2f}])")

# Enrichr kütüphane isimleri üzerinden prerank gen seti sözlüğü çekme
libraries = [
    "MSigDB_Hallmark_2020",
    "KEGG_2021_Human",
    "Reactome_2022"
]

all_prerank = []

for lib in libraries:
    print(f"\n[{lib}] gen setleri çekiliyor ve prerank çalıştırılıyor...")
    try:
        gene_sets = gp.get_library(name=lib, organism="Human")
        pre_res = gp.prerank(
            rnk=rnk,
            gene_sets=gene_sets,
            threads=4,
            min_size=10,
            max_size=500,
            permutation_num=1000,
            outdir=str(PROJECT_DIR / f"prerank_{lib}"),
            seed=42,
            no_plot=True
        )
        if pre_res.res2d is not None and not pre_res.res2d.empty:
            df_out = pre_res.res2d.copy()
            df_out["Library"] = lib
            all_prerank.append(df_out)

            top_row = df_out.sort_values("FDR q-val").iloc[0]
            print(f"  -> Tamamlandı. En düşük FDR yolak: {top_row['Term']} | NES={top_row['NES']:.3f} | FDR={top_row['FDR q-val']:.4g}")
    except Exception as e:
        print(f"  -> {lib} sırasında hata: {e}")

if all_prerank:
    combined = pd.concat(all_prerank, ignore_index=True).sort_values(["FDR q-val", "NOM p-val"])
    out_file = PROJECT_DIR / "GSEApy_Prerank_Results.tsv"
    combined.to_csv(out_file, sep="\t", index=False)
    print(f"\nTüm prerank sonuçları kaydedildi: {out_file.name}")

    cols_show = [c for c in ["Library", "Term", "NES", "NOM p-val", "FDR q-val"] if c in combined.columns]
    print("\n--- En Düşük FDR'li İlk 12 Yolak ---")
    print(combined[cols_show].head(12).to_string(index=False))

    # Hipotez 2 ile ilgili temel yolaklarda tarama
    keywords = ["mtor", "insulin", "igf", "adiponectin", "ampk", "estrogen", "inflam", "il-6", "nf-kb", "pi3k"]
    mask = combined["Term"].str.lower().apply(lambda t: any(k in t for k in keywords))
    sub_kw = combined[mask]
    if not sub_kw.empty:
        print("\n--- Metabolik / İnflamasyon / Hormon İlgili Yolaklar ---")
        print(sub_kw[cols_show].head(15).to_string(index=False))
else:
    print("\nHiçbir kütüphaneden prerank çıktısı alınamadı.")
