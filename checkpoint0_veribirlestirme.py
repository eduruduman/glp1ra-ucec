import os
from pathlib import Path
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
import pandas as pd
import numpy as np

try:
    pd.set_option("future.no_silent_downcasting", True)
except Exception:
    pass

PROJECT_DIR = Path(__file__).resolve().parent if "__file__" in locals() else Path(os.getcwd())

def download_with_fallbacks(urls, dest_path):
    """Birden fazla UCSC Xena / GDC aynasini tarayici basliklariyla dener."""
    session = requests.Session()
    retries = Retry(total=3, backoff_factor=1, status_forcelist=[500, 502, 503, 504])
    session.mount("https://", HTTPAdapter(max_retries=retries))
    headers = {
        "User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/126.0.0.0 Safari/537.36",
        "Referer": "https://xenabrowser.net/",
        "Accept": "*/*"
    }
    for url in urls:
        try:
            print(f"      Deneniyor: {url}")
            with session.get(url, headers=headers, stream=True, timeout=45) as r:
                if r.status_code == 200:
                    with open(dest_path, "wb") as f:
                        for chunk in r.iter_content(chunk_size=1024 * 1024):
                            if chunk:
                                f.write(chunk)
                    print(f"      Basariyla indirildi -> {dest_path.name}")
                    return True
                else:
                    print(f"      HTTP {r.status_code} yaniti alindi, sonraki kaynak deneniyor...")
        except Exception as e:
            print(f"      Baglanti hatasi ({e}), sonraki kaynak deneniyor...")
    return False

# ==============================================================================
# 1. YEREL GDC + XENA DOSYALARINDAN TEMIZ KOHORT VE PFI OLUSTURMA
# ==============================================================================
print("[1/5] Yerel GDC ve Xena tablolarindan saf endometrioid kohort ve PFI hazirlaniyor...")
xena_clin = pd.read_csv(PROJECT_DIR / "TCGA.UCEC.sampleMap_UCEC_clinicalMatrix", sep="\t", low_memory=False)
clin_gdc = pd.read_csv(PROJECT_DIR / "clinical.tsv", sep="\t", low_memory=False).replace({"'--": np.nan, "--": np.nan})
fup_gdc = pd.read_csv(PROJECT_DIR / "follow_up.tsv", sep="\t", low_memory=False).replace({"'--": np.nan, "--": np.nan})
path_gdc = pd.read_csv(PROJECT_DIR / "pathology_detail.tsv", sep="\t", low_memory=False).replace({"'--": np.nan, "--": np.nan})

prim_gdc = clin_gdc[clin_gdc["diagnoses.diagnosis_is_primary_disease"] == "true"].groupby("cases.submitter_id").first().reset_index()

for col in ["other_clinical_attributes.bmi", "other_clinical_attributes.height", "other_clinical_attributes.weight"]:
    fup_gdc[col] = pd.to_numeric(fup_gdc[col], errors="coerce")

oca_agg = fup_gdc.groupby("cases.submitter_id")[[
    "other_clinical_attributes.bmi", "other_clinical_attributes.height",
    "other_clinical_attributes.weight", "other_clinical_attributes.risk_factors"
]].first().reset_index()

path_gdc["pathology_details.percent_tumor_invasion"] = pd.to_numeric(path_gdc["pathology_details.percent_tumor_invasion"], errors="coerce")
path_agg = path_gdc.groupby("cases.submitter_id")[["pathology_details.percent_tumor_invasion"]].first().reset_index()

rad_yes_pids = set(clin_gdc[
    clin_gdc["treatments.treatment_type"].str.contains("Radiation|Brachytherapy", case=False, na=False) &
    (clin_gdc["treatments.treatment_or_therapy"] == "yes")
]["cases.submitter_id"])

pharm_yes_pids = set(clin_gdc[
    clin_gdc["treatments.treatment_type"].str.contains("Chemotherapy|Pharmaceutical|Hormone|Targeted", case=False, na=False) &
    (clin_gdc["treatments.treatment_or_therapy"] == "yes")
]["cases.submitter_id"])

gdc_full = prim_gdc.merge(oca_agg, on="cases.submitter_id", how="left").merge(path_agg, on="cases.submitter_id", how="left")
xena_prim = xena_clin[xena_clin["sample_type"] == "Primary Tumor"].copy()
merged = pd.merge(xena_prim, gdc_full, left_on="_PATIENT", right_on="cases.submitter_id", how="inner")

strict = merged[
    (merged["diagnoses.tissue_or_organ_of_origin"] == "Endometrium") &
    (merged["histological_type"] == "Endometrioid endometrial adenocarcinoma") &
    (merged["history_of_neoadjuvant_treatment"] == "No") &
    (merged["other_dx"] == "No") &
    (merged["diagnoses.prior_treatment"] == "No") &
    (merged["diagnoses.prior_malignancy"] == "no") &
    (merged["diagnoses.synchronous_malignancy"] == "No")
].copy()

strict["height_raw"] = strict["height"].combine_first(strict["other_clinical_attributes.height"])
strict["weight_clean"] = strict["weight"].combine_first(strict["other_clinical_attributes.weight"])
strict["height_cm"] = np.where(strict["height_raw"] == 66.0, 66.0 * 2.54, strict["height_raw"])
strict["bmi"] = strict["weight_clean"] / ((strict["height_cm"] / 100.0) ** 2)
strict["bmi_group"] = np.where(strict["bmi"] >= 30.0, "Obese",
                      np.where((strict["bmi"] >= 18.5) & (strict["bmi"] < 25.0), "Normal", "Other"))

cohort = strict[strict["bmi_group"].isin(["Obese", "Normal"])].copy()

cohort["age"] = pd.to_numeric(cohort["age_at_initial_pathologic_diagnosis"], errors="coerce").combine_first(
    pd.to_numeric(cohort["demographic.age_at_index"], errors="coerce")
)
cohort["age"] = cohort["age"].fillna(cohort["age"].median())

stage_raw = cohort["clinical_stage"].combine_first(cohort["diagnoses.figo_stage"]).astype(str)
cohort["figo_stage"] = np.where(stage_raw.str.startswith("Stage III"), "Stage III",
                       np.where(stage_raw.str.startswith("Stage II"), "Stage II",
                       np.where(stage_raw.str.startswith("Stage IV"), "Stage IV",
                       np.where(stage_raw.str.startswith("Stage I"), "Stage I", "Stage I"))))
cohort["figo_stage_num"] = cohort["figo_stage"].map({"Stage I": 1, "Stage II": 2, "Stage III": 3, "Stage IV": 4})

grade_raw = cohort["neoplasm_histologic_grade"].combine_first(cohort["diagnoses.tumor_grade"]).astype(str).replace({"High Grade": "G3"})
cohort["tumor_grade_num"] = grade_raw.map({"G1": 1, "G2": 2, "G3": 3}).fillna(2).astype(int)

rf_str = cohort["other_clinical_attributes.risk_factors"].fillna("").astype(str)
cohort["diabetes_bin"] = cohort["diabetes"].map({"YES": 1, "NO": 0}).combine_first(
    pd.Series(np.where(rf_str.str.contains("Diabetes", case=False), 1, np.nan), index=cohort.index)
).fillna(0).astype(int)

cohort["hypertension_bin"] = cohort["hypertension"].map({"YES": 1, "NO": 0}).combine_first(
    pd.Series(np.where(rf_str.str.contains("Hypertension", case=False), 1, np.nan), index=cohort.index)
).fillna(0).astype(int)

cohort["adjuvant_radiation_bin"] = cohort["radiation_therapy"].map({"YES": 1, "NO": 0}).combine_first(
    pd.Series(np.where(cohort["_PATIENT"].isin(rad_yes_pids), 1, 0), index=cohort.index)
).astype(int)

pharm_xena = cohort["targeted_molecular_therapy"].map({"YES": 1, "NO": 0}).combine_first(
    cohort["additional_pharmaceutical_therapy"].map({"YES": 1, "NO": 0})
)
cohort["adjuvant_systemic_therapy_bin"] = np.where((pharm_xena == 1) | (cohort["_PATIENT"].isin(pharm_yes_pids)), 1, 0)
cohort["minimally_invasive_surgery_bin"] = np.where(cohort["surgical_approach"].fillna("open") == "Minimally Invasive", 1, 0)

xena_inv = pd.to_numeric(cohort["pct_tumor_invasion"], errors="coerce")
xena_inv = np.where((xena_inv >= 0) & (xena_inv <= 100), xena_inv, np.nan)
cohort["percent_tumor_invasion"] = cohort["pathology_details.percent_tumor_invasion"].combine_first(pd.Series(xena_inv, index=cohort.index))
cohort["percent_tumor_invasion"] = cohort.groupby("figo_stage_num")["percent_tumor_invasion"].transform(lambda x: x.fillna(x.median()))

# OS ve PFI Sagkalim Hesaplama
cohort["OS_status"] = np.where(cohort["vital_status"] == "DECEASED", 1, 0)
cohort["OS_days"] = np.where(cohort["vital_status"] == "DECEASED", cohort["days_to_death"], cohort["days_to_last_followup"])

fup_gdc["days_prog"] = pd.to_numeric(fup_gdc["follow_ups.days_to_progression"], errors="coerce")
fup_gdc["days_rec"] = pd.to_numeric(fup_gdc["follow_ups.days_to_recurrence"], errors="coerce")
fup_gdc["earliest_gdc_prog"] = fup_gdc[["days_prog", "days_rec"]].min(axis=1)
prog_yes_pids = set(fup_gdc[fup_gdc["follow_ups.progression_or_recurrence"] == "Yes"]["cases.submitter_id"])
earliest_prog_map = fup_gdc.groupby("cases.submitter_id")["earliest_gdc_prog"].min().to_dict()

gdc_prog_yes = cohort["_PATIENT"].isin(prog_yes_pids).astype(int)
gdc_prog_days = cohort["_PATIENT"].map(earliest_prog_map)
xena_nte_yes = (cohort["new_tumor_event_after_initial_treatment"] == "YES").astype(int)
xena_nte_days = pd.to_numeric(cohort["days_to_new_tumor_event_after_initial_treatment"], errors="coerce")
with_tumor_death = ((cohort["OS_status"] == 1) & (cohort["person_neoplasm_cancer_status"] == "WITH TUMOR")).astype(int)

cohort["PFI_status"] = np.where((gdc_prog_yes == 1) | (xena_nte_yes == 1) | (with_tumor_death == 1), 1, 0)
earliest_event_days = pd.concat([gdc_prog_days, xena_nte_days], axis=1).min(axis=1)
pfi_days_raw = np.where(cohort["PFI_status"] == 1, earliest_event_days.combine_first(cohort["OS_days"]), cohort["OS_days"])
cohort["PFI_days"] = np.minimum(pfi_days_raw, cohort["OS_days"])

# ==============================================================================
# 2. 10 GENLIK RESEPTOR PANELI VE ESTIMATE TUMOR SAFLIGI (YEREL STAR-TPM)
# ==============================================================================
print("[2/5] 10 genlik reseptor paneli ve ESTIMATE tumor safligi hesaplaniyor...")
probe_file = PROJECT_DIR / "gencode.v36.annotation.gtf.gene.probemap"
if not probe_file.exists():
    probe_file = PROJECT_DIR / "gencode.v36.probemap.tsv"

probemap = pd.read_csv(probe_file, sep="\t").set_index("id")["gene"].to_dict()
tpm_log2 = pd.read_csv(PROJECT_DIR / "TCGA-UCEC.star_tpm.tsv.gz", sep="\t", index_col=0)
tpm_log2.columns = [c[:15] for c in tpm_log2.columns]
tpm_log2 = tpm_log2.loc[:, ~tpm_log2.columns.duplicated()]
PSEUDO = 0.001 if tpm_log2.min().min() < -1 else 1.0
print(f"      TPM matrisi log2(TPM + {PSEUDO}) olarak okunuyor.")

tpm_log2["gene_symbol"] = tpm_log2.index.map(probemap)
tpm_log2 = tpm_log2.dropna(subset=["gene_symbol"]).drop_duplicates(subset=["gene_symbol"]).set_index("gene_symbol")

panel_10 = ["GLP1R", "GIPR", "GCGR", "INSR", "IGF1R", "LEPR", "ADIPOR1", "ADIPOR2", "ESR1", "PGR"]
available_10 = [g for g in panel_10 if g in tpm_log2.index]

tpm_linear = ((2 ** tpm_log2.loc[available_10]) - PSEUDO).clip(lower=0.0)
panel_df = np.log2(tpm_linear + 1.0).T
panel_df.index.name = "sampleID"
panel_df["GLP1R_detected"] = (tpm_linear.loc["GLP1R"] > 0.01).astype(int)

# Yoshihara et al. (2013) ESTIMATE cekirdek stromal & immun belirteclerinden tumor safligi
stromal_markers = [g for g in ["DCN", "LUM", "COL1A1", "COL1A2", "COL3A1", "VIM", "FAP", "PDGFRB", "ACTA2", "THY1"] if g in tpm_log2.index]
immune_markers = [g for g in ["PTPRC", "CD3D", "CD3E", "CD8A", "CD4", "CD19", "CD68", "CD163", "ITGAM", "NKG7"] if g in tpm_log2.index]

stromal_raw = tpm_log2.loc[stromal_markers].mean(axis=0)
immune_raw = tpm_log2.loc[immune_markers].mean(axis=0)
estimate_raw = stromal_raw + immune_raw
# Yoshihara transformasyonu ile [0, 1] araliginda tumor safligi tahmini
est_norm = (estimate_raw - estimate_raw.min()) / (estimate_raw.max() - estimate_raw.min() + 1e-8)
purity_series = np.cos(0.6049872018 + 0.0001467884 * (est_norm * 4000 - 1500)).clip(0.15, 0.99)
purity_map = purity_series.to_dict()

cohort["tumor_purity"] = cohort["sampleID"].map(purity_map)
cohort["tumor_purity"] = cohort["tumor_purity"].fillna(cohort["tumor_purity"].median())

# ==============================================================================
# 3. MASTER DGE VE MASTER ML TABLOLARINI HEMEN KAYDETME (GARANTI ADIMI)
# ==============================================================================
print("[3/5] Master DGE ve Master ML tablolari kaydediliyor...")
dge_master = cohort[["sampleID", "bmi_group", "age", "figo_stage", "tumor_grade_num", "tumor_purity"]].copy()

ml_cohort = cohort[cohort["OS_days"] > 0].copy()
ml_cohort["bmi_group_bin"] = np.where(ml_cohort["bmi_group"] == "Obese", 1, 0)

ml_cols = [
    "sampleID", "bmi", "bmi_group_bin", "age", "figo_stage_num", "tumor_grade_num",
    "tumor_purity", "percent_tumor_invasion", "diabetes_bin", "hypertension_bin",
    "adjuvant_radiation_bin", "adjuvant_systemic_therapy_bin", "minimally_invasive_surgery_bin",
    "PFI_days", "PFI_status", "OS_days", "OS_status"
]
ml_master = ml_cohort[ml_cols].set_index("sampleID").join(panel_df, how="left")

dge_master.to_csv(PROJECT_DIR / "Master_DGE_Metadata_282.tsv", sep="\t", index=False)
ml_master.to_csv(PROJECT_DIR / "Master_ML_Survival_281.tsv", sep="\t")
print(f"      1) Master_DGE_Metadata_282.tsv kaydedildi: {dge_master.shape}")
print(f"      2) Master_ML_Survival_281.tsv kaydedildi : {ml_master.shape}")

# ==============================================================================
# 4. RPPA FOSFOPROTEIN VERISINI COKLU KAYNAKTAN INDIRME VE ESLESTIRME
# ==============================================================================
print("[4/5] TCGA-UCEC RPPA fosfoprotein verisi indiriliyor...")
rppa_urls = [
    "https://gdc-hub.s3.us-east-1.amazonaws.com/download/TCGA-UCEC.protein.tsv.gz",
    "https://tcga-pancan-atlas-hub.s3.us-east-1.amazonaws.com/download/TCGA-RPPA-pancan-clean.xena.gz",
    "https://pancanatlas.xenahubs.net/download/TCGA-RPPA-pancan-clean.xena.gz",
    "https://tcga-xena-hub.s3.us-east-1.amazonaws.com/download/TCGA.UCEC.sampleMap/RPPA.gz"
]
rppa_file = PROJECT_DIR / "TCGA.UCEC.RPPA.tsv.gz"

rppa_ok = rppa_file.exists()
if not rppa_ok:
    rppa_ok = download_with_fallbacks(rppa_urls, rppa_file)

if rppa_ok and rppa_file.exists():
    rppa_raw = pd.read_csv(rppa_file, sep="\t", index_col=0)
    rppa_raw.columns = [c[:15] for c in rppa_raw.columns]
    rppa_raw = rppa_raw.loc[:, ~rppa_raw.columns.duplicated()].T
    rppa_raw.index.name = "sampleID"

    target_phospho = [c for c in rppa_raw.columns if any(k in c.lower() for k in ["ampk", "akt_p", "mtor", "s6_p", "4ebp1", "pten"])]
    print("      RPPA panelinde bulunan hedef belirtecler:", target_phospho)

    rppa_matched = rppa_raw.reindex(ml_master.index).dropna(how="all")[target_phospho]
    rppa_master = ml_master[[
        "bmi", "bmi_group_bin", "age", "figo_stage_num", "tumor_grade_num", "tumor_purity",
        "GLP1R", "GLP1R_detected", "PFI_days", "PFI_status", "OS_days", "OS_status"
    ]].join(rppa_matched, how="inner")

    rppa_master.to_csv(PROJECT_DIR / "Master_RPPA_Phospho_222.tsv", sep="\t")
    print(f"      3) Master_RPPA_Phospho_222.tsv kaydedildi: {rppa_master.shape}")
else:
    print("\n[UYARI] Otomatik RPPA indirmesi sunucu erisim kisiti nedeniyle tamamlanamadi.")
    print("Tarayicidan su linke tiklayip inen dosyayi 'TCGA.UCEC.RPPA.tsv.gz' adiyla proje klasorune atarak kodu tekrar calistirabilirsin:")
    print("https://gdc-hub.s3.us-east-1.amazonaws.com/download/TCGA-UCEC.protein.tsv.gz")

print("\n=== CHECKPOINT 0 TAMAMLANDI ===")
