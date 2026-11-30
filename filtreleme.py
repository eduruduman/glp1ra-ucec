import os
import glob
import tarfile
from pathlib import Path
import urllib.request
import pandas as pd
import numpy as np


PROJECT_DIR = Path(__file__).resolve().parent if "__file__" in locals() else Path(os.getcwd())

def find_file(pattern):
    matches = list(PROJECT_DIR.rglob(pattern))
    return matches[0] if matches else None

tar_path = find_file("clinical.project-tcga-ucec*.tar.gz")
clin_tsv_path = find_file("clinical.tsv")
xlsx_path = find_file("*clinical*.xlsx")

if tar_path and not clin_tsv_path:
    extract_dir = PROJECT_DIR / "gdc_clinical_extracted"
    extract_dir.mkdir(exist_ok=True)
    with tarfile.open(tar_path, "r:gz") as tar:
        tar.extractall(extract_dir)
    clin_tsv_path = find_file("clinical.tsv")

fup_tsv_path = find_file("follow_up.tsv")
path_tsv_path = find_file("pathology_detail.tsv")

gdc_df = None
if clin_tsv_path and fup_tsv_path:
    clin_gdc = pd.read_csv(clin_tsv_path, sep="\t", low_memory=False).replace({"'--": np.nan, "--": np.nan})
    fup_gdc = pd.read_csv(fup_tsv_path, sep="\t", low_memory=False).replace({"'--": np.nan, "--": np.nan})

    # sadece primer tanı alanlar
    prim_gdc = (
        clin_gdc[clin_gdc["diagnoses.diagnosis_is_primary_disease"] == "true"]
        .groupby("cases.submitter_id")
        .first()
        .reset_index()
    )

    # follow_up.tsv içinden bmi boy kilo risk faktörlerini hasta hasta ayır
    for c in ["other_clinical_attributes.bmi", "other_clinical_attributes.height",
              "other_clinical_attributes.weight", "follow_ups.days_to_follow_up"]:
        if c in fup_gdc.columns:
            fup_gdc[c] = pd.to_numeric(fup_gdc[c], errors="coerce")

    oca_cols = [c for c in [
        "other_clinical_attributes.bmi", "other_clinical_attributes.height",
        "other_clinical_attributes.weight", "other_clinical_attributes.risk_factors",
        "other_clinical_attributes.menopause_status"
    ] if c in fup_gdc.columns]

    oca_agg = fup_gdc.groupby("cases.submitter_id")[oca_cols].first().reset_index()
    fup_days = fup_gdc.groupby("cases.submitter_id")["follow_ups.days_to_follow_up"].max().reset_index()
    gdc_df = prim_gdc.merge(oca_agg, on="cases.submitter_id", how="left").merge(fup_days, on="cases.submitter_id", how="left")

    if path_tsv_path:
        path_gdc = pd.read_csv(path_tsv_path, sep="\t", low_memory=False).replace({"'--": np.nan, "--": np.nan})
        path_gdc["pathology_details.percent_tumor_invasion"] = pd.to_numeric(
            path_gdc["pathology_details.percent_tumor_invasion"], errors="coerce"
        )
        path_agg = path_gdc.groupby("cases.submitter_id")[["pathology_details.percent_tumor_invasion"]].first().reset_index()
        gdc_df = gdc_df.merge(path_agg, on="cases.submitter_id", how="left")

xena_df = None
if xlsx_path:
    xls = pd.ExcelFile(xlsx_path)
    xena_df = pd.read_excel(xlsx_path, sheet_name=xls.sheet_names[0])

if gdc_df is not None and xena_df is not None:
    #gdc ve xena filtrelemesi
    xena_prim = xena_df[xena_df["sample_type"] == "Primary Tumor"].copy()
    df = pd.merge(xena_prim, gdc_df, left_on="_PATIENT", right_on="cases.submitter_id", how="inner")

    df["height_raw"] = df["height"].combine_first(df["other_clinical_attributes.height"])
    df["weight_clean"] = df["weight"].combine_first(df["other_clinical_attributes.weight"])
    df["height_cm_clean"] = np.where(df["height_raw"] == 66.0, 66.0 * 2.54, df["height_raw"])
    df["bmi_clean"] = df["weight_clean"] / ((df["height_cm_clean"] / 100.0) ** 2)
    df["OS_status"] = np.where(df["vital_status"] == "DECEASED", 1, 0)
    df["OS_days"] = np.where(df["vital_status"] == "DECEASED", df["days_to_death"], df["days_to_last_followup"])

    strict = df[
        (df["diagnoses.tissue_or_organ_of_origin"] == "Endometrium") &
        (df["histological_type"] == "Endometrioid endometrial adenocarcinoma") &
        (df["history_of_neoadjuvant_treatment"] == "No") &
        (df["other_dx"] == "No") &
        (df["diagnoses.prior_treatment"] == "No") &
        (df["diagnoses.prior_malignancy"] == "no") &
        (df["diagnoses.synchronous_malignancy"] == "No")
    ].copy()

elif gdc_df is not None:
    df = gdc_df.copy()
    df["sampleID"] = df["cases.submitter_id"] + "-01"
    df["_PATIENT"] = df["cases.submitter_id"]
    df["height_cm_clean"] = np.where(
        df["other_clinical_attributes.height"] == 66.0, 66.0 * 2.54, df["other_clinical_attributes.height"]
    )
    df["weight_clean"] = df["other_clinical_attributes.weight"]
    df["bmi_clean"] = (df["weight_clean"] / ((df["height_cm_clean"] / 100.0) ** 2)).combine_first(
        df["other_clinical_attributes.bmi"]
    )
    d_death = pd.to_numeric(df["demographic.days_to_death"], errors="coerce")
    d_fup = pd.to_numeric(df["diagnoses.days_to_last_follow_up"], errors="coerce").combine_first(
        df["follow_ups.days_to_follow_up"]
    )
    df["OS_status"] = np.where(df["demographic.vital_status"] == "Dead", 1, 0)
    df["OS_days"] = np.where(df["demographic.vital_status"] == "Dead", d_death, d_fup)
    df["age_at_initial_pathologic_diagnosis"] = pd.to_numeric(df["demographic.age_at_index"], errors="coerce")
    df["clinical_stage"] = df["diagnoses.figo_stage"]
    df["neoplasm_histologic_grade"] = df["diagnoses.tumor_grade"]

    strict = df[
        (df["diagnoses.tissue_or_organ_of_origin"] == "Endometrium") &
        (df["diagnoses.primary_diagnosis"].str.startswith("Endometrioid adenocarcinoma", na=False)) &
        (df["diagnoses.prior_treatment"] == "No") &
        (df["diagnoses.prior_malignancy"] == "no") &
        (df["diagnoses.synchronous_malignancy"] == "No")
    ].copy()

elif xena_df is not None:
    df = xena_df.copy()
    df["height_cm_clean"] = np.where(df["height"] == 66.0, 66.0 * 2.54, df["height"])
    df["weight_clean"] = df["weight"]
    df["bmi_clean"] = df["weight_clean"] / ((df["height_cm_clean"] / 100.0) ** 2)
    df["OS_status"] = np.where(df["vital_status"] == "DECEASED", 1, 0)
    df["OS_days"] = np.where(df["vital_status"] == "DECEASED", df["days_to_death"], df["days_to_last_followup"])

    strict = df[
        (df["sample_type"] == "Primary Tumor") &
        (df["histological_type"] == "Endometrioid endometrial adenocarcinoma") &
        (df["history_of_neoadjuvant_treatment"] == "No") &
        (df["other_dx"] == "No")
    ].copy()
else:
    raise FileNotFoundError("PyCharm proje klasöründe clinical.xlsx veya clinical.tsv/.tar.gz bulunamadı!")

# BMI gruplaması (obez >= 30 vs Normal 18.5 - 24.9)
strict["bmi_group"] = np.where(
    strict["bmi_clean"] >= 30.0, "Obese",
    np.where((strict["bmi_clean"] >= 18.5) & (strict["bmi_clean"] < 25.0), "Normal", "Other")
)

clean_cohort = strict[strict["bmi_group"].isin(["Obese", "Normal"])].copy()
clean_cohort["valid_OS_for_ML"] = clean_cohort["OS_days"] > 0  # TCGA-AX-A3FV (-6 gün) işaretlenir

out_cohort_file = PROJECT_DIR / "clean_cohort_pycharm.tsv"
clean_cohort.to_csv(out_cohort_file, sep="\t", index=False)

barcodes_file = PROJECT_DIR / "clean_cohort_barcodes.txt"
clean_cohort["sampleID"].to_csv(barcodes_file, index=False, header=False)

print(f"\nTemiz Endometrioid Kohortu: Toplam n={len(clean_cohort)}")
print(clean_cohort["bmi_group"].value_counts().to_string())
print(f"Temiz klinik tablo: {out_cohort_file.name}")
print(f"Barkod listesi:     {barcodes_file.name}")

#rnaseq verisini bilgisayardan çek ya da yoksa indir
def load_or_fetch_rnaseq(cohort_df, download_if_missing=False):
    local_rna = (
        find_file("*star_tpm*.tsv*") or
        find_file("*star_counts*.tsv*") or
        find_file("*HiSeqV2*") or
        find_file("*RNAseq*.tsv*")
    )

    if local_rna is None and download_if_missing:
        url = "https://gdc-hub.s3.us-east-1.amazonaws.com/download/TCGA-UCEC.star_tpm.tsv.gz"
        local_rna = PROJECT_DIR / "TCGA-UCEC.star_tpm.tsv.gz"
        urllib.request.urlretrieve(url, local_rna)

    if local_rna is not None:
        print(f"\n[BİLGİ] RNA-Seq matrisi okunuyor: {local_rna.name}")
        expr_df = pd.read_csv(local_rna, sep="\t", index_col=0)
        # tcga standartında barkodlar oluştur
        expr_df.columns = [c[:15] for c in expr_df.columns]
        expr_df = expr_df.loc[:, ~expr_df.columns.duplicated()]

        matched_samples = [s for s in cohort_df["sampleID"] if s in expr_df.columns]
        expr_filtered = expr_df[matched_samples]

        out_expr = PROJECT_DIR / f"filtered_rnaseq_{len(matched_samples)}_samples.tsv"
        expr_filtered.to_csv(out_expr, sep="\t")
        print(f"Kohort ile eşleşen {len(matched_samples)} hastanın RNA-Seq matrisi kaydedildi: {out_expr.name}")
        return expr_filtered
    else:
        print("\n[NOT] PyCharm klasöründe henüz RNA-Seq matrisi yok.")




