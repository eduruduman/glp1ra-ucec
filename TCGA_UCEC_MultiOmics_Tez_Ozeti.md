# TCGA-UCEC Endometrioid Kanser (GLP-1RA Projesi): Transkriptom, Yolak Zenginleştirmesi ve RPPA Fosfoproteom Çoklu-Omik Özet Raporu

> **Kapsam:** Bu belge, TCGA-UCEC endometrioid adenokarsinom kohortunda yürütülen **İP2 (RPPA Fosfoproteom)** ve **İP3 (Kovaryat Düzeltmeli DGE, GSEApy Prerank ve Çoklu-Omik Sentez)** iş paketlerinin doğrulanmış nihai bulgularını tez yazımı ve jüri/proje sunumuna hazır biçimde özetler.

---

## 1. Yönetici Özeti (Ana Mesajlar)

1. **Kovaryat Düzeltmeli Transkriptom (PyDESeq2, `n = 280`):** Yaş, FIGO evresi, tümör derecesi ve ESTIMATE tümör saflığına göre düzeltilen **Obez vs. Normal** analizinde 24.470 gen içinde **1.565 gen** `padj < 0.05` (1.225 gen `padj < 0.05` ve `|log2FC| >= 0.58`; 640 artan, 585 azalan) ile anlamlı farklılık göstermiştir.
2. **10 Genlik Metabolik/Hormonal Reseptör Paneli:** Obez endometrioid tümörlerde **`GIPR`** (`log2FC = +0.791`, `padj = 0.0354`) ve **`PGR`** (`log2FC = +0.714`, `padj = 0.0404`) anlamlı olarak yükselmiştir; `IGF1R` nominal olarak yüksektir (`+0.318`, `p = 0.0435`). Buna karşın **`GLP1R`** düşük bazal ifade düzeyindedir (`baseMean = 16.23`) ve BMI grupları arasında anlamlı fark göstermemektedir (`padj = 0.731`).
3. **Yolak Zenginleştirmesi (GSEApy Prerank, 1.000 permütasyon):** Obez tümörlerde proliferasyon/hücre döngüsü (`G2-M Checkpoint` `NES = -2.48`, `E2F Targets` `-2.22`) ve **`mTORC1 Signaling`** (`NES = -1.68`, `FDR = 0.0076`) anlamlı biçimde **baskılanırken**; immün/inflamatuvar yolaklar (`Allograft Rejection` `+2.19`, `IFN-α` `+1.90`, `IFN-γ` `+1.68`, `IL-6/JAK/STAT3` `+1.51`, `IL-2/STAT5` `+1.49`), `Wnt-beta Catenin` (`+1.70`) ve `KRAS Signaling Up` (`+1.57`) anlamlı biçimde **zenginleşmiştir** (`FDR < 0.05`).
4. **Çoklu-Omik (Transkriptom ↔ Fosfoproteom) Uyum (`n = 210` RPPA):** Obez vs. Normal RPPA karşılaştırmasında mTORC1 aşağı akış fosforilasyon belirteci **`S6_pS240S244`** nominal olarak daha düşük (`Cohen's d = -0.419`, `p = 0.0163`, `BH-FDR = 0.278`), `4E-BP1` de aynı yönde eğilimlidir (`d = -0.325`, `p = 0.0562`, `BH-FDR = 0.478`). Bu yön, Prerank'teki `mTORC1 Signaling` (`NES = -1.68`) baskılanmasıyla **birebir tutarlıdır**.
5. **Obez Alt Grupta GLP1R × p-AKT Etkileşimi (`Obese_Only`, `n = 163`):** Endojen `GLP1R` ifadesi yüksek olan obez tümörlerde (`GLP1R_High`, `n = 81`) `GLP1R_Low` (`n = 82`) grubuna kıyasla her iki aktive edici AKT fosforilasyon bölgesi **BH-FDR düzeltmesi sonrasında anlamlı biçimde daha düşüktür**: **`AKT_pS473`** (`d = -0.510`, `p = 0.00142`, **`FDR = 0.0241`**) ve **`AKT_pT308`** (`d = -0.478`, `p = 0.00319`, **`FDR = 0.0271`**). Total AKT değişmemiştir (`d = +0.015`, `p = 0.556`), aşağı akış S6/p70S6K1 belirteçleri de aynı baskılanma yönündedir ve bu etki `Normal_Only` (`n = 46`) grubunda görülmemektedir.

---

## 2. Kohort Yapısı ve Analiz Katmanları

| Analiz Katmanı | Kaynak Betik | Ana Çıktı Tablosu / Figür | Örneklem (`n`) | Grup Dağılımı |
| :--- | :--- | :--- | :---: | :--- |
| Ana Klinik & Reseptör Metadata | `checkpoint0_veribirlestirme.py` | `Master_DGE_Metadata_282.tsv` | 282 | 227 Obese, 55 Normal |
| Kovaryat Düzeltmeli DGE (PyDESeq2) | `ip3_dge_gseapy.py` | `PyDESeq2_Adjusted_Obese_vs_Normal.tsv`, `Volcano_Plot_Adjusted_Obese_vs_Normal.png` | 280 | 24.470 filtrelenmiş gen |
| Yolak Zenginleştirmesi (Prerank, 1.000 perm.) | `ip3_prerank.py` | `GSEApy_Prerank_Results.tsv` | 280 (gen sıralaması) | 1.751 yolak (3 kütüphane) |
| RPPA Fosfoproteom (Obese vs. Normal) | `ip2_rppa_glp1r.py` | `RPPA_Phospho_Comparison_Summary.tsv`, `RPPA_Phospho_Profiles.png` | 210 | 164 Obese vs. 46 Normal (17 belirteç) |
| RPPA Fosfoproteom (GLP1R Medyan Alt-Grup) | `ip2_rppa_glp1r_median.py`, `ip2_rppa_obese_glp1r_plot.py` | `RPPA_GLP1R_Median_Summary.tsv`, `RPPA_Obese_GLP1R_AKT_Subgroup.png` | 209 (1 eksik GLP1R) | All: 104/105 · Obese: 81/82 · Normal: 23/23 |
| Çoklu-Omik Sentez & Özet Figür | `ip3_multiomics_synthesis.py` | `MultiOmics_Integration_Summary.tsv`, `MultiOmics_Pathway_RPPA_Panel.png` | 280 DGE + 210 RPPA | 33 gen/belirteç eşleşmesi |

---

## 3. Kovaryat Düzeltmeli DGE ve 10 Genlik Reseptör Paneli (İP3)

**Tasarım formülü:** `~ age_z + purity_z + tumor_grade_num + figo_stage + bmi_group` (kontrast: `Obese` vs. `Normal`).  
**Genel DGE özeti:** 24.470 genin 1.565'i `padj < 0.05` (829 artan, 736 azalan), 1.225'i `padj < 0.05` ve `|log2FC| >= 0.58` (640 artan, 585 azalan) koşulunu sağlamaktadır. En güçlü yükselen genler `DLK1` (`log2FC = +7.88`, `padj = 2.72e-29`), `KLK4` (`+3.39`, `padj = 2.25e-12`), `CALCA` (`+3.91`, `padj = 2.22e-09`); en güçlü azalanlar `AL590434.1` (`-4.47`), `CYP26A1` (`-3.25`, `padj = 8.89e-15`) ve `LGALS4` (`-3.12`, `padj = 9.33e-14`) olarak bulunmuştur.

### 10 Genlik Metabolik ve Hormonal Reseptör Paneli

| Reseptör | Biyolojik Eksen | `baseMean` | `log2FC` (Obese/Normal) | Wald `stat` | `p-value` | `padj` | Yorum |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **`GIPR`** | İnkretin / Glukagon | 91.41 | **`+0.791`** | `+3.113` | `0.00185` | **`0.0354`** | **Obezitede anlamlı yüksek** |
| **`PGR`** | Hormon Reseptörü | 5389.24 | **`+0.714`** | `+3.054` | `0.00226` | **`0.0404`** | **Obezitede anlamlı yüksek** |
| `IGF1R` | İnsülin / IGF | 2438.55 | `+0.318` | `+2.018` | `0.0435` | `0.2296` | Nominal yüksek |
| `GCGR` | İnkretin / Glukagon | 20.01 | `-0.754` | `-1.818` | `0.0691` | `0.2927` | Düşüş eğilimi |
| `LEPR` | Adipokin | 240.71 | `+0.299` | `+1.656` | `0.0978` | `0.3521` | Artış eğilimi |
| `ADIPOR2` | Adipokin | 1690.96 | `-0.055` | `-0.911` | `0.3621` | `0.6612` | Fark yok |
| **`GLP1R`** | İnkretin / Glukagon | **16.23** | `+0.282` | `+0.748` | `0.4548` | `0.7306` | Düşük bazal ifade, BMI farkı yok |
| `ESR1` | Hormon Reseptörü | 10249.27 | `+0.109` | `+0.657` | `0.5110` | `0.7699` | Yüksek bazal ifade, fark yok |
| `ADIPOR1` | Adipokin | 3643.31 | `+0.030` | `+0.360` | `0.7189` | `0.8852` | Fark yok |
| `INSR` | İnsülin / IGF | 1545.17 | `-0.026` | `-0.212` | `0.8319` | `0.9368` | Fark yok |

---

## 4. Yolak Zenginleştirmesi — GSEApy Prerank (1.000 Permütasyon, İP3)

PyDESeq2 Wald `stat` sıralamasıyla 3 veritabanında toplam **1.751 yolak** test edilmiştir (`MSigDB_Hallmark_2020`: 50 yolak, **11 `FDR < 0.05`**; `KEGG_2021_Human`: 312 yolak, **31 `FDR < 0.05`**; `Reactome_2022`: 1.389 yolak, **78 `FDR < 0.05`**).

### MSigDB Hallmark (`FDR < 0.10`, 15 Yolak)

| Hallmark Yolağı | NES | NOM *p* | FDR *q* | Obezitedeki Yön / Biyolojik Sınıf |
| :--- | :---: | :---: | :---: | :--- |
| `Allograft Rejection` | `+2.192` | `0.0000` | `< 0.001` | Obez ↑ — İmmün yanıt |
| `Interferon Alpha Response` | `+1.904` | `0.0000` | `0.0024` | Obez ↑ — Tip I IFN / İmmün |
| `Wnt-beta Catenin Signaling` | `+1.701` | `0.0084` | `0.0097` | Obez ↑ — Gelişimsel sinyal |
| `Interferon Gamma Response` | `+1.684` | `0.0000` | `0.0100` | Obez ↑ — Tip II IFN / İmmün |
| `KRAS Signaling Up` | `+1.569` | `0.0016` | `0.0307` | Obez ↑ — Onkojenik sinyal |
| **`IL-6/JAK/STAT3 Signaling`** | **`+1.510`** | `0.0136` | **`0.0484`** | **Obez ↑ — Obezite ilişkili inflamasyon** |
| `IL-2/STAT5 Signaling` | `+1.493` | `0.0050` | `0.0489` | Obez ↑ — İmmün/sitokin sinyali |
| `Complement` | `+1.416` | `0.0081` | `0.0814` | Obez ↑ (eğilim) — İmmün/inflamatuvar |
| `Inflammatory Response` | `+1.421` | `0.0085` | `0.0852` | Obez ↑ (eğilim) — İnflamasyon |
| **`Estrogen Response Early`** | **`+1.398`** | `0.0081` | `0.0857` | **Obez ↑ (eğilim) — Hormonal duyarlılık (`PGR` ↑ ile uyumlu)** |
| `UV Response Up` | `+1.379` | `0.0173` | `0.0927` | Obez ↑ (eğilim) |
| `Mitotic Spindle` | `-1.471` | `0.0025` | `0.0391` | Obez ↓ — Mitoz / Proliferasyon |
| **`mTORC1 Signaling`** | **`-1.681`** | `0.0000` | **`0.0076`** | **Obez ↓ — Metabolik büyüme (RPPA S6_pS240S244 ↓ ile uyumlu)** |
| `E2F Targets` | `-2.225` | `0.0000` | `< 0.001` | Obez ↓ — Hücre döngüsü |
| `G2-M Checkpoint` | `-2.484` | `0.0000` | `< 0.001` | Obez ↓ — Hücre döngüsü |

**KEGG ve Reactome tamamlayıcı vurgular:** Obezitede ribozom/translasyon (`KEGG Ribosome` `NES = +3.07`, `Reactome Eukaryotic Translation Elongation` `NES = +3.20`, `FDR < 0.001`) ve antijen sunumu/immün yolaklar (`Hematopoietic cell lineage` `+2.52`, `Allograft rejection` `+2.42`) belirgin biçimde artarken; metabolik eksende `KEGG Insulin secretion` (`+1.42`, `FDR = 0.126`) ve `Adipocytokine signaling pathway` (`+1.34`, `FDR = 0.183`) pozitif eğilim, DNA hasarı/kromozom yoğunlaşması/mitoz yolakları ise güçlü negatif zenginleşme (`NES = -2.15` ile `-2.32`) göstermektedir.

---

## 5. RPPA Fosfoproteom Bulguları (İP2)

### 5.1. Obez (`n = 164`) vs. Normal (`n = 46`) Karşılaştırması

17 PI3K/AKT/mTOR/AMPK/PTEN belirteci içinde BH-FDR düzeltmesi sonrası `FDR < 0.05` geçen belirteç olmamakla birlikte, mTORC1 aşağı akış hedeflerinde tutarlı negatif yön (obezitede düşüş) gözlenmiştir:

* **`S6_pS240S244`:** `mean_Obese = -0.1728` vs. `mean_Normal = +0.1185` (`Cohen's d = -0.419`, `p = 0.0163`, `BH-FDR = 0.278`)
* **`X4EBP1` (total):** `mean_Obese = -0.1895` vs. `mean_Normal = -0.0350` (`Cohen's d = -0.325`, `p = 0.0562`, `BH-FDR = 0.478`)
* **`S6_pS235S236`** (`d = -0.202`, `p = 0.239`) ve **`X4EBP1_pT37T46`** (`d = -0.179`, `p = 0.456`) aynı yöndedir; `AKT_pS473` (`d = -0.024`), `AKT_pT308` (`d = +0.020`) ve `AMPKALPHA_pT172` (`d = +0.078`) BMI grupları arasında farksızdır.

### 5.2. GLP1R Medyan Alt-Grup Analizi (`GLP1R_High` vs. `GLP1R_Low`, kesim = `1.035554`, `n = 209`)

GLP1R medyan grupları BMI tabakaları arasında tam dengelidir (`Obese`: 81 High / 82 Low [%49.7 / %50.3]; `Normal`: 23 High / 23 Low [%50.0 / %50.0]; Fisher `p = 1.0`).

| Tabaka | Belirteç | `GLP1R_High` Ort. | `GLP1R_Low` Ort. | Cohen's *d* | Mann-Whitney *p* | BH-FDR | Yön (`GLP1R_High`) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **`Obese_Only` (`81` vs. `82`)** | **`AKT_pS473`** | `0.7408` | `1.3301` | **`-0.510`** | **`0.00142`** | **`0.0241`** | **Anlamlı Düşük (`FDR < 0.05`)** |
| **`Obese_Only` (`81` vs. `82`)** | **`AKT_pT308`** | `0.6988` | `1.1940` | **`-0.478`** | **`0.00319`** | **`0.0271`** | **Anlamlı Düşük (`FDR < 0.05`)** |
| `Obese_Only` (`81` vs. `82`) | `P70S6K1` | `-0.1775` | `-0.0808` | `-0.283` | `0.0361` | `0.189` | Nominal Düşük |
| `Obese_Only` (`81` vs. `82`) | `S6_pS235S236` | `-0.2704` | `-0.0124` | `-0.339` | `0.0445` | `0.189` | Nominal Düşük |
| `Obese_Only` (`81` vs. `82`) | `S6_pS240S244` | `-0.2616` | `-0.0925` | `-0.249` | `0.0617` | `0.198` | Eğilim (Düşük) |
| `Obese_Only` (`81` vs. `82`) | `X4EBP1_pT37T46` | `-0.3568` | `-0.1697` | `-0.297` | `0.0707` | `0.198` | Eğilim (Düşük) |
| `Obese_Only` (`81` vs. `82`) | `PTEN` | `-0.1819` | `-0.3483` | `+0.247` | `0.0927` | `0.198` | Eğilim (Yüksek) |
| `Obese_Only` (`81` vs. `82`) | `AKT` (total) | `-0.1519` | `-0.1578` | `+0.015` | `0.5558` | `0.675` | Fark Yok (Kontrol) |
| `All_Matched` (`104` vs. `105`) | `AKT_pS473` | `0.8322` | `1.2496` | `-0.363` | `0.0148` | `0.206` | Nominal Düşük |
| `All_Matched` (`104` vs. `105`) | `AKT_pT308` | `0.7708` | `1.1109` | `-0.332` | `0.0242` | `0.206` | Nominal Düşük |
| `Normal_Only` (`23` vs. `23`) | `AKT_pS473` / `AKT_pT308` | `1.154` / `1.024` | `0.963` / `0.815` | `+0.173` / `+0.220` | `0.598` / `0.482` | `0.822` | Düşüş Yok |
| `Normal_Only` (`23` vs. `23`) | `X4EBP1_pT37T46` | `+0.0482` | `-0.3471` | `+0.667` | `0.0433` | `0.625` | Nominal Yüksek (Ters yön) |

---

## 6. Çoklu-Omik Sentez, Biyolojik Yorum ve Sınırlılıklar

* **Transkriptom–Fosfoproteom Uyumu ve Post-Translasyonel Ayrışma:** Obez tümörlerde `RPS6` mRNA (`log2FC = +0.242`, `p = 0.0153`) ve `KEGG Ribosome` (`NES = +3.07`) pozitif yönde seyrederken, kanonik `Hallmark mTORC1 Signaling` (`NES = -1.68`, `FDR = 0.0076`) ve fosforile `S6_pS240S244` (`d = -0.419`, `p = 0.016`) anlamlı/nominal olarak **düşüktür**. Bu tablo, obez endometrioid tümörlerin normal kilolu endometrioid tümörlere kıyasla daha düşük hücre döngüsü/mTORC1 proliferatif aktivitesi, buna karşın daha belirgin **hormon duyarlılığı (`PGR` ↑, `Estrogen Response Early` ↑), kronik inflamasyon (`IL-6/JAK/STAT3` ↑, `IFN-α/γ` ↑) ve inkretin reseptör yeniden modellenmesi (`GIPR` ↑)** sergilediğini göstermektedir.
* **GLP-1RA / Dual Agonist Translasyonel Yorumu:**
  1. `GIPR` ifadesinin obez endometrioid tümörlerde anlamlı artışı (`padj = 0.035`), yalnızca seçici GLP-1RA'ların değil, **dual GIP/GLP-1 reseptör agonistlerinin (örn. tirzepatid)** de obezite ilişkili endometrioid kanserde biyolojik olarak incelenmeye değer olduğunu düşündürmektedir.
  2. `GLP1R` bazal ifadesi tümör dokusunda düşük olmakla birlikte, **obez alt grupta yüksek endojen `GLP1R` ifadesinin anlamlı biçimde daha düşük AKT aktivasyonu (`pS473` ve `pT308`, `FDR < 0.03`) ve aşağı akış S6/p70S6K1 baskılanmasıyla** eşleşmesi, obez mikroçevreye özgü bir sinyal eksenine işaret etmektedir.
* **Metodolojik Sınırlılıklar (Tezde Şeffaf Raporlanmalı):**
  * TCGA-UCEC kesitsel ve gözlemsel bir kohorttur; hastaların farmakolojik GLP-1RA kullanım kaydı bulunmamakta, bulgular **endojen reseptör ifadesi ve obezite mikroçevresi** üzerinden hipotez üretmektedir.
  * `TCGA-UCEC.star_tpm.tsv.gz` verisi halihazırda `log2(TPM + 1)` ölçeğinde olduğundan `checkpoint0_veribirlestirme.py` içindeki `-0.001` dönüşümü sıfıra yakın değerleri monoton olarak `+1` kaydırmıştır; bu nedenle **medyan tabanlı bölünme ve sıra testleri (Mann-Whitney / log-rank) matematiksel olarak etkilenmezken**, ikili `GLP1R_detected` eşiği tüm örnekleri `1` olarak etiketlemiştir. Bu yüzden RPPA alt-grup doğrulaması **medyan bölünmesiyle (`ip2_rppa_glp1r_median.py`)** yapılmıştır.
  * Obese vs. Normal RPPA karşılaştırmasında `S6_pS240S244` nominal anlamlıdır (`p = 0.016`), ancak 17 testlik BH-FDR düzeltmesini geçmemektedir (`FDR = 0.278`); buna karşın `Obese_Only` GLP1R alt-grup analizinde `AKT_pS473` (`FDR = 0.024`) ve `AKT_pT308` (`FDR = 0.027`) çoklu test düzeltmesini geçmektedir.

---

## 7. Ekip Arkadaşının Sağkalım/ML İş Paketine (İP4) Hazır Bağlantı ve Önerilen Sunum Akışı

* **İP4'e Doğrudan Hipotez Köprüsü:** Bu rapordaki üç çoklu-omik bulgu — (i) obezitede **`GIPR` ve `PGR` artışı**, (ii) **`mTORC1 / S6_pS240S244` baskılanması** ve (iii) **`Obese_Only` grubunda `GLP1R_High` ile `AKT_pS473/pT308` baskılanması** — İP4'teki çok değişkenli Cox/LASSO-Cox modellerine **`BMI × GLP1R` etkileşim terimi**, **`GIPR` / `PGR`** ve eşleşmiş RPPA alt kohortunda **`AKT_pS473/pT308`** özniteliklerinin eklenmesi için doğrudan biyolojik gerekçe sağlamaktadır.
* **Önerilen 5 Slaytlık Sunum Akışı (İP2 + İP3):**
  1. *Kohort & Tasarım:* 282 endometrioid UCEC, kovaryat düzeltme (yaş, evre, derece, tümör saflığı) + RPPA eşleşmesi (`n = 210`).
  2. *DGE & 10 Reseptör Paneli:* `Volcano_Plot_Adjusted_Obese_vs_Normal.png` + `GIPR` (`padj = 0.035`) ve `PGR` (`padj = 0.040`) yükselişi.
  3. *Çoklu-Omik Sentez (Obese vs. Normal):* `MultiOmics_Pathway_RPPA_Panel.png` — `mTORC1 Signaling` (`NES = -1.68`) ↔ `S6_pS240S244` (`d = -0.419`) uyumu + `IL-6/JAK/STAT3` / `IFN` immün aktivasyonu.
  4. *Ana Alt-Grup Bulgusu (Obese × GLP1R):* `RPPA_Obese_GLP1R_AKT_Subgroup.png` — `AKT_pS473` (`FDR = 0.024`) ve `AKT_pT308` (`FDR = 0.027`) baskılanması (total AKT sabit).
  5. *Translasyonel Çıkarım & İP4 Geçişi:* Dual GIP/GLP-1 agonistleri perspektifi + sağkalım/ML entegrasyonu.
