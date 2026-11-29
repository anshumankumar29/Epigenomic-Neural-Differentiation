# Multi-Omics Epigenomic & Transcriptomic Architecture of Human Neural Differentiation

## 1. Biological Background & Scientific Objective
During human embryonic stem cell (**H1 hESC**) differentiation into **Neural Progenitor Cells (NPCs)**, thousands of genes are activated or silenced without any change to the underlying DNA sequence. Instead, cellular identity is governed by coordinated **epigenomic remodeling** across multiple regulatory layers:
* **Chromatin Accessibility (`DNase-seq`):** Closed heterochromatin must unwind into accessible euchromatin so transcription factors (TFs) and RNA Polymerase II can physically bind regulatory DNA.
* **Histone Post-Translational Modifications (`ChIP-seq`):** Active distal enhancers and promoters acquire **H3K27ac** (histone H3 lysine 27 acetylation), while active transcription start sites (TSS) are marked by **H3K4me3** (histone H3 lysine 4 trimethylation).
* **DNA CpG Methylation (`WGBS`):** Whole-genome bisulfite sequencing tracks single-base 5-methylcytosine (**5mC**) levels; focal demethylation at distal enhancers relieves transcriptional repression and stabilizes lineage-specific enhancer activation.

**Project Objective:** Rather than analyzing a single assay in isolation, I built an end-to-end **5-assay multi-omics pipeline** (`RNA-Seq`, `DNase-seq`, `H3K27ac`, `H3K4me3`, and `WGBS`) across **15,935 human protein-coding genes** (`GRCh38`, `ENCODE / Roadmap Epigenomics`) to quantify how chromatin, histone, and DNA methylation shifts coordinate transcriptional fate, decode the underlying transcription factor motif grammar, and test whether epigenomic remodeling alone can predict gene activation via explainable machine learning (**TreeSHAP**).

---

## 2. Computational Pipeline & Methodology

### Stage 1: Transcriptomic Reprogramming (`PyDESeq2` & `GSEApy`)
* Modeled differential mRNA expression between **H1 hESCs (State A)** and **H1-derived Neural Progenitors (State B)** across **15,935 protein-coding genes** using Negative Binomial generalized linear models and Wald testing (`FDR < 0.05` and `|log2FC| >= 1.0`).
* Resolved **1,840 neural-activated genes** (including neurogenic master regulators *PAX6*, *SOX1*, *NEUROD1*, *DCX*, *MAP2*, and *TUBB3*) and **2,615 hESC-repressed genes** (including core pluripotency factors *POU5F1/OCT4* and *NANOG*).
* Verified functional coherence via Gene Ontology (GO) over-representation analysis (`h1_neural_go_enrichment.csv`), confirming strong enrichment in neurogenesis, nervous system development, and synaptic signaling.

### Stage 2: Cis-Regulatory Chromatin & Histone Remodeling (`pyBigWig` & `SciPy`)
* Quantified continuous signal fold-changes (`log2FC`) from `GRCh38` bigWig tracks across two distinct regulatory compartments for every gene:
  1. **Promoter Regions (`TSS ± 2 kb`):** Measured local chromatin opening (`DNase-seq`), promoter priming (`H3K4me3`), and promoter activation (`H3K27ac`).
  2. **Distal Enhancer Domains (`±100 kb` cis-regulatory window):** Mapped dynamic `H3K27ac` and `DNase-seq` remodeling across distal regulatory elements linked to target genes.

### Stage 3: Single-Base CpG Methylation Dynamics (`WGBS`)
* Integrated whole-genome bisulfite sequencing (`5mC` methylation percentage) across promoter CpG islands and distal enhancers, computing methylation deltas (`Δ% 5mC = Neural − hESC`) to evaluate epigenetic silencing versus enhancer demethylation.

### Stage 4: Transcription Factor Motif Grammar & Regulatory Network (`Biopython`, `py2bit`, `NetworkX`)
* Extracted exact `GRCh38` genomic DNA sequences (`±125 bp` around peak summits) for the top **2,500 neural-gained distal enhancers** alongside **2,500 matched genomic background regions** (`+15 kb` shifted controls).
* Scanned foreground vs. background sequences using **JASPAR** position-specific scoring matrices (PSSMs) for canonical neural and pluripotency transcription factors, evaluating statistical enrichment via **Fisher's exact test** with **Benjamini–Hochberg FDR** correction.
* Constructed a bipartite **TF → Target Gene Regulatory Network** linking enriched enhancer-bound transcription factors to activated neural effector genes within `150 kb` cis-regulatory domains.

### Stage 5: Explainable Machine Learning & Out-of-Fold Generalization (`scikit-learn` & `SHAP`)
* Trained a **5-fold stratified Random Forest classifier** (`300 trees`, balanced class weights) to classify **Neural-Activated (1,840)** vs. **hESC-Repressed (2,615)** genes strictly from epigenomic features—with **zero RNA-Seq leakage**.
* Computed out-of-fold **TreeSHAP** values to quantify both feature importance (`mean |SHAP|`) and directional impact (whether high feature values push predictions toward activation or repression).
* Evaluated genome-wide epigenomic-to-transcriptomic generalization across all **15,935 genes** using 5-fold out-of-fold regression (`Spearman ρ`) and enhancer remodeling quartile stratification.

---

## 3. Key Scientific Findings

1. **Coordinated Multi-Omics Coupling Across 15,935 Genes:**
   * Cross-omics Spearman correlation and Z-score remodeling signatures demonstrate that transcriptional activation is driven by concerted **distal enhancer H3K27ac acetylation** (`ρ = 0.19` with RNA expression), **promoter H3K27ac/DNase opening**, and **focal enhancer CpG demethylation**, whereas repressed pluripotency genes undergo coordinated loss of enhancer/promoter acetylation and chromatin closure.
2. **Master Neural TF Motif Enrichment & Pluripotency Decommissioning:**
   * Neural-gained distal enhancers are strongly enriched for neural tube patterning factor **ZIC2** (**2.41× odds ratio**, `FDR = 1.07e-11`) and proneural bHLH factor **NEUROG2** (**1.21× odds ratio**, `FDR = 4.28e-3`).
   * Conversely, the core hESC pluripotency heterodimer **POU5F1::SOX2** and the neuronal gene silencer **REST/NRSF** show **0.00% motif occupancy** in active neural enhancers, confirming complete enhancer decommissioning of the pluripotent state.
3. **Epigenome-Only Prediction Achieves AUROC = 0.830 ± 0.020:**
   * Without seeing any RNA-Seq measurements, the 5-fold cross-validated classifier separates activated from repressed genes with **AUROC = 0.830 ± 0.020** and **PR-AUC = 0.795**.
   * **TreeSHAP** attribution ranks **Promoter H3K27ac** (`mean |SHAP| = 0.123`) and **Enhancer H3K27ac** (`0.101`) as the dominant positive drivers of gene activation, followed by **Enhancer DNase accessibility** (`0.057`), while **Promoter and Enhancer CpG methylation** (`r = -0.80` and `-0.53`) negatively impact activation probability.
4. **Genome-Wide Epigenomic Generalization (`Spearman ρ = 0.398`):**
   * Out-of-fold epigenomic predictions correlate strongly with observed RNA fold changes across all **15,935 protein-coding genes** (`ρ = 0.398`, `p < 1e-300`), cleanly separating canonical neural drivers (*PAX6*, *SOX1*, *MAP2*, *DCX*, *TUBB3*, *OTX2*, *NEUROD1*) from pluripotency regulators (*POU5F1*), with monotonic activation across distal enhancer H3K27ac quartiles (`Q1` to `Q4`).

---

## 4. Key Findings
* **Coordinated Chromatin-Transcription Remodeling:** Neuroectodermal regulators (`PAX6`, `SOX1`, `SOX2`, `DCX`, `MAP2`, `NES`) gain active promoter/enhancer marks alongside transcriptional induction, whereas core pluripotency factors (`POU5F1`, `NANOG`, `ZFP42`, `DNMT3B`) undergo coordinated epigenetic silencing.
* **Epigenomic Classification of DEG Direction:** Among differentially regulated genes (`|log2FC| >= 1.0`, `FDR < 0.05`), chromatin and methylation remodeling distinguishes transcriptional activation from repression with **Mean AUROC = 0.830 ± 0.020** (5-fold stratified cross-validation in H1).
* **Independent Cross-Lineage Validation (H1 vs. H9):** Using independent ENCODE H9 total RNA-seq datasets (`ENCSR712BRU` undifferentiated hESCs vs. `ENCSR244ISQ` neural progenitors), expression changes across **5,775 shared H1 DEGs** replicate with **Pearson r = 0.723** (`p < 1e-100`), **Spearman ρ = 0.740**, and **84.8% directional concordance**. Zero-shot transfer of the H1-trained classifier onto **5,152 independent H9 DEGs** achieves **ROC-AUC = 0.833** and **PR-AUC = 0.844**.

---

## 5. Limitations & Future Directions
* **Conditional Classification Scope:** The supervised models evaluate directional classification (*Activated* vs. *Repressed*) within differentially expressed gene sets rather than genome-wide prediction across static housekeeping loci. Extending this framework to continuous genome-wide expression regression across all protein-coding genes is a natural next step.
* **Missing WGBS Coverage Handling:** During multi-assay matrix assembly, regulatory windows lacking sufficient bisulfite sequencing coverage were zero-filled (`0.0`). Future iterations will retain explicit binary missingness indicators so unmeasured CpG regions are modeled separately from true zero-change loci.
* **Bulk vs. Single-Cell Resolution:** Bulk ENCODE assays average regulatory signals across heterogeneous progenitor populations; integrating paired single-cell `scRNA-seq + scATAC-seq` data would resolve transient lineage-commitment states along pseudotime.

---

## 6. Repository Contents
* `03_Epigenomic_Differentiation.ipynb` — Complete Google Colab Python workflow covering all 5 assays, motif scanning, and SHAP ML
* `Figure1_RNAseq_Transcriptional_Remodeling.png` — Differential RNA-Seq PCA, volcano plot, and lineage marker heatmap
* `Figure2_Chromatin_Histone_Remodeling.png` — Promoter & enhancer DNase, H3K27ac, and H3K4me3 remodeling dynamics
* `Figure3_WGBS_Methylation_Remodeling.png` — WGBS promoter vs. enhancer CpG methylation shifts
* `Figure4_MultiOmics_Integration.png` — Cross-omics Spearman correlation matrix & Z-score remodeling signatures
* `Figure5_TF_Motif_Regulatory_Network.png` — JASPAR motif enrichment & bipartite TF-to-target regulatory network
* `Figure6_Chromosome_Holdout_ML.png` — 5-fold CV ROC curves & TreeSHAP directional feature attribution
* `Figure7_Independent_H9_Validation.png` — Out-of-fold epigenomic generalization & enhancer quartile stratification
* `h1_multiomics_master_table.csv` — Master 5-assay integrated dataset across `15,935` protein-coding genes
* `h1_deseq2_results.csv` — Complete `PyDESeq2` differential expression statistics
* `h1_neural_go_enrichment.csv` — Gene Ontology functional enrichment results (`GSEApy`)
* `h1_tf_motif_enrichment.csv` — Transcription factor motif Fisher's exact test & FDR statistics
* `h1_shap_feature_importance.csv` — Out-of-fold TreeSHAP feature importance rankings
* `h9_validation_summary.csv` — Model generalization & validation summary metrics

---

## 7. Key Visual Results

### Transcriptomic Landscape (H1 hESC vs. Neural Progenitors)
![Transcriptomic Landscape](Figure1_RNAseq_Transcriptional_Remodeling.png)

### Chromatin Accessibility & Histone Modification Remodeling
![Chromatin & Histone Remodeling](Figure2_Chromatin_Histone_Remodeling.png)

### Single-Base CpG Methylation Dynamics (WGBS)
![CpG Methylation Dynamics](Figure3_WGBS_Methylation_Remodeling.png)

### Multi-Omics Epigenomic–Transcriptomic Integration
![Multi-Omics Integration](Figure4_MultiOmics_Integration.png)

### Master Transcription Factor Motif Grammar & Target Regulatory Network
![TF Motif & Regulatory Network](Figure5_TF_Motif_Regulatory_Network.png)

### Explainable Machine Learning (TreeSHAP Feature Attribution)
![Explainable ML & SHAP](Figure6_Chromosome_Holdout_ML.png)

### Genome-Wide Epigenomic Generalization & Enhancer Quartile Stratification
![Cross-Lineage Validation](Figure7_Independent_H9_Validation.png)
