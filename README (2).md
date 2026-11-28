# Multi-Omics Epigenomic & Transcriptomic Modeling of Human Neural Differentiation

## Background & Objective
Human embryonic stem cell (hESC) differentiation into neural progenitors requires coordinated remodeling of chromatin accessibility, histone modifications, DNA methylation, and transcription factor binding prior to stable transcriptional activation.

In this project, I built an integrative multi-omics pipeline in Python using **ENCODE GRCh38** datasets to model regulatory dynamics during **H1 hESC-to-neural differentiation**, trained leak-free machine learning classifiers with SHAP explainability to predict differential gene expression strictly from epigenomic features, and validated cross-lineage generalization in an independent **H9 hESC** cohort.

## Workflow
1. **Multi-Omics Integration (`ENCODE GRCh38`, `pandas`, `numpy`):** Integrated bulk RNA-seq (`DESeq2` differential expression), chromatin accessibility (`ATAC-seq`), histone modifications (`H3K4me3`, `H3K27ac`, `H3K27me3`, `H3K4me1`), and DNA methylation (`WGBS`) across promoter and distal regulatory windows.
2. **Epigenomic-Transcriptomic Coupling & TF Network (`scipy`, `statsmodels`):** Quantified correlations between chromatin/methylation remodeling and log<sub>2</sub> fold changes (`|log2FC| >= 1.0`, `FDR < 0.05`) and mapped transcription factor motif enrichment across pluripotency and neuroectodermal gene programs.
3. **Explainable Predictive Modeling (`scikit-learn`, `SHAP`):** Trained a leak-free `HistGradientBoostingClassifier` exclusively on epigenomic features (stripping all expression-derived variables) to predict transcriptional activation vs. repression and ranked regulatory drivers via SHAP values.
4. **Independent Cross-Lineage Validation (`H9 hESC -> Neural`):** Evaluated cross-lineage transcriptional reproducibility and zero-shot classifier transfer on independent ENCODE H9 datasets (`ENCSR712BRU` vs. `ENCSR244ISQ`) after protein-coding quantile normalization.

## Key Findings
* **Coordinated Chromatin-Transcription Remodeling:** Neuroectodermal regulators (`PAX6`, `SOX1`, `SOX2`, `DCX`, `MAP2`, `NES`) gain active promoter/enhancer marks alongside transcriptional induction, whereas core pluripotency factors (`POU5F1`, `NANOG`, `ZFP42`, `DNMT3B`) undergo coordinated epigenetic silencing.
* **Cross-Lineage Reproducibility (H1 vs. H9):** Across **5,775 shared H1 DEGs**, expression changes replicate strongly in H9 neural differentiation (**Pearson r = 0.723**, `p < 1e-100`; **Spearman ρ = 0.740**; **84.8% directional concordance**).
* **Zero-Shot Epigenomic Transfer:** An H1-trained `HistGradientBoosting` model predicts gene regulation direction across **5,152 independent H9 DEGs** with **ROC-AUC = 0.833** and **PR-AUC = 0.844**.

## Repository Contents
* `03_Epigenomic_Differentiation.ipynb` — Complete Google Colab Python workflow
* `results/tables/encode_dataset_inventory.csv`
* `results/tables/encode_h1_h9_wtc11_catalog.csv`
* `results/tables/encode_h1_originated_catalog.csv`
* `results/tables/encode_provenance_manifest.csv`
* `results/tables/h1_deseq2_results.csv`
* `results/tables/h1_multiomics_master_table.csv`
* `results/tables/h1_neural_go_enrichment.csv`
* `results/tables/h1_shap_feature_importance.csv`
* `results/tables/h1_tf_motif_enrichment.csv`
* `results/tables/h9_cross_lineage_genes.csv`
* `results/tables/h9_independent_validation_metrics.csv`
* `results/tables/h9_validation_summary.csv`
* `results/tables/ml_chromosome_holdout_metrics.csv`
* `figures/` — High-resolution (300 DPI) multi-panel figures (Figures 1–7)

## Figures

### Figure 1: RNA-Seq Transcriptional Remodeling
![Figure 1: RNA-Seq Transcriptional Remodeling](figures/Figure1_RNAseq_Transcriptional_Remodeling.png)

### Figure 2: Chromatin & Histone Remodeling
![Figure 2: Chromatin & Histone Remodeling](figures/Figure2_Chromatin_Histone_Remodeling.png)

### Figure 3: Whole-Genome Bisulfite Sequencing (WGBS) Methylation Remodeling
![Figure 3: Whole-Genome Bisulfite Sequencing (WGBS) Methylation Remodeling](figures/Figure3_WGBS_Methylation_Remodeling.png)

### Figure 4: Multi-Omics Epigenomic-Transcriptomic Integration
![Figure 4: Multi-Omics Epigenomic-Transcriptomic Integration](figures/Figure4_MultiOmics_Integration.png)

### Figure 5: Transcription Factor Motif & Regulatory Network
![Figure 5: Transcription Factor Motif & Regulatory Network](figures/Figure5_TF_Motif_Regulatory_Network.png)

### Figure 6: Chromosome-Holdout Machine Learning & Epigenomic Feature Attribution
![Figure 6: Chromosome-Holdout Machine Learning & Epigenomic Feature Attribution](figures/Fig6_Chromosome_Holdout_ML_300dpi.png)

### Figure 7: Independent Cross-Lineage Validation in H9 Embryonic Stem Cells
![Figure 7: Independent Cross-Lineage Validation in H9 Embryonic Stem Cells](figures/Fig7_Independent_H9_Validation_300dpi.png)

