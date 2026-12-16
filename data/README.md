# data/

Expected layout (all files public; see scripts/36_download_gse303271.py and the GEO accessions):

```
data/
  GSE159676_input/            expression matrix + series matrix
  OPRGs.csv                   498 oxidative-phosphorylation-related genes
  T4_deconv_GSE159676.csv     published cell-type fractions for the 33 discovery samples
  GSE247128_RAW/              per-sample 10x matrices
  visium/                     Visium sections (GSM7845914-17 PSC; GSM7697868-71 normal)
  genesets/                   kegg.gmt, reactome.gmt (MSigDB)
  TCGA_CHOL/                  TCGA-CHOL clinical and RNA-seq tables
  GSE303271/                  GSE303271 raw counts (download script included)
```

Large objects (the Seurat atlas) are rebuilt by scripts/09_scrna_qc2.R from GSE247128_RAW.
