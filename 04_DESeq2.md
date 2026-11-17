cd ../
mkdir deseq2
cd deseq2

i want to do this in an R script on isaac rather than the R application, so im modifying the environment to have the necessary packages

```
conda install -c conda-forge -c bioconda \
r-base \
r-tidyverse \
bioconductor-tximport \
bioconductor-genomicfeatures \
bioconductor-txdbmaker \
r-pheatmap \
bioconductor-deseq2 \
bioconductor-apeglm \
bioconductor-enhancedvolcano \
r-ggpubr
```

`nano deseq.r`

```