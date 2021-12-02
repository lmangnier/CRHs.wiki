# Preliminary Steps 
To build CRHs, you need to use the Activity-by-contact Score (Fulco et al. 2019). Please refer to: https://github.com/broadinstitute/ABC-Enhancer-Gene-Prediction to have deeper details on how using the ABC-Score. 

# Package dependencies
Before executing any code, please be sure that all necessary packages are installed.
```r
library(igraph)
library(GenomicRanges)
library(rtracklayer)
library(org.Hs.eg.db)
library(TxDb.Hsapiens.UCSC.hg19.knownGene)
library(ensembldb)
library(EnsDb.Hsapiens.v86)
```

# CRH construction
Since you obtained the output file from the ABC-Score, you should use **process.ABC** from _HiCrn.R_ Rscript. Basically, the function adds new columns (typeOf, startProm, endProm) and removes X chromosome contacts, since we focus on autosomal chromosomes.

```r
output_from_ABC = process.ABC("EnhancerPredictions.txt")
```

Now we have file in the right format, we are able to create CRHs.
```r
#If you need the pairs of promoters and distal elements in Pairs format 
pairs = Pairs.Enh.Prom.ABC(output_from_ABC)

#CRHs can be built from the following code line
graph_from_ABC = create.Crn(regul_promoters_Neu_iPSC, method="ABC")
#the return object is a igraph object, where 
```
