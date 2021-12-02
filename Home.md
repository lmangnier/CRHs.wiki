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
#the return object is a igraph object with bipartite networks
#You can use all the functions provided by igraph to analyze graph_from_ABC
```
You need to add membership (the CRH), where the promoter or distal element belongs to analyze CRHs in the right way.

```r
#Here we directly modify the data.frame, the column membership will be added
output_from_ABC = add.membership(graph_from_ABC , output_from_ABC)
```
# CRH analysis
Components can be generated with _igraph_ **components** function.
```r
components = components(graph_from_ABC)
#returns:
#no : the number of clusters
#csize: the size of clusters
#membership: the cluster to which each element belongs
```

Now if you need the number of unique promoters or distal elements per CRHs.
```r
#Number of unique promoters
N_prom_per_CRH = aggregate(TagetGene~membership, output_from_ABC , function(x) length(unique(x)))
#Number of unique distal elements
N_distal_per_CRH = aggregate(name~membership, output_from_ABC , function(x) length(unique(x)))
```
