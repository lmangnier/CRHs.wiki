# Preliminary Steps 
To build CRHs, you need to use the Activity-by-contact Score (Fulco et al. 2019). Please refer to: https://github.com/broadinstitute/ABC-Enhancer-Gene-Prediction to have deeper details on how using the ABC-Score. 

# CRH construction
Since you obtained the output file from the ABC-Score similar to the following file:
```r
output_from_ABC = read.table("input_data/EnhancerPredictions.txt", header=T)
print(output_from_ABC)
```
