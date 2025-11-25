
### ====================================== PCA =================================================
D <- beta_values_matched[, -1]                   
D <- as.data.frame(lapply(D, as.numeric))       
D <- as.matrix(D)

## Remove not good probes
keep_noNA <- colSums(is.na(D)) == 0              
D <- D[, keep_noNA, drop = FALSE]

keep_var  <- apply(D, 2, var) > 0              
D <- D[, keep_var, drop = FALSE]

## 3) PCA
pca <- prcomp(D, scale. = TRUE)                  
expl <- (pca$sdev^2 / sum(pca$sdev^2)) * 100
cat("Explained variance: PC1 =", round(expl[1],1), "%; PC2 =", round(expl[2],1), "%\n") #Explained variance: PC1 = 97 %; PC2 = 1.1 %

## 4) Plot PC1 vs PC2 
plot(pca$x[,1], pca$x[,2],
     xlab = paste0("PC1 (", round(expl[1],1), "%)"),
     ylab = paste0("PC2 (", round(expl[2],1), "%)"),
     main = "",
     pch = 19)
text(pca$x[,1], pca$x[,2], labels = rownames(pca$x), pos = 3, cex = 0.7)

## 5) Outlier 
scores <- pca$x[, 1:2]
z <- scale(scores)           # standardize PC1 and PC2
dist2d <- sqrt(rowSums(z^2))                      
thr <- mean(dist2d) + 3*sd(dist2d)   # threshold 3 SD
outliers <- names(dist2d)[dist2d > thr]

cat("Possible outliers (>3 SD on PC1–PC2):\n") #NULL
print(outliers)

### ================================== Hierarchical clustering =====================================

beta_final <- beta_values_matched 


# Numeric matrix Samples x CpG
mat <- as.matrix(beta_final[, -1])

# distance = 1 - correlation
dist_matrix <- as.dist(1 - cor(mat, use = "pairwise.complete.obs"))

# clustering
hc <- hclust(dist_matrix, method = "average")

# plot
plot(hc, main = "",
     xlab = "", sub = "", cex = 0.7)
abline(h = 0.8, col = "red", lwd = 2)  # threshold 0.8
clusters <- cutree(hc, h = 0.8)

main_cluster <- which.max(table(clusters))

# Samples that are not in the main cluster (good samples should appear in one big cluster)
outliers <- names(clusters[clusters != main_cluster]) #0
print(outliers)


#======== Add missing values from sample sheet to the metadata ============================


