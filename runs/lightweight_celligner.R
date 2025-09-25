# lightweight_celligner.R
# This script runs the Celligner method to integrate two datasets (e.g., cell lines and tumors) without requiring the full package installation.
# It includes all necessary functions and parameters inline.
# Dependencies are installed if missing.
# Usage: Source this script and call run_Celligner_light with paths to your data files.

# Step 1: Install and load required packages
# The following code block installs required CRAN and Bioconductor packages if they are missing.
# It is commented out to prevent automatic installation when sourcing this script.
# Uncomment if you want the script to handle package installation automatically.

# cran_packages <- c('tidyverse', 'reshape2', 'plyr', 'data.table', 'Seurat', 'pdist', 'FNN', 'irlba', 'magrittr')
# bioconductor_packages <- c('limma', 'batchelor', 'BiocParallel')

# install_if_missing <- function(packages, repo = 'cran') {
#   # Identify which packages are not yet installed
#   new_packages <- packages[!(packages %in% installed.packages()[, 'Package'])]
#   if (length(new_packages)) {
#     if (repo == 'cran') {
#       # Install missing CRAN packages
#       install.packages(new_packages)
#     } else if (repo == 'bioc') {
#       # Install BiocManager if not already installed, then install missing Bioconductor packages
#       if (!requireNamespace('BiocManager', quietly = TRUE)) install.packages('BiocManager')
#       BiocManager::install(new_packages)
#     }
#   }
# }

# install_if_missing(cran_packages, 'cran')
# install_if_missing(bioconductor_packages, 'bioc')

# Load libraries
library(tidyverse)
library(reshape2)
library(plyr)
library(data.table)
library(Seurat)
library(pdist)
library(FNN)
library(irlba)
library(magrittr)
library(limma)
library(batchelor)
library(BiocParallel)

# Step 2: Define global parameters
celligner_global <- list(
  n_genes = 'all', # set to 'all' to use all protein coding genes found in both datasets
  umap_n_neighbors = 10, # num nearest neighbors used to create UMAP plot
  umap_min_dist = 0.5, # min distance used to create UMAP plot
  mnn_k_CL = 5, # number of nearest neighbors of tumors in the cell line data
  mnn_k_tumor = 50, # number of nearest neighbors of cell lines in the tumor data
  top_DE_genes_per = 1000, # differentially expressed genes with a rank better than this is in the cell line or tumor data
  # are used to identify mutual nearest neighbors in the MNN alignment step
  remove_cPCA_dims = c(1,2,3,4), # which cPCA dimensions to regress out of the data
  distance_metric = 'euclidean', # distance metric used for the UMAP projection
  mod_clust_res = 5, # resolution parameter used for clustering the data
  mnn_ndist = 3, # ndist parameter used for MNN
  n_PC_dims = 70, # number of PCs to use for dimensionality reduction
  reduction.use = 'umap', # 2D projection used for plotting
  fast_cPCA = 10 # to run fast cPCA (approximate the cPCA eigenvectors instead of calculating all) set this to a value >= 4
)

# Function to adjust parameters for small datasets
adjust_params_for_small_data <- function(exp_mat1, exp_mat2) {
  n_samples <- nrow(exp_mat1) + nrow(exp_mat2)
  n_genes <- min(ncol(exp_mat1), ncol(exp_mat2))
  max_dims <- min(n_samples - 1, n_genes - 1)
  
  # Only adjust parameters if dataset is actually small
  if (n_samples < 200) {
    cat("Small dataset detected (", n_samples, " samples), adjusting parameters...\n")
    
    # Adjust for small datasets
    celligner_global$n_PC_dims <<- max(2, max_dims - 1)
    celligner_global$fast_cPCA <<- min(celligner_global$fast_cPCA, max_dims - 1)
    celligner_global$remove_cPCA_dims <<- 1:min(4, max_dims - 1)
    celligner_global$umap_n_neighbors <<- min(celligner_global$umap_n_neighbors, n_samples - 2)
    celligner_global$mnn_k_tumor <<- min(celligner_global$mnn_k_tumor, nrow(exp_mat2) - 1)
    celligner_global$mnn_k_CL <<- min(celligner_global$mnn_k_CL, nrow(exp_mat1) - 1)
    
    # Ensure minimum values for very small datasets
    celligner_global$umap_n_neighbors <<- max(2, celligner_global$umap_n_neighbors)
    celligner_global$mnn_k_tumor <<- max(1, celligner_global$mnn_k_tumor)
    celligner_global$mnn_k_CL <<- max(1, celligner_global$mnn_k_CL)
    
    # Adjust clustering resolution for small datasets to avoid too many clusters
    celligner_global$mod_clust_res <<- 0.5  # Lower resolution for smaller datasets
    
    cat("Adjusted parameters for small dataset: n_PC_dims =", celligner_global$n_PC_dims, 
        ", umap_n_neighbors =", celligner_global$umap_n_neighbors, "\n")
  } else {
    cat("Large dataset detected (", n_samples, " samples), using default parameters.\n")
  }
}

# Step 3: Define helper functions

# check for NAs in the expression data and remove samples with NAs
check_NAs <- function(mat) {
  if(length(which(is.na(rowSums(mat))==T))>0) {
    warning('Removing sample(s) due to NAs in the data')
    mat <- mat[!is.na(rowSums(mat)),]
  }
  return(mat)
}

# Estimate linear-model stats for a matrix of data with respect to a group of phenotype variables
# using limma with empirical Bayes moderated F-stats for p-values
run_lm_stats_limma_group <- function (mat, phenos, covars = NULL, weights = NULL, target_type = 'Gene',
          limma_trend = FALSE)
{
  require(limma)
  require(magrittr)
  require(tibble)
  require(plyr)
  require(dplyr)
  udata <- rownames(mat) %>% intersect(rownames(phenos))
  if (!is.null(covars)) {
    udata %<>% intersect(rownames(covars))
  }
  form <- as.formula(paste('~', paste0(colnames(phenos), collapse = ' + ')))
  design <- model.matrix(form, data = phenos[udata, , drop = F])
  if (!is.null(covars)) {
    covars <- data.frame(covars)
    form <- as.formula(paste('~', paste0(colnames(covars),
                                         collapse = ' + ')))
    Cdesign <- model.matrix(form, data = covars[udata, ,
                                                drop = F])
    Cdesign <- Cdesign[, setdiff(colnames(Cdesign), '(Intercept)'),
                       drop = FALSE]
    stopifnot(length(intersect(colnames(Cdesign), colnames(design))) ==
                0)
    design %<>% cbind(Cdesign)
  }
  if (!is.null(weights)) {
    if (is.matrix(weights)) {
      weights <- t(weights[udata, ])
    }
    else {
      weights <- weights[udata]
    }
  }
  design <- design[, colSums(design) > 2, drop = FALSE]
  targ_coefs <- setdiff(colnames(design), '(Intercept)')
  fit <- limma::lmFit(t(mat[udata, ]), design, weights = weights)
  fit <- limma::eBayes(fit, trend = limma_trend)
  targ_coef <- which(colnames(design) %in% targ_coefs)
  results <- limma::topTable(fit, coef = targ_coef, number = Inf,
                             sort.by = 'F', genelist = colnames(mat))
  results %<>% tibble::rownames_to_column(var = target_type)
  results %<>% magrittr::set_colnames(revalue(colnames(.), c(AveExpr = 'Avg',
                                                   F = 'F_stat', P.Value = 'p.value', adj.P.Val = 'q.value'))) %>%
    na.omit() %>% dplyr::select(-ProbeID)
  return(results)
}

# Define run_lm_stats_limma for two-group comparison (modeled after group version)
run_lm_stats_limma <- function(mat, pheno, covars = NULL, weights = NULL, target_type = 'Gene', limma_trend = FALSE) {
  # pheno is a vector of group labels (two groups)
  require(limma)
  require(magrittr)
  require(tibble)
  require(dplyr)
  
  udata <- intersect(rownames(mat), names(pheno))
  phenos <- data.frame(group = factor(pheno[udata]))
  form <- ~ group
  design <- model.matrix(form, data = phenos)
  if (!is.null(covars)) {
    covars <- data.frame(covars[udata, , drop = FALSE])
    form_cov <- as.formula(paste('~', paste0(colnames(covars), collapse = ' + ')))
    Cdesign <- model.matrix(form_cov, data = covars)
    Cdesign <- Cdesign[, setdiff(colnames(Cdesign), '(Intercept)'), drop = FALSE]
    design <- cbind(design, Cdesign)
  }
  if (!is.null(weights)) {
    if (is.matrix(weights)) {
      weights <- t(weights[udata, ])
    } else {
      weights <- weights[udata]
    }
  }
  fit <- limma::lmFit(t(mat[udata, ]), design, weights = weights)
  fit <- limma::eBayes(fit, trend = limma_trend)
  results <- limma::topTable(fit, coef = 'group2', number = Inf, sort.by = 't', genelist = colnames(mat)) # Assuming second level is '2'
  results %<>% tibble::rownames_to_column(var = target_type)
  results %<>% rename(t_stat = t, p.value = P.Value, q.value = adj.P.Val, Avg = AveExpr) %>%
    na.omit()
  return(results)
}

# Run contrastive principal components analysis, first removing average cluster expression, to
# estimate the average intra-cluster covariance. If pc_dims = NULL, all cPCs are calculated. Faster cPCA can be run by setting pc_dims to a
# value >=4 and approximating just those cPCs.
run_cPCA_analysis <- function(TCGA_dat, CCLE_dat, tumor_cluster_df, CL_cluster_df, pc_dims=NULL) {
  tumor_clust_avgs <- get_cluster_averages(TCGA_dat, tumor_cluster_df)
  CL_clust_avgs <- get_cluster_averages(CCLE_dat, CL_cluster_df)

  TCGA_subtype_ms <- TCGA_dat - tumor_clust_avgs[tumor_cluster_df$seurat_clusters,]
  CCLE_subtype_ms <- CCLE_dat - CL_clust_avgs[CL_cluster_df$seurat_clusters,]

  TCGA_cov <- cov(TCGA_subtype_ms)
  CCLE_cov <- cov(CCLE_subtype_ms)

  if(!is.null(pc_dims)) {
    cov_diff_eig <- irlba::prcomp_irlba(TCGA_cov - CCLE_cov, n = pc_dims)
  } else {
    cov_diff_eig <- eigen(TCGA_cov - CCLE_cov)
  }
  return(cov_diff_eig)
}

# calculate the average expression per cluster
get_cluster_averages <- function(mat, cluster_df) {
  n_clusts <- nlevels(cluster_df$seurat_clusters)
  clust_avgs <- matrix(NA, nrow = n_clusts, ncol = ncol(mat)) %>%
    magrittr::set_colnames(colnames(mat)) %>%
    magrittr::set_rownames(levels(cluster_df$seurat_clusters))
  for (ii in levels(cluster_df$seurat_clusters)) {
    clust_avgs[ii,] <- colMeans(mat[cluster_df$seurat_clusters == ii,], na.rm=T)
  }
  return(clust_avgs)
}

# Mutual nearest neighbors correction. Modification of the scran::fastMNN (https://github.com/MarioniLab/scran).
# Allows for separate k values per dataset, and simplifies some of the IO and doesn't use PCA reduction
modified_mnnCorrect <- function(ref_mat, targ_mat, k1 = 20, k2 = 20,
                            ndist = 3, subset_genes = NULL) {
  if (is.null(subset_genes)) {
    subset_genes <- colnames(ref_mat)
  }

  # Safety checks
  if (nrow(ref_mat) < 2 || nrow(targ_mat) < 2) {
    warning("Insufficient samples for MNN correction, returning original data")
    return(list(corrected = targ_mat, pairs = data.frame()))
  }
  
  # Ensure subset_genes exist in both datasets
  subset_genes <- intersect(subset_genes, colnames(ref_mat))
  subset_genes <- intersect(subset_genes, colnames(targ_mat))
  
  if (length(subset_genes) < 10) {
    warning("Too few common genes for MNN correction, returning original data")
    return(list(corrected = targ_mat, pairs = data.frame()))
  }

  tryCatch({
    sets <- batchelor::findMutualNN(ref_mat[, subset_genes],
                                    targ_mat[, subset_genes],
                                    k1 = k2, k2 = k1,
                                    BPPARAM = BiocParallel::SerialParam())
    
    if (length(sets$first) == 0) {
      warning("No mutual nearest neighbors found, returning original data")
      return(list(corrected = targ_mat, pairs = data.frame()))
    }
    
    mnn_pairs <- as.data.frame(sets) %>%
      dplyr::mutate(ref_ID = rownames(ref_mat)[first],
             targ_ID = rownames(targ_mat)[second],
             pair = seq(nrow(.))) %>%
      dplyr::select(-first, -second)

    # Estimate the overall batch vector.
    ave.out <- .average_correction(ref_mat, sets$first, targ_mat, sets$second)
    overall.batch <- colMeans(ave.out$averaged)

    #remove variation along the overall batch vector
    ref_mat <- .center_along_batch_vector(ref_mat, overall.batch)
    targ_mat <- .center_along_batch_vector(targ_mat, overall.batch)

    # Recompute correction vectors and apply them.
    re.ave.out <- .average_correction(ref_mat, sets$first, targ_mat, sets$second)
    targ_mat <- .tricube_weighted_correction(targ_mat, re.ave.out$averaged, re.ave.out$second, k=k2, ndist=ndist, subset_genes, BPPARAM=BiocParallel::SerialParam())

    final <- list(corrected = targ_mat,
                  pairs = mnn_pairs)
    return(final)
  }, error = function(e) {
    warning("MNN correction failed, returning original data: ", e$message)
    return(list(corrected = targ_mat, pairs = data.frame()))
  })
}

# Computes correction vectors for each MNN pair, and then averages them for each MNN-involved cell in the second batch.
# Copied from dev version of scran (2018-10-28), with slight modifications as noted https://github.com/MarioniLab/scran
.average_correction <- function(refdata, mnn1, curdata, mnn2)
  # Computes correction vectors for each MNN pair, and then
  # averages them for each MNN-involved cell in the second batch.
{
  corvec <- refdata[mnn1,,drop=FALSE] - curdata[mnn2,,drop=FALSE]
  corvec <- rowsum(corvec, mnn2)
  npairs <- table(mnn2)
  stopifnot(identical(names(npairs), rownames(corvec)))
  corvec <- unname(corvec)/as.vector(npairs)
  list(averaged=corvec, second=as.integer(names(npairs)))
}

# Projecting along the batch vector, and shifting all samples to the center within each batch.
# This removes any variation along the overall batch vector within each matrix.
.center_along_batch_vector <- function(mat, batch.vec)
  # Projecting along the batch vector, and shifting all cells to the center _within_ each batch.
  # This removes any variation along the overall batch vector within each matrix.
{
  batch.vec <- batch.vec/sqrt(sum(batch.vec^2))
  batch.loc <- as.vector(mat %*% batch.vec)
  central.loc <- mean(batch.loc)
  mat <- mat + outer(central.loc - batch.loc, batch.vec, FUN='*')
  return(mat)
}

# Computing tricube-weighted correction vectors for individual samples,
# using the nearest neighbouring samples involved in MNN pairs.
# Modified to use FNN rather than queryKNN for nearest neighbor finding
.tricube_weighted_correction <- function(curdata, correction, in.mnn, k=20, ndist=3, subset_genes, BNPARAM=NULL, BPPARAM=BiocParallel::SerialParam())
  # Computing tricube-weighted correction vectors for individual cells,
  # using the nearest neighbouring cells _involved in MNN pairs_.
  # Modified to use FNN rather than queryKNN for nearest neighbor finding
{
  cur.uniq <- curdata[in.mnn,,drop=FALSE]
  safe.k <- min(k, nrow(cur.uniq))
  
  # Additional safety checks to prevent segfaults
  if (safe.k <= 0 || nrow(cur.uniq) <= 0 || length(subset_genes) <= 0) {
    warning("Insufficient data for tricube correction, returning original data")
    return(curdata)
  }
  
  # Ensure subset_genes exist in both datasets
  subset_genes <- intersect(subset_genes, colnames(cur.uniq))
  subset_genes <- intersect(subset_genes, colnames(curdata))
  
  if (length(subset_genes) <= 0) {
    warning("No common genes for tricube correction, returning original data")
    return(curdata)
  }
  
  tryCatch({
    closest <- FNN::get.knnx(cur.uniq[, subset_genes, drop=FALSE], 
                            query=curdata[, subset_genes, drop=FALSE], 
                            k=safe.k)
    weighted.correction <- .compute_tricube_average(correction, closest$nn.index, closest$nn.dist, ndist=ndist)
    curdata + weighted.correction
  }, error = function(e) {
    warning("FNN error in tricube correction, returning original data: ", e$message)
    return(curdata)
  })
}

# Centralized function to compute tricube averages.
# Bandwidth is set at 'ndist' times the median distance, if not specified.
.compute_tricube_average <- function(vals, indices, distances, bandwidth=NULL, ndist=3)
  # Centralized function to compute tricube averages.
  # Bandwidth is set at 'ndist' times the median distance, if not specified.
{
  if (is.null(bandwidth)) {
    middle <- ceiling(ncol(indices)/2L)
    mid.dist <- distances[,middle]
    bandwidth <- mid.dist * ndist
  }
  bandwidth <- pmax(1e-8, bandwidth)

  rel.dist <- distances/bandwidth
  rel.dist[rel.dist > 1] <- 1 # don't use pmin(), as this destroys dimensions.
  tricube <- (1 - rel.dist^3)^3
  weight <- tricube/rowSums(tricube)

  output <- 0
  for (kdx in seq_len(ncol(indices))) {
    output <- output + vals[indices[,kdx],,drop=FALSE] * weight[,kdx]
  }

  if (is.null(dim(output))) {
    matrix(0, nrow(vals), ncol(vals))
  } else {
    output
  }
}

# Step 4: Define methods functions (simplified for local files, no Taiga)

# load expression and annotation files for cell lines and tumors (simplified for local files)
load_data <- function(cell_line_exp_path, cell_line_ann_path, tumor_exp_path, tumor_ann_path, hgnc_path) {
  # Load cell line data
  CCLE_mat <- read.csv(cell_line_exp_path, row.names = 1, check.names = FALSE) %>% as.matrix()
  CCLE_ann <- read.csv(cell_line_ann_path, stringsAsFactors = FALSE)
  if (!all(c('sampleID', 'lineage', 'subtype', 'type') %in% colnames(CCLE_ann))) {
    warning('Cell line annotation missing columns, using defaults')
    CCLE_ann <- data.frame(sampleID = rownames(CCLE_mat), lineage = NA, subtype = NA, type = 'CL')
  }

  # Load tumor data
  TCGA_mat <- read.csv(tumor_exp_path, row.names = 1, check.names = FALSE) %>% as.matrix()
  TCGA_ann <- read.csv(tumor_ann_path, stringsAsFactors = FALSE)
  if (!all(c('sampleID', 'lineage', 'subtype', 'type') %in% colnames(TCGA_ann))) {
    warning('Tumor annotation missing columns, using defaults')
    TCGA_ann <- data.frame(sampleID = rownames(TCGA_mat), lineage = NA, subtype = NA, type = 'tumor')
  }

  # Load HGNC (for functional genes)
  hgnc.complete.set <- read.csv(hgnc_path, stringsAsFactors = FALSE)

  # Subset to common samples and genes
  common_cls <- intersect(rownames(CCLE_mat), CCLE_ann$sampleID)
  CCLE_mat <- CCLE_mat[common_cls, ]
  CCLE_ann <- CCLE_ann[match(common_cls, CCLE_ann$sampleID), ]

  common_tumors <- intersect(rownames(TCGA_mat), TCGA_ann$sampleID)
  TCGA_mat <- TCGA_mat[common_tumors, ]
  TCGA_ann <- TCGA_ann[match(common_tumors, TCGA_ann$sampleID), ]

  # Check NAs
  TCGA_mat <- check_NAs(TCGA_mat)
  CCLE_mat <- check_NAs(CCLE_mat)

  # Subset to functional genes
  if ('locus_group' %in% colnames(hgnc.complete.set)) {
    func_genes <- filter(hgnc.complete.set, locus_group %in% c('protein-coding gene'))$ensembl_gene_id
  } else {
    # If locus_group is missing (e.g., in simplified test data), assume all genes are functional
    warning('locus_group column missing in HGNC data; assuming all genes are protein-coding for this run.')
    func_genes <- hgnc.complete.set$ensembl_gene_id
  }
  genes_used <- intersect(colnames(TCGA_mat), colnames(CCLE_mat))
  genes_used <- intersect(genes_used, func_genes)

  TCGA_mat <- TCGA_mat[, genes_used]
  CCLE_mat <- CCLE_mat[, genes_used]

  return(list(TCGA_mat = TCGA_mat, TCGA_ann = TCGA_ann, CCLE_mat = CCLE_mat, CCLE_ann = CCLE_ann, hgnc = hgnc.complete.set))
}

# calculate the average gene expression and variance
calc_gene_stats <- function(dat, hgnc) {
  common_genes <- intersect(colnames(dat$TCGA_mat), colnames(dat$CCLE_mat))

  # Detect symbol column
  symbol_col <- intersect(c('symbol', 'hgnc_symbol'), colnames(hgnc))[1]
  if (is.na(symbol_col)) {
    stop('No symbol column found in HGNC data. Expected "symbol" or "hgnc_symbol".')
  }

  hgnc.complete.set <- hgnc %>%
    filter(ensembl_gene_id %in% common_genes) %>%
    dplyr::select(Gene = ensembl_gene_id, Symbol = !!sym(symbol_col))
  hgnc.complete.set <- hgnc.complete.set[!duplicated(hgnc.complete.set$Gene), ]
  rownames(hgnc.complete.set) <- hgnc.complete.set$Gene
  hgnc.complete.set <- hgnc.complete.set[common_genes, ]

  gene_stats <- data.frame(
    Tumor_SD = apply(dat$TCGA_mat, 2, sd, na.rm = T),
    CCLE_SD = apply(dat$CCLE_mat, 2, sd, na.rm = T),
    Tumor_mean = colMeans(dat$TCGA_mat, na.rm = T),
    CCLE_mean = colMeans(dat$CCLE_mat, na.rm = T),
    Gene = common_genes,
    stringsAsFactors = F
  ) %>%
    dplyr::mutate(max_SD = pmax(Tumor_SD, CCLE_SD, na.rm = T)) # add avg and max SD per gene

  gene_stats <- left_join(hgnc.complete.set, gene_stats, by = 'Gene')

  return(gene_stats)
}

# create Seurat object of expression data and annotations and run dimensionality reduction.
# Dimensionality reductions will be run with the parameters (n_PC_dims, umap_n_neighbors, umap_min_dist, distance_metric) specified in celligner_global.
create_Seurat_object <- function(exp_mat, ann, type = NULL) {
  seu_obj <- Seurat::CreateSeuratObject(t(exp_mat),
    min.cells = 0,
    min.features = 0,
    meta.data = ann %>%
      magrittr::set_rownames(ann$sampleID)
  )
  if (!is.null(type)) {
    seu_obj@meta.data$type <- type
  }
  
  # Normalize the data first (required for newer Seurat versions)
  seu_obj <- Seurat::NormalizeData(seu_obj, verbose = FALSE)
  
  # mean center the data, important for PCA
  seu_obj <- Seurat::ScaleData(seu_obj, features = rownames(Seurat::GetAssayData(seu_obj)), do.scale = F, verbose = FALSE)

  # Ensure npcs is less than the minimum dimension and not too large a percentage
  n_features <- nrow(Seurat::GetAssayData(seu_obj, layer = "data"))
  n_cells <- ncol(Seurat::GetAssayData(seu_obj, layer = "data"))
  max_pcs <- min(n_features, n_cells) - 1
  # Limit to 50% of max possible to avoid SVD warnings
  max_pcs_safe <- max(2, floor(max_pcs * 0.5))
  npcs_to_use <- min(celligner_global$n_PC_dims, max_pcs_safe)
  
  seu_obj %<>% Seurat::RunPCA(
    assay = 'RNA',
    features = rownames(Seurat::GetAssayData(seu_obj, layer = "data")),
    npcs = npcs_to_use, verbose = F
  )

  seu_obj %<>% Seurat::RunUMAP(
    assay = 'RNA', dims = 1:npcs_to_use,
    reduction = 'pca',
    n.neighbors = celligner_global$umap_n_neighbors,
    min.dist = celligner_global$umap_min_dist,
    metric = celligner_global$distance_metric, verbose = F
  )

  return(seu_obj)
}

# cluster data in seurat object, using default Seurat clustering method. Clsuters data
# within PCA space using the number of dimensions provided in celligner_global$n_PC_dims (default is 70)
cluster_data <- function(seu_obj) {
  # Get the actual number of PCs computed
  n_pcs <- ncol(Seurat::Embeddings(seu_obj, reduction = 'pca'))
  
  seu_obj <- Seurat::FindNeighbors(seu_obj,
    reduction = 'pca',
    dims = 1:n_pcs,
    k.param = 20,
    verbose = FALSE
  )

  # Try clustering with error handling
  tryCatch({
    seu_obj %<>% Seurat::FindClusters(
      resolution = celligner_global$mod_clust_res
    )
    seu_obj@meta.data$cluster <- seu_obj@meta.data$seurat_clusters
  }, error = function(e) {
    warning("Clustering failed, using single cluster for all samples: ", e$message)
    seu_obj@meta.data$seurat_clusters <- factor(rep("0", ncol(seu_obj)))
    seu_obj@meta.data$cluster <- seu_obj@meta.data$seurat_clusters
  })

  return(seu_obj)
}

# find genes that are differentially expressed between clusters within the expression data
find_differentially_expressed_genes <- function(seu_obj) {
  if (nrow(Seurat::GetAssayData(seu_obj, assay = 'RNA', layer = 'scale.data')) == 0) {
    stop('Seurat object does not have expression data at scale.data, run create_Seurat_object first')
  }
  if (!'seurat_clusters' %in% colnames(seu_obj@meta.data)) {
    stop('Seurat object does not contain the column seurat_clusters, run cluster_data first')
  }
  n_clusts <- nlevels(seu_obj@meta.data$seurat_clusters)
  if (n_clusts > 2) {
    cur_DE_genes <- run_lm_stats_limma_group(
      t(Seurat::GetAssayData(seu_obj, assay = 'RNA', layer = 'scale.data')),
      seu_obj@meta.data %>% dplyr::select(seurat_clusters),
      limma_trend = TRUE
    ) %>%
      dplyr::select(Gene, gene_stat = F_stat)
  } else if (n_clusts == 2) {
    cur_DE_genes <- run_lm_stats_limma(
      t(Seurat::GetAssayData(seu_obj, assay = 'RNA', layer = 'scale.data')),
      seu_obj@meta.data$cluster,
      limma_trend = TRUE
    ) %>%
      dplyr::mutate(gene_stat = abs(t_stat)) %>%
      dplyr::select(Gene, gene_stat)
  } else {
    cur_DE_genes <- data.frame(Gene = colnames(seu_obj), gene_stat = NA)
  }

  return(cur_DE_genes)
}

# run contrastive principal components analysis.
# Set pc_dims to a value >= 4 to run fast cPCA by just calculating the top contrastive principle components
run_cPCA <- function(TCGA_obj, CCLE_obj, pc_dims = NULL) {
  if (nrow(Seurat::GetAssayData(TCGA_obj, assay = 'RNA', layer = 'scale.data')) == 0) {
    stop('TCGA seurat object does not have expression data at scale.data, run create_Seurat_object first')
  }
  if (nrow(Seurat::GetAssayData(CCLE_obj, assay = 'RNA', layer = 'scale.data')) == 0) {
    stop('CCLE seurat object does not have expression data at scale.data, run create_Seurat_object first')
  }
  cov_diff_eig <- run_cPCA_analysis(t(Seurat::GetAssayData(TCGA_obj, assay = 'RNA', layer = 'scale.data')),
    t(Seurat::GetAssayData(CCLE_obj, assay = 'RNA', layer = 'scale.data')),
    TCGA_obj@meta.data, CCLE_obj@meta.data,
    pc_dims = pc_dims
  )
  return(cov_diff_eig)
}

# run MNN batch correction to align data to a reference dataset
run_MNN <- function(CCLE_cor, TCGA_cor, k1 = celligner_global$mnn_k_tumor, k2 = celligner_global$mnn_k_CL, ndist = celligner_global$mnn_ndist,
                    subset_genes) {
  mnn_res <- modified_mnnCorrect(CCLE_cor, TCGA_cor,
    k1 = k1, k2 = k2, ndist = ndist,
    subset_genes = subset_genes
  )

  return(mnn_res)
}

# calculate the correlation between cell line and tumor samples in the Celligner aligned data
calc_tumor_CL_cor <- function(Celligner_aligned_data, Celligner_info) {
  tumors_samples <- dplyr::filter(Celligner_info, type == 'tumor')$sampleID
  cl_samples <- dplyr::filter(Celligner_info, type == 'CL')$sampleID
  tumor_CL_cor <- cor(t(Celligner_aligned_data[tumors_samples, ]), t(Celligner_aligned_data[cl_samples, ]),
    use = 'pairwise'
  )


  return(tumor_CL_cor)
}

# Main function to run Celligner (simplified)
run_Celligner_light <- function(cell_line_exp_path, cell_line_ann_path, tumor_exp_path, tumor_ann_path, hgnc_path, save_output = NULL) {
  dat <- load_data(cell_line_exp_path, cell_line_ann_path, tumor_exp_path, tumor_ann_path, hgnc_path)
  
  # Adjust parameters for small datasets
  adjust_params_for_small_data(dat$CCLE_mat, dat$TCGA_mat)

  gene_stats <- calc_gene_stats(dat, dat$hgnc)

  comb_ann <- rbind(
    dat$TCGA_ann %>% dplyr::select(sampleID, lineage, subtype) %>%
      dplyr::mutate(type = 'tumor'),
    dat$CCLE_ann %>% dplyr::select(sampleID, lineage, subtype) %>%
      dplyr::mutate(type = 'CL')
  )

  TCGA_obj <- create_Seurat_object(dat$TCGA_mat, dat$TCGA_ann, type = 'tumor')
  CCLE_obj <- create_Seurat_object(dat$CCLE_mat, dat$CCLE_ann, type = 'CL')

  TCGA_obj <- cluster_data(TCGA_obj)
  CCLE_obj <- cluster_data(CCLE_obj)

  tumor_DE_genes <- find_differentially_expressed_genes(TCGA_obj)
  CL_DE_genes <- find_differentially_expressed_genes(CCLE_obj)

  DE_genes <- full_join(tumor_DE_genes, CL_DE_genes, by = 'Gene', suffix = c('_tumor', '_CL')) %>%
    mutate(
      tumor_rank = dplyr::dense_rank(-gene_stat_tumor),
      CL_rank = dplyr::dense_rank(-gene_stat_CL),
      best_rank = pmin(tumor_rank, CL_rank, na.rm = T)
    ) %>%
    dplyr::left_join(gene_stats, by = 'Gene')

  # take genes that are ranked in the top 1000 from either dataset, used for finding mutual nearest neighbors
  DE_gene_set <- DE_genes %>%
    dplyr::filter(best_rank < celligner_global$top_DE_genes_per) %>%
    .[['Gene']]

  cov_diff_eig <- run_cPCA(TCGA_obj, CCLE_obj, celligner_global$fast_cPCA)

  if (is.null(celligner_global$fast_cPCA)) {
    cur_vecs <- cov_diff_eig$vectors[, celligner_global$remove_cPCA_dims, drop = FALSE]
  } else {
    cur_vecs <- cov_diff_eig$rotation[, celligner_global$remove_cPCA_dims, drop = FALSE]
  }

  # clear unused objects
  rm(TCGA_obj)
  rm(CCLE_obj)
  gc()

  rownames(cur_vecs) <- colnames(dat$TCGA_mat)
  TCGA_cor <- resid(lm(t(dat$TCGA_mat) ~ 0 + cur_vecs)) %>% t()
  CCLE_cor <- resid(lm(t(dat$CCLE_mat) ~ 0 + cur_vecs)) %>% t()

  # clear unused objects
  rm(dat)
  gc()

  mnn_res <- run_MNN(CCLE_cor, TCGA_cor,
    k1 = celligner_global$mnn_k_tumor, k2 = celligner_global$mnn_k_CL, ndist = celligner_global$mnn_ndist,
    subset_genes = DE_gene_set
  )

  combined_mat <- rbind(mnn_res$corrected, CCLE_cor)

  comb_obj <- create_Seurat_object(combined_mat, comb_ann)
  comb_obj <- cluster_data(comb_obj)

  Celligner_res <- Seurat::Embeddings(comb_obj, reduction = 'umap') %>%
    as.data.frame() %>%
    magrittr::set_colnames(c('UMAP_1', 'UMAP_2')) %>%
    tibble::rownames_to_column(var = 'sampleID') %>%
    dplyr::left_join(comb_obj@meta.data, by = 'sampleID')

  # Plotting (optional)
  celligner_plot <- ggplot(Celligner_res, aes(UMAP_1, UMAP_2)) +
    geom_point(alpha = 0.7, aes(color = type)) +
    theme_classic()

  print(celligner_plot)

  if (!is.null(save_output)) {
    dir.create(save_output, showWarnings = FALSE)
    write.csv(combined_mat, file.path(save_output, 'aligned_data.csv'))
    write.csv(Celligner_res, file.path(save_output, 'aligned_info.csv'))
  }

  return(comb_obj)
}

# Example usage:
# run_Celligner_light('path/to/cl_exp.csv', 'path/to/cl_ann.csv', 'path/to/tumor_exp.csv', 'path/to/tumor_ann.csv', 'path/to/hgnc.csv', save_output = 'output_dir')

# -------------------------------
# Test data to check script
# -------------------------------

# Create larger, more realistic test expression matrices and annotation tables
# These will be written to temporary CSV files and used to test the script end-to-end

# Set seed for reproducibility
set.seed(123)

# Create more realistic gene names and sample IDs
test_genes <- paste0("ENSG", sprintf("%06d", 1:10000))  # 10000 genes
cl_samples <- paste0("CL_", sprintf("%03d", 1:500))     # 500 cell lines
tumor_samples <- paste0("TUMOR_", sprintf("%04d", 1:1000))  # 1000 tumors

# Create tissue types for more realistic simulation
tissue_types <- c("lung", "breast", "colon", "skin", "liver", "pancreas", "brain", "ovary")

# Create random expression data with some tissue-specific patterns
cl_exp <- matrix(rnorm(500 * 10000, mean = 5, sd = 2), nrow = 500, ncol = 10000,
                 dimnames = list(cl_samples, test_genes))
tumor_exp <- matrix(rnorm(1000 * 10000, mean = 6, sd = 2), nrow = 1000, ncol = 10000,
                    dimnames = list(tumor_samples, test_genes))

# Add some tissue-specific expression patterns (first 8 tissue types show differences)
for (i in 1:length(tissue_types)) {
  tissue_genes <- ((i-1)*20 + 1):(i*20)
  # Add tissue-specific expression for cell lines (about 62-63 samples per tissue type)
  cl_start <- ((i-1)*62 + 1)
  cl_end <- min(i*62, length(cl_samples))
  if (cl_start <= length(cl_samples)) {
    cl_exp[cl_samples[cl_start:cl_end], tissue_genes] <- 
      cl_exp[cl_samples[cl_start:cl_end], tissue_genes] + rnorm((cl_end-cl_start+1)*20, mean = 1, sd = 0.5)
  }
  
  # Add tissue-specific expression for tumors (about 125 samples per tissue type)
  tumor_start <- ((i-1)*125 + 1)
  tumor_end <- min(i*125, length(tumor_samples))
  if (tumor_start <= length(tumor_samples)) {
    tumor_exp[tumor_samples[tumor_start:tumor_end], tissue_genes] <- 
      tumor_exp[tumor_samples[tumor_start:tumor_end], tissue_genes] + rnorm((tumor_end-tumor_start+1)*20, mean = 1, sd = 0.5)
  }
}

# Create annotation data frames with more realistic tissue distributions
cl_ann <- data.frame(
  sampleID = cl_samples,
  type = "CL",
  lineage = rep(tissue_types, length.out = 500),
  subtype = paste0(rep(tissue_types, length.out = 500), "_subtype"),
  stringsAsFactors = FALSE
)

tumor_ann <- data.frame(
  sampleID = tumor_samples,
  type = "tumor",
  lineage = rep(tissue_types, length.out = 1000),
  subtype = paste0(rep(tissue_types, length.out = 1000), "_subtype"),
  stringsAsFactors = FALSE
)

# Create a more realistic HGNC mapping table
hgnc <- data.frame(
  ensembl_gene_id = test_genes,
  symbol = paste0("GENE", sprintf("%04d", 1:10000)),
  locus_group = c(
    rep("protein-coding gene", 8000),      # 8000 protein-coding genes
    rep("non-coding RNA", 1000),           # 1000 non-coding RNAs
    rep("pseudogene", 1000)                # 1000 pseudogenes
  ),
  stringsAsFactors = FALSE
)

# Write test data to temporary CSV files
cl_exp_file <- tempfile("cl_exp_", fileext = ".csv")
cl_ann_file <- tempfile("cl_ann_", fileext = ".csv")
tumor_exp_file <- tempfile("tumor_exp_", fileext = ".csv")
tumor_ann_file <- tempfile("tumor_ann_", fileext = ".csv")
hgnc_file <- tempfile("hgnc_", fileext = ".csv")

# Write expression matrices (samples as rows, genes as columns)
write.csv(cl_exp, cl_exp_file, row.names = TRUE)
write.csv(tumor_exp, tumor_exp_file, row.names = TRUE)
# Write annotation and HGNC tables
write.csv(cl_ann, cl_ann_file, row.names = FALSE)
write.csv(tumor_ann, tumor_ann_file, row.names = FALSE)
write.csv(hgnc, hgnc_file, row.names = FALSE)

# Run the Celligner pipeline on the test data
# The output will be saved in a temporary directory
test_output_dir <- tempfile("celligner_test_output_")
dir.create(test_output_dir, showWarnings = FALSE)

# Add a comment to explain the test run
# This will check that the script runs end-to-end on small synthetic data
cat("Running Celligner test with synthetic data...\n")
test_result <- run_Celligner_light(
  cl_exp_file,
  cl_ann_file,
  tumor_exp_file,
  tumor_ann_file,
  hgnc_file,
  save_output = test_output_dir
)
cat("Test run complete. Output saved to:", test_output_dir, "\n")
