
#' Pre-process gene expression data by doing quality control, batch effect removal (if desired), log-normalization (using the counts-per-10K approach as done in Seurat by default), and scaling
#'
#' A function to pre-process the data to get it ready for the BayesClint algorithm.
#' @param cnts list of gene count matrices across tissue samples, of dimensions number of genes by number of cells. Make sure both the rows and columns are labelled with gene names and cell names.
#' @param info list of spatial coordinates across tissue samples, of dimensions number of cells by number of coordinates.
#' @param cutoff_sample only retain quality cells with greater than cutoff_sample counts across genes
#' @param cutoff_feature only retain quality genes with at least cutoff_feature percent of cells with nonzero counts
#' @param doBatchCorrect Logical. Whether to perform batch effect adjustment with Seurat v3 (Stuart et al., 2019) to align expression data from different tissue samples.
#' @returns From the original input cnts, this function returns a list of pre-processed gene expression matrices, one for each tissue sample. Additionally, from the original input info, it returns the info that excludes cells removed through the quality control process.
#' @export
#' # See documentation for BayesClint_run
BayesClint_preprocess <- function(cnts, info, cutoff_sample = 100, cutoff_feature = 0.1,
                                  doBatchCorrect = F, doScaling = T, k.filter = 200) {

  Np <- length(cnts)

  # Quality Control ----
  pre_tdataList <- cnts # recall that tdataList generally refers to genes by cells, whereas dataList refers to cells by genes

  # subsetting out the low-quality cells.
  for (m in 1:Np) {
    section <- pre_tdataList[[m]]
    c2remove <- which(apply(section, 2, sum) < cutoff_sample)

    if (length(c2remove) > 0) {
      pre_tdataList[[m]] <- pre_tdataList[[m]][, -c2remove]
      info[[m]] <- info[[m]][-c2remove, ]
    }
  }



  # subsetting out the low-quality genes
  genes2remove <- c() # append elements into this vector, if not in it already
  for (m in 1:Np) {
    section <- pre_tdataList[[m]]
    g2remove <- which(apply(section, 1, function(x) mean(x == 0)) > (1 - cutoff_feature))
    genes2remove <- base::append(genes2remove, g2remove)
  }
  # eliminate duplicates
  genes2remove <- unique(genes2remove)

  if (length(genes2remove) > 0) {
    pre_tdataList <- lapply(pre_tdataList, function(section) {
      section <- section[-genes2remove, ]
    })
  }

  cnts <- pre_tdataList

  section_idx <- factor(rep(1:Np, times = sapply(cnts, ncol)))
  # ----



  # Batch effect removal, normalization, and scaling ----
  seuList <- list()
  for (i in 1:Np) {
    suppressWarnings(seuList[[i]] <- SeuratObject::CreateSeuratObject(counts = cnts[[i]], meta.data = info[[i]], project = paste0("section", i)))

    Seurat::Idents(seuList[[i]]) <- i
  }

  for (i in 1:length(seuList)) {
    seuList[[i]] <- Seurat::NormalizeData(seuList[[i]], verbose = FALSE)
    seuList[[i]] <- Seurat::FindVariableFeatures(seuList[[i]], selection.method = "vst",
                                                 nfeatures = 2000, verbose = FALSE)
  }

  if (Np > 1) {
    if (doBatchCorrect) {
      # find anchors
      anchors <- Seurat::FindIntegrationAnchors(object.list = seuList, k.filter = k.filter)
      # integrate data
      suppressWarnings(merged_obj <- Seurat::IntegrateData(anchorset = anchors))
      # switch to integrated assay. The variable features of this assay are automatically
      # set during IntegrateData
      Seurat::DefaultAssay(merged_obj) <- "integrated"
    } else {
      merged_obj <- merge(x = seuList[[1]], y = seuList[-1])
    }
  } else if (Np == 1) {
    merged_obj <- seuList[[1]]
  }

  # Run the standard workflow for visualization and clustering
  merged_obj <- Seurat::ScaleData(merged_obj, split.by = section_idx, verbose = FALSE)
  merged_obj <- Seurat::RunPCA(merged_obj, npcs = 30, verbose = FALSE)
  # ----



  obj_list <- Seurat::SplitObject(merged_obj, split.by = "ident")

  if (doScaling) {
    # I use the "scale.data" slot, corresponding to the z-scored/variance-stabilized data (done separately by tissue sample), rather than "counts" (un-normalized raw counts) or "data" (normalized counts)
    # it is equivalent to using the scale(., center = T, scale = T) on "data"
    dataList <- lapply(obj_list, function(x) t(as.matrix(Seurat::GetAssay(x)$scale.data)))
  } else {
    # I use the "data" slot, corresponding to the normalized counts, rather than "counts" (un-normalized raw counts) or "scale.data" (z-scored/variance-stabilized data)
    dataList <- lapply(obj_list, function(x) t(as.matrix(Seurat::GetAssay(x)$data)))
  }



  return(list(dataList = dataList, info = info))

}



# Internal helper for BayesClint_run's `init` argument validation: checks that x is a numeric
# matrix of the expected dimension, stopping with an informative message if not.
.bayesclint_check_matrix_dim <- function(x, nrow, ncol, name) {
  if (!is.matrix(x) || !is.numeric(x) || !all(dim(x) == c(nrow, ncol))) {
    stop(sprintf("`init$%s` must be a numeric matrix of dimension %d x %d.", name, nrow, ncol))
  }
}



#' Running the BayesClint MCMC algorithm
#'
#' This function performs the Markov Chain Monte Carlo sampling for the BayesClint model.
#' As shown in Examples, the BayesClint pipeline begins with inputting the data into BayesClint_preprocess;
#' then, the pre-processed data is inputted into BayesClint_run; finally, the MCMC output from BayesClint_run
#' is inputted into BayesClint_postprocess to get the final estimated cell type and spatial domain cluster labels,
#' as well as the estimated cell type compositions of each spatial domain.
#' @param dataList pre-processed dataset, like the one outputted by BayesClint_preprocess
#' @param info list of spatial coordinates across tissue samples, of dimensions number of cells by number of coordinates. This should be the info returned by the BayesClint_preprocess's quality control.
#' @param C number of cell types
#' @param K number of spatial domains
#' @param r number of components in the factor model
#' @param nbrsample number of MCMC iterations retained
#' @param burnin number of initial MCMC iterations discarded as burn-in
#' @param probvarsel prior probability for an entry in the factor loadings matrix to be nonzero
#' @param nc_quant_list the quantities used to compute the normalizing constant of the Potts model within the MCMC.
#' The nc_quant_list object will already be calculated within the BayesClint_run function;
#' however, since this step takes a long time, one can import nc_quant_list (pre-calculated by an earlier run of BayesClint_run)
#' through this argument to skip this computationally intensive step. However, if the nc_quant_list argument is set to NULL,
#' BayesClint_run will compute it and return it as one of the outputs.
#' @param chainNbr MCMC chain number. The default is 1 for one MCMC number 1. If you want to run N multiple MCMC chains, make a loop in R as for(i in 1:N) BayesClint_run(..., chainNbr=i)
#' @param init Optional named list of user-supplied initial values for the MCMC parameters, for any subset
#' of: `mu` (r x C matrix), `Sigma` (r x r symmetric positive-definite matrix), `zeta` (list of length Np of
#' integer vectors of cell-type labels in 1:C, one per tissue section, matching each section's number of
#' cells), `kappa` (list of length Np of integer vectors of spatial-domain labels in 1:K), `theta` (C x K
#' matrix, nonnegative, columns summing to 1), `beta` (length-Np numeric vector of Potts smoothness
#' parameters), `U` (list of length Np of n_m x r numeric matrices of latent factor scores), `A` (r x P
#' numeric matrix of factor loadings), `rhoest` (length-r logical/0-1 vector of component-selection
#' indicators), `Gam` (P x r logical/0-1 matrix of gene-within-component selection indicators), `ups2`
#' (Np x P matrix of strictly positive per-section per-gene error variances). Any element that is NULL or
#' omitted uses the same default initialization BayesClint_run has always used (random draws or fixed
#' constants); `init = NULL` (the default) reproduces prior behavior exactly. `A`, `rhoest`, and `Gam` are
#' drawn jointly in the underlying model (a spike-and-slab prior on the factor loadings) and must be
#' supplied together (all three or none).
#' @returns Returns the list of MCMC results from the BayesClint algorithm, and optionally the intermediary data file nc_quant_list. The elements of the list are described below.
#' \item{VarSelMean}{A row-vectorized, P (number of genes) by r matrix of the posterior probabilities of inclusion for each gene, within each component.}
#' \item{VarSelMeanGlobal}{A length-P vector of the posterior probabilities of inclusion for the genes across components.}
#' \item{zeta2mcmc}{MCMC samples of the cell type labels zeta}
#' \item{kappa2mcmc}{MCMC samples of the spatial domain labels kappa}
#' \item{mu2mcmc}{MCMC samples of the cell type means mu}
#' \item{theta2mcmc}{MCMC samples of the cell type compositions for each spatial domain, theta}
#' \item{beta2mcmc}{Potts parameter beta for each tissue sample}
#' @export
#' @examples
#' data("starmap_mpfc_subset")
#' cnts <- starmap_mpfc_subset$starmap_cnts
#' info <- starmap_mpfc_subset$starmap_info
#' preprocess_results <- BayesClint_preprocess(cnts, info, cutoff_sample = 100, cutoff_feature = 0.1,
#' doBatchCorrect = T, doScaling = T, k.filter = 50)
#' set.seed(1057)
#' run_results <- BayesClint_run(dataList = preprocess_results$dataList, info = preprocess_results$info,
#' C = 15, K = 4, r = 9,
#' nbrsample = 15000,
#' burnin = 6500,
#' probvarsel = 0.05,
#' nc_quant_list = NULL,
#' chainNbr = 1)
#' postprocess_results <- BayesClint_postprocess(run_results$zeta2mcmc,
#' run_results$kappa2mcmc,
#' run_results$mu2mcmc,
#' C = 15, K = 4)
#' # test the ARI performances (beware that this is hard-coded for the mPFC dataset)
#' true_zeta <- do.call("c", lapply(preprocess_results$info, function(section) section$c))
#' mclust::adjustedRandIndex(true_zeta, do.call("c", postprocess_results$zeta_est))
#' true_kappa <- do.call("c", lapply(preprocess_results$info, function(section) section$z))
#' mclust::adjustedRandIndex(true_kappa, do.call("c", postprocess_results$kappa_est))
#' @references Sheng, A., Chekouo, T., Safo, S. E. (2026). BayesClint: Bayesian multi-scale clustering and multi-sample integration with feature selection for spatial transcriptomics data.
BayesClint_run <- function(dataList, info, C, K, r, nbrsample, burnin, probvarsel, nc_quant_list = NULL, chainNbr = 1, init = NULL) {

  Np <- length(dataList)

  P <- unique(sapply(dataList, ncol))
  if (length(P) != 1) {
    stop("Each element of dataList must have a number of columns equal to the number of features.")
  }

  return_nc_quant_list <- FALSE
  if (is.null(nc_quant_list)) {
    return_nc_quant_list <- TRUE
  }



  # Spatial pre-processing ----
  xy <- lapply(info, function(info.i){
    as.matrix(info.i[, 1:2])
  }) # a list of spatial coordinates matrices

  Wtriplet_list <- vector(mode = "list", length = Np)
  Wbegfin_list <- vector(mode = "list", length = Np)
  edges_list <- vector(mode = "list", length = Np)

  for (m in 1:Np) {

    knn_obj <- spdep::knearneigh(xy[[m]], k = 4) # at least 4 neighbors
    nb_obj <- spdep::knn2nb(knn_obj, sym = T)
    W.quants <- common.Wcheckformat_from_nb(nb_obj)

    Wtriplet_list[[m]] <- W.quants$W.triplet
    Wbegfin_list[[m]] <- W.quants$W.begfin

    edge_mat <- W.quants$W.triplet[, 1:2]
    edge_mat_sorted <- t(apply(edge_mat, 1, sort))
    edges_list[[m]] <- edge_mat_sorted[!duplicated(edge_mat_sorted), ]

  }



  # skip below chunk if you've loaded in nc_quant_list already
  if (is.null(nc_quant_list)) {

    nc_quant_list <- vector(mode = "list", length = Np)

    for (i in 1:Np) {
      nc_quant_list[[i]] <- getNC_quantities(subbetas = seq(0, 4, by = 0.01), nvertex = nrow(xy[[i]]), ncolor = K, edges = edges_list[[i]], n = 1200, burn = 200)
    }

  }

  subbetas = seq(0, 4, by = 0.01)

  # Calculate pth-order polynomial interpolations
  p_order <- 10
  M_vec <- 1:Np

  interp_coef_mat <- matrix(NA, nrow = p_order + 1, ncol = Np)
  colnames(interp_coef_mat) <- paste0("M", M_vec)
  row.names(interp_coef_mat) <- paste0("coeff", 0:p_order)

  BETA <- matrix(subbetas, length(subbetas), p_order, byrow = F)
  pow <- matrix(1:p_order, length(subbetas), p_order, byrow = T)
  X <- BETA^pow

  for (m in 1:Np) {

    coeff <- lm(nc_quant_list[[m]][, 1] ~ X)$coef
    interp_coef_mat[, m] <- coeff

  }
  # ----



  # Running the MCMC ----
  IndicVar <- 0;

  n <- NULL;
  for (i in 1:Np){
    n[i]=nrow(dataList[[i]])
  }
  datasets=do.call("rbind", dataList)

  if (nbrsample<=20){
    stop("Please specify a larger number of MCMC iterations")
  }

  if (is.null(r)){ # could rbind the datasets and do one PCA truncation instead
    mysvd=lapply(1:Np, function(i)  svd(dataList[[i]]))
    mysumsvd=lapply(1:Np, function(i) cumsum(mysvd[[i]]$d)/max(cumsum(mysvd[[i]]$d))*100)
    KMax=max(unlist(lapply(1:Np, function(i) min(which(mysumsvd[[i]]>=80, arr.ind = TRUE))))) #chooses maximum from Np cumulative proportions
    r=min(KMax+1,10)
  }



  # Validate and assemble user-supplied initial values, falling back to the existing default
  # initialization (random draws / fixed constants) for any element that's NULL or omitted ----
  allowed_init_names <- c("mu", "Sigma", "zeta", "kappa", "theta", "beta",
                          "U", "A", "rhoest", "Gam", "ups2")

  if (!is.null(init)) {
    if (!is.list(init) || (length(init) > 0 && is.null(names(init)))) {
      stop("`init` must be a named list (or NULL). See ?BayesClint_run for its expected elements.")
    }
    unknown <- setdiff(names(init), allowed_init_names)
    if (length(unknown) > 0) {
      stop(sprintf("Unrecognized element(s) in `init`: %s. Allowed elements are: %s.",
                  paste(unknown, collapse = ", "), paste(allowed_init_names, collapse = ", ")))
    }
  }
  get_init <- function(nm) if (is.null(init)) NULL else init[[nm]]

  # mu (r x C)
  mu_init <- get_init("mu")
  if (is.null(mu_init)) {
    EstMat1 <- matrix(rnorm(r*C), nrow = r, ncol = C)
  } else {
    .bayesclint_check_matrix_dim(mu_init, r, C, "mu")
    EstMat1 <- mu_init
  }

  # Sigma (r x r), symmetric positive-definite
  Sigma_init <- get_init("Sigma")
  if (is.null(Sigma_init)) {
    EstMat2 <- diag(r)
  } else {
    .bayesclint_check_matrix_dim(Sigma_init, r, r, "Sigma")
    if (max(abs(Sigma_init - t(Sigma_init))) > 1e-8) {
      stop("`init$Sigma` must be symmetric.")
    }
    if (inherits(try(chol(Sigma_init), silent = TRUE), "try-error")) {
      stop("`init$Sigma` must be positive definite (Cholesky decomposition failed).")
    }
    EstMat2 <- Sigma_init
  }

  # zeta (list of Np integer vectors, values in 1:C, length n[i])
  zeta_init <- get_init("zeta")
  if (is.null(zeta_init)) {
    EstIMat1 <- lapply(1:Np, function(i) sample(1:C, size = n[i], replace = TRUE))
  } else {
    if (!is.list(zeta_init) || length(zeta_init) != Np) {
      stop(sprintf("`init$zeta` must be a list of length Np (%d), one label vector per tissue section.", Np))
    }
    for (i in 1:Np) {
      if (length(zeta_init[[i]]) != n[i]) {
        stop(sprintf("`init$zeta[[%d]]` must have length %d (the number of cells in section %d).", i, n[i], i))
      }
      if (!all(zeta_init[[i]] %in% 1:C)) {
        stop(sprintf("`init$zeta[[%d]]` must contain only integer labels in 1:C (C = %d).", i, C))
      }
    }
    EstIMat1 <- lapply(zeta_init, as.integer)
  }

  # kappa (list of Np integer vectors, values in 1:K, length n[i])
  kappa_init <- get_init("kappa")
  if (is.null(kappa_init)) {
    EstIMat2 <- lapply(1:Np, function(i) sample(1:K, size = n[i], replace = TRUE))
  } else {
    if (!is.list(kappa_init) || length(kappa_init) != Np) {
      stop(sprintf("`init$kappa` must be a list of length Np (%d), one label vector per tissue section.", Np))
    }
    for (i in 1:Np) {
      if (length(kappa_init[[i]]) != n[i]) {
        stop(sprintf("`init$kappa[[%d]]` must have length %d (the number of cells in section %d).", i, n[i], i))
      }
      if (!all(kappa_init[[i]] %in% 1:K)) {
        stop(sprintf("`init$kappa[[%d]]` must contain only integer labels in 1:K (K = %d).", i, K))
      }
    }
    EstIMat2 <- lapply(kappa_init, as.integer)
  }

  # theta (C x K), nonnegative, columns summing to 1
  theta_init <- get_init("theta")
  if (is.null(theta_init)) {
    EstMat3 <- matrix(runif(C*K), nrow = C, ncol = K)
  } else {
    .bayesclint_check_matrix_dim(theta_init, C, K, "theta")
    if (any(theta_init < 0)) {
      stop("`init$theta` must be nonnegative.")
    }
    if (max(abs(colSums(theta_init) - 1)) > 1e-8) {
      stop("`init$theta`'s columns must each sum to 1 (theta[, k] is a probability distribution over cell types for spatial domain k).")
    }
    EstMat3 <- theta_init
  }

  # beta (length Np)
  beta_init <- get_init("beta")
  if (is.null(beta_init)) {
    beta_vec <- rep(1, Np)
  } else {
    if (length(beta_init) != Np) {
      stop(sprintf("`init$beta` must have length Np (%d).", Np))
    }
    beta_vec <- as.double(beta_init)
  }

  # U (list of Np matrices, n[i] x r) -- passed through to mcmcfn's U_init argument
  U_init <- get_init("U")
  if (!is.null(U_init)) {
    if (!is.list(U_init) || length(U_init) != Np) {
      stop(sprintf("`init$U` must be a list of length Np (%d), one n_m x r matrix per section.", Np))
    }
    for (i in 1:Np) {
      .bayesclint_check_matrix_dim(U_init[[i]], n[i], r, sprintf("U[[%d]]", i))
    }
  }

  # A / rhoest / Gam -- jointly drawn (spike-and-slab) in the underlying model, so these must be
  # supplied together (all three or none), passed through to mcmcfn's A_init/rhoest_init/Gam_init
  A_init <- get_init("A"); rhoest_init <- get_init("rhoest"); Gam_init <- get_init("Gam")
  supplied_coupled <- c(!is.null(A_init), !is.null(rhoest_init), !is.null(Gam_init))
  if (any(supplied_coupled) && !all(supplied_coupled)) {
    stop("`init$A`, `init$rhoest`, and `init$Gam` are jointly drawn in the underlying model and must be supplied together (all three or none).")
  }
  if (all(supplied_coupled)) {
    .bayesclint_check_matrix_dim(A_init, r, P, "A")
    if (length(rhoest_init) != r) {
      stop(sprintf("`init$rhoest` must have length r (%d).", r))
    }
    if (!is.matrix(Gam_init) || !all(dim(Gam_init) == c(P, r))) {
      stop(sprintf("`init$Gam` must be a matrix of dimension P x r (%d x %d).", P, r))
    }
    rhoest_init <- as.logical(rhoest_init)
    Gam_init <- matrix(as.logical(Gam_init), nrow = P, ncol = r)
    for (l in 1:r) {
      if (!rhoest_init[l] && (any(Gam_init[, l]) || any(A_init[l, ] != 0))) {
        stop(sprintf("`init$rhoest[%d]` is FALSE but `init$Gam[,%d]` or `init$A[%d,]` has nonzero entries.", l, l, l))
      }
      if (any(A_init[l, !Gam_init[, l]] != 0)) {
        stop(sprintf("`init$A[%d,]` has nonzero entries where `init$Gam[,%d]` is FALSE.", l, l))
      }
    }
  }

  # ups2 (Np x P), strictly positive -- passed through to mcmcfn's ups2_init argument
  ups2_init <- get_init("ups2")
  if (!is.null(ups2_init)) {
    .bayesclint_check_matrix_dim(ups2_init, Np, P, "ups2")
    if (any(ups2_init <= 0)) {
      stop("`init$ups2` must be strictly positive (it is a variance).")
    }
  }

  ptm <- proc.time()[3]

  results <- mcmcfn(n = as.integer(n), P = as.integer(P), r = as.integer(r), Np = as.integer(Np), datasets = datasets, IndVar = as.integer(IndicVar), nbrsample = as.integer(nbrsample),
                    burninsample = as.integer(burnin), CompoSelMean = as.double(rep(0,r)), VarSelMean = as.double(rep(0,r*P)), VarSelMeanGlobal = as.double(rep(0,P)),
                    priorcompsel = c(1, 1), probvarsel = as.double(probvarsel),
                    C = C, EstMat1 = EstMat1,
                    EstMat2 = EstMat2,
                    EstIMat1 = EstIMat1,
                    K = K, EstIMat2 = EstIMat2,
                    EstMat3 = EstMat3,
                    Wtriplet_list = Wtriplet_list, Wbegfin_list = Wbegfin_list,
                    beta = beta_vec, interp_coef_mat = interp_coef_mat, chainNbr = chainNbr, streamline = T,
                    U_init = U_init, A_init = A_init, rhoest_init = rhoest_init, Gam_init = Gam_init,
                    ups2_init = ups2_init);

  timing <- proc.time()[3] - ptm

  results$timing <- timing
  # ----



  if (return_nc_quant_list) {
    return(list(VarSelMean = results$VarSelMean,
                VarSelMeanGlobal = results$VarSelMeanGlobal,
                zeta2mcmc = results$samples$zeta2mcmc,
                kappa2mcmc = results$samples$kappa2mcmc,
                mu2mcmc = results$samples$mu2mcmc,
                theta2mcmc = results$samples$theta2mcmc,
                beta2mcmc = results$samples$beta2mcmc,
                nc_quant_list = nc_quant_list))
  } else {
    return(list(VarSelMean = results$VarSelMean,
                VarSelMeanGlobal = results$VarSelMeanGlobal,
                zeta2mcmc = results$samples$zeta2mcmc,
                kappa2mcmc = results$samples$kappa2mcmc,
                mu2mcmc = results$samples$mu2mcmc,
                theta2mcmc = results$samples$theta2mcmc,
                beta2mcmc = results$samples$beta2mcmc))
  }

}



#' Post-process the posterior sampling results
#'
#' Post-process the posterior sampling results to address the label switching issue associated with
#' the sampling of cell type labels and spatial domain labels based on the ECR-1 algorithm, estimate
#' the cell type labels and spatial domain labels as the mode of all their posterior samples, and
#' estimate the cell type composition in each spatial domain based on the final estimates of cell type and
#' spatial domain labels.
#' @param zeta2mcmc MCMC samples of the cell type labels
#' @param kappa2mcmc MCMC samples of the spatial domain labels
#' @param mu2mcmc MCMC samples of the mu parameter
#' @param C number of cell types
#' @param K number of spatial domains
#' @returns Returns the estimated cell type and spatial domain cluster labels, that have been corrected for label switching.
#' Also returns the MCMC draws for mu that have been corrected for cell type label switching (if the original mu2mcmc is provided).
#' Also returns an estimate of the cell type compositions theta calculated on the basis of the corrected cluster labels.
#' @export
#' @examples
#' # See documentation for BayesClint_run
BayesClint_postprocess <- function(zeta2mcmc, kappa2mcmc,
                                   mu2mcmc = NULL,
                                   C, K) {

  n <- sapply(zeta2mcmc, nrow)
  Np <- length(zeta2mcmc)

  zeta_z <- t(do.call("rbind", zeta2mcmc))
  zeta_K <- C
  zeta_ls <- label.switching::label.switching(method = "ECR-ITERATIVE-1", z = zeta_z, K = zeta_K)

  kappa_z <- t(do.call("rbind", kappa2mcmc))
  kappa_K <- K
  kappa_ls <- label.switching::label.switching(method = "ECR-ITERATIVE-1", z = kappa_z, K = kappa_K)

  # estimate the cell type compositions theta on the basis of the permuted zeta and kappa
  theta_est <- prop.table(table(c(zeta_ls$clusters),
                                c(kappa_ls$clusters)),
                          margin = 2)
  theta_est[is.nan(theta_est)] <- 0 # corresponding to spatial domains with no elements

  # permute mu, if mu2mcmc object provided
  if (!is.null(mu2mcmc)) {
    permute_res <- label.switching::permute.mcmc(
      aperm(mu2mcmc, c(3, 2, 1)),
      zeta_ls$permutations$`ECR-ITERATIVE-1`)

    mu2mcmc <- aperm(permute_res$output, c(3, 2, 1)) # reversing the dimension reordering
  }

  # split the corrected labels back into their tissues
  zeta_est <- split(zeta_ls$clusters, rep(1:Np, times = n))
  kappa_est <- split(kappa_ls$clusters, rep(1:Np, times = n))

  return(list(zeta_est = zeta_est, kappa_est = kappa_est,
              mu2mcmc = mu2mcmc, theta_est = theta_est))

}



#' Generate datasets as featured in BayesClint manuscript
#'
#' This function allows the user to generate datasets from any of the scenarios included in the manuscript
#' @param f_idx The index of the row of the simulation results tables (e.g. Table 2) in the manuscript corresponding to the desired scenario. For example, f_idx = 9 corresponds to the scenario with N = 3, irregular theta composition, total number of genes = 200, and number of differentiating genes = 40.
#' @returns Returns a dataset generated according to one of the scenarios in the manuscript, in the form of a list. Below are the elements of the list:
#' \item{simver_expr}{a list of matrices (dimension number of genes by number of cells) of the natural log of the true Poisson rates for each gene and each cell, for all tissue samples.}
#' \item{simver_info}{a list of matrices (dimension number of cells by 4) of the x- and y-coordinates, and the true cell-type and spatial-domain labels, for all tissue samples.}
#' \item{U}{a list of matrices (dimension number of cells by number of factors) of the true factors corresponding to each cell, for all tissue samples.}
#' \item{Xcounts}{a list of matrices (dimension number of cells by number of genes) of the observed raw count for each gene and each cell, for all tissue samples. These are the data that the BayesClint algorithm will directly analyze, along with the x- and y- coordinates of the cells.}
#' @export
#' @examples
#' test_dataset1 <- simulate(f_idx = 1)
#' cnts <- lapply(test_dataset1$Xcounts, t)
#' info <- test_dataset1$simver_info
#' preprocess_results <- BayesClint_preprocess(cnts, info, cutoff_sample = 0, cutoff_feature = 0,
#'                                             doBatchCorrect = T, doScaling = T)
#' set.seed(1057)
#' # The below command takes about 15 minutes to run on the above simulated dataset.
#' run_results_sim <- BayesClint_run(dataList = preprocess_results$dataList, info = preprocess_results$info,
#'                                   C = 4, K = 4, r = 4,
#'                                   nbrsample = 15000,
#'                                   burnin = 6500,
#'                                   probvarsel = 0.05,
#'                                   nc_quant_list = NULL,
#'                                   chainNbr = 1)
#' postprocess_results <- BayesClint_postprocess(run_results_sim$zeta2mcmc,
#'                                               run_results_sim$kappa2mcmc,
#'                                               run_results_sim$mu2mcmc,
#'                                               C = 4, K = 4)
#' # test the ARI performances
#' true_zeta <- do.call("c", lapply(preprocess_results$info, function(section) section$zeta))
#' mclust::adjustedRandIndex(true_zeta, do.call("c", postprocess_results$zeta_est))
#' true_kappa <- do.call("c", lapply(preprocess_results$info, function(section) section$kappa))
#' mclust::adjustedRandIndex(true_kappa, do.call("c", postprocess_results$kappa_est))
#' @references Sheng, A., Chekouo, T., Safo, S. E. (2026). BayesClint: Bayesian multi-scale clustering and multi-sample integration with feature selection for spatial transcriptomics data.
simulate <- function(f_idx = 9) {

  C <- 4 # number of cell types

  K <- 4 # number of spatial domains

  r <- 4 # number of components

  active_perc <- 0.40 # percentage of active genes (whether differentiating or not)

  # num_MCs <- 50

  fdr <- 0.05

  n <- c(1080, 1080, 1080)



  # Making factor_df consisting of all 16 scenarios

  factor_df <- data.frame(Np = integer(), theta_type = character(), P = integer(), num_deg = integer(),
                          stringsAsFactors = FALSE)

  # Setting parameters specific to a simulation scenario
  ctr <- 1
  for (Np in c(1, 3)) {
    for (theta_type in c("arb", "reg")) {
      for (P in c(200, 1000)) {
        for (num_deg in c(40, 80)) {

          # factor_string <- paste0("Np", Np, "_theta", theta_type, "_P", P, "_numdeg", num_deg)
          # print(factor_string)

          factor_df[ctr, ] <- list(Np = Np, theta_type = theta_type, P = P, num_deg = num_deg)

          ctr <- ctr + 1

        }
      }
    }
  }



  # cell proportions used. Go along the lines of BASS, with four scenarios
  theta <- matrix(0, nrow = C, ncol = K)

  if (theta_type == "reg") {

    prop <- c(0.8, 0.1, 0.1)

    map_k2c <- function(k)
    {
      dplyr::case_when(
        k == 1 ~ c(1, 2, 3),
        k == 2 ~ c(2, 3, 4),
        k == 3 ~ c(3, 4, 1),
        k == 4 ~ c(4, 1, 2)
      )
    }

    for (k in 1:K) {

      theta[map_k2c(k), k] <- prop

    }

  } else if (theta_type == "arb") {

    theta1 <- c(0.2, 0.3, 0.3, 0.2)
    theta2 <- c(0.6, 0.1, 0.1, 0.2)
    theta3 <- c(0.05, 0.05, 0.4, 0.5)
    theta4 <- c(0, 0.7, 0.15, 0.15)

    theta <- cbind(theta1, theta2, theta3, theta4)

  }



  factor_row <- factor_df[f_idx, ]

  Np <- factor_row$Np

  theta_type <- factor_row$theta_type

  P <- factor_row$P

  num_deg <- factor_row$num_deg

  factor_string <- paste0("Np", Np, "_theta", theta_type, "_P", P, "_numdeg", num_deg)



  # #### Setting the spatial domain boundaries, which will be constant throughout all simulations ----

  # the clusters determining the spatial domains
  kappa_grid_list <- vector(mode = "list", length = Np)



  if (Np == 1) {

    # Kappa, spatial domain labels
    kappa_mat1 <- rbind(cbind(matrix(1, nrow = 7, ncol = 4),
                              matrix(2, nrow = 7, ncol = 4),
                              matrix(3, nrow = 7, ncol = 4)), matrix(4, nrow = 3, ncol = 12))

    kappa_grid_list <- list(kappa_mat1)

  } else if (Np == 3) {

    # Kappa, spatial domain labels
    kappa_mat1 <- rbind(cbind(matrix(1, nrow = 7, ncol = 4),
                              matrix(2, nrow = 7, ncol = 4),
                              matrix(3, nrow = 7, ncol = 4)), matrix(4, nrow = 3, ncol = 12))

    kappa_mat2 <- rbind(matrix(1, nrow = 2, ncol = 12),
                        matrix(2, nrow = 2, ncol = 12),
                        cbind(matrix(2, nrow = 3, ncol = 3), matrix(3, nrow = 3, ncol = 9)),
                        cbind(matrix(4, nrow = 3, ncol = 9), matrix(3, nrow = 3, ncol = 3)))

    kappa_mat3 <- matrix(c(1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2,
                           1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2,
                           1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2,
                           1, 1, 1, 1, 3, 3, 4, 4, 2, 2, 2, 2,
                           1, 1, 1, 1, 3, 3, 4, 4, 2, 2, 2, 2,
                           1, 1, 3, 3, 3, 3, 4, 4, 4, 4, 2, 2,
                           1, 1, 3, 3, 3, 3, 4, 4, 4, 4, 2, 2,
                           3, 3, 3, 3, 3, 3, 4, 4, 4, 4, 4, 4,
                           3, 3, 3, 3, 3, 3, 4, 4, 4, 4, 4, 4,
                           3, 3, 3, 3, 3, 3, 4, 4, 4, 4, 4, 4), nrow = 10, ncol = 12, byrow = T)

    kappa_grid_list <- list(kappa_mat1, kappa_mat2, kappa_mat3)

  }

  # making sure to proportionally allocate the number of cells such that the total number is 1080 cells. I.e., have 9 cells per grid region
  cell_intens <- 9



  # generating the random cell locations
  spp_list <- simulation_ver3_spps(kappa_grid_list, cell_intens, C, K)

  xy <- lapply(spp_list, function(spp){
    cbind(spp$x, spp$y) # as.matrix(info.i[, c("x", "y")])
  }) # a list of spatial coordinates matrices

  # ####



  # Generating the cluster labels and genetic expressions for the cells ----

  for (m in 1:Np) {

    mark_df <- spp_list[[m]]$marks

    for (k in 1:K) {

      spp_list[[m]]$marks$zeta[mark_df$kappa == k] <- sample(1:C,
                                                             size = sum(mark_df$kappa == k),
                                                             replace = T, prob = theta[, k])

    }

  }



  # numbers of spots
  n <- sapply(spp_list, spatstat.geom::npoints)



  # Setting the loadings matrix
  A <- matrix(runif(r * P, min = 0.3, max = 0.5) *
                sample(c(-1, 1), size = r * P, replace = T),
              nrow = r, ncol = P)

  # Proportion of the non differentiating genes that are noise, as opposed to active but non-differentiating genes
  active_nondeg <- P * active_perc - num_deg # restricting the number of active genes to 40% of total genes

  # Setting the last (P - active_nondeg - num_deg) of nondeg gene loadings (columns of A) to zero
  nonnoise_idx_end <- num_deg + active_nondeg
  noise_idx <- (nonnoise_idx_end + 1):P
  A[, noise_idx] <- 0

  # within the fourth component, I allow non-zero values for non-differentiating genes, but for the other components, I zero out the non-differentiating parts
  deg_idx_end <- num_deg
  if (deg_idx_end < nonnoise_idx_end) {
    nonde_idx <- (deg_idx_end + 1):nonnoise_idx_end
    A[1:3, nonde_idx] <- 0
  } # otherwise, all of the active genes are differentiating, and no further zeroing is required.



  # Setting the error variances

  EstUps2 <- matrix(NA, nrow = Np, ncol = P)

  for (j in 1:P) {
    # I assume that there are no batch effects as pertains to the error variance,
    # so the error variances are distributed in the same way

    for (m in 1:Np) {

      # same data generation for every tissue sample m
      ups2_z1j <- rnorm(1, mean = 0, sd = 1)
      EstUps2[m, j] <- 0.1 + abs(ups2_z1j)

    }

  }

  # mu
  mu <- matrix(0, nrow = r, ncol = C)

  mu[, 1] <- c(2.5, -1, 1, 0)
  mu[, 2] <- c(1, 1, 1, 0)
  mu[, 3] <- c(-3, -1, 0, 0)
  mu[, 4] <- c(1.5, -0.5, -2, 0)

  # Sigma
  Sigma <- LaplacesDemon::rinvwishart(nu = 2*r, S = diag(r))



  sim_dataset <- simulation_ver4_exprs(spp_list, A, P, mu, Sigma, EstUps2)



  # generating the fixed tissue sample-gene-specific intercepts (labelled as tau in PRECAST and DR-SC)
  tgints <- matrix(rnorm(Np*P, mean = 0, sd = 1), nrow = Np, ncol = P)

  Xcounts <- vector(mode = "list", length = Np)

  # Now, do Poisson counts based on the generated log gene expression

  for (m in 1:Np) {

    Xcounts[[m]] <- matrix(NA, nrow = n[m], ncol = P)

    Xcounts[[m]] <- matrix(rpois(n = n[m] * P,
                                 lambda = exp(c(sim_dataset$simver_expr[[m]]) + rep(tgints[m, ], times = n[m]))),
                           nrow = n[m], ncol = P, byrow = T)

    row.names(Xcounts[[m]]) <- colnames(sim_dataset$simver_expr[[m]])
    colnames(Xcounts[[m]]) <- row.names(sim_dataset$simver_expr[[m]])

  }

  sim_dataset$Xcounts <- Xcounts

  # ####



  return(sim_dataset)

}


