get_colocalization_heatmap <- function(decon_mtrx) {
  comb_id <- arrangements::combinations(x = colnames(decon_mtrx), k = 2, replace = F)
  comb_id_str <- paste(comb_id[, 1], comb_id[, 2], sep = "_")
  comb_val <- matrix(data = 0, nrow = nrow(comb_id), ncol = 1)
  rownames(comb_val) <- comb_id_str

  # Iterate over all the spot's predicted cell composition
  for (i in seq_len(nrow(decon_mtrx))) {
    mtp_row <- decon_mtrx[i, ]
    mtp_row_sub <- mtp_row[mtp_row != 0]

    # If there is only one cell type ignore the loop
    if (length(names(mtp_row_sub)) > 1) {

      # Iterate over all the cell types within that spot and fill the comb_val matrix
      # names(mtp_row_sub)[(pos+1):length(mtp_row_sub)] - Set iterator pos to avoid counting things twice
      # ii in names(mtp_row_sub)[-length(mtp_row_sub)] - Don't iterate over the last one since it will have been already counted by all the previous ones
      pos <- 1
      for (ii in names(mtp_row_sub)[-length(mtp_row_sub)]) {

        for(iii in names(mtp_row_sub)[(pos+1):length(mtp_row_sub)]){
          tmp_id <- paste(ii, iii, sep = "_")
          comb_val[rownames(comb_val) == tmp_id,] = comb_val[rownames(comb_val) == tmp_id,] + 1
        }
        pos = pos + 1
      }
    }
  }
  # Join matrices and scale comb_val centering it around 1
  ntwrk_mtrx <- cbind(comb_id, comb_val)
  # Remove rows belonging to cell types not interacting
  # ntwrk_mtrx <- ntwrk_mtrx[ntwrk_mtrx[, 3] != "0", ]
  # add column with scaled values
  # ntwrk_mtrx <- cbind(ntwrk_mtrx, scale(as.numeric(ntwrk_mtrx[, 3]), center = 1))

  tmp_df <- data.frame(ntwrk_mtrx)
  colnames(tmp_df) <- c("ct1", "ct2", "colocalizations")
  # Get on how many spots we have each cell type
  total_spots <- data.frame(total_spots = colSums(decon_mtrx > 0)) %>%
    tibble::rownames_to_column("cell_type")


  tmp_df <- tmp_df %>%
    dplyr::left_join(total_spots, by = c("ct1" = "cell_type")) %>%
    dplyr::left_join(total_spots, by = c("ct2" = "cell_type"), suffix = c("_1", "_2")) %>%
    mutate(
      colocalizations = as.numeric(colocalizations),
      coloc_prop_1 = colocalizations / total_spots_1,
      coloc_prop_2 = colocalizations / total_spots_2,
      ) %>%
    tidyr::pivot_longer(cols = c("coloc_prop_1", "coloc_prop_2"),
                        names_to = "ct_denom",
                        values_to = "coloc_prop") %>%
    mutate(coloc_prop = if_else(is.na(coloc_prop), 0, coloc_prop))

  tmp_df1 <- tmp_df %>% dplyr::filter(ct_denom == "coloc_prop_1")
  coloc_df <-  tmp_df %>% dplyr::filter(ct_denom == "coloc_prop_2") %>%
    dplyr::mutate(ct3 = ct1,
           ct1 = ct2,
           ct2 = ct3) %>%
    dplyr::select(-ct3) %>%
    rbind(tmp_df1)


  hm_plt <- ggplot(coloc_df,
         aes(x = ct1,
             y = ct2,
             fill = coloc_prop,
             alpha = coloc_prop)) +
  geom_tile() +
  labs(title = "Colocalization heatmap",
       fill = "Contacts",
       alpha = "Contacts",
       x = "Reference cell type",
       y = "Cell type colocalizing with") +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5),
  ) +
  scale_fill_gradient(low = "lightgrey", high = "red", guide = "legend") +
  scale_alpha_continuous(guide = "legend")

  return(hm_plt)
}

cut_markers2 <- function(markers,
                         ntop) {

  # Check variables
  if (!is.data.frame(markers)) stop("ERROR: markers must be a data.frame object!")
  if (!is.numeric(ntop)) stop("ERROR: ntop must be a an integer!")
  if (!"cluster" %in% colnames(markers)) stop("ERROR: cluster needs to be a variable in markers. markers must be the output of the FindAllMarkers Seurat function!")
  if (!"p_val" %in% colnames(markers)) stop("ERROR: p_val needs to be a variable in markers. markers must be the output of the FindAllMarkers Seurat function!")
  if (!"gene" %in% colnames(markers)) stop("ERROR: gene needs to be a variable in markers. markers must be the output of the FindAllMarkers Seurat function!")

  # load required packages
  suppressMessages(require(dplyr))

  # Check if we have logFC or avg_diff, if we have avg_diff assign it to avg_logFC to use it instead
  # if ("avg_diff" %in% colnames(markers) & ! "avg_logFC" %in% colnames(markers)) {
  #   markers$avg_logFC <- markers$avg_diff
  # }

  tmp_markers <- markers %>%
    dplyr::arrange(cluster, p_val) %>%
    dplyr::mutate(weight = 1 - p_val) %>%
    dplyr::group_by(cluster) %>%
    dplyr::top_n(ntop) %>%
    dplyr::ungroup() %>%
    dplyr::select(gene, weight, p_val, cluster) %>%
    data.frame()

  return(tmp_markers)
}

dot_plot_profiles_fun <- function(h,
                                  train_cell_clust) {

  suppressMessages(require(stringr)) # For the downsampling
  suppressMessages(require(dplyr))
  suppressMessages(require(tibble))
  suppressMessages(require(tidyr))
  suppressMessages(require(ggplot2))

  h_df <- data.frame(t(h))

  # Fix column names after converting to dataframe
  colnames(h_df) <- gsub(".", " ", colnames(h_df), fixed = TRUE)

  # Get proportions for each row
  h_ds <- round(h_df/rowSums(h_df), 4)
  h_ds[, "clust_vr"] <- train_cell_clust

  train_cells_plt <- h_ds %>%
    tibble::rowid_to_column("id") %>%
    tidyr::pivot_longer(cols = -c(clust_vr, id),
                        names_to = "topics",
                        values_to = "weights") %>%
    dplyr::mutate(
      weights_txt = dplyr::if_else(weights > 0.1, round(weights, 2), NULL)
    ) %>%
    ggplot2::ggplot(aes(x = id, y = topics)) +
    ggplot2::geom_point(aes(size = weights, colour = weights)) +
    ggplot2::facet_wrap(clust_vr ~ ., scales = "free") +
    ggplot2::scale_color_continuous(low = "grey", high = "#59b371") +
    ggplot2::theme_classic() +
    ggplot2::labs(title = "NMF: Topic proportion within cell types") +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, size = 20),
      axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5),
      axis.text = ggplot2::element_text(size = 15)) +
    ggplot2::scale_size(range = c(0, 5)) +
    ggplot2::guides(colour = ggplot2::guide_legend("Proportion"),
                    size = ggplot2::guide_legend("Proportion"))

  ct_topic_profiles <- h_ds %>%
    dplyr::group_by(clust_vr) %>%
    dplyr::summarise_all(list(median)) %>%
    tibble::remove_rownames(.) %>%
    tibble::column_to_rownames("clust_vr")

  ct_topic_profiles <- ct_topic_profiles / rowSums(ct_topic_profiles)
  # In case a row is all 0
  ct_topic_profiles[is.na(ct_topic_profiles)] <- 0

  cell_type_plt <- round(ct_topic_profiles, 2) %>%
    tibble::rownames_to_column('Cell type') %>%
    tidyr::pivot_longer(cols = -`Cell type`, names_to = "Topics") %>%
    dplyr::mutate(
      value_txt = dplyr::if_else(value > 0.1, round(value, 2), NULL),
      Topics = factor(x = Topics,
                      levels = stringr::str_sort(colnames(ct_topic_profiles),
                                        numeric = TRUE))
    ) %>%
    ggplot2::ggplot(ggplot2::aes(x = `Cell type`, y = Topics)) +
    ggplot2::geom_point(ggplot2::aes(size = value, colour = value)) +
    ggplot2::scale_color_continuous(low = "grey", high = "#59b371") +
    ggplot2::theme_classic() +
    ggplot2::labs(title = "NMF: Topic profiles by cell type") +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, size = 20),
      axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5),
      axis.text = ggplot2::element_text(size = 15)) +
    ggplot2::scale_size(range = c(0, 10)) +
    ggplot2::guides(colour = ggplot2::guide_legend("Proportion"),
                    size = ggplot2::guide_legend("Proportion"))

  return(list(train_cells_plt, cell_type_plt))
}


downsample_se_obj <- function(se_obj,
                              clust_vr,
                              cluster_markers,
                              cl_n = 100,
                              hvg = 3000) {

  # Check variables
  if (is(se_obj) != "Seurat") stop("ERROR: se_obj must be a Seurat object!")
  if (!is.character(clust_vr)) stop("ERROR: clust_vr must be a character string!")
  if (!is.data.frame(cluster_markers)) stop("ERROR: cluster_markers must be a data frame object returned from Seurat::FindAllMarkers()!")
  if (!is.numeric(cl_n)) stop("ERROR: cl_n must be an object of class integer!")
  if (! (is.numeric(hvg) | hvg == "uns")) stop("ERROR: hvg must be an object of class integer or a string 'uns'!")

  # load required packages
  suppressMessages(require(Seurat))
  suppressMessages(require(purrr))
  suppressMessages(require(dplyr))
  suppressMessages(require(tibble))

  # se_obj$seurat_clusters <- droplevels(factor(se_obj@meta.data[, clust_vr]))

  if (is.null(hvg)) {
    se_obj <- Seurat::FindVariableFeatures(object = se_obj, nfeatures = 3000)
    keep_genes <- c(VariableFeatures(se_obj))

  } else if (hvg > 0) {
    se_obj <- Seurat::FindVariableFeatures(object = se_obj, nfeatures = hvg)

    #### Union of marker genes and highest variable genes and subset genes ####
    keep_genes <- unique(c(VariableFeatures(se_obj), cluster_markers$gene))

  } else {
    #### Keep marker genes only ####
    keep_genes <- unique(cluster_markers$gene)
  }


  #### Get cell IDs to subset by cluster ####
  keep_ids <- lapply(split(se_obj@meta.data, se_obj@meta.data[, clust_vr]), function(subdf) {
    # Determine n_sample, if the size of the group is < cl_n use all the group, if not just use cl_n
    n_sample <- if_else(nrow(subdf) < cl_n, as.numeric(nrow(subdf)), as.numeric(cl_n))
    # Subset a random selection of that group and get the identifiers
    tmp_ds <- subdf[sample(seq_len(nrow(subdf)), n_sample), ] %>%
      tibble::rownames_to_column("barcodeID") %>%
      dplyr::pull(barcodeID)
    return(tmp_ds)
  }) %>%
    purrr::flatten_chr() # flatten the list into a vector

  #### Subset seurat object ####
  se_obj <- se_obj[keep_genes, keep_ids]

  return(se_obj)
}
get_spatial_interaction_graph <- function(decon_mtrx) {

  # Check variables
  if (!is.matrix(decon_mtrx)) stop("ERROR: decon_mtrx must be a matrix object!")

  # Require needed libraries
  suppressMessages(require(igraph))

  if (is.null(colnames(decon_mtrx))) {
    colnames(decon_mtrx) <- as.character(1:ncol(decon_mtrx))
  }
  comb_id <- arrangements::combinations(x = colnames(decon_mtrx), k = 2, replace = F)
  comb_id_str <- paste(comb_id[, 1], comb_id[, 2], sep = "_")
  comb_val <- matrix(data = 0, nrow = nrow(comb_id), ncol = 1)
  rownames(comb_val) <- comb_id_str

  # Iterate over all the spot's predicted cell composition
  for (i in seq_len(nrow(decon_mtrx))) {
    mtp_row <- decon_mtrx[i, ]
    mtp_row_sub <- mtp_row[mtp_row != 0]

    # If there is only one cell type ignore the loop
    if (length(names(mtp_row_sub)) > 1) {

      # Iterate over all the cell types within that spot and fill the comb_val matrix
      # names(mtp_row_sub)[(pos+1):length(mtp_row_sub)] - Set iterator pos to avoid counting things twice
      # ii in names(mtp_row_sub)[-length(mtp_row_sub)] - Don't iterate over the last one since it will have been already counted by all the previous ones
      pos <- 1
      for (ii in names(mtp_row_sub)[-length(mtp_row_sub)]) {

        for(iii in names(mtp_row_sub)[(pos+1):length(mtp_row_sub)]){
          tmp_id <- paste(ii, iii, sep = "_")
          comb_val[rownames(comb_val) == tmp_id,] = comb_val[rownames(comb_val) == tmp_id,] + 1
        }
        pos = pos + 1
      }
    }
  }


  # Join matrices and scale comb_val centering it around 1
  ntwrk_mtrx <- cbind(comb_id, comb_val)
  # Remove rows belonging to cell types not interacting
  ntwrk_mtrx <- ntwrk_mtrx[ntwrk_mtrx[, 3] != "0", ]
  # add column with scaled values
  ntwrk_mtrx <- cbind(ntwrk_mtrx, scale(as.numeric(ntwrk_mtrx[, 3]), center = 1))


  # data <- matrix(sample(0:1, 100, replace=TRUE, prob=c(0.8,0.2)), nc=10)
  links <- data.frame(
    source = ntwrk_mtrx[, 1],
    target = ntwrk_mtrx[, 2],
    importance = as.numeric(ntwrk_mtrx[, 4])
  )
  nodes <- data.frame(name=colnames(decon_mtrx))

  network <- igraph::graph_from_data_frame(d = links,
                                           vertices = nodes,
                                           directed = FALSE)

  return(network)
}

mixture_deconvolution_nmf <- function(nmf_mod,
                                      mixture_transcriptome,
                                      transf,
                                      reference_profiles,
                                      min_cont = 0.01) {

  # Check variables
  if (!is(nmf_mod, "NMF")) stop("ERROR: nmf_mod must be an NMF object!")
  if (!is.character(transf)) stop("ERROR: transf must be a character string!")
  if (!is.matrix(reference_profiles)) stop("ERROR: reference_profiles must be a matrix!")
  if (!is.numeric(min_cont)) stop("ERROR: min_cont must be numeric!")

  # Loading libraries
  suppressMessages(require(nnls))

  profile_mtrx <- predict_spatial_mixtures_nmf(nmf_mod = nmf_mod,
                               mixture_transcriptome = mixture_transcriptome,
                               transf = transf)

  # We add 1 extra column to add the residual error
  decon_mtrx <- matrix(data = NA,
                       nrow = ncol(profile_mtrx),
                       ncol = ncol(reference_profiles) + 1)
  colnames(decon_mtrx) <- c(colnames(reference_profiles), "res_ss")

  # create progress bar
  print("Deconvoluting spots")
  total <- ncol(profile_mtrx)
  pb <- txtProgressBar(min = 0, max = total, style = 3)

  for (i in seq_len(ncol(profile_mtrx))) {
    ## NNLS to get cell type composition
    nnls_pred <- nnls::nnls(A = reference_profiles, b = profile_mtrx[, i])
    weights <- nnls_pred$x

    ## get proportions of each cell type
    comp <- weights / sum(weights)

    ## Remove cell types not contributing the minimum
    comp[comp < min_cont] <- 0
    weights[comp < min_cont] <- 0

    ### Updated proportions after filtering out minimum contributions
    comp_prop <- comp / sum(comp)
    comp_prop[is.na(comp_prop)] <- 0

    ## Get Total sum of squares
    fit_null <- 0
    tot_ss <- sum((profile_mtrx[, i] - fit_null) ^ 2)

    ## Get % of unexplained residuals
    unexpl_ss <- nnls_pred$deviance / tot_ss

    decon_mtrx[i, 1:(ncol(decon_mtrx) - 1)] <- comp_prop
    decon_mtrx[i, ncol(decon_mtrx)] <- unexpl_ss

    # update progress bar
    setTxtProgressBar(pb, i)
  }
  # Close progress bar
  close(pb)

  return(decon_mtrx)
}

plot_image <- function(img_path,
                       img_alpha = 1) {

  # Check variables
  if (!is.character(img_path)) stop("ERROR: must be a character string!")
  if (!is.numeric(img_alpha)) stop("ERROR: img_alpha must be numeric between 0 and 1!")


  # Loading libraries
  suppressMessages(require(ggplot2))
  suppressMessages(require(imager))
  suppressMessages(require(dplyr))
  suppressMessages(require(tibble))

  ### Load histological image into R
  #### Extract file format, JPEG or PNG
  img_frmt <- tolower(stringr::str_sub(img_path, -4, -1))

  if(img_frmt %in% c(".jpg", "jpeg")) {
    img <- jpeg::readJPEG(img_path)
  } else if (img_frmt == ".png") {
    img <- png::readPNG(img_path)
  }

  # Convert image to grob object
  img_grob <- grid::rasterGrob(img,
                               interpolate = FALSE,
                               width = grid::unit(1, "npc"),
                               height = grid::unit(1, "npc"))

  ## Plot spatial scatterpie plot
  he_plt <- suppressMessages(ggplot2::ggplot() +
                                       ggplot2::annotation_custom(grob = img_grob,
                                                                  xmin = 0,
                                                                  xmax = 600,
                                                                  ymin = 0,
                                                                  ymax = -600) +
            ggplot2::scale_y_reverse() +
            ggplot2::ylim(600, 0) +
            ggplot2::xlim(0, 600) +
            cowplot::theme_half_open(11, rel_small = 1) +
            ggplot2::theme_void() +
            ggplot2::coord_fixed(ratio = 1,
                                 xlim = NULL,
                                 ylim = NULL,
                                 expand = TRUE,
                                 clip = "on"))

  return(he_plt)
}

predict_spatial_mixtures_nmf <- function(nmf_mod,
                                         mixture_transcriptome,
                                         transf) {

  # Check variables
  # if (!is(h, "matrix")) stop("ERROR: h must be a matric object!")
  # if (! is(train_cell_clust, "vector")) stop("ERROR: train_cell_clust must be a vector/list object!")
  # if (!is.character(clust_vr)) stop("ERROR: clust_vr must be a character string!")

  # Loading libraries
  suppressMessages(require(nnls))
  suppressMessages(require(edgeR))

  ## Extract genes used in w, if there are genes not present add them with all 0
  keep_genes <- rownames(basis(nmf_mod))[rownames(basis(nmf_mod)) %in% rownames(mixture_transcriptome)]
  # fill_genes <- rownames(basis(nmf_mod))[! rownames(basis(nmf_mod)) %in% rownames(mixture_transcriptome)]

  mixture_transcriptome_subs <- as.matrix(mixture_transcriptome[keep_genes, ])

  # # Add 0s to those genes not detected
  # mtrx_0 <- matrix(data = 0,
  #                  nrow = length(fill_genes),
  #                  ncol = ncol(mixture_transcriptome_subs))
  # rownames(mtrx_0) <- fill_genes
  #
  # mixture_transcriptome_subs <- rbind(mixture_transcriptome_subs, mtrx_0)

  if (transf == "cpm") {
    count_mtrx <- edgeR::cpm(mixture_transcriptome_subs,
                             normalized.lib.sizes = FALSE)

  } else if (transf == "uv") {
    count_mtrx <- scale(t(mixture_transcriptome_subs),
                        center = FALSE,
                        scale = apply(mixture_transcriptome_subs, 1, sd, na.rm = TRUE))
    count_mtrx <- t(count_mtrx)
    # Set all 0s if the row is NA
    pos_0 <- which(rowSums(is.na(count_mtrx)) == ncol(count_mtrx))
    count_mtrx[pos_0, ] <- 0

  } else if (transf == "raw") {
    count_mtrx <- mixture_transcriptome_subs

  } else stop("Error non specified parameter passed for transf!")

  ##### Extract Basis matrix W #####
  W <- basis(nmf_mod)

  coef_pred <- matrix(data = NA,
                    nrow = ncol(W),
                    ncol = ncol(count_mtrx))
  colnames(coef_pred) <- colnames(count_mtrx)

  ##### Perform NNLS to get coefficients #####
  for (i in seq_len(ncol(count_mtrx))) {
    nnls_pred <- nnls::nnls(A = W, b = count_mtrx[, i])
    coef_pred[, i] <- nnls_pred$x
  }

  return(coef_pred)
}
prep_seobj_topic_fun <- function(se_obj) {

  # Check variables
  if (is(se_obj) != "Seurat") stop("ERROR: se_obj must be a Seurat object!")

  #load required packages
  suppressMessages(require(Seurat))
  suppressMessages(require(Matrix))

  # 1st get from the counts matrix from the RNA pocket, raw counts
  count_mtrx <- t(as.matrix(se_obj@assays$RNA@counts))

  # 2nd reconvert the matrix to sparse format again
  count_mtrx <- Matrix::Matrix(count_mtrx, sparse = T)

  return(count_mtrx)
}
scatterpie_plot <- function(se_obj,
                            cell_types_all,
                            slice = NULL,
                            scatterpie_alpha = 1,
                            cell_types_interest = NULL,
                            pie_scale = 0.4) {

  # Check variables
  if (!is(se_obj, "Seurat")) stop("ERROR: se_obj must be a Seurat object!")
  if (! is(cell_types_all, "vector")) stop("ERROR: cell_types_all must be a vector/list object!")
  if (!(is(cell_types_interest, "vector") | is.null(cell_types_interest))) stop("ERROR: cell_types_interest must be a vector/list object or NULL!")
  if (!is.numeric(scatterpie_alpha)) stop("ERROR: scatterpie_alpha must be numeric between 0 and 1!")
  if (!is.numeric(pie_scale)) stop("ERROR: pie_scale must be numeric between 0 and 1!")

  # Loading libraries
  suppressMessages(require(ggplot2))
  suppressMessages(require(cowplot))
  suppressMessages(require(imager))
  suppressMessages(require(dplyr))
  suppressMessages(require(tibble))

  metadata_ds <- data.frame(se_obj@meta.data)

  colnames(metadata_ds) <- colnames(se_obj@meta.data)

  if (is.null(cell_types_interest)) {
    cell_types_interest <- cell_types_all
  }

  # If not all cell types are in the cell types of interest we only want to keep those spots which have at least one of the cell types of interest
  if (!all(cell_types_all %in% cell_types_interest)) {

    metadata_ds <- metadata_ds %>%
      tibble::rownames_to_column("barcodeID") %>%
      dplyr::mutate(rsum = rowSums(.[, cell_types_interest, drop = FALSE])) %>%
      dplyr::filter(rsum != 0) %>%
      dplyr::select("barcodeID") %>%
      dplyr::left_join(metadata_ds %>% tibble::rownames_to_column("barcodeID"),by = "barcodeID") %>%
      tibble::column_to_rownames("barcodeID")
  }

  ## If slice is not selected set it to the first element in the list of slices
  if (is.null(slice) | (!is.null(slice) && !slice %in% names(se_obj@images))) {
    slice <- names(se_obj@images)[1]
    print(sprintf("Using slice %s", slice))
  }

  ## Preprocess data
  spatial_coord <- data.frame(se_obj@images[[slice]]@coordinates) %>%
    tibble::rownames_to_column("barcodeID") %>%
    dplyr::mutate(imagerow_scaled = imagerow * se_obj@images[[slice]]@scale.factors$lowres,
                  imagecol_scaled = imagecol * se_obj@images[[slice]]@scale.factors$lowres) %>%
    dplyr::inner_join(metadata_ds %>% tibble::rownames_to_column("barcodeID"), by = "barcodeID")

  # Plot the scatterplot
  scatterpie_plt <- suppressMessages(ggplot() +
                     scatterpie::geom_scatterpie(data = spatial_coord,
                                                 ggplot2::aes(
                                                   x = imagecol_scaled,
                                                   y = imagerow_scaled),
                                                 cols = cell_types_all,
                                                 color = NA,
                                                 alpha = scatterpie_alpha,
                                                 pie_scale = pie_scale) +
                     ggplot2::scale_y_reverse() +
                     ggplot2::theme_void())

  return(scatterpie_plt)

}
seed_init_mtrx_nmf <- function(cluster_markers,
                               se_obj,
                               clust_vr,
                               ntop = NULL) {

  #### Get dataset ready ####
  se_nmf_ready <- prep_seobj_topic_fun(se_obj = se_obj)

  # Rank of the model equals the number of cell types
  k <- length(unique(se_obj@meta.data[, clust_vr]))


  # Select all marker genes for each cluster AND compute their Z score
  if (is.null(ntop)) ntop <- max(table(cluster_markers$cluster))
  cluster_markers_cut <- suppressMessages(cut_markers2(markers = cluster_markers,
                                                       ntop = ntop))

  # Select unique markers from each cluster, if there are common markers between clusters the model gets confused and could classify different clusters as belonging to the same topic just because the seeding induced it!
  cluster_markers_uniq <- lapply(unique(cluster_markers_cut$cluster), function(clust) {
    ls1 <- cluster_markers_cut[cluster_markers_cut$cluster == clust, "gene"]
    ls2 <- cluster_markers_cut[cluster_markers_cut$cluster != clust, "gene"]
    ls1_unique <- ls1[! ls1 %in% ls2]

    return(cluster_markers_cut[cluster_markers_cut$cluster == clust & cluster_markers_cut$gene %in% ls1_unique, ])
  }) %>%
    bind_rows()

  # Set seedwords from top markers. Here we are setting the weights for each topic, the words that are weighted positively are those belonging to the list of top markers for a cluster.
  # In the seedgenes matrix each row represents a topic and each column represents a gene.

  # To the NMF model we need to pass a matrix with k rows and ngene columns, where each cell has the weight of that gene for that topic. The weight we're assigning is the logFC

  # initialize matrix
  seedgenes <- matrix(nrow = k, ncol = ncol(se_nmf_ready), data = 1e-10)
  colnames(seedgenes) <- colnames(se_nmf_ready)

  # Add seeds to model, if a cluster-topic has 0 unique markers its row will be set to all 0
  for (i in seq_len(k)) {
    # print(i)
    clust_row <- cluster_markers_uniq$cluster == as.character(unique(se_obj@meta.data[, clust_vr])[[i]])
    seedgenes[i, as.character(cluster_markers_uniq[clust_row, "gene"])] = cluster_markers_uniq[clust_row, "weight"]
  }
  W <- t(seedgenes)
  ###################
  #### Seeding H ####
  ###################
  H <- matrix(data = 1e-10,
              nrow = k,
              ncol = nrow(se_nmf_ready))

  for (i in seq_len(nrow(se_nmf_ready))) {
    h_row <- which(unique(se_obj@meta.data[, clust_vr]) == se_obj@meta.data[i, clust_vr])
    H[h_row, i] <- 1
  }

  rownames(W) <- rownames(se_obj@assays$RNA@counts)

  # get matrix H
  colnames(H) <- colnames(se_obj@assays$RNA@counts)

  return(list("W" = W, "H" = H))
}

spatial_decon_syn_assessment_nmf_fun <- function(se_sc,
                                                 clust_vr,
                                                 cluster_markers,
                                                 n_syn_mixt = 1000,
                                                 cl_n = 100,
                                                 hvg = 3000,
                                                 ntop = NULL,
                                                 transf = "uv",
                                                 method = "nsNMF",
                                                 min_cont = 0.01,
                                                 assay = "RNA",
                                                 slot = "counts") {

  ##########################
  ### Generate test data ###
  ##########################
  print(sprintf("Generating %s synthetic test mixtures", n_syn_mixt))
  test_spot_ls <- test_spot_fun(se_obj = se_sc,
                                clust_vr = clust_vr,
                                n = n_syn_mixt)

  test_spot_counts <- as.matrix(test_spot_ls[[1]])
  colnames(test_spot_counts) <- paste("mixt", 1:ncol(test_spot_counts), sep = "_")
  test_spot_metadata <- test_spot_ls[[2]]

  ####################
  ### Downsampling ###
  ####################
  # Downsample number of genes and number of samples
  print("Downsampling genes and cells")

  # Downsample scRNAseq to select gene set and number of cells to train the model
  se_sc_down <- downsample_se_obj(se_obj = se_sc,
                                  clust_vr = clust_vr,
                                  cluster_markers = cluster_markers,
                                  cl_n = cl_n,
                                  hvg = hvg)

  ###################
  #### Train NMF ####
  ###################
  print("Train NMF")
  # Train the NMF model
  nmf_mod_ls <- train_nmf(cluster_markers = cluster_markers,
                          se_sc = se_sc_down,
                          mtrx_spatial = test_spot_counts,
                          ntop = ntop,
                          transf = transf,
                          clust_vr = clust_vr,
                          method = method,
                          assay = assay,
                          slot = slot)

  #################################
  #### Get mixture composition ####
  #################################
  # Run test spots through the basis to get the pertinent coefficients. To do this for every spot we are going to set up a system of linear equations where we need to find the coefficient, we will use non-negative least squares to determine the best coefficient fit.
  # Get cell type specific topif profiles
  ct_topic_profiles <- topic_profile_per_cluster_nmf(h = coef(nmf_mod_ls[[1]]),
                                                     train_cell_clust = nmf_mod_ls[[2]])
  print("Deconvolute synthetic spots")
  # Perform deconvolution of the capture location mixtures
  pred_comp <- mixture_deconvolution_nmf(nmf_mod = nmf_mod_ls[[1]],
                                         mixture_transcriptome = test_spot_counts,
                                         transf = transf,
                                         reference_profiles = ct_topic_profiles,
                                         min_cont = min_cont)

  ################################
  #### Performance statistics ####
  ################################
  ct_cols <- colnames(pred_comp)[which(colnames(pred_comp) != "res_ss")]
  raw_statistics_ls <- test_synthetic_performance(test_spots_metadata_mtrx = as.matrix(test_spot_metadata[, ct_cols]),
                                                  spot_composition_mtrx = pred_comp[, ct_cols])

  return(list("nmf_mod" = nmf_mod_ls, "stats" = raw_statistics_ls))
}
spatial_scatterpie <- function(se_obj,
                               cell_types_all,
                               img_path,
                               cell_types_interest = NULL,
                               slice = NULL,
                               scatterpie_alpha = 1,
                               pie_scale = 1) {

  # Check variables
  if (!is(se_obj, "Seurat")) stop("ERROR: se_obj must be a Seurat object!")
  if (! is(cell_types_all, "vector")) stop("ERROR: cell_types_all must be a vector/list object!")
  if (!is.character(img_path)) stop("ERROR: must be a character string!")
  if (!(is(cell_types_interest, "vector") | is.null(cell_types_interest))) stop("ERROR: cell_types_interest must be a vector/list object or NULL!")
  if (!is.numeric(scatterpie_alpha)) stop("ERROR: scatterpie_alpha must be numeric between 0 and 1!")
  if (!is.numeric(pie_scale)) stop("ERROR: pie_scale must be numeric between 0 and 1!")

  # Loading libraries
  suppressMessages(require(ggplot2))
  suppressMessages(require(cowplot))
  suppressMessages(require(imager))
  suppressMessages(require(dplyr))
  suppressMessages(require(tibble))
  suppressMessages(require(png))
  suppressMessages(require(jpeg))
  suppressMessages(require(grid))

  metadata_ds <- data.frame(se_obj@meta.data)

  colnames(metadata_ds) <- colnames(se_obj@meta.data)

  if (is.null(cell_types_interest)) {
    cell_types_interest <- cell_types_all
  }

  # If not all cell types are in the cell types of interest we only want to keep those spots which have at least one of the cell types of interest
  if (!all(cell_types_all %in% cell_types_interest)) {

    metadata_ds <- metadata_ds %>%
      tibble::rownames_to_column("barcodeID") %>%
      dplyr::mutate(rsum = base::rowSums(.[, cell_types_interest,
                                           drop = FALSE])) %>%
      dplyr::filter(rsum != 0) %>%
      dplyr::select("barcodeID") %>%
      dplyr::left_join(metadata_ds %>% tibble::rownames_to_column("barcodeID"),
                       by = "barcodeID") %>%
      tibble::column_to_rownames("barcodeID")
  }

  ## If slice is not selected set it to the first element in the list of slices
  if (is.null(slice) | (!is.null(slice) && !slice %in% names(se_obj@images))) {
    slice <- names(se_obj@images)[1]
    warning(sprintf("Using slice %s", slice))
  }

  ## Preprocess data
  spatial_coord <- data.frame(se_obj@images[[slice]]@coordinates) %>%
    tibble::rownames_to_column("barcodeID") %>%
    dplyr::mutate(
      imagerow_scaled =
        imagerow * se_obj@images[[slice]]@scale.factors$lowres,
      imagecol_scaled =
        imagecol * se_obj@images[[slice]]@scale.factors$lowres) %>%
    dplyr::inner_join(metadata_ds %>% tibble::rownames_to_column("barcodeID"),
                      by = "barcodeID")

  ### Load histological image into R
  #### Extract file format, JPEG or PNG
  img_frmt <- base::tolower(stringr::str_sub(img_path, -4, -1))

  if(img_frmt %in% c(".jpg", "jpeg")) {
    img <- jpeg::readJPEG(img_path)
  } else if (img_frmt == ".png") {
    img <- png::readPNG(img_path)
  }

   # Convert image to grob object
  img_grob <- grid::rasterGrob(img,
                               interpolate = FALSE,
                               width = grid::unit(1, "npc"),
                               height = grid::unit(1, "npc"))

  ## Plot spatial scatterpie plot
  scatterpie_plt <- suppressMessages(
    ggplot2::ggplot() +
      ggplot2::annotation_custom(
        grob = img_grob,
        xmin = 0,
        xmax = ncol(img),
        ymin = 0,
        ymax = -nrow(img)) +
      scatterpie::geom_scatterpie(
        data = spatial_coord,
        ggplot2::aes(x = imagecol_scaled,
                     y = imagerow_scaled),
                     cols = cell_types_all,
                     color = NA,
                     alpha = scatterpie_alpha,
                     pie_scale = pie_scale) +
      ggplot2::scale_y_reverse() +
      ggplot2::ylim(nrow(img), 0) +
      ggplot2::xlim(0, ncol(img)) +
      cowplot::theme_half_open(11, rel_small = 1) +
      ggplot2::theme_void() +
      ggplot2::coord_fixed(ratio = 1,
                           xlim = NULL,
                           ylim = NULL,
                           expand = TRUE,
                           clip = "on"))
  return(scatterpie_plt)
}
spotlight_deconvolution <- function(se_sc,
                                    counts_spatial,
                                    clust_vr,
                                    cluster_markers,
                                    cl_n = 100,
                                    hvg = 3000,
                                    ntop = NULL,
                                    transf = "uv",
                                    method = "nsNMF",
                                    min_cont = 0.01,
                                    assay = "RNA",
                                    slot = "counts") {

  # Downsample scRNAseq to select gene set and number of cells to train the model
  se_sc_down <- downsample_se_obj(se_obj = se_sc,
                                  clust_vr = clust_vr,
                                  cluster_markers = cluster_markers,
                                  cl_n = cl_n,
                                  hvg = hvg)

  # Train the NMF model
  nmf_mod_ls <- train_nmf(cluster_markers = cluster_markers,
                          se_sc = se_sc_down,
                          mtrx_spatial = counts_spatial,
                          ntop = ntop,
                          transf = transf,
                          clust_vr = clust_vr,
                          method = method,
                          assay = assay,
                          slot = slot)

  # Get cell type specific topif profiles
  ct_topic_profiles <- topic_profile_per_cluster_nmf(h = coef(nmf_mod_ls[[1]]),
                                                     train_cell_clust = nmf_mod_ls[[2]])

  # Perform deconvolution of the capture location mixtures
  decon_mtrx <- mixture_deconvolution_nmf(nmf_mod = nmf_mod_ls[[1]],
                                          mixture_transcriptome = counts_spatial,
                                          transf = transf,
                                          reference_profiles = ct_topic_profiles,
                                          min_cont = min_cont)

  return(list(nmf_mod_ls, decon_mtrx))
}

test_spot_fun <- function(se_obj,
                          clust_vr,
                          n = 1000,
                          verbose = TRUE) {

  # Check variables
  if (is(se_obj) != "Seurat") stop("ERROR: se_obj must be a Seurat object!")
  if (!is.character(clust_vr)) stop("ERROR: clust_vr must be a character string!")
  if (!is.numeric(n)) stop("ERROR: n must be an integer!")
  if (!is.logical(verbose)) stop("ERROR: verbose must be a logical object!")

  suppressMessages(require(DropletUtils)) # For the downsampling
  suppressMessages(require(purrr))
  suppressMessages(require(dplyr))
  suppressMessages(require(tidyr))

  se_obj@meta.data[, clust_vr] <- gsub(pattern = "[[:punct:]]|[[:blank:]]", ".",
                                       x = se_obj@meta.data[, clust_vr],
                                       perl = TRUE)
  print("Generating synthetic test spots...")
  start_gen <- Sys.time()
  # create progress bar
  pb <- txtProgressBar(min = 0, max = n, style = 3)

  # Save count matrix
  count_mtrx <- as.matrix(se_obj@assays$RNA@counts)

  ds_spots <- lapply(seq_len(n), function(i) {

    # Select between 2 and 10 cells randomly from the count matrix
    cell_pool <- sample(colnames(count_mtrx), sample(x = 2:10, size = 1))

    # Determine the weight each cell will have on the synthetic spot
    # weigh <-runif(length(cell_pool))
    # weigh <- weigh/sum(weigh)

    # We're not going to sum the reads as is bc spots are **enriched**
    # so we'll add up the counts and downsample to the ~depth of a typical spot.

    # Create a name for the spot with the necessary info to deconvolute it
    pos <- which(colnames(count_mtrx) %in% cell_pool)
    tmp_ds <- se_obj@meta.data[pos, ] %>% mutate(weight = 1)
    # tmp_ds[, "weight"] <- weigh
    name_simp <- paste("spot_", i, sep = "")

    spot_ds <- tmp_ds %>%
      dplyr::select(all_of(clust_vr), weight) %>%
      # dplyr::mutate(clust_vr = paste("clust_",
      #                                tmp_ds[, clust_vr], sep = "")) %>%
      dplyr::group_by(!! sym(clust_vr)) %>%
      dplyr::summarise(sum_weights = sum(weight)) %>%
      dplyr::ungroup() %>%
      tidyr::pivot_wider(names_from = all_of(clust_vr),
                         values_from = sum_weights) %>%
      dplyr::mutate(name = name_simp)

    # Generate synthetic spot

    ## Here we multiply each vector by its weight
    # weighted <- lapply(1:length(cell_pool), function(ii) expr <- as.integer(round(weigh[[ii]]*count_mtrx[hvg,cell_pool[[ii]]],0)))

    ## Next step we add all the vectors by position
    # syn_spot <- Reduce(`+`,weighted)
    # ret_ds <- data.frame(gene=hvg, tmp=syn_spot)

    ## Here we add up the counts of each cell
    syn_spot <- rowSums(as.matrix(count_mtrx[, cell_pool])); sum(syn_spot)
    names_genes <- names(syn_spot)

    ## Downsample
    ### 25k is a bit above average 20k UMIs observed in spatial transcriptomics data then downsample to 20k
    if (sum(syn_spot) > 25000) {
      syn_spot_sparse <- DropletUtils::downsampleMatrix(Matrix::Matrix(syn_spot, sparse = T),
                                          prop = 20000 / sum(syn_spot))
    } else {
      syn_spot_sparse <- Matrix::Matrix(syn_spot, sparse = T)
    }

    rownames(syn_spot_sparse) <- names_genes
    colnames(syn_spot_sparse) <- name_simp

    # update progress bar
    setTxtProgressBar(pb, i)

    return(list(syn_spot_sparse, spot_ds))
  })

  ds_syn_spots <- purrr::map(ds_spots, 1) %>%
    base::Reduce(function(m1, m2) cbind(unlist(m1), unlist(m2)), .)

  # Generate dataframe of spot characteristic
  ds_spots_metadata <- purrr::map(ds_spots, 2) %>%
    dplyr::bind_rows() %>%
    data.frame()

  ds_spots_metadata[is.na(ds_spots_metadata)] <- 0

  # change column order so that its progressive
  lev_mod <- gsub("[\\+|\\ |\\/]", ".", unique(se_obj@meta.data[, clust_vr]))
  colnames(ds_spots_metadata) <- gsub("[\\+|\\ |\\/]", ".", colnames(ds_spots_metadata))
  # all_cn <- c(paste("clust_", lev_mod, sep = ""), "name") # This was set to deal when cluster names are numeric

  # Check if there are missing columns (Cell types not selected) and add them as all 0s
  if (sum(lev_mod %in% colnames(ds_spots_metadata)) == (length(unique(se_obj@meta.data[, clust_vr])) + 1)) {
    ds_spots_metadata <- ds_spots_metadata[, lev_mod]
  } else {

    missing_cols <- lev_mod[which(!lev_mod %in% colnames(ds_spots_metadata))]
    ds_spots_metadata[missing_cols] <- 0
    ds_spots_metadata <- ds_spots_metadata[, lev_mod]
  }

  # Close progress bar
  close(pb)

  print(sprintf("Generation of %s test spots took %s mins", n,
                round(difftime(Sys.time(), start_gen, units = "mins"), 2)))
  print("output consists of a list with two dataframes, this first one has the weighted count matrix and the second has the metadata for each spot")
  return(list(topic_profiles = ds_syn_spots, cell_composition = ds_spots_metadata))
}

test_synthetic_performance <- function(test_spots_metadata_mtrx,
                                       spot_composition_mtrx) {
  # Check variables
  if (!is.matrix(test_spots_metadata_mtrx)) stop("ERROR: test_spots_metadata_mtrx must be a matrix object!")
  if (!is.matrix(spot_composition_mtrx)) stop("ERROR: spot_composition_mtrx must be a matrix object!")

  colnames(spot_composition_mtrx) <- gsub(pattern = "[[:punct:]]|[[:blank:]]", ".",
                                x = colnames(spot_composition_mtrx),
                                perl = TRUE)
  colnames(test_spots_metadata_mtrx) <- gsub(pattern = "[[:punct:]]|[[:blank:]]", ".",
                                   x = colnames(test_spots_metadata_mtrx),
                                   perl = TRUE)
  #load required packages
  suppressMessages(require(philentropy))

  ##### Get TRUE JSD between real-predicted proportions #####
  true_jsd_mtrx <- matrix(nrow = nrow(test_spots_metadata_mtrx), ncol = 1)
  tp <- 0; tn <- 0; fp <- 0; fn <- 0
  for (i in seq_len(nrow(test_spots_metadata_mtrx))) {

    # Create matrix to feed to JSD
    x <- rbind(test_spots_metadata_mtrx[i, ],
               spot_composition_mtrx[i, ])

    # Calculate JSD and save it in true_JSD_mtrx
    if(sum(spot_composition_mtrx[i, ]) > 0) {
      true_jsd_mtrx[i, 1] <- suppressMessages(JSD(x = x, unit = "log2",
                                                  est.prob = "empirical"))
    } else {
      true_jsd_mtrx[i, 1] <- 1
    }

    #### Calculate TP-TN-FP-FN ####
    for (index in colnames(test_spots_metadata_mtrx)) {
      if (x[1, index] > 0 & x[2, index] > 0) {
        tp <- tp + 1
      } else if (x[1, index] == 0 & x[2, index] == 0) {
        tn <- tn + 1
      } else if (x[1, index] > 0 & x[2, index] == 0) {
        fn <- fn + 1
      } else if (x[1, index] == 0 & x[2, index] > 0) {
        fp <- fp + 1
      }
    }; rm(index)

  }; rm(i)

  #### Performance metrics ####
  accuracy <- round((tp + tn) / (tp + tn + fp + fn), 2)
  sensitivity <- round(tp / (tp + fn), 2)
  specificity <- round(tn / (tn + fp), 2)
  precision <- round(tp / (tp + fp), 2)
  recall <- round(tp / (tp + fn), 2)
  F1 <- round(2 * ((precision * recall) / (precision + recall)), 2)

  quants_jsd <- round(quantile(matrixStats::rowMins(true_jsd_mtrx,
                                                    na.rm = TRUE),
                               c(0.25, 0.5, 0.75)), 5)

  cat(sprintf("The following summary statistics are obtained:
              Accuracy: %s,
              Sensitivity: %s,
              Specificity: %s,
              precision: %s,
              recall: %s,
              F1 score: %s,
              JSD quantiles: %s[%s-%s]",
              accuracy, sensitivity, specificity, precision, recall, F1,
              quants_jsd[[2]], quants_jsd[[1]], quants_jsd[[3]]), sep = "\n")

  cat("raw statistics are returned in the list - TP, TN, FP, FN, JSD quantiles",
      sep = "\n")
  return(list(TP = tp, TN = tn, FP = fp, FN = fn, JSD = quants_jsd))
}

topic_profile_per_cluster_nmf <- function(h,
                                          train_cell_clust) {

  # Check variables
  if (!is(h, "matrix")) stop("ERROR: h must be a matrix object!")
  if (! is(train_cell_clust, "vector")) stop("ERROR: train_cell_clust must be a vector/list object!")

  # Loading libraries
  suppressMessages(require(tibble))
  suppressMessages(require(dplyr))

  h_ds <- data.frame(t(h))
  h_ds[, "clust_vr"] <- train_cell_clust

  ct_topic_profiles <- h_ds %>%
    dplyr::group_by(clust_vr) %>%
    dplyr::summarise_all(list(median)) %>%
    tibble::remove_rownames() %>%
    tibble::column_to_rownames(var = "clust_vr") %>%
    as.matrix()

  ct_topic_profiles_t <- t(ct_topic_profiles)
  colnames(ct_topic_profiles_t) <- gsub("[[:punct:]]|[[:blank:]]",
                                        ".",
                                        colnames(ct_topic_profiles_t))

  return(ct_topic_profiles_t)
}

train_nmf <- function(se_sc,
                      mtrx_spatial,
                      cluster_markers,
                      clust_vr,
                      ntop = NULL,
                      transf = "cpm",
                      method = "nsNMF",
                      hvg = 3000,
                      assay = "RNA",
                      slot = "counts") {

  # Check variables
  if (!is.data.frame(cluster_markers)) stop("ERROR: cluster_markers_all must be a data frame object returned from Seurat::FindAllMarkers()!")
  if (is(se_sc) != "Seurat") stop("ERROR: se_obj must be a Seurat object!")
  if (!is.character(clust_vr)) stop("ERROR: clust_vr must be a character string!")
  # if (!is(mtrx_spatial, "Matrix")) stop("ERROR: mtrx_spatial must be a matrix object!")
  if (!(is.numeric(ntop) | is.null(ntop))) stop("ERROR: ntop must be numeric or NULL!")
  if (!is.character(transf)) stop("ERROR: transf must be a character string!")
  if (!is.character(method)) stop("ERROR: method must be a character string!")
  if (!(is.numeric(hvg) | hvg == "uns")) stop("ERROR: hvg must be a numeric or 'uns'!")

  # Loading libraries
  suppressMessages(require(NMF))
  suppressMessages(require(Seurat))
  suppressMessages(require(Matrix))
  suppressMessages(require(dplyr))
  suppressMessages(require(edgeR))

  print("Preparing Gene set")
  # Only train the model with genes shared between the scRNAseq and spatial data
  ## Remove rows with all gene counts 0
  mtrx_sc <- as.matrix(Seurat::GetAssayData(se_sc,
                                            assay = assay,
                                            slot = slot))

  genes_0_sc <- which(! rowSums(mtrx_sc == 0) == ncol(mtrx_sc))
  se_sc <- se_sc[genes_0_sc, ]

  genes_0_sp <- which(! rowSums(as.matrix(mtrx_spatial) == 0) == ncol(mtrx_spatial))
  mtrx_spatial <- mtrx_spatial[genes_0_sp, ]

  ## Remove non intersecting genes from the scRNAseq data
  genes_spatial <- rownames(mtrx_spatial)
  genes_sc <- rownames(Seurat::GetAssayData(se_sc,
                                            assay = assay,
                                            slot = slot))

  if (length(intersect(genes_sc, genes_spatial)) < 10) stop("Not enough genes in common between the single-cell and mixture dataset.")
  se_sc <- se_sc[intersect(genes_sc, genes_spatial), ]

  # Update mtrx_sc with the intersecting genes only
  mtrx_sc <- as.matrix(Seurat::GetAssayData(se_sc,
                                            assay = assay,
                                            slot = slot))

  ## Remove non intersecting genes from the marker list
  cluster_markers <- cluster_markers[cluster_markers$gene %in% rownames(se_sc), ]

  # Normalize count matrix
  print("Normalizing count matrix")
  if (transf == "uv") {
    count_mtrx_t <- scale(t(mtrx_sc),
                        center = FALSE,
                        scale = apply(mtrx_sc, 1, sd, na.rm = TRUE))
    count_mtrx <- t(count_mtrx_t)

  } else if (transf == "raw") {
    count_mtrx <- mtrx_sc
  }

  # Rank of the model equals the number of cell types
  k <- length(unique(se_sc@meta.data[, clust_vr]))

  #################################
  ###### Initialize the model #####
  #################################
  # Train NMF model
  start_t <- Sys.time()

  # Define initial seeding model and set the right type
  if (method == "nsNMF") mod <- "NMFns" else mod <- "NMFstd"
  if (is.numeric(hvg)) {
    print("Seeding initial matrices")
    # Get init seeding matrices
    init_mtrx <- seed_init_mtrx_nmf(cluster_markers = cluster_markers,
                                    se_obj = se_sc,
                                    ntop = ntop,
                                    clust_vr = clust_vr)
    # Initialize the matrix with the seeded matrices
    nmf_init <- NMF::nmfModel(W = init_mtrx[["W"]],
                              H = init_mtrx[["H"]],
                              model = mod)
    print("Training...")
    nmf_mod <- NMF::nmf(x = count_mtrx,
                        rank = k,
                        seed = nmf_init,
                        method = method)

  } else if (hvg == "uns") {
    nmf_mod <- NMF::nmf(x = count_mtrx,
                        rank = k,
                        method = method)
  }


  total_t <- round(difftime(Sys.time(), start_t, units = "mins"), 2)
  print(sprintf("Time to train NMF model was %smins", total_t))

  return(list(nmf_mod, as.vector(se_sc@meta.data[, clust_vr])))
}