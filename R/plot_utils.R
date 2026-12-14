#' Dimensional plot for Subtypist results
#'
#' @param object A Seurat object.
#' @param result.table A data frame containing annotation results.
#' @param results.list Subtypist result list
#' @param reduction Name of the dimensionality reduction to use.
#' @param resolution A vector of resolution values for which to retrieve annotation columns.
#' @param show Type of annotation to visualize. One of: 'Result_clusterIndex', 'initial.clusterIndex', 'molecular_phenotype'.
#' @param label Whether to label clusters on the plot.
#' @param label.size Size of the cluster labels.
#' @param label.color Color of the cluster labels.
#' @param label.box Whether to draw a box around cluster labels.
#' @param repel Whether to repel text labels.
#' @param cells.highlight Cells to highlight on the plot.
#' @param cols.highlight Color(s) for highlighted cells.
#' @param sizes.highlight Size(s) for highlighted cells.
#' @param na.value Color for NA values.
#' @param ncol Number of columns if combining multiple plots.
#' @param combine Whether to combine plots.
#' @param raster Whether to use rasterized plotting.
#' @param raster.dpi DPI for rasterized output.
#' @param prefix Prefix for new metadata columns. Default is `"Subtypist"`.
#' @param suffix A character suffix to append to the new annotation column names
#' @param meta.prefix Prefix of phenotype metadata columns.
#' @param select_index A named integer vector specifying which phenotype to select for each class (merged_cluster). Names should match cluster IDs in the `merged_cluster` column of the result table.
#'
#' @return A ggplot2 object.
#' @export
#'
#' @examples Subtypist_Dimplot(object = res[[1]], result.table = res[[2]], resolution = c(0.1), show = "molecular_phenotype")
Subtypist_Dimplot <- function(object=NULL,result.table=NULL,results.list=NULL,
                                reduction=NULL,resolution=NULL,show=NULL,
                                label = FALSE,label.size = 4,label.color = 'black',
                                label.box = FALSE,repel = FALSE,cells.highlight = NULL,
                                cols.highlight = '#DE2D26',sizes.highlight = 1,na.value = 'grey50',
                                ncol = NULL,combine = TRUE,raster = NULL,raster.dpi = c(512, 512),prefix='Subtypist',suffix=NULL,select_index= NULL,meta.prefix='phenotypic_molecules_'){
  if (!is.null(results.list)) {
    object <- results.list[["Object"]]
    result.table <- results.list[["result.table"]]
  }
  if (is.null(object)) stop("Please provide a Seurat object.")
  if (!length(resolution)) stop("Please provide at least one resolution.")
  show <- match.arg(show, c("Result_clusterIndex", "initial.clusterIndex", "molecular_phenotype"))
  groups <- character()
  for (r in unique(as.character(resolution))) {
    cluster <- .subtypist_cluster_column(prefix, r, suffix)
    group <- switch(show,
      Result_clusterIndex = cluster,
      initial.clusterIndex = paste0("initial_cluster_", r),
      molecular_phenotype = paste0(meta.prefix, r)
    )
    metadata <- colnames(object[[]])
    if (!group %in% metadata || (show == "molecular_phenotype" && !is.null(select_index))) {
      rows <- if (!is.null(result.table)) result.table[as.character(result.table$resolution) == r, , drop = FALSE]
      if (!cluster %in% metadata || is.null(rows) || !nrow(rows)) {
        warning("Skipping resolution ", r, ": missing labels or results.")
        next
      }
      if (show == "initial.clusterIndex") {
        labels <- vapply(rows$initial_cluster, paste, collapse = ", ", FUN.VALUE = character(1))
        object[[group]] <- labels[match(object[[cluster, drop = TRUE]], rows$merged_cluster)]
      } else if (show == "molecular_phenotype") {
        if (group %in% metadata) object[[group]] <- NULL
        object <- AddSubtypist(object, resolution = r, result.table = rows,
                               prefix = prefix, suffix = suffix, select_index = select_index,
                               meta.prefix = meta.prefix)
      }
    }
    if (show == "molecular_phenotype") {
      labels <- as.character(object[[group, drop = TRUE]])
      missing.label <- is.na(labels) | !nzchar(trimws(labels))
      if (any(missing.label)) {
        labels[missing.label] <- "Unassigned"
        object[[group]] <- labels
      }
    }
    groups <- c(groups, group)
  }
  if (!length(groups)) stop("No matching resolution to plot.")

  Seurat::DimPlot(
    object, reduction = reduction, group.by = groups, ncol = ncol,
    label = label, label.size = label.size, label.color = label.color,
    label.box = label.box, repel = repel, cells.highlight = cells.highlight,
    cols.highlight = cols.highlight, sizes.highlight = sizes.highlight,
    na.value = na.value, combine = combine, raster = raster, raster.dpi = raster.dpi
  )
}
