spillover.update.external <- function(flowstate, spillover.flowjo.path.csv){
  ##read previously exported spillover matrix (.csv) from FlowJo
  spill.mat.external <- utils::read.csv(
    spillover.flowjo.path.csv,
    check.names = FALSE,
    row.names = NULL
  )
  ##drop column 1
  if(is.character(spill.mat.external[,1])){
    spill.mat.external <- spill.mat.external[-1]
  }
  ##split column names using the FlowJo delimiter
  cols.split <- strsplit(colnames(spill.mat.external), " :: ")
  ##which split matches the names of flowstate[['spill']]
  split.index <- which(sapply(seq(unique(sapply(cols.split, length))), function(i){
    all(sapply(cols.split, '[[', i) %in% names(flowstate$spill))
  }))
  ##update the column names
  colnames(spill.mat.external) <- sapply(cols.split, '[[', split.index)
  ##update flowstate[['spill']]
  for(j in names(flowstate$spill)){
    data.table::set(
      x = flowstate$spill,
      j = j,
      value = spill.mat.external[[j]]
    )
  }
}
#' @title Update the values of `spill` (`flowstate` table-level attribute)
#'
#' @param flowstate A `flowstate` object as returned from [flowstate].
#' @param i Character string -- row; must match to a name in  `names(attr('flowstate', 'spill'))`.
#' @param j Character string -- column; must match to a name in  `names(attr('flowstate', 'spill'))`.
#' @param value Numeric; correction value to be used during compensation.
#'
#' @returns UPDATES BY REFERENCE:
#'
#' | Object | &nbsp;&nbsp;&nbsp; | In-place Assignment |
#' | :- | :- | :- |
#' | `spill` (table-level attribute) | | updates `spill[i, j]` with the defined correction value. |
#'
#' Invisibly returns `flowstate`.
#'
#' @export
#'
#' @examples
#'
#' fcs.file.paths <- system.file("extdata", package = "flowstate") |>
#' list.files(full.names = TRUE, pattern = "BLOCK.*.fcs")
#'
#' # read multiple .fcs file as a concatenate
#' fs <- flowstate(fcs.file.paths, concatenate = TRUE)
#' names_flowstate(fs)
#'
#' # indices (i and j)
#' i <- "CD4"
#' j <- "CD8"
#'
#' # original value
#' spill <- attr(fs, 'spill')
#' spill[which(names(spill) == i)][[j]]
#'
#' # update the indexed value
#' spillover_update.value(fs, i, j, value = 0.03)
#'
#' # updated value (in place assignment)
#' attr(fs, 'spill')[which(names(spill) == i)][[j]]
#'
spillover_update.value <- function(flowstate, i, j, value){
  ## check object for class and 'spill
  stopifnot(
    isa(flowstate, "flowstate"),
    'spill' %in% names(attributes(flowstate)),
    all(c(i, j) %in% names(attr(flowstate, 'spill')))
  )

  spill <- attr(flowstate, 'spill', exact = TRUE)

  ##
  data.table::set(
    x = spill,
    i = which(names(spill) == i),
    j = j,
    value = value
  )
}

#' @title Compensate `flowstate` using values stored in `spill`
#'
#' @param flowstate A `flowstate` object as returned from [flowstate].
#' @param decompensate Logical; if `TRUE`, will return data values to their original state.
#'
#' @returns UPDATES BY REFERENCE:
#'
#' | Object | &nbsp;&nbsp;&nbsp; | In-place Assignment |
#' | :- | :- | :- |
#' | `flowstate` | | applies compensation to data using values stored in `spill` |
#'
#' Invisibly returns `flowstate`.
#'
#' @export
#'
#' @examples
#'
#' fcs.file.paths <- system.file("extdata", package = "flowstate") |>
#' list.files(full.names = TRUE, pattern = "BLOCK.*.fcs")
#'
#' # read multiple .fcs file as a concatenate
#' fs <- flowstate(fcs.file.paths, concatenate = TRUE)
#' names_flowstate(fs)
#'
#' # transform
#' transform_flowstate(fs)
#'
#' # over-compensated data
#' plot(fs[, .(CD4, CD8)], bins = 100) +
#'   ggplot2::labs(title = "Over-compensated")
#'
#' # update a spill value
#' spillover_update.value(fs, "CD8", "CD4", 0.03)
#'
#' # apply compensation
#' attr(fs, 'spill') |> attr('applied')
#' spillover_apply(fs)
#' attr(fs, 'spill') |> attr('applied')
#'
#' # compensated data
#' plot(fs[, .(CD4, CD8)], bins = 100) +
#'   ggplot2::labs(title = "Compensated")
#'
#' # return data values to original state by decompensating
#' spillover_apply(fs, decompensate = TRUE)
#'
#' plot(fs[, .(CD4, CD8)], bins = 100) +
#'   ggplot2::labs(title = "Decompensated -- Original Values")
#'
spillover_apply <- function(flowstate, decompensate = FALSE){
  ##
  stopifnot(
    isa(flowstate, "flowstate"),
    !is.null(attr(flowstate, "spill", exact = TRUE))
  )

  ##
  spill <- data.table::copy(attr(flowstate, 'spill'))
  applied <- attr(spill, 'applied')

  if(applied && isFALSE(decompensate)){
    stop("Spillover has already been applied.")
  }

  spill <- as.matrix(spill)

  spill.index <- (
    which(spill != 0 & spill != 1 & spill != 1E-6, arr.ind = TRUE)
    |> as.vector()
    |> unique()
    |> sort()
  )

  spill <- spill[spill.index, spill.index]

  ##
  transform_flowstate(flowstate, inverse = T)

  ## preserve j-level attributes
  attributes.j <- sapply(colnames(spill), function(j) {
    attributes(flowstate[[j]])
  }, simplify = F)

  ## compensate; matrix multiplication
  flowstate[
    ,
    (colnames(spill)) := as.data.frame(as.matrix(.SD) %*% if(decompensate){
      spill
    }else{
      solve(spill)
    }),
    .SDcols = colnames(spill)
  ]

  ## restore j-level attributes
  for(j in names(attributes.j)){
    for(a_nm in names(attributes.j[[j]])){
      data.table::setattr(
        x = flowstate[[j]],
        name = a_nm,
        value = attributes.j[[j]][[a_nm]]
      )
    }
  }

  ##
  transform_flowstate(flowstate)

  ##
  data.table::setattr(
    x = attr(flowstate, 'spill'),
    name = 'applied',
    value = ifelse(decompensate, FALSE, TRUE)
  )

  ##
  invisible(flowstate)
}
##
