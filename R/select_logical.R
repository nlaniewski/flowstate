#' @title Create a column (logical) for selecting against saturating events
#' @description
#' A new column (logical) named `select.nonsaturating` is added (assignment by reference) and any/all events that are at detector limits -- as defined by the '$PnR' value in `'parameters'` -- will be marked as `FALSE` with non-saturating events marked as `TRUE`.
#'
#' Detection of saturating events requires linear (non-transformed) values and as such should be performed before [transform_flowstate].
#'
#' @param flowstate A `flowstate` object as returned from [flowstate].
#' @param adjust Numeric - default `1E-3`; adjusts the max range value (`R - (R * adjust)`).
#'
#' @returns UPDATES BY REFERENCE:
#' *  `flowstate`; adds a column (logical) named `select.nonsaturating`
#'
#' Invisibly returns `flowstate`.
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
#' # UPDATES BY REFERENCE -- adds a new column named 'select.nonsaturating'
#' select_nonsaturating(fs)
#' fs[, .N, by = select.nonsaturating]
#'
#' # visualize
#' plot(fs[, .(`FSC-A`, `SSC-A`, select.nonsaturating)])
#'
#' # use an adjustment factor
#' select_nonsaturating(fs, adjust = 5E-1)
#' fs[, .N, by = select.nonsaturating]
#' plot(fs[, .(`FSC-A`, `SSC-A`, select.nonsaturating)])
#'
#' #subset to retain only non-saturating events
#' fs <- subset(fs, select.nonsaturating)
#' fs[, .N, by = select.nonsaturating]
#'
#' #after the subset, the column is now redundant
#' all(fs[['select.nonsaturating']])
#'
#' #NULL it out
#' fs[,'select.nonsaturating' := NULL]
#'
select_nonsaturating <- function(flowstate, adjust = 1E-3){
  ## j-level attribute: TYPE
  type.string <- unlist(lapply(flowstate, attr, which = 'TYPE', exact = TRUE))
  ## scatter and raw/unmixed fluorescence (linear values)
  type.string <- grep("scatter|fluor", type.string, ignore.case = T, value = T)
  ## j-level attribute: R
  R <- unlist(lapply(flowstate, attr, which = 'R', exact = TRUE))
  storage.mode(R) <- "numeric"
  ## initialize a logical
  flowstate[, select.nonsaturating := TRUE]
  ## loop through and set to FALSE any event in any j that is saturating
  for(j in names(type.string)){
    r.val <- R[[j]] - (R[[j]] * adjust)
    data.table::set(
      x = flowstate,
      i = flowstate[, .I[.j > r.val], env = list(.j = j)],
      j = 'select.nonsaturating',
      value = FALSE
    )
  }
  ##
  invisible(flowstate)
}

#' @title Create a column (logical) for selecting against events below/above a quantile range
#'
#' @description
#' A new column (logical) named `select.quantile` is added (assignment by reference) and any/all events that are in-bounds -- as defined by the `probs` argument -- will be marked as `TRUE` with out-of-bounds events marked as `FALSE`.
#'
#' @inheritParams stats::quantile
#' @param flowstate A `flowstate` object as returned from [flowstate].
#' @param j Character vector -- default `NULL`; must match to columns (`j`) in `flowstate` (see `names(flowstate)`). Each j will use `probs` as defined.
#'
#' @returns UPDATES BY REFERENCE:
#'
#' | Object | &nbsp;&nbsp;&nbsp; | In-place Assignment |
#' | :- | :- | :- |
#' | `flowstate` | | adds a column (logical) named `select.quantile` |
#' | `j` | | adds a `j`-level attribute named `select.quantile_probs` |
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
#' # UPDATES BY REFERENCE -- adds a new column named 'select.quantile'
#' select_quantile(fs, probs = c(0.0005, 0.9995))
#' fs[, .N, by = select.quantile]
#'
#' # visualize
#' plot(fs[, .(CD3, CD8, select.quantile, id.flowstate)], bins = 50)
#'
#' # subset to retain only events in quantile range
#' fs <- subset(fs, select.quantile)
#' fs[, .N, by = select.quantile]
#'
#' # after the subset, the column is now redundant
#' all(fs[['select.quantile']])
#'
#' # NULL it out
#' fs[, 'select.quantile' := NULL]
#'
select_quantile <- function(flowstate, probs = c(0.0005, 0.9995), j = NULL) {
  ## check object for class
  stopifnot(isa(flowstate, "flowstate"))

  ## j-level attribute name
  attr.nm <- "select.quantile_probs"

  ## check for 'select.quantile' or associated j-level attributes; conditional strip
  has.j <- "select.quantile" %in% names(flowstate)
  probs.existing <- lapply(flowstate, attr, attr.nm, exact = TRUE)
  probs.existing <- Filter(Negate(is.null), probs.existing)

  if (!has.j && length(probs.existing) > 0L) {
    for (col in names(probs.existing)) {
      data.table::setattr(flowstate[[col]], attr.nm, NULL)
    }
    probs.existing <- list()
  }

  ## j-level attribute: TYPE (scatter and raw/unmixed fluorescence)
  type.string <- unlist(lapply(flowstate, attr, which = "TYPE", exact = TRUE))
  type.string <- grep("scatter|fluor", type.string, ignore.case = TRUE, value = TRUE)
  j.valid     <- names(type.string)

  ## determine target columns & whether to update stored probs
  recompute <- is.null(j) && missing(probs) && length(existing.probs) > 0L

  if (recompute) {
    j.quantile <- names(probs.existing)
    reset      <- TRUE
  } else {
    if (!is.null(j)) {
      j.quantile <- intersect(j, j.valid)
      if (length(j.quantile) == 0L) {
        stop("None of the specified 'j' columns match to TYPE `scatter|fluor`")
      }
    } else {
      j.quantile <- j.valid
    }

    ## check/update j-level attribute; in-place assignment
    reset <- FALSE
    for (col in j.quantile) {
      .probs <- attr(flowstate[[col]], attr.nm, exact = TRUE)
      if (!is.null(.probs) && !identical(.probs, probs)) {
        reset <- TRUE
      }
      data.table::setattr(x = flowstate[[col]], name = attr.nm, value = probs)
    }
  }

  ## stage columns
  if (reset || !has.j) {
    in.bounds <- rep(TRUE, nrow(flowstate))
    j.staged  <- names(flowstate)[vapply(flowstate, function(x) {
      !is.null(attr(x, attr.nm, exact = TRUE))
    }, logical(1L))]
  } else {
    in.bounds <- flowstate[["select.quantile"]]
    j.staged  <- j.quantile
  }

  ## update in.bounds vector for each staged column using column-specific probs
  for (col in j.staged) {
    x         <- flowstate[[col]] # vector pointer (no-copy)
    .probs    <- attr(x, attr.nm, exact = TRUE)
    q         <- stats::quantile(x, probs = .probs, na.rm = TRUE)
    in.bounds <- in.bounds & data.table::`%between%`(x, q)
  }

  ## in-place assignment
  data.table::set(
    x     = flowstate,
    j     = "select.quantile",
    value = in.bounds
  )

  ## return
  invisible(flowstate)
}
