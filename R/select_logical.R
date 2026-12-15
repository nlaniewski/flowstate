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
#'
#' @returns UPDATES BY REFERENCE:
#' * `flowstate`; adds a column (logical) named `select.quantile`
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
#' # transform
#' transform_flowstate(fs)
#'
#' # UPDATES BY REFERENCE -- adds a new column named 'select.quantile'
#' select_quantile(fs, probs = c(0.0005, 0.9995))
#' fs[, .N, by = select.quantile]
#'
#' # visualize
#' plot(fs[, .(CD3, CD8, select.quantile, id.flowstate)])
#'
#' # subset to retain only events in quantile range
#' fs <- subset(fs, select.quantile)
#' fs[, .N, by = select.quantile]
#'
#' # after the subset, the column is now redundant
#' all(fs[['select.quantile']])
#'
#' # NULL it out
#' fs[,'select.quantile' := NULL]
#'
#' # API usage: use 'select_quantile' on a single column
#' vec <- select_quantile(fs[, .(CD3)], probs = c(0.01, 0.99))[['select.quantile']]
#' fs[, select.quantile := vec]
#'
#' plot(fs[, .(CD3, CD8, select.quantile)], bins = 100)
#'
select_quantile <- function(flowstate, probs = c(0.0005, 0.9995), j){
  ## j-level attribute: TYPE
  type.string <- unlist(lapply(flowstate, attr, which = 'TYPE', exact = TRUE))
  ## scatter and raw/unmixed fluorescence (linear values)
  type.string <- grep("scatter|fluor", type.string, ignore.case = T, value = T)
  ## initialize a logical
  flowstate[, select.quantile := TRUE]
  ## loop through and set to FALSE any event in any j that is out-of-bounds
  for(j in names(type.string)){
    data.table::set(
      x = flowstate,
      i = flowstate[
        ,
        j = .I[!data.table::`%between%`(
          .SD[[j]],
          stats::quantile(.SD[[j]], probs = probs)
        )]
      ],
      j = 'select.quantile',
      value = FALSE
    )
  }
  ##
  invisible(flowstate)
}
