spill_string.to.matrix <- function(spill.string){
   spill.split <- strsplit(spill.string, ",")[[1]]
   n.cols <- as.numeric(spill.split[1])
   col.names <- spill.split[2:(n.cols + 1)]
   vals <- as.numeric(spill.split[(n.cols + 2):length(spill.split)])

   matrix(
     data = vals,
     ncol = n.cols,
     byrow = TRUE,
     dimnames = list(col.names, col.names)
   )
}

parameters_from_keywords <- function(keywords){
  ## using the return of readFCS::readTEXT()
  ### keyword-value pairs

  ## number of parameters
  par.n <- as.numeric(keywords[["$PAR"]])
  ## regex pattern to find '$P#' and 'P#'
  ### required parameters are prefixed by '$'
  ### custom/instrument-specific parameters begin with 'P'
  par.pattern <- "^\\$?P\\d+"
  parameter.names <- grep(
    pattern = par.pattern,
    x = names(keywords),
    value = TRUE
  )
  ## parameters -- named vector
  pars <- trimws(unlist(keywords[parameter.names]))
  ## split parameters vector into 'types' -- list
  par.types <- split(
    x = pars,
    f = factor(sub(par.pattern, "", names(pars)))
  )
  ## convert to numeric
  pars.numeric <- names(which(sapply(par.types, function(par) {
    !anyNA(suppressWarnings(as.numeric(par)))
  })))
  for(par in pars.numeric){
    .names <- names(par.types[[par]])
    par.types[[par]] <- stats::setNames(as.numeric(par.types[[par]]), nm = .names)
  }
  ## create a data.table
  parameters.dt <- data.table::data.table(par = paste0('$P', seq(par.n)))
  ## fill the data.table by 'par.type'
  for(j in names(par.types)){
    par.vec <- par.types[[j]]
    par.i <- as.integer(gsub("\\D+", "", names(par.vec)))
    data.table::set(
      parameters.dt,
      i = par.i,
      j = j,
      value = par.vec
    )
  }
  ## return
  invisible(parameters.dt)
}

keywords_required <- c(
  "$BEGINANALYSIS", "$BEGINDATA", "$BEGINSTEXT", "$BYTEORD",
  "$DATATYPE", "$ENDANALYSIS", "$ENDDATA", "$ENDSTEXT", "$MODE",
  "$NEXTDATA", "$PAR", "$PnB", "$PnE", "$PnN", "$PnR", "$TOT"
)

attributes_flowstate <- c('keywords', 'parameters', 'spill')
attributes_flowstate_j <- c('transformed')

## add keywords related to originality/modification
### as defined for FCS 3.1
keywords_originality <- function(){
  list(
    '$ORIGINALITY' = "DataModified",
    '$LAST_MODIFIED' = toupper(format(Sys.time(), "%d-%b-%Y %H:%M:%OS2")),
    '$LAST_MODIFIER' = sprintf("flowstate_%s", utils::packageVersion("flowstate"))
  )
}

#' @title Print method for flowstate objects
#'
#' @param x An object of class flowstate; as returned from `flowstate_object`.
#' @param ... Additional arguments passed to [data.table][data.table::print.data.table].
#'
#' @return Invisibly returns `flowstate`; prints to the console.
#' @import data.table
#' @export
print.flowstate <- function(x, ...) {
  print.attrs <- attributes_flowstate[
    attributes_flowstate %in% names(attributes(x))
  ]
  print.attrs <- paste0(print.attrs, collapse = "  ")
  if (!data.table::shouldPrint(x)) {
    return(invisible(x))
  }
  NextMethod()
  cat("\nflowstate attributes:", print.attrs, "\n")
  invisible(x)
}

#' @export
`[.flowstate` <- function(x, ...) {
  ## save class(es)
  saved.class <- class(x)
  ## save custom 'flowstate' attributes
  attr_names <- intersect(attributes_flowstate, names(attributes(x)))
  saved.attributes <- attributes(x)[attr_names]

  ## save custom j attributes
  saved.j.attributes <- lapply(x, function(j) {
    j_names <- intersect(attributes_flowstate_j, names(attributes(j)))
    if (length(j_names)) attributes(j)[j_names] else NULL
  })
  saved.j.attributes <- Filter(Negate(is.null), saved.j.attributes)

  ## temporarily strip the 'flowstate' class (by reference)
  ### preserves '.internal.selfref' pointer
  data.table::setattr(x, "class", setdiff(saved.class, "flowstate"))

  ## restore saved class/attributes on 'x' on exit
  ### for `:=` and errors
  on.exit({
    data.table::setattr(x, "class", saved.class)
    for (nm in attr_names) {
      data.table::setattr(x, nm, saved.attributes[[nm]])
    }
    for (j_nm in intersect(names(saved.j.attributes), names(x))) {
      j_attrs <- saved.j.attributes[[j_nm]]
      for (a_nm in names(j_attrs)) {
        if (is.null(attr(x[[j_nm]], a_nm, exact = TRUE))) {
          data.table::setattr(x[[j_nm]], a_nm, j_attrs[[a_nm]])
        }
      }
    }
  }, add = TRUE)

  ## evaluate the subset expression
  res <- NextMethod()

  ## if '.internal.selfref' is identical (`:=` was used)
  if (identical(res, x)) {
    return(invisible(res))
  }

  ## if subset returns a data.table, attach/restore custom classes and attributes
  if (data.table::is.data.table(res)) {
    data.table::setattr(res, "class", saved.class)
    for (nm in attr_names) {
      data.table::setattr(res, nm, saved.attributes[[nm]])
    }
    for (j_nm in intersect(names(saved.j.attributes), names(res))) {
      j_attrs <- saved.j.attributes[[j_nm]]
      for (a_nm in names(j_attrs)) {
        if (is.null(attr(res[[j_nm]], a_nm, exact = TRUE))) {
          data.table::setattr(res[[j_nm]], a_nm, j_attrs[[a_nm]])
        }
      }
    }
  }

  res
}
