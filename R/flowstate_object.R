.flowstate <- function(fcs.file.path, parameter.fix = NULL){
  ## read fcs data (matrix |> data.table)
  fcs <- readFCS::readDATA(fcs.file.path) |> data.table::as.data.table()
  ## read TEXT (keywords)
  keywords <- readFCS::readTEXT(fcs.file.path)
  ## keyword-value pairs that denote parameters |> data.table
  parameters <- parameters_from_keywords(keywords)
  ## required keywords
    kw.required <- keywords[names(keywords) %in% keywords_required]
  ## drop required and parameter keyword-value pairs from 'keywords'
  keywords <- keywords[!names(keywords) %in% keywords_required]
  i.parameters <- grep("^\\$?P\\d+", names(keywords), ignore.case = T)
  keywords <- keywords[-i.parameters]
  keywords <- c(keywords, keywords_originality())
  ## check for 'spillover'
  ### if found, convert the string to matrix and drop from 'keywords'
  ### add as an attribute to 'fcs'
  spill.name <- grep("\\$SPILL(OVER)?\\b", names(keywords), value = T)
  if(length(spill.name) == 1){
    spill.string <- keywords[[spill.name]]
    spill <- spill_string.to.matrix(spill.string)
    keywords[[spill.name]] <- NULL
    data.table::setattr(fcs, 'spill', data.table::as.data.table(spill))
  }
  ## 'keywords' to data.table
  keywords <- data.table::as.data.table(keywords)
  ## add a unique identifier to 'fcs' and 'keywords'
  keywords[, id.flowstate := factor(keywords[['TUBENAME']])]
  fcs[, id.flowstate := factor(keywords[['TUBENAME']])]
  ## add attributes to 'keywords'
  data.table::setattr(keywords, 'required', unlist(kw.required))
  ## add attributes to 'fcs'
  data.table::setattr(fcs, 'keywords', keywords)
  ## 'parameter.fix' if defined
  if(!is.null(parameter.fix)){
    for(parm.name in names(parameter.fix)){
      parameters[N == parm.name, S := parameter.fix[[parm.name]]]
    }
  }
  ## add 'TYPE' to 'parameters'
  if(!'TYPE' %in% names(parameters)){
    parameters[grepl("^[FS]SC", N), TYPE := "Scatter"]
    parameters[N == 'Time', TYPE := "Time"]
    parameters[!is.na(S), TYPE := "Fluorescence"]#this is not robust; needs improvement
  }
  ## add attributes to 'fcs'
  data.table::setattr(fcs, 'parameters', parameters)
  ## add attributes to 'fcs' j -- 'cofactor'
  type.transform <- parameters[
    i = grepl("fluorescence", TYPE, ignore.case = T),
    j = .SD,
    .SDcols = intersect(names(parameters), c('N', 'S'))
  ] |> unlist(use.names = F) |> unique()

  for(j in type.transform[type.transform %in% names(fcs)]){
    data.table::setattr(x = fcs[[j]], name = 'cofactor', value = FALSE)
  }
  ## add 'flowstate' as a class (prepend)
  data.table::setattr(fcs, "class", c("flowstate", class(fcs)))
  ## invisibly return; add a print '[]' to flag the data.table
  invisible(fcs[])
}

#' @title `flowstate`: read, parse, and store .fcs data
#'
#' @description
#' [Flow Cytometry Standard](https://pmc.ncbi.nlm.nih.gov/articles/PMC2892967/) files are read, parsed and stored as objects (S3) of [class] `'flowstate'`.
#'
#' The individual segments (`TEXT` and `DATA`) of the FCS file are parsed and stored as follows:
#' * the `DATA` segment is [read][readFCS::readDATA()] and converted from matrix to a [data.table][data.table::data.table].
#'    + contains raw/linear measurement values (scatter, MFI, Time, etc.)
#' * the `TEXT` segment is [read][readFCS::readTEXT()], parsed, and stored as the following attached attributes to the main object:
#'    + `parameters` -- a [data.table][data.table::data.table] containing instrument-specific parameters ('$P#N', '$P#S', etc.).
#'    + `keywords` -- a [data.table][data.table::data.table] containing instrument/sample-specific keyword-value pairs (metadata).
#'    + `spill` -- a [data.table][data.table::data.table] containing spillover values (if present).
#'
#' @details
#' Access the individual attributes as follows:
#' * `attr(x, 'parameters')`
#' * `attr(x, 'keywords')`
#' * `attr(x, 'spill')`
#'
#' Other `flowstate` functions operate on the entire object and access specific attributes as needed; depending on the function, the object undergoes 'assignment by reference' (see [data.table::set]).
#'
#' @param fcs.file.paths Character string(s); usually path(s) returned from [list.files].
#' @param parameter.fix Named vector -- default `NULL`; if defined, the name(s) of the vector must match to 'P#N' with the 'fix' ascribed to 'P#S' (see examples for usage).
#' @param concatenate Logical -- default `FALSE`; if `TRUE`, the list of flowstates will be combined into a single flowstate.
#'
#' @returns For a single file: an object of class `flowstate`; for multiple files: a named list of `flowstates`; for concatenated files: an object of class `flowstate`
#' @references Directly/heavily-inspired by:
#'
#' [flowCore][flowCore::flowFrame]:
#'
#' Ellis B, Haaland P, Hahne F, Le Meur N, Gopalakrishnan N, Spidlen J, Jiang M, Finak G (2024). _flowCore: flowCore: Basic
#' structures for flow cytometry data_. doi:10.18129/B9.bioc.flowCore <https://doi.org/10.18129/B9.bioc.flowCore>, R package
#' version 2.22.0, <https://bioconductor.org/packages/flowCore>.
#'
#' [data.table][data.table::data.table]:
#'
#' Barrett T, Dowle M, Srinivasan A, Gorecki J, Chirico M, Hocking T, Schwendinger B, Krylov I (2025).
#' data.table: Extension of 'data.frame'. R package version 1.17.99, https://r-datatable.com.
#' @export
#'
#' @examples
#'
#' fcs.file.paths <- system.file("extdata", package = "flowstate") |>
#' list.files(full.names = TRUE, pattern = "BLOCK.*.fcs")
#'
#' #read a single .fcs file as a flowstate
#' fs <- flowstate(fcs.file.paths[1])
#' class(fs)
#' names(fs)
#' names(attributes(fs))
#' fs
#' fs[, levels(id.flowstate)] #one sample
#' attr(fs, 'keywords')
#' attr(fs, 'parameters')
#' attr(fs, 'spill')
#'
#' #usage example for 'parameter.fix'
#' #assume 'BUV395-A' ('$P11N') is mislabeled ('$P11S')
#' fs <- flowstate(
#'  fcs.file.paths[1],
#'  parameter.fix = c("BUV395-A" = "CorrectLabel")
#' )
#' attr(fs, 'parameters')[par == '$P11']
#'
#' #read multiple .fcs file as a list of flowstates
#' fs <- flowstate(fcs.file.paths)
#' class(fs)
#' names(fs) #fcs file names as list names
#' class(fs[[1]]) #index the list
#' names(fs[[1]]) #index the list
#'
#' #read multiple .fcs file as a concatenate
#' fs <- flowstate(fcs.file.paths, concatenate = TRUE)
#' class(fs)
#' names(fs)
#' names(attributes(fs))
#' fs[, levels(id.flowstate)] #three samples
#'
flowstate <- function(fcs.file.paths, parameter.fix = NULL, concatenate = FALSE){
  ## add names to 'fcs.files.paths'
  fcs.file.paths <- stats::setNames(
    fcs.file.paths,
    nm = basename(fcs.file.paths)
  )
  ## a list of flowstates
  flowstates <- lapply(
    fcs.file.paths,
    .flowstate,
    parameter.fix = parameter.fix
  )

  ## return the object(s)
  if(length(flowstates) == 1){
    return(flowstates[[1]])
  }else{
    if(concatenate){
      return(concatenate(flowstates))
    }else{
      return(flowstates)
    }
  }
}

is.flowstate <- function(x) {
  inherits(x, "flowstate")
}

concatenate <- function(x){
  ## tests
  stopifnot(
    "must be a list"= isa(x, 'list'),
    "must be a list of 'flowstates'" = all(sapply(x, isa, 'flowstate')),
    "must have the same classes (order-and-name match)" =
      length(unique(lapply(x, class))) == 1L,
    "must have the same number of columns in each" = all(sapply(x, ncol)),
    "must have the same columns (order-and-name match)" =
      length(unique(lapply(x, names))) == 1L
  )

  ## save classes
  saved.class <- unlist(unique(lapply(x, class)))
  ## save 'flowstate' table-level attributes
  attr_names <- lapply(x, function(flowstate) {
    intersect(attributes_flowstate, names(attributes(flowstate)))
  })
  attr_names <- unlist(unique(attr_names))

  saved.attributes <- lapply(x, function(flowstate) {
    attr.list <- sapply(attr_names, function(a_nm) {
      data.table::copy(attr(flowstate, a_nm))
    })
    ## identifier
    id <- attr.list[['keywords']][['id.flowstate']]
    ## add an identifier to 'parameters'
    attr.list[['parameters']][, id.flowstate := id]
    ## add an identifier to 'spill'
    attr.list[['spill']][, id.flowstate := id]
    return(attr.list)
  })

  ## rbind the main objects
  ### preserves j-level attributes ('factor', 'cofactor')
  ### strips table-level attributes
  xc <- data.table::rbindlist(x)

  ## restore classes
  data.table::setattr(xc, 'class', saved.class)

  ## restore table-level attributes
  for(a_nm in attr_names){
    data.table::setattr(
      x = xc,
      name = a_nm,
      value = data.table::rbindlist(lapply(saved.attributes, '[[', a_nm))
    )
  }

  ## invisibly return
  invisible(xc)
}

names_flowstate <- function(flowstate, type = c("S", "N")){
  ## class check
  if (!is.flowstate(flowstate)) {
    stop("Object must be of class 'flowstate'.", call. = FALSE)
  }
  ## conditional -- raw files do not have '$P#S'
  if(!'S' %in% names(attr(flowstate, 'parameters'))){
    ## silently exit the function if 'S' is not in 'parameters'
    return(invisible(NULL))
  }else{
    ## for setting names, access 'parameters' attribute
    parameters <- data.table::copy(attr(flowstate, 'parameters'))
  }
  ## N <--> S
  parameters.NS <- parameters[
    ,
    .SD,
    .SDcols = intersect(names(parameters), c('N', 'S'))
  ] |> unique()
  ##
  name.type <- switch(
    match.arg(type),
    S = c('N', 'S'),
    N = c('S', 'N')
  )
  ##
  data.table::setnames(
    x = flowstate,
    old = parameters.NS[!is.na(S)][[name.type[1]]],
    new = parameters.NS[!is.na(S)][[name.type[2]]],
    skip_absent = T
  )
}

#' @title Transform linear fluorescence values using the inverse hyperbolic sine (asinh)
#'
#' @description
#' For full spectrum cytometry, transforming linear fluorescence values using \link{asinh} is preferred, with around-zero compression adjusted using a 'cofactor'.
#'
#' @param flowstate A `flowstate` object as returned from [flowstate].
#' @param cofactor A numeric scalar (default `5000`) or named numeric vector (see examples).
#' @param inverse Logical -- default `FALSE`; if `TRUE`, inverses the applied transformation to revert values to linear.
#'
#' @returns UPDATES BY REFERENCE and invisibly returns `flowstate`.
#'
#' @export
#'
#' @examples
#'
#' fcs.file.paths <- system.file("extdata", package = "flowstate") |>
#' list.files(full.names = TRUE, pattern = "BLOCK.*.fcs")
#'
#' #read a single .fcs file as a flowstate
#' fs <- flowstate(fcs.file.paths[1])
#'
transform_flowstate <- function(
    flowstate,
    cofactor = 5000,
    inverse = FALSE
)
{
  ## class check
  if (!is.flowstate(flowstate)) {
    stop("Object must be of class 'flowstate'.", call. = FALSE)
  }
  ## check cofactor status -- per-column (j) 'cofactor' attribute
  current.cofactor <- unlist(lapply(flowstate, attr, 'cofactor'))

  ## if 'inverse', apply sinh transformation to any/all j with a cofactor
  if(inverse){
    for(j in names(current.cofactor)){
      if(!!current.cofactor[[j]]){
        data.table::set(
          x = flowstate,
          j = j,
          value = sinh(flowstate[[j]]) * current.cofactor[[j]]
        )
        data.table::setattr(
          x = flowstate[[j]],
          name = 'cofactor',
          value = FALSE
        )
      }
    }
  }else{
    ## if 'cofactor' is defined as a named numeric vector
    if(!is.null(names(cofactor))){
      current.cofactor <- current.cofactor[names(cofactor)]
      ## if 'cofactor' is a single numeric value
    }else if(is.null(names(cofactor)) & length(cofactor) == 1){
      .cofactor <- cofactor
      cofactor <- current.cofactor
      cofactor[] <- .cofactor
    }

    ## loop/set asinh transformation on each j -- UPDATES BY REFERENCE
    for(j in names(current.cofactor)){
      ## if no transformation applied -- cofactor is zero/FALSE
      if(!current.cofactor[[j]]){
        data.table::set(
          x = flowstate,
          j = j,
          value = asinh(flowstate[[j]]/cofactor[[j]])
        )
        ## if transformation applied but defined cofactor is different:
      }else if(current.cofactor[[j]] != cofactor[[j]]){
        data.table::set(
          x = flowstate,
          j = j,
          value = asinh(
            (sinh(flowstate[[j]]) * current.cofactor[[j]]) / cofactor[[j]]
          )
        )
      }
      data.table::setattr(
        x = flowstate[[j]],
        name = 'cofactor',
        value = cofactor[[j]]
      )
    }
  }

  ##
  invisible(flowstate)
}

plot_flowstate <- function(
    x,
    ...,
    bins = 300,
    limits = NULL,
    sample.n = NULL
)
{
  # dots <- as.list(match.call(expand.dots = FALSE))$...
  # .dots <- sapply(dots, deparse)

  .ncol <- ncol(x)
  ##
  if(.ncol == 1){
    p <- ggplot2::ggplot(
      data = x,
      mapping = ggplot2::aes(!!as.name(names(x)))
    )
    p <- p + ggplot2::geom_density()
  }
  if(.ncol == 2){
    p <- ggplot2::ggplot(
      data = x,
      mapping = ggplot2::aes(
        x = !!as.name(names(x)[1]),
        y = !!as.name(names(x)[2])
      )
    )
    p <- p + ggplot2::geom_hex(
      bins = bins,
      show.legend = F
    )
    p <- p +
      viridis::scale_fill_viridis(
        option = 'plasma',
        limits = limits,
        oob = scales::squish
      )
  }
  if(.ncol >= 3){
    vars <- x[, sapply(.SD, class)]
    vars.numeric <- names(which(vars == "numeric"))
    vars.facet <- names(vars[vars %in% c('factor', 'logical')])

    p <- ggplot2::ggplot(
      data = x,
      mapping = ggplot2::aes(
        x = !!as.name(vars.numeric[1]),
        y = !!as.name(vars.numeric[2])
      )
    )
    p <- p + ggplot2::geom_hex(
      bins = bins,
      show.legend = F
    )
    p <- p + viridis::scale_fill_viridis(
      option = 'plasma',
      limits = limits,
      oob = scales::squish
    )
    p <- p + ggplot2::facet_wrap(vars.facet)
  }
  ##
  return(p)
}
