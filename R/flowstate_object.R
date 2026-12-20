.flowstate <- function(fcs.file.path, parameter.fix = NULL){
  ## read fcs data (returned as matrix; convert to data.table)
  fcs <- readFCS::readDATA(fcs.file.path) |> data.table::as.data.table()
  ## read TEXT segment (keywords)
  keywords <- readFCS::readTEXT(fcs.file.path)
  ## unique identifier
  id <- keywords[['TUBENAME']]
  ## add to `fcs` as both a table-level attribute and factored column
  fcs[, id.flowstate := factor(keywords[['TUBENAME']])]
  data.table::setattr(fcs, 'id.flowstate', id)
  ## keyword-value pairs that denote parameters (convert to data.table)
  parameters <- parameters_from_keywords(keywords)
  ## set column-level (j) attributes: '$P#N', '$P#S', 'TYPE', 'R'
  for(j in names(fcs)){
    j.flowstate <- unlist(parameters[N == j, .(N, S, TYPE, R)])
    for(j.attr in names(j.flowstate)){
      data.table::setattr(
        x = fcs[[j]],
        name = j.attr,
        value = j.flowstate[[j.attr]]
      )
    }
  }
  ## required keywords
  kw.required <- keywords[names(keywords) %in% keywords_required]
  ## drop required and parameter keyword-value pairs from 'keywords'
  keywords <- keywords[!names(keywords) %in% keywords_required]
  i.parameters <- grep("^\\$?P\\d+", names(keywords), ignore.case = T)
  keywords <- keywords[-i.parameters]
  ## add keywords indicating modification of source file
  kw.og <- keywords_originality()
  keywords[names(kw.og)] <- NULL
  keywords <- c(keywords, kw.og)
  ## check for 'spillover'
  ### if found, convert the string to matrix to data.table and drop from 'keywords'
  ### add as a table-level attribute to 'fcs'
  spill.name <- grep("\\$SPILL(OVER)?\\b", names(keywords), value = T)
  if(length(spill.name) == 1){
    spill.string <- keywords[[spill.name]]
    spill <- spill_string.to.matrix(spill.string)
    keywords[[spill.name]] <- NULL
    spill <- data.table::as.data.table(spill)
    for(j in names(spill)){
      j.spill <- unlist(parameters[N == j, .(N, S)])
      for(j.attr in names(j.spill)){
        data.table::setattr(
          x = spill[[j]],
          name = j.attr,
          value = j.spill[[j.attr]]
        )
      }
    }
    data.table::setattr(spill, 'applied', FALSE)
    data.table::setattr(fcs, 'spill', spill)
  }
  ## 'keywords' to data.table
  keywords <- data.table::as.data.table(keywords)
  ## add a unique identifier to `keywords`
  keywords[, id.flowstate := factor(keywords[['TUBENAME']])]
  ## add attributes to 'keywords'
  data.table::setattr(keywords, 'required', unlist(kw.required))
  ## add as a table-level attributes to 'fcs'
  data.table::setattr(fcs, 'keywords', keywords)
  ## 'parameter.fix' if defined
  if(!is.null(parameter.fix)){
    for(parm.name in names(parameter.fix)){
      parameters[N == parm.name, S := parameter.fix[[parm.name]]]
      data.table::setattr(
        x = fcs[[parm.name]],
        name = 'S',
        value = parameter.fix[[parm.name]]
      )

    }
  }
  ## add 'TYPE' to 'parameters'
  if(!'TYPE' %in% names(parameters)){
    parameters[grepl("^[FS]SC", N), TYPE := "Scatter"]
    parameters[N == 'Time', TYPE := "Time"]
    parameters[!is.na(S), TYPE := "Fluorescence"]#this is not robust; needs improvement
  }
  ## add as a table-level attributes to 'fcs'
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
#'    + column-level (j) attributes are attached for functional purposes (see [names_flowstate] ; [transform_flowstate])
#'    + a factored identifier (`id.flowstate`) is added
#' * the `TEXT` segment is [read][readFCS::readTEXT()], parsed, and stored as the following attached table-level attributes to the main object:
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
#' # read a single .fcs file as a flowstate
#' fs <- flowstate(fcs.file.paths[1])
#'
#' class(fs)
#' names(fs)
#' names(attributes(fs))
#'
#' fs
#'
#' fs[, levels(id.flowstate)] #one sample
#'
#' attr(fs, 'keywords')
#' attr(fs, 'parameters')
#' attr(fs, 'spill')
#'
#' fs[, lapply(.SD, attr, 'N', exact = T)] |> unlist(use.names = F)
#' fs[, lapply(.SD, attr, 'S', exact = T)] |> unlist(use.names = F)
#' fs[, lapply(.SD, attr, 'TYPE', exact = T)] |> unlist(use.names = F)
#'
#' # usage example for 'parameter.fix'
#' # assume the marker for 'BUV395-A' was mislabeled
#' fs <- flowstate(
#'  fcs.file.paths[1],
#'  parameter.fix = c("BUV395-A" = "CorrectMarker")
#' )
#' attr(fs, 'parameters')[N == 'BUV395-A']
#' attr(fs[['BUV395-A']], 'S')
#'
#' # read multiple .fcs file as a list of flowstates
#' fs <- flowstate(fcs.file.paths)
#' class(fs)
#' names(fs) #fcs file names as list names
#' class(fs[[1]]) #index the list
#' names(fs[[1]]) #index the list
#'
#' # read multiple .fcs file as a concatenate
#' fs <- flowstate(fcs.file.paths, concatenate = TRUE)
#' class(fs)
#' names(fs)
#' names(attributes(fs)) #table-level
#' names(attributes(fs[['BUV395-A']])) #j-level
#' fs[, levels(id.flowstate)] #three samples
#'
flowstate <- function(
    fcs.file.paths,
    parameter.fix = NULL,
    concatenate = FALSE
){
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
      length(unique(lapply(x, names))) == 1L,
    "must have the same table-level attributes (order-and-name match)" =
      length(unique(lapply(x, function(.x) names(attributes(.x))))) == 1L
  )

  ## save classes
  saved.classes <- unlist(unique(lapply(x, class)))

  ## save 'flowstate' table-level attributes
  attr_names <- lapply(x, function(flowstate) {
    intersect(attributes_flowstate, names(attributes(flowstate)))
  })
  attr_names <- unlist(unique(attr_names))

  ## collate ids
  ids <- sapply(x, function(flowstate) attr(flowstate, 'id.flowstate'))
  ids <- factor(unname(ids))

  attrs <- sapply(attr_names, function(a_nm) {
    if(a_nm == "id.flowstate"){
      ids
    }else if(a_nm == 'keywords'){
      ## rowbind keywords
      keywords <- lapply(x, function(flowstate) attr(flowstate, 'keywords'))
      keywords <- data.table::rbindlist(keywords)
    }else if(a_nm == 'parameters'){
      ## unique parameters
      parameters <- lapply(x, function(flowstate) attr(flowstate, 'parameters'))

      if(length(unique(parameters)) == 1){
        parameters <- unique(parameters)[[1]]
      }else{
        ##
        parameters.diff <- function(parameters){
          ##
          arr.parameters <- simplify2array(lapply(parameters, as.matrix))

          .diff <- apply(arr.parameters, c(1, 2), function(x) data.table::uniqueN(x) > 1)

          coords.diff <- which(.diff, arr.ind = TRUE)

          nm.N <- parameters[[1]][['N']][coords.diff[, "row"]]
          j <- names(parameters[[1]])[coords.diff[, "col"]]

          data.table::rbindlist(lapply(parameters, function(dt) {
            dt[N %in% nm.N][, .SD, .SDcols = c("N", j)]
          }))
        }

        pd <- parameters.diff(parameters)[, id.flowstate := ids]
        nm.j <- setdiff(names(pd), c('N', 'id.flowstate'))
        pd.keep <- pd[
          ,
          lapply(.SD, max),
          .SDcols = setdiff(names(pd), c('N', 'id.flowstate')),
          by = N
        ]

        parameters <- data.table::rbindlist(parameters)

        for(nm.i in unique(pd.keep[['N']])){
          for(j in nm.j){
            data.table::set(
              x = parameters,
              i = parameters[, .I[N == nm.i]],
              j = j,
              value = pd.keep[[j]]
            )
          }
        }

        parameters <- unique(parameters)
        data.table::setattr(parameters, 'diff', pd)
      }
    }else if(a_nm == 'spill'){
      spill <- lapply(x, function(flowstate) attr(flowstate, 'spill'))

      if(length(unique(spill)) == 1){
        spill <- unique(spill)[[1]]
      }else{
        ##
      }
    }
  }, simplify = F)

  ## rbind the main objects
  ### preserves j-level attributes ('factor', 'cofactor', 'N', 'S', 'TYPE', etc.)
  ### strips table-level attributes
  xc <- data.table::rbindlist(x)

  ## restore classes
  data.table::setattr(xc, 'class', saved.classes)

  ## restore table-level attributes
  for(a_nm in names(attrs)){
    data.table::setattr(
      x = xc,
      name = a_nm,
      value = attrs[[a_nm]]
    )
  }

  ## invisibly return
  invisible(xc)
}

#' @title Split a concatenated `flowstate` object into a list
#'
#' @param x A concatenated `flowstate` object as returned from [flowstate].
#' @param f Use `by` argument instead; this argument is left in place just for consistency with data.frame method.
#' @param drop Logical -- default `TRUE`; empty factor levels in `f` are dropped.
#' @param by Character string -- default `"id.flowstate"`; a single (factored) column by which the `flowstate` will be split using [data.table]'s `by` argument.
#' @param ... Potential further arguments.
#'
#' @returns A list of individual `flowstate`s, each with id-specific table-level attributes.
#' @export
#'
#' @examples
#' fcs.file.paths <- system.file("extdata", package = "flowstate") |>
#' list.files(full.names = TRUE, pattern = "BLOCK.*.fcs")
#'
#' # read multiple .fcs file as a concatenate
#' fs <- flowstate(fcs.file.paths, concatenate = TRUE)
#'
#' # three samples -- concatenated
#' fs[, .N, by = id.flowstate]
#' fs[, levels(id.flowstate)]
#' attr(fs, 'keywords')[, levels(id.flowstate)]
#'
#' # parameter differences
#' attr(fs, 'parameters') |> attr(which = 'diff')
#'
#' plot(fs[, .(`FSC-A`, `SSC-A`, id.flowstate)], bins = 100)
#'
#' # three samples -- split
#' fs.split <- split(fs)
#' length(fs.split)
#' names(fs.split)
#' lapply(fs.split, function(fs) attr(fs, 'keywords')[, levels(id.flowstate)])
#'
#' # parameter differences -- restored
#' sapply(fs.split, function(fs) attr(fs, 'parameters')[N == "Time", R])
#'
#' fs.split[[1]][, .N, by = id.flowstate]
#'
#' # preserved j-level attributes
#' names(attributes(fs.split[[1]][['BUV395-A']]))
#'
#' plot(fs.split[[1]][, .(`FSC-A`, `SSC-A`, id.flowstate)], bins = 100)
#'
split.flowstate <- function(
    x,
    f,
    drop = TRUE,
    by = 'id.flowstate',
    ...
){
  ## tests
  stopifnot(
    "must be a flowstate"= isa(x, 'flowstate'),
    "must be a concatenated flowstate (more than a single sample)" =
      x[, length(levels(id.flowstate))] == length(attr(x, 'id.flowstate'))
  )

  ## save classes; save custom 'flowstate' table-level attributes
  saved.classes <- class(x)
  attr_names <- intersect(attributes_flowstate, names(attributes(x)))
  saved.attributes <- attributes(x)[attr_names]

  ## restore saved classes and table-level attributes on exit
  on.exit({
    data.table::setattr(x, "class", saved.classes)
    for (a_nm in attr_names) {
      data.table::setattr(x, a_nm, saved.attributes[[a_nm]])
    }
  }, add = TRUE)

  ## temporarily strip the 'flowstate' class and table-level attributes
  ### preserves '.internal.selfref' pointer;
  ### prevents duplication of table-level attributes during data.table split
  data.table::setattr(x, "class", setdiff(saved.classes, "flowstate"))
  for (a_nm in attr_names) {
    data.table::setattr(x, a_nm, NULL)
  }

  ## split parameters
  parameters.split <- function(parameters){
    parameters <- data.table::copy(parameters)
    parameters.diff <- split(attr(parameters, 'diff'), by = 'id.flowstate')
    data.table::setattr(parameters, 'diff', NULL)

    lapply(parameters.diff, function(.diff) {
      N <- unique(.diff[['N']])
      nm.j <- setdiff(names(.diff), c('N', 'id.flowstate'))
      for(nm.i in N){
        for(j in nm.j){
          data.table::set(
            x = parameters,
            i = parameters[, .I[N == nm.i]],
            j = j,
            value = .diff[[j]]
          )
        }
      }

      invisible(data.table::copy(parameters))
    })
  }

  ps <- parameters.split(saved.attributes[['parameters']])

  ## dispatch to data.table split -- main object
  xs <- split(x, by = 'id.flowstate', drop = drop)

  for(id in names(xs)){
    ## temporary reference (no copy) pointer
    dt <- xs[[id]]

    ## drop levels in-place
    data.table::set(
      x = dt,
      j = "id.flowstate",
      value = factor(dt[["id.flowstate"]])
    )

    ## add identifier
    data.table::setattr(
      x = dt,
      name = "id.flowstate",
      value = id
    )

    ## add keywords
    data.table::setattr(
      x = dt,
      name = "keywords",
      value = droplevels(saved.attributes[['keywords']][id.flowstate == id])
    )

    ## add parameters
    data.table::setattr(
      x = dt,
      name = "parameters",
      value = ps[[id]]
    )

    ## add spill
    data.table::setattr(
      x = dt,
      name = "spill",
      value = if(!"diff" %in% names(attributes(saved.attributes$spill))){
        data.table::copy(saved.attributes$spill)
      }
    )

    ## restore classes
    data.table::setattr(dt, 'class', saved.classes)
  }

  ##
  return(xs)
}

#' @title Update the column names of a `flowstate`
#'
#' @param flowstate A `flowstate` object as returned from [flowstate].
#' @param name.type Character string -- one of `"S"` or `"N"` (default `"S"`); column names in the `flowstate` will be updated to match their respective `"$P#S"` or `"$P#N"` values as encoded in their j-level attributes (e.g., `unlist(lapply(flowstate, attr, 'S'))`).
#'
#' @returns UPDATES BY REFERENCE and invisibly returns `flowstate`.
#' @export
#'
#' @examples
#' fcs.file.paths <- system.file("extdata", package = "flowstate") |>
#' list.files(full.names = TRUE, pattern = "BLOCK.*.fcs")
#'
#' # read a single .fcs file as a flowstate
#' fs <- flowstate(fcs.file.paths[1])
#'
#' # 'P#N' names
#' names(fs)
#' names.N <- names(fs)
#'
#' names_flowstate(fs, 'S')
#'
#' # 'P#S' names
#' names(fs)
#' names(attr(fs, 'spill'))
#'
#' # revert back to 'P#N' names
#'
#' names_flowstate(fs, 'N')
#' all(names(fs) == names.N)
#' names(attr(fs, 'spill'))
#'
names_flowstate <- function(flowstate, name.type = c("S", "N")){
  ## class check
  if (!is.flowstate(flowstate)) {
    stop("Object must be of class 'flowstate'.", call. = FALSE)
  }
  ## conditional -- raw files do not have '$P#S'
  if(!'S' %in% names(attr(flowstate, 'parameters'))){
    ## silently exit the function if 'S' is not in 'parameters'
    return(invisible(flowstate))
  }else{
    ## match argument
    name.type <- match.arg(name.type)
    ## recover j-level attributes: 'N' and 'S'
    j.attrs <- sapply(c('N', 'S'), function(j.attr) {
      res <- unlist(lapply(flowstate, attr, which = j.attr, exact = TRUE))
      res[!is.na(res)]
    }, simplify = F)
    ## set names
    data.table::setnames(
      x = flowstate,
      old = names(j.attrs[[name.type]]),
      new = j.attrs[[name.type]]
    )
    if('spill' %in% names(attributes(flowstate))){
      ## recover j-level attributes: 'N' and 'S'
      j.attrs <- sapply(c('N', 'S'), function(j.attr) {
        res <- unlist(lapply(attr(flowstate, 'spill'), attr, which = j.attr, exact = TRUE))
        res[!is.na(res)]
      }, simplify = F)
      ## set names
      data.table::setnames(
        x = attr(flowstate, 'spill'),
        old = names(j.attrs[[name.type]]),
        new = j.attrs[[name.type]]
      )
    }
  }
  ##
  invisible(flowstate)
}

#' @title Transform linear fluorescence values using the inverse hyperbolic sine (asinh)
#'
#' @description
#' For full spectrum cytometry, transforming linear fluorescence values using \link{asinh} is preferred, with around-zero compression adjusted using a 'cofactor'.
#'
#' @param flowstate A `flowstate` object as returned from [flowstate].
#' @param cofactor A numeric scalar (default `5000`) or named numeric vector (see examples); if a scalar, all fluorescent parameters will be transformed.
#' @param inverse Logical -- default `FALSE`; if `TRUE`, inverses the applied transformation to revert values to linear.
#'
#' @returns UPDATES BY REFERENCE and invisibly returns `flowstate`; a column-specific (`j`) attribute is applied to each transformed parameter (see examples).
#'
#' @export
#'
#' @examples
#'
#' fcs.file.paths <- system.file("extdata", package = "flowstate") |>
#' list.files(full.names = TRUE, pattern = "BLOCK.*.fcs")
#'
#' # read a single .fcs file as a flowstate
#' fs <- flowstate(fcs.file.paths[1])
#' names_flowstate(fs, 'S')
#'
#' # column-specific attribute -- 'cofactor' -- to track transformation
#' unlist(lapply(fs, attr, 'cofactor'))#FALSE as no transformation applied
#'
#' # transform all fluorescent parameters
#' transform_flowstate(fs)
#'
#' # column-specific attribute -- 'cofactor' -- to track transformation
#' unlist(lapply(fs, attr, 'cofactor'))#5000 (cofactor value)
#'
#' # inverse
#' transform_flowstate(fs, inverse = TRUE)
#' unlist(lapply(fs, attr, 'cofactor'))
#'
#' # linear values
#' head(fs[['CD3']])
#' linear <- head(fs[['CD3']])
#'
#' # transform a specific parameter
#' transform_flowstate(fs, cofactor = c("CD3" = 5000))
#'
#' # asinh transformed values
#' head(fs[['CD3']])
#'
#' # inverse
#' transform_flowstate(fs, inverse = TRUE)
#' head(fs[['CD3']])
#' all.equal(head(fs[['CD3']]), linear)
#'
#' # a demonstration of the effect of varying cofactors
#' marker <- 'CD3'
#' .range <- range(fs[[marker]])
#' cofactors <- c(500, 1000, 2500, 5000, 10000)
#' .range <- range(
#'  c(
#'    asinh(.range/cofactors[1]),
#'    asinh(.range/cofactors[length(cofactors)])
#'  )
#' )
#' dens <- lapply(cofactors, function(cf) {
#'  transform_flowstate(fs, cofactor = setNames(cf, nm = marker))
#'  density(fs[[marker]], from = .range[1], to = .range[2])
#' })
#'
#' matplot(
#'  x = dens[[1]]$x,
#'  y =  sapply(dens, '[[', "y"),
#'  type = "l",
#'  lty = 1,
#'  lwd = 2,
#'  col = seq_along(dens),
#'  xlab = "Value",
#'  ylab = "Density",
#'  main = sprintf("%s: asinh cofactors", marker)
#' )
#' legend("topright", legend = cofactors, col = seq_along(dens), lty = 1, lwd = 2)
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

#' @title Visualize `flowstate` data
#'
#' @param x A `flowstate` object as returned from [flowstate]; the `flowstate` should be subset idiomatic to data.table methods (see examples).
#' @param ... further arguments to be passed to methods.
#' @param bins [ggplot2::geom_hex()] argument; numeric (default `300`) giving the number of bins in both vertical and horizontal directions for bivariate plots.
#' @param limits [ggplot2::continuous_scale()] argument.
#'
#' @returns A [ggplot2::ggplot()] object.
#' @export
#'
#' @examples
#'
#' fcs.file.paths <- system.file("extdata", package = "flowstate") |>
#' list.files(full.names = TRUE, pattern = "BLOCK.*.fcs")
#'
#' # read multiple .fcs file as a concatenate
#' fs <- flowstate(fcs.file.paths, concatenate = TRUE)
#'
#' # set names to 'S'
#' names_flowstate(fs)
#'
#' # transform fluorescent parameters
#' transform_flowstate(fs)
#'
#' # data.table subset; a single parameter returns a density plot
#' plot(fs[, .(CD3)])
#' plot(fs[, .(CD3, id.flowstate)])#colored-by individual samples
#' plot(fs[id.flowstate == levels(id.flowstate)[1], .(CD3, id.flowstate)])
#'
#' # data.table subset; two parameters returns a hex-binned bivariate plot
#' plot(fs[, .(CD3, Viability)], bins = 100)
#' # faceted-by individual samples with reduced bins
#' plot(fs[, .(CD3, Viability, id.flowstate)], bins = 100)
#'
plot.flowstate <- function(
    x,
    ...,
    bins = 300,
    limits = NULL
)
{
  ##
  vars <- x[, sapply(.SD, class)]
  vars <- vars <- split(names(vars), vars)

  cols.numeric <- length(vars[['numeric']])
  cols.facet <- unlist(vars[setdiff(names(vars), "numeric")])
  if(!is.null(cols.facet)){
    cols.facet <- cols.facet[order(cols.facet == "id.flowstate", cols.facet)]
  }
  ##
  if(cols.numeric == 1){
    p <- ggplot2::ggplot(
      data = x,
      mapping = ggplot2::aes(x = .data[[vars[['numeric']]]])
    )
    p <- p + ggplot2::geom_density()
    if(!is.null(cols.facet)){
      for(i in seq_along(cols.facet)){
        if(i == 1){
          p <- p + ggplot2::aes(color = .data[[cols.facet[i]]])
        }else if(i == 2){
          p <- p + ggplot2::facet_wrap(cols.facet[i])
        }
      }
    }
  }
  if(cols.numeric >= 2){
    p <- ggplot2::ggplot(
      data = x,
      mapping = ggplot2::aes(
        x = .data[[vars[['numeric']][1]]],
        y = .data[[vars[['numeric']][2]]]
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
    if(!is.null(cols.facet)){
      p <- p + ggplot2::facet_wrap(cols.facet)
    }
  }
  ##
  return(p)
}
