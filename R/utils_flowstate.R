fcs.text.primary.required.keywords <-
  c(
    '$BEGINANALYSIS',
    '$BEGINDATA',
    '$BEGINSTEXT',
    '$BYTEORD',
    '$DATATYPE',
    '$ENDANALYSIS',
    '$ENDDATA',
    '$ENDSTEXT',
    '$MODE',
    '$NEXTDATA'
  )

fcs.text.primary.required.keywords.zero <- stats::setNames(
  nm = fcs.text.primary.required.keywords,
  rep("0", length(fcs.text.primary.required.keywords))
)

parameter.keywords <-
  c(
    "$" = 'B',
    'DETECTOR',
    'DISPLAY',
    "$" = 'E',
    "$" = 'N',
    "$" = 'R',
    "$" = 'S',
    "$" = 'TYPE',
    "$" = 'V'
  )

flowstate.transform.keywords <- c(
  "KIND",#BD FACSDiscover [AS]8 -- BD Chorus
  "TYPE"#Cytek Aurora -- SpectroFlo
)

flowstate.transform.strings <- c(
  "Raw_Fluorescence",#Cytek Aurora -- SpectroFlo
  "Unmixed_Fluorescence",#Cytek Aurora -- SpectroFlo
  "Ion_Count",#DVS/Fluidigm -- CyTOF
  'COLOR'#BD FACSDiscover [AS]8 -- BD Chorus
)

cytometer.identifier.types <- c(
  "Aurora" = "TUBENAME",
  "ID7000" = "$CELLS",
  "DVS|FLUIDIGM|CYTOF" = "$FIL",
  "FACSDiscover A8" = "$SMNO",# Sample Manager Name Object (?) -- BD Chorus
  "FACSDiscover S8" = "$SMNO"# Sample Manager Name Object (?) -- BD Chorus
)

cytometer.identifier <- function(fcs.file.paths){
  cyt <- check.keyword(fcs.file.paths, keyword = '$CYT')
  i <- which(sapply(names(cytometer.identifier.types),function(i){grepl(i,cyt)}))
  if(length(i) != 1){
    message("Cytometer keyword 'identifier' could not be resolved;\nis the cytometer indexed in 'flowstate:::cytometer.identifer.types()'?")
    message("Defaulting to '$FIL' as the sample identifier ('sample.id').")
    id <- '$FIL'
  }else{
    id <- cytometer.identifier.types[[i]]
  }
}

alias_dt <- function(flowstate){
  alias.vec <- flowstate$data[, unlist(sapply(.SD, attr, which = 'N'))]
  data.table::data.table(
    N = alias.vec,
    alias = names(alias.vec)
  )
}

j.match.keyword.to.data.sample.id <- function(flowstate.object){
  flowstate.object$keywords[
    ,
    sapply(.SD,function(j){
      sum(j %in% flowstate.object$data[,levels(sample.id)],na.rm = TRUE)
    })
  ] |> which.max() |> names()
}

check.keyword <- function(fcs.file.paths, keyword = NULL, value = NULL){
  kw <- sapply(fcs.file.paths, function(i){
    readFCS::readTEXT(i)[[keyword]]
  })
  if(!is.null(value)){
    all(grepl(value, kw))
  }else{
    return(unique(kw))
  }
}

cosine.similarity <- function(x,y){crossprod(x, y) / sqrt(crossprod(x) * crossprod(y))}
