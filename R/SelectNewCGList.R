#' algorithm which isn't used
#' takes an output (where SortTheCG has not been applied)
#' selects the list of new CGs from the output and
#' sorts them so that representation is unique
#'
#' @param output which is output from a Sampler run
#' @return which is list of sorted 'new' CGs.
#' @export

SelectNewCGList <- function(output){
  f <- function(j){output[[j]]$NewCG}
  a = lapply(1:length(output),f)
  g <- function(j){SortTheCG(a[[j]])}
  b = lapply(1:length(a),g)
return(b)
}
