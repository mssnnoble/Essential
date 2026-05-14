SelectNewCGList <- function(output){
  f <- function(j){output[[j]]$NewCG}
  a = lapply(1:length(output),f)
  g <- function(j){SortTheCG(a[[j]])}
  b = lapply(1:length(a),g)
return(b)
}
