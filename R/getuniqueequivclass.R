#' input is a lower triangular matrix of 1's and 0's representing an
#' undirected graph (not necessarily connected)
#' output is the connected components.
#'
#' @param mat - lower triangular matrix with 1's and 0's
#'
#' @return out - collection of connected components
#'
#' @export
#'
#'
getuniqueequivclass <- function(mat){
  out = list()
  for(j in 1:nrow(mat))
  {
    out[[j]] = which(mat[j,]==1)
  }
  S = 1:nrow(mat)
  out2 = list()
  i=1
  out2[[1]] = out[[1]]
  S = setdiff(S,out2[[1]])
  while(length(S) >= 1)
  {
    i = i+1
    a = min(S)
    out2[[i]]=out[[a]]
    S = setdiff(S,out[[a]])
  }
  return(out2)
}
