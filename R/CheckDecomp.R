#' Checks if an undirected graph is decomposable
#' @param M -lower triangular matrix 1's and 0's 1 denotes undirected edge
#'
#' @return
#' a = 1 if decomposble, 0 if not decomposable
#' @export

CheckDecomp <- function(M)
{
  d = nrow(M)
  v = rep(0,times = d)
  vert = seq(1,d)
  #v is list of d labels, 1 if vertex already considered.
  NH = nhd(M)$L
  NHC = nhd(M)$C
  v[1] = 1
  used = 1
  if(d==1)
  {out = 1
  return(out)}
  vl = vector(mode="integer", length = d)
  vl[1] = 1
  for(j in 2:d)
  {
    sett = which(v==1)
  f <- function(k){intersect(NH[[k]],sett)}
  inter = lapply(vert,f)
  g <- function(k){length(inter[[k]])}
  g1 = sapply(vert,g)
  lab = setdiff(which(g1==max(g1)),used)[1]
  vl[j] = lab
  used = c(used,lab)
  v[lab] = 1
  A = intersect(NHC[[lab]],used)
  a = length(A)
  ccoo = sum(M[A,A])
  if(ccoo != 0.5*a*(a-1))
  {
  out = 0
  return(out)
  }
  }
  out=1
  return(out)
}

