#' Finds possible splits of a CC for partial addition/removal of directed edge
#' B when there is a non-trivial complete A within the CC such that A -> B
#' gets directed.
#'
#'This is called from RemDE, ADEDiffPar, ADDSamParDiffCC for the purpose of
#'finding possible connected CC2 (add DE for add moves, remove DE for RemDE)
#'and a CC1 which is a complete set and all CC2 vertices connected to each
#'CC1 vertex. (CC3 is simply the remaining vertices not in CC1 or CC2) These
#'edges become directed CC1 -> CC2 in the add/rem algorithms.
#'This includes empty set for CC1 - such possibilities have to be removed
#'for the ADDSamParDiffCC (otherwise directed edges not compelled)
#'
#'
#' @param y a vertex which has to be in CC2
#' @param Cmat lower triangular, 1's and 0's, 1's denote undirected
#' edges within the chain component.
#'
#'
#'
#' @return
#' Out where
#' \itemize{
#' \item Out$CC2 lists all possible connected subsets containing y
#' \item Out$CC1
#' \item Out$CC3
#' \item where (Out$CC1[[j]], Out$CC2[[j]], Out$CC3[[j]]) is jth
#'possible split.
#' \item Out$count gives number of ways.
#'}
#'
#'@export



CCSplitNEWwithA <- function(y,Cmat)
{
   lCC2 = nrow(Cmat)
   ALLCC = seq(1,lCC2)

   if(lCC2 == 1)
  {
    #we have a singleton CC
    count=0
    Out = list()
    Out$count = count
    CC1 = list()
    CC2 = list()
    CC3 = list()

    Out$CC1 = CC1
    Out$CC2 = CC2
    Out$CC3 = CC3

    return(Out)
  }
  if(lCC2 >= 2)
  {
    #start by getting the appropriate (non-trivial) sets A. These are sets which are complete
    #and each vertex has y as a neighbour.
    #To do the computations:
    #(a) remove y
    #(b) look at all possible neighbours of y
    #(c) get the appropriate part of Cmat
    #(which is Cmat restricted to neighbours of y)
    #now look at all possible subsets of neighbours of y
    #keep those which are complete.
    #At this stage we're only interested in non-empty sets
    #the empty set is dealt with in a different way.

    set = list()
    set[[1]] = seq(0,1)

NHD = nhd(Cmat)$L
    nhdy =  nhd(Cmat)$L[[y]]




CmatNhdy = as.matrix(Cmat[nhdy,nhdy,drop=FALSE])

lnhd = length(nhdy)


getA_splits = as.matrix(unname(as.matrix(expand.grid(rep(set,lnhd))))[-1,])

    #neighbours of y - all possible splits into two disjoint subsets
    #not including empty set
    #1 denotes those in set A, 0 denotes those not in set A
    #so there are e splits; (1),(2) and (1,2)
    #we can discard those that are not complete.
    #so since there is no edge 1-3, in new co-ords (1,2), we remove (1,2)
    #(emptyset is complete)

Alist = list()
if(nrow(getA_splits)>=1)
  {
  v = rep(0,nrow(getA_splits))
  f <- function(i){
    SS = which(getA_splits[i,]==1)
     LnSS = length(SS)
    ansi =1*(sum(as.matrix(CmatNhdy[SS,SS,drop=FALSE]))== 0.5*LnSS*(LnSS-1))
   return(ansi)}
  v = sapply(1:nrow(getA_splits),f)
indwewant = which(v==1)
getA_splits= getA_splits[indwewant,,drop=FALSE]

Alist = list()
if(length(indwewant) >= 1 )
{
f <- function(i){nhdy[which(getA_splits[i,]==1)]}
Alist =lapply(1:nrow(getA_splits),f)


#this gives the complete sets


#We now have the possible A sets. For each possible A set, we compute the
#possible B sets. These are sets which contain y, are connected, and A is contained
#in the neigbours for each vertex of B.

Blist = list()
for(i in 1:nrow(getA_splits))
{
  Blist[[i]] = list()
  M = matrix(0,length(Alist[[i]]),nrow(Cmat))
  for(j in 1:length(Alist[[i]])){
    possible = NHD[[Alist[[i]][j]]]
    possibreduced = setdiff(possible,Alist[[i]])
    M[j,possibreduced] =1}
  inall = apply(M,2,prod)
  candidatesforB = which(inall==1)
  lnC4B = length(candidatesforB)
  getinall_subsets = as.matrix(unname(as.matrix(expand.grid(rep(set,lnC4B))))[-1,])
  for(j in 1:nrow(getinall_subsets))
  {Blist[[i]][[j]] = candidatesforB[which(getinall_subsets[j,]==1)]}
  #now remove from the list those that don't contain y

  v = rep(1,length(Blist[[i]]))
  for(k in 1:length(v))
  {
    v[k] = 1*(y %in% as.integer(unlist(Blist[[i]][[k]])))
  }
  #now remove from the list those that are not connected
for(k in 1:length(v))
{
  B = Blist[[i]][[k]]
  MTRXB = as.matrix(Cmat[B,B,drop=FALSE])
  lE = nrow(MTRXB)
  Ctrav <- list()
  Ctrav[[1]] <- MTRXB + t(MTRXB) + diag(lE)
  if(lE >=2)
  {
    for(l in 2:lE){
      Ctrav[[l]] <- Ctrav[[l-1]] %*% (MTRXB+t(MTRXB))
    }
  }
  Econn <- Reduce('+',Ctrav)
  Econn <- sign(Econn)

  #Econn[i,k]==1 if and only if i and k are in the same
  #connected components
  if(sum(Econn) != lE*lE)
  {
    v[k]=0
  }
 }
  keep = which(v==1)
  Blist[[i]] = Blist[[i]][keep]
}

}
}
if(nrow(getA_splits)==0)
{count = 0}
if(length(Alist)>=1)
{
f <- function(j){length(Blist[[j]])}
a = sapply(1:length(Alist),f)
count=sum(a)
}
#count gives the total number of legal splits

CC1 <- vector(mode="list",length=count)
CC1 <-lapply(CC1,as.integer)
CC2 <- vector(mode="list",length=count)
CC2 <-lapply(CC2,as.integer)
CC3 <- vector(mode="list",length=count)
CC3 <-lapply(CC3,as.integer)

if(length(Alist)>=1)
{
summate = 1
for(i in 1:length(Alist)){
  for(j in 1:length(Blist[[i]]))
  {CC1[[summate]] = Alist[[i]]
CC2[[summate]] = Blist[[i]][[j]]
tot = unique(sort(c(CC1[[summate]],CC2[[summate]])))
CC3[[summate]] = as.integer(setdiff(ALLCC,tot))
summate = summate + 1}
}
}


Out = list()
Out$count = count
Out$CC1 = CC1
Out$CC2 = CC2
Out$CC3 = CC3
 return(Out)
}
}
