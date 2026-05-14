#' Finds possible splits of a CC for adding within-CC directed edge
#'
#'This is called from ADDEdgeSameCCNotAdd for the purpose of finding possible
#'splits of a CC into CC2, CC1, CC3 where CC2 is connected and contains x[2],
#'CC1 is   a complete set  where all connections
#'between CC1 and
#'CC2 exist, CC3 remaining vertices.
#'
#'CCWholeSplitNEW deals with <x[1],x[2]> not addable, it sends to CCWholeSplitADDNEW
#'in the case where <x[1],x[2]> is addable.
#'
#'
#'@param x1 a vertex from which new directed edge proceeds.
#' @param x2 a vertex which has to be in CC2
#' @param Cmat lower triangular, 1's and 0's, 1's denote undirected
#' edges within the chain component.
#'
#'
#'
#' @return
#' Out where
#' \itemize{
#' \item Out$CC2 lists all possibilities for CC2
#' \item Out$CC1 lists all possiblilities for CC1
#' \item Out$CC3 list of sets of remaining vertices
#' \item where (Out$CC1[[j]], Out$CC2[[j]], Out$CC3[[j]]) is jth
#'possible split.
#' \item Out$count gives number of ways.
#' }
#'
#'@export


CCWholeSplitNEW <- function(x1,x2,Cmat)
{
  xpar = sort(c(x1,x2),decreasing = TRUE)
  litmus = addedgemat(Cmat)[xpar[1],xpar[2]]

  if(litmus == 0)
  {
    #litmus = 0 means undirected edge not addable - x1 and x2 are not in
    #adjacent MCs on any junction tree
  lCC2 = nrow(Cmat)
  ALLCC = seq(1,lCC2)
   MaCl = MC(Cmat)
   JTr = kruskal(MaCl)
   xx2 = c(x2)
   path = MCPath(x1,xx2,MaCl,JTr)
   lep = length(path)

# task is to find all possible decompositions of
# (1:length(CC)) into CC11, CC12, CC2 and CC3 where CC1 = (CC11 union CC12) (forms a CC)
# x1 in CC12,
#x2 in CC2 and
  #1) there is an edge from each CC11 to each CC2 and
  #2) no edges from CC12 to any CC2 or CC3
  #3) CC11 is a complete set
  #4) nhd(CC11) does not contain x1

#CC11 is therefore simply the vertices in
NHDx2 = unlist(nhd(Cmat)$L[x2])


A11must = intersect(MaCl[[path[lep-1]]],MaCl[[path[[lep]]]])
#all A11 must be in the complete set

g1 = path[1:(lep - 1)]
mycls = MaCl[g1]
A12 = sort(setdiff(Reduce(union,mycls),A11must))
#these vertices must be in set A; edges between these vertices remain
#undirected.

A11EXTRA = sort(setdiff(MaCl[[path[lep]]],c(x2,A11must)))
#these vertices *can* be in the complete set.

#now get all the A sets. These are: A12 (mandatory), A11must (mandatory) and
#all possible subsets of A11EXTRA (empty set OK, entire set OK)

set = list()
set[[1]] = seq(0,1)
lnA1 = length(A11EXTRA)
all_splits = unname(as.matrix(expand.grid(rep(set,lnA1))))

Alist = list()
Alist[[1]] = sort(c(A11must,A12))
if(nrow(all_splits) >=2)
{
for(i in 2:nrow(all_splits))
{
aa = A11EXTRA[which(all_splits[i,]==1)]
Alist[[i]] = sort(c(A11must,A11EXTRA,A12))
}
}

#this gives the A sets

#We now have the possible C11 sets (complete). For each possible C11 set, we compute the
#possible B sets. These are sets which contain x2, are connected, and C11 is contained
#in the neigbours for each vertex of B.

    Blist = list()
    if(nrow(all_splits)==0)
    {Blist[[1]] = c(x2)}
    if(nrow(all_splits)>=1)
    {
    for(i in 1:nrow(all_splits))
    {
      Blist[[i]] = list()
      Cset = sort(setdiff(Alist[[i]],A12))
      #this is the complete set
      Bcand = sort(setdiff(ALLCC,Alist[[i]]))
      Aneigh = setdiff(Reduce(intersect,nhd(Cmat)$L[Cset]),A12)
      Bcand = sort(intersect(Bcand,Aneigh))

      #candidates that can be in the set B
      #B must contain x2
      #B must be connected
      #for each b in B, neighbourhood must contain complete set
      #(which is Cset)

#Those connected subsets which contain x2 (and only those) are suitable

      lnC4B = length(Bcand)
      poss_subsets = as.matrix(unname(as.matrix(expand.grid(rep(set,lnC4B))))[-1,])
#-1 because we're not allowed the empty set.

            for(j in 1:nrow(poss_subsets))
      {Blist[[i]][[j]] = Bcand[which(poss_subsets[j,]==1)]}
      #now remove from the list those that don't contain y

      v = rep(1,length(Blist[[i]]))
      f<- function(k){1*(x2 %in% as.integer(unlist(Blist[[i]][[k]])))}
      v = sapply(1:length(v),f)
      w = which(v==1)
      Blist[[i]] = Blist[[i]][w]
      #now remove from the list those that are not connected

      v = rep(1,length(Blist[[i]]))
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
#now to get the output

f <- function(j){length(Blist[[j]])}
a = sapply(1:length(Alist),f)
count=sum(a)

#count gives the total number of legal splits

CC1 <- vector(mode="list",length=count)
CC1 <-lapply(CC1,as.integer)
CC2 <- vector(mode="list",length=count)
CC2 <-lapply(CC2,as.integer)
CC3 <- vector(mode="list",length=count)
CC3 <-lapply(CC3,as.integer)

summate = 1
for(i in 1:length(Alist)){
  for(j in 1:length(Blist[[i]]))
  {CC1[[summate]] = Alist[[i]]
  CC2[[summate]] = Blist[[i]][[j]]
  tot = unique(sort(c(CC1[[summate]],CC2[[summate]])))
  CC3[[summate]] = as.integer(setdiff(ALLCC,tot))
  summate = summate + 1}
}

Out = list()
Out$count = count
Out$CC1 = CC1
Out$CC2 = CC2
Out$CC3 = CC3

return(Out)
  }
if(litmus == 1)
{
 Out = CCWholeSplitADDNEW(x1,x2,Cmat)

 return(Out)
}
}
