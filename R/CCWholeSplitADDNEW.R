#' Finds possible splits of a CC for adding within-CC directed edge when
#' x[1]-x[2] is addable (i.e. x[1],x[2] are in adjacent MCs on junction tree)
#'
#'This is called from ADDEdgeSameCCAddable for the purpose of finding possible
#'splits of a CC into CC2, CC1, CC3 where CC2 is connected and contains x[2],
#'CC1 is connected and contains x[1], CC2 connected and contains x[2],
#'CC11 is a complete set CC11 where all connections
#'between CC11 and CC2 exist, CC11 contains the separator between MC1 and MC2 (MCs
#'containing x[1] and x[2] respectively) and also contains other vertices
#'CC3 remaining vertices.
#'
#'
#'@param x1 a vertex which has to be in CC1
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
#'}
#'
#'@export

CCWholeSplitADDNEW <- function(x1,x2,Cmat)
{

  #same as for the non-addable case EXCEPT that CC1 must have at least
  #one vertex from EXTRA.

  lCC2 = nrow(Cmat)
  ALLCC = seq(1,lCC2)
  MaCl = MC(Cmat)
  JTr = kruskal(MaCl)
  xx2 = c(x2)
  path = MCPath(x1,xx2,MaCl,JTr)
  lep = length(path)

  #get path from CC containing x1 to CC containing x2
  #the MC path algorithm ensures that neither x1 nor x2 appear
  #in intervening MCs on path. It might not be the optimal J Tree
  #i.e. x1 and x2 are not necessarily in adjacent mcs of THIS J tree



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
 # f <- function(j){length(intersect(NHDx2,MaCl[[path[j]]]))}
#  gcl = sapply(1:lep,f)
#  clind = max(which(gcl ==0))

  A11must = intersect(MaCl[[path[1]]],NHDx2)
  #all A11 must be in the complete set

  mycls = MaCl[[path[1]]]
  A12 = sort(setdiff(mycls,A11must))
  #these vertices must be in set A; edges between these vertices remain
  #undirected.

  A11EXTRA = sort(setdiff(MaCl[[path[lep]]],c(x2,A11must)))
  #these vertices *can* be in the complete set.
  # if <x1,x2> is addable, at least one of them must be in the complete set A
  #for A -> B

  #now get all the A sets. These are: A12 (mandatory), A11must (mandatory) and
  #all possible subsets of A11EXTRA (empty set OK, entire set OK)

  if(length(A11EXTRA)==0)
  {
    Out = list()
    Out$count = 0
    Out$CC1 = list()
    Out$CC2 = list()
    Out$CC3 = list()
    return(Out)
  }
  set = list()
  set[[1]] = seq(0,1)
  lnA1 = length(A11EXTRA)
  all_splits = as.matrix(unname(as.matrix(expand.grid(rep(set,lnA1))))[-1,])
  #exclude the empty set

  Alist = list()
  for(i in 1:nrow(all_splits))
    {
      aa = A11EXTRA[which(all_splits[i,]==1)]
      #exclude the empty set
      Alist[[i]] = sort(c(A11must,A11EXTRA,A12))
    }

  #this gives the A sets

  #We now have the possible C11 sets (complete). For each possible C11 set, we compute the
  #possible B sets. These are sets which contain x2, are connected, and C11 is contained
  #in the neigbours for each vertex of B.

  Blist = list()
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
