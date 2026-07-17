#' Finds possible splits of a CC for adding within-CC directed edge when
#' x[1]-x[2] is addable (i.e. x[1],x[2] are in adjacent MCs on junction tree)
#'
#'This is called from ADDEdgeSameCCAddable for the purpose of finding possible
#'splits of a CC into CC2, CC1, CC3 where CC2 is connected and contains x[2],
#'CC1 is the set, containing the complete set (denoted
#'CC11) where all connections
#'between CC11 and CC2 exist; CC11 must contains the separator between MC1 and MC2
#'(MCs containing x[1] and x[2] respectively). It also contains the other vertices
#'that do not have arrows pointing into them after compelled edges are directed
#'CC3 contains remaining vertices.
#'
#'
#'@param x1 a vertex for edge FROM x1 TO B
#' @param x2 a vertex which has to be in B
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

  #CC11 is therefore a complete set contained in NHDx2

  NHDx2 = unlist(nhd(Cmat)$L[x2])
  NHDx1 = unlist(nhd(Cmat)$L[x1])

  #neighbourhoods of x2 and x1 respectively

  f <- function(j){1*(x2 %in% MaCl[[j]])}
  f2 <- sapply(1:length(MaCl),f)
  g2 = which(f2 == 1)

  f <- function(j){1*(x1 %in% MaCl[[j]])}
  f1 = sapply(1:length(MaCl),f)
  g1 = which(f1 == 1)

    #g1 and g2 respectively give labels of maximal cliques which contain x[1] and
  #x[2]

#create two sets; firstly must is set of nodes a such that a to x2 gets compelled
  #by 4-variable structure.

  #mustnot set that should not be in PointOut because this would create immoralities
  #that don't disappear with the reverse move.

  totvert = sort(intersect(NHDx1,NHDx2))

  #now get all the complete sets which contain set must. For each max clique MC containing x2, get all subsets
  #of MC without x2 which are not all in neighbourhood of x[1]

  set = list()
  set[[1]] = seq(0,1)
  CC1prel = list()


  for(j in g2)
  {
    vtxs = setdiff(MaCl[[j]],union(x2,NHDx1))
    #vertices to get subsets of. Subset of a max clique means completeness follows
    if(length(vtxs)>=1)
    {
    stlist = as.matrix(expand.grid(rep(set,length(vtxs))))[-1,,drop=FALSE]
    #the -1 eliminates the empty set.
    f <- function(j){sort(unique(vtxs[which(stlist[j,]==1)]))}
    CC1apd = lapply(1:nrow(stlist),f)
    CC1prel = c(CC1prel,CC1apd)
    }
  }
mark = vector(mode="integer",length = length(CC1prel))
  for(j in seq_along(CC1prel))
  {
    f <- function(k){sort(intersect(unlist(nhd(Cmat)$L[k]),totvert))}
    mustsets = lapply(CC1prel[[j]],f)
    mark[j] = 1*(all(sapply(mustsets,identical,mustsets[[1]])))
    if(mark[j]==1)
    {
      CC1prel[[j]] = sort(unique(c(unlist(CC1prel[[j]]),unlist(mustsets))))
    }
  }
if(sum(mark)==0)
{CC1prel = list()}
if(sum(mark)>=1)
{
CC1prel = CC1prel[which(mark==1)]
}
  #CC1, as it stands, is the list of possible complete sets.

  if(length(CC1prel)==0)
  {
    Out = list()
    Out$count = 0
    Out$CC1 = vector(mode="integer",length=0L)
    Out$CC2 = vector(mode="integer",length=0L)
    Out$CC3 = vector(mode="integer",length=0L)
    return(Out)
  }

      CC2prel = list()
      if(length(CC1prel)>=1)
      {
  for(i in seq_along(CC1prel))
  {
    CC2prel[[i]] = list()
    f <- function(j){nhd(Cmat)$L[[CC1prel[[i]][j]]]}
    a <- lapply(1:length(CC1prel[[i]]),f)
    Bfromthis = setdiff(sort(unique(Reduce(union,a))),CC1prel[[i]])

    #Bfromthis is the list of possible elements that can be in set B

    iind = which(Bfromthis == x2)
    loB = as.matrix(expand.grid(rep(set,length(Bfromthis))))[-1,,drop=FALSE]
    g <- function(j){1*(loB[j,iind]==1)}
    g1 = sapply(1:nrow(loB),g)
    g2 = which(g1==1)
    loB = loB[g2,,drop=FALSE]
    #now we have subsets containing x[2] - next, keep only those which are connected

    cvec = vector(mode="integer",length=length(loB))

    for(k in seq_along(nrow(loB)))
{
      B = Bfromthis[which(loB[k,]==1)]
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
  cvec[k]=0
}
if(sum(Econn) == lE*lE)
{
  cvec[k]=1
}
    }
    keep = which(cvec==1)
    loB = loB[keep,,drop=FALSE]
    for(j in seq_along(nrow(loB)))
    {
    CC2prel[[i]][[j]] = Bfromthis[which(loB[j,]==1)]
  }
}
# At this stage, we have the complete sets and the corresponding B's.

#We may have to remove some of them from the list. First get the full sets A.
#The full set A is the complete set, the connected component containing the
#complete set after B has been removed and also x1 if it isn't in the connected
#component.
CC1pp = list()
CC2pp = list()
counter=1
      for(i in seq_along(CC1prel))
      {
        for(j in seq_along(CC2prel[[i]]))
        {
          CC1pp[[counter]]=CC1prel[[i]]
          CC2pp[[counter]]=CC2prel[[i]][[j]]
           counter=counter+1
        }
      }
counter = length(CC1pp)


#To get the full set A (which doesn't get POINTIN vertices and therefore
  #isn't touched by Direct Compelled Edges) we remove the link between adjacent MCs
  #containing x_1 and x_2, compute the connected components. Full set A is union of
  #connected components containing x1 and those which intersect with A (complete set)
  #together with x1 and A (if they are in singleton MCs after surgery)

for(i in seq_along(CC1pp))
{
MTRXA = Cmat
MTRXA[CC2pp[[i]],] = 0
MTRXA[,CC2pp[[i]]]=0
MTRXA = MTRXA + diag(nrow(MTRXA))
Ctrav = list()
Ctrav[[1]] <- MTRXA
if(nrow(MTRXA) >=2)
{
  for(l in 2:nrow(MTRXA)){
    Ctrav[[l]] <- Ctrav[[l-1]] %*% (MTRXA + t(MTRXA))
  }
}
Econn <- Reduce('+',Ctrav)
Econn <- sign(Econn)

f <- function(j){which(Econn[j,]==1)}
ConComp = unique(lapply(1:nrow(Econn),f))

f <- function(j){1*(all(CC1pp[[i]] %in% ConComp[[j]]))}
f1 = sapply(seq_along(ConComp),f)
innd = which(f1==1)
CC1pp[[i]] = sort(unique(c(ConComp[[innd]],c(x1))))
}


#now to get the CC3's

CC3pp = list()
for(i in seq_along(CC1pp))
{
    rem = sort(unique(c(CC1pp[[i]],CC2pp[[i]])))
    CC3pp[[i]] = setdiff(ALLCC,rem)
  }


 count = length(CC1pp)

  Out = list()
  Out$count = count
  Out$CC1 = CC1pp
  Out$CC2 = CC2pp
  Out$CC3 = CC3pp

  return(Out)
}
}
