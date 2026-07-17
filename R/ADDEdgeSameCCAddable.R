#' Adding edge in a CC if edge is addable
#'
#'This is called from MCMCmove if x[1],x[2] are in the same
#'CC, there is no edge and the edge is addable.
#'All possibilities are considered of an undirected edge, also all
#'possibilities for
#'x[1] -> CC2 <- CC1 are also considered where CC1 - CC2 edges exist and
#'are directed to form immoralities which vanish by legal merger when
#'x[1] -> CC2 is removed
#'
#' @param CG an essential graph
#' @param x = (x[1],x[2]) two vertices
#' @param v the layer in which x[1] and x[2] appear
#' @param w the label of the CC in which x[1] and x[2] appear
#'
#'
#' @return
#' Out where
#' \itemize{
#' \item Out$CG gives new CG (after addition of edge)
#' \item Out$Ratio gives ratio of forward to reverse proposals
#'}
#'
#'@export


ADDEdgeSameCCAddable <- function(CG,x,v,w)
{
  # CG - chain graph object
  #x = (x[1],x[2]) - between x[1] and x[2] to be added
  # either u/d edge x[1] - x[2] or directed x[1] \mapsto B where x[2] in B
  #v[1]=v[2]=v (same layer)
  #w[1] = w[2] = w (same CC) and (x[1],x[2]) undirected edge is addable


  f <- function(j){length(CG$CC[[j]])}
  f1 <- sapply(1:length(CG$CC),f)
  d = sum(f1)
#d is number of vertices

  Out = list()
  NewCG = CG

  lCC2 = length(CG$CC[[w]])

  y = match(x,CG$CC[[w]])
  z = sort(y,decreasing = TRUE)
  x2 = y[2]
  x1 = y[1]

  #y gets x[1] and x[2] into CC coordinates

   Cmat <- CG$CCued[[w]]
  CCold <- CG$CC[[w]]

  nh = nhd(Cmat)$L
#gives the neighbours of each vertex (in CC co-ordinates)



#This algorithm is called if the undirected edge is
#addable.

#Firstly, find the directed possibilities:


DEPOSSIB = CCWholeSplitADDNEW(x1,x2,Cmat)
#this gives possible splits to get x1 -> B <- A
#where x2 in B; A a complete set and at least one
#immorality is created (so that arrows are compelled).

count = DEPOSSIB$count
tott = count + 1

#count the number of ways of adding a directed edges x1 -> B <- A
#for some B such that x[2] in B and some A so that there is at least one immorality
#tott - the undirected edge can also be added - this is therefore total
#number of possibilities when (x[1],x[2]) is chosen.

count2 = CCWholeSplitADDNEW(x2,x1,Cmat)$count
#this is needed for probability of undirected edge; count2 gives total number of
#possibilities for x[2] -> B <- A if (x[2],x[1]) is chosen
#undirected is also possible if (x[2],x[1]) is chosen.

tott2 = count2 + 1

whichpick = sample(tott,1)

if(whichpick == tott)
{
 # in this case we simply add the undirected edge

NewCG$CCued[[w]][z[1],z[2]] <- 1

  NewCG <- LEGMERGE(NewCG)
  Out$CG = NewCG


  #now we need to compute the forward and backward proposal probabilities.

   forwardpr = (1/(d*(d-1)))*((1/tott) + (1/tott2))



  #now compute reverse probability; i.e. starting from graph where undirected
  #edge has been added, we need the number of graphs possible when it is removed.

  f <- function(j){1*(all(x %in% NewCG$CC[[j]]))}
  f1 = sapply(1:length(NewCG$CC),f)
  k = which(f1==1)
  MCl = MC(NewCG$CCued[[k]])
  y = match(x,NewCG$CC[[k]])
  g <- function(j){1*(all(y %in% MCl[[j]]))}
  g1=sapply(1:length(MCl),g)
  mcl = which(g1==1)

  totsets = list()
  totsets[[1]] = vector(mode="integer",length=0L)
  for(j in mcl)
  {
    PossNonIm <- setdiff(MCl[[j]],y)
    aaa = length(PossNonIm)
    all_subsets <- lapply(1:aaa,function(k) combn(aaa,k,simplify=FALSE))
    all_subsets <- unlist(all_subsets,recursive=FALSE)
    all_subsets = as.list(all_subsets)
    f <- function(k){PossNonIm[all_subsets[[k]]]}
    new_subsets = lapply(1:length(all_subsets),f)
    totsets = unique(append(totsets,new_subsets))
  }
counter = length(totsets)
reversepr = (2/(d*(d-1)))*(1/counter)

ratio = reversepr/forwardpr

  Out$CG <- NewCG
  Out$Ratio <- ratio

  return(Out)
}
#Now we deal with adding a directed edge.
if(whichpick <= (tott-1))
{
  PointOut = DEPOSSIB$CC1[[whichpick]]
  PointIn = DEPOSSIB$CC2[[whichpick]]
  CC2 = PointIn

  Cmatst = Cmat
  Cmatst[z[1],z[2]]=1
  MaCl = MC(Cmatst)

  NewCCPar <- Compelled(Cmatst,MaCl,PointOut,PointIn)
  NNewCC = NewCCPar$NNewCC
  Par = NewCCPar$Par

  f <- function(j){1*(all(CC2 %in% NNewCC[[j]]))}
  f1 <- sapply(1:length(NNewCC),f)
  a = which(f1==1)
  Par[[a]] = sort(unique(c(Par[[a]],x1)))

  #We now get the total parent sets of the new CCs. PA denotes the parents of the new CCs.
  #Each vertex in a CC has the same parents

  nnewCC = length(NNewCC)
  sss <- 1:nnewCC



  PA <- vector(mode="list", length=nnewCC)
  PA <-lapply(PA,as.integer)

  f <- function(j){sort(c(CG$CC[[w]][Par[[j]]],CG$TOTPAR[[w]]))}
  PA <- lapply(seq_along(sss),f)

  old = length(CG$CC)

  NewCG$CC[[w]] <- CG$CC[[w]][NNewCC[[1]]]
  NewCG$CCued[[w]] <- as.matrix(Cmat[NNewCC[[1]],NNewCC[[1]],drop = FALSE])
  NewCG$TOTPAR[[w]] <- PA[[1]]

  for(j in 1:(nnewCC - 1))
  {
    NewCG$CC[[old+j]] =  CG$CC[[w]][NNewCC[[j+1]]]
  }

  for(j in 1:(nnewCC-1))
  {
    NewCG$CCued[[old+j]] <- as.matrix(Cmat[NNewCC[[j+1]],NNewCC[[j+1]],drop=FALSE])
  }

  for(j in 1:(nnewCC-1))
  {
    NewCG$TOTPAR[[old+j]] <-PA[[j+1]]
  }


  #note here that the TOTPAR are correct - we get the correct i2ip1 and DEex
  #after the new layering

  NewCG = NEWLAY(NewCG)
  NewCG = LEGMERGE(NewCG)
  Out$CG = NewCG

  #Now we have to compute the ratio of reverse to forward proposal.


  CANI <- function(z){CCWholeSplitADDNEW(x1,z,Cmat)$count}
  N = sapply(CC2,CANI)
  sumthis <- sum(1/(N+1))
  forwardpr =(1/(d*(d-1)))*sumthis

  #For reverse, we remove the directed edge from whole of S

  Spr = CG$CC[[w]][CC2]
  f <- function(j){1*(all(Spr %in% NewCG$CC[[j]]))}
  f1=sapply(1:length(NewCG$CC),f)
  k=which(f1==1)

  frev <- function(z){(CCSplitNEWwithA(z,NewCG$CCued[[k]])$count) + (CCSplitNEWwithOUTA(z,NewCG$CCued[[k]])$count)}
  Nrev = sapply(1:length(NewCG$CC[[k]]),frev)


  reversepr = (2/(d*(d-1)))*(sum(1/Nrev))
  Ratio = reversepr/forwardpr
  Out$Ratio= Ratio
  return(Out)
}
}
