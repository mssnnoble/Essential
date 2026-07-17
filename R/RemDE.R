#'Removes directed edge
#'
#'deals with removing a directed edge from x[1] to S, subset CC(w[2]).
#'We find all splits of CC(w[2]) into disjoint subsets CC2, CC1, CC3 such
#'that their union is CC(w[2]), x[2] in CC2, CC2 connected,
#'CC1 complete, all connections between CC1 and CC2 present. Then we direct
#'CC1 -> CC2
#'
#'Adding edge x[1] to CC2 reverses the move.
#'
#' @param CG - an essential graph object
#' @param x = (x[1],x[2]) (two vertex labels)
#' @param v = (v[1],v[2]) (layers of x[1] resp x[2]) if layers
#' different; v is a positive integer if both are in same layer
#' @param w = (w[1],w[2]) (CC labels for CCs containing x[1] resp. x[2])
#'
#'
#' @return
#' OUT contains a list where
#' \itemize{
#' \item OUT$CG is the new essential graph (after x[1] -> S removed
#' S suitable subset of CC(w[2]))
#' \item OUT$ratio is ratio of forward proposal probability divided by
#' reverse proposal probability
#'}
#'
#'@export



RemDE <- function(CG,x,v,w)
  {
totcount = 0
  Out <- list()

  f <- function(j){length(CG$CC[[j]])}
  f1 <- sapply(1:length(CG$CC),f)
  d=sum(f1)


  NewCG <- CG

#Now check which way the edge is going.
dir = 1*(x[1] %in% CG$TOTPAR[[w[2]]])



  if(dir==0)
  {
    #we now have to check whether DE can be removed.
    #if not, re-order so that we add directed edge *from* x[1] *to*
    #some part of w[2]

      x <-c(x[2],x[1])
    v <- c(v[2],v[1])
    w <- c(w[2],w[1])
  }

  y=match(x[2],CG$CC[[w[2]]])

  Cmat = CG$CCued[[w[2]]]
  ALLCC = 1:nrow(Cmat)

  #first task is to find splits

    if(length(CG$CC[[w[2]]])==1)
  {
    CC1 = list()
    CC1[[1]] = vector(mode = "integer", length = 0L)
    CC2 = list()
    CC2[[1]] = ALLCC
    CC3 = list()
    CC3[[1]]= vector(mode = "integer", length = 0L)
    count = 1
    getimm = list()
    getimm[[1]] = ExtraRemDE(CG,x,v,w,ALLCC)
    totcount = getimm[[1]]$addcount
    POSSIB = count + totcount
    ln1=0
    ln2=1
  }

  if(length(CG$CC[[w[2]]]) >=2)
{
  SPLITIT1 = CCSplitNEWwithA(y,Cmat)
  SPLITIT2 = CCSplitNEWwithOUTA(y,Cmat)

  #the last one of withOUTA gives whole CC

  f <- function(j){vector(mode="integer",length=0L)}
  CC1st = lapply(1:length(SPLITIT2$CC2),f)


  CC1 = c(SPLITIT1$CC1, CC1st)
CC2 = c(SPLITIT1$CC2,SPLITIT2$CC2)
CC3 = c(SPLITIT1$CC3,SPLITIT2$CC3)

ln = length(CC2)
CC2[[ln]] = ALLCC
CC1[[ln]] = vector(mode="integer",length=0L)
CC3[[ln]] = vector(mode="integer",length=0L)

#if there is no pruning, this does not alter anything.
#It simply ensures that if there is pruning there is still a CC2
#representing the whole CC

count = SPLITIT1$count + SPLITIT2$count

ln1 = SPLITIT1$count
ln2 = SPLITIT2$count
f <- function(j){ExtraRemDE(CG,x,v,w,CC2[[ln1+j]])}
getimm <- lapply(seq(SPLITIT2$count),f)
g <- function(j){getimm[[j]]$addcount}
g1 = sapply(seq_along(getimm),g)
totcount = sum(g1)
POSSIB = count + totcount
}

#now select one of the splits at random
weig = vector(mode="integer",length=count)
if(ln1 >=1)
{
  weig[1:ln1]=1
}
if(ln2 >=1)
{
  for(i in (ln1+1):(ln1+ln2))
  {weig[i] = 1 + getimm[[i-ln1]]$addcount}
}
choice = sample(count,1,prob=weig)

CC1 = CC1[[choice]]
CC2 = CC2[[choice]]
CC3 = CC3[[choice]]

REMVERT = CG$CC[[w[2]]][CC2]
#edge removed from these vertices



      if(length(CC1)+length(CC3)==0)
      {
        #this means remove whole x[1] to CC edge.

         NewCG$CC[[w[2]]] = CG$CC[[w[2]]]
        NewCG$CCued[[w[2]]] = CG$CCued[[w[2]]]
         NewCG$TOTPAR[[w[2]]] <-as.integer(NewCG$TOTPAR[[w[2]]][-match(x[1],NewCG$TOTPAR[[w[2]]])])
        NewCG <- NEWLAY(NewCG)
        NewCG <- LEGMERGE(NewCG)
      }

      if(length(CC1)>=1 & length(CC3)==0)
      {
        KK2 = CC2
        KK1 = CC1


       NewCG$CC[[w[2]]] = CG$CC[[w[2]]][KK1]

       ln = length(CG$CC)

       NewCG$CC[[ln+1]] = CG$CC[[w[2]]][KK2]
       NewCG$CCued[[w[2]]] = as.matrix(CG$CCued[[w[2]]][KK1,KK1])
       NewCG$CCued[[ln+1]] = as.matrix(CG$CCued[[w[2]]][KK2,KK2])
       NewCG$DEi2ip1[[ln+1]] = CG$CC[[w[2]]][KK1]
       oldpar = CG$TOTPAR[[w[2]]][-match(x[1],CG$TOTPAR[[w[2]]])]
       NewCG$TOTPAR[[ln+1]] = sort(c(CG$CC[[w[2]]][KK1],oldpar))
       NewCG$DEex[[ln+1]] = setdiff(NewCG$TOTPAR[[ln+1]],NewCG$DEi2ip1[[ln+1]])
       NewCG = NEWLAY(NewCG)
       NewCG = LEGMERGE(NewCG)
      }

if(length(CC1)==0 & length(CC3)>=1)
{
  MCl = MC(Cmat)
  POINTIN = CC2
  POINTOUT = vector(mode="integer",length=0L)
Dir = Compelled(Cmat,MCl,POINTOUT,POINTIN)
ln = (length(Dir$NNewCC))
f <- function(j){1*(setequal(CC2,Dir$NNewCC[[j]]))}
f1 <- sapply(1:ln,f)
g1 = which(f1==1)
NewCG$CC[[w[2]]] = CG$CC[[w[2]]][CC2]
NewCG$CCued[[w[2]]] = as.matrix(CG$CCued[[w[2]]][CC2,CC2])
NewCG$TOTPAR[[w[2]]] = CG$TOTPAR[[w[2]]][-match(x[1],CG$TOTPAR[[w[2]]])]
lncc = length(CG$CC)
NNewCC = Dir$NNewCC[-g1]
Par = Dir$Par[-g1]

for(j in 1:(ln-1))
{
  NewCG$CC[[lncc+j]] = vector(mode="integer", length = 0L)
  NewCG$CCued[[lncc+j]] = as.matrix(matrix(0,1,1))
  NewCG$TOTPAR[[lncc+j]] = vector(mode="integer",length=0L)
}

for(j in 1:(ln-1))
{
 NewCG$CC[[j+lncc]] = CG$CC[[w[2]]][NNewCC[[j]]]
  NewCG$CCued[[j+lncc]] = as.matrix(Cmat[NNewCC[[j]],NNewCC[[j]],drop=FALSE])
  NewCG$TOTPAR[[j+lncc]] = sort(c(CG$TOTPAR[[w[2]]],CG$CC[[w[2]]][Par[[j]]]))
 }
NewCG = NEWLAY(NewCG)
NewCG = LEGMERGE(NewCG)



}

if(length(CC1)>=1 & length(CC3)>=1)
{
  MCl = MC(Cmat)

  POINTIN = CC2
  POINTOUT = CC1
  Dir = Compelled(Cmat,MCl,POINTOUT,POINTIN)
  NNewCC = Dir$NNewCC
  Par = Dir$Par

  #now decide which of the new CCs are in CC2 and which are in CC3.
  #By construction, all in one or the other

  NewCG$CC = NewCG$CC[-w[2]]
  NewCG$CCued = NewCG$CCued[-w[2]]
  NewCG$DEi2ip1 = NewCG$DEi2ip1[-w[2]]
  NewCG$DEex = NewCG$DEex[-w[2]]
  NewCG$TOTPAR = NewCG$TOTPAR[-w[2]]

  a1 = length(NewCG$CC)

  lccb = length(NNewCC)

  for(j in 1:lccb)
  {
    NewCG$CC[[a1+j]] = vector(mode="integer",length=0L)
    NewCG$CCued[[a1+j]] = as.matrix(matrix(0,1,1))
    NewCG$TOTPAR[[a1+j]] = vector(mode = "integer", length = 0L)
  }

  f <- function(j){1*(length(intersect(NNewCC[[j]],CC2))>=1)}
  f1 <- sapply(1:lccb,f)

  C2Cl = which(f1==1)
  C3Cl = which(f1==0)


    for(j in C2Cl)
  {
    NewCG$CC[[a1+j]] = CG$CC[[w[2]]][NNewCC[[j]]]
    NewCG$CCued[[a1+j]] = as.matrix(Cmat[NNewCC[[j]],NNewCC[[j]]])
    NewCG$TOTPAR[[a1+j]] = sort(c(CG$TOTPAR[[w[2]]][-match(x[1],CG$TOTPAR[[w[2]]])],CG$CC[[w[2]]][Par[[j]]]))
    }
  for(j in C3Cl)
  {
    NewCG$CC[[a1+j]] = CG$CC[[w[2]]][NNewCC[[j]]]
    NewCG$CCued[[a1+j]] = as.matrix(Cmat[NNewCC[[j]],NNewCC[[j]]])
    NewCG$TOTPAR[[a1+j]] = sort(c(CG$TOTPAR[[w[2]]],CG$CC[[w[2]]][Par[[j]]]))
       }
  #note: TOTPARs have to be correct; NEWLAY doesn't use DEex or DEi2ip1
  NewCG = NEWLAY(NewCG)
  NewCG = LEGMERGE(NewCG)

}

#now to locate and remove an immorality if it is to be removed.

if(choice >= ln1+1)
{
#Now remove immoralities

if(getimm[[choice-ln1]]$addcount >=1)
{
  a = sample((1+getimm[[choice-ln1]]$addcount),1)
  if(a <= getimm[[choice-ln1]]$addcount )
  {
#firstly, label of centre of immorality CC in original CG
CClabel = getimm[[choice-ln1]]$f2[a]

#now, which CC contains x[1] in new coordinates
    f <- function(j){1*(x[1] %in% NewCG$CC[[j]])}
    f1 <- sapply(1:length(NewCG$CC),f)
  fromCC = which(f1==1)

#get the CC corresponds to the centre of the immorality in NewCG

    g<- function(j){1*(setequal(CG$CC[[CClabel]],NewCG$CC[[j]]))}
    g1 <- sapply(1:length(NewCG$CC),g)
    toCC = which(g1==1)[1]

    #thirdly, CC containing x[2]
    h <- function(j){1*(x[2] %in% NewCG$CC[[j]])}
    h1 = sapply(1:length(NewCG$CC),h)
    x2cc = which(h1==1)[1]

NEWCC = sort(c(NewCG$CC[[fromCC]],NewCG$CC[[toCC]],NewCG$CC[[x2cc]]))
NEWCCued = matrix(0,length(NEWCC),length(NEWCC))
AA = match(NewCG$CC[[fromCC]],NEWCC)
BB = match(NewCG$CC[[toCC]],NEWCC)
CC = match(NewCG$CC[[x2cc]],NEWCC)
NEWCCued[AA,AA] = NewCG$CCued[[fromCC]] + t(NewCG$CCued[[fromCC]])
NEWCCued[BB,BB] = NewCG$CCued[[toCC]] + t(NewCG$CCued[[toCC]])
NEWCCued[CC,CC] = NewCG$CCued[[x2cc]] + t(NewCG$CCued[[x2cc]])

#so far, we've put the CCued's from the New CG (before immorality removal) into
#the undirected edge matrix for NEWCC. Now we have to consider the parents. These
#are the parents of NewCG$CC[[toCC]] that are in either NewCG$CC[[fromCC]] or
#NewCG$CC[[x2cc]]

sett = sort(c(NewCG$CC[[fromCC]],NewCG$CC[[x2cc]]))

#we're interested in parents that are a subset of this
addpar = intersect(NewCG$TOTPAR[[toCC]],sett)
mataddpar = match(addpar,NEWCC)
NEWCCued[mataddpar,BB]=1
NEWCCued[BB,mataddpar]=1
NEWCCued[upper.tri(NEWCCued,diag=TRUE)] <- 0

NewCG$CC[[fromCC]] = NEWCC
NewCG$CCued[[fromCC]] = NEWCCued

NewCG$CC = NewCG$CC[-sort(c(toCC,x2cc))]
NewCG$CCued = NewCG$CCued[-sort(c(toCC,x2cc))]
NewCG$TOTPAR = NewCG$TOTPAR[-sort(c(toCC,x2cc))]

NewCG = LEGMERGE(NewCG)
  }
}
}

Out$CG = NewCG

#now compute forward and reverse proposal probabilities.
#forward
#assume rearranged so that existing arrow is from x_1 to
#CC[w_2]. Move is remove part (or all) of this arrow.
#
#for forward move, we can obtain this by choosing
#any (x1,x2) pair where x2 in REMVERT

N = vector(mode="integer",length=length(REMVERT))
g <- function(z){CCSplitNEWwithA(z,Cmat)$count + CCSplitNEWwithOUTA(z,Cmat)$count + totcount}

#note: totcount has already been computed. It is the same irrespective of which z is chosen
#(i.e. x = (x[1],z) for z in CC2) since this only depends on CG,x,v,w,CC2 and is the same
#for all x[2] in CC2.

N <- sapply(CC2,g)
Ninv = 1/N

forwardpr = (2/(d*(d-1)))*(sum(Ninv))

#Now consider the reverse probability, that of proposing CG from NewCG.
#First - we need the NewCG$CC's which contain x[1] and x[2] -same or different?
#If they are the same, is x[1]-x[2] addable? or not addable?
#Second - we need the layers for x[1] and x[2]
#Third - if they are in the same layer, then we need to know if the parent
#sets are different.
#Fourth - if different layers is v[1] > v[2]? Or is v[2] > v[1]?

#general idea: we get the reverse move by choosing (x[1],z) for any z in the
#CC containing x[2].
#if both ways are possible, we don't multiply by 2, if
#only one way is possible, we multiply by 2.
#if both ways are possible, we have to additionally
#check whether or not parents are different (i.e
#include possibility of undirected edge chosen)
#
#also, after directed edge removal and legal merge, they may both be
#in same CC.

#get the CCs
f <- function(j){1*(x[2] %in% NewCG$CC[[j]])}
f1 <- sapply(1:length(NewCG$CC),f)
k2 = which(f1==1)
C2 = NewCG$CC[[k2]]
C2mat = NewCG$CCued[[k2]]

g <- function(j){1*(x[1] %in% NewCG$CC[[j]])}
g1 <- sapply(1:length(NewCG$CC),g)
k1 = which(g1==1)
C1 = NewCG$CC[[k1]]
C1mat = NewCG$CCued[[k1]]

if(k1 == k2)
{
  #both x[1] and x[2] are now in the same CC
  wnew = k1
CNmat = C1mat
z = match(x,NewCG$CC[[k1]])
zs = sort(z,decreasing=TRUE)
addposs = addedgemat(CNmat)[zs[1],zs[2]]
#1 if edge addable, 0 otherwise
 set = match(REMVERT,NewCG$CC[[wnew]])
 if(addposs==0)
 {
   f1 = vector(mode="integer",length = length(set))
   for(j in 1:length(set))
   {
  f1[j] = CCWholeSplitNEW(z[1],set[j],CNmat)$count
   }
  reversepr = (1/(d*(d-1)))*(sum(1/f1))
 }
 if(addposs==1)
 {
   f1 = vector(mode="integer",length=length(set))
   for(j in 1:length(set))
   {
     f1[j] = CCWholeSplitADDNEW(z[1],set[j],CNmat)$count
     }
 f1 <- f1+1
 reversepr = (1/(d*(d-1)))*(sum(1/f1))
 }
}

if(k1 != k2)
{
  #get layers
 la2 <- function(j){(1*(k2 %in% NewCG$ordlay[[j]]))}
la2li <- sapply(1:length(NewCG$ordlay),la2)
v2 = which(la2li == 1)

la1 <- function(j){(1*(k1 %in% NewCG$ordlay[[j]]))}
la1li <- sapply(1:length(NewCG$ordlay),la1)
v1 = which(la1li == 1)

if(v1 <= v2)
{
if(v1==v2)
{
epx1tox2 = 1
epx2tox1 = 1
ueposs = 1*(setequal(NewCG$TOTPAR[[k2]],NewCG$TOTPAR[[k1]]))


}
if(v1 < v2)
{
  ueposs=0
  epx1tox2 = 1
  epx2tox1=1

  xt = c(x[2],x[1])
  k = c(k2,k1)
  vt = c(v2,v1)

  EDPOSS = edgeposs(NewCG,vt,k)
  prelx2tox1 = EDPOSS$EDGEYES
  if(prelx2tox1==1)
  {
    epx2tox1=1
    }
  if(prelx2tox1==0)
  {
  prolset = EDPOSS$problemset
  matchprolset = match(prolset,NewCG$CC[[k1]])
  Cmat = NewCG$CCued[[k1]]
  y = match(x[1],NewCG$CC[[k1]])
  SPLITIT1 = CCSplitNEWwithA(y,Cmat)
  count = SPLITIT1$count
  if(count==0)
  {
    epx2tox1=0
    }
  if(count >=1)
  {
    f <- function(j){1*(all(matchprolset %in% SPLITIT1$CC1[[j]]))}
    f1 = sapply(1:count,f)
    if(sum(f1)==0)
    {
      epx2tox1=0
    }
    if(sum(f1)>=1)
    {
      epx2tox1=1
    }
  }
  }
}
#if both epx2tox1 and epx1tox2 are 1 then *only* choice (x[1],x[2]) gives possibility
#if epx2tox1 = 0, then both (x[1],x[2]) and (x[2],x[1]) give possibility.

    settomatch = match(REMVERT,C2)
    Cmat = NewCG$CCued[[k2]]
    f <- function(z){CCSplitNEWwithA(z,Cmat)$count}
    f1 <- sapply(settomatch,f)
    if(ueposs==1)
   {h1=f1+ueposs}
    if(ueposs==0)
    {
     g <- function(z){CCSplitNEWwithOUTA(z,Cmat)$count}
    g1 <- sapply(settomatch,g)
    h1 = f1 + g1
    }

reversepr = (3-(epx2tox1 + epx1tox2))*(1/(d*(d-1)))*(sum(1/h1))
  }

if(v1 > v2)
{
  #in this case, since we have removed a directed edge, we know that
  #we can add a directed edge - so it is possible.
v = c(v1,v2)
k = c(k1,k2)

  getposs = edgeposs(NewCG,v,k)
  EDGEYES = getposs$EDGEYES
  prolset = getposs$problemset
  matchprolset = match(prolset,NewCG$CC[[k2]])
  if(EDGEYES==0)
  {
  settomatch = match(REMVERT,C2)
  Cmat = NewCG$CCued[[k2]]
  g = vector(mode="integer",length=length(settomatch))
  for(z in settomatch)
  {
    SPLITIT1 = CCSplitNEWwithA(z,Cmat)
    count = SPLITIT1$count
    f <- function(j){1*(all(matchprolset %in% SPLITIT1$CC1[[j]]))}
    f1 = sapply(1:count,f)
    g[which(settomatch==z)] = max(1,sum(f1))
  }
  reversepr = (1/(d*(d-1)))*(sum(1/g))
  }
  if(EDGEYES==1)
  {
    settomatch = match(REMVERT,C2)
    Cmat = NewCG$CCued[[k2]]
    g = vector(mode="integer",length=length(settomatch))
    for(z in settomatch)
    {
    SPLITIT1 = CCSplitNEWwithA(z,Cmat)
    SPLITIT2 = CCSplitNEWwithOUTA(z,Cmat)
    count = SPLITIT1$count + SPLITIT2$count
    g[which(settomatch==z)] = count
    }
    reversepr = (1/(d*(d-1)))*(sum(1/g))
  }
}
}





Ratio = reversepr/forwardpr
Out$CG = NewCG
    Out$Ratio <- Ratio

    return(Out)
}
