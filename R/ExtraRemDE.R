#'This algorithm is called from RemDE andfinds the CCs, when a directed edge is
#'removed, that are centres of immoralities caused by compelled edges - hence
#'are not immoralities in the graph before removal of the directed edge - hence
#'the current graph (before removal) could have come from a graph without the
#'immorality. Therefore, removing the immorality must be a possibility to ensure
#'moves are reversible.
#'
#'possibilities for removal are only considered for CC1 = emptyset.
#'CC2 is subset of w[2] from which edges are removed.
#'
#' For a CC say t, which is centre of an immorality in new graph (and wasn't before
#' removal), then for removal to be a possibility we need:
#' existence of a CC, say W, such that p(w_2)\backslash w_1 in W and is a complete
#' set.
#' p(w_1) = p(W) and this set is complete (possibly empty).
#' p(w_2) \backslash(w_1 \cup W) = p(W).
#' Furthermore, for candidate immorality t, we need:
#' p_1(t) in CC2 (part of w_2 from which edge is removed) and is complete
#' CC1 = emptyset
#' p(t) \cap w_1 is complete
#' p(t)\backslash (w_1 \cup w_2) = p(W)
#'
#' @param CG - an essential graph object
#' @param x = (x[1],x[2]) (two vertex labels)
#' @param v = (v[1],v[2]) (layers of x[1] resp x[2]) if layers
#' different; v is a positive integer if both are in same layer
#' @param w = (w[1],w[2]) (CC labels for CCs containing x[1] resp. x[2])
#' @param CC2 subset of CG$CC[[w[2]]] chosen for edge removal (in match coordinates)
#'
#' @return
#' OUT contains a list where
#' \itemize{
#' \item OUT$addcount number of possible immorality removals
#' \item OUT$f2 list of CCs of CG that can be centres of removed immoralities
#'}
#'
#'@export




ExtraRemDE <- function(CG,x,v,w,CC2)
{
  Out = list()


#
#First check conditions on w[1] and w[2] so that
#immorality removal may be possible. That is, there exists a
#W such that both w_1 and W have same parent set which is complete
#and (p_1(w_2) \backslash w_1) \subset W and is complete.

#first: x[1] is ONLY parent of w[2] which is in CC w[1]

aa = 1*(setequal(intersect(CG$TOTPAR[[w[2]]],CG$CC[[w[1]]]),x[1]))
if(aa==0)
{
  mark = 0
  Out$addcount = 0
  Out$f2 = vector(mode="integer",length=0L)
  return(Out)
}

#now consider parents of w[2] which are not in w[1]

parset2 = setdiff(CG$TOTPAR[[w[2]]],sort(unique(c(CG$CC[[w[1]]],CG$TOTPAR[[w[1]]]))))
parset2i2ip1 = setdiff(CG$DEi2ip1[[w[2]]],CG$CC[[w[1]]])

f <- function(j){1*(all(parset2i2ip1 %in% CG$CC[[j]]))}
f1 = sapply(seq_along(CG$CC),f)
g = which(f1==1)
if(length(g)!=1)
{mark = 0
Out$addcount = 0
Out$f2 = vector(mode="integer",length=0L)
return(Out)}

#now all i2ip1 parents of w[2] not in w[1] are in the same CC, which is W.

W = g[1]
tsett = sort(intersect(CG$CC[[W]],parset2i2ip1))
a = length(tsett)
tsett2 = match(tsett,CG$CC[[W]])
if(sum(CG$CCued[[W]][tsett2,tsett2]) != 0.5*a*(a-1) )
{mark = 0
Out$addcount=0
Out$f2= vector(mode="integer",length=0L)
return(Out)}

#need intersection of p(w[2])\w[1] and W to be a complete set

mm = 1*(setequal(CG$DEex[[w[2]]],CG$TOTPAR[[W]]))
if(mm==0)
{
Out$addcount=0
Out$f2=vector(mode="integer",length=0L)
return(Out)
}

#need p_2(w[2])\backslash w[1] equal to p(W)

mm = 1*(setequal(CG$TOTPAR[[w[1]]],CG$TOTPAR[[W]]))
if(mm==0)
{
  Out$addcount=0
  Out$f2=vector(mode="integer",length=0L)
  return(Out)
}

#need p(w[1]) = p(W)
#we have now checked whether w_1 and w_2 have parent sets such that
#immorality removal may be possible.
#
#Now to go through the CCs and decide which of them are potential immoralities

v = vector(mode="integer",length = length(CG$CC))
f <- function(j)
  {
  innddd = 1*(all(x %in% CG$TOTPAR[[j]]))
  if(innddd==0)
  {
    out = 0
    return(out)
  }

  #clearly need both x[1] and x[2] to be parents of j

  A =setdiff(CG$TOTPAR[[j]],sort(unique(c(CG$CC[[w[1]]],CG$CC[[w[2]]]))))
innddii = 1*(setequal(A,CG$TOTPAR[[W]]))
if(innddii==0)
{
  out = 0
  return(out)
}
#all parents that are not in w[1] or w[2] must be equal to par(W)

A = intersect(CG$TOTPAR[[j]],CG$CC[[w[1]]])
ln = length(A)
if(ln==0)
{
  out = 0
return(out)
  }
MA = match(A,CG$CC[[w[1]]])
innddii = sum(CG$CCued[[w[1]]][MA,MA]) - 0.5*ln*(ln-1)
if(innddii != 0)
{
  out = 0
  return(out)
}
#there exist parents in w[1] and parents in w[1] form a complete set

A = intersect(CG$TOTPAR[[j]],CG$CC[[w[2]]])
AM = match(A,CG$CC[[w[2]]])
AAM = setdiff(AM,CC2)
if(length(AAM)>=1)
{out = 0
return(out)}
ln = length(AM)
if(ln == 0)
{out = 0
return(out)}
innddii = sum(CG$CCued[[w[2]]][AM,AM]) - 0.5*ln*(ln-1)
if(innddii !=0)
{out = 0
return(out)}

#there exist parents in w[2], they're all in CC2 and form a complete set

#finally, we have to check that when we do merge CCs w[1] and j and w[2],
#the merged CC is decomposable. The if and only if condition is that
#CG$CC[[j]] is complete, CC2 is complete and CG$TOTPAR[[j]] intersect w[1] is
#complete. We've already checked that CC2 is complete and CG$TOTPAR[[j]] intersect
#w[1] is complete.

a = length(CG$CC[[j]])
b = sum(CG$CCued[[j]])
difffer = b - 0.5*a*(a-1)

if(difffer != 0)
{
  out = 0
return(out)
  }
out = 1
return(out)
}
v = sapply(seq_along(CG$CC),f)
oot = which(v==1)
Out$addcount = length(oot)
Out$f2 = oot
return(Out)
}
