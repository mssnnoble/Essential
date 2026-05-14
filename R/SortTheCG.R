#'function to sort a chain graph object so that each CG has
#'exactly one representation. The individual CCs are already
#'sorted lowest to highest (but just in case this gets done anyway)
#'and now sort the labelling so that CC[[j]][1] (list of first objects
#'in the CC) is from lowest to highest.

#' @param CG an essential graph object
#' @return Out an essential graph sorted (so uniqueness of representation)
#' @export
#'
SortTheCG <-function(CG){
  #firstly, make sure that the vertices of each CC are ordered
  #in increasing order and make sure that the within-CC undirected
  #edge matrices orrespond to this ordering
  f <- function(j){as.integer(sort(CG$CC[[j]]))}
  CComp = lapply(1:length(CG$CC),f)
  #CComp now satisfies this for the CCs.
  mat <- function(j){
    a = CG$CC[[j]]
    b = CComp[[j]]
    #b is the sorted CC
    M = matrix(0,length(b),length(b))
    matelt = match(b,a)
    M = as.matrix(CG$CCued[[j]][matelt,matelt])
    M[]=as.integer(M)
  return(M)
}
  CCuedNew1 = lapply(1:length(CComp),mat)
# CCuedNew1 is the undirected edge matrices after
# re-ordering within the CCs.
# Now to get a consistent order of CCs. We
# do this by looking at the vertex of lowest index
#in the CC and getting an order (lowest to highest)
#on these indices
  f1 <- function(j){CComp[[j]][1]}
  CCfirstval = sapply(1:length(CComp),f1)
  sofiva = sort(CCfirstval)
inddd = match(sofiva,CCfirstval)
invp = order(inddd)
fnewcc = function(j){CComp[[inddd[j]]]}
CCompNew = lapply(1:length(inddd),fnewcc)
#CCompNew is a re-ordering of the CCs corresponding to this scheme
fnewccued = function(j){CCuedNew1[[inddd[j]]]}
CCuedNew = lapply(1:length(inddd),fnewccued)
fnewi2ip1 = function(j){as.integer(CG$DEi2ip1[[inddd[j]]])}
DEi2ip1New = lapply(1:length(inddd),fnewi2ip1)
fnewDEex = function(j){as.integer(CG$DEex[[inddd[j]]])}
DEexNew = lapply(1:length(inddd),fnewDEex)
fnewtotp = function(j){as.integer(CG$TOTPAR[[inddd[j]]])}
Totparnew = lapply(1:length(inddd),fnewtotp)
fnewordlay = function(j){as.integer(sort(invp[CG$ordlay[[j]]]))}
ordlayNew = lapply(1:length(CG$ordlay),fnewordlay)
fVILnew = function(j){as.integer(CG$VIL[[j]])}
VILnew = lapply(1:length(CG$VIL),fVILnew)
fprVILnew = function(j){as.integer(CG$prVIL[[j]])}
prVILnew = lapply(1:length(CG$prVIL),fprVILnew)

a = list()
a$CC = CCompNew
a$CCued = CCuedNew
a$ordlay = ordlayNew
a$VIL = VILnew
a$prVIL = prVILnew
a$DEi2ip1 = DEi2ip1New
a$DEex = DEexNew
a$TOTPAR = Totparnew
return(a)
}
