#' This algorithm gives YES/NO answer to whether it is possible
#' to have a directed edge x[1] -> x[2] without causing partially
#' directed cycles when x[1] and x[2] are in different layers.
#'
#' This is (of course) possible if v[2] >= v[1] + 1.
#'
#' For the reverse, i.e. v[1] >= v[2] + 1, we need to compute
#' the ancestor vertices of CC(w[1]) that lie in CC(w[2]). Call
#' this set AV.
#'
#' If AV is empty, then answer is YES.
#'
#' If this set is non-empty, then we compute (A,B) splits; only
#' those where AV is a subset of A are permissible (A the extended
#' set, including the complete set together with all other vertices
#' that are not touched by the Compelled Edges algorithm)
#'
#'
#'
#' @param CG essential graph object
#' @param v1, v2 (layers of x[1] resp x[2])
#' @param w1, w2 (CCs containing x[1] resp x[2])
#'
#' @return EDGEYES which is 1 if directed edge x[1] to x[2] is possible
#' 0 otherwise
#'@export


edgeposs <- function(CG,v,w)
{
  #v[1] and v[2] respective layers of x[1] and x[2]
  #w[1] and w[2] respective CCs of x[1] and x[2]
  if(v[1]<=v[2])
  {
    EDGEYES = 1
  }
if(v[1] >= v[2]+1)
{
  #check if move is possible. In other words, adding
  #the edge does not create a cycle in the DAG of CCs

  vertlist = vector(mode="integer",length = 0L)
  #this will be the accumulation of ancestor vertices
  #of w[1]

  vertlist = sort(unique(c(vertlist,CG$TOTPAR[[w[1]]])))


  for(j in 1:(v[1]-v[2]))
  {
    f <- function(k){1*(length(intersect(CG$CC[[CG$ordlay[[v[1]-j]][k]]],vertlist))>=1)}
    f1 <- sapply(1:length(CG$ordlay[[v[1]-j]]),f)
    g1 = which(f1==1)
    sets = CG$TOTPAR[CG$ordlay[[v[1]-j]][g1]]
    setstot = Reduce(union,sets)
    vertlist = sort(unique(c(setstot,vertlist)))
      }

problemset = sort(intersect(vertlist,CG$CC[[w[2]]]))

if(length(problemset)==0)
{EDGEYES = 1}
if(length(problemset) >=1)
{
   {EDGEYES = 0}
}
}
Out = list()
Out$EDGEYES = EDGEYES
Out$problemset = problemset
return(Out)
}

