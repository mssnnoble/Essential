#' Metropolis sampler for essential graphs with uniform prior
#'
#' This algorithm simply runs a Metropolis Hastings sampler through essential
#' graphs where equal weight is given to each essential graph.
#'
#' @param N is the number of MCMC iterations
#' @param d is the number of vertices
#'
#' @return
#' OUT contains a list of N, each with the following components
#' \itemize{
#' \item OUT[[j]]$OldCG is the input CG from the previous move
#' \item OUT[[j]]$NewCG is the important one - the new CG.
#'   which is the proposal if the proposal is accepted
#'   or the OldCG if the proposal is rejected
#' \item OUT[[j]]$RatioProp is   P(NewCG -> OldCG)/P(OldCG -> NewCG)
#'   which is the ratio of probabilities of proposing old from new to new
#'   from old
#' }
#'
#'@export

SamplerNoDataNoPrior <- function(N,d)
{
  CGinit = essgraph(1,1,0.5,d)

  #we use a random initialisation


  MCOut <- list()
  MCOut[[1]] <- list()
  MCOut[[1]]$CG = CGinit
  MCOut[[1]]$NewCG = CGinit



  for(i in 2:(N+1))
  {
    Out = list()
    CGPRPN <- MCMCmove(MCOut[[i-1]]$NewCG)
    CGOLD = CGPRPN$OldCG
    CGProp = CGPRPN$NewCG
    RatioProp = CGPRPN$Ratio
    eks = CGPRPN$x
    A = min(1,RatioProp)
    if(is.nan(A)==TRUE)
    {A=1}
    print(RatioProp)
    accept = runif(1,0,1)

    Out$OldCG = CGOLD
    Out$RatioProp = RatioProp
    Out$PropCG = CGProp
Out$x = eks
    if(accept <= A)
    {
      Out$move = 1L
      Out$NewCG = CGProp
      }
    if(accept > A)
    {
      Out$move=0L
      Out$NewCG = CGOLD
    }
    MCOut[[i]] = Out
    #save(MCOut, file="mydata.rda")


    print(Out$move)
    print("i=")
    print(i)
  }
  MCOut <- MCOut[2:(N+1)]

  return(MCOut)

}
