###############################################################
#### This program simulates a discrete-step Markov Chain   ####
#### to approximate the distribution at the N-th step, etc ####
###############################################################


## The function   transita   simulates the state at the next step
## from the current state "char" according to the transition probs "prob=trans[char,]"
transita <- function(char,trans) {             
  sample(colnames(trans),1,prob=trans[char,])    
}


## Function   simula   simulates one sample path of the Markov chain from the intial step (step 0) to N-th step 
## for given initial distribution p0, 1-step transition prob matrix trans, and N (>= 1)         
simula <- function(p0,trans,N) {
  sim <- character(N+1)  # Record all the N+1 states at the initial step and up-to (including) the N-th step
  sim[1] <- sample(colnames(trans),1, prob=p0)  # Simulate the initial state
  for (i in 2:(N+1)) {   # Simulate the states at steps 1, 2, ..., N
    sim[i] <- transita(sim[i-1],trans)
  }
  
  sim
}


## Function   simulaDist   simulates the distribution at N-th step,  
## for given initial distribution p0, 1-step transition prob matrix trans, and N (>= 1),
## by simulating  Repl  sample paths/replications of the Markov Chain up to the N-th step
simulaDist <- function(p0,trans,N, Repl) {
  simState <- character(Repl)  # Record the state at the N-th step over Repl sample paths/replications 
  for (i in 1:Repl) {   # Simulate the i-th sample path from steps 0 until N
    simState[i] <- simula(p0,trans,N)[N+1]
  }
  
  Dist <- as.matrix(table(simState))/Repl
  Dist
}


#example on a 2-state Markov chain
#Notes: work for higher order matrices -- just define an appropriate transition probability matrix   trans
p0 <- c(0.2, 0.8)   # The initial distribution
trans <- matrix(c(0.3,0.7,0.8,0.2),ncol=2,byrow=TRUE)  # 1-step transition prob matrix
colnames(trans) <- c('0','1')  # Lable the states/columns  as "0" and "1"
rownames(trans) <- c('0','1')  # Lable the states/rows  as "0" and "1"
N <- 5

set.seed(5)    #Set the random seed at a given number to get the same results in re-run of the simulation
MCstates <- simula(p0,trans,N) # simulates the states at the initial and until the N-th steps of 1 sample path

#MCstates==0  
plot(0:(length(MCstates)-1), MCstates, xlab="Step", ylab="state", type="b", col="red")  #Plot the sample path 

set.seed(5)
Repl <- 100000
Distribution <- simulaDist(p0,trans,N, Repl) #The distribution at the N-th step based on Repl simulated sample paths
Distribution

ExactDist <- matrix(p0, nrow=1)  
for (i in 1:N) {
  ExactDist <- ExactDist %*% trans
  print(ExactDist)
}
ExactDist   # The exact distribution at the N-th step based on the formula on Page 11 of Section 1.1

