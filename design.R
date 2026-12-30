# First-order terms and separation probabilities for the simulation settings.
ordered_prob <- function(p) {
  increasing <- function(p) sum(c(1,cumprod(1-p))*c(rev(cumprod(rev(p))),1))
  c(up=increasing(p),down=increasing(1-p),constant=prod(p)+prod(1-p))
}
design_results <- function() {
  out <- list()
  for (link in c("probit","cloglog")) for (setting in 1:2) for (n in c(25,50,100,200)) {
    X <- protocol_design(n)
    beta <- protocol_truth[[setting]]
    fit <- first_order_bias(X, beta, link)
    p <- fit$prob
    a <- ordered_prob(p[X[,3]==0])
    b <- ordered_prob(p[X[,3]==1])
    complete <- a[1]*b[1]+a[2]*b[2]-a[3]*b[3]
    quasi <- a[3]*(1-b[1]-b[2]+b[3])+b[3]*(1-a[1]-a[2]+a[3])
    R <- rbind(c(1,0,0),c(1,0,1))
    z <- make_link(link)$base(drop(R %*% beta))
    L <- diff(exp(z$lg)*drop(R %*% fit$b_E))
    K <- diff(exp(z$lg)*z$d1*rowSums((R %*% fit$i_inv)*R))/2
    B <- n*fit$b_E
    out[[length(out)+1L]] <- data.frame(link=link,scenario=setting,n=n,complete=complete,
      quasi=quasi,nB0=B[1],nB1=B[2],nB2=B[3],K=100*K,L=100*L,
      E_prob=100*(K+L),O_prob=100*(K+2*L),row.names=NULL)
  }
  write.csv(do.call(rbind,out),"results/design.csv",row.names=FALSE)
}
