if(TRUE){

###########################
# Fit INAR(1) #
###########################
InarFit1<- function(NtMQC,VI,niter=550,eps=1e-012){
  N=length(NtMQC)
  t=seq(1,N)
  sintMQC1=sin(2*pi*t/52.25)
  
  it=2
  N=length(NtMQC)
  t=seq(1,N)
  Xexp=cbind(sintMQC1=sin(2*pi*t/52.25))  #cuidado!
  
  
  #V. Explicativas
  xbInar=cbind(iNtMQCercepto=rep(1,length(t)),Xexp)
  betaI=VI	  # Especificar V.I. das v. Explicativas
  istop=0; ic=0
  
  lambda=exp(xbInar%*%(betaI[1:2]))
  
  #plot.ts(NtMQC)
  #lines(lambda,col="red")
  ct=NULL
  for(j in 2:N){  ct[j]=((1-betaI[3])*betaI[3])*NtMQC[(j-1)]+lambda[j] }
  ct=1/ct
  #plot.ts(NtMQC)  
  #lines(ct,col="red")
  istop=0; ic=0
  while(istop==0){
    ic=ic+1
    lambda=exp(xbInar%*%(betaI[1:2]))
    
    et=NULL
    for(j in 2:N){
      et[j]=NtMQC[j]-
        betaI[3]*NtMQC[(j-1)]- 
        lambda[j]
    }
    
    
    X=matrix(0,3,(N))
    for( i in 2:N){
      X[1,i]=-1*lambda[(i)]
      X[2,i]=-1*sintMQC1[(i)]*lambda[(i)]
      X[3,i]= -1*NtMQC[(i-1)]
      X[,i]=X[,i]*et[i]*ct[i]
    }
    
    
    X1=matrix(0,3,1)
    X1[1]=sum(1*X[1,])
    X1[2]=sum(1*X[2,])
    X1[3]=sum(1*X[3,])
    
    
    
    Y=matrix(0,3,3)
    X=matrix(0,3,(N))
    for( i in 2:(N)){
      X[1,i]=-1*lambda[(i)]
      X[2,i]=-1*xbInar[(i),2]*lambda[(i)]
      X[3,i]= -1*NtMQC[(i-1)]
      Y=(ct[i]*X[,i])%*%t(X[,i])+Y
    }
    
    
    betaF=(-1*solve(Y)%*%X1)+betaI;betaF
    check=sqrt(sum((betaF-betaI)^2));check
    if(check<eps){istop=1}
    betaI=betaF;betaI}
  
  betaI
}
} # Fit INAR (1) Method WCLS

if(TRUE){
  require(doParallel)
  require(doRNG)
  
  ncores <- detectCores()
  cl <- makeCluster(ncores)
  registerDoParallel(cl)
  ncores
  getDoParWorkers()
  # stopCluster(cl)
  #
  
  
  cls1_fas=function(beta,x,xb,l1,ii){
    dataN=data.frame(pq=dbinom(l1, x[ii-1], exp(beta[ncol(xb)+1])/(1+exp(beta[ncol(xb)+1])), log = FALSE)* dpois((x[ii]-l1) ,exp((xb%*%cbind(beta[1:ncol(xb)]))[ii])),ii)
    -sum(log(cbind(tapply(dataN$pq,dataN$ii,sum))))
  }
  
  
  f1=function(seti){
    N=260;t=seq(1,N);sint=sin(2*pi*t/52.25)
    beta0=log(15);beta_1=0.20;alpha1=0.294;mu0=exp(beta0+beta_1*sint)
    set.seed(seti)
    lambda=rpois(n=N,mu0)
    Nt=NULL;Nt[1]=round(mu0[1]/(1-(alpha1)))
    for(it in 2:N){
      Nt[it]=rbinom(n=1, size=Nt[it-1], prob=alpha1)+lambda[it]
    }
    x=Nt; N=length(x); i1=seq(2,N)
    l1=unlist(c(sapply(i1,function(i1) seq(0,min(x[i1-1],x[i1])))))
    ii=unlist(c(sapply(i1,function(i1) rep(i1,length(seq(0,min(x[i1-1],x[i1])))))))
    
    fitglm=glm(Nt~sint,family="poisson")
    acffit1=pacf(residuals(fitglm),plot=FALSE);acffit=(acffit1$acf[1])
    betaInar=c(log(acffit1$acf[1]*mean(Nt)),fitglm$coefficients[2],log(acffit[1]/(1-acffit[1])))
    
    xbInar=cbind(intercepto=rep(1,length(t)),sint)
    xb=xbInar;beta=betaInar  
    fit.model=optim(beta, cls1_fas,x=Nt,xb=xbInar,l1=l1,ii=ii,control = list(maxit=200000))
    est=c(fit.model$par[1],fit.model$par[2],exp(fit.model$par[3])/ (1+exp(fit.model$par[3])))
    est
  }
  
}# Fit INAR (1) Method CML