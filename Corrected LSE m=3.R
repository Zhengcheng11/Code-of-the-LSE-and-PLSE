
#------------corrected bias finding--------------------
rm(list=ls())
library(pbapply)

tk=1;n=20;m=3;B=1000;N=100;

#function definition
pro.fun=function(bar){
  l_k=bar[1];l_lam=bar[2]
  w=0
  for(q in 1:length(TT)){
    tq=TT[q]
    w=w+(pweibull(tq,exp(l_k),exp((l_lam)))-((2*cumsum(sn)[q]+1)/(2*(n+1))))^2
  }
  w
}

lse.f=function(TT,n,data,L){
  t1=TT[1];t2=TT[2];t3=TT[3]
  par=log(c(tk+runif(1,0,1),tlambda+runif(1,0,1)))
  
  n1=length(data[data<=t1])
  n2=length(data[data<=t2])-n1
  n3=length(data[data<=t3])-n1-n2
  sn=c(n1,n2,n3)
  
  P=(2*cumsum(sn)+1)/(2*(n+1))
  Y=log(-log(1-P))
  
  #------Step 1: get the value of lse.k and lse.lambda---------
  s1=m*sum(log(TT[1:m])*Y[1:m])-sum(log(TT[1:m]))*sum(Y[1:m])
  s2=m*sum(log(TT[1:m])^2)-(sum(log(TT[1:m])))^2
  khat=s1/s2
  lse.k=khat
  lse.lam=exp(-(sum(Y[1:m])-khat*sum(log(TT[1:m])))/(khat*m))
  lse.cl=1-L/(lse.lam)^(lse.k)
  
  return(c(lse.k,lse.lam,lse.cl))
}

#correction function: input the censored vector time:TT,B,n,tk,tlambda,
#get the corrected values of k,lambda and cl 
cor.f=function(TT,data,m,n,B,L){
  
  #-------Step 1:get the estimation of k and lambda------
  else.klam=lse.f(TT,n,data,L)
  else.k=else.klam[1]
  else.lam=else.klam[2]
  
  #--------Step 2--5:generate B*n samples for each k and lambda----------
  M.sample=matrix(rweibull(n*B,else.k,else.lam),B,n)
  SM.sample=t(apply(M.sample,1,sort))
  clse.klam=apply(SM.sample,1,function(x) lse.f(TT,n,x,L))
  clse.k=clse.klam[1,]
  clse.lambda=clse.klam[2,]
  
  #--------Step 6:calculate the estimation value------------
  
  cor.k=2*else.k-mean(clse.k)
  cor.lam=2*else.lam-mean(clse.lambda)
  cor.CL=ifelse(cor.lam>0,1-L/(cor.lam)^(cor.k),-2)
  
  return(list("cor.k"=cor.k,"cor.lam"=cor.lam,"cor.CL"=cor.CL))
  
}


tlambda=1;L=0.05;tcl=1-L/tlambda^tk
T1=c(0.2,0.7,1.2);T2=c(0.4,0.9,1.4);T3=c(0.2,1.0,1.8);
T4=c(0.2,0.7,1.5);T5=c(0.2,1.0,1.5);
MT=rbind(T1,T2,T3,T4,T5)
tcor.k=tcor.lam=tcor.CL=list()

for(i in 1:dim(MT)[1]){
  
  TT=MT[i,]
  
  TM.data=matrix(rweibull(1.2*n*N,tk,tlambda),1.2*N,n)
  STM.data=t(apply(TM.data,1,sort))
  F.value=pbapply(STM.data,1,function(x) cor.f(TT,x,m,n,B,L))
  
  tcor.k[i]=list(sapply(F.value, getElement, "cor.k"))
  tcor.lam[i]=list(sapply(F.value, getElement, "cor.lam"))
  tcor.CL[i]=list(sapply(F.value, getElement, "cor.CL"))
  
}

tf.corlam=lapply(tcor.lam,function(x)  x[x > 0]);f.corlam=lapply(tf.corlam,function(x) x[1:N])
site=lapply(tcor.lam,function(x)  which(x>0))

f.cork=list()
f.cork[1]=tcor.k[unlist(site[1])];f.cork[2]=tcor.k[unlist(site[2])];
f.cork[3]=tcor.k[unlist(site[3])];f.cork[4]=tcor.k[unlist(site[4])];
f.cork[5]=tcor.k[unlist(site[5])];

tftcor.CL=lapply(tcor.CL,function(x)  x[x>0]);ftcor.CL=lapply(tftcor.CL,function(x) x[1:N])

Ab.k=abs(round(unlist(lapply(f.cork,mean))-1,2))
MSE.k=round(unlist(lapply(f.cork,function(x) mean(unlist(x)-tlambda)^2)),2)

Ab.lam=abs(round(unlist(lapply(f.corlam,mean))-1,2))
MSE.lam=round(unlist(lapply(f.corlam,function(x) mean(unlist(x)-tlambda)^2)),2)

hundard.Ab.CL=abs(round(unlist(lapply(ftcor.CL,mean))-1,2))
hundard.MSE.CL=round(unlist(lapply(ftcor.CL,function(x) mean(unlist(x)-tlambda)^2)),2)

F.R=matrix(NA,5,6)
F.R[,1]=Ab.k;F.R[,2]=MSE.k;F.R[,3]=Ab.lam;F.R[,4]=MSE.lam;F.R[,5]=hundard.Ab.CL;F.R[,6]=hundard.MSE.CL
rownames(F.R)=c("Case 1","Case 2","Case 3","Case 4","Case 5")
colnames(F.R)=c("k.Ab","k.MSE","lam.Ab","lam.MSE","CL.Ab","CL.MSE")
F.R
#write.csv(F.R,file="E:/R/R data/Paper 1/m=5 n=20 k=1.csv")

