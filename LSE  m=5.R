#m=10
rm(list=ls())

library(pbapply)

tk=1;n=20;N=100;fm=5   #N=10000
tlambda=1;L=0.05;tcl=1-L/tlambda^tk;B=1000;


T1=c(0.2,0.5,0.8,1.1,1.4); T2=c(0.4,0.7,1.0,1.3,1.6);
T3=c(0.2,0.6,1.0,1.4,1.8);T4=c(0.2,0.4,0.7,1.1,1.6)
T5=c(0.2,0.5,1.0,1.5,1.8);
MT=rbind(T1,T2,T3,T4,T5)
par=log(c(tk+runif(1,0,10),tlambda+runif(1,0,10)))

LSE.f=function(fTT,n,data,L){
  t1=fTT[1];t2=fTT[2];t3=fTT[3];t4=fTT[4];t5=fTT[5]
  fm=length(fTT)
 
  n1=length(data[data<=t1])
  n2=length(data[data<=t2])-n1
  n3=length(data[data<=t3])-n1-n2
  n4=length(data[data<=t4])-n1-n2-n3
  n5=length(data[data<=t5])-n1-n2-n3-n4
   
  fsn=c(n1,n2,n3,n4,n5)
  fP=(2*cumsum(fsn)+1)/(2*(n+1));fY=log(-log(1-fP))
  
  fs1=fm*sum(log(fTT[1:fm])*fY[1:fm])-sum(log(fTT[1:fm]))*sum(fY[1:fm])
  fs2=fm*sum(log(fTT[1:fm])^2)-(sum(log(fTT[1:fm])))^2
  fkhat=fs1/fs2
  felse.k=fkhat
  felse.lam=exp(-(sum(fY[1:fm])-fkhat*sum(log(fTT[1:fm])))/(fkhat*fm))
  felse.cl=1-L/(felse.lam)^(felse.k)
  
  return(list("lse.k"=felse.k,"lse.lam"=felse.lam,"lse.cl"=felse.cl))
}


LSE.corf=function(fTT,data,n,B,L){
  
  #-------Step 1:get the estimation of k and lambda------
  else.klam=LSE.f(fTT,n,data,L)
  else.k=else.klam$lse.k
  else.lam=else.klam$lse.lam
  else.cl=else.klam$lse.cl
  
  #--------Step 2--5:generate B*n samples for each k and lambda----------
  M.sample=matrix(rweibull(n*B,else.k,else.lam),B,n)
  SM.sample=t(apply(M.sample,1,sort))
  clse.klam=apply(SM.sample,1,function(x) LSE.f(fTT,n,x,L))
  
  clse.k=sapply(clse.klam, getElement, "lse.k")
  clse.lambda=sapply(clse.klam, getElement, "lse.lam")
  clse.CL=sapply(clse.klam, getElement, "lse.cl")
  
  
  #--------Step 6:calculate the estimation value------------
  
  cor.k=2*else.k-mean(clse.k)
  cor.lam=2*else.lam-mean(clse.lambda)
  cor.CL=2*else.cl-mean(clse.CL)
  
  return(list("cor.k"=cor.k,"cor.lam"=cor.lam,"cor.CL"=cor.CL))
  
}


else.cl=else.k=else.lam=matrix(NA,dim(MT)[1],N) 
LSE.tcor.k=LSE.tcor.lam=LSE.tcor.CL=list()
LSE.k=LSE.lam=LSE.cl=list()

for(i in 1:dim(MT)[1]){
  fTT=MT[i,];fm=length(fTT)
  t1=fTT[1];t2=fTT[2];t3=fTT[3];t4=fTT[4];t5=fTT[5]
 
  par=log(c(tk+runif(1,0,1),tlambda+runif(1,0,1)))
  TM.data=matrix(rweibull(n*N,tk,tlambda),N,n)
  STM.data=t(apply(TM.data,1,sort))
  
  #----------------LSE--------------------------
  e.LSE=pbapply(STM.data,1,function(x) LSE.f(fTT,n,x,L))
  LSE.k[i]=list(sapply(e.LSE, getElement, "lse.k"))
  LSE.lam[i]=list(sapply(e.LSE, getElement, "lse.lam"))
  LSE.cl[i]=list(sapply(e.LSE, getElement, "lse.cl"))
  
  
  
  
  #-------------Bootstrap-----------------
  LSE.value=pbapply(STM.data,1,function(x) LSE.corf(fTT,x,n,B,L))
  
   
  LSE.tcor.k[i]=list(sapply(LSE.value, getElement, "cor.k"))
  LSE.tcor.lam[i]=list(sapply(LSE.value, getElement, "cor.lam"))
  LSE.tcor.CL[i]=list(sapply(LSE.value, getElement, "cor.CL"))
  
  print(i)
}

#Bootstrap


#LSE
lseAb.k=abs(round(unlist(lapply(LSE.k,mean))-tk,2))
lseMSE.k=round(unlist(lapply(LSE.k,function(x) mean(unlist(x)-tk)^2)),2)

lseAb.lam=abs(round(unlist(lapply(LSE.lam,mean))-tlambda,2))
lseMSE.lam=round(unlist(lapply(LSE.lam,function(x) mean(unlist(x)-tlambda)^2)),2)

lseh.Ab.CL=100*abs(round(unlist(lapply(LSE.cl,mean))-tcl,4))
lseh.MSE.CL=10000*round(unlist(lapply(LSE.cl,function(x) mean(unlist(x)-tcl)^2)),6)

LSE.R=matrix(NA,5,6)
LSE.R[,1]=lseAb.k;LSE.R[,2]=lseMSE.k;LSE.R[,3]=lseAb.lam;LSE.R[,4]=lseMSE.lam;LSE.R[,5]=lseh.Ab.CL;LSE.R[,6]=lseh.MSE.CL
rownames(LSE.R)=c("Case 11","Case 12","Case 13","Case 14","Case 15")
colnames(LSE.R)=c("LSEk.Ab","LSEk.MSE","LSElam.Ab","LSElam.MSE","LSECL.Ab","LSECL.MSE")

LSE.R



