# Scientific functions migrated from audited v1.21; no archived generator execution.

# Algebraically identical complete-data/no-weight path to limma duplicateCorrelation
# and statmod mixedModel2Fit. Share design-only QR/SVD across genes.
# Gene-wise gamma REML iterations, tolerance/maxit, clipping and Fisher trim unchanged.
fast_duplicate_correlation<-function(y,design,block){
 stopifnot(!anyNA(block),length(block)==ncol(y),all(is.finite(y)),ncol(y)==nrow(design),qr(design)$rank==ncol(design))
 A<-factor(block);Z<-model.matrix(~0+A);n<-nrow(design);nz<-ncol(Z);r<-ncol(design);mq<-n-r
 if(max(table(A))==1)return(list(consensus.correlation=0,atanh.correlations=rep(0,nrow(y))))
 stopifnot(mq>2,nlevels(A)>1,nlevels(A)<n-1)
 f<-lm.fit(design,cbind(Z,t(y)));effect<-f$effects[(r+1):n,,drop=FALSE]
 if(max(abs(effect[,seq_len(nz),drop=FALSE]))<1e-8)stop("Block already fully encoded by design; use explicit fixed-effect model instead")
 sv<-La.svd(effect[,seq_len(nz),drop=FALSE],nu=mq,nv=0)
 d<-rep(0,mq);d[seq_along(sv$d)]<-sv$d^2;dx<-cbind(Residual=1,Block=d)
 dy<-crossprod(sv$u,effect[,nz+seq_len(nrow(y)),drop=FALSE])^2
 first<-lm.fit(dx,dy);cf<-first$coefficients
 dofit<-mq>2 && sum(abs(d)>1e-15)>1 && var(d)>1e-15
 gammafit<-get("glmgam.fit",asNamespace("statmod"))
 rho<-rep(NA_real_,nrow(y))
 for(i in seq_len(nrow(y))){
  v<-cf[,i]
  if(dofit){
   start<-if(all(first$fitted.values[,i]>=0))v else c(Residual=mean(dy[,i]),Block=0)
   v<-tryCatch(suppressWarnings(gammafit(dx,dy[,i],coef.start=start,tol=1e-6,maxit=20,trace=FALSE)$coefficients),error=function(e)c(NA,NA))
  }
  if(!is.na(v[1]))rho[i]<-v[2]/sum(v)
 }
 lo<-1/(1-max(table(block)))+.01;rho<-pmax(lo,pmin(.99,rho));ar<-atanh(rho)
 list(consensus.correlation=tanh(mean(ar,trim=.15,na.rm=TRUE)),atanh.correlations=ar)
}


# Cluster-robust CR2 in whitened GLS coordinates, with design-based Satterthwaite df.
make_CR2<-function(s,X,Ct,rho){
 blocks<-split(seq_len(nrow(X)),s$donor);n<-nrow(X);p<-ncol(X)
 W<-diag(n)
 for(ix in blocks){
  k<-length(ix);a<-1/sqrt(1-rho);b<-(1/sqrt(1+(k-1)*rho)-a)/k
  W[ix,ix]<-diag(a,k)+matrix(b,k,k)
 }
 Xw<-W%*%X;cov<-solve(crossprod(Xw));H<-Xw%*%cov%*%t(Xw);R<-diag(n)-H
 adj<-lapply(blocks,function(ix){z<-eigen(diag(length(ix))-H[ix,ix,drop=FALSE],symmetric=TRUE);stopifnot(min(z$values)>1e-10);z$vectors%*%diag(1/sqrt(z$values),length(ix))%*%t(z$vectors)})
 terms<-list();sparse_terms<-list();dfs<-numeric(ncol(Ct))
 for(j in seq_len(ncol(Ct))){
  ag<-Map(function(ix,A)as.vector(A%*%Xw[ix,,drop=FALSE]%*%cov%*%Ct[,j]),blocks,adj)
  T<-matrix(0,n,length(blocks));for(g in seq_along(blocks))T[blocks[[g]],g]<-ag[[g]]
  P<-R%*%T;Q<-crossprod(P);dfs[j]<-sum(P^2)^2/sum(Q^2)
  terms[[j]]<-ag
  sparse_terms[[j]]<-Matrix::Matrix(T,sparse=TRUE)
 }
 names(dfs)<-colnames(Ct)
 list(W=W,sparseW=Matrix::Matrix(W,sparse=TRUE),X=X,Ct=Ct,coefmap=t(W)%*%Xw%*%cov,blocks=blocks,terms=terms,sparse_terms=sparse_terms,df=dfs,rho=rho)
}
fit_CR2<-function(y,ctx){
 cf<-y%*%ctx$coefmap;res<-y-cf%*%t(ctx$X);rw<-as.matrix(res%*%ctx$sparseW)
 estimates<-cf%*%ctx$Ct;SE<-matrix(NA_real_,nrow(y),ncol(ctx$Ct),dimnames=dimnames(estimates))
 for(j in seq_len(ncol(ctx$Ct))){
  u<-as.matrix(rw%*%ctx$sparse_terms[[j]]);var<-rowSums(u^2)
  SE[,j]<-sqrt(var)
 }
 stopifnot(all(is.finite(SE)),all(SE>0))
 t<-estimates/SE
 pu<-sapply(seq_len(ncol(t)),function(j)pt(t[,j],ctx$df[j],lower.tail=FALSE))
 p2<-sapply(seq_len(ncol(t)),function(j)2*pt(-abs(t[,j]),ctx$df[j]))
 list(coef=estimates,SE=SE,t=t,P_up=pu,P_two=p2,df=ctx$df)
}
