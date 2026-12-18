if(.Platform$OS.type=='windows'){
 invisible(Sys.setlocale('LC_CTYPE','English_United States.utf8'))
 if(!nzchar(Sys.getenv('PROCESSOR_ARCHITECTURE'))) {
  if(R.version$arch!='x86_64')stop('Native Windows architecture environment is missing; provide it from the OS before installation')
  Sys.setenv(PROCESSOR_ARCHITECTURE='AMD64')
 }
}
args <- commandArgs(TRUE)
root <- normalizePath(args[1], winslash='/', mustWork=TRUE)
lib <- file.path(root,'.Rlibrary');dir.create(lib,showWarnings=FALSE)
.libPaths(c(lib,file.path(R.home(),'library')),include.site=FALSE)
options(repos=c(CRAN='https://cloud.r-project.org'),timeout=900,Ncpus=2,download.file.method='libcurl')
stopifnot(getRversion()>='4.5.0',getRversion()<'4.6.0')
if(!requireNamespace('BiocManager',quietly=TRUE))install.packages('BiocManager',lib=lib)
options(repos=BiocManager::repositories(version='3.22'))
pkgs<-c('jsonlite','limma','statmod','Matrix','clubSandwich','affy','affyio','AnnotationDbi','oligo','edgeR','hgu133acdf','hgu133plus2cdf','pd.hugene.1.0.st.v1')
for(p in pkgs){
 if(!requireNamespace(p,quietly=TRUE))BiocManager::install(p,lib=lib,version='3.22',ask=FALSE,update=FALSE,dependencies=if(p %in% c('hgu133acdf','hgu133plus2cdf','pd.hugene.1.0.st.v1'))FALSE else NA,type=if(.Platform$OS.type=='windows' && !p %in% c('hgu133acdf','hgu133plus2cdf','pd.hugene.1.0.st.v1'))'binary' else 'source')
 if(!requireNamespace(p,quietly=TRUE))stop(paste('Missing',p))
 cat('AVAILABLE',p,as.character(packageVersion(p)),'\n');flush.console()
}
z<-installed.packages(lib.loc=.libPaths());private<-normalizePath(z[,'LibPath'],winslash='/')==normalizePath(lib,winslash='/');write.table(data.frame(package=z[,'Package'],version=z[,'Version'],library=ifelse(private,'isolated_raw_R_library','R_base_recommended')),file.path(root,'R依赖版本.tsv'),sep='\t',row.names=FALSE,quote=FALSE,fileEncoding='UTF-8')
cat('R dependencies ready\n')
