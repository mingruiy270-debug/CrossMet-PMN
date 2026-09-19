if(.Platform$OS.type=='windows')invisible(Sys.setlocale('LC_CTYPE','English_United States.utf8'))
args<-commandArgs(TRUE);lib<-normalizePath(args[1],winslash='/',mustWork=TRUE)
.libPaths(c(lib,file.path(R.home(),'library')),include.site=FALSE)
suppressPackageStartupMessages(library(jsonlite));suppressPackageStartupMessages(library(limma))
job<-fromJSON(args[2],simplifyVector=TRUE);cfg<-fromJSON(job$config,simplifyVector=TRUE);root<-dirname(job$config);out<-job$out
specimen<-identical(cfg$cancer,'BRCA')
if(cfg$engine=='oligo'){
 # Avoid re-entrant attachment of oligo through the platform package during :: dispatch.
 suppressPackageStartupMessages(library(oligo))
 suppressPackageStartupMessages(library(cfg$platform_package,character.only=TRUE))
}
source(file.path(dirname(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])),'frozen_model.R'),encoding='UTF-8')
source(file.path(dirname(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])),'model.R'),encoding='UTF-8')
options(stringsAsFactors=FALSE,digits=17)
# Expression fitting is offline; downloads belong exclusively to fetch/install.
invisible(trace('download.file',where=asNamespace('utils'),tracer=quote(stop('network forbidden during expression fit')),print=FALSE))
invisible(trace('url',where=baseenv(),tracer=quote(stop('network URL connection forbidden during expression fit')),print=FALSE))
readtab<-function(p)read.delim(p,check.names=FALSE,colClasses='character',fileEncoding='UTF-8',quote='',na.strings=NULL)
write_tsv<-function(z,name,gz=FALSE){con<-if(gz)gzfile(file.path(out,name),'wt',encoding='UTF-8') else file(file.path(out,name),'wt',encoding='UTF-8');on.exit(close(con));write.table(z,con,sep='\t',quote=FALSE,row.names=FALSE,na='NA')}
note<-function(...){cat(format(Sys.time()),..., '\n');flush.console()}
aa<-readtab(file.path(root,cfg$arrays));a<-aa[aa$include=='True',];mp<-readtab(file.path(root,cfg$mapping));stopifnot(!anyDuplicated(a$gsm),!anyDuplicated(mp$probe_id))
paths<-file.path(job$raw,a$file);stopifnot(all(file.exists(paths)))
note('Validating CEL headers',length(paths))
heads<-lapply(paths,affyio::read.celfile.header)
expected<-switch(cfg$platform,GPL96='HG-U133A',GPL6244='HuGene-1_0-st-v1',GPL570='HG-U133_Plus_2',stop('Unsupported platform'))
types<-vapply(heads,function(h)h$cdfName,character(1));stopifnot(all(types==expected))
note('Reading CEL and fixed RMA',cfg$preprocessing)
if(cfg$engine=='affy'){
 raw<-affy::ReadAffy(filenames=paths,cdfname=if(specimen)'hgu133plus2' else 'hgu133a');es<-affy::rma(raw,verbose=TRUE)
}else{
 raw<-oligo::read.celfiles(paths,pkgname=cfg$platform_package,checkType=TRUE,verbose=TRUE);es<-oligo::rma(raw,target='core',normalize=TRUE,background=TRUE)
}
yprobe<-Biobase::exprs(es);stopifnot(ncol(yprobe)==nrow(a),all(is.finite(yprobe)))
if(specimen && any(duplicated(t(yprobe),MARGIN=1)))stop('Identical full probe profiles require duplicate-specimen review; no automatic removal')
colnames(yprobe)<-a$gsm;rm(raw,es);invisible(gc())
qc<-data.frame(gsm=a$gsm,platform=cfg$platform,CEL_type=types,min=apply(yprobe,2,min),Q25=apply(yprobe,2,quantile,.25),median=apply(yprobe,2,median),Q75=apply(yprobe,2,quantile,.75),max=apply(yprobe,2,max),rule='diagnostic_only_no_automatic_outlier_removal')
write_tsv(qc,'array_quality.tsv')
mm<-mp[match(rownames(yprobe),mp$probe_id),];ok<-!is.na(mm$mapping_status)&mm$mapping_status=='mapped'
coverage<-data.frame(probe_id=rownames(yprobe),candidate_id=ifelse(ok,mm$candidate_id,''),gene=ifelse(ok,mm$gene,''),status=ifelse(ok,'mapped',ifelse(is.na(mm$mapping_status),'not_in_frozen_mapping','ambiguous_or_unmapped')))
write_tsv(coverage,'probe_coverage.tsv')
stopifnot(any(ok));yg<-rowsum(yprobe[ok,,drop=FALSE],mm$candidate_id[ok],reorder=TRUE);ng<-table(mm$candidate_id[ok]);yg<-yg/as.numeric(ng[rownames(yg)])
gene<-setNames(mm$gene[ok],mm$candidate_id[ok]);gene<-gene[!duplicated(names(gene))]
units<-sort(unique(a$analysis_unit_id));y<-sapply(units,function(u)rowMeans(yg[,a$analysis_unit_id==u,drop=FALSE]));rownames(y)<-rownames(yg);colnames(y)<-units
s<-a[match(units,a$analysis_unit_id),];stopifnot(identical(s$analysis_unit_id,colnames(y)))
for(u in units){g<-a[a$analysis_unit_id==u,];stopifnot(length(unique(g$donor_id))==1,length(unique(g$role))==1,length(unique(g$batch))==1)}
samples<-data.frame(sample_id=s$analysis_unit_id,donor_id=s$donor_id,analysis_unit_id=s$analysis_unit_id,role=s$role,tissue=s$tissue,platform=s$platform,treatment=s$treatment,batch=s$batch,replicate_handling='aggregated_upstream',include='True',exclusion_reason='not_applicable')
if(specimen){samples$specimen_id<-s$specimen_id;samples$donor_identity_status<-s$donor_identity_status;samples$replicate_handling<-'one_array_per_declared_specimen'}
write_tsv(samples,'samples.tsv');s$donor<-s$donor_id
finite<-apply(y,1,function(v)all(is.finite(v)));variable<-apply(y,1,function(v)diff(range(v))>0);keep<-finite&variable
universe<-data.frame(source_id=rownames(y),candidate_id=rownames(y),gene=unname(gene[rownames(y)]),mapping_status='mapped');write_tsv(universe,'universe.tsv')
write_tsv(data.frame(candidate_id=rownames(y),finite=finite,nonconstant=variable,fit_included=keep,reason=ifelse(keep,'included',ifelse(!finite,'nonfinite_expression','constant_expression'))),'expression_coverage.tsv')
write_tsv(data.frame(candidate_id=rownames(y),gene=unname(gene[rownames(y)]),y,check.names=FALSE),'expression.tsv.gz',TRUE)
y<-y[keep,,drop=FALSE]
note('Fitting frozen expression model',nrow(y),'genes',ncol(y),'units')
model<-fit_expression_model(y,s,cfg$model,cfg$trend_rule)
write_expression_qc(model,out)
X<-model$X;C<-model$C;rho<-model$rho;fit<-model$ranking;formal<-model$formal;trend<-model$trend;corfit<-model$correlation;meanvar<-model$meanvar;variance_range<-model$variance_range
write_tsv(data.frame(analysis_unit_id=s$analysis_unit_id,X,check.names=FALSE),'design.tsv');write_tsv(data.frame(coefficient=rownames(C),C,check.names=FALSE),'contrasts.tsv')
stats<-list();allformal<-list()
for(j in seq_len(ncol(C))){
 ii<-match(universe$candidate_id,rownames(y));est<-rep(NA_real_,nrow(universe));tt<-est;est[keep]<-fit$coefficients[,j];tt[keep]<-fit$t[,j]
 stats[[j]]<-data.frame(source_id=universe$candidate_id,contrast_id=colnames(C)[j],statistic=tt,estimate=est,estimable=ifelse(keep,'True','False'),reason=ifelse(keep,'estimable','nonfinite_or_constant_expression'))
 if(!specimen){
 se<-formal$SE[,j];df<-formal$df[j];v<-formal$coef[,j];p<-formal$P_two[,j]
 allformal[[j]]<-data.frame(candidate_id=rownames(y),gene=unname(gene[rownames(y)]),contrast_id=colnames(C)[j],estimate=v,SE=se,df=df,CI_lower=v-qt(.975,df)*se,CI_upper=v+qt(.975,df)*se,P_two=p,P_up=formal$P_up[,j],BH=p.adjust(p,'BH'),BY=p.adjust(p,'BY'),correction_family=paste0(cfg$recipe_id,'|',colnames(C)[j],'|all_expression_estimable_N=',nrow(y)),source_locator=paste0('expression_formal.tsv.gz|',colnames(C)[j]),CI_type='pointwise_CR2_Satterthwaite_not_simultaneous',ranking_statistic='moderated_t_not_CR2_t')
 }
}
write_tsv(do.call(rbind,stats),'statistics.tsv.gz',TRUE)
if(!specimen)write_tsv(do.call(rbind,allformal),'expression_formal.tsv.gz',TRUE)
if(cfg$profile=='joint'){
 iut<-lapply(c('Lung','Liver'),function(target){p<-pmax(formal$P_up[,'primary'],formal$P_up[,paste0('lesion_',target)]);data.frame(candidate_id=rownames(y),target=target,P_IUT=p,BH=p.adjust(p,'BH'),BY=p.adjust(p,'BY'),correction_family=paste0(cfg$recipe_id,'|IUT_',target,'|N=',nrow(y)))})
 write_tsv(do.call(rbind,iut),'IUT.tsv.gz',TRUE)
}
saveRDS(model,file.path(out,'model.rds'),compress=FALSE)
diag<-list(status='complete',recipe_id=cfg$recipe_id,preprocessing=cfg$preprocessing,arrays=nrow(a),analysis_units=nrow(s),donors=length(unique(s$donor)),input_genes=nrow(universe),fit_genes=nrow(y),design_rank=qr(X)$rank,design_columns=ncol(X),residual_df=nrow(X)-ncol(X),rho=rho,trend=trend,robust=TRUE,mean_variance_spearman=meanvar,decile_logvariance_range=variance_range,formal_df=as.list(formal$df),model_refitted=TRUE,scientific_role='raw_input_software_demonstration_not_replacement_of_frozen_results')
if(specimen){diag$donors<-NULL;diag$rho<-NULL;diag$formal_df<-NULL;diag$statistical_unit<-'specimen';diag$independence_status<-'unverified';diag$formal_inference_status<-'withheld_unverified_donor_structure';diag$scientific_role<-'specimen_working_model_ranking_only_unknown_dependence_can_affect_ranks'}
write_json(diag,file.path(out,'model_summary.json'),auto_unbox=TRUE,pretty=TRUE)
capture.output(sessionInfo(),file=file.path(out,'R_environment.txt'))
note('R expression fit complete')
