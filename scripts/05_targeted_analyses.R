# Supplementary Figures S2–S5 and within-protocol comparisons.
# The published performance and cost values correspond to Supplementary Tables S4 and S5.
d <- read.csv(file.path(data_dir, 'Targeted_analysis_coding.csv'), stringsAsFactors=FALSE, check.names=FALSE, fileEncoding='UTF-8')
stopifnot(nrow(d)==42, !anyDuplicated(d$citation_key))
task_cols <- c('task_site','task_gene','task_context','task_response','task_cleavage','task_pair_resolution_uncoded')
task_names <- c('Site-level modeling','Gene/transcript interaction','Context-specific inference','Response regression','Cleavage-site prediction','Pair prediction (resolution not coded)')
feature_cols <- c('assay_provenance_explicit','curated_records_explicit','model_specific_explanation','sequence_perturbation','entity_holdout','new_binding_experiment_documented')
family_cols <- c('family_miRAW','family_DeepMirTar','family_miRBench','family_mirMark','family_SG_LSTM','panel_PARCLIP48')
family_names <- c('miRAW family','DeepMirTar family','miRBench family','mirMark family','SG-LSTM family','48-pair PAR-CLIP panel')
stopifnot(all(unlist(d[c(task_cols,feature_cols,family_cols)]) %in% c(0,1)))
stopifnot(all(rowSums(d[task_cols])>=1))
# I. Count studies meeting each evidence criterion within each overlapping task group.
tasks <- as.matrix(d[task_cols]); colnames(tasks) <- task_names
features <- cbind(Assay=d$assay_provenance_explicit,Curated=d$curated_records_explicit,
                  Response=as.integer(d$response_role!='not_established'),
                  Explanation=d$model_specific_explanation,
                  Perturbation=d$sequence_perturbation,Entity=d$entity_holdout,
                  Distinct=as.integer(d$distinct_experimental_source %in% c('reported','positive_only')),
                  New_binding=d$new_binding_experiment_documented)
counts <- t(tasks) %*% features
ns <- colSums(tasks)
proportions <- sweep(counts,1,ns,'/')
# II. Link studies to the benchmarks they introduced, used, or derived.
# Families overlap. The 48-pair panel is part of the DeepMirTar family.
fam <- as.matrix(d[family_cols]); colnames(fam) <- family_names
fn <- colSums(fam)
ix <- which(fam==1,arr.ind=TRUE)
edges <- data.frame(study=d$study[ix[,1]],family=family_names[ix[,2]],citation_key=d$citation_key[ix[,1]])
edges$role <- 'Named family use / derivative'
edges$role[edges$study=='miRAW' & edges$family=='miRAW family'] <- 'Origin study'
edges$role[edges$study=='DeepMirTar' & edges$family=='DeepMirTar family'] <- 'Origin study'
edges$role[edges$study=='SG-LSTM-FRAME' & edges$family=='SG-LSTM family'] <- 'Origin study'
edges$role[edges$family=='48-pair PAR-CLIP panel'] <- 'Named positive-only evaluation panel'
# Include the benchmark note for each study in the exported edge list.
edges$source <- d$benchmark_source[match(edges$citation_key,d$citation_key)]
write.csv(edges,file.path(output_dir, 'Targeted_benchmark_edges_R.csv'),row.names=FALSE,fileEncoding='UTF-8')
# III. Summarize performance under each published protocol.
# TEC-miTarget sensitivity on a labeled test set and the positive-only panel.
a <- data.frame(model=c('miRAW','DeepMirTar','miTAR','GraphTar','TEC-miTarget'),
                sensitivity=c(.9025,.9235,.9274,.9221,.9640),
                positive_only=c(.4063,.5000,.7500,.3472,.8125))
a$delta_pp <- 100*(a$positive_only-a$sensitivity)
# Figure S4A uses F1 scores from misoTar Table 2.
b <- data.frame(model=c('misoTar','TargetScan','Mimosa','TEC-miTarget','DMISO'),
                test20=c(.921,.493,.659,.349,.668),miRAW=c(.817,.437,.793,.400,.596))
b$delta_pp <- 100*(b$miRAW-b$test20)
# Figure S4B uses AU-PRC values from DeepExoMir Table 1.
c <- data.frame(model=c('DeepExoMir v19','DeepExoMir-Lite','TargetScanCnn','miRNA_CNN (Hejret)','InteractionAware','Seed6mer','Seed7mer','Seed6mer + bulge','TargetNet','Seed8mer'),
                Hejret=c(.848,.866,.711,.773,.741,.617,.578,.608,.575,.523),
                Klimentova=c(.868,.871,.745,.739,.664,.656,.623,.593,.533,.524),
                Manakov=c(.848,.853,.774,.711,.692,.675,.626,.611,.572,.536))
c$range_pp <- 100*apply(c[2:4],1,function(z) diff(range(z)))
# miRBind2 Table 3 compares random and pretrained initialization.
transfer <- data.frame(initialization=c('Random starting weights','Pretrained'),Pearson=c(-.02,.30),AP=c(.31,.47),AUROC=c(.47,.60))
# IV. Summarize computational cost within each protocol.
# Figure S5A uses TEC-miTarget Tables 5 and 9 (Tesla V100, DeepMirTar test).
cost <- data.frame(model=a$model,parameters=c(471951,29203396,301413,587137,26691717),training_min=c(17.91,31.90,6.45,12.79,27.66),testing_s=c(2.85,4.94,4.30,7.89,4.01),F1=c(.9025,.9348,.9277,.9223,.9740))
# Figure S5B uses MJnet Table 1 (synthetic long sequences, RTX 3080 Ti).
lat <- data.frame(nt=c(10000,20000,30000),Mimosa=c(3.7222,6.2241,9.0364),MJnet=c(.2988,1.1344,2.4022))
lat$Mimosa_over_MJnet <- lat$Mimosa/lat$MJnet
# Convert the miTDS durations to seconds.
bert_s <- 3600+55*60+25; no_bert_s <- 8*60+46
# Machine-readable counterparts of the published comparisons and task matrix.
write.csv(data.frame(task=task_names, N=ns, counts, check.names=FALSE),
          file.path(output_dir, 'Task_evidence_counts.csv'), row.names=FALSE)
write.csv(data.frame(task=task_names, N=ns, proportions, check.names=FALSE),
          file.path(output_dir, 'Task_evidence_proportions.csv'), row.names=FALSE)
write.csv(data.frame(family=family_names, studies=as.integer(fn)),
          file.path(output_dir, 'Benchmark_family_counts.csv'), row.names=FALSE)
write.csv(a, file.path(output_dir, 'S4_TEC_miTarget_sensitivity.csv'), row.names=FALSE)
write.csv(b, file.path(output_dir, 'S4_misoTar_F1.csv'), row.names=FALSE)
write.csv(c, file.path(output_dir, 'S4_DeepExoMir_AUPRC.csv'), row.names=FALSE)
write.csv(transfer, file.path(output_dir, 'S4_miRBind2_transfer.csv'), row.names=FALSE)
write.csv(cost, file.path(output_dir, 'S5_TEC_miTarget_cost.csv'), row.names=FALSE)
write.csv(lat, file.path(output_dir, 'S5_MJnet_Mimosa_latency.csv'), row.names=FALSE)
out <- capture.output({
 cat('FOUR TARGETED ANALYSES\nDescriptive study-level coding; no quality score or ranking.\n0 means not established, not demonstrated absence.\n\n')
 cat('I. Task x evidence (nonexclusive task groups)\n'); print(cbind(N=ns,counts)); cat('\nWithin-group percentages\n'); print(round(100*proportions,1))
 cat('\nMarginal counts\n'); print(colSums(features)); cat('Site and gene modeling:',sum(d$task_site==1 & d$task_gene==1),'\n')
 cat('Explicit assay and curated records:',sum(d$assay_provenance_explicit==1 & d$curated_records_explicit==1),'\n')
 cat('\nII. Named benchmark family coverage (not identical records)\n'); print(fn)
 cat('miRAW or DeepMirTar:',sum(d$family_miRAW==1 | d$family_DeepMirTar==1),'\n')
 cat('Both families:',sum(d$family_miRAW==1 & d$family_DeepMirTar==1),'\n')
 cat('At least one of five named families:',sum(rowSums(fam[,1:5,drop=FALSE])>0),'\n')
 for(j in seq_along(family_names)) cat(family_names[j],': ',paste(d$study[fam[,j]==1],collapse='; '),'\n',sep='')
 cat('\nIII. Published performance profiles\nS4 A: sensitivity changes (percentage points; positive-only panel)\n'); print(a)
 cat('S4 B: F1 changes (percentage points)\n'); print(b)
 cat('Increases:',sum(b$delta_pp>0),'decreases:',sum(b$delta_pp<0),'median absolute difference:',median(abs(b$delta_pp)),'pp\n')
 cat('S4 C: AU-PRC within-entry ranges (percentage points)\n'); print(c); cat('Median range:',median(c$range_pp),'pp; min/max:',range(c$range_pp),'pp\n')
 cat('S4 D: pretrained minus random starting weights\n'); print(transfer); print(unlist(transfer[2,-1])-unlist(transfer[1,-1]))
 cat('\nIV. Within-protocol computational trade-offs\n'); print(cost)
 t1 <- cost[cost$model=='TEC-miTarget',]; t2 <- cost[cost$model=='miTAR',]
 cat('TEC-miTarget / miTAR parameters:',t1$parameters/t2$parameters,'; training duration:',t1$training_min/t2$training_min,'; F1 difference:',100*(t1$F1-t2$F1),'pp\n')
 cat('Mimosa / MJnet training duration:',81/26,'; single-segment duration:',9.903/1.55,'\n'); print(lat)
 cat('miTDS BERT / no-BERT duration:',bert_s/no_bert_s,'\n')
 cat('DeepExoMir v19 embedding stage 8 h + classifier 14 h = approx. 22 h; embedding share:',100*8/22,'%; raw/PCA storage:',151/31,'\n')
 cat('DeepExoMir reported cached inference: approx. 4600 pairs/s; reported application-specific 117875/485 =',117875/485,'pairs/s. Different pipeline scopes; do not interpret as a controlled speed ratio.\n')
})
writeLines(out,file.path(output_dir, 'Targeted_four_analyses_results_R.txt')); cat(paste(out,collapse='\n'),'\n')

# Supplementary Figures S2–S5.
make_targeted_figures <- function(format = c("pdf", "tiff"), dpi = 600) {
  format <- match.arg(format)
  open_figure <- function(name, width, height) {
    if (format == "pdf") {
      grDevices::pdf(file.path(output_dir, paste0(name, ".pdf")), width=width, height=height, useDingbats=FALSE)
    } else {
      grDevices::tiff(file.path(output_dir, paste0(name, ".tiff")), width=width, height=height, units="in", res=dpi, compression="lzw", bg="white")
    }
  }
  col <- '#387F94'; ink <- '#233640'
  open_figure('Targeted_task_evidence',width=7.08,height=3.9)
  par(mar=c(1.2,0.4,1.6,0.4),family='sans',cex=.85)
  use <- c(1,2,3,4,6,7); heads <- c('Assay\nprovenance','Curated\nrecords','Expression\nresponse','Model\nexplanation','Entity\nholdout','Distinct\nsource')
  plot.new(); plot.window(xlim=c(0,8.25),ylim=c(.4,7.15))
  for(j in seq_along(use)) text(2.55+(j-1)*.94,6.9,heads[j],cex=.84,font=2,col=ink)
  for(i in seq_len(nrow(counts))) {
    y <- 6.3-i+.45
    text(1.99,y,paste0(task_names[i],'\n(n = ',ns[i],')'),adj=1,cex=.79,col=ink)
    for(j in seq_along(use)) {
      x <- 2.55+(j-1)*.94; p <- proportions[i,use[j]]
      rect(x-.43,y-.41,x+.43,y+.41,border=NA,col='#F2F5F6')
      if(is.finite(p) && p>0) symbols(x,y,circles=.31*sqrt(p),inches=FALSE,add=TRUE,bg=adjustcolor(col,.40),fg=NA)
      text(x,y,if(ns[i]==0) 'NA' else paste0(counts[i,use[j]],'/',ns[i]),cex=.90,col=ink)
    }
  }
  mtext('Circle area: within-group proportion; 0 = not established; NA = empty group. Task groups overlap.',side=1,line=.05,cex=.70)
  dev.off()
  # Figure S2 includes studies linked to at least one of the five benchmark families.
  open_figure('Targeted_benchmark_network',width=7.08,height=5.0)
  par(mar=c(1.7,.35,2.0,.35),family='sans')
  active <- which(rowSums(fam[,1:5,drop=FALSE])>0)
  # Group studies with the same family memberships.
  pat <- apply(fam[active,1:5,drop=FALSE],1,paste,collapse='')
  active <- active[order(pat,decreasing=TRUE)]
  yy <- seq(.94,.05,length.out=length(active)); fy <- seq(.89,.10,length.out=ncol(fam))
  pal <- c('#357F95','#806D9E','#5B9D8B','#A58B55','#7A94A6','#A76F84')
  plot.new(); plot.window(xlim=c(0,1),ylim=c(0,1))
  for(i in seq_along(active)) for(j in which(fam[active[i],]==1)) segments(.36,yy[i],.69,fy[j],col=adjustcolor(pal[j],.45),lwd=1.15,lty=if(j==6)2 else 1)
  points(rep(.36,length(active)),yy,pch=16,cex=.60,col=ink)
  text(.345,yy,d$study[active],adj=1,cex=.69,col=ink)
  points(rep(.69,ncol(fam)),fy,pch=16,cex=.9+sqrt(fn)*.20,col=pal)
  text(.714,fy,paste0(family_names,'\n(n = ',fn,')'),adj=0,cex=.75,col=ink)
  title('Named benchmark lineages in the reviewed studies',cex.main=.93,col.main=ink)
  mtext('Edges denote named family use or derivation; dashed edges denote the shared positive-only panel.',side=1,line=.35,cex=.62)
  dev.off()
  # Figure S4 presents F1 and AU-PRC on separate scales.
  open_figure('Targeted_performance_profiles',width=7.08,height=3.55)
  par(mfrow=c(1,2),mar=c(4.2,7.1,2.6,.9),family='sans',cex=.78)
  y <- rev(seq_len(nrow(b)))
  plot(b$test20,y,xlim=c(.3,1),ylim=c(.5,5.5),xlab='F1',ylab='',yaxt='n',pch=16,col=col,main='A  misoTar: two test sets')
  axis(2,at=y,labels=b$model,las=1,tick=FALSE,cex.axis=.85)
  segments(b$test20,y,b$miRAW,y,col='#9BAAB2',lwd=1.6); points(b$test20,y,pch=16,col=col); points(b$miRAW,y,pch=17,col='#886EA5')
  legend('bottomleft',legend=c('20% test','miRAW test'),pch=c(16,17),col=c(col,'#886EA5'),bty='n',cex=.83)
  y <- rev(seq_len(nrow(c)))
  plot(c$Hejret,y,xlim=c(.48,.90),ylim=c(.5,10.5),xlab='AU-PRC',ylab='',yaxt='n',pch=16,col=col,main='B  DeepExoMir: miRBench')
  axis(2,at=y,labels=c$model,las=1,tick=FALSE,cex.axis=.79)
  segments(apply(c[2:4],1,min),y,apply(c[2:4],1,max),y,col='#9BAAB2',lwd=1.1)
  points(c$Hejret,y,pch=16,col=col); points(c$Klimentova,y,pch=17,col='#886EA5'); points(c$Manakov,y,pch=15,col='#609B8A')
  legend('bottomright',legend=c('Hejret','Klimentova','Manakov'),pch=c(16,17,15),col=c(col,'#886EA5','#609B8A'),bty='n',cex=.75)
  dev.off()
  # Figure S5 shows model size and inference time under separate protocols.
  open_figure('Targeted_cost_profiles',width=7.08,height=3.6)
  par(mfrow=c(1,2),mar=c(4.2,4.1,2.6,1.2),family='sans',cex=.82)
  plot(cost$parameters/1e6,100*cost$F1,log='x',xlim=c(.23,65),ylim=c(89,99),xlab='Parameters (millions; log scale)',ylab='F1 (%)',pch=16,col=col,cex=1.3,main='A  TEC-miTarget protocol')
  text(cost$parameters/1e6,100*cost$F1,labels=cost$model,pos=c(4,2,3,4,2),cex=.76,offset=.5,col=ink)
  plot(lat$nt/1000,lat$Mimosa,type='b',pch=16,col=col,ylim=c(0,10),xlab='Sequence length (thousand nt)',ylab='Inference time (s)',main='B  MJnet/Mimosa protocol')
  lines(lat$nt/1000,lat$MJnet,type='b',pch=17,col='#886EA5'); legend('topleft',legend=c('Mimosa','MJnet'),pch=c(16,17),lty=1,col=c(col,'#886EA5'),bty='n',cex=.75)
  dev.off()
}
make_targeted_figures("pdf")
make_targeted_figures("tiff", dpi=600)
