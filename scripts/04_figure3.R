# Figure 3. Cross-axis associations, response evidence, and joint profiles.
library(grid)

make_figure3 <- function(data_dir, output_dir, width_mm = 180, height_mm = 125) {
  coding_path <- file.path(data_dir, 'CrossAxis_coding.csv')
  d <- read.csv(coding_path, stringsAsFactors=FALSE)
  stopifnot(nrow(d)==42L, !anyDuplicated(d$study))
  benchmark_path <- file.path(data_dir, 'Figure2_data.csv')
  appraisal_path <- file.path(data_dir, 'Claim_specific_appraisal.csv')
  flags <- c('model_specific_explanation','sequence_perturbation','known_interaction_graph','entity_holdout')
  stopifnot(all(vapply(d[flags],function(x) all(x %in% c(0,1)),logical(1))))
  for (v in flags) d[[v]] <- as.logical(d[[v]])
  if (file.exists(benchmark_path)) {
    b <- read.csv(benchmark_path, stringsAsFactors=FALSE)
    stopifnot(nrow(b)==42L, !anyDuplicated(b$study), setequal(d$study,b$study))
    b <- b[match(d$study,b$study),,drop=FALSE]
    stopifnot(all(d$entity_holdout == (b$unseen_mirna_family=='reported' | b$unseen_target=='reported')),
              all(d$distinct_experimental_source == b$distinct_experimental_source))
  } else {
    message('Figure2_data.csv not found; using the existing benchmark flags in CrossAxis_coding (cross-check skipped).')
  }
  roles <- c('continuous_response_regression','response_informed_training_and_evaluation','evaluation_only','not_established')
  stopifnot(all(d$response_role %in% roles))
  d$response <- d$response_role != 'not_established'
  d$distinct_source <- d$distinct_experimental_source %in% c('reported','positive_only')
  # Supplementary Table S1 identifies the two isomiR-aware models.
  iso <- c('DMISO','misoTar')
  if (file.exists(appraisal_path)) {
    a <- read.csv(appraisal_path, stringsAsFactors=FALSE)
    iso_check <- unique(a$study[a$criterion=='isomir_specific_evaluation' & a$assessment=='documented'])
    stopifnot(setequal(iso,iso_check))
  } else {
    message('Claim_specific_appraisal.csv not found; using DMISO and misoTar (Supplementary Table S1; cross-check skipped).')
  }
  stopifnot(length(iso)==2L, all(iso %in% d$study))
  d$isomir <- d$study %in% iso
  features <- c('model_specific_explanation','entity_holdout','distinct_source','sequence_perturbation')
  groups <- c(lapply(roles,function(r) d$response_role==r),
              list(d$known_interaction_graph,!d$known_interaction_graph,d$isomir,!d$isomir))
  labels <- c('Response regression','Response-informed training','Additional response evaluation','Response evaluation not established',
              'Known interaction graph','Other representations','IsomiR-aware models','Remaining models')
  nn <- vapply(groups,sum,integer(1))
  stopifnot(all(nn>0))
  counts <- t(vapply(groups,function(g) vapply(features,function(f) sum(g & d[[f]]),integer(1)),integer(4)))
  stopifnot(sum(nn[1:4])==42L, sum(nn[5:6])==42L, sum(nn[7:8])==42L)
  atlas <- data.frame(group=labels,n=nn,counts,check.names=FALSE)
  names(atlas)[3:6] <- features
  write.csv(atlas,file.path(output_dir,'Figure3_panelA_counts.csv'),row.names=FALSE)
  # The response network includes studies with measured expression responses.
  net <- d[d$response,,drop=FALSE]
  net <- net[order(match(net$response_role,roles)),,drop=FALSE]
  stopifnot(nrow(net)==sum(d$response))
  # Count all combinations and plot the observed profiles.
  # Gray dots indicate characteristics that were not established.
  pf <- expand.grid(explanation=c(FALSE,TRUE),response=c(FALSE,TRUE),entity=c(FALSE,TRUE),KEEP.OUT.ATTRS=FALSE)
  pf$n <- vapply(seq_len(nrow(pf)),function(i) sum(d$model_specific_explanation==pf$explanation[i] & d$response==pf$response[i] & d$entity_holdout==pf$entity[i]),integer(1))
  stopifnot(sum(pf$n)==42L)
  pf <- pf[pf$n>0,,drop=FALSE]
  pf <- pf[order(-pf$n,pf$explanation,pf$response,pf$entity),,drop=FALSE]
  write.csv(pf,file.path(output_dir,'Figure3_panelC_profiles.csv'),row.names=FALSE)
  ink <- '#25333D'; muted <- '#53636D'; line <- '#C6D0D6'; teal <- '#48869B'; pale <- '#E9EFF2'; purple <- '#8876A7'
  role_col <- c('#688BA8','#8875AE','#5F9D91')
  txt <- function(x,y,label,sz=8,just='centre',bold=FALSE,col=ink,...) {
    grid.text(label,x=x,y=y,just=just,gp=gpar(fontfamily='sans',fontsize=sz,fontface=if(bold) 'bold' else 'plain',col=col,lineheight=.98),...)
  }
  seg <- function(x1,y1,x2,y2,col=line,lwd=.7) grid.segments(x1,y1,x2,y2,gp=gpar(col=col,lwd=lwd))
  title <- function(letter,label) {
    txt(.006,.985,letter,11,just=c('left','top'),bold=TRUE)
    txt(.052,.985,label,9,just=c('left','top'),bold=TRUE)
  }
  panel_a <- function() {
    title('A','Cross-axis associations')
    # Scaling the radius by sqrt(n/N) makes the circle area proportional to n/N.
    grid.circle(x=.382,y=.912,r=unit(1.3,'mm'),gp=gpar(fill=adjustcolor(teal,alpha.f=.50),col=NA))
    txt(.408,.912,'Circle area proportional to n/N',6.6,just='left',col=muted)
    xs <- c(.425,.59,.755,.92)
    heads <- c('Model\nexplanation','Entity\nholdout','Distinct\nsource','Sequence\nperturbation')
    for(j in 1:4) txt(xs[j],.81,heads[j],7.2,bold=TRUE)
    yy <- c(.69,.61,.53,.45,.32,.24,.13,.05)
    rowlab <- c('Response regression','Response-informed\ntraining','Additional response\nevaluation','Response evaluation\nnot established','Known interaction\ngraph','Other representations','IsomiR-aware models','Remaining models')
    for(i in 1:8) {
      txt(.338,yy[i],rowlab[i],7.5,just='right')
      for(j in 1:4) {
        col <- if(i<=4) teal else purple
        p <- counts[i,j]/nn[i]
        grid.rect(x=xs[j],y=yy[i],width=.15,height=.077,gp=gpar(fill=pale,col=NA))
        if(p>0) grid.circle(x=xs[j],y=yy[i],r=unit(2.6*sqrt(p),'mm'),gp=gpar(fill=adjustcolor(col,alpha.f=.50),col=NA))
        txt(xs[j],yy[i],sprintf('%d/%d',counts[i,j],nn[i]),7.5,bold=TRUE)
      }
    }
    # Separate the groups defined by response role, graph use, and isomiR modeling.
    seg(.005,.385,.995,.385,col='#A5B4BD',lwd=.95)
    seg(.005,.185,.995,.185,col='#A5B4BD',lwd=.95)
  }
  panel_b <- function() {
    title('B','Response evidence network')
    txt(.1325,.86,'Response role',7.3,bold=TRUE)
    txt(.48,.86,'Study',7.3,bold=TRUE)
    txt(.86,.86,'Evaluation',7.3,bold=TRUE)
    sy <- seq(.745,.065,length.out=nrow(net))
    ry <- vapply(roles[1:3],function(r) mean(sy[net$response_role==r]),numeric(1))
    ey <- c(.705,.405,.105)
    ff <- c('model_specific_explanation','entity_holdout','distinct_source')
    # Connect each study to its response role and documented evaluation characteristics.
    for(i in seq_len(nrow(net))) {
      k <- match(net$response_role[i],roles)
      grid.bezier(x=c(.26,.285,.30,.325),y=c(ry[k],ry[k],sy[i],sy[i]),gp=gpar(col=adjustcolor(role_col[k],alpha.f=.8),lwd=1.1))
      for(j in 1:3) if(net[[ff[j]]][i]) {
        grid.bezier(x=c(.635,.67,.69,.72),y=c(sy[i],sy[i],ey[j],ey[j]),gp=gpar(col=adjustcolor(teal,alpha.f=.65),lwd=.95))
      }
    }
    left <- c('Continuous\nregression','Response-informed\ntraining','Additional\nevaluation')
    for(k in 1:3) {
      grid.roundrect(x=.1325,y=ry[k],width=.255,height=.104,r=unit(1.2,'mm'),gp=gpar(fill=adjustcolor(role_col[k],alpha.f=.15),col=role_col[k],lwd=.65))
      txt(.1325,ry[k],left[k],6.6)
    }
    for(i in seq_len(nrow(net))) {
      grid.roundrect(x=.48,y=sy[i],width=.31,height=.073,r=unit(.8,'mm'),gp=gpar(fill='white',col=line,lwd=.65))
      txt(.48,sy[i],net$study[i],7.7)
    }
    right <- c('Model-specific\nexplanation','Unseen-entity\nevaluation','Distinct\nexperimental source')
    for(j in 1:3) {
      grid.roundrect(x=.86,y=ey[j],width=.28,height=.154,r=unit(1.2,'mm'),gp=gpar(fill=adjustcolor(teal,alpha.f=.11),col=teal,lwd=.65))
      txt(.86,ey[j]+.023,right[j],6.8)
      txt(.86,ey[j]-.047,sprintf('%d/%d',sum(net[[ff[j]]]),nrow(net)),7.7,bold=TRUE)
    }
  }
  panel_c <- function() {
    title('C','Joint evidence profiles')
    x <- seq(.305,.955,length.out=nrow(pf)); ys <- c(.285,.175,.065)
    ymax <- max(pf$n); baseline <- .415; span <- .405
    txt(.254,.87,'Studies',7.2,just='right',col=muted)
    for(v in seq(0,ymax,5)) {
      y <- baseline+span*v/ymax
      seg(.278,y,.991,y,col=pale,lwd=.6)
      txt(.265,y,as.character(v),7,just='right',col=muted)
    }
    for(i in seq_len(nrow(pf))) {
      hh <- span*pf$n[i]/ymax
      grid.rect(x=x[i],y=baseline+hh/2,width=.062,height=hh,gp=gpar(fill=teal,col=NA))
      txt(x[i],baseline+hh+.045,as.character(pf$n[i]),8,bold=TRUE)
      on <- as.logical(unlist(pf[i,c('explanation','response','entity')],use.names=FALSE))
      idx <- which(on)
      if(length(idx)>1) seg(x[i],ys[min(idx)],x[i],ys[max(idx)],col=teal,lwd=1.6)
      for(j in 1:3) grid.circle(x=x[i],y=ys[j],r=unit(1.3,'mm'),gp=gpar(fill=if(on[j]) teal else '#D4DCE0',col=NA))
    }
    labs <- c('Model-specific explanation','Measured functional response','Unseen-entity evaluation')
    for(j in 1:3) txt(.265,ys[j],labs[j],7.8,just='right')
    txt(.006,.39,'Observed profiles (n = 42 studies)',7.3,just='left',col=muted)
  }
  draw <- function() {
    grid.newpage(); grid.rect(gp=gpar(fill='white',col=NA))
    # At 180 mm, the gap between the two upper panels is 4.5 mm.
    pushViewport(viewport(x=.267,y=.704,width=.51,height=.55)); panel_a(); popViewport()
    pushViewport(viewport(x=.7675,y=.704,width=.441,height=.55)); panel_b(); popViewport()
    pushViewport(viewport(x=.5,y=.213,width=.97,height=.395)); panel_c(); popViewport()
  }
  # Convert figure dimensions from millimeters to inches.
  w <- width_mm/25.4; h <- height_mm/25.4
  out <- file.path(output_dir,'Figure3_hybrid_refined')
  grDevices::pdf(paste0(out,'.pdf'),width=w,height=h,useDingbats=FALSE); draw(); dev.off()
  grDevices::png(paste0(out,'.png'),width=width_mm,height=height_mm,units='mm',res=600); draw(); dev.off()
  grDevices::tiff(paste0(out,'.tiff'),width=width_mm,height=height_mm,units='mm',res=600,compression='lzw'); draw(); dev.off()
  print(atlas,row.names=FALSE); print(pf,row.names=FALSE)
  invisible(list(atlas=atlas,profiles=pf,network=net))
}

figure3 <- make_figure3(data_dir, output_dir)
