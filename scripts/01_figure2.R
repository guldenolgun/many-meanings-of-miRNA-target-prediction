# Figure 2. Benchmark design and joint coverage of evaluation strategies (180 x 104 mm).
library(grid)
d <- read.csv(file.path(data_dir, 'Figure2_data.csv'), stringsAsFactors=FALSE, check.names=FALSE)
d <- d[order(d$study_order), ]
f <- c('stochastic_negatives','experiment_derived_negatives','unseen_mirna_family','unseen_target','distinct_experimental_source')
st <- c('reported','not_established','qualified_unclear','not_applicable','positive_only','comparator_only')
stopifnot(nrow(d)==42, !anyDuplicated(d$study), all(unlist(d[f]) %in% st))
n <- nrow(d)
counts <- vapply(d[f], function(x) sum(x %in% c('reported','positive_only')), integer(1))
entity <- d$unseen_mirna_family=='reported' | d$unseen_target=='reported'
source_cat <- ifelse(d$distinct_experimental_source=='reported',1L,ifelse(d$distinct_experimental_source=='positive_only',2L,3L))
joint <- rbind(vapply(1:3,function(k) sum(entity & source_cat==k),integer(1)),vapply(1:3,function(k) sum(!entity & source_cat==k),integer(1)))
stopifnot(sum(joint)==n)
print(counts); print(joint)
write.csv(data.frame(characteristic=names(counts), documented=as.integer(counts), denominator=n),
          file.path(output_dir, 'Figure2_panelA_counts.csv'), row.names=FALSE)
write.csv(data.frame(entity_holdout=c('Documented','Not established / qualified'),
                     other_distinct_source=joint[,1], shared_positive_only=joint[,2],
                     not_established_or_qualified=joint[,3]),
          file.path(output_dir, 'Figure2_panelB_counts.csv'), row.names=FALSE)
both <- sum(joint[1,1:2]); neither <- joint[2,3]
# Use a shorter label for the figure while retaining the study key.
study_display <- d$study
is_fabiano <- grepl('Fabiano',study_display,ignore.case=TRUE) & grepl('Recamonde',study_display,ignore.case=TRUE)
study_display[is_fabiano] <- 'Fabiano (2023)'
W <- 180; H <- 104
study_font <- 7.2; feature_font <- 7.6
first_col <- 35.5; column_pitch <- 2.95
first_row <- 12.5; row_pitch <- 6.0
xx <- first_col+(0:(n-1))*column_pitch; yy <- first_row+(0:4)*row_pitch
label_y <- tail(yy,1)+3.5
legend_A_y <- 65.1
B_top <- 71.4; B_first <- 81.6; B_second <- 88.1
bar_left <- 35; bar_right <- 174; bar_height <- 4.5
B_ticks <- 93.1; B_legend <- 99.1
ink <- '#26343B'; muted <- '#4A5960'; teal <- '#176C80'; purple <- '#7766A5'; pale <- '#E3E9EC'
cols <- c(reported=teal,not_established='#D4DCE1',qualified_unclear='#B47722',not_applicable='#929DA5',positive_only=purple,comparator_only='#56636F')
headers <- c('Stochastic/synthetic\nnegatives','Experiment-derived\nnegatives','Unseen miRNA/family','Unseen target','Distinct experimental\nsource')

draw <- function() {
  grid.newpage()
  X <- function(x) unit(x,'mm'); Y <- function(y) unit(H-y,'mm')
  txt <- function(x,y,label,size=8,bold=FALSE,col=ink,just='centre',lineheight=.94,rot=0) {
    grid.text(label,x=X(x),y=Y(y),just=just,rot=rot,gp=gpar(fontfamily='sans',fontsize=size,fontface=if(bold) 'bold' else 'plain',col=col,lineheight=lineheight))
  }
  rect <- function(x,y,w,h,fill,border=NA,lwd=.4) {
    grid.rect(x=X(x),y=Y(y),width=unit(w,'mm'),height=unit(h,'mm'),just=c('left','top'),gp=gpar(fill=fill,col=border,lwd=lwd))
  }
  seg <- function(x1,y1,x2,y2,col,lwd=.4) {
    grid.segments(X(x1),Y(y1),X(x2),Y(y2),gp=gpar(col=col,lwd=lwd,lineend='round'))
  }
  mark <- function(x,y,s,legend=FALSE) {
    if(s=='not_applicable') seg(x-.65,y,x+.65,y,cols[[s]],.75) else {
      pch <- switch(s,reported=16,not_established=16,qualified_unclear=5,positive_only=15,comparator_only=8)
      sz <- switch(s,reported=1.65,not_established=.68,qualified_unclear=1.75,positive_only=1.65,comparator_only=1.7)
      if(legend && s=='not_established') sz <- 1.2
      grid.points(x=X(x),y=Y(y),pch=pch,size=unit(sz,'mm'),gp=gpar(col=cols[[s]],fill=cols[[s]],lwd=.85))
    }
  }
  text_width <- function(s,fs) convertWidth(grobWidth(textGrob(s,gp=gpar(fontfamily='sans',fontsize=fs))),'mm',valueOnly=TRUE)
  # Panel A shows five benchmark characteristics across the 42 studies.
  txt(3,4,'A',11,TRUE,just='left'); txt(9,4,'Benchmark design across 42 studies',10.3,TRUE,just='left')
  left <- first_col-column_pitch/2; right <- tail(xx,1)+column_pitch/2
  for(x in xx) seg(x,yy[1]-row_pitch/2,x,tail(yy,1)+row_pitch/2,'#EDF0F2',.3)
  for(y in c(mean(yy[2:3]),mean(yy[4:5]))) seg(left,y,right,y,'#D1D9DD',.55)
  for(k in 1:5) {
    txt(31.5,yy[k],headers[k],feature_font,just='right',lineheight=.88)
    for(i in seq_len(n)) mark(xx[i],yy[k],d[[f[k]]][i])
    # Report the number of studies meeting each criterion.
    txt(160.8,yy[k],sprintf('%d/%d',counts[k],n),7.5,TRUE,just='left')
    rect(170,yy[k]-1.05,7,2.1,'#E8EEF0')
    if(counts[k]>0) rect(170,yy[k]-1.05,7*counts[k]/n,2.1,teal)
  }
  for(i in seq_len(n)) txt(xx[i],label_y,study_display[i],study_font,just=c('right','centre'),rot=90)
  # Fit the legend to the device font metrics.
  la <- c('Reported','Not established','Qualified / unclear','Not applicable','Shared positive-only panel','Comparator only')
  fs <- 7.4; ww <- vapply(la,text_width,numeric(1),fs=fs)+4.3
  gap <- (W-8-sum(ww))/(length(la)-1)
  if(gap<1.5) { fs <- 7; ww <- vapply(la,text_width,numeric(1),fs=fs)+4.3; gap <- (W-8-sum(ww))/(length(la)-1) }
  start <- 4
  for(i in seq_along(la)) { mark(start+1,legend_A_y,st[i],TRUE); txt(start+3.4,legend_A_y,la[i],fs,just='left'); start <- start+ww[i]+gap }
  # Panel B stratifies distinct-source evaluation by entity holdout.
  txt(3,B_top,'B',11,TRUE,just='left'); txt(9,B_top,'Joint coverage of evaluation strategies',10.3,TRUE,just='left')
  txt(9,B_top+3.9,sprintf('%d/%d studies document both; neither is established for %d/%d',both,n,neither,n),7.8,col=muted,just='left')
  by <- c(B_first,B_second)
  rlab <- c(sprintf('Documented entity\nholdout (n = %d)',sum(entity)),sprintf('Not established /\nqualified (n = %d)',sum(!entity)))
  bc <- c(teal,purple,pale)
  for(i in 1:2) {
    txt(32.5,by[i],rlab[i],7.8,just='right')
    frac <- joint[i,]/sum(joint[i,]); start <- bar_left
    for(k in 1:3) {
      w <- (bar_right-bar_left)*frac[k]
      if(w>0) {
        rect(start,by[i]-bar_height/2,w,bar_height,bc[k])
        if(start>bar_left) seg(start,by[i]-bar_height/2,start,by[i]+bar_height/2,'white',.8)
        txt(start+w/2,by[i],as.character(joint[i,k]),8.5,TRUE,col=if(k==3) ink else 'white')
      }
      start <- start+w
    }
  }
  for(p in seq(0,1,.25)) txt(bar_left+(bar_right-bar_left)*p,B_ticks,paste0(p*100,'%'),7.2,col=muted)
  ll <- c('Other distinct source','Shared PAR-CLIP panel only','Not established / qualified')
  fs <- 7.5; ww <- vapply(ll,text_width,numeric(1),fs=fs)+5.2; gap <- 5
  start <- (W-sum(ww)-2*gap)/2
  for(k in 1:3) { rect(start,B_legend-1.2,2.4,2.4,bc[k]); txt(start+3.6,B_legend,ll[k],fs,just='left'); start <- start+ww[k]+gap }
}
if(capabilities('cairo')) cairo_pdf(file.path(output_dir, 'Figure2_horizontal_refined.pdf'),width=W/25.4,height=H/25.4,bg='white') else pdf(file.path(output_dir, 'Figure2_horizontal_refined.pdf'),width=W/25.4,height=H/25.4,bg='white',useDingbats=FALSE)
draw(); dev.off()
png(file.path(output_dir, 'Figure2_horizontal_refined.png'),width=W,height=H,units='mm',res=600,bg='white'); draw(); dev.off()
tiff(file.path(output_dir, 'Figure2_horizontal_refined.tiff'),width=W,height=H,units='mm',res=600,compression='lzw',bg='white'); draw(); dev.off()
cat(sprintf('Figure size: %.1f x %.1f mm\n',W,H))
