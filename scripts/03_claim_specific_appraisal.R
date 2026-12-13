# Assess each criterion within its applicable subset of studies. Subsets can overlap.
run_appraisal <- function(data_dir, output_dir) {
  d <- read.csv(file.path(data_dir,'CrossAxis_coding.csv'), stringsAsFactors=FALSE)
  a <- read.csv(file.path(data_dir,'Claim_specific_appraisal.csv'), stringsAsFactors=FALSE)
  stopifnot(nrow(d)==42L, !anyDuplicated(d$study), all(a$study %in% d$study),
            !anyDuplicated(a[c('study','criterion')]))
  criteria <- c('graph_edge_exclusion','graph_unseen_entity',
                'response_regression_endpoint','response_experiment_holdout',
                'isomir_specific_evaluation','observational_regulation_intervention')
  states <- c('documented','qualified','not_established')
  stopifnot(all(a$assessment %in% states))
  graphs <- d[d$known_interaction_graph==1,]
  response <- d[d$response_role=='continuous_response_regression',]
  obs <- d[d$other_endpoint=='observational_expression_inference',]
  expected <- list(graph_edge_exclusion=graphs$study,
    response_regression_endpoint=response$study,
    response_experiment_holdout=response$study,
    isomir_specific_evaluation=c('DMISO','misoTar'),
    observational_regulation_intervention=obs$study)
  for(k in names(expected)) {
    stopifnot(setequal(a$study[a$criterion==k],expected[[k]]))
  }
  # Use the cross-axis entity holdout indicator for graph studies.
  # MiRGraph retains the full graph when withholding node labels.
  u <- data.frame(study=graphs$study, criterion='graph_unseen_entity',
    assessment=ifelse(graphs$entity_holdout==1,'documented',
                 ifelse(graphs$study=='MiRGraph','qualified','not_established')),
    source_location='S2 and CrossAxis_coding.csv',
    rationale='Strict unseen-entity evaluation not inferred from held-out edges or node labels alone.',
    stringsAsFactors=FALSE)
  a <- rbind(a,u)
  a$criterion <- factor(a$criterion,levels=criteria)
  a$assessment <- factor(a$assessment,levels=states)
  m <- table(a$criterion,a$assessment)
  s <- data.frame(criterion=rownames(m), applicable=rowSums(m),
                  documented=as.integer(m[,'documented']),
                  qualified=as.integer(m[,'qualified']),
                  not_established=as.integer(m[,'not_established']),row.names=NULL)
  s$documented_pct <- round(100*s$documented/s$applicable,1)
  stopifnot(all(s$applicable==rowSums(m)))
  # Missing entries in the wide table fall outside the applicable subset.
  w <- data.frame(study=d$study)
  for(k in criteria) {
    z <- a[a$criterion==k,]
    w[[k]] <- as.character(z$assessment[match(w$study,z$study)])
  }
  write.csv(s,file.path(output_dir,'Claim_specific_summary_R.csv'),row.names=FALSE)
  write.csv(w,file.path(output_dir,'Claim_specific_profiles_R.csv'),row.names=FALSE,na='Not applicable')
  report <- capture.output({
    cat('Conditional appraisal (overlapping subsets; no pooled quality score)\n')
    print(s,row.names=FALSE)
    cat('\nStudy-specific evidence and source locations:\n')
    for(k in criteria) {
      cat('\n',k,'\n',sep='')
      z <- a[a$criterion==k,]
      for(i in seq_len(nrow(z))) cat(sprintf('%s | %s | %s | %s\n',z$study[i],z$assessment[i],z$source_location[i],z$rationale[i]))
    }
    cat('\nUnique studies covered by these focused criteria:',length(unique(a$study)),'of',nrow(d),'\n')
    cat('All other studies remain in the 42-study descriptive cross-axis analysis.\n')
  })
  writeLines(report,file.path(output_dir,'Claim_specific_results_R.txt'))
  cat(paste(report,collapse='\n'),'\n')
  invisible(list(summary=s,profiles=w,evidence=a))
}
claim_appraisal <- run_appraisal(data_dir, output_dir)
