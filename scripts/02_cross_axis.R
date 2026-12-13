# Study-level frequencies, pairwise contingency tables, and joint evidence profiles.
run_cross_axis <- function(data_dir, output_dir) {
  d <- read.csv(file.path(data_dir, "CrossAxis_coding.csv"),
                stringsAsFactors = FALSE, check.names = FALSE)
  b <- read.csv(file.path(data_dir, "Figure2_data.csv"),
                stringsAsFactors = FALSE, check.names = FALSE)
  n <- nrow(d)
  stopifnot(n == 42L, nrow(b) == n, !anyDuplicated(d$study),
            !anyDuplicated(d$citation_key), !anyDuplicated(b$study),
            setequal(d$study, b$study))
  b <- b[match(d$study, b$study), , drop = FALSE]
  stopifnot(identical(d$study, b$study))
  flags <- c("model_specific_explanation", "sequence_perturbation",
             "known_interaction_graph", "entity_holdout")
  stopifnot(all(vapply(d[flags], function(x) all(x %in% c(0L,1L)), logical(1))))
  for (v in flags) d[[v]] <- as.logical(d[[v]])
  stopifnot(all(d$entity_holdout == (b$unseen_mirna_family == "reported" |
                                   b$unseen_target == "reported")),
            all(d$distinct_experimental_source == b$distinct_experimental_source),
            all(!d$sequence_perturbation | d$model_specific_explanation))
  roles <- c("continuous_response_regression", "response_informed_training_and_evaluation",
             "evaluation_only", "not_established")
  stopifnot(all(d$response_role %in% roles))
  d$response <- d$response_role != "not_established"
  d$distinct_source <- d$distinct_experimental_source %in% c("reported", "positive_only")
  d$other_source <- d$distinct_experimental_source == "reported"
  describe <- function(label, mask) {
    cat(sprintf("%s: %d/%d (%.1f%%) | %s\n", label, sum(mask), n,
                100*mean(mask), paste(d$study[mask], collapse = ", ")))
  }
  cross <- function(a,b) {
    cat("\n", a, " x ", b, " (rows and columns: documented / not established)\n", sep="")
    print(table(factor(d[[a]], levels=c(TRUE,FALSE), labels=c("Documented","Not established")),
                factor(d[[b]], levels=c(TRUE,FALSE), labels=c("Documented","Not established")),
                dnn=c(a,b)))
  }
  profiles <- expand.grid(response=c(FALSE,TRUE), model_specific_explanation=c(FALSE,TRUE),
                          entity_holdout=c(FALSE,TRUE), KEEP.OUT.ATTRS=FALSE)
  profiles$n <- vapply(seq_len(nrow(profiles)), function(i) {
    as.integer(sum(d$response==profiles$response[i] &
                   d$model_specific_explanation==profiles$model_specific_explanation[i] &
                   d$entity_holdout==profiles$entity_holdout[i]))
  }, integer(1))
  profiles$percent <- 100*profiles$n/n
  profiles$studies <- vapply(seq_len(nrow(profiles)), function(i) {
    paste(d$study[d$response==profiles$response[i] &
                  d$model_specific_explanation==profiles$model_specific_explanation[i] &
                  d$entity_holdout==profiles$entity_holdout[i]], collapse="; ")
  }, character(1))
  profiles <- profiles[order(-profiles$n, profiles$response,
                             profiles$model_specific_explanation, profiles$entity_holdout), ]
  stopifnot(sum(profiles$n)==n)
  report <- capture.output({
    cat("CROSS-AXIS ANALYSIS — study-level descriptive synthesis\n")
    cat("Not established does not mean absent. Joint coverage does not imply the same endpoint, model or test.\n\n")
    cat("Response roles:\n")
    print(table(factor(d$response_role,levels=roles)))
    for (r in roles) describe(r, d$response_role==r)
    cat("\nMarginal counts:\n")
    for (v in c("response",flags,"distinct_source","other_source")) describe(v,d[[v]])
    for (p in list(c("response","model_specific_explanation"),c("response","entity_holdout"),
                   c("model_specific_explanation","entity_holdout"),c("known_interaction_graph","entity_holdout"),
                   c("response","distinct_source"))) cross(p[1],p[2])
    cat("\nThree-way evidence profiles:\n")
    describe("All three documented",d$response & d$model_specific_explanation & d$entity_holdout)
    describe("None established",!(d$response | d$model_specific_explanation | d$entity_holdout))
    print(profiles[,setdiff(names(profiles),"studies")], row.names=FALSE)
    cat("\nStudy names for each profile:\n")
    for (i in seq_len(nrow(profiles))) {
      cat(sprintf("Response=%d; explanation=%d; entity=%d: %d | %s\n",
                  profiles$response[i], profiles$model_specific_explanation[i],
                  profiles$entity_holdout[i], profiles$n[i], profiles$studies[i]))
    }
  })
  writeLines(report, file.path(output_dir,"CrossAxis_results_R.txt"))
  write.csv(profiles,file.path(output_dir,"CrossAxis_profiles_R.csv"),row.names=FALSE)
  cat(paste(report,collapse="\n"),"\n")
  invisible(list(data=d,profiles=profiles,report=report))
}

cross_axis <- run_cross_axis(data_dir, output_dir)
