# Cross-file consistency checks.
b <- read.csv(file.path(data_dir, "Figure2_data.csv"), stringsAsFactors=FALSE)
cx <- read.csv(file.path(data_dir, "CrossAxis_coding.csv"), stringsAsFactors=FALSE)
t <- read.csv(file.path(data_dir, "Targeted_analysis_coding.csv"), stringsAsFactors=FALSE)
a <- read.csv(file.path(data_dir, "Claim_specific_appraisal.csv"), stringsAsFactors=FALSE)
stopifnot(nrow(b)==42L, nrow(cx)==42L, nrow(t)==42L,
          !anyDuplicated(b$study), !anyDuplicated(cx$study), !anyDuplicated(t$study),
          !anyDuplicated(cx$citation_key), !anyDuplicated(t$citation_key),
          setequal(b$study,cx$study), setequal(cx$study,t$study),
          setequal(cx$citation_key,t$citation_key),
          all(a$study %in% cx$study), !anyDuplicated(a[c("study","criterion")]))
b <- b[match(cx$study,b$study), , drop=FALSE]
t <- t[match(cx$study,t$study), , drop=FALSE]
stopifnot(all(vapply(names(cx), function(k) identical(cx[[k]], t[[k]]), logical(1))),
          all(cx$entity_holdout == (b$unseen_mirna_family=="reported" | b$unseen_target=="reported")),
          all(cx$distinct_experimental_source == b$distinct_experimental_source),
          all(cx$sequence_perturbation <= cx$model_specific_explanation))
message("Input checks passed: 42 unique studies; shared coding fields agree.")
