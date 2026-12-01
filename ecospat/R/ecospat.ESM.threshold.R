ecospat.ESM.threshold <- function(ESM.EnsembleModeling.output, PEplot=FALSE){
  fit <- ESM.EnsembleModeling.output$ESM.fit
  Full.models <- grep("Full", colnames(fit), value = TRUE)
  response <- fit$resp.var
  if (is.null(response)) stop("ESM.fit must contain the named resp.var response column")
  valid.response <- is.numeric(response) && all(is.finite(response) & response %in% c(0, 1))
  EVAL <- NULL
  for (i in Full.models) {
    prediction <- fit[[i]] / 1000
    # Keep the historical accuracy fields and their order even when undefined.
    EVAL1 <- data.frame(model = i, sensitivity = NA_real_, specificity = NA_real_,
      Kappa = NA_real_, AUC = NA_real_, sensitivity.sd = NA_real_,
      specificity.sd = NA_real_, Kappa.sd = NA_real_, AUC.sd = NA_real_)
    TSS.th <- NA_real_
    if (valid.response && all(is.finite(prediction)) && length(unique(response)) == 2L) {
      DATA <- data.frame(id = seq_along(response), resp.var = response, prediction = prediction)
      TSS.th <- as.vector(PresenceAbsence::optimal.thresholds(DATA,
        opt.methods = "MaxSens+Spec")[-1], mode = "numeric")
      EVAL1 <- PresenceAbsence::presence.absence.accuracy(DATA, threshold = TSS.th)
      # Compute AUC from the original predictions; the rank-based SE is unchanged.
      EVAL1$AUC <- if (length(unique(prediction)) == 1L) 0.5 else
        .ecospat.evaluationScores(cbind(resp = response, prediction = prediction), "auc")[1, "AUC"]
      EVAL1 <- EVAL1[c(1, 4:7, 9:12)]
    } else warning(i, ": undefined accuracy scores and TSS threshold (incomplete inputs or missing response class)")
    EVAL1$SomersD <- EVAL1$AUC * 2 - 1
    EVAL1$Boyce <- NA_real_
    EVAL1$TSS <- EVAL1$sensitivity + EVAL1$specificity - 1
    EVAL1$TSS.th <- TSS.th
    EVAL1$Boyce.th.max <- EVAL1$Boyce.th.min <- EVAL1$MPA0.90 <- EVAL1$MPA0.95 <- EVAL1$MPA1.0 <- NA_real_

    presences <- if (valid.response) prediction[response == 1] else numeric()
    if (length(presences) && all(is.finite(presences))) {
      EVAL1$MPA1.0 <- ecospat.mpa(presences, perc = 1)
      EVAL1$MPA0.95 <- ecospat.mpa(presences, perc = .95)
      EVAL1$MPA0.90 <- ecospat.mpa(presences, perc = .9)
    } else warning(i, ": undefined MPA thresholds (incomplete presence inputs or no presences)")

    boyce <- NULL
    if (valid.response && length(presences) && all(is.finite(prediction))) {
      # Inspect the windows before invoking the helper's plotting branch.
      boyce <- ecospat.boyce(prediction, presences, PEplot = FALSE)
      if (length(boyce$cor) == 1L && is.finite(boyce$cor)) EVAL1$Boyce <- boyce$cor
    }
    if (!is.finite(EVAL1$Boyce)) warning(i, ": undefined Boyce score")
    if (!is.null(boyce)) {
      f <- boyce$F.ratio
      hs <- boyce$HS
      pos.F <- which(is.finite(f) & f > 1)
      neg.F <- which(is.finite(f) & f <= 1)
      if (length(f) == length(hs) && length(pos.F) && length(neg.F)) {
        if (max(neg.F) < min(pos.F)) {
          bracket.min <- bracket.max <- c(max(neg.F), min(pos.F))
        } else {
          bracket.min <- c(min(pos.F) - 1L, min(pos.F))
          bracket.max <- c(max(neg.F), max(neg.F) + 1L)
        }
        for (field in c("min", "max")) {
          bracket <- if (field == "min") bracket.min else bracket.max
          if (all(bracket >= 1L & bracket <= length(hs)) && diff(bracket) == 1L &&
              all(is.finite(hs[bracket])) && all(is.finite(f[bracket])) &&
              f[bracket[1]] <= 1 && f[bracket[2]] > 1) {
            EVAL1[[paste0("Boyce.th.", field)]] <- mean(hs[bracket])
          }
        }
      }
    }
    undefined <- c("Boyce.th.min", "Boyce.th.max")[!is.finite(unlist(EVAL1[c("Boyce.th.min", "Boyce.th.max")]))]
    if (length(undefined)) warning(i, ": undefined ", paste(undefined, collapse = ", "), " (missing finite crossing bracket)")
    if (PEplot) {
      if (!is.null(boyce) && length(boyce$F.ratio) >= 2L &&
          length(boyce$F.ratio) == length(boyce$HS) &&
          all(is.finite(c(boyce$F.ratio, boyce$HS)))) {
        ecospat.boyce(prediction, presences, PEplot = TRUE)
      } else warning(i, ": Boyce plot unavailable (insufficient finite windows)")
    }
    EVAL1$model <- i
    EVAL <- rbind(EVAL, EVAL1)
  }
  EVAL
}
