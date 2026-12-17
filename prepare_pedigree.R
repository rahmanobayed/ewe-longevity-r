# -----------------------------------------------------------------------------
# prepare_pedigree.R
# Builds a pedigree for animal-model software (e.g. ASReml): adds parents that
# do not appear as animals, codes unknown parents as "0" and orders the file so
# every parent appears before its offspring.
# -----------------------------------------------------------------------------

prepare_pedigree <- function(ped) {
  ped <- unique(ped[, c("lpid", "sire", "dam")])
  ped$sire[is.na(ped$sire) | ped$sire == ""] <- "0"
  ped$dam[is.na(ped$dam)   | ped$dam  == ""] <- "0"

  parents <- setdiff(unique(c(ped$sire, ped$dam)), c("0", ped$lpid))
  if (length(parents) > 0) {
    ped <- rbind(data.frame(lpid = parents, sire = "0", dam = "0"), ped)
  }

  # Order by generation: base animals first, then offspring of ordered parents
  ordered <- character(0)
  remaining <- ped
  while (nrow(remaining) > 0) {
    ready <- (remaining$sire %in% c("0", ordered)) & (remaining$dam %in% c("0", ordered))
    if (!any(ready)) stop("Pedigree loop detected: an animal is its own ancestor")
    ordered   <- c(ordered, remaining$lpid[ready])
    remaining <- remaining[!ready, ]
  }
  ped <- ped[match(ordered, ped$lpid), ]
  rownames(ped) <- NULL
  ped
}
