# XCMS + MetaboAnnotation export for the checker's local-file upload (settings: protocol.md).
# Usage: Rscript run_xcms.R <raw_dir> <out_dir>   (run from the xcms_test folder)
suppressPackageStartupMessages({
  library(xcms); library(MsExperiment); library(Spectra); library(MsBackendMgf); library(MetaboAnnotation)
})
a <- commandArgs(trailingOnly = TRUE); raw <- a[1]; out <- a[2]
register(MulticoreParam(3))

rds <- file.path(out, "xcms_object.rds")
if (file.exists(rds)) {
  exp <- readRDS(rds); files <- file.path(raw, sampleData(exp)$file)
} else {
  files <- sort(list.files(raw, pattern = "\\.mz(X)?ML$", full.names = TRUE, ignore.case = TRUE))
  exp <- readMsExperiment(files, sampleData = data.frame(file = basename(files)))
  exp <- findChromPeaks(exp, CentWaveParam(ppm = 15, peakwidth = c(3, 30), snthresh = 10))
  exp <- groupChromPeaks(exp, NearestPeaksParam(sampleGroups = rep(1, length(files)), absMz = 0.005, absRt = 5))
  saveRDS(exp, rds)
}
defs <- featureDefinitions(exp)
cat("files", length(files), "| chromatographic peaks", nrow(chromPeaks(exp)), "| features", nrow(defs), "\n")

# one MS/MS spectrum per feature: highest total ion current
ms2 <- featureSpectra(exp, msLevel = 2L)
tic <- sum(intensity(ms2))
keep <- unlist(lapply(split(seq_along(ms2), ms2$feature_id), function(i) i[which.max(tic[i])]))
ms2 <- setBackend(ms2[sort(unname(keep))], MsBackendMemory())
ms2 <- filterIntensity(ms2, intensity = function(x, ...) x >= 0.01 * max(x, na.rm = TRUE))
ms2 <- applyProcessing(ms2[lengths(ms2) > 0])
cat("features with MS/MS", length(ms2), "\n")

# keep only library spectra that can pass the precursor filter of some query
libfile <- file.path(out, "library_subset.mgf")
write.csv(data.frame(mzmed = ms2$precursorMz), file.path(out, "query_mz.csv"), row.names = FALSE)
stopifnot(system2("python3", c("-I", "-B", "prefilter_library.py", file.path(out, "query_mz.csv"), libfile)) == 0)
lib <- Spectra(libfile, source = MsBackendMgf(),
               mapping = c(spectraVariableMapping(MsBackendMgf()), precursorMz = "PEPMASS"))
lib <- applyProcessing(lib)
prm <- CompareSpectraParam(ppm = 0, tolerance = 0.01, requirePrecursor = TRUE,
                           MAPFUN = joinPeaksGnps, FUN = MsCoreUtils::gnps,
                           THRESHFUN = function(x) which(x >= 0.7))
# square-root intensities on both sides
sq <- function(x, ...) { x[, "intensity"] <- sqrt(x[, "intensity"]); x }
q2 <- addProcessing(ms2, sq); l2 <- addProcessing(lib, sq)
m <- matchSpectra(q2, l2, param = prm)
mm <- matches(m)
# matched peaks per pair
mm$matched_peaks <- vapply(seq_len(nrow(mm)), function(i) {
  x <- peaksData(q2[mm$query_idx[i]])[[1]]; y <- peaksData(l2[mm$target_idx[i]])[[1]]
  map <- joinPeaksGnps(x, y, xPrecursorMz = precursorMz(q2)[mm$query_idx[i]],
                       yPrecursorMz = precursorMz(l2)[mm$target_idx[i]], tolerance = 0.01)
  ok <- !is.na(map$x[, 1]) & !is.na(map$y[, 1])
  min(length(unique(map$x[ok, 1])), length(unique(map$y[ok, 1])))
}, integer(1))
lp <- precursorMz(lib)[mm$target_idx]
mm <- mm[mm$matched_peaks >= 4 & abs(ms2$precursorMz[mm$query_idx] - lp) / lp <= 10e-6, ]
mm <- mm[order(mm$query_idx, -mm$score), ]
mm <- mm[ave(mm$score, mm$query_idx, FUN = seq_along) <= 10, ]

v <- function(s, n) if (n %in% spectraVariables(s)) as.character(spectraData(s, columns = n)[[1]]) else rep("", length(s))
qi <- mm$query_idx; ti <- mm$target_idx
qmz <- ms2$precursorMz[qi]; fmz <- defs[ms2$feature_id[qi], "mzmed"]; lmz <- precursorMz(lib)[ti]
hits <- data.frame(
  feature_id = ms2$feature_id[qi], score = round(mm$score, 4), matched_peaks = mm$matched_peaks,
  name = v(lib, "NAME")[ti], smiles = v(lib, "SMILES")[ti], inchi = gsub('^"+|"+$', "", v(lib, "INCHI")[ti]),
  adduct = v(lib, "ADDUCT")[ti], library = v(lib, "library_name")[ti], precursor_mz = round(qmz, 5),
  ppm_error = round((qmz - lmz) / lmz * 1e6, 3))
write.csv(hits, file.path(out, "library_matches.csv"), row.names = FALSE, na = "")

# query spectra, keyed by feature ID
con <- file(file.path(out, "query_spectra.mgf"), "w")
pk <- peaksData(ms2)
for (i in seq_along(ms2)) {
  writeLines(c("BEGIN IONS", paste0("FEATURE_ID=", ms2$feature_id[i]), paste0("PEPMASS=", ms2$precursorMz[i]), paste0("SOURCE_FILE=", basename(dataOrigin(ms2))[i]),
               sprintf("%.5f %.1f", pk[[i]][, 1], pk[[i]][, 2]), "END IONS", ""), con)
}
close(con)

val <- featureValues(exp, value = "into")
colnames(val) <- basename(files)
ft <- data.frame(feature_id = rownames(defs), mzmed = defs$mzmed, rtmed = defs$rtmed, val, check.names = FALSE)
write.csv(ft, file.path(out, "feature_table.csv"), row.names = FALSE)
cat("features with hits", length(unique(hits$feature_id)), "| hit rows", nrow(hits), "\n")
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
