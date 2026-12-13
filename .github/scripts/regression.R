# Run a legacy regression test set and compare against legacy SCAN-SNV calls.
# Usage: Rscript .github/scripts/regression.R <legacy_tiny|legacy_chr22> [--allow-legacy-mismatch]
#
# Exits non-zero if the pipeline fails, or if any test.output() check fails
# (unless --allow-legacy-mismatch: legacy_chr22 has known differences from
# legacy SCAN-SNV, so for it only a pipeline failure is fatal).
args <- commandArgs(trailingOnly = TRUE)
test.data <- args[1]
allow.mismatch <- "--allow-legacy-mismatch" %in% args

n.cores <- max(1L, parallel::detectCores() - 1L)
cat("Running", test.data, "with", n.cores, "workers\n")
t0 <- Sys.time()
res <- scan2::testpipe(test.data = test.data, n.cores = n.cores, rebuild.integrated.table = FALSE)
cat("Pipeline runtime:", format(Sys.time() - t0), "\n")

out <- capture.output(scan2::test.output(res, verbose = TRUE))
writeLines(out)
n.pass <- sum(grepl("PASS", out))
n.fail <- sum(grepl("FAILED", out))
cat(sprintf("\n%s: %d checks passed, %d failed\n", test.data, n.pass, n.fail))
if (n.fail > 0 && !allow.mismatch)
    quit(status = 1)
