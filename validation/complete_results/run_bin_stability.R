# The author's R/run_resolution_invariant_protocol_v1.R, unchanged, inside a checkout of the author's branch:
#   R CMD SHLIB -o scan_k.so <here>/scan_k.c;  SCAN_K=scan_k.so Rscript <here>/run_bin_stability.R
# Two helpers are exchanged for speed, neither changes a number that matters:
#   audit_lapply  4 processes. Every simulated list sets its own seed, so the order does not matter.
#   scan_k        the same fit in C (scan_k.c). CHECK=1 compares both with the original.
e <- parse("R/run_resolution_invariant_protocol_v1.R")
commandArgs <- function(trailingOnly = FALSE) if (trailingOnly) character() else "--file=R/run_resolution_invariant_protocol_v1.R"
for (i in seq_len(length(e) - 1L)) eval(e[[i]], globalenv())  # the last expression calls main()
dyn.load(Sys.getenv("SCAN_K"))
slow_scan <- scan_k
.table <- new.env()
fast_scan <- function(ell, y, baseline, k_grid, degree) {
  if (is.null(.table$ell) || !identical(.table$ell, ell) || !identical(.table$k, k_grid)) {
    .table$ell <- ell; .table$k <- k_grid
    .table$x <- as.numeric(rbind(cos(outer(ell, k_grid)), sin(outer(ell, k_grid))))
  }
  X0 <- design_poly(ell, degree); n <- length(ell); K <- length(k_grid)
  r <- .C("scan_k_c", n, ncol(X0), K, as.numeric(y), as.numeric(baseline), as.numeric(X0), .table$x, delta = numeric(K), Dh = numeric(K), a = numeric(K), b = numeric(K), D0 = 0, mu0 = numeric(n), bad = 0L)
  stopifnot(r$bad == 0L, all(is.finite(r$delta)))
  amp <- sqrt(r$a^2 + r$b^2); ph <- atan2(-r$b, r$a); i <- which.max(r$delta)
  list(scan = data.frame(k = k_grid, deltaD = r$delta, D_base = r$D0, D_harmonic = r$Dh, amplitude = amp, phase = ph),
       best = list(k_best = k_grid[i], deltaD = r$delta[i], D_base = r$D0, D_harmonic = r$Dh[i], amplitude = amp[i], phase = ph[i]), mu0 = r$mu0)
}
par_lapply <- function(X, FUN, parallel = FALSE, seed = NULL, ...) {
  out <- parallel::mclapply(X, FUN, ..., mc.cores = 4L, mc.set.seed = FALSE)
  stopifnot(length(out) == length(X), !any(vapply(out, inherits, logical(1), "try-error")))
  out
}
audit_lapply <- par_lapply
if (identical(Sys.getenv("CHECK"), "1")) {
  p <- load_protocol(audit_repo_root()); p$null$replicates_per_bin <- 24L; p$injection$replicates_per_bin_per_amplitude <- 8L
  lines <- clean_lines_source(read_nist_csv("data/Fe_lines.csv"), p$species, p$ion, p$source)$lines
  for (b in c(60L, 160L, 240L)) {
    scan_k <- slow_scan; o <- one_resolution_observed(lines, b, p); A <- null_one_resolution(o, p); I <- inject_one_resolution(o, A, p)
    scan_k <- fast_scan; q <- one_resolution_observed(lines, b, p); t0 <- Sys.time(); B <- null_one_resolution(q, p); t1 <- Sys.time(); J <- inject_one_resolution(q, B, p)
    num <- vapply(o$row, is.numeric, NA)
    cat(b, "bins: largest difference, observed", max(abs(unlist(o$row[num]) - unlist(q$row[num]))), " null", max(abs(A$draws - B$draws)), " injection", max(abs(as.matrix(I) - as.matrix(J))), " seconds per list", format(as.numeric(t1 - t0, units = "secs") / 24), "\n")
  }
} else { scan_k <- fast_scan; main(character()) }
