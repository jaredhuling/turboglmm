## First CRAN submission of 'turboglmm' 0.0.1

I built the source package with R 4.6.2 and checked the same tarball in
each of the following environments.

## Test environments

* GitHub Actions, Ubuntu 26.04.1 LTS, R-devel (r91200)
* win-builder, Windows Server 2022, R-devel (r91164) and R-release (4.6.2)

## R CMD check results

* 0 errors | 0 warnings | 2 notes on Ubuntu (R-devel, `--as-cran`)
* 0 errors | 0 warnings | 1 note on each win-builder check

All three checks reported a new submission. On Windows, the same NOTE
also flagged four surnames in DESCRIPTION (Kündig, Sigrist, Sterzinger
and Kosmidis) and the name of the Lanczos algorithm. The spelling
checker reported "ndig" for Kündig.

On Ubuntu, R-devel skipped the math rendering check because V8 was
unavailable. I ran the check locally with V8 on the same tarball.
All 70 equations passed.

## URL checks

Earlier checks returned HTTP 403 for some links to Cross Validated and
Stack Overflow in the accuracy vignette. The links identify the original
questions. The vignette uses stored results and requires no access to
either site.
