This is the first submission of turboglmm. I built the source archive
with R 4.6.2. R CMD check --as-cran on Linux (R-devel) and win-builder
on Windows (R-devel and R 4.6.2) reported no errors or warnings.

On Linux, R-devel skipped the math rendering check because V8 was
unavailable. I ran the check locally with V8 on the same archive.
The check found no problems with any of the 70 equations.

The Windows spelling check flagged four surnames in DESCRIPTION
(Kündig, Sigrist, Sterzinger and Kosmidis) and the name of the Lanczos
algorithm. The checker reported "ndig" for Kündig.

Some earlier URL checks returned HTTP 403 for links to Cross Validated
and Stack Overflow in the accuracy vignette. The links identify the
original questions. The vignette uses stored results and requires no
access to either site.
