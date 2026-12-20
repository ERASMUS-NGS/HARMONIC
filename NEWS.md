# HARMONIC 1.0.1

* A term with a RichFactor of 1 now receives a finite tscore multiplier: the largest multiplier among terms with a RichFactor below 1 in the same comparison, or 1 if no such term exists. Previously, the multiplier 1/|log10 RichFactor| was undefined for such a term. Results for terms with a RichFactor below 1 are unchanged.
* A GO-BP backbone built from GO.db 3.24.0 (GO release 2026-10-19) is provided as a release asset (`GO_BB_GOdb3.24.0.tar.gz`). It has the same folder layout (`LV1`-`LV7`) as the backbone in `HARMONIC_FORMAT`; to use it, replace the `LV1`-`LV7` folders in `GO_BB` with those in the archive.

# HARMONIC 0.99.0

* Initial CRAN submission.
