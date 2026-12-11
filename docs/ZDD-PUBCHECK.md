# ZDD-PUBCHECK — Final Repository Integrity and Publication Readiness

11 December 2026 — local consolidation of ZhangDryDep-main (1).zip.

## Audit
Original ZIP CRC: PASS. Original SHA256 manifest: 45/46 matches; CITATION.cff differed after author metadata edits. LICENSE and the second README were not listed. The consolidated README replaces the obsolete README; duplicate removed. MIT added to citation metadata; no invented release date or DOI. Publication checklist updated. Historical scientific note clarified only regarding license status.

## Regression
Executed in a separate copy using the twelve local Lamto 2002 ERA5 archives. Four configurations, 8760 hours each, five gases, 175200 hourly deposition velocities; annual and 240 monthly comparisons passed. Maximum annual absolute difference 8.326672684688674e-17 cm/s. Resistance identity, pathway closure, aerodynamic bound, NH3 algebra and mosaic algebra passed. reassess.py and plot_Lamto_2002.py exited successfully; regenerated figure CSV byte-identical to original (312 values). Original scientific code, configurations, figures and evidence retained unchanged. Tests are numerical reproducibility, not independent field validation. No cross-platform execution claimed.

## Remaining gates
Remote repository and Git history not audited or modified. Confirm third-party rights and reference digitization, inspect history for secrets, verify fresh remote archive, then approve public release and Zenodo archival. Urban parameterization remains unimplemented. SHA256 manifest covers all files except itself; rerunning scripts may change generated evidence and require a new manifest.
