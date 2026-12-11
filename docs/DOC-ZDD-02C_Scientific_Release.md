# DOC-ZDD-02C — Scientific release consolidation

ZhangDryDep V1.0.0 / REV — internal research baseline, 11 December 2026.

## Release decision
Retain original code and ZDD-PHYS for Lamto 2002, conditional on the outstanding scientific audit. This is a documentation release, not a new model version or independent field validation. No urban parameterization is certified.

## Evidence and reproducibility
Original release manifest: 23 files verified; ERA5 input hashes: 12 verified. All included ZIP archives passed CRC tests. MODREV was rerun in an isolated copy and its three output tables agreed with archived results to 1e-12 tolerance. Hourly simulations were not rerun in this revision; the archived release test reports PASS for 8760 hours per configuration, maximum annual difference 8.33e-17 cm/s. ERA5 archives are not redistributed.

## Selection
216 factorial candidates; 16 pass proposed screening; 53 Pareto; 72 meet all exploratory criteria; zero meet all strict criteria. Strict: |NMB| <=15%, NRMSE <=25%, r >=0.8. Exploratory: 30%, 40%, 0.6. Screening: floor <=0.1 m/s, bvpd <=0.3, cutfactor=1, dew enabled. Minimize maximum NRMSE then mean. These are analyst-defined choices, not universal physical bounds.

| Candidate | ID | Mean NRMSE % | Worst NRMSE % | Friction clipped % |
|---|---|---:|---:|---:|
| PHYS | F-U10-AD-B30-M000-C10-W1 | 18.79 | 22.90 | 33.73 |
| STAT | F-U15-AD-B40-M000-C10-W1 | 13.98 | 18.34 | 74.51 |
| Nitrogen sensitivity | F-U15-AD-B30-M000-C10-W1 | 11.98 | 26.06 | 74.51 |

Nitrogen sensitivity candidate: three-gas worst NRMSE 11.07%, not an urban evaluation. PHYS wins all 2000 constrained reading perturbations; these are not probabilistic physical uncertainty.

## Bibliographic basis and unresolved issues
Zhang, Brook & Vet (2003), doi:10.5194/acp-3-2067-2003; Adon et al. (2013), doi:10.5194/acp-13-11351-2013; Donnou et al. (2026), doi:10.1016/j.apr.2026.103297. The prior EQVER/PARVER reviews support the resistance network and chemical scaling, but the present release does not independently reopen or certify those publications. The original 40-entry parameter register is preserved unchanged. Dclip is a reconstruction; friction floor and LAI bounds are local; pr=1 disables extra correction. Outstanding: NO2 mesophyll resistance, molecular diffusivities, primary Weiss–Norman radiation equations, NH3 thermodynamic constants, wetness proxies. REFVER has 72 single-reader graphical estimates, all approved=0; no independent extraction or digitized dispersion. Verify reference heights and NH3 flux definition. Model climatologies differ in period and aggregation from 2002 simulations.

## Transfer gates
Do not use Lamto vegetation bounds for roads, buildings or water. Develop surface-specific resistances and common reference height, displacement/roughness treatment, historical land cover and ERA5 forcing for both cities. Use NO2, NH3, HNO3 for urban fluxes; distinguish potential NH3 deposition from net exchange. No concentration reduction claim from deposition alone. At the time of the original scientific consolidation, no public release or license had been assigned. The original source code is now licensed under MIT; public release remains pending. Decisions AP179–214 remain proposals unless explicitly approved.

## Reproduction
Extract original model archive and run release_test.py with directory containing the twelve Lamto 2002 ZIP inputs. Run MODREV_reproduced/reassess.py with numpy/pandas to reproduce selection. Original archives retained intact. See verification.json and SHA256SUMS.txt.
