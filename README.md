# ZhangDryDep v1.0.0

[![DOI](https://zenodo.org/badge/github/1492134139.svg)](https://doi.org/10.5281/zenodo.25086136)

Hourly resistance-based model for gaseous dry deposition of NO₂, O₃, SO₂, NH₃ and HNO₃, driven by ERA5 meteorology.

Developed by **Julien Bahino**, Université Félix Houphouët-Boigny (LASMES), Côte d'Ivoire.

Version 1.0.0 includes four model configurations and reproducible simulations for Lamto, Côte d'Ivoire (2002).

Research software accompanying the manuscript *Atmospheric reactive nitrogen in urban West Africa: from source signatures to dry deposition in Abidjan and Cotonou*.

The original source code is licensed under the MIT License.

## Reproduce on Windows, Linux or macOS

Use Python 3.13 (tested environment). From the repository root:

```bash
python -m venv .venv
# Windows: .venv\Scripts\activate
# Linux/macOS: source .venv/bin/activate

python -m pip install -r requirements.txt
python -m pip install cdsapi==0.7.7

python telecharger_ERA5_Lamto.py --start 2002-01 --end 2002-12 --output ERA5_Lamto
python release_test.py ERA5_Lamto

python run.py ERA5_Lamto --config configs/ZDD-PHYS.json --out output/PHYS
python run.py ERA5_Lamto --config configs/ZDD-REF.json --out output/REF
python run.py ERA5_Lamto --config configs/ZDD-STAT.json --out output/STAT
python run.py ERA5_Lamto --config configs/ZDD-NIT.json --out output/NIT

python EXP23d_bis_MODREV/reassess.py
python plot_Lamto_2002.py
```

The CDS download requires an account, accepted dataset terms and local `.cdsapirc` credentials. Dataset: `reanalysis-era5-single-levels`, grid point 6.25° N, 5° W, hourly UTC, January–December 2002. Raw ERA5 is not redistributed.

Original input hashes are in `evidence/tests.json`. Downloaded archives may differ bytewise because of packaging; numerical regression tests remain essential. Use only the intended year in the input directory. Do not run tests with Python `-O`.

The last two commands reproduce selection and figures from archived monthly outputs, without CDS access. The full regression test compares all four configurations against archived annual and monthly means (absolute tolerance 1e-10 cm/s), verifies resistance identity, pathway closure, aerodynamic bound and NH3 algebra. It writes regenerated evidence.

The figure script uses archived monthly values, not the latest arbitrary simulation output.

## Configurations

| Name | Friction floor (m/s) | VPD coefficient | Aerodynamics |
| --- | ---: | ---: | --- |
| ZDD-REF | 0.01 | 0.10 | legacy |
| ZDD-PHYS | 0.10 | 0.30 | Dclip |
| ZDD-STAT | 0.15 | 0.40 | Dclip |
| ZDD-NIT | 0.15 | 0.30 | Dclip |

PHYS is the nominal configuration for Lamto. STAT is the statistical comparison candidate; NIT is the sensitivity candidate selected for the three nitrogen gases (NO₂, NH₃ and HNO₃). REF is the baseline. All five gases are simulated by each configuration.

Vd in cm/s, resistances in s/m, NH3 concentrations in micrograms/m3 and flux in micrograms/m2/s (positive downward).

Optional NH3 exchange requires all three inputs `--nh3`, `--gamma-s`, `--gamma-g`; compensation parameters are not validated.

## Lamto 2002 — Model intercomparison

Monthly dry deposition velocities simulated by ZhangDryDep v1.0.0 at Lamto in 2002 and comparison with published climatologies.

![Lamto 2002 model intercomparison](Lamto_2002_ZDD_comparison.png)

The comparison includes the four ZhangDryDep configurations and published climatologies from Adon et al. (2013) and Donnou et al. (2026), the latter for ozone only.

## Scientific scope

Model-derived climatologies, not independent observations. Digitized references are provisional (`approved=0`), dispersion bars unavailable. No candidate met all strict criteria.

Dclip, dew and some molecular/radiation parameters require further audit. Urban parameterization is not implemented.

See `docs/` for provenance and limitations. Core scientific source files preserved; release test extended to NIT. No claim of independent validation.

## References

- Zhang et al. (2003), https://doi.org/10.5194/acp-3-2067-2003
- Adon et al. (2013), https://doi.org/10.5194/acp-13-11351-2013
- Donnou et al. (2026), https://doi.org/10.1016/j.apr.2026.103297
- Hersbach et al. (2020), https://doi.org/10.1002/qj.3803
- ERA5 dataset: https://doi.org/10.24381/cds.adbb2d47

## License and citation

The original ZhangDryDep source code is distributed under the [MIT License](LICENSE).

Copyright (c) 2026 Julien Bahino.

Third-party materials and datasets remain subject to their respective rights and terms of use.

If you use ZhangDryDep in your research, please cite:

Bahino, J. (2026). *ZhangDryDep* (Version 1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25086137

Author ORCID: https://orcid.org/0000-0001-9324-9443

DOI for all versions: https://doi.org/10.5281/zenodo.25086136
