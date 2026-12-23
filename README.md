# fit_abundance

The **fit_abundance** package is designed to calculate chemical abundances and fit radial abundance gradients in galaxies using spectroscopic data from H II regions. These analyses involve several independent steps, including converting observed positions into physical galactocentric distances, correcting for extinction, determining chemical abundances, selecting H II regions, and selecting statistical models for abundance gradient fitting. These procedures are essential for comparing different methodological approaches.

The **fit_abundance** package integrates these procedures into an automated workflow. It implements several abundance calibrators, H II region selection criteria, and extinction laws available in the literature, allowing users to investigate how different methodological choices affect the derived chemical abundances and abundance gradients. In addition, the software automatically compares different gradient models using the Akaike Information Criterion (AIC), providing a systematic criterion for model selection. This is particularly useful because fitting continuous piecewise linear models that account for changes in gradient can be challenging.

The software implements a workflow initially developed for the analysis presented in Cardoso et al. (2025), incorporating galactocentric distance calculations, extinction corrections, oxygen abundance determination, H II region selection, gradient fitting, statistical model selection, and diagnostic visualization. By integrating these procedures into a single Python package, **fit_abundance** provides researchers working in extragalactic astronomy with a practical tool for chemical abundance gradient analysis and methodological comparisons.

---

## Features

The pipeline performs the following steps:

1. Deprojection of H II region positions.
2. Extinction correction of emission-line fluxes.
3. Calculation of oxygen and nitrogen abundances using strong-line calibrators.
4. Selection of H II regions based on spectral diagnostic criteria.
5. Fitting of radial abundance gradients.
6. Automatic model selection using the Akaike Information Criterion (AIC).
7. Generation of radial abundance gradient plots.
8. Generation of diagnostic BPT diagrams.
9. Optional export of intermediate and final results to CSV files.

---

## Implemented abundance calibrators

The following strong-line calibrators are implemented:

- **PP04 (O3N2)** — Pettini and Pagel (2004)
- **PP04 (N2)** — Pettini and Pagel (2004)
- **PP04 (N2) polynomial** — Pettini and Pagel (2004)
- **M13 (O3N2)** — Marino et al. (2013)
- **M13 (N2)** — Marino et al. (2013)
- **D16** — Dopita et al. (2016)
- **T04** — Tremonti et al. (2004)
- **KD02** — Kewley and Dopita (2002)
- **P10_ONS** — Pilyugin et al. (2010)
- **P10_ON** — Pilyugin et al. (2010)
- **PM11** — Pilyugin and Mattsson (2011)
- **PG16_R** — Pilyugin and Grebel (2016)
- **PG16_S** — Pilyugin and Grebel (2016)
- **ROR2** — Rosales-Ortega et al. (2026)
- **RON2** — Rosales-Ortega et al. (2026)
- **ROO3N2** — Rosales-Ortega et al. (2026)
- **RON2O2** — Rosales-Ortega et al. (2026)
- **NH_PG16_R** — Pilyugin and Grebel (2016)
- **NO_PG16_R** — Pilyugin and Grebel (2016)
- **NO_F22** — Florido et al. (2022)

---

## Implemented selection criteria for H II regions

- **ST06** : Stasińska et al. (2006)
- **KA03** : Kauffmann et al. (2003)
- **KE01** : Kewley et al. (2001)
- **KE6A** : Kewley et al. (2001) with EW(Hα) ≥ 6 Å
- **CF11** : Cid Fernandes et al. (2011)
- **EP20** : Espinosa-Ponce et al. (2020)

---

## Implemented extinction laws

- **F99** : Fitzpatrick (1999) and Cavichia et al. (2010)
- **C89** : Cardelli et al. (1989)
- **C00** : Calzetti et al. (2000)

---

## Testing

To ensure scientific integrity and code reliability, we provide a suite of automated tests. The automated test suite covers the main computational routines of the package, including distance calculations, extinction corrections, abundance determinations, and gradient fitting.

1- Install pytest:

```bash
pip install pytest
```

2- Run the tests:

```bash
pytest
```

---

## Installation

Clone the repository:

```bash
git clone https://github.com/Andre-FS-Cardoso/fit-abundance.git
cd fit-abundance
```

Install the required dependencies:

```bash
pip install -r requirements.txt
```

Install the package locally:

```bash
pip install -e .
```

---

## Dependencies

The package requires the following Python libraries:

- Python >= 3.10
- numpy
- pandas
- matplotlib
- statsmodels
- piecewise-regression

---

## Example

For a detailed explanation of the input parameters, available options, and output interpretation, see the User Guide available in the repository. The files HII.NGC0309.flux_elines.csv, HII.IC1151.flux_elines.csv and data_galaxies.csv are available in /examples. To run the example, navigate to the `examples` directory and execute:

cd examples
python example.py

```python
from fit_abundance import fit_final
import pandas as pd

###############################################################################

name = 'NGC0309'

galaxy_data = pd.read_csv("data_galaxies.csv")
galaxy = galaxy_data.loc[galaxy_data['galaxy'] == name].iloc[0]

ra0 = galaxy['ra0']
dec0 = galaxy['dec0']
pa = galaxy['pa']
ba = galaxy['ba']
re = galaxy['re']
d = galaxy['dist']

###############################################################################

flux = pd.read_csv(f"HII.{name}.flux_elines.csv")

ra = flux["RA"]
dec = flux["DEC"]
EWHa = flux["EWHa6562"]
HIIREGID = flux["HIIREGID"]
Hb4861 = flux["fluxHb4861"]
eHb4861 = flux["e_fluxHb4861"]
OII3727 = flux["fluxOII3727"]
eOII3727 = flux["e_fluxOII3727"]
OIII4958 = flux["fluxOIII4958"]
eOIII4958 = flux["e_fluxOIII4958"]
OIII5006 = flux["fluxOIII5006"]
eOIII5006 = flux["e_fluxOIII5006"]
Ha6562 = flux["fluxHa6562"]
eHa6562 = flux["e_fluxHa6562"]
NII6548 = flux["fluxNII6548"]
eNII6548  = flux["e_fluxNII6548"]
NII6583 = flux["fluxNII6583"]
eNII6583 = flux["e_fluxNII6583"]
SII6716 = flux["fluxSII6716"]
eSII6716 = flux["e_fluxSII6716"]
SII6730 = flux["fluxSII6730"]
eSII6730 = flux["e_fluxSII6730"]

###############################################################################

calibrator = 1
criterion = "KA03"

###############################################################################

results = fit_final(
        name, HIIREGID=HIIREGID, ra=ra, ra0=ra0, dec=dec, dec0=dec0,
        pa=pa, ba=ba, d=d, re=re, EWHa=EWHa,
        Hb4861=Hb4861, eHb4861=eHb4861,
        Ha6562=Ha6562, eHa6562=eHa6562,
        OII3727=OII3727, eOII3727=eOII3727,
        OIII4958=OIII4958, eOIII4958=eOIII4958,
        OIII5006=OIII5006, eOIII5006=eOIII5006,
        NII6548=NII6548, eNII6548=eNII6548,
        NII6583=NII6583, eNII6583=eNII6583,
        SII6716=SII6716, eSII6716=eSII6716,
        SII6730=SII6730, eSII6730=eSII6730,
        calibrator=calibrator,
        criterion=criterion,
        n_boot=2000,
        plot_mode = 'averaged',
        show_graph_bpt=True,
        save_abundance=True,
        save_oh_criteria=True,
        save_BPT=True,
        save_model_selection=True,
        save_graph=True,
        show_graph=True,
        )

print(results)
```
---

## Output

The software returns a dictionary containing the fitted parameters of the abundance gradient.

Optionally, it can generate:

- Tables of selected H II regions.
- Tables containing model-selection statistics.
- Tables of chemical abundances.
- BPT diagnostic diagrams.
- Radial abundance gradient plots.
- CSV files containing intermediate and final results.

---

## Authors

André Felipe de Siqueira Cardoso

Oscar Cavichia

---

## Citation

If you use this software in scientific work, please cite:

Cardoso, A. F. S. and Cavichia, O. (2026)

*fit_abundance: A Python tool for fitting oxygen abundance gradients in galaxies*

---

## License

This project is licensed under the MIT License.
