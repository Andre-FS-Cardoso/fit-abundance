---
title: 'Fit-abundace: A Python package for fit chemical abundance gradients'
tags:
  - Python
  - astronomy
  - abundance gradients
  - spiral galaxies
authors:
  - name: André Felipe de Siqueira Cardoso
    orcid: 0000-0003-1097-3247
    equal-contrib: true
    affiliation: 1 # (Multiple affiliations must be quoted)
  - name: Author Oscar Cavichia
    orcid: 0000-0002-7103-8036
    equal-contrib: true # (This is how you can denote equal contributions between multiple authors)
    affiliation: 2
affiliations:
 - name: PPGCosmo, Núcleo Cosmo - Ufes, CCE, Universidade Federal do Espírito Santo, Av. Fernando Ferrari, 540, 29075-910 Vitória, ES, Brazil
   index: 1
   # ror: 00hx57361
 - name: Instituto de Física e Química, Universidade Federal de Itajubá, Av. BPS, 1303, 37500-903 Itajubá-MG, Brazil
   index: 2
date: 28 September 2026
bibliography: paper.bib
---

# Summary

The `fit_abundance` package is a tool developed to calculate chemical abundances and fit radial chemical abundance gradients in spiral galaxies using spectroscopic data from HII regions (star formation regions). To perform these analyses, several steps are necessary, such as converting observed positions into physical galactocentric distances, correcting for extinction, determining chemical abundances, selecting HII regions, and choosing the model that best fits the data. All these procedures are essential for studying the chemical evolution of spiral galaxies.

In the literature, several methodologies are available for these studies. In this context, the `fit_abundance` package implements various abundance calibrators, HII region selection criteria, and extinction laws, allowing users to choose different methodologies to derive chemical abundances and their gradients. Moreover, a distinctive feature of this package is the automatic selection of the best chemical abundance gradient model based on the Akaike Information Criterion (AIC), without human supervision. This model selection methodology is particularly useful because fitting continuous segmented linear models with varying gradients is challenging. Therefore, the `fit_abundance` package combines different methodologies and applies a rigorous and efficient statistical criterion to describe the data.

# Statement of need

Chemical abundance gradients provide important information about the chemical evolution of spiral galaxies, but their analysis depends on a diverse sequence of data processing and modeling steps. The `fit_abundance` package provides a useful implementation, drastically reducing the need to repeatedly develop specific code for each analysis. This package implements a workflow initially developed for the analyses presented in `[@Cardoso2025]`. By integrating these procedures into a single Python package, `fit_abundance` offers researchers working in extragalactic astronomy a practical tool for analyzing chemical abundance gradients and comparing different methodological approaches. Choosing the best model based on the AIC criterion ensures robustness in the final results, allowing the complexity of the selected model to be based on purely statistical analyses.

# State of the field
The study of chemical evolution in spiral galaxies involves an open question in astronomy related to the oxygen abundance gradient. According to the most widely accepted chemical evolution model in the astronomical community, spiral galaxies should exhibit a single linear gradient, indicating that the inner region of the galactic disc formed earlier than the peripheral regions. However, recent observations show that some galaxies exhibit anomalies in their abundance gradients, where the linear segments fitting the data change direction, i.e, the distribution of the observed data deviates considerably from theoretical predictions. This is particularly intriguing from an observational point of view, as understanding what causes these anomalies allows for a better understanding of the chemical evolution of spiral galaxies and, consequently, contributes to our understanding of the universe.

Therefore, `fit_abundance` focuses specifically on the automatic fitting of these radial chemical abundance gradients to ensure statistically consistent results. In the literature, different authors have proposed various approaches for selecting HII regions as well as calculating chemical abundances. To provide a more comprehensive package, `fit_abundance` allows users to choose, for example, which HII region selection criterion to apply in their analyses, as well as which method to use for calculating chemical abundances.

# Software design

The `fit_abundance` package is organized into modules, where each module performs a specific task. The module `distance.py` calculates the physical distances of the HII regions. The module `abundance.py` computes the chemical abundances. The module `criteria.py` selects the HII regions. The module `models.py` fits the gradients and selects the best model. The module `plot.py` is responsible for displaying the radial gradient fit, if desired by the user. Finally, the module `fit_OH.py` integrates all these modules, providing the final output to the user.

To use the `fit_abundance`, several inputs must be provided, such as the right ascension and declination of the target galaxy, as well as the emission line fluxes required to calculate the abundances. A User Guide explaining each parameters is available in the repository to assist users. Since `fit_abundance` was designed to automate the analysis of a large number of galaxies, user have the option to save the tables and figures generated during the routines.

# Examples

Data for two galaxies are available in the repository so users can understand how to use the code. For the galaxy IC 1151, when running the example script, users will obtain Figure \autoref{fig:fit_IC1151}, which shows the best fit model for the oxygen abundance gradient. The `fit_abundance` package fits three different models, such as a single linear profile without any break in the gradient; a profile with one break; and a profile with two breaks. It then selects the model that statistically best describes the data. For IC 1151, as shown in Figure \autoref{fig:fit_IC1151}, the model that best describes the data is the single linear profile.

![Fit of the single linear profile of IC 1151. The red line represetn the best model fitted.\label{fig:fit_IC1151}](IC1151_PP04_O3N2_KA03.png)

`fit_abundance` also includes a function that combines the statistical weights of all three fitted models. Since different fits can describe the same data, users can opt for a model that combines the statistical weight of each individual fit. In this case, the parameters of the final model are a weighted average of all three models. By selecting this option, users obtain Figure \autoref{fig:fit_averaged_IC1151}, which presents the combined fit of all models.

![Combined linear fit of galaxy IC 1151. The orange curve represent the combined fit, showing the fit the better describe the datas.\label{fig:fit_averaged_IC1151}](IC1151_PP04_O3N2_KA03_averaged.png)

Looking at Figures \autoref{fig:fit_IC1151} and \autoref{fig:fit_averaged_IC1151}, it becomes evident that the curve describing the data changes considerably. This comparison highlights how difficult it can be to characterize radial chemical abundance gradients. In Figure \autoref{fig:fit_IC1151}, the single linear profile is the most statistically supported model to describe the data. On the other hand, the remaining models still carry statistical weight and can also describe the data, although with less statistical support. Therefore, being able to compare these methodologies independently is an extremely useful tool in the context of chemical abundance gradients.

# Research impact statement

The fit_abundance package was developed based on the methodology used to analyze oxygen abundance gradients in 147 spiral galaxies in `[@Cardoso2025]`. In `[@Cardoso2025]`, the entire procedure described here was performed individually for each galaxy. Given the large volume of data that new telescopes obtain each year, automated tools and statistical applications are becoming increasingly important for the entire scientific community.

# AI usage disclosure

No AI tools were used to write the source code. ChatGPT-4 was used to identify inconsistencies in the code and to correct grammatical errors in this paper and the User Guide. ChatGPT-4 was also used to assist in creating the test files that verify the code's functionality.

# Acknowledgements

A. F. S. C. acknowledges financial support from FAPES (grants No. 014/2023).

# References
