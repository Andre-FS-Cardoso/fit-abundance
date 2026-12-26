```markdown
---
title: 'Fit-abundace: A Python package for fit chemical abundance gradients'
tags:
  - Python
  - astronomy
  - abundance gradients
  - spiral galaxies
authors:
  - name: André Felie de Siqueira Cardoso
    orcid: 0000-0003-1097-3247
    equal-contrib: true
    affiliation: "1" # (Multiple affiliations must be quoted)
  - name: Author Oscar Cavichia
    orcid: 0000-0002-7103-8036
    equal-contrib: true # (This is how you can denote equal contributions between multiple authors)
    affiliation: 2
affiliations:
 - name: PPGCosmo, Núcleo Cosmo - Ufes, CCE, Universidade Federal do Espírito Santo, Av. Fernando Ferrari, 540, 29075-910 Vitória, ES, Brazil
   index: 1
   ror: 00hx57361
 - name: Instituto de Física e Química, Universidade Federal de Itajubá, Av. BPS, 1303, 37500-903 Itajubá-MG, Brazil
   index: 2
date: 28 September 2026
bibliography: paper.bib

# Optional fields for papers that are part of a joint submission.
# For example, submitting to a AAS journal too, see this blog post:
# https://blog.joss.theoj.org/2018/12/a-new-collaboration-with-aas-publishing
#
# If you are not making a joint submission you should remove these lines.
#
aas-doi: 10.3847/xxxxx <- update this with the DOI from AAS once you know it.
aas-journal: Astrophysical Journal <- The name of the AAS journal.
---

# Summary

O pacote `fit_abundance` é uma ferramenta desenvolvida para calcular abundâncias químicas e para fazer os ajustes dos gradientes radias em galáxias utilizando dados de espectroscopia de regiões HII (regiões de formação estelar). Para realizar essas análises, diversas etapas são necessárias, como a conversão das posições observadas em distâncias físicas galactrocêntricas, correção da extinção, determinação das abundâncias químicas, seleção das regiões HII, e a seleção do melhor modelo que melhor ajusta os dados. Todos esses procedimentos são essenciais para o estudo de evolução química de galáxias.

Na literatura, diversas metologias estão disponíveis para esses estudos. Neste sentido, o pacote `fit_abundance` tem implementado diversos calibradores de abundância, critérios de seleção de regiões HII e leis de extinção, o que permite ao usuário escolher diferentes metodologias para derivar as abundâncias químicas e os gradientes de abundância. Mais do que isso, uma particularidade deste pacote, é a seleção automática do melhor modelo do gradiente de abundância química, baseado unicamente no critério de informação do Akaike (AIC), sem a supervisão humana. Esta metologia para seleção do melhor modelo é particularmente útil, pois realizar ajustes de modelos lineares segmentados contínuos, com mudanças nos gradientes, são desafiadores. Sendo assim, o pacote fit_abundance combina diferentes metodologias e aplica um critério estatísitco rigoroso e eficiente para descrever os dados.

# Statement of need

Gradientes de abunâncias químicas fornecem informações importantes sobre a evolução químicas das galáxias, mas suas análises dependem de uma diversa sequência de processamento e modelagem de dados. O pacote `fit_abundance` fornece uma implementação útil, reduzindo drasticamente a necessidade de desenvolver repetidamente códigos específicos para cada análise. Este pacote implementa um fluxo de trabalho inicialmente desenvolvido para a análise apresentada em [@Cardoso2025]. Ao integrar esses procedimentos em um único pacote Python, o fit_abundance oferece aos pesquisadores que atuam na área de astronomia extragaláctica uma ferramenta prática para a análise de gradientes de abundância química e a comparação de diferentes abordagens metodológicas. A escolha do melhor modelo, baseado no critério AIC, garante robustez no resultado final, o que permite uma maior confiabilidade no resultados obtidos.

# State of the field

O estudo de evolução química de galáxias espirais possui uma questão em aberto relacionada com o gradiente de abundância de oxigênio. Segundo o modelo de evolução química mais aceito pela comunidade astronômica, as galáxias espirais deveriam apresentar um gradiente linear único, indicando que a região interna dos disco galáctico formou-se primeiro que as regiões periféricas. Contudo, observações recentes mostram que algumas galáxias apresentam anomalias nos seus gradientes de abundância, apresentando gradientes onde retas lineares que ajustam os dados mudam de direção, ou seja, a distribuição dos dados observado variam consideravelmente da previsão teórica. Isso é particularmente intrigante do ponto de vista observacional, pois compreender o que pode estar acarretando essas anomalias, permite maior uma compreensão da evolução química das galáxias e, consequentemente, contribui para a compreensão do universo.

Sendo assim, o `fit_abundance` foca especificamente na ajuste automático desses gradientes radiais de abundâncias químicas. afim de garantir um resultado estatisticamente consistente. Na literatura, diferentes autores propuseram diferentes abordagens para selecionar uma região HII, bem como para calcular as abundâncias químicas. Sendo assim, afim de fornecer um pacote mais completo, o `fit_abundance` permite escolher, por exemplo, qual critério de seleção de regiões HII o usuário quer aplicar na análise, bem como permite escolher qual o método usar para calcular as abundâncias químicas.

# Software design

O pacote `fit_abundance` é organizado em módulos, sendo que cada módulo realiza uma tarefa diferente. O módulo `distance.py` calcula as distâncias físicas das regiões HII. O módulo `abunance.py` calcula as abundâncias químicas. O módulo `criteria.py` seleciona as regiões HII. O módulo `models.py` ajusta os gradientes e escolhe o melhor modelo. O módulo `plot.py` é responsável por exibir o ajuste do gradiente radial, caso seja de interesse do usuário. Por fim, o módulo `fit_OH.py` compila todos esses módulos forncendo o resultado final para o usuário.

Para que seja possível utilizar o `fit_abundance`, diversas informações devem ser fornecidas, dentre elas, por exemplo, a ascensão reta e a declinação da galáxia a ser estudada, bem como os fluxos das linhas de emissão necessárias para os cálculos das abundâncias. Um guia de usuário explicando cada um dos parâmetros é disponibilizado no repositório para auxiliar o usuário.

Como o `fit_abundance` foi pensado para automatizar a análise de um grande número de galáxias, o usuário possui algumas opções de salvar tabelas e figuras que são geradas durante as rotinas. No entanto, caso o usuário decida visualizar os gráficos gerados após as análises em cada módulo, o usuário deve obter as figuras apresentadas na figura 1.

![Gráfico BPT da galáxia IC 1151.\label{fig:BPT_IC1151}](BPT_IC1151.png)

# Research impact statement

`fit_abundance` was developed from the computational methodology used to analyze oxygen
abundance gradients in 147 spiral galaxies in Cardoso et al. (2025) [@Cardoso2025].
The software was subsequently used to perform additional scientific analyses, providing a
reusable implementation of the methodology for future studies of galaxy chemical abundance gradients.

# Mathematics

Single dollars ($) are required for inline mathematics e.g. $f(x) = e^{\pi/x}$

Double dollars make self-standing equations:

$$\Theta(x) = \left\{\begin{array}{l}
0\textrm{ if } x < 0\cr
1\textrm{ else}
\end{array}\right.$$

You can also use plain \LaTeX for equations
\begin{equation}\label{eq:fourier}
\hat f(\omega) = \int_{-\infty}^{\infty} f(x) e^{i\omega x} dx
\end{equation}
and refer to \autoref{eq:fourier} from text.

# Citations

Citations to entries in paper.bib should be in
[rMarkdown](http://rmarkdown.rstudio.com/authoring_bibliographies_and_citations.html)
format.

If you want to cite a software repository URL (e.g. something on GitHub without a preferred
citation) then you can do it with the example BibTeX entry below for @fidgit.

For a quick reference, the following citation commands can be used:
- `@author:2001`  ->  "Author et al. (2001)"
- `[@author:2001]` -> "(Author et al., 2001)"
- `[@author1:2001; @author2:2001]` -> "(Author1 et al., 2001; Author2 et al., 2002)"

# Figures

Figures can be included like this:
![Caption for example figure.\label{fig:example}](figure.png)
and referenced from text using \autoref{fig:example}.

Figure sizes can be customized by adding an optional second parameter:
![Caption for example figure.](figure.png){ width=20% }

# AI usage disclosure

No generative AI tools were used in the development of this software, the writing
of this manuscript, or the preparation of supporting materials.

# Acknowledgements

We acknowledge contributions from Brigitta Sipocz, Syrtis Major, and Semyeong
Oh, and support from Kathryn Johnston during the genesis of this project.

# References

```
