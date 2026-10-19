# Development of a tool for automated processing and functional interpretation of proteomic data
> Master's thesis (TFM) - Master en Bioinformática y Biología computacional

--- 

## Overview

This project aims to design a tool that automates the functional analysis of differential proteomic data.  Starting from the output of [NADIA](https://github.com/sciordia/NADIA), a previously validated R package for statistical analysis of proteomic data, integrates curated functional inference tools to enable systematic, reproducible, and interpretable biological insights.

## Objetives

### Specific objectives
 
1. Prospective analysis of existing functional interpretation tools.
2. Design of the functional analysis assembly.
3. Adaptation of the statistical analysis output to the functional analysis pipeline.
4. Integration of selected functional analysis tools into an R package.
5. Evaluation of the designed tool using an *ad hoc* experiment.
6. Design and development of the output format.

## Workflow

![](./pics/functional_analysis_workflow.png)

**Figure 1. Workflow of the functional analysis tool.** $\color{red}{\textsf{On development}}$

## Installation
 
> ⚠️ The tool is currently under development. Installation instructions will be updated upon release.
 
```r
# Install from GitHub (development version)
# install.packages("devtools")
devtools::install_github("delaconcepcioncarlota/packagename")
```

## Structure
```
PROA/
├── DESCRIPTION
├── NAMESPACE (Not yet)     
└── R/
    ├── loading_data
        ├── loading_nadia.R
        └── loading_spectronaut.R
    ├── functional_analysis
    └── processing_DEPs.R
```

## Author
 
### **Carlota de la Concepción Ruiz**

Máster en Bioinformática y Biología Computacional

Universidad Autónoma de Madrid
 
### Supervisors

**Fernando Corrales**

Proteomics CNB

**Sergio Ciordia**

Proteomics CNB
