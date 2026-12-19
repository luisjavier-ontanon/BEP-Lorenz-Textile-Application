# Geometric Mapping of the Lorenz Projection into a Bi-Elliptic Domain: Methodology and Textile Application

**Author:** Luis Javier Ontañón García Pimentel.  
**Affiliation:** Universidad Autónoma de San Luis Potosí.  
**Project:** EDIESCA 2026. 

[![Open in MATLAB Online](https://www.mathworks.com/images/responsive/global/open-in-matlab-online.svg)](https://matlab.mathworks.com/open/github/v1?repo=YOUR_GITHUB_USERNAME/BEP-Lorenz-Textile-Application&file=BEP_Lorenz_Textile_Application.m)

## Overview

This repository contains the MATLAB implementation and geometric construction associated with the **Bi-Elliptic Projected Lorenz (BEP Lorenz) representation**.

The method maps the two-dimensional projection of the classical Lorenz attractor, defined by the coordinates \((u,v)=(x,-z)\), into a bounded domain composed of two congruent, oppositely inclined elliptical disks sharing a common upper point.

The mapping combines lobe-wise Principal Component Analysis (PCA), radial normalization, and logistic blending. An analytical containment test is used to verify that the resulting points lie within the prescribed bi-elliptic domain.

The BEP Lorenz representation is a post-processed geometric mapping of the Lorenz projection; it does not define a new autonomous dynamical system.

## Repository contents

```text
BEP-Lorenz-Textile-Application/
│
├── README.md
├── BEP_Lorenz_Textile_Application.m
│
├── GeoGebra/
│   └── Bi_Elliptic_Discs.ggb
│
└── Figures/
    ├── fig_bep_lorenz_mapping.png
    ├── fig_corr_sums.png
    ├── fig_local_slopes.png
    └── fig_textile_realization.png   (optional)
```

## MATLAB implementation

The main script, `BEP_Lorenz_Textile_Application.m`, provides the numerical implementation of the BEP Lorenz mapping and its associated analysis.

The code includes:

- Numerical integration of the classical Lorenz system.
- Construction of the two inclined elliptical disks.
- Separation of the projected trajectory into left and right lobes.
- Independent PCA-based transformations for each lobe.
- Radial normalization and logistic blending of the candidate mappings.
- Analytical and polygon-based checks of geometric containment.
- Estimation of the correlation dimension of the original and mapped point clouds.
- Generation of plots and numerical results for evaluating the mapping.

### Opening the code in MATLAB Online

Click the **Open in MATLAB Online** button at the top of this page. MATLAB Online will open the GitHub repository and provide access to the MATLAB script.

Alternatively, the repository can be cloned or downloaded and opened using a local MATLAB installation.

To execute the main script, navigate to the repository folder and run:

```matlab
BEP_Lorenz_Textile_Application
```

**Software:** MATLAB 2026 is the development environment for this implementation. The script uses MATLAB numerical and geometric functions, including `ode45` and `polyshape`.

## Data configurations

Two sample sets are used for different purposes in the study.

| Application | Integration final time | Retained samples | Sampling interval |
|---|---:|---:|---:|
| Textile point pattern | \(t_f=80\) | 6,501 | 0.01 |
| Numerical analysis | \(t_f=200\) | 18,501 | 0.01 |

In both configurations, the initial transient corresponding to \(t<15\) is discarded.

The **6,501-point dataset** is used to construct the point pattern applied to the textile realization.

The **18,501-point dataset** is used for the numerical analysis of the original and BEP-mapped point clouds, including the correlation-dimension estimation.

## Figures and numerical validation

The following figures are intended to document the geometric mapping and support the numerical results reported in the accompanying research chapter.

### 1. Geometric mapping

`Figures/fig_bep_lorenz_mapping.png`

This figure should show the original two-dimensional Lorenz projection, the two elliptical disks defining the target domain, and the resulting BEP Lorenz point cloud. It provides a visual assessment of the geometric transformation and the location of the mapped points relative to the prescribed domain.

### 2. Correlation sums

`Figures/fig_corr_sums.png`

This log-log plot compares the correlation sums of the original Lorenz projection and the BEP Lorenz representation. The selected fitting intervals and their corresponding linear regressions are included to document the estimation of the correlation dimension.

For the 18,501-point dataset and Theiler window \(W=50\), the reported estimates are:

| Point cloud | Correlation dimension \(D_2\) |
|---|---:|
| Original Lorenz projection | 1.99335 |
| BEP Lorenz representation | 1.82326 |

### 3. Local slopes

`Figures/fig_local_slopes.png`

This figure presents the local slopes of the correlation-sum curves as a function of scale. It helps assess the stability of the selected fitting intervals and provides an additional diagnostic beyond the coefficient of determination of the linear regressions.

The analysis uses a Theiler window of \(W=50\), corresponding to a temporal exclusion of 0.5 time units.

The correlation-dimension values are statistical geometric descriptors of the finite two-dimensional point clouds. Their comparison does not, by itself, establish preservation or destruction of an invariant of the original Lorenz dynamical system.

### 4. Textile realization (optional)

`Figures/fig_textile_realization.png`

If included, this image documents the physical textile application obtained from the 6,501-point BEP Lorenz dataset.

## GeoGebra construction

The `GeoGebra/Bi_Elliptic_Discs.ggb` file contains the editable geometric construction of the two elliptical disks defining the BEP domain.

The construction can be opened and modified using [GeoGebra](https://www.geogebra.org/).

An online version of the geometric construction is also available at:

[Bi-Elliptic Geometry – GeoGebra](https://www.geogebra.org/m/kshfruyu)


## Visual Results

### 1. Textile realization

The following image presents the textile application associated with the BEP Lorenz representation, based on the 6,501-point dataset.

![BEP Lorenz textile realization](Figures/BEP_garment_6501.png)

### 2. Correlation sums

The following figure compares the correlation sums of the original Lorenz projection and the BEP Lorenz representation.

![Correlation sums](Figures/fig_corr_sums.png)

### 3. Local slopes

The local slope analysis provides an additional diagnostic for assessing the stability of the selected scaling regions used in the correlation-dimension estimation.

![Local slopes](Figures/fig_local_slopes.png)



## Reproducibility

The MATLAB script provides the numerical procedure used to generate the BEP Lorenz representation and perform the associated geometric and correlation-dimension analyses.

The repository is intended to support inspection, reproduction, and further development of the method. For comparison with the results reported in the research chapter, the simulation parameters, transient removal, sampling interval, and Theiler window should be kept consistent with the configurations described above.

## Citation

If you use this code or the geometric construction in academic work, please cite the associated research chapter:

**Ontañón García Pimentel, L. J.** (2026). *Geometric Mapping of the Lorenz Projection into a Bi-Elliptic Domain: Methodology and Textile Application*. [Insert book/chapter publication details when available.]

## License

[Specify the license for this repository.]

Until a license is added, the code and materials remain subject to the default copyright terms. Please contact the author regarding reuse or redistribution.
