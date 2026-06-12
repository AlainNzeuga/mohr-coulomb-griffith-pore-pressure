# mohr-coulomb-griffith-pore-pressure
Geomechanical stress visualiser and critical pore pressure tool in Julia
# Critical Pore Pressure Analysis — Mohr-Coulomb/Griffith Framework

## Description
Julia implementation of a geomechanical stress visualiser and analytical tool 
for computing critical pore pressure thresholds in sandstone reservoirs.

Companion code for the manuscript:
**"Critical pore pressure analysis in sandstone reservoirs using a composite 
Mohr-Coulomb–Griffith failure framework"**
*Nzeuga et al., Scientific Reports (under review)*

## Requirements
- Julia v1.9 or higher
- GLMakie v0.8
- CairoMakie
- LinearAlgebra (standard library)
- Statistics (standard library)

## Installation
```julia
using Pkg
Pkg.add(["GLMakie", "CairoMakie"])
```

## Usage
To reproduce all manuscript figures:
```julia
julia Geomachanical_stress-visualiser.jl
```

To reproduce the validation figure (Figure 3):
```julia
julia Model_Validation.jl
```

## Parameters used in the manuscript
| Parameter | Value |
|-----------|-------|
| σ₁        | 10.414 MPa |
| σ₃        | 7.586 MPa  |
| C         | 2.0 MPa    |
| ϕ         | 30°        |
| T₀        | −1.5 MPa   |
| α         | 1.0        |
| Pfc_shear | 9.64 MPa   |
| Pfc_tension | 9.09 MPa |

## Authors
Alain Rodrigue Nzeuga et al.
EGEM, University of Ngaoundere, Cameroon

## Licence
MIT
