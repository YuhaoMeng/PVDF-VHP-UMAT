# PVDF-VHP-UMAT

Abaqus/Standard user material subroutine (UMAT) of a three-dimensional finite-strain
visco-hyperelastic-plastic model for poly(vinylidene fluoride) (PVDF), with the calibrated
material parameters and single-element input files.

The model is described in:

> G.L. de Oliveira, A.J. Ariza Gomez, M.A. Vaz, M.F. da Costa, M. Caire, M. Nikforooz, Y. Meng,
> A visco-hyperelastic-plastic model for PVDF across wide ranges of temperature and strain rate
> (submitted to Mechanics of Materials).

## Model

- Multiplicative split of the deformation gradient into visco-hyperelastic and plastic parts.
- Alexander strain energy function on the isochoric response, with a logarithmic volumetric term.
- Quasi-linear viscoelasticity with a Prony series (21 terms) and the WLF shift factor.
- Isochoric plastic flow driven by the equivalent logarithmic strain beyond a
  temperature-dependent yield strain. The yield strain was identified from strain recovery tests.
- Consistent tangent obtained by perturbation of the deformation gradient.

Calibrated range: temperatures from −10 to 90 °C, strain rates from 1e-3 to 1e-1 1/s, true strains
up to 0.5, uniaxial tension and stress relaxation.

## Contents

| Folder | Content |
|---|---|
| `src/` | `UMAT_PVDF_VHVP.for`, the UMAT (fixed-form Fortran). |
| `material/` | `PVDF_material_block.inp`, the `*Material` block with the calibrated parameters. |
| `examples/tension_single_element/` | Uniaxial tension at −10, 23, 45 and 90 °C and 0.1, 0.01 and 0.001 1/s (`PVDF_tension_<T>_<rate>.inp`). |
| `examples/relaxation_single_element/` | Multistep stress relaxation at −10, 23, 45 and 90 °C (`PVDF_relax_<T>.inp`). |

## Usage

Units: mm, s, MPa, °C. Supported elements: 3D solids, plane strain and axisymmetric elements.
Plane stress is not supported.

```
abaqus job=PVDF_tension_23C_r1e-1 user=../../src/UMAT_PVDF_VHVP.for interactive
```

The material needs 82 constants and 147 solution-dependent state variables for the 21-term Prony
series (`NSTATV >= 21 + 6 * NPR`). The first five state variables are the accumulated plastic
strain, the equivalent logarithmic strain, its maximum, log10 of the shift factor and the von Mises
stress. A Fortran compiler linked to Abaqus is required.

## Calibrated parameters

The parameters in `material/PVDF_material_block.inp` and in the examples are those of the paper (Table 3).

| T (°C) | c1 (MPa) | c2 (MPa) | c3 (MPa) | η | γ | Yield strain |
|---|---|---|---|---|---|---|
| −10 | 27.6 | 3.26 | 28.4 | 0.606 | 0.01004 | 0.0292 |
| 23 | 27.6 | 3.26 | 28.4 | 0.606 | 0.01004 | 0.0190 |
| 45 | 27.6 | 3.31 | 35.7 | 0.635 | 0.01252 | 0.0177 |
| 90 | 27.6 | 4.03 | 40.1 | 0.609 | 0.02087 | 0.0118 |

Plastic flow: p = 0.767, q = 1.512. Bulk modulus K = 5000 MPa. WLF: T0 = 23 °C, d1 = 65.13,
d2 = 507.48 K. Prony series: g0 = 0.0955 and 21 terms (g_i, tau_i at 23 °C).

## Material constants (PROPS)

| No. | Symbol | Meaning |
|---|---|---|
| 1 | K | Bulk modulus (MPa) |
| 2 | T0 | WLF reference temperature |
| 3, 4 | d1, d2 | WLF constants |
| 5, 6 | p, q | Plastic flow constant and exponent |
| 7 | sigy | Yield stress gate (MPa); a value <= 0 switches the gate off |
| 8 | KFLOW | 1: flow only beyond the previous maximum of the equivalent strain; 2: flow whenever the equivalent strain increases beyond the yield strain |
| 9 | NT | Number of temperature rows (1 to 10) |
| 10 | NPR | Number of Prony terms (1 to 40) |
| 11 | g0 | Long-term normalized modulus |
| 12 | PERT | Perturbation size for the tangent (0 gives 1e-7) |
| 13 to 12 + 7 NT | | NT rows: T, c1, c2, c3, eta, gamma, yield strain |
| then 2 NPR values | | NPR pairs: g_i, tau_i |

Data lines hold eight values each. Linear interpolation is applied between the temperature rows.

## State variables (STATEV)

| No. | Name | Meaning |
|---|---|---|
| 1 | GAMVP | Accumulated plastic strain |
| 2 | EEQ | Equivalent total logarithmic strain |
| 3 | EMAX | Maximum of EEQ |
| 4 | LOGAT | log10 of the shift factor |
| 5 | SMISES | von Mises Cauchy stress |
| 6 | INIT | Initialization flag |
| 7 to 15 | | Plastic deformation gradient |
| 16 to 21 | | Deviatoric hyperelastic Kirchhoff stress at the end of the increment |
| 22 onwards | | Prony history tensors (six components per term) |

## Citation

Please cite the paper above when using this code.

## License

MIT License. See `LICENSE`.
