# Winkler Frame Analysis — Matricial Structural Analysis

Symbolic and numerical implementation of the **Direct Stiffness Method** applied to a 2D reticular frame with elements resting on a **Winkler elastic foundation**. Built as part of the Advanced Structural Analysis coursework at Universidad EAFIT.

The model assembles a global stiffness matrix combining standard frame elements and foundation-coupled beam elements, solves for displacements and reactions, and generates internal force diagrams and deformed shape plots.

---

## Results

| Deformed Shape | Internal Forces |
|---|---|
| ![Deformed Shape](img/deformacion.svg) | ![Bending Moment](img/momento_interno.svg) |

| Axial Force | Shear Force |
|---|---|
| ![Axial](img/fuerza_axial.svg) | ![Shear](img/fuerza_cortante.svg) |

---

## Project Structure

```
winkler-frame-analysis/
├── Solucion.py       ← Main script: assembly, solve, plots
├── MRFG.py           ← Standard frame element module (stiffness matrix + shape functions)
├── MRFGff.py         ← Winkler foundation beam module (stiffness matrix + Green's functions)
├── img/
│   ├── estructura.jpg
│   ├── deformacion.svg
│   ├── fuerza_axial.svg
│   ├── fuerza_cortante.svg
│   └── momento_interno.svg
├── informe.pdf       ← Full technical report (Spanish)
└── README.md
```

---

## What it does

### Modules

**`MRFG.py`** — Standard 2D frame element:
- Hermite shape functions (ψ₁–ψ₆) for bending and axial deformation
- Green's functions for distributed load integration (Gyy, Gxx)
- 6×6 local stiffness matrix `K`
- Rotation transformation matrix `tr(θ)`

**`MRFGff.py`** — Beam on Winkler elastic foundation element:
- Modified shape functions (Ψ₂, Ψ₃, Ψ₅, Ψ₆) derived from the foundation beam equation
- Green's functions for foundation-coupled distributed loads
- 6×6 stiffness matrix with foundation stiffness parameter `λ`

### Main script (`Solucion.py`)

1. Defines node coordinates and element connectivity for a 5-element frame
2. Computes element lengths and angles automatically
3. Builds local stiffness matrices for each element (standard or Winkler)
4. Computes fixed-end forces for elements with distributed loads using symbolic integration
5. Assembles the 16×16 global stiffness matrix
6. Solves for unknown displacements and rotations
7. Computes support reactions and verifies equilibrium (ΣFx, ΣFy, ΣM)
8. Generates displacement fields and internal force diagrams (Axial, Shear, Moment)

---

## How to run

```bash
pip install -r requirements.txt
python Solucion.py
```

> ⚠️ The symbolic computations (SymPy) are intensive. Expect a runtime of 1–3 minutes depending on your machine.

---

## Requirements

```
numpy
sympy
matplotlib
```

Install with:
```bash
pip install -r requirements.txt
```

---

## Tech stack

- **Python 3**
- **SymPy** — symbolic stiffness matrix construction, shape functions, Green's functions, and fixed-end force integration
- **NumPy** — global matrix assembly and linear system solver (`np.linalg.solve`)
- **Matplotlib** — deformed shape and internal force diagram visualization

---

## Background

Developed for the Advanced Structural Analysis course at Universidad EAFIT. Extends classical direct stiffness method to handle beams on elastic foundations (Winkler model), where the foundation reaction is proportional to vertical displacement — commonly used in geotechnical and foundation engineering applications.

The use of symbolic computation (SymPy) allows exact derivation of stiffness coefficients and fixed-end forces without numerical approximation, which is particularly important for the hyperbolic-trigonometric functions that appear in the Winkler element formulation.

Full derivations and theoretical background are documented in [`informe.pdf`](informe.pdf).
