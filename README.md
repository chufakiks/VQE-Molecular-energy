# VQE for the H₂ molecule

Final project for QC803: Quantum Platforms and Programming

This project uses the Variational Quantum Eigensolver (VQE) in PennyLane to compute the ground state energy of H₂ (STO-3G basis) at 13 bond lengths, and to estimate the equilibrium bond length Rₑ. It compares two ansätze:

- **HEA** (Hardware Efficient Ansatz): depth 2, 16 parameters
- **DE** (Double Excitation): 1 parameter, based on chemistry

## Repository

| Path | Content |
|---|---|
| `src/h2.ipynb` | All code, results and explanations |
| `src/datasets/qchem/` | Input data: H₂ Hamiltonians for 13 bond lengths |
| `src/generate_figures.py` | Makes the orbital and HEA circuit figures for the report |
| `pyproject.toml` | Required packages |

## How to run

Requires Python 3.11 or newer.

```bash
git clone https://github.com/chufakiks/VQE-Molecular-energy.git
cd VQE-Molecular-energy
python3 -m venv .venv
source .venv/bin/activate      # Windows: .venv\Scripts\activate
pip install -e .
```

Open `src/h2.ipynb` in VS Code or Jupyter, choose the `.venv` kernel, and run the cells from top to bottom. The notebook must run from the `src` folder, because it loads the data from `datasets/`.

All outputs are already saved in the notebook, so you can read the results without running it. Everything is preran and it is not necessary to run the notebook yourself. A full run takes roughly 20 minutes. Most of that is section 5 (VQE with shots).

## Input data

The Hamiltonians are from [PennyLane's quantum chemistry datasets](https://pennylane.ai/datasets) (H₂, STO-3G, 0.5 to 2.1 Å). They are included in this repository, so no download is needed.

## Results

| Method | Rₑ (Å) | Average error over 13 distances (Hartree) |
|---|---|---|
| HEA, 10,000 shots | 0.728 | 0.0007 |
| DE, 10,000 shots | 0.736 | 0.0004 |

Without shots, both ansätze give Rₑ = 0.735 Å, the same as the exact STO-3G energies. DE uses 6.6 times fewer shots per optimizer step than HEA.

## Use of AI

Claude (Anthropic) was used to generate figures and to help with code and explanations. See the report for details.
