# Forma Molecular Studio

Forma is a Streamlit chemistry learning app for exploring molecular structures and introductory cheminformatics. It is implemented in Python and runs as a native Streamlit app; it does not use Flask or embed the original HTML page.

## Features

- **Visualizer:** enter SMILES, see a 2D structure, inspect canonical SMILES and molecular formula, and generate an interactive 3D conformer.
- **Properties:** calculate molecular weight, exact mass, LogP, TPSA, hydrogen-bond donors and acceptors, rotatable bonds, ring counts, and fraction Csp³. Download a CSV report.
- **Compare:** compare several molecules side by side and export the comparison as CSV.
- **Periodic table:** browse all 118 elements and view atomic number, period, group, and atomic weight.
- **Reaction balancer:** balance supported neutral molecular equations with whole-number coefficients and check element totals.
- **Learn and knowledge check:** review short cheminformatics notes and take a 12-question quiz.

## Project files

- `app.py` — Streamlit application
- `requirements.txt` — Python dependencies
- `Forma-Molecular-Studio.html` — original HTML reference; the Python app does not depend on this file

## Run locally

Use Python 3.10 or newer. Open a terminal in this folder, then run:

```bash
python -m venv .venv
```

Activate the environment:

```powershell
# Windows PowerShell
.\.venv\Scripts\Activate.ps1
```

```bash
# macOS or Linux
source .venv/bin/activate
```

Install the dependencies and launch the app:

```bash
python -m pip install -r requirements.txt
streamlit run app.py
```

Open the local address printed in the terminal. Stop the server with `Ctrl+C`.

## Deploy on Streamlit Community Cloud

1. Put `app.py` and `requirements.txt` in the GitHub repository. Keep `Forma-Molecular-Studio.html` if you want to retain the original reference file.
2. In Streamlit Community Cloud, select the repository, branch, and `app.py` as the entry point.
3. Deploy. When updating an existing app, commit and push the new `app.py` and `requirements.txt` so Community Cloud rebuilds it.

## Notes

- SMILES parsing, descriptors, 2D depictions, and 3D conformer generation use RDKit. 3D generation can take a few seconds for larger structures.
- The reaction balancer supports neutral formulas, parentheses, and common reaction arrows. It does not handle ionic charges, redox half-reactions, hydrates, or every multi-solution equation.
- Molecular descriptors are educational estimates. They are not medical or laboratory advice.
