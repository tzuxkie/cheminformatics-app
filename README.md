Forma Molecular Studio

An interactive chemistry learning app for exploring molecular structures and introductory cheminformatics.

## Open the app

[Launch Forma Molecular Studio](https://cheminformatics-app-fzfblwbxbbzw9k7emkug9j.streamlit.app/)

## Get results from the app

- **Visualizer:** choose an example or enter a SMILES string. The app displays the 2D structure, canonical SMILES, molecular formula, and descriptors. Select **Generate 3D conformer** to view an interactive 3D model.
- **Properties:** choose or enter a molecule to see molecular weight, exact mass, LogP, TPSA, donor/acceptor counts, ring counts, and other descriptors. Select **Download property report (CSV)** to save the results.
- **Compare:** enter molecules in `Name, SMILES` format, one per line. The app shows a comparison table and chart. Select **Download comparison (CSV)** to save the table.
- **Periodic table:** select an element to see its atomic number, period, group, and atomic weight.
- **Reaction balancer:** enter an equation such as `H2 + O2 -> H2O`, then select **Balance equation** to see the balanced reaction and atom-count check.
- **Knowledge check:** answer the questions and select **Check my answers** to see your score. Answers stay in the current app session.

## Features

- 18 example molecules and custom SMILES input
- 2D structure diagrams and generated 3D conformers
- Molecular property analysis and CSV downloads
- Side-by-side molecule comparison
- Reference table for all 118 elements
- Neutral-molecule reaction balancing
- Short cheminformatics lessons and a 12-question quiz

## Run locally

Use Python 3.10 or newer. Open a terminal in this folder and run:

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

The GitHub repository should contain `app.py` and `requirements.txt`. Select `app.py` as the entry point when deploying. The original `Forma-Molecular-Studio.html` is included as a reference; the Python app does not depend on it.

## Notes

- SMILES parsing, descriptors, 2D depictions, and 3D conformer generation use RDKit.
- The reaction balancer supports neutral formulas, parentheses, and common reaction arrows. It does not handle ionic charges, redox half-reactions, hydrates, or every multi-solution equation.
- Molecular descriptors are educational estimates and are not medical or laboratory advice.
