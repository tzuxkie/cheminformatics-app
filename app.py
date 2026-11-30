"""Forma Molecular Studio: an interactive, Streamlit-native chemistry app."""

from __future__ import annotations

from collections import Counter
from itertools import product
from math import gcd, lcm
from pathlib import Path
import re

import plotly.graph_objects as go
import streamlit as st
from rdkit import Chem
from rdkit.Chem import AllChem, Crippen, Descriptors, Draw, Lipinski, rdDepictor, rdMolDescriptors
from sympy import Matrix


st.set_page_config(page_title="Forma | Molecular Studio", page_icon="⚗️", layout="wide")
st.markdown("""
<style>
    :root { color-scheme: light; }
    [data-testid="stAppViewContainer"] { background: #f4f5f2 !important; color: #202522 !important; }
    [data-testid="stSidebar"] { background: #eef0eb !important; }
    [data-testid="stSidebar"] [data-testid="stMarkdownContainer"],
    [data-testid="stSidebar"] [data-testid="stMarkdownContainer"] *,
    [data-testid="stSidebar"] label,
    [data-testid="stSidebar"] p { color: #465149 !important; }
    h1, h2, h3 { letter-spacing: -0.025em; color: #202522 !important; }
    [data-testid="stAppViewContainer"] p,
    [data-testid="stAppViewContainer"] label,
    [data-testid="stCaptionContainer"] { color: #465149 !important; }
    div[data-testid="stMetric"] { background: #ffffff !important; border: 1px solid #e1e6df; border-radius: 14px; padding: 14px 16px; }
    [data-testid="stMetricLabel"], [data-testid="stMetricLabel"] *,
    [data-testid="stMetricValue"], [data-testid="stMetricValue"] * { color: #26352d !important; }
    div[data-testid="stButton"] > button { background: #32785c !important; color: #ffffff !important; border: 1px solid #32785c !important; }
    div[data-testid="stButton"] > button *, div[data-testid="stButton"] > button p { color: #ffffff !important; }
    div[data-testid="stButton"] > button:hover { background: #285f48 !important; border-color: #285f48 !important; }
</style>
""", unsafe_allow_html=True)

EXAMPLES = [
    ("Ethanol", "CCO"), ("Benzene", "c1ccccc1"), ("Phenol", "Oc1ccccc1"),
    ("Acetic acid", "CC(=O)O"), ("Aspirin", "CC(=O)Oc1ccccc1C(=O)O"),
    ("Caffeine", "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"), ("Water", "O"),
    ("Methane", "C"), ("Methanol", "CO"), ("Acetone", "CC(=O)C"),
    ("Glucose", "C(C1C(C(C(C(O1)O)O)O)O)O"), ("Glycine", "NCC(=O)O"),
    ("Lactic acid", "CC(O)C(=O)O"), ("Acetaminophen", "CC(=O)NC1=CC=C(C=C1)O"),
    ("Ibuprofen", "CC(C)CC1=CC=C(C=C1)C(C)C(=O)O"),
    ("Ethyl acetate", "CCOC(=O)C"), ("Cyclohexane", "C1CCCCC1"), ("Ammonia", "N"),
]

QUIZ = [
    ("What is the full form of SMILES?", ["Simplified Molecular Input Line Entry System", "Standard Molecular Information Language Encoding System", "Simple Molecular Identification and Labeling System"], 0),
    ("What does a SMILES string represent?", ["A molecular structure using text", "A spectroscopy technique", "A laboratory instrument"], 0),
    ("Which SMILES represents ethanol?", ["CCO", "c1ccccc1", "CC(=O)O"], 0),
    ("Which SMILES represents benzene?", ["c1ccccc1", "CCO", "O=C=O"], 0),
    ("In SMILES, parentheses mainly indicate:", ["Branches", "Molecular weight", "Atom colour"], 0),
    ("Which property is commonly associated with lipophilicity?", ["LogP", "TPSA", "HBD"], 0),
    ("What does TPSA describe?", ["Topological Polar Surface Area", "Total Pi Surface Area", "Thermal Property Surface Analysis"], 0),
    ("What does HBA mean?", ["Hydrogen Bond Acceptor", "Heavy Bond Atom", "Hydrogen Bond Analysis"], 0),
    ("What does HBD mean?", ["Hydrogen Bond Donor", "Heavy Bond Descriptor", "Hydrogen Bond Distance"], 0),
    ("A double bond contains how many pi bonds?", ["1", "2", "0"], 0),
    ("A triple bond contains how many pi bonds?", ["2", "1", "3"], 0),
    ("Which model helps visualize approximate molecular volume?", ["Space filling", "Wireframe only", "Text SMILES"], 0),
]

ELEMENTS = [
    ("H", "Hydrogen"), ("He", "Helium"), ("Li", "Lithium"), ("Be", "Beryllium"), ("B", "Boron"), ("C", "Carbon"), ("N", "Nitrogen"), ("O", "Oxygen"), ("F", "Fluorine"), ("Ne", "Neon"),
    ("Na", "Sodium"), ("Mg", "Magnesium"), ("Al", "Aluminium"), ("Si", "Silicon"), ("P", "Phosphorus"), ("S", "Sulfur"), ("Cl", "Chlorine"), ("Ar", "Argon"), ("K", "Potassium"), ("Ca", "Calcium"),
    ("Sc", "Scandium"), ("Ti", "Titanium"), ("V", "Vanadium"), ("Cr", "Chromium"), ("Mn", "Manganese"), ("Fe", "Iron"), ("Co", "Cobalt"), ("Ni", "Nickel"), ("Cu", "Copper"), ("Zn", "Zinc"), ("Ga", "Gallium"), ("Ge", "Germanium"), ("As", "Arsenic"), ("Se", "Selenium"), ("Br", "Bromine"), ("Kr", "Krypton"),
    ("Rb", "Rubidium"), ("Sr", "Strontium"), ("Y", "Yttrium"), ("Zr", "Zirconium"), ("Nb", "Niobium"), ("Mo", "Molybdenum"), ("Tc", "Technetium"), ("Ru", "Ruthenium"), ("Rh", "Rhodium"), ("Pd", "Palladium"), ("Ag", "Silver"), ("Cd", "Cadmium"), ("In", "Indium"), ("Sn", "Tin"), ("Sb", "Antimony"), ("Te", "Tellurium"), ("I", "Iodine"), ("Xe", "Xenon"),
    ("Cs", "Caesium"), ("Ba", "Barium"), ("La", "Lanthanum"), ("Ce", "Cerium"), ("Pr", "Praseodymium"), ("Nd", "Neodymium"), ("Pm", "Promethium"), ("Sm", "Samarium"), ("Eu", "Europium"), ("Gd", "Gadolinium"), ("Tb", "Terbium"), ("Dy", "Dysprosium"), ("Ho", "Holmium"), ("Er", "Erbium"), ("Tm", "Thulium"), ("Yb", "Ytterbium"), ("Lu", "Lutetium"), ("Hf", "Hafnium"), ("Ta", "Tantalum"), ("W", "Tungsten"), ("Re", "Rhenium"), ("Os", "Osmium"), ("Ir", "Iridium"), ("Pt", "Platinum"), ("Au", "Gold"), ("Hg", "Mercury"), ("Tl", "Thallium"), ("Pb", "Lead"), ("Bi", "Bismuth"), ("Po", "Polonium"), ("At", "Astatine"), ("Rn", "Radon"),
    ("Fr", "Francium"), ("Ra", "Radium"), ("Ac", "Actinium"), ("Th", "Thorium"), ("Pa", "Protactinium"), ("U", "Uranium"), ("Np", "Neptunium"), ("Pu", "Plutonium"), ("Am", "Americium"), ("Cm", "Curium"), ("Bk", "Berkelium"), ("Cf", "Californium"), ("Es", "Einsteinium"), ("Fm", "Fermium"), ("Md", "Mendelevium"), ("No", "Nobelium"), ("Lr", "Lawrencium"), ("Rf", "Rutherfordium"), ("Db", "Dubnium"), ("Sg", "Seaborgium"), ("Bh", "Bohrium"), ("Hs", "Hassium"), ("Mt", "Meitnerium"), ("Ds", "Darmstadtium"), ("Rg", "Roentgenium"), ("Cn", "Copernicium"), ("Nh", "Nihonium"), ("Fl", "Flerovium"), ("Mc", "Moscovium"), ("Lv", "Livermorium"), ("Ts", "Tennessine"), ("Og", "Oganesson"),
]
SYMBOLS = [symbol for symbol, _ in ELEMENTS]
NAMES = dict(ELEMENTS)


def analyze_smiles(smiles: str) -> tuple[Chem.Mol, dict] | tuple[None, None]:
    mol = Chem.MolFromSmiles(smiles.strip())
    if mol is None:
        return None, None
    props = {
        "Input SMILES": smiles.strip(),
        "Canonical SMILES": Chem.MolToSmiles(mol),
        "Molecular formula": rdMolDescriptors.CalcMolFormula(mol),
        "Molecular weight (g/mol)": Descriptors.MolWt(mol),
        "Exact mass (Da)": rdMolDescriptors.CalcExactMolWt(mol),
        "LogP": Crippen.MolLogP(mol),
        "TPSA (Å²)": rdMolDescriptors.CalcTPSA(mol),
        "H-bond donors": Lipinski.NumHDonors(mol),
        "H-bond acceptors": Lipinski.NumHAcceptors(mol),
        "Rotatable bonds": Lipinski.NumRotatableBonds(mol),
        "Ring count": rdMolDescriptors.CalcNumRings(mol),
        "Aromatic rings": rdMolDescriptors.CalcNumAromaticRings(mol),
        "Fraction Csp³": rdMolDescriptors.CalcFractionCSP3(mol),
        "Heavy atoms": mol.GetNumHeavyAtoms(),
    }
    return mol, props


def render_3d(smiles: str, style: str) -> go.Figure:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = 17
    if AllChem.EmbedMolecule(mol, params) != 0:
        raise ValueError("A 3D conformer could not be generated for this molecule.")
    AllChem.MMFFOptimizeMolecule(mol, maxIters=200)
    conf = mol.GetConformer()
    xs, ys, zs, labels, colors, sizes = [], [], [], [], [], []
    color_map = {1: "#e8edf2", 6: "#66737f", 7: "#4f83cc", 8: "#d95757", 9: "#77a85b", 15: "#e69849", 16: "#d5b83e", 17: "#72a95a", 35: "#a56db1", 53: "#8f5ca8"}
    for atom in mol.GetAtoms():
        p = conf.GetAtomPosition(atom.GetIdx())
        xs.append(p.x); ys.append(p.y); zs.append(p.z)
        labels.append(atom.GetSymbol())
        colors.append(color_map.get(atom.GetAtomicNum(), "#87929a"))
        sizes.append(9 if style == "Ball and stick" else (15 if atom.GetAtomicNum() != 1 else 7))
    fig = go.Figure()
    if style != "Space filling":
        bx, by, bz = [], [], []
        for bond in mol.GetBonds():
            a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            bx.extend([xs[a], xs[b], None]); by.extend([ys[a], ys[b], None]); bz.extend([zs[a], zs[b], None])
        fig.add_trace(go.Scatter3d(x=bx, y=by, z=bz, mode="lines", line={"color": "#8b969c", "width": 5 if style == "Ball and stick" else 3}, hoverinfo="skip", name="Bonds"))
    fig.add_trace(go.Scatter3d(x=xs, y=ys, z=zs, mode="markers+text" if style != "Wireframe" else "markers", text=labels, textposition="top center", marker={"size": sizes, "color": colors, "line": {"color": "#303b40", "width": 0.5}}, hovertemplate="%{text}<extra></extra>", name="Atoms"))
    fig.update_layout(height=470, margin={"l": 0, "r": 0, "t": 10, "b": 0}, showlegend=False, scene={"xaxis": {"visible": False}, "yaxis": {"visible": False}, "zaxis": {"visible": False}, "aspectmode": "data"}, paper_bgcolor="rgba(0,0,0,0)")
    return fig


def parse_formula(formula: str) -> Counter:
    """Parse a neutral formula with element symbols, integers, and parentheses."""
    formula = re.sub(r"\s*\((?:aq|s|l|g)\)\s*$", "", formula.strip(), flags=re.I)
    if not formula or re.search(r"[+−^-]", formula):
        raise ValueError(f"Unsupported formula: {formula or '(empty)'}")
    tokens = re.findall(r"[A-Z][a-z]?|\d+|[()]", formula)
    if "".join(tokens) != formula:
        raise ValueError(f"Could not parse formula: {formula}")
    index = 0

    def parse_group(nested: bool = False) -> Counter:
        nonlocal index
        result = Counter()
        while index < len(tokens):
            token = tokens[index]
            if token == ")":
                if not nested:
                    raise ValueError(f"Unexpected ')' in {formula}")
                index += 1
                return result
            if token == "(":
                index += 1
                group = parse_group(True)
                multiplier = 1
                if index < len(tokens) and tokens[index].isdigit():
                    multiplier = int(tokens[index]); index += 1
                for element, count in group.items():
                    result[element] += count * multiplier
            elif token[0].isupper():
                if token not in NAMES:
                    raise ValueError(f"Unknown element symbol: {token}")
                index += 1
                count = 1
                if index < len(tokens) and tokens[index].isdigit():
                    count = int(tokens[index]); index += 1
                result[token] += count
            else:
                raise ValueError(f"Unexpected number in formula: {formula}")
        if nested:
            raise ValueError(f"Unclosed parenthesis in {formula}")
        return result

    return parse_group()


def balance_equation(equation: str) -> tuple[str, list[dict]]:
    arrows = re.split(r"->|→|=>|=|⇌", equation)
    if len(arrows) != 2:
        raise ValueError("Enter one reaction arrow, for example: H2 + O2 -> H2O")
    sides = [[x.strip() for x in side.split("+") if x.strip()] for side in arrows]
    if any(not side for side in sides):
        raise ValueError("Enter at least one formula on each side of the arrow.")
    formulas = [re.sub(r"^\d+\s*", "", f) for side in sides for f in side]
    parsed = [parse_formula(formula) for formula in formulas]
    elements = sorted(set().union(*(set(x) for x in parsed)))
    left_count = len(sides[0])
    matrix = []
    for element in elements:
        matrix.append([int(comp.get(element, 0)) * (1 if i < left_count else -1) for i, comp in enumerate(parsed)])
    basis = Matrix(matrix).nullspace()
    if not basis:
        raise ValueError("No balancing solution was found for these formulas.")
    if len(basis) > 4:
        raise ValueError("This reaction has too many independent compounds for this simple balancer.")
    best = None
    for multipliers in product(range(-8, 9), repeat=len(basis)):
        if not any(multipliers):
            continue
        vector = sum((basis[i] * multipliers[i] for i in range(len(basis))), Matrix.zeros(len(formulas), 1))
        common = lcm(*(int(value.q) for value in vector))
        ints = [int(value * common) for value in vector]
        if all(value < 0 for value in ints):
            ints = [-value for value in ints]
        if any(value <= 0 for value in ints):
            continue
        divisor = gcd(*ints)
        ints = [value // divisor for value in ints]
        if best is None or sum(ints) < sum(best):
            best = ints
    if best is None:
        raise ValueError("Could not find positive whole-number coefficients. Check the reaction.")
    rendered = []
    for i, formula in enumerate(formulas):
        coeff = "" if best[i] == 1 else str(best[i])
        rendered.append(f"{coeff}{formula}")
    balanced = " + ".join(rendered[:left_count]) + " → " + " + ".join(rendered[left_count:])
    checks = []
    for element in elements:
        lhs = sum(best[i] * parsed[i].get(element, 0) for i in range(left_count))
        rhs = sum(best[i + left_count] * parsed[i + left_count].get(element, 0) for i in range(len(parsed) - left_count))
        checks.append({"Element": element, "Left side": lhs, "Right side": rhs, "Balanced": lhs == rhs})
    return balanced, checks


def element_period_group(atomic_number: int) -> tuple[int, int | None, str]:
    if atomic_number == 1: return 1, 1, "Nonmetal"
    if atomic_number == 2: return 1, 18, "Noble gas"
    if 3 <= atomic_number <= 10: return 2, ({3:1,4:2,5:13,6:14,7:15,8:16,9:17,10:18}[atomic_number]), "Main-group element"
    if 11 <= atomic_number <= 12: return 3, atomic_number - 10, "Main-group element"
    if 13 <= atomic_number <= 18: return 3, atomic_number, "Main-group element"
    if 19 <= atomic_number <= 36: return 4, atomic_number - 18, "Transition / main group"
    if 37 <= atomic_number <= 54: return 5, atomic_number - 36, "Transition / main group"
    if atomic_number == 55: return 6, 1, "Alkali metal"
    if atomic_number == 56: return 6, 2, "Alkaline earth metal"
    if atomic_number == 57: return 6, 3, "Lanthanide"
    if 58 <= atomic_number <= 71: return 8, atomic_number - 54, "Lanthanide"
    if 72 <= atomic_number <= 86: return 6, atomic_number - 68, "Transition / main group"
    if atomic_number == 87: return 7, 1, "Alkali metal"
    if atomic_number == 88: return 7, 2, "Alkaline earth metal"
    if atomic_number == 89: return 7, 3, "Actinide"
    if 90 <= atomic_number <= 103: return 9, atomic_number - 86, "Actinide"
    return 7, atomic_number - 100, "Transition / main group"


def render_periodic_table() -> list[list[str]]:
    grid = [["" for _ in range(18)] for _ in range(9)]
    pt = Chem.GetPeriodicTable()
    for number, symbol in enumerate(SYMBOLS, start=1):
        period, group, _ = element_period_group(number)
        if group is not None:
            grid[period - 1][group - 1] = f"{number}\n{symbol}"
    return grid


def page_header(kicker: str, title: str, subtitle: str) -> None:
    st.caption(kicker.upper())
    st.title(title)
    st.write(subtitle)


st.sidebar.markdown("# ⚗️ Forma")
st.sidebar.caption("MOLECULAR STUDIO · LEARNING WORKSPACE")
page = st.sidebar.radio("Navigate", ["Home", "Learn", "Visualizer", "Properties", "Compare", "Periodic table", "Reaction balancer", "Knowledge check"], label_visibility="collapsed", key="nav")
st.sidebar.divider()
st.sidebar.caption("SMILES and descriptors are calculated locally with RDKit. 3D model generation runs on this app server.")


if page == "Home":
    page_header("A CHEMISTRY LEARNING STUDIO", "Explore molecules with clarity.", "Enter a SMILES string, inspect its structure, compare descriptors, and practice the language of cheminformatics.")
    a, b, c, d = st.columns(4)
    a.metric("MOLECULE EXAMPLES", "18")
    b.metric("ELEMENTS", "118")
    c.metric("LEARNING CHECK", "12 questions")
    d.metric("TOOLS", "6")
    st.subheader("Start exploring")
    cards = st.columns(3)
    for col, (title, text, target) in zip(cards, [("Visualize a structure", "Turn a SMILES string into a 2D and interactive 3D model.", "Visualizer"), ("Compare properties", "Review molecular descriptors side by side.", "Compare"), ("Balance a reaction", "Find whole-number coefficients and check atom counts.", "Reaction balancer")]):
        with col:
            with st.container(border=True):
                st.subheader(title); st.write(text)
                st.button("Open tool", key=f"home_{target}", use_container_width=True, on_click=lambda p=target: st.session_state.update(nav=p))
    st.subheader("A few molecules to try")
    for row_start in range(0, 6, 3):
        cols = st.columns(3)
        for col, (name, smiles) in zip(cols, EXAMPLES[row_start:row_start+3]):
            with col, st.container(border=True):
                st.markdown(f"**{name}**")
                st.code(smiles, language=None)
    st.caption("Educational estimates only. Descriptors depend on the molecular structure supplied and are not medical or laboratory advice.")

elif page == "Learn":
    page_header("THE CHEMISTRY BEHIND THE SCREEN", "Learn the language of molecules.", "A short field guide to the ideas Forma helps you explore.")
    lessons = [
        ("01 · Foundations", "What is cheminformatics?", "Cheminformatics brings chemistry, computing, and data analysis together. It provides ways to represent, store, visualize, and reason about chemical structures."),
        ("02 · A textual structure", "SMILES, in plain language.", "SMILES means Simplified Molecular Input Line Entry System. Atoms and bonds are encoded as text. Parentheses show branches; ring numbers connect atoms that close a ring."),
        ("03 · Numbers with meaning", "Molecular descriptors.", "Descriptors turn aspects of a structure into numbers that can be compared. Molecular weight describes mass; LogP estimates lipophilicity; TPSA describes polar surface area; HBD and HBA count donor and acceptor sites."),
        ("04 · Shape and space", "Ways to see a molecule.", "Ball and stick emphasizes connectivity, stick views emphasize bonds, and space-filling models give a rough sense of occupied volume. A computed 3D conformer is one plausible shape, not the only one."),
    ]
    for kicker, title, body in lessons:
        with st.container(border=True):
            st.caption(kicker); st.subheader(title); st.write(body)

elif page == "Visualizer":
    page_header("STRUCTURE WORKBENCH · 01", "See a molecule take shape.", "Choose an example or enter a SMILES string. Forma renders a 2D diagram, calculates descriptors, and can generate a local 3D conformer.")
    options = ["Custom SMILES"] + [name for name, _ in EXAMPLES]
    chosen = st.selectbox("Example molecule", options)
    default = dict(EXAMPLES).get(chosen, "CCO")
    smiles = st.text_input("SMILES", value=default, help="Examples: CCO (ethanol), c1ccccc1 (benzene), CC(=O)O (acetic acid).")
    mol, props = analyze_smiles(smiles)
    if mol is None:
        st.error("That SMILES string could not be parsed. Check atom symbols, branches, and ring numbers.")
    else:
        left, right = st.columns([1.1, 1])
        with left:
            st.image(Draw.MolToImage(mol, size=(660, 430)), caption="2D structure", use_container_width=True)
            st.code(props["Canonical SMILES"], language=None)
        with right:
            st.subheader(props["Molecular formula"])
            m1, m2 = st.columns(2)
            m1.metric("Molecular weight", f"{props['Molecular weight (g/mol)']:.3f} g/mol")
            m2.metric("Exact mass", f"{props['Exact mass (Da)']:.4f} Da")
            st.write(f"**Heavy atoms:** {props['Heavy atoms']}   ·   **Rings:** {props['Ring count']}")
            st.write(f"**LogP:** {props['LogP']:.3f}   ·   **TPSA:** {props['TPSA (Å²)']:.2f} Å²")
            if st.button("Add to comparison set", key="add_compare"):
                entries = st.session_state.setdefault("compare_entries", [])
                if not any(x["SMILES"] == smiles for x in entries):
                    entries.append({"Name": chosen if chosen != "Custom SMILES" else "Custom molecule", "SMILES": smiles})
                st.success("Added to the comparison set.")
        st.subheader("3D model")
        style = st.selectbox("Display style", ["Ball and stick", "Stick", "Space filling", "Wireframe"], horizontal=True)
        if st.button("Generate 3D conformer"):
            try:
                st.session_state["current_3d"] = render_3d(smiles, style)
                st.session_state["current_3d_smiles"] = smiles
            except Exception as exc:
                st.error(str(exc))
        if st.session_state.get("current_3d_smiles") == smiles and st.session_state.get("current_3d") is not None:
            st.plotly_chart(st.session_state["current_3d"], use_container_width=True)
        st.caption("3D coordinates are generated locally as one estimated conformer. Hydrogen atoms are added for geometry calculation.")

elif page == "Properties":
    page_header("DESCRIPTOR WORKBENCH · 02", "Read the numbers behind a structure.", "Explore common molecular descriptors and download a compact property report.")
    molecule_name = st.selectbox("Molecule", ["Custom SMILES"] + [name for name, _ in EXAMPLES], key="property_example")
    smiles = st.text_input("SMILES", value=dict(EXAMPLES).get(molecule_name, "CCO"), key="property_smiles")
    mol, props = analyze_smiles(smiles)
    if mol is None:
        st.error("Invalid SMILES. Please correct the structure before calculating properties.")
    else:
        st.subheader(f"{props['Molecular formula']}  ·  {molecule_name}")
        cols = st.columns(4)
        for col, key, fmt in zip(cols, ["Molecular weight (g/mol)", "LogP", "TPSA (Å²)", "Fraction Csp³"], ["{:.3f}", "{:.3f}", "{:.2f}", "{:.2f}"]):
            col.metric(key, fmt.format(props[key]))
        rows = [{"Property": k, "Value": f"{v:.4f}" if isinstance(v, float) else str(v)} for k, v in props.items()]
        st.dataframe(rows, hide_index=True, use_container_width=True)
        st.download_button("Download property report (CSV)", data="Property,Value\n" + "\n".join(f'"{r["Property"]}","{r["Value"]}"' for r in rows), file_name="forma-molecular-properties.csv", mime="text/csv")
        st.caption("LogP is a model estimate. TPSA, donor/acceptor counts, and other descriptors are structure-based calculations.")

elif page == "Compare":
    page_header("COMPARISON WORKBENCH · 03", "Put molecular properties side by side.", "Use the example set or enter one molecule per line as Name, SMILES.")
    sample_lines = "\n".join(f"{n}, {s}" for n, s in EXAMPLES[:5])
    text = st.text_area("Molecules", value=sample_lines, height=170, help="Format: Name, SMILES — one molecule per line.")
    records, errors = [], []
    for line_number, line in enumerate(text.splitlines(), start=1):
        if not line.strip(): continue
        if "," not in line:
            errors.append(f"Line {line_number}: use Name, SMILES."); continue
        name, smiles = line.split(",", 1)
        _, props = analyze_smiles(smiles)
        if props is None:
            errors.append(f"{name.strip() or 'Unnamed molecule'}: invalid SMILES."); continue
        records.append({"Molecule": name.strip(), "Formula": props["Molecular formula"], "MW": props["Molecular weight (g/mol)"], "LogP": props["LogP"], "TPSA": props["TPSA (Å²)"], "HBD": props["H-bond donors"], "HBA": props["H-bond acceptors"], "Rotatable bonds": props["Rotatable bonds"], "Rings": props["Ring count"]})
    if records:
        st.dataframe(records, hide_index=True, use_container_width=True)
        if len(records) > 1:
            st.bar_chart(records, x="Molecule", y="MW", x_label="Molecule", y_label="Molecular weight (g/mol)")
        csv = "Molecule,Formula,MW,LogP,TPSA,HBD,HBA,Rotatable bonds,Rings\n" + "\n".join(",".join(str(r[k]) for k in ["Molecule", "Formula", "MW", "LogP", "TPSA", "HBD", "HBA", "Rotatable bonds", "Rings"]) for r in records)
        st.download_button("Download comparison (CSV)", csv, "forma-comparison.csv", "text/csv")
    for error in errors: st.warning(error)

elif page == "Periodic table":
    page_header("ELEMENT REFERENCE · 05", "The periodic table.", "Select an element to see its basic identity and standard atomic weight.")
    grid = render_periodic_table()
    st.dataframe(grid, hide_index=True, use_container_width=True, height=360)
    symbol = st.selectbox("Choose an element", SYMBOLS, format_func=lambda s: f"{SYMBOLS.index(s)+1:>3}  {s:<2}  {NAMES[s]}")
    atomic_number = SYMBOLS.index(symbol) + 1
    period, group, category = element_period_group(atomic_number)
    pt = Chem.GetPeriodicTable()
    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Element", f"{symbol} · {NAMES[symbol]}")
    c2.metric("Atomic number", atomic_number)
    c3.metric("Standard atomic weight", f"{pt.GetAtomicWeight(atomic_number):.4f}")
    c4.metric("Period / group", f"{period} / {group if group else 'f-block'}")
    st.caption("The detached rows are shown in their conventional positions below periods 6 and 7. Atomic weights are supplied by RDKit's periodic table data.")

elif page == "Reaction balancer":
    page_header("REACTION WORKBENCH · 06", "Balance the equation.", "Enter a neutral molecular equation. Forma searches for the smallest positive whole-number coefficients and checks atom totals.")
    examples = ["H2 + O2 -> H2O", "Fe + O2 -> Fe2O3", "C3H8 + O2 -> CO2 + H2O", "Al + HCl -> AlCl3 + H2"]
    equation = st.text_input("Unbalanced reaction", value=examples[0], help="Use + between compounds and ->, →, or = between the sides. Parentheses in formulas are supported.")
    st.caption("Try: " + "   ·   ".join(examples))
    if st.button("Balance equation", type="primary"):
        try:
            result, checks = balance_equation(equation)
            st.session_state["last_balanced"] = result
            st.session_state["last_checks"] = checks
        except Exception as exc:
            st.error(str(exc))
    if st.session_state.get("last_balanced"):
        st.success(st.session_state["last_balanced"])
        st.dataframe(st.session_state["last_checks"], hide_index=True, use_container_width=True)
    st.info("Supports ordinary neutral formulas and nested parentheses. It does not balance ionic charges, redox half-reactions, hydrate dot notation, or arbitrary complex systems.")

elif page == "Knowledge check":
    page_header("A QUICK KNOWLEDGE CHECK · 07", "How well do you read molecules?", "Twelve questions about SMILES, molecular descriptors, and simple structural ideas. Your answers stay in this app session.")
    with st.form("chemistry_quiz"):
        answers = []
        for i, (question, options, _) in enumerate(QUIZ):
            answers.append(st.radio(f"{i+1:02d}  {question}", options, index=None, key=f"quiz_{i}"))
        submitted = st.form_submit_button("Check my answers", type="primary")
    if submitted:
        answered = sum(answer is not None for answer in answers)
        score = sum(answer == options[correct] for answer, (_, options, correct) in zip(answers, QUIZ))
        st.session_state["quiz_score"] = score
        st.session_state["quiz_answered"] = answered
    if "quiz_score" in st.session_state:
        st.success(f"Score: {st.session_state['quiz_score']} / {len(QUIZ)} — {st.session_state['quiz_answered']} answered.")
        st.caption("Review the Learn page for any topic you want to revisit.")

st.sidebar.divider()
st.sidebar.caption("FORMA MOLECULAR STUDIO · EDUCATIONAL USE")
