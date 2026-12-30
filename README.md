# juProt v3: Comparative Protein-Ligand & Protein-Glycan Interactome Analyzer

<p align="center">
  <img src="/public/img/juProt_logo.png" alt="juProt Logo" width="200"/>
</p>

[![Version](https://img.shields.io/badge/version-v3.0-blue)](https://github.com/drbenedictpaul/juprot)
[![Live Web App](https://img.shields.io/badge/web%20app-juprot.info-brightgreen)](https://juprot.info/)
[![DOI](https://img.shields.io/badge/DOI-10.1007%2Fs40203--026--00588--6-blue)](https://doi.org/10.1007/s40203-026-00588-6)
[![License](https://img.shields.io/badge/license-MIT-green)](LICENSE)

**juProt** is an open-source web application designed to streamline the comparative analysis of protein–ligand and protein–glycan interaction networks. It enables researchers to rapidly compare two structural complexes across the full non-covalent interactome—**Hydrogen Bonds, Hydrophobic Contacts, Salt Bridges, Pi-Stacking, Pi-Cation, Halogen Bonds, Water Bridges, and Protein–Metal Coordination**—without writing custom scripts.

---

## Live Web Application

**Access juProt v3 online (no installation required):** **[https://juprot.info/](https://juprot.info/)**

juProt is hosted live on **Google Cloud Run** with scale-to-zero and startup CPU boost. If the service has been idle, the first page load may take **~10–15 seconds** to wake up; subsequent requests and analyses run quickly.

---

## Key Features

*   **Flexible Input:** Upload two PDB files (experimental crystal structures or docked complexes, including AutoDock Vina outputs with empty Chain IDs, `UNL`/`UNK` residue names, and `ENDMDL` records) **or** fetch structures directly using 4-character RCSB PDB IDs (e.g., `3EQM`, `3LL2`, `2HYQ`, `2GUC`).
*   **Complete Non-Covalent Interactome:** Powered by [PLIP](https://github.com/pharmai/plip) to detect Hydrogen Bonds, Hydrophobic Contacts, Salt Bridges, Pi-Stacking, Pi-Cation, Halogen Bonds, Water Bridges, and Protein–Metal Coordination.
*   **Protein–Glycan & Multi-Unit Ligand Resolution (New in v3):**
    *   Resolves exact monosaccharide / ligand subunits (e.g., `MAN 1`, `MAN 2`, `MAN 3`), exact interacting ligand and protein PDB atoms, and bond distances (Å).
    *   **Automatic OpenBabel Sugar-Ring Detection:** For merged docked glycans (e.g., AutoDock Vina `UNL 1` outputs), automatically separates disjoint 5- and 6-membered sugar rings into `Ring 1`, `Ring 2`, ..., maps exocyclic groups to their nearest ring, and infers inter-ring covalent branching topology.
    *   **Multivalent / Multi-Site Support:** Analyze individual binding sites or aggregate `"ALL sites"` simultaneously (e.g., multivalent Griffithsin lectins such as `2GUC` and `2HYQ`).
*   **Visual & Data Outputs:**
    *   **Interaction Count Profile:** Stacked bar chart comparing interaction frequencies per residue across both complexes.
    *   **Analytical Summary:** Total interactions, fold change, breakdown by interaction type, chain-agnostic significant residue differences, and a **Ligand Subunit / Monosaccharide Breakdown**.
    *   **2D Spatial Pocket Projection:** Geometric X/Y map showing a single-unit centroid for standard small molecules or a **branched multi-unit topology map** (with covalent sugar links and subunit-specific contact lines) for glycans and multivalent sites.
    *   **Atom-Level Tables & CSV Downloads:** On-page atom-level interaction tables plus downloadable Summary Comparison CSV and Detailed Interactions CSV (`Complex_Source`, `Interaction_Type`, `Protein_Chain`, `Protein_Residue`, `Protein_Atom`, `Ligand_Unit`, `Ligand_Atom`, `Distance_Angstrom`).

---

## How to Use

1.  **Provide Input Complexes:** Upload two PDB files from your computer or enter two 4-character RCSB PDB IDs (e.g., `3LL2` and `2HYQ`, or `3EQM`), then click **Load Ligands**.
2.  **Select Target Ligands / Binding Sites:** Choose the ligand, composite glycan, individual binding site, or aggregate `"ALL sites"` entry for each complex from the dropdown menus.
3.  **Run Analysis & Explore Results:** Click **Run Analysis** to inspect the Interaction Count Profile, Analytical Summary (including subunit breakdown), 2D Spatial Pocket Projection, Atom-Level Interaction Details tables, and downloadable CSV/PNG outputs.

---

## Screenshots

![juProt Input Page](./public/img/juProt_input_page.png)
![juProt Results Page](./public/img/aromatase_native_mutant.png)

---

## Technology Stack

*   **Backend & Web Framework:** [Julia](https://julialang.org/) and [Genie.jl](https://genieframework.com/)
*   **Interaction Profiling & Cheminformatics:** [PLIP](https://github.com/pharmai/plip), [OpenBabel](https://openbabel.org/), and [PythonCall.jl](https://github.com/JuliaPy/PythonCall.jl)
*   **Visualization & Data:** [Plots.jl](https://docs.juliaplots.org/), `DataFrames.jl`, and `CSV.jl`
*   **Deployment:** [Docker](https://www.docker.com/) & Google Cloud Run

---

## For Developers: Running Locally & Self-Hosting

### Option 1: Run from Source (Linux / macOS)

```bash
git clone https://github.com/drbenedictpaul/juprot.git
cd juprot
julia --project -e 'using Pkg; Pkg.instantiate()'
bash bin/server
```

Then open **[http://localhost:8888](http://localhost:8888)** in your browser. On the first run, Julia and CondaPkg/OpenBabel/PLIP dependencies are installed automatically.

### Option 2: Run via Docker

```bash
git clone https://github.com/drbenedictpaul/juprot.git
cd juprot
docker build -t juprot .
docker run --rm -it -e PORT=8888 -p 8888:8888 juprot
```

Then open **[http://localhost:8888](http://localhost:8888)** in your browser.

---

## Development Team

**Developed and Maintained by:**

*   [Dr. Benedict Christopher Paul](https://www.drpaul.cc/)
*   [Deepak S P](https://deepakshankar810.github.io/portfolio/), MSc Biotechnology
*   [Siva V](https://siva1106.github.io/website/), MSc Biotechnology

---

## Citation

If you use juProt in your research, please cite our publication:

> Benedict Christopher Paul, Deepak S P, Siva V, Surya Sekaran. juProt: A web application for comparative analysis of protein-ligand interactomes. *In Silico Pharmacol.* 2026 Feb 26;14(1):81. doi: [10.1007/s40203-026-00588-6](https://doi.org/10.1007/s40203-026-00588-6). PMID: 41767850; PMCID: PMC12936254.

---

## Contributing & Feedback

Questions, feature suggestions, and bug reports are welcome on our [GitHub Issues](https://github.com/drbenedictpaul/juprot/issues) page.

---

## License

This project is licensed under the MIT License. See the `LICENSE` file for details.
