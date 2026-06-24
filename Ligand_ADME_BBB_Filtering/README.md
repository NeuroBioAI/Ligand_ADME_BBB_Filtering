# Ligand ADME and BBB Filtering Pipeline

## Overview

During my drug discovery projects, I needed an efficient way to filter large ligand libraries based on ADME and Blood-Brain Barrier (BBB) properties.

To address this challenge, I developed a Python-based ligand filtering pipeline using RDKit. This workflow automates molecular descriptor calculation, ADME filtering, BBB filtering, and SDF file generation for downstream drug discovery applications.

The pipeline is designed to simplify the preprocessing of large compound libraries before virtual screening and molecular docking studies.

---

## Features

The pipeline includes the following steps:

1. Read ligand libraries from SDF files
2. Create a ligand properties DataFrame
3. Calculate molecular descriptors
4. Apply ADME filtering
5. Apply BBB filtering
6. Export filtered compounds as SDF files
7. Visualize descriptor distributions before and after filtering

---

## Libraries Used

- RDKit
- Pandas
- Matplotlib
- Seaborn

---

## Project Structure

```text
Ligand_ADME_BBB_Filtering/
│
├── data/
│   ├── input/
│   └── output/
│
├── notebooks/
│   └── Ligand_Filtering_Final.ipynb
│
├── src/
│   └── filtering_functions.py
│
├── main.py
├── requirements.txt
└── README.md
```

---

## Installation

Clone the repository and install the required packages:

```bash
git clone <repository-url>

cd Ligand_ADME_BBB_Filtering

pip install -r requirements.txt
```

---

## Usage

Run the pipeline:

```bash
python main.py
```

Input SDF files should be placed in:

```text
data/input/
```

Filtered output files will be saved in:

```text
data/output/
```

---

## Filtering Criteria

### ADME Filter

The following criteria are applied:

- Molecular Weight (MW) < 500
- Hydrogen Bond Acceptors (HBA) ≤ 10
- Hydrogen Bond Donors (HBD) ≤ 5
- -2 < logP < 5
- Topological Polar Surface Area (TPSA) < 140

### BBB Filter

The following criteria are applied:

- Molecular Weight (MW) < 400
- Hydrogen Bond Acceptors (HBA) ≤ 6
- Hydrogen Bond Donors (HBD) ≤ 3
- 2 < logP < 4
- Topological Polar Surface Area (TPSA) < 70
- Rotatable Bonds ≤ 8

---

## Visualization

The project includes visualization of molecular descriptor distributions before and after filtering.

Examples include:

- Molecular Weight (MW)
- logP
- TPSA

These visualizations help evaluate the impact of ADME and BBB filtering on compound libraries.

---

## Conclusion

A Python-based ligand filtering workflow was successfully implemented using RDKit.

The developed pipeline enables automated calculation of molecular descriptors, ADME filtering, and BBB permeability filtering for large compound libraries. The generated outputs can be used as high-quality ligand sets for downstream virtual screening, molecular docking, and drug discovery studies targeting central nervous system diseases such as Alzheimer's disease.

The modular design of the workflow allows easy extension with additional filters and descriptor calculations in future projects.

---

## Future Improvements

Potential future developments include:

- Additional drug-likeness filters
- QSAR descriptor integration
- Machine learning-based compound prioritization
- Interactive visualizations
- Support for additional molecular file formats

---

## Author

**Monireh A. (Arina)**

Biomedical Engineering Graduate  
AI in Drug Discovery Enthusiast  
In Silico Drug Design Explorer