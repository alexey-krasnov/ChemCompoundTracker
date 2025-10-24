# ChemCompound Tracker

A comprehensive chemical compound validation and tracking toolkit with interactive Streamlit interface.

## Features

### Core Functionality

- **SMILES/InChI/InChIKey Processing**: Convert between chemical structure representations
- **Structure Search**: Find compounds by SMILES, InChI, or InChIKey
- **Similarity Search**: Find structurally similar compounds using Tanimoto similarity
- **CRUD Operations**: Add, remove, and manage compound records
- **Data Validation**: Validate SMILES strings and detect cleaning issues
- **Duplicate Detection**: Identify and remove duplicate compounds

### Chemical Analysis

- **Molecular Properties**: Calculate MW, LogP, H-donors/acceptors, rotatable bonds, etc.
- **Lipinski's Rule of Five**: Check drug-likeness compliance
- **Functional Group Analysis**: Detect common functional groups
- **Molecular Weight Filtering**: Filter compounds by MW range
- **Complexity Filtering**: Filter by molecular complexity metrics

### Visualization

- **Molecular Weight Distribution**: Histogram of compound MW
- **Lipinski Compliance**: Bar chart of Ro5 violations
- **Chemical Space Plot**: MW vs LogP scatter plot
- **Functional Group Distribution**: Bar chart of functional groups
- **Interactive Streamlit Interface**: Web-based UI for all features

## Installation

### Install from Source


```bash
# Clone or download the repository
git clone https://github.com/alexey-krasnov/ChemCompoundTracker.git

cd ChemCompoundTracker

# Install the package
pip install -e .
```

### Dependencies

The following packages will be installed automatically:

- `pandas` - Data manipulation
- `rdkit` - Chemistry toolkit
- `matplotlib` - Plotting (for standalone use)
- `streamlit` - Web interface (optional, for web app)

## Usage

### 1. Python Package

```python
from chemcompound_tracker import ChemCompoundTracker

# Initialize with your CSV file
tracker = ChemCompoundTracker('path/to/your/data.csv')

# Search for a compound
result = tracker.search_in_dataset('CCO', input_type='smiles')
print(result)

# Find similar structures
similar = tracker.find_similar_structures('CCO', threshold=0.8)
print(similar)

# Analyze molecular properties
props = tracker.analyze_molecular_properties()
print(props.describe())

# Filter by molecular weight
filtered = tracker.filter_by_molecular_weight(min_mw=150, max_mw=500)

# Generate plots
tracker.plot_molecular_weight_distribution()
tracker.plot_lipinski_rule_of_five()
tracker.plot_chemical_space_scatter()
tracker.plot_functional_group_analysis()

# Add a compound
tracker.add_compound('CCO', metadata={'source': 'manual_entry'})

# Remove duplicates
tracker.remove_duplicates()
```

### 2. Streamlit Web App

```bash
# Install streamlit if not already installed
pip install streamlit

# Run the web app
streamlit run streamlit_app.py
```

The web app provides three main pages:

- **Search**: Look up compounds by SMILES/InChI/InChIKey, find similar structures
- **Dataset Overview**: View dataset statistics, filter by properties, export results
- **Visualization**: Interactive plots for MW distribution, Ro5 compliance, chemical space, and functional groups

## Data Format

Your CSV file should contain at least these columns:

- `smiles_GT` - Ground truth SMILES strings
- `inchikey_GT` - Ground truth InChIKeys (optional, will be generated)
- `inchi_GT` - Ground truth InChI strings (optional)

Example:

```csv
smiles_GT,inchikey_GT,inchi_GT
CCO,LFQSCWFLJHTTHZ-UHFFFAOYSA-N,InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3
CC(=O)O,QTBSBXVTEAMEQO-UHFFFAOYSA-N,InChI=1S/C2H4O2/c1-2(3)4/h1H3,(H,3,4)
```

## API Reference

### Main Methods

- `search_in_dataset(input_str, input_type='smiles')` - Search for compound
- `find_similar_structures(smiles, threshold=0.8)` - Find similar compounds
- `analyze_molecular_properties()` - Calculate descriptors for all compounds
- `filter_by_molecular_weight(min_mw, max_mw)` - Filter by MW range
- `filter_by_complexity(min_complexity, max_complexity)` - Filter by complexity
- `add_compound(smiles, inchikey_gt=None, metadata=None)` - Add new compound
- `remove_duplicates(by='inchikey_GT', keep='first')` - Remove duplicates
- `batch_validate()` - Validate all SMILES
- `clean_smiles(smiles)` - Clean SMILES string
- `fill_smiles_from_inchi()` - Fill missing SMILES from InChI

### Plotting Methods

- `plot_molecular_weight_distribution(bins=50)` - MW histogram
- `plot_lipinski_rule_of_five()` - Ro5 compliance chart
- `plot_chemical_space_scatter()` - MW vs LogP scatter
- `plot_functional_group_analysis()` - Functional group bar chart

## Notes

- Molecular weights are reported in **g/mol** (molar mass), which is the standard unit in chemistry
- SMILES cleaning automatically removes common contaminants (salts, metals, solvents)
- InChIKeys are normalized (stripped, uppercase) for reliable matching
- Similarity search uses Morgan fingerprints with radius 2

## License

MIT License

## Author

Dr. Aleksei Krasov (a.krasnov@digital-science.com)

