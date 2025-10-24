# ChemCompoundTracker

A Python package for validating and tracking chemical compounds using SMILES, InChI, and InChIKey. Designed for chemical structure recognition benchmarking and dataset management.

## Features
- Search for compounds by SMILES, InChI, or InChIKey
- Clean and normalize SMILES
- Compare recognition results against ground truth
- Easy CSV integration

## Installation
```bash
pip install -e .
```

## Usage
```python
from chemcompoundtracker import ChemCompoundTracker
tracker = ChemCompoundTracker('chem_gt.csv')
result = tracker.search_in_dataset('CCO', input_type='smiles')
print(result)
```

## Requirements
- pandas
- rdkit

