import re
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem import Descriptors, Lipinski
import matplotlib.pyplot as plt
from rdkit.Chem import Fragments

class ChemCompoundTracker:
    def __init__(self, csv_path):
        self.df = pd.read_csv(csv_path)
        self.df['inchikey_GT'] = self.df['inchikey_GT'].str.strip().str.upper()

    def create_inchi_inchikey(self, smiles, remove_stereochemistry=True,):
        """
        Function to create InChI and InChIKey from SMILES with enhanced postprocessing
        to remove redundant parts.
        If match_score is provided and equals 0, return original SMILES without processing.
        """
        try:
            # Handle invalid SMILES early
            invalid_smiles = (None, 'None', '<invalid>', '', 'False', 'false', 'none', 'Nan', 'NaN')
            if smiles in invalid_smiles or pd.isna(smiles):
                print(f'Invalid SMILES detected: {smiles}, return None')
                return pd.Series([None, None, None])

            # Clean the SMILES first
            cleaned_smiles = self.clean_smiles(smiles)

            if not cleaned_smiles:
                return pd.Series([None, None, None])

            mol = Chem.MolFromSmiles(cleaned_smiles)

            if mol is None:
                # If cleaning failed, try original SMILES
                mol = Chem.MolFromSmiles(str(smiles))
                print(f'Cannot create Mol from original SMILES. Mol:{mol}, SMILES: {smiles}')
                if mol is None:
                    return pd.Series([smiles, None, None])
                cleaned_smiles = str(smiles)

            # Remove stereochemistry if requested
            if remove_stereochemistry:
                Chem.RemoveStereochemistry(mol)

            inchi = Chem.MolToInchi(mol)
            inchikey = Chem.MolToInchiKey(mol)

            # Debug output for cleaned SMILES
            if '.' in cleaned_smiles:
                print(f'Redundant parts NOT removed: {cleaned_smiles}')

            return pd.Series([cleaned_smiles, inchi, inchikey])

        except Exception as e:
            print(f"Error processing SMILES '{smiles}': {e}")
            return pd.Series([None, None, None])

    def _is_valid_smiles(self, smiles):
        """Check if SMILES string is valid"""
        invalid_smiles = (None, 'None', '<invalid>', '', 'False', 'false', 'none', 'Nan', 'NaN')
        return smiles not in invalid_smiles and not pd.isna(smiles)

    def smiles_to_mol(self, smiles, use_cleaning=True):
        """Convert SMILES to RDKit Mol object"""
        if not self._is_valid_smiles(smiles):
            return None

        if use_cleaning:
            cleaned_smiles = self.clean_smiles(smiles)
            if not cleaned_smiles:
                return None
            mol = Chem.MolFromSmiles(cleaned_smiles)

            # Fallback to original if cleaning failed
            if mol is None:
                mol = Chem.MolFromSmiles(str(smiles))
            return mol
        else:
            return Chem.MolFromSmiles(str(smiles))

    def mol_to_inchi(self, mol, remove_stereochemistry=True):
        """Convert Mol object to InChI string"""
        if mol is None:
            return None

        if remove_stereochemistry:
            Chem.RemoveStereochemistry(mol)

        try:
            return Chem.MolToInchi(mol)
        except Exception as e:
            print(f"Error converting Mol to InChI: {e}")
            return None

    def mol_to_inchikey(self, mol):
        """Convert Mol object to InChIKey string"""
        if mol is None:
            return None

        try:
            return Chem.MolToInchiKey(mol)
        except Exception as e:
            print(f"Error converting Mol to InChIKey: {e}")
            return None

    def inchi_to_inchikey(self, inchi_str):
        """Convert InChI string to InChIKey"""
        if inchi_str is None:
            return None

        try:
            return Chem.InchiToInchiKey(inchi_str)
        except Exception as e:
            print(f"Error converting InChI to InChIKey: {e}")
            return None

    def create_inchi_inchikey(self, smiles, remove_stereochemistry=True):
        """
        Create InChI and InChIKey from SMILES with enhanced postprocessing.
        Returns dict with cleaned_smiles, inchi, and inchikey.
        """
        if not self._is_valid_smiles(smiles):
            print(f'Invalid SMILES detected: {smiles}')
            return {'smiles': None, 'inchi': None, 'inchikey': None}

        # Get cleaned SMILES and convert to Mol
        cleaned_smiles = self.clean_smiles(smiles)
        mol = self.smiles_to_mol(smiles, use_cleaning=True)

        if mol is None:
            print(f'Cannot create Mol from SMILES: {smiles}')
            return {'smiles': smiles, 'inchi': None, 'inchikey': None}

        # Update cleaned_smiles if fallback to original was used
        if not cleaned_smiles:
            cleaned_smiles = str(smiles)

        # Generate InChI and InChIKey
        inchi = self.mol_to_inchi(mol, remove_stereochemistry)
        inchikey = self.mol_to_inchikey(mol)

        # Debug output
        if cleaned_smiles and '.' in cleaned_smiles:
            print(f'Redundant parts NOT removed: {cleaned_smiles}')

        return {
            'miles': cleaned_smiles,
            'inchi': inchi,
            'inchikey': inchikey
        }

    def normalize_to_inchikey(self, input_str, input_type='smiles'):
        """Convert SMILES/InChI/InChIKey to InChIKey for comparison"""
        try:
            if input_type == 'smiles':
                result = self.create_inchi_inchikey(input_str)
                return result['inchikey']

            elif input_type == 'inchi':
                mol = Chem.MolFromInchi(input_str)
                return self.mol_to_inchikey(mol)

            elif input_type == 'inchikey':
                return input_str.strip().upper()

            return None
        except Exception as e:
            print(f"Error normalizing to InChIKey: {e}")
            return None


    def search_in_dataset(self, input_str, input_type='smiles'):
        """Search if structure exists and show recognition results"""
        inchikey = self.normalize_to_inchikey(input_str, input_type)

        if inchikey is None:
            return {"found": False, "error": "Invalid input structure"}

        matches = self.df[self.df['inchikey_GT'] == inchikey]

        if matches.empty:
            return {"found": False, "inchikey": inchikey}

        return {
            "found": True,
            "inchikey": inchikey,
            "records": matches.to_dict('records'),
            "count": len(matches)
        }

    def clean_smiles(self, smiles):
        """
        Enhanced SMILES cleaning using regex patterns.
        Removes clearly redundant fragments at the beginning or end.
        """
        if pd.isna(smiles) or smiles is None:
            return smiles

        smiles_str = str(smiles).strip()
        original_smiles = smiles_str

        # Handle wildcard characters first
        if '*' in smiles_str:
            smiles_str = smiles_str.replace('*.', '').replace('*', '')
            if smiles_str.startswith('.'):
                smiles_str = smiles_str[1:]

        # Remove hydrogen molecules and atoms
        hydrogen_patterns = [
            r'\.\[HH\]',           # Hydrogen molecule [HH]
            r'\.\[H\+\]',          # Hydrogen ion [H+]
            r'\.\[H\]',            # Hydrogen atom [H]
            r'\[HH\]\.',           # Hydrogen molecule at start
            r'\[H\+\]\.',          # Hydrogen ion at start
            r'\[H\]\.',            # Hydrogen atom at start
        ]

        for pattern in hydrogen_patterns:
            smiles_str = re.sub(pattern, '', smiles_str)

        # Remove simple alkyl chains at the beginning (more specific patterns)
        alkyl_start_patterns = [
            r'^CCC\.',             # Propyl at start
            r'^CCCC\.',            # Butyl at start
            r'^CC\.',              # Ethyl at start
            r'^C\.',               # Methyl at start
        ]

        # Remove redundant fragments at the beginning
        start_patterns = [
            r'^O\.',               # Oxygen at start
            r'^S\.',               # Sulfur at start
            r'^N\.',               # Nitrogen at start
            r'^P\.',               # Phosphorus at start
            r'^Cl\.',              # Chlorine at start
            r'^Br\.',              # Bromine at start
            r'^I\.',               # Iodine at start
        ]

        # Remove metal complexes and salts (enhanced patterns)
        metal_patterns = [
            # Multiple metal combinations
            r'\.\[Mg\]\.\[Mg\]\.\[Mg\]\[Cr\]$',  # Specific complex
            r'\.\[Mg\]\[Mg\]$',                   # Magnesium dimer
            r'\.\[Mg\]\.\[Mg\]$',                 # Two separate Mg
            r'(\.\[Mg\]){2,}$',                   # Multiple Mg in brackets
            r'(\.\[Cr\]){2,}$',                   # Multiple Cr in brackets
            r'(\.\[Ca\]){2,}$',                   # Multiple Ca in brackets
            r'(\.\[Zn\]){2,}$',                   # Multiple Zn in brackets
            r'(\.\[Cu\]){2,}$',                   # Multiple Cu in brackets
            r'(\.\[Fe\]){2,}$',                   # Multiple Fe in brackets

            # General metal patterns
            r'\.\[Mg\]\[Cr\]$',                   # Mg-Cr complex
            r'\.\[Mg\]$',                         # Single Mg
            r'\.\[Cr\]$',                         # Single Cr
            r'\.Mg$',                             # Mg without brackets
            r'\.Cr$',                             # Cr without brackets
        ]

        # Remove redundant fragments at the end - REORDERED FOR SPECIFICITY
        end_patterns = [
            # MOST SPECIFIC PATTERNS FIRST - Complex combinations
            r'\.CO\.[A-Z][a-z]?$',      # CO and any metal like .CO.Mo, .CO.Ga, etc.
            r'\.CO\.\[[A-Z][a-z]?\]$',  # CO and any metal in brackets
            r'\.Cl\.[A-Z][a-z]?$',      # Chlorine and any metal
            r'\.Cl\.\[[A-Z][a-z]?\]$',  # Chlorine and any metal in brackets

            # Multiple repeated patterns at end
            r'(\.[A-Z][a-z]?){2,}$',    # Multiple metals like .Mo.Mo or .Ga.Ge
            r'(\.CO){2,}$',             # Multiple CO at end
            r'(\.Cl){2,}$',             # Multiple Cl at end

            # LESS SPECIFIC PATTERNS AFTER - Single elements in brackets
            r'\.\[[^\]]+\]$',           # Anything else in square brackets [CH3+], [Na+], [Cl-], [I-], [H+], [OH-], etc.
            r'\.\[[A-Z][a-z]?\]$',      # Any element in brackets like .[Ga], .[Ge], .[Mo]

            # LEAST SPECIFIC PATTERNS LAST - Single elements and simple compounds
            r'\.[A-Z][a-z]?$',          # Any element like .Ga, .Ge, .Mo, .Cu, .Ca, .Cd
            r'\.CO$',                   # Carbon monoxide at end
            r'\.O$',                    # Oxygen at end
            r'\.S$',                    # Sulfur at end
            r'\.N$',                    # Nitrogen at end
            r'\.P$',                    # Phosphorus at end
            r'\.Cl$',                   # Chlorine at end
            r'\.Br$',                   # Bromine at end
            r'\.I$',                    # Iodine at end
        ]

        # Remove simple alkyl chains at the end
        alkyl_end_patterns = [
            r'\.CCCC$',                # Butyl at end
            r'\.CCC$',                 # Propyl at end
            r'\.CC$',                  # Ethyl at end
            r'\.C$',                   # Methyl at end
        ]

        # Remove repeated fragments - generalized
        repeated_patterns = [
            r'(\.S){2,}$',           # Multiple sulfur at end
            r'(\.O){2,}$',           # Multiple oxygen at end
            r'(\.N){2,}$',           # Multiple nitrogen at end
            r'(\.Cl){2,}$',          # Multiple chlorine at end
            r'(\.P){2,}$',           # Multiple phosphorus at end
            r'(\.C){2,}$',           # Multiple carbon at end (be careful)
            r'(\.CC){2,}$',          # Multiple ethyl at end (be careful)
            r'(\.Br){2,}$',          # Multiple bromine at end
            r'(\.I){2,}$',           # Multiple iodine at end
            r'(\.CO){2,}$',          # Multiple CO at end

            # Generalized for any metal (both with and without brackets)
            r'(\.[A-Z][a-z]?){2,}$',     # Multiple metals at end
            r'(\.\[[A-Z][a-z]?\]){2,}$', # Multiple metals in brackets at end
            r'(\.\[[^\]]+\]){2,}$',      # Multiple ions in brackets at end
        ]

        cleaned_smiles = smiles_str

        # Apply hydrogen patterns first
        for pattern in hydrogen_patterns:
            cleaned_smiles = re.sub(pattern, '', cleaned_smiles)

        # Apply metal patterns
        for pattern in metal_patterns:
            cleaned_smiles = re.sub(pattern, '', cleaned_smiles)

        # Apply alkyl start patterns
        for pattern in alkyl_start_patterns:
            cleaned_smiles = re.sub(pattern, '', cleaned_smiles)

        # Apply start patterns
        for pattern in start_patterns:
            cleaned_smiles = re.sub(pattern, '', cleaned_smiles)

        # Apply end patterns
        for pattern in end_patterns:
            cleaned_smiles = re.sub(pattern, '', cleaned_smiles)

        # Apply alkyl end patterns
        for pattern in alkyl_end_patterns:
            cleaned_smiles = re.sub(pattern, '', cleaned_smiles)

        # Apply repeated patterns
        for pattern in repeated_patterns:
            cleaned_smiles = re.sub(pattern, '', cleaned_smiles)

        # Clean up any remaining issues
        cleaned_smiles = cleaned_smiles.strip('.')

        # If everything was removed, return None instead of original for invalid SMILES
        if not cleaned_smiles or len(cleaned_smiles) < 3:
            if original_smiles == '<invalid>' or 'invalid' in original_smiles.lower():
                print(f'Invalid SMILES detected: {original_smiles}, returning None')
                return None
            print(f'No remaining parts after cleaning: {cleaned_smiles}, returning original {original_smiles}')
            return original_smiles

        # Debug output for cleaned SMILES
        if '.' in cleaned_smiles:
            print(f'Redundant parts NOT removed: {cleaned_smiles}')

        return cleaned_smiles

    # Summary Statistics
    def generate_summary_stats(self):
        """Generate summary statistics for the dataset"""
        return {
            "total_records": len(self.df),
            "columns": list(self.df.columns),
            "missing_values": self.df.isnull().sum().to_dict(),
            "unique_inchikeys": self.df['inchikey_GT'].nunique() if 'inchikey_GT' in self.df.columns else 0
        }

    # Chemistry-Specific CRUD Operations
    def add_compound(self, smiles, inchikey_gt=None, metadata=None):
        """Add a new compound with automatic InChIKey generation if not provided"""
        if not inchikey_gt:
            result = self.create_inchi_inchikey(smiles)
            inchikey_gt = result['inchikey']
            inchi = result['inchi']

        new_record = {
            'smiles_GT': smiles,
            'inchikey_GT': inchikey_gt,
            'inchi_GT': inchi,
            **(metadata or {})
        }
        self.df = pd.concat([self.df, pd.DataFrame([new_record])], ignore_index=True)
        return {"status": "success", "inchikey": inchikey_gt}

    def remove_duplicates(self, by='inchikey_GT', keep='first'):
        """Remove duplicate compounds based on InChIKey"""
        original_count = len(self.df)
        self.df = self.df.drop_duplicates(subset=[by], keep=keep)
        removed = original_count - len(self.df)
        return {"status": "success", "removed": removed, "remaining": len(self.df)}

    def merge_compounds(self, inchikey1, inchikey2, keep_first=True):
        """Merge two compound records (useful for fixing duplicates)"""
        idx1 = self.df[self.df['inchikey_GT'] == inchikey1].index
        idx2 = self.df[self.df['inchikey_GT'] == inchikey2].index

        if len(idx1) == 0 or len(idx2) == 0:
            return {"status": "error", "message": "One or both InChIKeys not found"}

        if keep_first:
            self.df = self.df.drop(idx2)
        else:
            self.df = self.df.drop(idx1)

        return {"status": "success", "merged": True}

    def batch_validate(self):
        """Validate all SMILES in dataset and flag invalid ones"""
        validation_results = []
        for idx, row in self.df.iterrows():
            smiles = row.get('smiles_GT')
            is_valid = self._is_valid_smiles(smiles)
            mol = self.smiles_to_mol(smiles) if is_valid else None
            validation_results.append({
                'index': idx,
                'smiles': smiles,
                'is_valid': mol is not None,
                'needs_cleaning': smiles != self.clean_smiles(smiles) if is_valid else False
            })
        return pd.DataFrame(validation_results)

    #  Advanced Chemical Filtering & Search
    def find_similar_structures(self, smiles, threshold=0.8):
        """Find structurally similar compounds using Tanimoto similarity"""
        query_mol = self.smiles_to_mol(smiles)
        if query_mol is None:
            return {"status": "error", "message": "Invalid query SMILES"}

        # Use MorganGenerator instead of GetMorganFingerprintAsBitVect
        try:

            fpgen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
            query_fp = fpgen.GetFingerprint(query_mol)
        except ImportError:
            # Fallback for older RDKit versions
            query_fp = AllChem.GetMorganFingerprintAsBitVect(query_mol, 2, nBits=2048)

        similar = []
        for idx, row in self.df.iterrows():
            mol = self.smiles_to_mol(row['smiles_GT'])
            if mol:
                try:
                    if 'fpgen' in locals():
                        mol_fp = fpgen.GetFingerprint(mol)
                    else:
                        mol_fp = AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)

                    similarity = DataStructs.TanimotoSimilarity(query_fp, mol_fp)

                    if similarity >= threshold:
                        similar.append({
                            'index': idx,
                            'smiles': row['smiles_GT'],
                            'inchikey': row.get('inchikey_GT'),
                            'similarity': round(similarity, 3)
                        })
                except Exception as e:
                    print(f"Error calculating similarity for index {idx}: {e}")
                    continue

        return sorted(similar, key=lambda x: x['similarity'], reverse=True)


    def filter_by_molecular_weight(self, min_mw=None, max_mw=None):
        """Filter compounds by molecular weight range"""


        filtered = []
        for idx, row in self.df.iterrows():
            mol = self.smiles_to_mol(row['smiles_GT'])
            if mol:
                mw = Descriptors.MolWt(mol)
                if (min_mw is None or mw >= min_mw) and (max_mw is None or mw <= max_mw):
                    filtered.append({**row.to_dict(), 'molecular_weight': mw})

        return pd.DataFrame(filtered)

    def filter_by_complexity(self, min_complexity=None, max_complexity=None):
        """Filter by molecular complexity (ring count, heavy atom count)"""


        filtered = []
        for idx, row in self.df.iterrows():
            mol = self.smiles_to_mol(row['smiles_GT'])
            if mol:
                complexity = Descriptors.BertzCT(mol)  # Bertz complexity index
                heavy_atoms = Lipinski.HeavyAtomCount(mol)
                if (min_complexity is None or complexity >= min_complexity) and \
                   (max_complexity is None or complexity <= max_complexity):
                    filtered.append({
                        **row.to_dict(),
                        'complexity': complexity,
                        'heavy_atoms': heavy_atoms
                    })

        return pd.DataFrame(filtered)

    def analyze_molecular_properties(self):
        """Calculate molecular descriptors for all compounds"""


        properties = []
        for idx, row in self.df.iterrows():
            mol = self.smiles_to_mol(row['smiles_GT'])
            if mol:
                properties.append({
                    'index': idx,
                    'inchikey': row['inchikey_GT'],
                    'molecular_weight': Descriptors.MolWt(mol),
                    'logp': Descriptors.MolLogP(mol),
                    'h_donors': Lipinski.NumHDonors(mol),
                    'h_acceptors': Lipinski.NumHAcceptors(mol),
                    'rotatable_bonds': Lipinski.NumRotatableBonds(mol),
                    'aromatic_rings': Descriptors.NumAromaticRings(mol),
                    'heavy_atoms': Lipinski.HeavyAtomCount(mol)
                })
        return pd.DataFrame(properties)

    def plot_molecular_weight_distribution(self, bins=50):
        """Plot molecular weight distribution"""


        props_df = self.analyze_molecular_properties()

        plt.figure(figsize=(12, 6))
        plt.hist(props_df['molecular_weight'], bins=bins, edgecolor='black', alpha=0.7)
        plt.xlabel('Molecular Weight (g/mol)')
        plt.ylabel('Frequency')
        plt.title('Molecular Weight Distribution')
        plt.grid(True, alpha=0.3)
        plt.tight_layout()
        plt.show()

        return props_df['molecular_weight'].describe()

    def plot_lipinski_rule_of_five(self):
        """Visualize Lipinski's Rule of Five compliance"""


        props_df = self.analyze_molecular_properties()

        # Check Ro5 criteria
        props_df['ro5_violations'] = (
            (props_df['molecular_weight'] > 500).astype(int) +
            (props_df['logp'] > 5).astype(int) +
            (props_df['h_donors'] > 5).astype(int) +
            (props_df['h_acceptors'] > 10).astype(int)
        )

        violation_counts = props_df['ro5_violations'].value_counts().sort_index()

        plt.figure(figsize=(10, 6))
        violation_counts.plot(kind='bar', color=['green', 'yellow', 'orange', 'red', 'darkred'])
        plt.xlabel('Number of Ro5 Violations')
        plt.ylabel('Compound Count')
        plt.title('Lipinski Rule of Five Compliance')
        plt.xticks(rotation=0)
        plt.grid(True, alpha=0.3, axis='y')
        plt.tight_layout()
        plt.show()

        return {
            'compliant': len(props_df[props_df['ro5_violations'] <= 1]),
            'total': len(props_df),
            'compliance_rate': len(props_df[props_df['ro5_violations'] <= 1]) / len(props_df) * 100
        }

    def plot_chemical_space_scatter(self):
        """Plot compounds in MW vs LogP chemical space"""

        props_df = self.analyze_molecular_properties()

        plt.figure(figsize=(12, 8))
        plt.scatter(props_df['molecular_weight'], props_df['logp'], alpha=0.6, s=50)
        plt.xlabel('Molecular Weight (g/mol)')
        plt.ylabel('LogP (lipophilicity)')
        plt.title('Chemical Space: Molecular Weight vs LogP')
        plt.grid(True, alpha=0.3)

        # Add Ro5 boundaries
        plt.axvline(x=500, color='red', linestyle='--', label='MW=500 (Ro5)')
        plt.axhline(y=5, color='red', linestyle='--', label='LogP=5 (Ro5)')
        plt.legend()
        plt.tight_layout()
        plt.show()

    def plot_functional_group_analysis(self):
        """Analyze and plot common functional groups"""


        functional_groups = []
        for idx, row in self.df.iterrows():
            mol = self.smiles_to_mol(row['smiles_GT'])
            if mol:
                functional_groups.append({
                    'aromatic_rings': Fragments.fr_benzene(mol),
                    'alcohols': Fragments.fr_Al_OH(mol),
                    'amines': Fragments.fr_NH2(mol),
                    'carboxylic_acids': Fragments.fr_COO(mol),
                    'ketones': Fragments.fr_ketone(mol),
                    'esters': Fragments.fr_ester(mol),
                    'amides': Fragments.fr_amide(mol)
                })

        fg_df = pd.DataFrame(functional_groups)
        fg_counts = (fg_df > 0).sum()

        plt.figure(figsize=(12, 6))
        fg_counts.plot(kind='bar', color='steelblue')
        plt.xlabel('Functional Group')
        plt.ylabel('Number of Compounds Containing Group')
        plt.title('Functional Group Distribution')
        plt.xticks(rotation=45, ha='right')
        plt.grid(True, alpha=0.3, axis='y')
        plt.tight_layout()
        plt.show()

        return fg_counts

    def detect_smiles_cleaning_issues(self):
        """Identify compounds that need SMILES cleaning"""
        issues = []
        for idx, row in self.df.iterrows():
            smiles = row['smiles_GT']
            cleaned = self.clean_smiles(smiles)
            if smiles != cleaned:
                issues.append({
                    'index': idx,
                    'original': smiles,
                    'cleaned': cleaned,
                    'inchikey': row['inchikey_GT']
                })
        return pd.DataFrame(issues)

    def inchi_to_smiles(self, inchi_str):
        """Convert InChI string to SMILES"""
        if inchi_str is None or not isinstance(inchi_str, str):
            return None

        try:
            mol = Chem.MolFromInchi(inchi_str)
            if mol is None:
                return None
            return Chem.MolToSmiles(mol)
        except Exception as e:
            print(f"Error converting InChI to SMILES: {e}")
            return None

    def fill_smiles_from_inchi(self, inchi_column='inchi_GT', smiles_column='smiles_GT'):
        """Fill missing SMILES values by converting from InChI column"""
        if inchi_column not in self.df.columns:
            return {"status": "error", "message": f"Column '{inchi_column}' not found"}

        filled_count = 0
        for idx, row in self.df.iterrows():
            # Only fill if SMILES is missing/invalid but InChI exists
            if (pd.isna(row.get(smiles_column)) or not self._is_valid_smiles(row.get(smiles_column))) and \
               pd.notna(row.get(inchi_column)):
                inchi = row[inchi_column]
                smiles = self.inchi_to_smiles(inchi)
                if smiles:
                    self.df.at[idx, smiles_column] = smiles
                    filled_count += 1

        return {
            "status": "success",
            "filled": filled_count,
            "total_missing": self.df[smiles_column].isna().sum()
        }
