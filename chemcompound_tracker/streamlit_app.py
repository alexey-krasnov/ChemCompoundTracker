import streamlit as st
import pandas as pd
import io
from chemcompound_tracker import ChemCompoundTracker
import matplotlib.pyplot as plt

# Page configuration
st.set_page_config(
    page_title="ChemCompound Tracker",
    page_icon="🧪",
    layout="wide",
    initial_sidebar_state="expanded"
)

# Sidebar navigation
st.sidebar.title("🧪 ChemCompound Tracker")
page = st.sidebar.radio(
    "Navigation",
    ["Home", "Search", "CRUD Operations", "Analysis", "Visualization", "Export"]
)

# File uploader in sidebar
st.sidebar.markdown("---")
st.sidebar.subheader("Load Dataset")
uploaded_file = st.sidebar.file_uploader("Upload CSV file", type=['csv'])

if uploaded_file is not None:
    try:
        st.session_state.tracker = ChemCompoundTracker(uploaded_file)
        st.sidebar.success(f"✅ Loaded {len(st.session_state.tracker.df)} compounds")
    except Exception as e:
        st.sidebar.error(f"Error loading file: {e}")
else:
    # Initialize session state
    if 'tracker' not in st.session_state:
        # CSV_PATH = "data/chem_gt_sample_50.csv"
        CSV_PATH = "/Users/alekseikrasov/Desktop/OntoChem/work/training_courses/ai-hack-day_24.11.2025/data/chem_gt_inchi_key_smiles.csv"
        st.session_state.tracker = ChemCompoundTracker(CSV_PATH)


# Check if tracker is loaded
if st.session_state.tracker is None:
    st.warning("⚠️ Please upload a CSV file to get started")
    st.info("The CSV should contain columns like `smiles_GT`, `inchikey_GT`, etc.")
    st.stop()

tracker = st.session_state.tracker

# ============== HOME PAGE ==============
if page == "Home":
    st.title("🧪 Chemical Compound Tracker")
    st.markdown("### Dataset Overview")

    col1, col2, col3, col4 = st.columns(4)

    with col1:
        st.metric("Total Compounds", len(tracker.df))
    with col2:
        st.metric("Unique InChIKeys", tracker.df['inchikey_GT'].nunique())
    with col3:
        st.metric("Columns", len(tracker.df.columns))
    with col4:
        missing = tracker.df.isnull().sum().sum()
        st.metric("Missing Values", missing)

    st.markdown("---")

    # Summary statistics
    st.subheader("Summary Statistics")
    stats = tracker.generate_summary_stats()

    col1, col2 = st.columns([1, 1])

    with col1:
        st.write("**Dataset Information:**")
        st.json({
            "Total Records": stats['total_records'],
            "Unique InChIKeys": stats['unique_inchikeys']
        })

    with col2:
        st.write("**Missing Values:**")
        missing_df = pd.DataFrame(stats['missing_values'].items(), columns=['Column', 'Missing'])
        missing_df = missing_df[missing_df['Missing'] > 0].sort_values('Missing', ascending=False)
        if not missing_df.empty:
            st.dataframe(missing_df, use_container_width=True)
        else:
            st.success("No missing values!")

    st.markdown("---")
    st.subheader("Dataset Preview")
    st.dataframe(tracker.df.head(20), use_container_width=True)

# ============== SEARCH PAGE ==============
elif page == "Search":
    st.title("🔍 Search Compounds")

    tab1, tab2, tab3 = st.tabs(["Structure Search", "Similar Structures", "Filter by Properties"])

    with tab1:
        st.subheader("Search by Structure")

        col1, col2 = st.columns([2, 1])

        with col1:
            search_input = st.text_input("Enter SMILES, InChI, or InChIKey:", "")
        with col2:
            input_type = st.selectbox("Input Type:", ["smiles", "inchi", "inchikey"])

        if st.button("🔍 Search", type="primary"):
            if search_input:
                with st.spinner("Searching..."):
                    result = tracker.search_in_dataset(search_input, input_type=input_type)

                if result.get("found"):
                    st.success(f"✅ Found {result['count']} matching record(s)")
                    st.write(f"**InChIKey:** `{result['inchikey']}`")
                    st.dataframe(pd.DataFrame(result['records']), use_container_width=True)
                else:
                    st.warning("❌ No matches found")
                    if "inchikey" in result:
                        st.write(f"**Searched InChIKey:** `{result['inchikey']}`")
            else:
                st.warning("Please enter a structure to search")

    with tab2:
        st.subheader("Find Similar Structures")

        col1, col2 = st.columns([2, 1])

        with col1:
            query_smiles = st.text_input("Query SMILES:", "")
        with col2:
            threshold = st.slider("Similarity Threshold:", 0.0, 1.0, 0.8, 0.05)

        if st.button("Find Similar", type="primary"):
            if query_smiles:
                with st.spinner("Calculating similarities..."):
                    similar = tracker.find_similar_structures(query_smiles, threshold=threshold)

                if isinstance(similar, list) and similar:
                    st.success(f"✅ Found {len(similar)} similar compounds")
                    similar_df = pd.DataFrame(similar)
                    st.dataframe(similar_df, use_container_width=True)
                else:
                    st.warning("No similar structures found or invalid SMILES")
            else:
                st.warning("Please enter a SMILES string")

    with tab3:
        st.subheader("Filter by Molecular Properties")

        col1, col2 = st.columns(2)

        with col1:
            st.write("**Molecular Weight Filter:**")
            use_mw = st.checkbox("Enable MW filter")
            if use_mw:
                min_mw = st.number_input("Min MW:", value=0.0, step=10.0)
                max_mw = st.number_input("Max MW:", value=1000.0, step=10.0)

        with col2:
            st.write("**Complexity Filter:**")
            use_complexity = st.checkbox("Enable complexity filter")
            if use_complexity:
                min_complexity = st.number_input("Min Complexity:", value=0.0, step=10.0)
                max_complexity = st.number_input("Max Complexity:", value=1000.0, step=10.0)

        if st.button("Apply Filters", type="primary"):
            filtered_df = tracker.df.copy()

            if use_mw:
                with st.spinner("Filtering by molecular weight..."):
                    filtered_df = tracker.filter_by_molecular_weight(min_mw=min_mw, max_mw=max_mw)

            if use_complexity and not filtered_df.empty:
                with st.spinner("Filtering by complexity..."):
                    tracker_temp = ChemCompoundTracker.__new__(ChemCompoundTracker)
                    tracker_temp.df = filtered_df
                    filtered_df = tracker_temp.filter_by_complexity(min_complexity=min_complexity, max_complexity=max_complexity)

            st.success(f"✅ Found {len(filtered_df)} compounds matching filters")
            st.dataframe(filtered_df, use_container_width=True)

# ============== CRUD OPERATIONS ==============
elif page == "CRUD Operations":
    st.title("✏️ CRUD Operations")

    tab1, tab2, tab3 = st.tabs(["Add Compound", "Remove Duplicates", "Validate"])

    with tab1:
        st.subheader("Add New Compound")

        col1, col2 = st.columns(2)

        with col1:
            new_smiles = st.text_input("SMILES:", "")
            new_inchikey = st.text_input("InChIKey (optional):", "")

        with col2:
            source = st.text_input("Source:", "")
            notes = st.text_area("Notes:", "")

        if st.button("➕ Add Compound", type="primary"):
            if new_smiles:
                metadata = {}
                if source:
                    metadata['source'] = source
                if notes:
                    metadata['notes'] = notes

                result = tracker.add_compound(
                    new_smiles,
                    inchikey_gt=new_inchikey if new_inchikey else None,
                    metadata=metadata
                )

                if result['status'] == 'success':
                    st.success(f"✅ Compound added! InChIKey: {result['inchikey']}")
                else:
                    st.error("Failed to add compound")
            else:
                st.warning("Please enter a SMILES string")

    with tab2:
        st.subheader("Remove Duplicate Compounds")

        col1, col2 = st.columns([1, 1])

        with col1:
            dup_column = st.selectbox("Identify duplicates by:", ["inchikey_GT", "smiles_GT"])
        with col2:
            keep_option = st.selectbox("Keep:", ["first", "last"])

        if st.button("🗑️ Remove Duplicates", type="primary"):
            result = tracker.remove_duplicates(by=dup_column, keep=keep_option)
            st.success(f"✅ Removed {result['removed']} duplicates. {result['remaining']} compounds remaining.")

    with tab3:
        st.subheader("Validate SMILES")

        if st.button("🔍 Run Validation", type="primary"):
            with st.spinner("Validating all SMILES..."):
                validation_results = tracker.batch_validate()

            invalid_count = len(validation_results[~validation_results['is_valid']])
            needs_cleaning = len(validation_results[validation_results['needs_cleaning']])

            col1, col2, col3 = st.columns(3)
            with col1:
                st.metric("Valid SMILES", len(validation_results[validation_results['is_valid']]))
            with col2:
                st.metric("Invalid SMILES", invalid_count)
            with col3:
                st.metric("Needs Cleaning", needs_cleaning)

            st.markdown("---")
            st.dataframe(validation_results, use_container_width=True)

# ============== ANALYSIS PAGE ==============
elif page == "Analysis":
    st.title("📊 Molecular Analysis")

    tab1, tab2 = st.tabs(["Molecular Properties", "Cleaning Issues"])

    with tab1:
        st.subheader("Molecular Property Analysis")

        if st.button("🧮 Calculate Properties", type="primary"):
            with st.spinner("Calculating molecular properties..."):
                props_df = tracker.analyze_molecular_properties()

            st.success(f"✅ Calculated properties for {len(props_df)} compounds")

            # Statistics
            st.write("**Property Statistics:**")
            st.dataframe(props_df.describe(), use_container_width=True)

            st.markdown("---")
            st.write("**Detailed Properties:**")
            st.dataframe(props_df, use_container_width=True)

            # Download button
            csv = props_df.to_csv(index=False).encode('utf-8')
            st.download_button(
                "📥 Download Properties CSV",
                csv,
                "molecular_properties.csv",
                "text/csv",
                key='download-csv'
            )

    with tab2:
        st.subheader("SMILES Cleaning Issues")

        if st.button("🔍 Detect Issues", type="primary"):
            with st.spinner("Analyzing SMILES..."):
                issues_df = tracker.detect_smiles_cleaning_issues()

            if not issues_df.empty:
                st.warning(f"⚠️ Found {len(issues_df)} compounds that need cleaning")
                st.dataframe(issues_df, use_container_width=True)
            else:
                st.success("✅ No cleaning issues found!")

# ============== VISUALIZATION PAGE ==============
elif page == "Visualization":
    st.title("📈 Visualization")

    st.info("""
    **Welcome to the Visualization Dashboard!**
    
    This section provides visual insights into your chemical compound dataset:
    - **Molecular Weight**: Analyze size distribution of compounds
    - **Lipinski Ro5**: Assess drug-likeness based on Lipinski's Rule of Five
    - **Chemical Space**: Explore compounds by molecular weight vs lipophilicity
    - **Functional Groups**: Identify common structural features
    """)

    tab1, tab2, tab3, tab4 = st.tabs([
        "Molecular Weight",
        "Lipinski Ro5",
        "Chemical Space",
        "Functional Groups"
    ])

    with tab1:
        st.subheader("Molecular Weight Distribution")

        st.markdown("""
        **What is Molecular Weight?**
        
        Molecular weight (MW) is the sum of atomic masses in a molecule, measured in g/mol.
        
        **Why is it important?**
        - Affects absorption, distribution, and membrane permeability
        - Drug-like molecules typically have MW between 150-500 g/mol
        - Higher MW compounds may have poor bioavailability
        """)

        bins = st.slider("Number of bins:", 10, 100, 50,
                        help="Controls the granularity of the histogram. More bins = more detail.")

        if st.button("Generate MW Plot", type="primary"):
            with st.spinner("Generating plot..."):
                fig = tracker.plot_molecular_weight_distribution(bins=bins)
                st.pyplot(plt.gcf())
                plt.close()

                # Show statistics
                props = tracker.analyze_molecular_properties()
                col1, col2, col3 = st.columns(3)
                with col1:
                    st.metric("Average MW", f"{props['molecular_weight'].mean():.2f} g/mol")
                with col2:
                    st.metric("Median MW", f"{props['molecular_weight'].median():.2f} g/mol")
                with col3:
                    st.metric("Max MW", f"{props['molecular_weight'].max():.2f} g/mol")

    with tab2:
        st.subheader("Lipinski Rule of Five Compliance")

        st.markdown("""
        **What is Lipinski's Rule of Five?**
        
        A set of guidelines to evaluate drug-likeness and oral bioavailability:
        
        | Criterion | Rule | Why it matters |
        |-----------|------|----------------|
        | MW | ≤ 500 g/mol | Smaller molecules absorb better |
        | LogP | ≤ 5 | Balance between lipophilicity/hydrophilicity |
        | H-bond donors | ≤ 5 | Affects membrane permeability |
        | H-bond acceptors | ≤ 10 | Too many hinder absorption |
        
        **Interpretation:**
        - **0-1 violations**: Drug-like compound ✅
        - **2+ violations**: May have poor oral bioavailability ⚠️
        """)

        if st.button("Generate Ro5 Plot", type="primary"):
            with st.spinner("Analyzing Ro5 compliance..."):
                ro5_stats = tracker.plot_lipinski_rule_of_five()
                st.pyplot(plt.gcf())
                plt.close()

                st.markdown("---")
                st.write("**Compliance Statistics:**")

                # Create colored metrics
                col1, col2, col3 = st.columns(3)
                with col1:
                    st.metric("Compliant Compounds", ro5_stats['compliant'],
                             f"{ro5_stats['compliance_rate']:.1f}%")
                with col2:
                    st.metric("Total Compounds", ro5_stats['total'])
                with col3:
                    non_compliant = ro5_stats['total'] - ro5_stats['compliant']
                    st.metric("Non-compliant", non_compliant)

    with tab3:
        st.subheader("Chemical Space (MW vs LogP)")

        st.markdown("""
        **What is Chemical Space?**
        
        A 2D representation of compounds based on key physicochemical properties:
        - **X-axis (Molecular Weight)**: Size of the molecule
        - **Y-axis (LogP)**: Lipophilicity (fat solubility)
        
        **What does LogP mean?**
        - **Positive LogP**: Compound prefers lipid (fat) environments
        - **Negative LogP**: Compound prefers aqueous (water) environments
        - **Optimal range**: 0-3 for drug-like molecules
        
        **Red dashed lines** mark Lipinski Ro5 boundaries (MW=500, LogP=5)
        """)

        if st.button("Generate Chemical Space Plot", type="primary"):
            with st.spinner("Generating plot..."):
                tracker.plot_chemical_space_scatter()
                st.pyplot(plt.gcf())
                plt.close()

                st.success("💡 Compounds in the **bottom-left quadrant** are typically most drug-like")

    with tab4:
        st.subheader("Functional Group Analysis")

        st.markdown("""
        **What are Functional Groups?**
        
        Specific arrangements of atoms that determine chemical reactivity and properties.
        
        **Common functional groups:**
        - **Aromatic rings**: Provide structural rigidity
        - **Alcohols (-OH)**: Increase water solubility
        - **Amines (-NH₂)**: Affect pH-dependent properties
        - **Carboxylic acids (-COOH)**: Add acidic character
        - **Ketones/Esters**: Affect metabolism and clearance
        
        **Why analyze them?**
        - Predict chemical reactivity
        - Understand structure-activity relationships
        - Identify potential metabolic liabilities
        """)

        if st.button("Generate FG Plot", type="primary"):
            with st.spinner("Analyzing functional groups..."):
                fg_counts = tracker.plot_functional_group_analysis()
                st.pyplot(plt.gcf())
                plt.close()

                st.markdown("---")
                st.write("**Functional Group Counts:**")
                st.dataframe(fg_counts.to_frame("Count"), use_container_width=True)

                # Add interpretation help
                st.info("""
                **How to interpret:**
                - Higher counts indicate more compounds contain that functional group
                - Diversity of functional groups suggests a varied chemical library
                - Absence of certain groups may indicate gaps in your dataset
                """)

# ============== EXPORT PAGE ==============
elif page == "Export":
    st.title("📤 Export Data")

    st.subheader("Export Current Dataset")

    export_format = st.radio("Export Format:", ["CSV", "Excel", "JSON"])

    if st.button("📥 Generate Export File", type="primary"):
        if export_format == "CSV":
            csv = tracker.df.to_csv(index=False).encode('utf-8')
            st.download_button(
                "Download CSV",
                csv,
                "chem_compounds_export.csv",
                "text/csv"
            )

        elif export_format == "Excel":
            buffer = io.BytesIO()
            with pd.ExcelWriter(buffer, engine='openpyxl') as writer:
                tracker.df.to_excel(writer, index=False, sheet_name='Compounds')

            st.download_button(
                "Download Excel",
                buffer.getvalue(),
                "chem_compounds_export.xlsx",
                "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
            )

        elif export_format == "JSON":
            json_str = tracker.df.to_json(orient='records', indent=2)
            st.download_button(
                "Download JSON",
                json_str,
                "chem_compounds_export.json",
                "application/json"
            )

    st.markdown("---")
    st.subheader("Export Subset")

    col1, col2 = st.columns(2)

    with col1:
        start_idx = st.number_input("Start Index:", min_value=0, max_value=len(tracker.df)-1, value=0)
    with col2:
        end_idx = st.number_input("End Index:", min_value=1, max_value=len(tracker.df), value=min(100, len(tracker.df)))

    subset_df = tracker.df.iloc[start_idx:end_idx]

    st.write(f"**Preview ({len(subset_df)} rows):**")
    st.dataframe(subset_df, use_container_width=True)

    csv_subset = subset_df.to_csv(index=False).encode('utf-8')
    st.download_button(
        "📥 Download Subset CSV",
        csv_subset,
        "chem_compounds_subset.csv",
        "text/csv"
    )

# Footer
st.sidebar.markdown("---")
st.sidebar.info("ChemCompound Tracker v0.0.1")