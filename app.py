import streamlit as st
import numpy as np
import matplotlib.pyplot as plt
import tempfile
import os
from Bio.PDB import PDBParser
import py3Dmol
from stmol import showmol

# Set page config
st.set_page_config(layout="wide", page_title="Protein Scanner")

# Title
st.title("🧬 AlphaFold-Style Protein Scanner")

# Sidebar - File Uploader
st.sidebar.header("Upload PDB File")
uploaded_file = st.sidebar.file_uploader("Choose a PDB file", type="pdb")

if uploaded_file is not None:
    # Handle temporary file saving
    # Biopython requires a file path, so we save the uploaded file to a temporary file
    with tempfile.NamedTemporaryFile(delete=False, suffix=".pdb") as tmp_file:
        tmp_file.write(uploaded_file.getvalue())
        tmp_path = tmp_file.name

    try:
        # Parse PDB file
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure("protein", tmp_path)
        
        # Get the first model
        model = structure[0]
        
        # Collect residues and CA atoms
        residues = []
        ca_atoms = []
        
        for chain in model:
            for residue in chain:
                # Filter for standard residues (ignore HETATM)
                if residue.id[0] == ' ':
                    residues.append(residue)
                    if 'CA' in residue:
                        ca_atoms.append(residue['CA'])

        # Sidebar Stats
        if residues:
            st.sidebar.subheader("Protein Stats")
            st.sidebar.write(f"**Total Residues:** {len(residues)}")
            st.sidebar.write(f"**First Residue:** {residues[0].resname} {residues[0].id[1]}")
            st.sidebar.write(f"**Last Residue:** {residues[-1].resname} {residues[-1].id[1]}")
        
        # Tabs
        tab1, tab2 = st.tabs(["3D Visualization", "The Matrix"])

        # Tab 1: 3D Visualization
        with tab1:
            st.subheader("Interactive 3D Structure")
            
            # Read file content for py3Dmol
            with open(tmp_path, 'r') as f:
                pdb_content = f.read()
            
            view = py3Dmol.view(width=800, height=500)
            view.addModel(pdb_content, 'pdb')
            view.setStyle({'cartoon': {'color': 'spectrum'}})
            view.zoomTo()
            
            # Render using stmol
            showmol(view, height=500, width=800)

        # Tab 2: The Matrix (Distance Matrix)
        with tab2:
            st.subheader("Distance Matrix (Euclidean Distance of Alpha Carbons)")
            
            if len(ca_atoms) > 0:
                # Extract coordinates
                coords = np.array([atom.get_coord() for atom in ca_atoms])
                
                # Calculate distance matrix using broadcasting
                # dist_ij = sqrt(sum((x_i - x_j)^2))
                diff = coords[:, np.newaxis, :] - coords[np.newaxis, :, :]
                dist_matrix = np.sqrt(np.sum(diff**2, axis=-1))
                
                # Plotting
                fig, ax = plt.subplots(figsize=(8, 6))
                im = ax.imshow(dist_matrix, cmap='viridis_r', origin='lower')
                plt.colorbar(im, label='Distance (Å)')
                ax.set_title("Pairwise Distance Matrix")
                ax.set_xlabel("Residue Index")
                ax.set_ylabel("Residue Index")
                
                st.pyplot(fig)
            else:
                st.warning("No Alpha Carbon (CA) atoms found to calculate distances.")

    except Exception as e:
        st.error(f"Error parsing PDB file: {e}")
    finally:
        # Cleanup temporary file
        if os.path.exists(tmp_path):
            os.remove(tmp_path)

else:
    st.info("Please upload a PDB file to begin.")
