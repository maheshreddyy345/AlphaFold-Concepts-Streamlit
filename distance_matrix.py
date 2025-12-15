import numpy as np
import matplotlib.pyplot as plt
from Bio.PDB import PDBParser

def main():
    # Load the structure
    parser = PDBParser(QUIET=True)
    # Assuming the file is in the current directory
    structure = parser.get_structure('1CAG', '1cag.pdb')

    # Get the first model
    model = structure[0]
    
    # Get the first chain
    # We can iterate to find the first chain or just take the first one
    chain = next(iter(model))

    # Extract Alpha Carbon (CA) atoms
    ca_atoms = []
    for residue in chain:
        if residue.has_id('CA'):
            ca_atoms.append(residue['CA'])

    # Create NumPy matrix
    num_residues = len(ca_atoms)
    distance_matrix = np.zeros((num_residues, num_residues))

    # Calculate distances
    for i in range(num_residues):
        for j in range(num_residues):
            # Biopython atom objects support subtraction to get distance
            distance_matrix[i, j] = ca_atoms[i] - ca_atoms[j]

    # Display using matplotlib
    plt.figure(figsize=(8, 6))
    plt.imshow(distance_matrix, cmap='viridis_r', interpolation='nearest')
    
    # Add colorbar
    cbar = plt.colorbar()
    cbar.set_label('Distance (Angstroms)')

    # Add title and labels
    plt.title('Protein Contact Map (Distance Matrix)')
    plt.xlabel('Residue Index')
    plt.ylabel('Residue Index')

    # Add a print statement to confirm execution in terminal
    print(f"Generated distance matrix for {num_residues} residues.")
    print("Displaying plot...")
    
    plt.show()

if __name__ == "__main__":
    main()
