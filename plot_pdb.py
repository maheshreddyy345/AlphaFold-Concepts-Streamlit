import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
from Bio import PDB
import sys

def plot_pdb(pdb_filename):
    """
    Parses a PDB file and plots the 3D structure of the Alpha Carbon atoms.
    """
    try:
        # Create a PDB parser
        parser = PDB.PDBParser(QUIET=True)
        
        # Parse the structure
        structure = parser.get_structure('protein', pdb_filename)
        
        # Get the first chain from the first model
        model = structure[0]
        chain = next(iter(model)) # Get the first chain
        
        # Extract CA coordinates
        x_coords = []
        y_coords = []
        z_coords = []
        
        for residue in chain:
            if 'CA' in residue:
                atom = residue['CA']
                coord = atom.get_coord()
                x_coords.append(coord[0])
                y_coords.append(coord[1])
                z_coords.append(coord[2])
        
        if not x_coords:
            print("No Alpha Carbon ('CA') atoms found in the first chain.")
            return

        # Create 3D plot
        fig = plt.figure()
        ax = fig.add_subplot(111, projection='3d')
        
        # Plot the coordinates
        ax.plot(x_coords, y_coords, z_coords, c='blue', marker='o', markersize=4, linewidth=2, label='Backbone Trace')
        
        # Set labels and title
        ax.set_xlabel('X')
        ax.set_ylabel('Y')
        ax.set_zlabel('Z')
        ax.set_title('3D Backbone Trace (Alpha Carbons Only)')
        
        # Add legend
        ax.legend()
        
        # Show plot
        plt.show()
        print("Plot displayed successfully.")
        
    except FileNotFoundError:
        print(f"Error: The file '{pdb_filename}' was not found. Please ensure it is in the same directory.")
    except Exception as e:
        print(f"An error occurred: {e}")

if __name__ == "__main__":
    # Allow optional command line argument for filename, default to 1cag.pdb
    if len(sys.argv) > 1:
        filename = sys.argv[1]
    else:
        filename = '1cag.pdb'
        
    plot_pdb(filename)
