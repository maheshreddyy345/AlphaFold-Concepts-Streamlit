import random
import numpy as np
import matplotlib.pyplot as plt

# 1. Setup
AMINO_ACIDS = list("ACDEFGHIKLMNPQRSTVWY")
AA_TO_INT = {aa: i for i, aa in enumerate(AMINO_ACIDS)}
SEQ_LENGTH = 50
NUM_DESCENDANTS = 100
MUTATION_RATE = 0.1

def get_random_aa():
    return random.choice(AMINO_ACIDS)

def generate_random_sequence(length):
    return [get_random_aa() for _ in range(length)]

# 2. Create Ancestor
ancestor = generate_random_sequence(SEQ_LENGTH)

# 3. Generate Descendants
descendants = []

for _ in range(NUM_DESCENDANTS):
    # Copy ancestor
    seq = ancestor[:]
    
    # Mutate 10% of positions
    num_mutations = int(SEQ_LENGTH * MUTATION_RATE)
    mutation_indices = random.sample(range(SEQ_LENGTH), num_mutations)
    
    for idx in mutation_indices:
        seq[idx] = get_random_aa()
        
    # 4. The Trick: Co-evolutionary Rule
    # "Column 10" -> Index 9
    # "Column 25" -> Index 24
    
    col_10_idx = 9
    col_25_idx = 24
    
    # Check Column 10
    aa_at_10 = seq[col_10_idx]
    
    if aa_at_10 == 'A':
        seq[col_25_idx] = 'K'
    elif aa_at_10 == 'G':
        seq[col_25_idx] = 'D'
    else:
        # "Otherwise, make them random."
        seq[col_25_idx] = get_random_aa()

    # Re-apply the rule to ensure it holds
    if seq[col_10_idx] == 'A':
        seq[col_25_idx] = 'K'
    elif seq[col_10_idx] == 'G':
        seq[col_25_idx] = 'D'
    
    descendants.append(seq)

# 5. Convert to Matrix
# Shape: (NUM_DESCENDANTS, SEQ_LENGTH)
matrix = np.zeros((NUM_DESCENDANTS, SEQ_LENGTH), dtype=int)

for i, seq in enumerate(descendants):
    for j, aa in enumerate(seq):
        matrix[i, j] = AA_TO_INT[aa]

# 6. Calculate Covariance
# We want to compare columns (positions), so we transpose the matrix
# Original matrix: (Species, Positions) -> (100, 50)
# Transposed matrix: (Positions, Species) -> (50, 100)
# np.cov expects each row to be a variable (position) and columns to be observations (species)
# So we pass the Transposed matrix (or matrix.T)
# Covariance Matrix Shape: (SEQ_LENGTH, SEQ_LENGTH) -> (50, 50)

cov_matrix = np.cov(matrix.T)

# 7. Visualization
plt.figure(figsize=(10, 8))
plt.imshow(cov_matrix, cmap='Greens', interpolation='nearest')
plt.title('AlphaFold Attention Map (The Machine Sees the Connection)')
plt.ylabel('Residue Position')
plt.xlabel('Residue Position')
plt.colorbar(label='Covariance')

# Highlight the connection points
# x=10, y=25 (index 9, 24)
# x=25, y=10 (index 24, 9)
# We can just let the heatmap do the talking, but the prompt asked for the bright spot to be there.

print("Displaying Covariance Matrix...")
plt.show()
print("Done.")
