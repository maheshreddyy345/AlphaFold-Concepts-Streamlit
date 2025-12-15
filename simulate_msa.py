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
        # Ideally, we should ensure it's random if it hasn't been set by the rule.
        # But if it was already mutated to something else, should we re-randomize?
        # The prompt says "Otherwise, make them random." implying explicit randomization
        # might be expected if the condition isn't met, or just leave it as the 'background' random state.
        # To be safe and strictly follow "make them random", I will force a random choice here
        # to ensure there's no lingering correlation from the ancestor if the ancestor accidentally had A or G.
        # However, 10% mutation means 90% matches ancestor. 
        # If ancestor had 'A' at 10 and 'K' at 25, preserving it is fine.
        # But if ancestor had 'A' at 10 and 'L' at 25, and we didn't mutate those spots, 
        # we still satisfy the rule 'If A then K'? No, we need to enforcing it.
        # Wait, the prompt says "If Col 10... then Col 25... Otherwise make them random."
        # This implies Col 25 should be random if Col 10 is NOT A or G.
        seq[col_25_idx] = get_random_aa()

    # Re-apply the rule to ensure it holds even after the "Otherwise" clause or mutations
    # (The logic above was slightly order-dependent, let's make it cleaner)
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

# 6. Plot
plt.figure(figsize=(12, 6))
plt.imshow(matrix, aspect='auto', cmap='tab20', interpolation='nearest')
plt.title('Synthetic MSA (Spot the Correlated Columns at 10 and 25)')
plt.ylabel('Species')
plt.xlabel('Residue Position')
plt.colorbar(label='Amino Acid ID (0-19)')

# Show the plot
print("Displaying plot...")
plt.show()
print("Done.")
