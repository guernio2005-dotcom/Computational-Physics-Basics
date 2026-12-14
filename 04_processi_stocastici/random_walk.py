import numpy as np
import matplotlib.pyplot as plt
# 1. Fondamental parameters
N = 100      # number ofsteps
n_chains = 6 # number of chains

# Direction Vectors
STEPS = np.array([
    [1, 0, 0], [-1, 0, 0],
    [0, 1, 0], [0, -1, 0],
    [0, 0, 1], [0, 0, -1]
])

# empty R2 list
R2_list = []
chains=[]# 2. Generating Ensemble
for _ in range(n_chains):
    current_pos = np.array([0, 0, 0])
    path = [current_pos]
    
    # SAW control
    visited = set()
    visited.add(tuple(current_pos))

    for step in range(N):
        # direction
        move = STEPS[np.random.randint(0, 6)]
        
        
        current_pos = current_pos + move
        # SAW control
        if tuple(current_pos) in visited:
            break  # we visited this node already, end the walk
        visited.add(tuple(current_pos))
        path.append(current_pos)
        pass 

    # D. Computing R^2
    R2 = np.sum(current_pos ** 2)
    
    # Saving the value
    R2 = np.sum(current_pos ** 2)
    R2_list.append(R2)
        
    path_array = np.array(path)
    chains.append(path_array)


# Avg R^2
print(f"Distanza quadratica media <R^2> per N={N}: {np.mean(R2_list)}")


#Plot


fig = plt.figure()
ax = fig.add_subplot(111, projection='3d')

# Drawing the walk
for path_array in chains:
    ax.plot(path_array[:, 0], path_array[:, 1], path_array[:, 2], marker='o', markersize=2)

ax.set_title(f"Visualizzazione di una Random Walk (N={N})")
plt.show()