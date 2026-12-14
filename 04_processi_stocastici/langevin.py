import numpy as np
import matplotlib.pyplot as plt

# 1. Physical parameters
N = 20           # Monomers
gamma = 1.0      # Viscous Friction coefficient
k = 5.0          # Elastic Constant
kT = 1.0         # Thermal Energy
D = kT / gamma   # TFluctuation-Dissipation Theorem

# 2. Simulation parameters
dt = 0.005       # duration of a time step
n_steps = 10000  # number of time steps

# 3. Inizializing the monomers
pos = np.zeros((N, 2))
pos[:, 0] = np.arange(N)  # x = 0, 1, 2, ..., N-1
pos[:, 1] = 0.0           # y = 0

# plot
plt.ion()
fig, ax = plt.subplots(figsize=(6, 6))
line, = ax.plot(pos[:, 0], pos[:, 1], marker='o', markersize=6, linestyle='-', color='b')
ax.set_xlim(-10, N + 10)
ax.set_ylim(-10, 10)
ax.set_title("Modello di Rouse (Bead-Spring Polymer)")
Rg2_list=[]

# 4. Langevin Dynamics
for step in range(n_steps):
    
    forces = np.zeros((N, 2))
    delta_r = pos[1:] - pos[:-1]
    forces[:-1] += k * delta_r

    forces[1:] -= k * delta_r
    noise = np.random.normal(loc=0.0, scale=1.0, size=(N, 2)) #thermal noise
    pos = pos + (forces / gamma) * dt + np.sqrt(2 * D * dt) * noise
    cm = np.mean(pos, axis=0)
    Rg2 = np.mean(np.sum((pos - cm)**2, axis=1))
    Rg2_list.append(Rg2)  
    
    
    # Update the plot every 100 steps
    if step % 100 == 0:
        line.set_xdata(pos[:, 0])
        line.set_ydata(pos[:, 1])
        
        # We chase the center of mass
        ax.set_title(f"Rouse Model | $R_g^2$ istantaneo = {Rg2:.2f}")
        ax.set_xlim(cm[0] - 10, cm[0] + 10)
        ax.set_ylim(cm[1] - 10, cm[1] + 10)
        cm = np.mean(pos, axis=0)
        ax.set_xlim(cm[0] - 10, cm[0] + 10)
        ax.set_ylim(cm[1] - 10, cm[1] + 10)
        
        fig.canvas.draw()
        fig.canvas.flush_events()

plt.ioff()
plt.show()

# Rg^2 plot
plt.figure(figsize=(8, 4))
plt.plot(np.arange(n_steps) * dt, Rg2_list, color='purple', alpha=0.8)
plt.axhline(np.mean(Rg2_list[n_steps//2:]), color='black', linestyle='--', label="Media all'equilibrio")
plt.xlabel("Tempo")
plt.ylabel("$R_g^2$")
plt.title("Rilassamento e fluttuazioni termiche del Raggio di Girazione")
plt.legend()
plt.show()