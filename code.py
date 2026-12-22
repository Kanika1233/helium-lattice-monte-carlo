import matplotlib.pyplot as plt
import math
import random
import numpy as np

N = 100 #Number of Atoms in the lattice
distance_between_atoms = 3.5 #distance between atoms in Angstroms
Temperature = 295 #Temperature in Kelvin
columns = 10 #Number of columns in the lattice
rows = 10 #Number of rows in the lattice

#Making a 2D lattice of Helium atoms
x = []
y = []

x_min = 0
x_max = (columns-1) * distance_between_atoms #to define boundaries for the lattice in x direction

y_min = 0
y_max = (rows-1) * distance_between_atoms #to define boundaries for the lattice in y direction

#Making a 2D lattice of Helium atoms
for i in range(columns):
    for j in range(rows):
        x.append(i * distance_between_atoms)
        y.append(j * distance_between_atoms)

initial_x = x.copy()
initial_y = y.copy()
plt.scatter(x, y)
plt.xlabel('X-axis (Angstroms)')
plt.ylabel('Y-axis (Angstroms)')
plt.title('Helium Lattice')
plt.show()

N_steps = 1000000 #Number of Monte Carlo steps
Kb = 1.38064852e-23 #Boltzmann constant in J/K
epsilon = 87.864 / 6.022e23 #Depth of the potential well in J/mol per atom - in Joules
sigma = 2.64 #Sigma (distance at which potential is zero) in Angstroms

#energy calculation using Lennard-Jones potential
def calculated_total_energies(energy_x, energy_y):
    total_energy = 0.0
    for i in range(N-1):
        for j in range(i+1, N):
            dx = energy_x[i] - energy_x[j]
            dy = energy_y[i] - energy_y[j]
            r = math.sqrt(dx**2 + dy**2) #Distance between two atoms (different pairs in lattice) r = root((x2 - x1)^2 + (y2 - y1)^2)

            # For example, each pair with i = 0 and j = 1, 2, 3, ..., N-1 will be calculated.
            #print("Distance between atom", i, "and atom", j, "is:", r, "Angstroms")

            if r == 0:
                energy = float("inf")
            else:
                energy = 4 * epsilon * ((sigma / r)**12 - (sigma / r)**6)
            total_energy += energy
    return total_energy

accepted_moves = 0
rejected_moves = 0
calculated_energy = calculated_total_energies(x, y) #before moving atoms
#print("Initial Energy of the system:", calculated_energy, "J")

with open("Monte_Carlo.dat", "w") as file:
    file.write("Step\tEnergy(J)\tMove_Status\n")
    file.write(f"0\t{calculated_energy:.8e}\tInitial\n")

    for steps in range(N_steps):
        atom = random.randrange(N) #Randomly selecting an atom to move

        old_x = x[atom]
        old_y = y[atom]
        old_energy = calculated_total_energies(x, y) #Calculating the energy before moving the atom
        dx = random.uniform(-1, 1) #Randomly selecting a displacement in x direction
        dy = random.uniform(-1, 1) #Randomly selecting a displacement in y direction
        #print("Random displacement in x direction:", dx, "Angstroms")
        #print("Random displacement in y direction:", dy, "Angstroms")

        x_new = old_x + dx
        y_new = old_y + dy
        #print("New position: ", "x:", x_new, "y:", y_new)

        if (x_min <= x_new <= x_max and
        y_min <= y_new <= y_max):

        # Temporarily move atom
            x[atom] = x_new
            y[atom] = y_new

            new_energy = calculated_total_energies(x, y) #Calculating the energy after moving the atom
            delta_E = new_energy - old_energy #Calculating the change in energy

            if delta_E < 0: #If the change in energy is negative, accept the move
                #print("Move accepted")
                accept = True
            else: #If the change in energy is positive, accept the move with a probability of exp(-delta_E/(Kb*Temperature))
                probability = math.exp(-delta_E / (Kb * Temperature))
                if random.random() < probability:
                    accept = True
                    #print("Move accepted")
                else:
                    accept = False
                    #print("Move rejected")
            if accept: #new energy is accepted, update the total energy and keep the new position
                calculated_energy += delta_E
                x[atom] = x_new
                y[atom] = y_new
                accepted_moves += 1
                status = "Accepted"
            else: #new energy is rejected, revert to the old position and keep the old energy
                x[atom] = old_x
                y[atom] = old_y
                rejected_moves += 1
                status = "Rejected"
            file.write(f"{steps + 1}\t{calculated_energy:.8e}\t{status}\n")

            if (steps + 1) % 1000000 == 0:
                print("Monte carlo simulation Completed")
                print("Total accepted moves:", accepted_moves)
                print("Total rejected moves:", rejected_moves)
                print("Total Energy after Monte Carlo simulation:", calculated_energy, "J")

file.close()

data = np.loadtxt("Monte_Carlo.dat", skiprows=2, usecols=(0,1))

#Making lattice for the initial and final positions of the atoms before and after Monte Carlo simulation
plt.scatter(initial_x, initial_y, color="blue", label="Initial positions")
plt.scatter(x, y, color="red", label="Final positions")
plt.xlabel("X-axis (Angstroms)")
plt.ylabel("Y-axis (Angstroms)")
plt.title("Helium Lattice Before and After Simulation")
plt.xlim(-2, 34)
plt.ylim(-2, 34)
plt.axis("equal")
plt.legend()
plt.show()

#Histogram of the energy values after Monte Carlo simulation (Frequency vs Energy)
plt.figure(figsize=(10, 6))
plt.hist(data[:, 1], bins=50, density=True, alpha=0.7, edgecolor='black')
plt.ylabel("Frequency", fontsize=12)
plt.xlabel("Energy (J)", fontsize=12)
plt.grid(alpha=0.3)
plt.tight_layout()
plt.title("Distribution of Energy Values", fontsize=14)
plt.show()

#Histogram of the No. of steps vs Energy values after Monte Carlo simulation
steps = data[:, 0]
energy = data[:, 1]
plt.figure(figsize=(10, 6))
plt.plot(steps, energy / 1e-20)
plt.xlabel("Monte Carlo Steps")
plt.ylabel("Total Potential Energy (10^-20 J)")
plt.title("Energy vs Monte Carlo Steps")
plt.grid(alpha=0.3)
plt.tight_layout()
plt.show()

#Making lattice for the final positions of the atoms after Monte Carlo simulation
plt.scatter(x, y, color="red", label="Final positions")
plt.xlabel("X-axis (Angstroms)")
plt.ylabel("Y-axis (Angstroms)")
plt.title("Helium Lattice Before and After Simulation")
plt.xlim(-2, 34)
plt.ylim(-2, 34)
plt.axis("equal")
plt.legend()
plt.show()
