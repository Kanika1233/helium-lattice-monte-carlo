<h1 align="center">2D Helium Lattice: Monte Carlo Simulation</h1>
<p align="center">Studying order to disorder in a 2D lattice with the Metropolis algorithm</p>

### About the project
A 10 × 10 lattice of 100 helium atoms (spacing 3.5 Å) is simulated at 295 K for 10⁶ Monte Carlo steps. Atoms interact through the Lennard-Jones 12-6 potential (ε = 87.864 J/mol, σ = 2.64 Å), and each trial move is accepted or rejected by the Metropolis criterion. Moves that would leave the box are not made (hard-wall boundaries).

### How it works
1. Pick a random atom.
2. Displace it by a random amount between -1 and 1 Å in x and y.
3. Calculate the change in potential energy, ΔE.
4. If ΔE < 0, accept the move. Otherwise accept it with probability exp(-ΔE / k<sub>B</sub>T).

### Languages and Tools
<p align="left">
<img alt="Python" width="40" height="40" src="https://cdn.jsdelivr.net/gh/devicons/devicon/icons/python/python-original.svg"/>
<img alt="NumPy" width="40" height="40" src="https://cdn.jsdelivr.net/gh/devicons/devicon/icons/numpy/numpy-original.svg"/>
<img alt="Matplotlib" width="40" height="40" src="https://cdn.jsdelivr.net/gh/devicons/devicon/icons/matplotlib/matplotlib-original.svg"/>
<img alt="VS Code" width="40" height="40" src="https://cdn.jsdelivr.net/gh/devicons/devicon/icons/vscode/vscode-original.svg"/>
</p>

### How to run
```bash
pip install -r requirements.txt
python Helium_lattice.py
```

The run writes the energy at each step to `Monte_Carlo.dat`. It can take a long time.

[Open in Google Colab](https://colab.research.google.com/drive/1OZRUB0qGGbMVKiOnoaJ_zVTHsYePPP22?usp=sharing)

### Results
|              Initial lattice                   |          Before (blue) and after (red)       |
| ![Initial lattice](images/initial_lattice.png) | ![Before and after](images/before_after.png) |

|           Energy distribution             |                Energy vs steps                 |
| ![Histogram](images/energy_histogram.png) | ![Energy vs steps](images/energy_vs_steps.png) |

### Observations
- The ordered lattice becomes disordered during the simulation.
- The energy fluctuates around an average value, with a roughly bell-shaped distribution.

### Limitations and future work
Only one temperature was studied, so this does not establish a full solid-to-liquid transition. Next steps: run several temperatures and calculate the radial distribution function g(r).

### Author
**Kanika**, M.Sc. Systems and Computational Biology, University of Hyderabad
