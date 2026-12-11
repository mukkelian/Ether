# Efficient Tool for THermodynamics Exploration via Relaxations (ETHER)


Monte Carlo (MC) simulations are powerful computational tools for investigating thermodynamic behavior and validating analytical approaches in complex physical systems. Here we present ETHER (Efficient Tool for THermodynamics Exploration via Relaxations), an open-source MC simulation package, developed for studying temperature-dependent magnetic properties in spin systems. ETHER enables large-scale MC simulations of various spin systems to analyze phase transitions, critical behavior, and complex magnetic structures. The package constructs spin-lattice networks from standard structural input files and supports exchange interaction definitions through user-specified neighbor lists. It also provides tools for easy visualization and post-processing of simulation outputs. Our code has been benchmarked thoroughly against results reported in the literature for common representative magnetic systems. This user-friendly code offers researchers a versatile platform for exploring thermodynamic properties of complex magnetic systems.

---

*Contacts:*<br>
msharma1@ph.iitr.ac.in <br>
mukelian92@gmail.com 

---

## Hamiltonian

$$
    H = \sum_{\langle i,j\rangle}\left(J_{xx}^{ij} S_{x}^{i} S_{x}^{j} + J_{yy}^{ij} S_{y}^{i} S_{y}^{j} + J_{zz}^{ij} S_{z}^{i} S_{z}^{j}\right) + \sum_{i}\left[D^{i}_{x} (S^{i}_{x})^2 + D^{i}_{y} (S^{i}_{y})^2 + D^{i}_{z} (S^{i}_{z})^2\right] - g\mu_B\sum_{i}\left[H_xS^{i}_{x}+H_yS^{i}_{y}+H_zS^{i}_{z}\right]
$$

Classical spin vector: $\vec S = (S_x, S_y, S_z)$

Exchange interaction: $J = (J_{xx}, J_{yy}, J_{zz})$; (Ferromagnetic if $J < 0$)

Magnetic field: $\vec H = (H_x, H_y, H_z)$

Single ion anisotropy vector: $\vec D = (D_x, D_y, D_z)$

g-factor: $g$

Bohr magneton: $\mu_B$

## Citation

If this repository helps your research or work, please consider citing our code.  
The citation information is available in [citation.bib](./citation.bib). 

## Overwiew of Input File Details ##

`in.ether` file contains the necessary input information based on which `ETHER` will build up the internal framework and initiate the MC simulation accordingly. Users can provide the following *Tags* for initiating the MC simulation:

| Tags     | Description | Default |
|----------|------------|---------|
| MODEL | Defines the choice of model considered during MC simulation. <br> *(Ising / XYZ)* | Ising |
| MCS | Monte Carlo steps per spins (MCS). <br> *[Total MCS (TMCS) steps for MC simulation, Total MCS steps for equilibration (TMCS_EQ) ]* | 5000 3000 |
| TEMP | Sets the temperature range. <br> *Note: Simulation will start from higher temperature.* <br> (T_start, T_end, T_interval) | 100 10 5 |
| SPIN | Spin values of each ion present in the `structure.vasp` file. <br> *Note: For non-magnetic ions, assign 0.0 and for magnetic ions provide in terms of half-integers e.g. for 1 electron system spin value is 0.5 <br> (_if in 'structure.vasp' you have three ions A, B, C and out of it only B is magnetic ion with spin moment 1.5 then provide SPIN = 0 1.5 0 in _in.ether__)<br>* |  |
| SPECIES | Symbol of species for which MC simulation is intended |  |
| SC | Size of supercell along x, y, z direction *(X, Y, Z)* | 2 2 2 |
| STG | Logic for staggered magnetization. If `.TRUE.` then `ETHER` requires the mandatory `staggered` file. <br> Type: logical | `.FALSE.` <br> $c_i = 1$ |
| BC | Boundary conditions (c: Closed, o: Open) along x, y, z direction *(X, Y, Z)* | c c c |
| REPEAT | Repeat MC simulations *m* times for better averaging results | 10 |
| ANGLE | Updates direction of spin vector. <br><br> If `.TRUE.`: <br> $S_x = \sqrt{1 - S_z^2}\,\cos\phi$ <br> $S_y = \sqrt{1 - S_z^2}\,\sin\phi$ <br> $-1 \le S_z \le +1$ <br> $\phi = \phi_{\mathrm{old}} + \phi'\delta$ ($0 \le \delta \le 1$) <br><br> Otherwise, spins follow George Marsaglia rule. | `.FALSE.` 5 |
| COA | Calculate observables at each defined MCS | 10 |
| ZEEMAN | Zeeman logic with external magnetic field <br> *(logic, $H_x$, $H_y$, $H_z$)* | `.FALSE.` 0 0 0 |
| G_FACTOR | g factor value | 2 |
| SIA | Single ion anisotropy <br> Type: logical | `.FALSE.` |
| PARA | Parameter logic with $J_{\mathrm{para}}$ (in meV) | `.FALSE.` 1.0 |
| OVRR | Over relaxation method applied after each ovrr_MCS steps <br> *(logic, over_para, ovrr_MCS)* | `.FALSE.` 0 0 |
| SEED | Seed for random number generation | 1992 |
| NBDFC | Neighbourhood finding criteria | $10^{-5}$ |
| NBDC | Neighbourhood capacity of an ion. <br> _NBDC_ defines the maximum numbers of neighbours around any magnetic ions| 20 |
| PT |  Parallel Tempering <br> (logic, exchange_interval) | `.FALSE.` 11 |
| SUSL | Staggered magnetisation calculation using sub-lattices <br> Type: logical | `.FALSE.` |
| Random_Algo | Choice of Random number generator algorithms. <br> (Random_Algo = mt19937/xoshiro256) | mt19937 |
| Scaled | Scaled the spins from classical ($S$) to qauntum level $\sqrt{S(S + 1)}$<br> Note: _Works only when MODEL parameter set ot 'xyz', i.e. 'MODEL = xyz'_<br> <br> _see:_ [arXiv:2602.16501](https://doi.org/10.48550/arXiv.2602.16501 "Click to Read") <br> Type: logical |`.FALSE.`|
| TB2J | Logic to allow ETHER to read TB2J (_see:_ [TB2J’s documentation!](https://tb2j.readthedocs.io/en/stable/index.html "Click to Read"))  output file 'exchange.out' (must be present in the working directory) to extract the interactios ($J_{\mathrm{iso}}$, $J^{\mathrm{ani}}$, DMI) for the ion pairs with bond length ≤ maxbond. <br><br> _Note: Currently Hamiltonian part containing J_iso, J_ani, and DMI are considered directly from TB2J documentation. ALong with these, one can also add Hamiltonian terms such as SIA and Zeemans terms by providing the details into the input files._ <br> <br>Note: For scaled case [scaled = .True.], the $J$ or other parameters are first unnormalised  <br> e.g. $J_{ij}$ (same for $D_{ij}$ or $J^{\mathrm{ani}}_{ij}$ or $J'_{ij}$) $\rightarrow$ $J_{ij}/(\lvert S_i\rvert\,\lvert S_j\rvert)$ = $J_{ij}$ (unnormalised) <br> and then again normalised by multiplying these with scaled spin pairs <br> e.g. $J_{ij}$ (unnormalised) $\rightarrow J_{ij}\sqrt{S_i(S_i + 1)}\sqrt{S_j(S_j + 1)}$ <br> _(User must provide the SPIN tag along with spin values)_ <br> (logic, maxbond) | `.FALSE.` 0 |
| Home | Restricting the extractions (_from TB2J output file: exchange.out_) of J and other interaction parameters for the ion pairs present only in the Home cell (R: [0, 0, 0])  <br> Type: logical | `.FALSE.` |
| WSS | Logic to write spin state files at each temperature. If .True. then _ether_ will start writing spin files and save into the _spins_ directory  <br> Type: logical | `.FALSE.` |
| AM | If `.TRUE.`, read the temperatures from `grid.out`, the output of the [Adaptive Mesh](utility/Adaptive_mesh/) tool. If `grid.out` is not found, the original uniform temperature list with the defined step is used instead. <br> If `.FALSE.`, the original uniform temperature list is always used. <br><br> **Adaptive Mesh** builds a non-uniform temperature grid from earlier data (e.g. Monte Carlo C<sub>v</sub> vs. T). Points are placed close together near peaks and steep regions, and far apart where the curve is flat. <br><br> Type: logical | `.FALSE.` |

## Monte Carlo with the TB2J Hamiltonian

_see:_ [TB2J’s documentation!](https://tb2j.readthedocs.io/en/stable/index.html "Click to Read")

Parameters $J_{ij}$, $J^{\mathrm{ani}}_{ij}$ and $\vec{D}_{ij}$ are taken directly from TB2J ('exchange.out', in meV), without any conversion. Spins are unit vectors, $\lvert\vec{S}_i\rvert = 1$.

TB2J Hamiltonian (sum over all ordered pairs, so each bond appears twice, as $(i,j)$ and $(j,i)$):

$$
E = -\sum_i K_i \left(\vec{S}_i \cdot \vec{e}_i\right)^2 - \sum_{i,j} \left[ J_{ij} \vec{S}_i \cdot \vec{S}_j + \vec{S}_i \mathbf{J}^{\mathrm{ani}}_{ij} \vec{S}_j + \vec{D}_{ij} \cdot \left( \vec{S}_i \times \vec{S}_j \right) \right]
$$

### 1. Site energy of spin at $i$ (for MC updates)

$$
E_i = -K_i \left(\vec{S}_i \cdot \vec{e}_i\right)^2 - \sum_{j} \left[ 2J_{ij} \vec{S}_i \cdot \vec{S}_j + 2 \vec{S}_i \mathbf{J}^{\mathrm{ani}}_{ij} \vec{S}_j + 2 \vec{D}_{ij} \cdot \left( \vec{S}_i \times \vec{S}_j \right) \right]
$$


- The sum over $j$ runs over all neighbours of $i$, including periodic images.
- The factor 2 appears because $\vec{S}_i$ enters both the $(i,j)$ and the $(j,i)$ terms. It applies equally to $J$, $J^{\mathrm{ani}}$ and $\vec{D}$, since $\vec{D}_{ji} = -\vec{D}_{ij}$ and $J^{\mathrm{ani}}$ is symmetric.
- The single-ion anisotropy $K_i$ (currently can be given from input file 'single\_ion\_anisotropy') has no factor 2.

### 2. Total energy

Sum over all ordered pairs (each bond appears twice, as $(i,j)$ and $(j,i)$):

$$
E_{\mathrm{tot}} = -\sum_i K_i \left(\vec{S}_i \cdot \vec{e}_i\right)^2 - \sum_i \sum_{j} \left[ J_{ij} \vec{S}_i \cdot \vec{S}_j + \vec{S}_i \mathbf{J}^{\mathrm{ani}}_{ij} \vec{S}_j + \vec{D}_{ij} \cdot \left( \vec{S}_i \times \vec{S}_j \right) \right]
$$

## Newly added tags

## Staggered magnetisation using sub-lattice [Tag: SUSL (logical)]

Each magnetic ion of the conventional cell defines a sublattice $\alpha$ ($p$ sublattices, $N_\alpha$ ions each). The order parameter $\boldsymbol\Phi$ combines all sublattice magnetisations without assuming a sign pattern, so it detects ferro-, ferri- and antiferromagnetic order alike. Here moments are kept in physical units (not normalised).

$$
\mathbf m_\alpha = \frac{1}{N_\alpha}\sum_{i\in\alpha}\mathbf S_i
$$

$$
\lvert\boldsymbol\Phi\rvert = \sqrt{\frac{1}{p}\sum_{\alpha=1}^{p}\lvert\mathbf m_\alpha\rvert^2},\qquad
\lvert\boldsymbol\Phi\rvert^2 = \frac{1}{p}\sum_{\alpha=1}^{p}\lvert\mathbf m_\alpha\rvert^2,\qquad
\lvert\boldsymbol\Phi\rvert^4 = \big(\lvert\boldsymbol\Phi\rvert^2\big)^2
$$

$$
U_L = 1 - \frac{\langle\lvert\boldsymbol\Phi\rvert^4\rangle}{3\,\langle\lvert\boldsymbol\Phi\rvert^2\rangle^2}
$$

## Newly added Utility

Other utility program can be found within [_Ether's utility folder_](utility/)
 
### Adaptive Mesh

**Location:** [Adaptive Mesh](utility/Adaptive_mesh/)\
**Purpose:** Generates adaptive mesh on top of old graph with-in fix user-defined points. 

A uniform temperature grid wastes many Monte Carlo runs in regions where the curve such as specific heat barely changes, while the region around the transition, where the interesting physics is, gets too few points. The [Adaptive Mesh](utility/Adaptive_mesh/)
tool solves this. It takes the result of a first (coarse) simulation, fits a smooth curve through it using the error bars, and places new temperature points close together where the curve changes quickly (near the peak) and far apart where it is flat. In the example below, the original run used 46 temperatures with a uniform step of 2 K. The adaptive grid needs only 20 temperatures, about 57% fewer simulations, yet it puts 7 points between 99 and 106 K, where the uniform grid had only 4. The same Monte Carlo simulation can therefore be run on fewer points, which saves computation time, while the finer spacing near the peak gives a clearer picture of the transition.
<p align="center">
  <img src="utility/Adaptive_mesh/fig_adapted.png" alt="Adaptive Mesh example" width="600">
  <br>
  <em>Figure 1. Specific heat from Monte Carlo on the original uniform grid (46 points, grey) and on the adaptive grid (20 points, blue). The adaptive points are concentrated near the peak and spread out in the flat regions.</em>
</p>

### Plot

**Location:** [`utility/Plot`](utility/Plot)\
**Purpose:** Make publication-ready figures from Ether results (or any column-based data file) without writing plotting scripts.\
**How to run:** Open `utility/Plot/Plot.html` in a web browser (Chrome or Edge recommended). No installation or internet connection is needed.

**Main features**
- Multi-panel figures with up to 26 graphs (e.g. 2×3), labelled (a)–(z) automatically.
- Reads `.dat`, `.txt`, `.csv` and similar files; you choose the X, Y and error-bar columns by number.
- Several curves per graph, each with its own line type, point type, line width, colour and legend name.
- Axis labels in plain text or LaTeX, with bold and italic options; font, tick and legend controls.
- Figure size in cm and font size in pt, so figures print at true journal size.
- Export as PNG, JPEG, PDF or SVG at any resolution.
- Session files save all settings and data, so a figure can be reopened and edited later.

See the [Plot README](utility/Plot/README.md) for step-by-step instructions.

<p align="center"><img src="utility/Plot/figure.png" alt="Example figure made with Plot" width="80%"></p>
