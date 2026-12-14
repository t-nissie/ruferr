# Valley Lines on the Potential Energy Surface around the Centrosymmetric Cubic Structure of Ferroelectric Perovskite Oxides for Machine-Learning Interatomic Potentials
\def\bm#1{{\boldsymbol #1}}
## Introduction
While machine-learning interatomic potentials (MLIPs) are gaining popularity,
it is not immediately clear whether they are suitable for ferroelectric oxides like BaTiO$_3$.
Ideally, one would evaluate an MLIP by performing heating-up and cooling-down molecular dynamics (MD) simulations of
BaTiO3 to determine its three phase-transition temperatures and
temperature dependence of its lattice constants.
However, such MD simulations with a large supercell ($8\times8\times8$ unit cells with 2,560 atoms, for example)
are highly time-consuming, even when accelerated by GPUs.
In this work, we implement the
"valley line method"[1,2]
using the Atomic Simulation Environment ASE Python library[3].
This implementation can automatically visualize the potential energy surface (PES) around the centrosymmetric cubic structure
along three distinct directions ($[001]$, $[110]$, and $[111]$) of distortions of ferroelectric perovskite oxides,
enabling a quick preliminary assessment of an MLIP's applicability.

## Implementation
From the centrosymmetric cubic perovskite ABO$_3$,
let us define displacements $v_{\alpha}^{\tau}$
of atoms $\tau$ (=$A$, $B$, O$_{I}$, O$_{II}$, O$_{III}$)
in the Cartesian directions of $\alpha (=x,y,z)$.
To trace the valley lines on PES, we perform atomic-structural optimization on a
sphere of constant radius $u=|\bm{v}|$ over a range of $u$ as depicted in Fig:sphere.
Our implementation is available at https://github.com/t-nissie/ruferr/tree/main/valleyline/ ,
which inherits the BFGS class in ASE.
https://gitlab.com/ase/ase/-/tree/master/ase/optimize?ref_type=heads .

\Fig:sphere latex/largesphere.jpg
 Schematic illustration of
 the iterative optimization on a constant-$u$ sphere from the displacement vector
 $\bm{v}_i$ at the $i$-th iteration to
 $\bm{v}_{i+1}$ at the $(i+1)$-th iteration.
 $\bm{d}_{BFGS}$ is the step vector suggested by the original BFGS optimization method.
 Instead, we use $\bm{d}$, obtained by projecting $\bm{d}_{BFGS}$ onto the
 plane perpendicular to $\bm{v}_i$, to determine $\bm{v}_{i+1} = \bm{v}_i + \bm{d}$.
 $\bm{v}_{i+1}$ is then slightly rescaled to fit onto the sphere.
/Fig:sphere


## Usage
TBA.

## Calculated valleylines with MACE
Calculated valley lines for BaTiO$_3$ using the MACE-MP-0 MLIP[4] (2024-01-07-mace-128-L2_epoch-199.model)
without and with D3 van der Waals correction[5] as implemented in the
torch-dftd Python package
are plotted in the upper panels of Fig:four.
Normalized displacements for $[001]$ distortion that depends on $u$ are also plotted in the bottom panels.
Without the D3 correction, the double wells seem too deep to reproduce
the experimentally observed three structure phase transitions of BaTiO$_3$
because the MLIP is trained on PBE-type GGA first-principles calculations[2].
Meanwhile, with the D3 correction, the double wells become shallower,
which may improve the reproduction of the phase transitions of BaTiO$_3$ using PBE-based MLIPs.



\Fig:four latex/four.jpg
Calculated valley lines for BaTiO$_3$ using the MACE-MP-0 MLIP[4]
2024-01-07-mace-128-L2_epoch-199.model
without (left) and with (right) the D3 van der Waals correction[5] (upper panels).
Normalized atomic displacements for the $[001]$ distortion are also plotted as functions of $u$ (bottom panels).
/Fig:four

## References
 1. T. Hashimoto, T. Nishimatsu, H. Mizuseki, Y. Kawazoe, A. Sasaki and Y. Ikeda: Jpn. J. Appl. Phys. 43 (2004) 6785.
 2. T. Nishimatsu, M. Iwamoto, Y. Kawazoe and U. V. Waghmare: Phys. Rev. B 82 (2010) 134106.
 3. A. Hjorth Larsen et al.: Journal of Physics: Condensed Matter 29 (2017) 273002.
 4. X. Liu, K. Zeng, Z. Luo, Y. Wang, T. Zhao and Z. Xu: Journal of Applied Physics 139 (2026) 041101.
 5. S. Grimme, S. Ehrlich and L. Goerigk: Journal of Computational Chemistry 32 (2011) 1456.
