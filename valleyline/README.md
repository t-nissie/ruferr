# Valley Lines on the Potential Energy Surface around the Centrosymmetric Cubic Structure of Ferroelectric Perovskite Oxides for Machine-Learning Interatomic Potentials
## Introduction
While machine-learning interatomic potentials (MLIPs) are gaining popularity,
it is not immediately clear whether they are suitable for ferroelectric oxides like BaTiO$_3$.
Ideally, one would evaluate an MLIP by performing heating-up and cooling-down molecular dynamics (MD) simulations of
BaTiO$_3$ to determine its three phase-transition temperatures and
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
From the centrosymmetric cubic perovskite $AB\text{O}_3$,
let us define displacements $v_{\alpha}^{\tau}$
of atoms $\tau$ (=$A$, $B$, O$_\text{I}$, O$_\text{II}$, O$_\text{III}$)
in the Cartesian directions of $\alpha (=x,y,z)$.
To trace the valley lines on PES, we perform atomic-structural optimization on a
sphere of constant radius $u=|\boldsymbol{v}|$ over a range of $u$ as depicted in Fig.1.
Our implementation is available at https://github.com/t-nissie/ruferr/tree/main/valleyline/ ,
which inherits the BFGS class in ASE.
https://gitlab.com/ase/ase/-/tree/master/ase/optimize?ref_type=heads .

<figure>
  <img src="latex/largesphere.jpg" alt="Figure of a sphere and vector" width="300">
  <figcaption>
    <strong>Figure 1.</strong>  Schematic illustration of
    the iterative optimization on a constant-$u$ sphere from the displacement vector
    $\boldsymbol{v}_i$ at the $i$-th iteration to
    $\boldsymbol{v}_{i+1}$ at the $(i+1)$-th iteration.
    $\boldsymbol{d}_\text{BFGS}$ is the step vector suggested by the original BFGS optimization method.
    Instead, we use $\boldsymbol{d}$, obtained by projecting $\boldsymbol{d}_\text{BFGS}$ onto the
    plane perpendicular to $\boldsymbol{v}_i$, to determine $\boldsymbol{v}_{i+1} = \boldsymbol{v}_i + \boldsymbol{d}$.
    $\boldsymbol{v}_{i+1}$ is then slightly rescaled to fit onto the sphere.
  </figcaption>
</figure>


## Usage
TBA.

## Calculated valley lines with MACE MLIP
Calculated valley lines for BaTiO$_3$ using the MACE-MP-0 MLIP[4] (2024-01-07-mace-128-L2_epoch-199.model)
without and with D3 van der Waals correction[5] as implemented in the
torch-dftd Python package
are plotted in the upper panels of Fig.2.
Normalized displacements for $[001]$ distortion that depends on $u$ are also plotted in the bottom panels.
Without the D3 correction, the double wells seem too deep to reproduce
the experimentally observed three structure phase transitions of BaTiO$_3$
because the MLIP is trained on PBE-type GGA first-principles calculations[2].
Meanwhile, with the D3 correction, the double wells become shallower,
which may improve the reproduction of the phase transitions of BaTiO$_3$ using PBE-based MLIPs.


<figure>
  <img src="latex/four.jpg" alt="four panels of plots" width="800">
  <figcaption>
    <strong>Figure 2.</strong>
    Calculated valley lines for BaTiO$_3$ using the MACE-MP-0 MLIP[4]
    2024-01-07-mace-128-L2_epoch-199.model
    without (left) and with (right) the D3 van der Waals correction[5] (upper panels).
    Normalized atomic displacements for the $[001]$ distortion are also plotted as functions of $u$ (bottom panels).
  </figcaption>
</figure>

## References
 1. T. Hashimoto, T. Nishimatsu, H. Mizuseki, Y. Kawazoe, A. Sasaki and Y. Ikeda: Jpn. J. Appl. Phys. 43 (2004) 6785 https://doi.org/10.1143/JJAP.43.6785 .
 2. T. Nishimatsu, M. Iwamoto, Y. Kawazoe and U. V. Waghmare: Phys. Rev. B 82 (2010) 134106 https://doi.org/10.1103/PhysRevB.82.134106 .
 3. A. Hjorth Larsen et al.: Journal of Physics: Condensed Matter 29 (2017) 273002 https://doi.org/10.1088/1361-648x/aa680e .
 4. X. Liu, K. Zeng, Z. Luo, Y. Wang, T. Zhao and Z. Xu: Journal of Applied Physics 139 (2026) 041101 https://doi.org/10.1063/5.0299305 .
 5. S. Grimme, S. Ehrlich and L. Goerigk: Journal of Computational Chemistry 32 (2011) 1456 https://doi.org/10.1002/jcc.21759 .
