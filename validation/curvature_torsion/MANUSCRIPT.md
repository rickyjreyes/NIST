# Does the geometry of electron orbits set the recurrence frequency of atomic spectra? Derivation and prospective test of a curvature–torsion operator

> **Reading note, 25 December 2026.** Electron orbits as the curves of the operator are an assumption of this study. See [`RESEARCH_SCOPE.md`](../../RESEARCH_SCOPE.md).

*Draft. Authors, affiliations and acknowledgements to be added. Not submitted or deposited anywhere.*

## Abstract

A recent manuscript assigns to a closed curve with curvature κ and torsion τ the operator −∂²/∂s² + (2/3)(κ² + τ²), energies ħc√λ and a recurrence frequency k = 4πn/|ln(λ₂/λ₁)|. We ask whether this geometry, calculated for real atoms, sets the frequency k with which spectral lines recur in the logarithm of the photon energy. Curvature and torsion were derived from the electron current, the semiclassical orbit and the electron density of 4,278 atoms and ions, without a fitted constant, and compared with 590 line lists of the NIST database. Rules fixed in advance were then tested once on 420 lists that had never been opened and on new energy levels of 52 neutral atoms.

The operator does not give atomic energies. Its gap is 296 times too large for neutral atoms, grows with the wrong power of the charge, and splits the 2s and 2p levels of hydrogen by 425 eV. The ratio of two gaps is not the ratio of two lines, since a line carries a difference of energies. The predicted k agrees with the measured one as often as the prediction for another ion does. The gap puts the transition arrays of an ion in the right order more often than chance (72% of the pairs in 643 lists), but the plain size of the same orbit does better (91%) and Hartree-Fock theory better still (96%). In the test on unopened lists one endpoint of 16 passes, the comparison with chance. In neutral atoms, where the curvature of an orbit reflects how deep it dives into the core, the order is nearly as good as that of Hartree-Fock. One endpoint of four passes in the test on new levels, and three atoms carry most of the gain.

The recurrence of atomic spectra is the interference of transition arrays, whose energies follow from atomic structure. The curvature–torsion operator in this form does not explain it.

## 1. The question

The manuscript *Scale-Invariant Spectral Geometry of Curvature–Torsion Confinement* [1] derives an operator for a field that is locked to the frame of a closed curve,

```math
H_\gamma=-\frac{\partial^2}{\partial s^2}+\frac23\,(\kappa^2+\tau^2),\qquad E_{0,j}=\hbar c\sqrt{\lambda_j},\qquad k_n=\frac{4\pi n}{|\ln(\lambda_2/\lambda_1)|}, \qquad (1)
```

with arc length s, curvature κ, torsion τ and eigenvalues λ<sub>j</sub>. It says in its section 10 what is missing before a measured frequency can be compared with (1): the curve, the pair of modes, the map from eigenvalue to observed quantity, and the integer n have to be fixed independently of the data. For the atomic line lists of the NIST database [2] all four were open.

This paper fills the four gaps from atomic physics alone and then tests the result. It asks: does the geometry of an electron orbit, calculated without any line, give the energies of the lines and the frequency k with which they recur in ln E? And does it know anything that ordinary atomic theory does not?

Earlier work on the same lists [3, 4] is the yardstick. There is no frequency common to all atoms. The k of a list is the interference frequency of its transition arrays, the groups of lines between two electron configurations, and the Hartree-Fock method predicts it in part.

## 2. What is taken over from the manuscript

Write Φ = u(s) Q(s), where Q holds the three unit vectors T, N, B of the Frenet frame. The Frenet equations give ‖Q′‖² = 2(κ² + τ²), and so

```math
\tfrac13\|\partial_s\Phi\|^2=u_s^2+\tfrac23(\kappa^2+\tau^2)\,u^2 . \qquad (2)
```

That is where 2/3 comes from. We checked the three theorems we need, and they hold as stated:

* **Bounds.** min V ≤ λ₀ ≤ mean of V, with V = (2/3)(κ² + τ²).
* **Dilation.** A curve enlarged by a has eigenvalues λ/a². Every ratio of eigenvalues, and so every k, is unchanged.
* **No infinite ladder.** The eigenvalues of one compact loop approach 4π²j²/L². They cannot form a geometric progression, so a progression needs several curves.

All tables of the manuscript could be reproduced. For a circle of radius r, λ<sub>m</sub> = (m² + 2/3)/r².

## 3. Curvature and torsion of an electron in an atom

An electron has no curve. It has a wave function, and three objects made from it carry curvature: the lines of its probability current, the classical orbit that belongs to its quantum numbers, and its density. We use atomic units (ħ = m = e = 1, c = 137.036). The distance from the axis is ϖ = r sin θ. Proofs are in appendix A.

### 3.1 The lines of the current are circles

Take a stationary state in a central field with definite magnetic number m, spin included. Its current

```math
\mathbf j=\mathrm{Im}\,\psi^\dagger\nabla\psi+\tfrac12\nabla\times\psi^\dagger\boldsymbol\sigma\psi \qquad (3)
```

runs around the axis, in the Schrödinger, Pauli and Dirac theory alike. The lines are circles:

```math
\kappa=\frac1\varpi,\qquad \tau=0 . \qquad (4)
```

A real orbital has no convection current. Its spin current ½∇ρ × **s** is perpendicular to the spin direction **s**, so its lines are plane curves and τ is zero again. A closed shell has no current at all.

For the state m = l with spin up, the only one of a shell that is a single product state with spin-orbit coupling, the current is

```math
j_\varphi\;\propto\;\sin^{2l+1}\theta\;w(r),\qquad w=\frac{l\,R^2}{r}-R\,R' . \qquad (5)
```

On the circle the wave function is e<sup>imφ</sup>, a mode with winding number m. So H<sub>γ</sub> has the value (m² + 2/3)/ϖ² on it.

### 3.2 Averages, nodes and poles

The circles of one state have all radii, so κ² needs an average. There are two natural weights, and they do not agree.

**Weight ρ, the density.** With ⟨sin⁻²θ⟩ = (2l+1)/(2|m|),

```math
\langle\varpi^{-2}\rangle_\rho=\frac{2l+1}{2|m|}\,\langle r^{-2}\rangle\;=\;\frac{Z^2}{n^3|m|}\ \text{ in hydrogen}. \qquad (6)
```

For m = 0 the average diverges logarithmically at the axis. All s states and one state of every other shell have no density average of κ².

**Weight |j|, the current.** The current vanishes on the axis, and the average exists for every l:

```math
\langle\kappa^2\rangle_j=\frac{2l+2}{2l+1}\;\frac{\int|w|\,dr}{\int|w|\,r^2dr}. \qquad (7)
```

At a radial node of R the density vanishes. The current (5) runs backwards between a node and the next extremum of R, where the spin part −RR′ has the opposite sign. The circles there are ordinary circles, so a node adds no singular curvature. We weight with |j|. For circular states, l = n − 1, (7) gives 4Z²/[n²(2n−1)²], and for 1s it gives 4Z².

An s electron penetrates to the nucleus, and ∫|w| dr is mostly decided there; for 1s it equals R(0)²/2. The average then measures the core and not the size of the orbital. In heavy atoms (7) has to be used in its relativistic form, with the large and the small component of the wave function (appendix A.2).

### 3.3 One energy, many curvatures

All states of an l shell have the same energy in a central field. Their curvature differs. The convection current of a p state, whatever the superposition, is **a** × **r** with a fixed **a**: circles, with (2/3)⟨κ²⟩r² = 4/3. For d states the value is 8/9 for m = 2 and 8/3 for m = 1. A superposition has twisted lines on the sphere. For 300 random superpositions of d states, (2/3)⟨κ²⟩r² lies between 1.7 and 5.8 (5th and 95th percentile), and with the torsion included between 3.8 and 8.4. In half of them the torsion adds more than the curvature.

So the eigenvalue of H<sub>γ</sub> is not a function of the energy. One rule is needed to select a state. We take m = l with spin up, which is defined for every shell.

### 3.4 The classical orbit

The curve in the ordinary sense of the word is the orbit. In the field U(r) of the nucleus and the other electrons,

```math
\kappa=\frac{|\mathbf v\times\mathbf a|}{v^3}=\frac{L\,U'(r)}{r\,p^3},\qquad p^2=2(E-U),\qquad \tau=0 . \qquad (8)
```

The orbit that belongs to a level (n, l) follows from the quantum conditions of the semiclassical theory,

```math
L=l+\tfrac12,\qquad \frac1{2\pi}\oint p_r\,dr=n-l-\tfrac12 , \qquad (9)
```

which give hydrogen its exact energies. The orbit has several merits. It exists for all l. It is the same for every m. Its curvature is positive and finite everywhere; the radial nodes of ψ play no part and enter only as the number n − l − 1. In hydrogen it is a Kepler ellipse with

```math
a=\frac{n^2}{Z},\qquad e^2=1-\frac{(l+\frac12)^2}{n^2},\qquad \langle\kappa^2\rangle_t=\frac{8-8e^2+3e^4}{8a^2(1-e^2)^{3/2}} . \qquad (10)
```

The eigenvalue of H<sub>γ</sub> on this ellipse can be written √λ₀ = g(e)/a. The function g rises from √(2/3) = 0.816 for a circle to π/2 = 1.571 for a needle, on which the field sits in a box of length 2a. So **levels with the same energy get gaps that differ by a factor of up to 1.92** (figure 1). No other weight removes this. Circle and needle would agree for the weight π²/4 in place of 2/3, but between them the gap would still vary by 8%, and no polarization of the field gives a weight above 1.

![Shape and energy](figures/fig1_shape.png)
*Figure 1. Left: √λ₀·a on Kepler ellipses. All ellipses of one a have the same energy. Right: the levels of hydrogen, exact and from the geometric gap, both relative to n = 1.*

### 3.5 Density-weighted curvature

The crudest use of the density is one circle with the average curvature of the spheres on which the electron is found:

```math
\bar\kappa=\langle 1/r\rangle,\qquad \sqrt{\lambda}=\sqrt{2/3}\;\langle1/r\rangle . \qquad (11)
```

In hydrogen this is Z/n², and the gap is proportional to the binding energy Z²/2n² for all n and l. **All ratios of hydrogen lines come out exactly.** The reason is the virial theorem: Z⟨1/r⟩ is the potential energy of the electron, and the potential energy is twice the total energy. So (11) is not a new law. It is the Coulomb energy, divided by the nuclear charge. In an atom with several electrons the two part, because the charge that acts on the electron changes with the distance. The farther out the electron and the higher the charge of the ion, the better (11) still works.

### 3.6 Torsion

A central force keeps an orbit in its plane, so τ = 0. Spin-orbit coupling tilts the plane. To first order the torsion is (appendix A.4)

```math
\tau=\frac1L\,\frac{d}{dt}\big[\mathbf s\cdot(\mathbf G\times\hat{\mathbf L})\big],\qquad \mathbf G=\frac1{c^2}\Big[\mathbf v+\frac{\mathbf r\,\dot r}{2}\,\frac{d}{dr}\ln\frac{U'}{r}\Big],\qquad \langle\tau^2\rangle=\frac{\langle|\dot{\mathbf G}|^2\rangle}{4L^2}. \qquad (12)
```

For a circular orbit this is ⟨τ²⟩ = ξ²/v² with the spin-orbit constant ξ = U′/(2c²r). Integration of the equations of motion agrees with (12) to 0.02%. The torsion is tiny: τ²/κ² = 2.1 × 10⁻⁶ for 2p at Z = 10.

### 3.7 Spin and boundary conditions

The factor 2/3 belongs to a field that turns with the frame as a vector does. For a field of spin j that is locked to the frame it is j(j+1)/3: 2/3 for spin 1, **1/4 for spin ½**. A spinor also changes its sign after one turn of a plane loop, so its boundary condition is antiperiodic. The lowest value on a circle is then √(1/2)/r instead of √(2/3)/r. A spin that keeps its direction in space, as the electron spin does without spin-orbit coupling, gives no curvature term at all. A particle confined to a thin tube, without any locking, gets −κ²/4 [5].

![Orbits](figures/fig2_orbits.png)
*Figure 2. Orbits of three outer electrons of Pt VIII, coloured by curvature, and the operator along one radial period.*

An orbit closes after one round only in the Coulomb field. In other fields it is a rosette (figure 2). The lowest eigenvalue does not depend on this: the ground state has no zeros, so it repeats in every radial period, however many the loop has (appendix A.3). **The second eigenvalue does depend on it.** For e² = 3/4 the rule (1) with the two lowest modes gives k = 26.9 if the loop closes after one radial period, 59.1 after two and 121 after three.

## 4. From eigenvalues to photons

### 4.1 Rest energy or binding energy

The field equation of the manuscript belongs to E² = (Mc²)² + ħ²c²λ. This has two simple limits. With M = 0 the gap is ħc√λ. With M the mass of the electron it is ħ²λ/2m, a kinetic energy. We test both and call them *rest* and *electron*.

One sign needs care. The tighter orbit has the larger λ. If ħc√λ were the rest energy of the bound electron, the tightest state would be the heaviest, whereas the ground state of an atom is its lightest. The numbers can only make sense as binding energies: ħc√λ is what it costs to take the electron out. We use them in this way.

### 4.2 What the Schrödinger equation has in the place of 2/3

On the loops of section 3.1 the kinetic energy of a hydrogen state is ⟨p²⟩ = Z²/n². Written in the form of H<sub>γ</sub>, (m² + c)⟨ϖ⁻²⟩, this and (6) give

```math
c=m\,(n-m). \qquad (13)
```

The coefficient is a whole number and depends on the state: 1 for 2p, 2 for 3d, n − 1 for circular states. It is never 2/3. The motion along r and θ, which the loop does not contain, is not a constant times the curvature.

### 4.3 A photon carries a difference

A line has the energy E(up) − E(low). The rule (1) takes a ratio of gaps. The two agree only if the gaps themselves form a geometric progression, E<sub>j</sub> = E₀q<sup>j</sup>, because then all differences scale with q as well. Atomic levels do not. In hydrogen the first two gaps have the ratio 4, and the first two Lyman lines have the ratio 32/27.

For a list of lines, k is set by the interference of its arrays [4]. If array a holds N<sub>a</sub> lines with mean μ<sub>a</sub> and width s<sub>a</sub> in ln E,

```math
D(k)\;\propto\;\Big|\sum_a N_a\,e^{ik\mu_a-k^2s_a^2/2}\Big|^2\left(1-e^{-k^2q^2/2}\right)^2 , \qquad (14)
```

with q = 0.0863 from the background of the scan. For two arrays the maxima lie near 2πn/|ln(E₂/E₁)|. This is the form of (1), with energies of arrays in the place of gaps. So the geometry gets its fair chance here: **replace the energies in (14) by differences of geometric gaps**. An array a → b has

```math
E_{ab}=\hbar c\,\big|\sqrt{\lambda}\,(\text{orbital that loses the electron, configuration }a)-\sqrt{\lambda}\,(\text{orbital that gains it, configuration }b)\big| . \qquad (15)
```

### 4.4 Hydrogen

| | geometry, orbit, rest | geometry, density, rest | measured |
|---|---|---|---|
| binding energy 1s | 4,233 eV | 3,045 eV | 13.6 eV |
| split 2s–2p | 425 eV | 0 | 0.0000044 eV (Lamb shift) |
| Lyman β / Lyman α | 1.122 | 1.185 | 1.185 |
| k from two lines | 54.74 | 36.98 | 36.98 |

The absolute scale is wrong by a factor of 311. A field that is confined to the length r has an energy of order ħc/r. A bound electron has e²/r, which is smaller by the fine-structure constant α. For circular orbits the two agree only at Z = 2√(2/3)/α = 224. A length is all that the geometry has, and no length contains the strength of the force.

### 4.5 Rules for k

| Rule | What it uses | Values |
|---|---|---|
| R1 | two lowest modes of the outermost orbit | 13.7 for a circle; 17.2 for 2p, 26.9 for 1s, 78.2 for 2s in hydrogen; for all ions in `ions.csv` |
| R2 | lowest modes of two orbitals: the outermost one, and the lowest that a photon can reach | 4.00 for hydrogen |
| R3 | the two arrays with most lines, energies from (15) | needs the names of the configurations |
| R4 | the highest maximum of (14) with all energies from (15) | the same, with the number of lines per array |

R1 and R2 use nothing from a list. They exist for every ion. R3 and R4 use names and numbers of lines, but no position.

### 4.6 What scale covariance means here

By the dilation theorem, k does not depend on the size of an orbit. The same holds in atomic theory: multiply all energies by one factor, and k stays. So both theories expect ions of one isoelectronic sequence to have similar k as long as they are enlarged copies of each other, and both expect k to differ when the shape differs. This agreement is real. It is also the reason why the similarity of k along a sequence cannot decide between them.

### 4.7 How exact a theory of k must be

If a theory has the error δ in ln(E₂/E₁), the phase in (14) is wrong by kδ. For the measured k of 20 to 40, δ has to stay below about 0.03. This number decides the outcome of the paper. A theory may sort all levels in the right order and still know nothing about k.

## 5. Data and tests

**Lists.** All data are line lists of the NIST database [2] as they were downloaded for the earlier studies [3, 4].

| Set | Lists | Used here for | Arrays |
|---|---|---|---|
| survey, 200 lines and more | 255 | k by R1 and R2: 255. Arrays and curves: 199 whose configuration names cover at least half of the lines | 3,568 |
| later lists, 60 to 199 lines | 335 | k by R1 and R2: 325. Arrays and curves: 243 | 2,365 |
| unopened lists, 1 to 59 lines | 420 | the frozen test of section 7.1 only | 1,244 |
| energy levels of neutral atoms | 92 tables | the frozen test of section 7.2 only | 1,973 |

Iron II beyond 50,000 cm⁻¹ and the ions of 108 older frozen predictions stay closed.

**Atoms.** Orbitals come from a relativistic Hartree-Fock calculation for the average of a configuration [4]. Its input is the nuclear charge and the names of the shells. An electron moves in the field of the nucleus and of the other electrons, with their exchange as a local average. The energy of the outermost orbit agrees with the measured ionization energy within 1.9% (median of 4,278 ions from hydrogen to uranium). So the orbits are good orbits. What is on trial is the operator.

**Versions.** Four curves (orbit, current loops, circle of radius ⟨r⟩, circle of curvature ⟨1/r⟩), two modes (the lowest mode; the winding or the wave that the electron itself has), two maps to energy (*rest*, *electron*) and two ways to form the energy of an array (only the electron that jumps; all electrons) give 32 versions. One of them was named the **primary version** before any comparison: orbit, lowest mode, rest energy, jumping electron. All p-values of versions are corrected for their number with Holm's method. The curve with ⟨1/r⟩ was added after the first comparison (`PROTOCOL.md`, B5).

**Tests.** There is no fitted constant in any geometric energy. One unknown scale per ion drops out of every ratio.

| Test | Question | Measure | Chance level from |
|---|---|---|---|
| energies | are the arrays of an ion in the right order, with the right ratios? | share of pairs in the right order; error of ln(E₂/E₁); explained variance of ln E within ions, coefficients from other elements | energies exchanged between the arrays of an ion, the same exchange throughout an isoelectronic sequence |
| k | does a rule hit the measured k? | share of lists within 3% and 10% | predictions exchanged between ions, and between arrays |
| curve | does (14) with geometric energies follow the measured D(k)? | correlation over all k | the same |
| phase, amplitude, harmonics | is the wave where it should be? | correlation of the line density itself; rank correlations | the same |
| new information | does geometry improve Hartree-Fock? | gain in explained variance, held out | geometric energies exchanged |
| size | is it curvature, or just the size of the orbit? | the same tests for 1/a, the inverse semi-axis | signs flipped for whole sequences |
| absolute scale | are the energies right? | measured ionization energies of all ions | |
| sequences | does the ratio of two energies grow with the charge as measured? | slope along isoelectronic sequences | |
| links | does k follow a geometric property of the ion? | rank correlations, held-out power laws | permutations |
| assumptions | how far does k move when an assumption changes? | change of ln k | |

The size of the orbit is the important control. Curvature is an inverse length. Whatever is made from an orbit will sort atoms by size, and small orbits are strongly bound. A test of curvature has to beat 1/a.

**How the order is counted.** Used are arrays with at least three lines, at most the 25 largest of an ion; on the unopened lists one line is enough. A pair of arrays counts with the product of its two numbers of lines, so that the share refers to pairs of lines. Pairs closer than 5% in energy are left out. A prediction further than a factor of 12 from the median of its ion is set to that limit. The share is taken for every ion and then averaged over the ions. In the regressions an array counts with its number of lines and every ion once. For the new levels of section 7.2 every array counts once.

**Second calculation.** `check.py` repeats the main numbers without the code of these tests. Orbits from Newton's equations and the eigenvalue on a grid of arc length agree within 0.003% for nine levels of H, Na I and Pt VIII. The order of the arrays is the same in all four digits. For k it searches the full range up to 80: 7.7% of the lists are within 10%, 9.7% with the predictions for other lists. If every pair counts once and nothing is left out, the geometry, the size and Hartree-Fock put 0.746, 0.891 and 0.961 of the pairs in the right order on the earlier lists, and 0.703, 0.932 and 0.933 on the unopened ones. The conclusions do not depend on the weights.

## 6. Results on the lists analysed before

These lists had been analysed in the earlier studies. This section is development, not confirmation.

### 6.1 The size of the energies

![Absolute energies](figures/fig3_absolute.png)
*Figure 3. Measured ionization energy over the geometric gap of the outermost orbit, for 4,278 ions. If the operator gave energies, all points would lie on one horizontal line at 1.*

The gap ħc√λ₀ of the outermost orbit is 296 times too large for neutral atoms. One constant does not repair this, because the factor that is needed grows with the charge of the ion as (charge + 1)<sup>1.03</sup>. This is the strength of the force, (charge + 1)·α, which no length contains (section 4.4). The map *electron*, ħ²λ/2m, has the right order of magnitude for neutral atoms (factor 1.6) and misses by factors between 1.4 and 11 for 90% of the ions.

If the charge is put in by hand, E = (charge + 1)√λ₀/2, the energies are right within a factor of 0.93, with a typical error of 11%. The same recipe with the bare size of the orbit, (charge + 1)/2a, has the factor 1.001 and an error of 4.5%. So the curvature operator makes the agreement worse than the length alone.

### 6.2 Order and ratios of the array energies

In every ion we ask for the arrays: is the one with the higher energy also predicted higher? Guessing gives 0.50.

| Energy from | right order, 439 lists | p | typical error of ln(E₂/E₁) | explained variance of ln E |
|---|---|---|---|---|
| Hartree-Fock | 0.965 | 0.0005 | 0.054 | 0.92 |
| energy of the same orbits | 0.946 | 0.0005 | 0.083 | 0.87 |
| size of the same orbits, 1/a | 0.896 | 0.0005 | 0.281 | 0.78 |
| density curvature ⟨1/r⟩ | 0.874 | 0.0005 | 0.408 | 0.74 |
| circle of radius ⟨r⟩ | 0.830 | 0.0005 | 0.492 | 0.63 |
| **orbit, primary version** | **0.728** | 0.0005 | 0.541 | 0.49 |
| Slater's rules | 0.686 | 0.0005 | 0.372 | 0.34 |
| hydrogen formula | 0.627 | 0.0005 | 0.235 | 0.28 |
| current loops | 0.529 | 0.040 | 1.330 | 0.02 |

![Order of the arrays](figures/fig4_order.png)
*Figure 4. Share of array pairs in the right order, for all versions. The unopened lists belong to section 7.*

The primary version passes the first test: it orders the arrays far better than chance. It fails the second: the size of the same orbit does it better (difference 0.17, p = 0.0002 in favour of the size), and so does the energy of the same orbit. None of the 32 versions beats the size. The best ones are those built on ⟨1/r⟩.

The weight of κ² shows what goes wrong. The smaller the weight, the more the gap depends on the shape of the orbit, and the worse the order:

| Weight of κ² | 1/4 | 1/3 | 1/2 | **2/3** | 1 | size 1/a, no curvature |
|---|---|---|---|---|---|---|
| gap of a needle over gap of a circle, same energy | 3.14 | 2.72 | 2.22 | **1.92** | 1.57 | 1 |
| arrays in the right order | 0.588 | 0.605 | 0.655 | **0.728** | 0.895 | 0.896 |

The orbit is good. What the operator adds to its size is its shape, and the energy depends little on the shape, in hydrogen not at all.

### 6.3 The frequency k

![Measured and predicted k](figures/fig5_k.png)
*Figure 5. Predicted against measured k. The diagonal is agreement, the gray band 10%.*

| Rule | lists | within 3% | by chance | within 10% | by chance | p (10%) |
|---|---|---|---|---|---|---|
| R1, two modes of the outermost orbit | 580 | 1.4% | 2.4% | 5.9% | 8.0% | 0.99 |
| R2, two orbitals | 580 | 1.2% | 1.1% | 4.5% | 3.7% | 0.18 |
| R3, two arrays, geometric energies | 441 | 0.7% | 1.6% | 7.5% | 5.2% | 0.019 |
| **R4, all arrays, geometric energies** | 442 | 3.2% | 3.0% | **8.6%** | 10.1% | 0.88 |
| R4 with ⟨1/r⟩ | 442 | 11.1% | 3.1% | 19.5% | 9.9% | 0.0002 |
| R4 with the size of the orbit | 442 | 11.8% | 3.2% | 22.2% | 10.2% | 0.0002 |
| R4 with Hartree-Fock energies | 442 | 20.6% | 3.4% | 31.2% | 10.4% | 0.0002 |
| R4 with the measured mean energies | 442 | 25.8% | 3.2% | 36.2% | 10.0% | 0.0002 |

"By chance" means predictions exchanged between spectra. The last row is the ceiling of rule R4: even with the measured energies it hits only a third of the lists, because the highest of several similar peaks is easily missed.

The eigenvalues of the operator on the orbit (R1 to R4 in bold) hit k as often as the predictions for other ions do. Energies from ⟨1/r⟩ do better than chance, as well as the size of the orbit does and about half as well as Hartree-Fock. This success is confined to the later lists, most of which belong to highly charged ions (24% against 10%; survey: 14% against 10%). There an outer electron sees nearly a bare Coulomb field, and ⟨1/r⟩ is nearly its energy.

Figure 6 shows that the errors of the geometric k are somewhat smaller than chance when the error is large, a factor of 1.3 to 3. This is not due to the geometric energies. With energies exchanged inside each ion the rank correlation with the measured k is the same (0.11 against 0.15 in the survey, 0.18 against 0.18 in the later lists). It comes from the number and the widths of the arrays, which are taken from the list.

![Distribution of the errors](figures/fig12_errors.png)
*Figure 6. Distribution of the errors of k for four rules, against predictions exchanged between the ions.*

![All spectra by element](figures/fig13_elements.png)
*Figure 7. Predicted over measured k for every spectrum, by element. The numbers for each ion are in `spectra.csv`, for each element in `elements.csv`.*

### 6.4 Whole curves

A single frequency throws most of a curve away. Table: correlation of the whole measured curve D(k) with the one from (14).

| Energies from | survey | energies exchanged | p | later lists | energies exchanged | p |
|---|---|---|---|---|---|---|
| measured mean energies | 0.417 | 0.257 | 0.001 | 0.603 | 0.404 | 0.001 |
| Hartree-Fock | 0.309 | 0.228 | 0.001 | 0.507 | 0.353 | 0.001 |
| size of the orbit | 0.204 | 0.178 | 0.001 | 0.306 | 0.272 | 0.001 |
| density curvature ⟨1/r⟩ | 0.183 | 0.167 | 0.005 | 0.310 | 0.255 | 0.001 |
| **orbit, primary version** | **0.147** | 0.144 | 0.37 | **0.121** | 0.132 | 0.94 |
| orbit, wave, all electrons | 0.176 | 0.156 | 0.001 | 0.161 | 0.142 | 0.004 |

The column "energies exchanged" keeps the numbers and widths of the lines in each array and shuffles the energies. This is the part of the agreement that needs no theory of the energies. The primary version adds nothing to it. ⟨1/r⟩ adds about as much as the size of the orbit, and Hartree-Fock two to three times as much.

![Exchange of energies](figures/fig6_exchange.png)
*Figure 8. Agreement of whole curves with real and with exchanged energies. The unopened lists belong to section 7.*

![Examples](figures/fig9_examples.png)
*Figure 9. Whole curves of twelve lists: the four best matches of the geometry, four around the median, and the four worst.*

**Phase.** One unknown factor in all energies shifts a list along ln E. We therefore compared the density of lines itself with the predicted one, at the best shift per ion:

| Energies from | survey | other ions | energies exchanged | p | later lists | other ions | energies exchanged | p |
|---|---|---|---|---|---|---|---|---|
| measured mean energies | 0.427 | 0.207 | 0.320 | 0.010 | 0.568 | 0.275 | 0.452 | 0.010 |
| Hartree-Fock | 0.350 | 0.217 | 0.299 | 0.010 | 0.499 | 0.275 | 0.421 | 0.010 |
| size of the orbit | 0.275 | 0.214 | 0.262 | 0.010 | 0.386 | 0.275 | 0.368 | 0.010 |
| density curvature ⟨1/r⟩ | 0.264 | 0.214 | 0.255 | 0.010 | 0.389 | 0.273 | 0.360 | 0.010 |
| **orbit, primary version** | **0.242** | 0.213 | 0.244 | 0.86 | **0.277** | 0.255 | 0.276 | 0.31 |

A theory that also knows the scale predicts the phase of the wave outright. Hartree-Fock does: the mean cosine of its phase error is 0.24 on the survey and 0.65 on the later lists, and 0.64 and 0.81 for charges of 6 and more (1 is perfect, 0 is chance). The geometry has no usable scale (section 6.1), so it makes no prediction of the phase.

**Amplitude.** Rank correlation of the predicted with the measured amplitude at the measured k: geometry 0.58 and 0.42 (survey, later lists), Hartree-Fock 0.67 and 0.83, measured mean energies 0.78 and 0.85. Most of this comes from the number and the widths of the arrays, which are the same for all of them.

**Harmonics.** Is the curve high at 2k when the theory says so? Rank correlation at 2k: geometry 0.10 and −0.06 (p = 0.25 and 0.51), Hartree-Fock 0.37 and 0.47 (p < 0.0001 for both).

**Uncertainty.** For the survey the 68% interval of each measured k is known; its half-width is typically 0.8%. The predicted k lies inside it in 1.5% of the lists for the geometry (1.4% by chance), in 5.5% for Hartree-Fock (1.4%) and in 13.1% for the measured mean energies. A complete theory would reach 68%. None of them does; the interval describes the random error of the peak, not the choice of the peak.

![Accuracy](figures/fig7_accuracy.png)
*Figure 10. Typical error of ln(E₂/E₁) by charge of the ion, and the error at which k is lost (section 4.7).*

Figure 10 says why. The typical error of the geometry is 0.54, and 0.03 is needed. For highly charged ions Hartree-Fock comes near this limit, and there it predicts k. The geometry gets worse with the charge, not better.

### 6.5 Does the geometry add anything to atomic physics?

Explained variance of ln E within the ions, coefficients always taken from other elements:

| Known already | Added | before | after | p |
|---|---|---|---|---|
| Hartree-Fock | geometry, primary version | 0.9244 | 0.9244 | 0.42 |
| Hartree-Fock and size of the orbit | geometry, primary version | 0.9291 | 0.9295 | 0.003 (0.072 after correction for 32 versions) |
| size of the orbit | geometry, primary version | 0.7841 | 0.8355 | 0.001 (0.032) |
| Hartree-Fock | size of the orbit | 0.9244 | 0.9291 | 0.001 |

The primary version adds nothing to Hartree-Fock. Some of the other 31 versions do. The best one beside Hartree-Fock is ⟨1/r⟩ for all electrons (gain 0.0040, p = 0.032 after correction for 32 versions). Two conventional quantities add as much or more: the size of the orbit (0.0047) and its energy (0.0041). This is what an average of two estimates does.

One version adds something to all conventional estimates together: the primary curve, mode and map, summed over all electrons. The gain is 0.0011 of the variance (95% interval −0.0001 to 0.0024, p = 0.032 after correction). It gets its test in section 7.1.

For k itself we added the curve of the geometry to that of Hartree-Fock. The primary version changes the held-out prediction by −2.8 nats for all lists of the survey and +0.0 for the later lists, ⟨1/r⟩ by +2.3 and +4.1 (p = 0.002 each), the energy of the orbit by +1.1 and +3.3.

### 6.6 Neutral atoms

![By charge](figures/fig14_charge.png)
*Figure 11. Share of array pairs in the right order, by charge of the ion.*

The average over all lists hides a contrast. For the 57 neutral atoms the primary version puts 86% of the pairs in the right order. The size of the same orbit reaches 73%, its energy 82%, Hartree-Fock 89%. The advantage over the size is there in the survey (43 lists, p < 0.0001) and in the later lists (14 lists, p = 0.012) separately. For charge 1 it is small (84% against 78%), and from charge 2 on the geometry is far worse.

**Why.** Far from a neutral atom an electron sees one unit of charge. An orbit with small l dives through the core, where it sees much more. Such an electron is bound more tightly: s more than p, p more than d. The same orbit is bent sharply inside the core, and the operator gives it a larger gap. So for neutral atoms the curvature term puts s, p and d in the right order. In a highly charged ion the energy hardly depends on l, as in hydrogen. There the same term is an error.

**Is it new information?** Explained variance of ln E for neutral atoms, coefficients always from other elements:

| Known already | before | with the geometry | gain, 95% interval | p |
|---|---|---|---|---|
| Hartree-Fock | 0.853 | 0.881 | +0.0278, 0.0108 to 0.0547 | 0.001 |
| Hartree-Fock and size of the orbit | 0.878 | 0.892 | +0.0138, 0.0053 to 0.0265 | 0.001 |
| all five conventional estimates | 0.884 | 0.893 | +0.0091, 0.0029 to 0.0175 | 0.001 |
| the same, mean of the calculated lines, correlation, core polarization | 0.908 | 0.914 | +0.0053, 0.0022 to 0.0095 | 0.001 |
| the same and the type of the electron (s, p, d, f, 1/n²) | 0.914 | 0.917 | +0.0025, 0.0002 to 0.0055 | 0.001 |

Correlation and the polarization of the core are known effects that Hartree-Fock leaves out. We calculated both without a fitted constant (`corrections.py`: local density approximation [11]; Buckingham's polarizability [12] with the cut-off of Migdalek and Baylis [13]). Each of them improves Hartree-Fock as much as the geometry does (0.028, 0.031 and 0.028). The gain from the geometry shrinks with every piece of conventional physics that joins the base. It does not vanish. For ions of charge 1 there is no gain beside the conventional estimates (−0.0007, p = 0.92), and only a trace when the type of the electron joins them (+0.0012, p = 0.006).

The curves and the k of neutral atoms do not profit: k is within 10% for 5% of the neutral atoms of the survey, against 13% with exchanged energies, and the match of the curves is 0.087 against 0.081 (p = 0.32).

We singled this group out after a figure had shown it. It needed a test on new data: section 7.2.

### 6.7 What k depends on

![Sequences](figures/fig8_sequences.png)
*Figure 12. Growth of the ratio of two array energies with the charge, along isoelectronic sequences.*

**Charge.** Along an isoelectronic sequence the ratio of two array energies changes, and k with it. For 12,472 pairs of arrays in 41 sequences the slope d ln(E₂/E₁)/d ln(charge + 1) can be compared. Its correlation with the measured slope is 0.93 for Hartree-Fock, 0.90 for the size, 0.72 for the density curvature and 0.56 for the primary version. Take an array whose electron changes its principal quantum number and one whose electron does not. Their ratio grows with a median slope of 0.65. Hartree-Fock gives 0.69, the primary version 0.31.

This is the reason for the change of k from ion to ion: the energy between shells grows like (charge)², the energy within a shell like the charge. A geometry that is only enlarged or reduced keeps all ratios. The curves here do change their shape, but the change is too small by half.

**Other properties.** 69 rank correlations were tested: k, amplitude and phase against curvature (four forms), torsion, density, size and shape of the orbit, eigenvalue, ratio of the first two eigenvalues, nuclear charge, screening, ionization energy, spin-orbit constant, L, J, l and the number of arrays (`results/links.csv`). k follows the number of arrays (ρ = 0.38), the nuclear charge (−0.24) and the number of electrons (−0.23), all weakly. Of the geometric properties one passes the correction for 69 tests: the number of turns that the orbit makes per radial period (ρ = −0.21, corrected p = 0.04). With the number of lines and the length of the list held fixed, nothing geometric is left; only the number of arrays is (ρ = 0.29, corrected p = 0.005). A power law k = k₀xᵖ in the number of electrons improves the prediction for other elements by 14 nats over all lists, the best geometric property by 8. Curvature in its four forms (|ρ| up to 0.08), torsion (ρ = −0.13, p = 0.05 before correction) and the density of confinement (ρ = 0.04) do not set k. Seven geometric properties go with the amplitude (|ρ| up to 0.35), about as closely as the number of electrons does (0.37), and none of these links survives the same control. The phase follows nothing.

### 6.8 How much hangs on the assumptions

![Assumptions](figures/fig10_assumptions.png)
*Figure 13. Typical change of the predicted k when one assumption is changed.*

The weight of κ² is 2/3 for a vector field, 1/4 for a spinor, between 0 and 1 for a polarized field. Changing it moves k by 7% to 23% for two orbitals and by 43% to 125% for two arrays. The torsion moves it by less than 0.1%. The treatment of exchange, the relativistic correction and the source of the energy move it by a few percent to 12%.

If one may choose among all rules, versions and n = 1 to 5, there are 400 predictions for every list. The best of them is within 3% of the measured k in 99% of the lists. With the predictions of another ion it is 97%. **Whoever may choose freely will always find agreement.** This is why all choices were made beforehand.

## 7. Two frozen tests

### 7.1 Line lists that nobody had opened

**Data.** NIST has lists with fewer than 60 lines for several hundred ions. None of them had been opened in this project. We took all lists of 1 to 59 lines except separate isotopes, ions without a known ground state, elements and ions of which this repository already held lines, the ions of 108 older frozen predictions, and Re II (section 7.3): 420 lists with 9,056 lines. 211 of them could be predicted. The other 209 have no names of configurations, names for less than half of the lines, or a single array. 204 lists with 1,244 arrays enter the test of the energies, and 87 lists that are long and wide enough for a scan enter the tests of k and of the curves.

**Procedure.** The rule, all constants and the hash of every program were committed and pushed. Then the lists were downloaded. A program read the names of the configurations and the number of lines in each array, but no position, and wrote the predictions, which were committed and pushed. Only then were the positions read, and the endpoints were evaluated once.

There are 16 endpoints: six for the primary version, eight for the versions that had done best on the earlier lists, two for the rules R1 and R2. All p-values are corrected for 16 tests. Constants enter only where two predictions are combined; they come from the earlier lists.

| | Claim | result | to beat | p | corrected p | passed |
|---|---|---|---|---|---|---|
| E1 | geometry orders the arrays better than chance | 0.714 | 0.501 | 0.0005 | 0.008 | **yes** |
| E2 | ... better than the size of the same orbit | 0.714 | 0.941 | 1.00 | 1.00 | **no** |
| E3 | geometry improves Hartree-Fock | 0.8210 | 0.8228 | 0.50 | 1.00 | **no** |
| E4 | geometry improves Hartree-Fock with the size | 0.8212 | 0.8244 | 0.50 | 1.00 | **no** |
| E5 | curve of the geometry matches better than with exchanged energies | 0.117 | 0.098 | 0.019 | 0.28 | **no** |
| E6 | k of the geometry (R4) within 10% more often than with exchanged energies | 0.149 | 0.130 | 0.23 | 1.00 | **no** |
| E7 | best version orders the arrays better than the size | 0.909 | 0.941 | 0.97 | 1.00 | **no** |
| E8 | best version improves Hartree-Fock | 0.8148 | 0.8228 | 1.00 | 1.00 | **no** |
| E9 | best version improves Hartree-Fock with the size, and all five conventional estimates (larger p) | 0.8215 | 0.8244 | 0.50 | 1.00 | **no** |
| E10 | best version improves the prediction of k by Hartree-Fock (log gain per list) | +0.352 | +0.436 | 0.95 | 1.00 | **no** |
| E11 | curve of the best version (⟨1/r⟩) matches better than with exchanged energies | 0.127 | 0.130 | 0.60 | 1.00 | **no** |
| E12 | k of the best version (⟨1/r⟩) within 10% more often than with exchanged energies | 0.115 | 0.113 | 0.55 | 1.00 | **no** |
| E13 | curve of the best version (⟨1/r⟩) matches better than the curve of the size | 0.127 | 0.141 | 0.71 | 1.00 | **no** |
| E14 | curve of the wave on the orbit, all electrons, matches better than with exchanged energies | 0.106 | 0.108 | 0.59 | 1.00 | **no** |
| E15 | k from two modes of one orbit (R1) within 10% more often than for exchanged ions | 0.057 | 0.065 | 0.69 | 1.00 | **no** |
| E16 | k from two orbitals (R2) within 10% more often than for exchanged ions | 0.034 | 0.056 | 0.90 | 1.00 | **no** |
| C1 | control: Hartree-Fock orders the arrays better than the size | 0.945 | 0.941 | 0.36 | | no |
| C2 | control: curve of Hartree-Fock matches better than with exchanged energies | 0.373 | 0.257 | 0.0005 | | yes |
| C3 | control: k of Hartree-Fock within 10% more often than with exchanged energies | 0.391 | 0.271 | 0.0005 | | yes |
| C4 | control: curve of the measured mean energies matches better than with exchanged energies | 0.443 | 0.281 | 0.0005 | | yes |
| C5 | control: curve of the size matches better than with exchanged energies | 0.141 | 0.144 | 0.63 | | no |
| C6 | control: size improves Hartree-Fock | 0.8244 | 0.8228 | 0.49 | | no |
| C7 | control: geometry improves the size | 0.7597 | 0.7744 | 0.50 | | no |
| C8 | control: Hartree-Fock predicts k better than the k of other lists do (log gain per list) | +0.436 | +0.000 | 0.008 | | yes |

![Frozen test](figures/fig11_frozen.png)
*Figure 14. The frozen test on unopened lists.*

**One endpoint of 16 passes, E1.** The geometric gap puts 71% of the pairs of arrays in the right order, as on the earlier lists (73%). By the reading fixed before the test this means: the gap follows the binding energy, as every length of an orbit does. The size of the same orbit reaches 94% (E2).

**k is not predicted.** It is within 10% for 6% of the lists with two modes of one orbit (exchanged ions: 7%), for 3% with two orbitals (6%), and for 15% with geometric energies of the arrays (exchanged energies: 13%).

**The leads from the earlier lists did not repeat.** Curves and k from ⟨1/r⟩ are at the level of chance now (E11, E12). The small gains beside Hartree-Fock (E8, E9, E10) have turned into small losses. The curve of the primary version comes closest (E5, p = 0.019 before correction, 0.28 after); on the earlier lists it was at chance.

**What the test could see.** On the same 87 lists Hartree-Fock passes with its curve (0.37 against 0.26) and its k (39% within 10% against 27%). So these lists do recognize a theory of that quality. Weaker effects they do not show: the curve of the size (C5) passed on the earlier lists and fails here, and C1, C6 and C7 fail as well. A calculation made before the evaluation (`power.py`) says that gains as small as the earlier ones would give p < 0.05 for E3, E4, E8 and E9 in only 6 to 22% of the cases. The failure of these four endpoints says little. The failure of those on order, curves and k says more.

By charge (after the fact, figure 11) the geometry gives 39% for charges 4 to 8 (21 lists), which is worse than guessing, and 75% from charge 9 on (178 lists).

### 7.2 Energy levels of neutral atoms

**Data.** Section 6.6 rests on 57 neutral atoms, and the unopened lists contain only four. NIST also publishes tables of energy levels. We took them for all neutral atoms and formed the energies of transition arrays from the means of the measured levels. Counted are only arrays of which at least one configuration occurs in **no** line list used so far. 52 atoms have such arrays, 1,973 in all. The protocol (part C), the four endpoints and all constants, fitted to the 57 atoms, were committed before the download, the predictions before any energy was read.

| | Claim | result | to beat | p | corrected p | passed |
|---|---|---|---|---|---|---|
| N1 | geometry orders the arrays better than the size of the same orbit | 0.897 | 0.838 | 0.025 | 0.075 | **no** |
| N2 | geometry improves Hartree-Fock with the size | 0.9230 | 0.9230 | 0.51 | 0.51 | **no** |
| N3 | geometry improves everything conventional, with correlation and core polarization | 0.9330 | 0.9261 | 0.065 | 0.13 | **no** |
| N4 | geometry improves the same with the type of the electron | 0.9305 | 0.9224 | 0.002 | 0.009 | **yes** |
| NC1 | control: Hartree-Fock orders the arrays better than the size | 0.928 | 0.838 | 0.0003 | | yes |
| NC2 | control: geometry orders the arrays better than chance | 0.897 | 0.500 | 0.0005 | | yes |
| NC3 | control: size improves Hartree-Fock | 0.9230 | 0.9123 | 0.075 | | no |
| NC4 | control: the other conventional estimates improve Hartree-Fock with the size | 0.9261 | 0.9230 | 0.30 | | no |

![Neutral atoms, new levels](figures/fig15_levels.png)
*Figure 15. The test on energy levels. Left: order of the arrays in each atom. Right: share of each atom in the gain of N4.*

One endpoint of four passes. The protocol asked for N3 and N4 together as a sign of new information, and N3 misses the mark (p = 0.065, 0.13 after correction). The numbers show the direction seen before, but smaller. The order of the arrays is better than with the size on average (0.90 against 0.84), by less than before (0.86 against 0.73), and the average is made by atoms with few arrays (figure 15). In the 42 atoms with seven arrays or more the size does slightly better (0.93 against 0.91). On top of Hartree-Fock and the size the gain is gone (−0.0001, before +0.0138). Two controls fail as well (NC3, NC4): not even the known conventional improvements show clearly on these levels. The test sees large effects only.

**After the fact** we asked where the gain of N4 comes from. Three of 52 atoms carry most of it: cobalt, platinum and nickel. Without them the gain of N3 is 0.0001 instead of 0.0069, and that of N4 0.0026 instead of 0.0080 (p = 0.016). In these atoms a d electron moves to another shell. Hartree-Fock misjudges such jumps: for 3d⁹ → 3d⁸4p in cobalt it even gives the wrong sign, −1.3 eV instead of 1.6 eV. This weakness is known, and correlation between the d electrons is the reason [14]. The local estimate of correlation used here removes only a fifth of the error.

So a small lead remains for neutral atoms, and it is not established. It would have to be tested against a theory with correlated d electrons (configuration interaction or coupled clusters), not against Hartree-Fock.

### 7.3 What went wrong on the way

The rule for the unopened lists was frozen three times. After the first freeze we found an error in the formula of the current loops and stopped the download after five lists. After the second freeze a figure of the earlier lists showed the good result for neutral atoms; we stopped the download after 51 lists in order to add part C. Both times the downloaded lists were deleted unopened. During the search for a download fault, nine wavelengths of Re II appeared on the screen; this list was removed from the test. No endpoint uses the loops or Re II. `PROTOCOL.md`, section B5, has the details.

## 8. Where the derivation succeeds, fails, or stays open

| Step | Status | Reason |
|---|---|---|
| Operator from the locked field, bounds, dilation, no infinite ladder | **succeeds** | algebra checked, section 2 |
| Curvature and torsion from an atom | **succeeds** | current, orbit and density give definite values, sections 3.1 to 3.6 |
| Nodes and closed shells | **succeeds** | nodes add no curvature; closed shells have no current, but their electrons have orbits |
| Which curve belongs to an electron | **open** | current loops, orbit and density circle give gaps that differ by large factors |
| One curvature for each level | **open** | states of one energy have different curvatures, section 3.3 |
| Weight 2/3 | **open** | it needs a vector field locked to the frame. A locked spinor has 1/4, a free spin has 0 |
| Second eigenvalue of one orbit | **open** | depends on how the rosette is closed, section 3.7 |
| k from the ratio of two gaps | **fails** | a line carries a difference of energies, section 4.3 |
| Size of the energies | **fails** | 296 times too large, and one power of the charge is missing |
| Degeneracy of hydrogen | **fails** | 2s and 2p are split by 425 eV. Only ⟨1/r⟩ keeps it, because it is the Coulomb energy |
| Weight against the Schrödinger equation | **fails** | m(n − m) is needed, never 2/3 |
| Order of the arrays in an ion | **better than chance, worse than the plain size** | sections 6.2 and 7.1 |
| Order of the arrays in neutral atoms | **nearly as good as Hartree-Fock** | the curvature shows how deep an orbit dives into the core, section 6.6 |
| k of the lists | **fails** | no better than chance, sections 6.3 and 7.1. ⟨1/r⟩ did better than chance on one of two earlier sets and not in the frozen test |
| Whole curves, phase, harmonics | **fails** | no better than with exchanged energies, sections 6.4 and 7.1 |
| New information beyond atomic theory | **none for ions, not established for neutral atoms** | sections 6.5, 6.6 and 7 |
| Scale covariance | **holds, but does not decide** | atomic theory has it as well, section 4.6 |

## 9. Discussion

**Can the recurrence of atomic spectra be derived from the geometry of the electron orbits?** Not with the operator (1). The derivation can be carried through, without a fitted constant and without a choice of integers. It leads to definite numbers, and they are wrong.

**Why it fails is instructive.** A curve provides lengths. An atomic energy is the strength of a force divided by a length, and the length is the long axis: the total energy of an ellipse does not depend on its shape. Curvature depends on the shape. So the operator splits levels that nature keeps together, and it does so by amounts that are more than ten times larger than the accuracy that k requires. The one version that respects the degeneracy, ⟨1/r⟩, does so because it is the Coulomb potential.

**What the partial success means.** The geometric gap follows the energies roughly, because every length of an orbit does. This is why the order of the arrays comes out better than by guessing. The size of the orbit alone does it better, and the energy of the same orbit better still. For ions the success belongs to the orbit and not to its curvature.

In neutral atoms the curvature term has a merit of its own. It measures how deep an orbit dives into the core, and this is what separates s, p and d levels there. Atomic physics describes the same effect by quantum defects, with energies of the right size. Whether the geometry also knows something that conventional theory does not know is open: the gain beside all conventional estimates was clear on the earlier lists, smaller on new levels, and it rests on three atoms in which Hartree-Fock theory is known to fail.

**What would have to change.** A theory of this kind that is meant to work for atoms needs (i) a derivation of the coupling to the nucleus, so that a strength enters beside the length; (ii) a functional of the curve that depends on the long axis only; (iii) a rule that selects one curve per level, or an average that is the same for all states of a level; and (iv) for electrons a weight that follows from spin ½. Point (ii) is strict: any function of curvature that varies along Kepler ellipses of equal energy will fail in hydrogen, whatever the weight.

**What sets k.** The variation of k over elements, charges and configurations is the variation of the energy ratios of transition arrays. Along an isoelectronic sequence the energies between shells grow faster than those within a shell. Hartree-Fock theory describes this, and its errors explain where it fails. There is no universal k, and we found no sign of a second mechanism.

## 10. Limits

* The orbits are semiclassical. They reproduce the measured ionization energies within 1.9% (median), but they are a model of the electron, not the electron.
* Exchange is treated as a local average. Changing it moves the predicted k by a few percent, far less than its error.
* The lists analysed before are not independent evidence. Only section 7 is.
* The unopened lists are short, and 178 of 204 belong to ions of charge 9 or more. They can show large effects only (section 7.1). For neutral and singly charged atoms section 7.2 is the better test, and it too sees large effects only.
* The conventional side is Hartree-Fock theory with simple estimates of correlation and polarization. Where the geometry seems to add something, in neutral atoms, a better conventional theory should be the next opponent.
* The names and numbers of lines of the arrays are taken from the lists. R1 and R2 do without them.
* Many lists of highly charged ions contain wavelengths that were calculated from measured levels. With observed wavelengths only, the order of the arrays comes out the same (0.70 for the geometry, 0.86 for the size, 0.95 for Hartree-Fock, 351 lists).
* The verdict concerns the operator (1) with the curves, modes and maps of section 3 and 4. It does not concern other uses of the operator outside atoms.

## 11. Data and code

Everything is in `validation/curvature_torsion` of the repository `rickyjreyes/NIST`: code, protocol, table of all arrays (`arrays.csv.gz`), all ions (`ions.csv`), all spectra (`spectra.csv`), elements (`elements.csv`), frozen rules and predictions with hashes (`unused/` and `levels/`), results and figures. `REPORT.md` gives the order of the commands. Tests: `tests/test_curvature_torsion.py`.

## Appendix A. Derivations

### A.1 The current

Let ψ = R(r) Θ(θ) e<sup>imφ</sup>χ with real R and Θ and spin up along the axis. The convection part of (3) is m|ψ|²/ϖ along φ. The spin part is ½∇×(ρ**ẑ**) = −½ ∂ρ/∂ϖ along φ. Both are azimuthal. For m = l, |Θ|² ∝ sin<sup>2l</sup>θ, and with ∂/∂ϖ = sin θ ∂<sub>r</sub> + (cos θ/r) ∂<sub>θ</sub>

```math
j_\varphi\propto\sin^{2l}\theta\Big[\frac{lR^2}{r\sin\theta}-\sin\theta\,RR'-\frac{l\cos^2\theta}{r\sin\theta}R^2\Big]=\sin^{2l+1}\theta\Big[\frac{lR^2}{r}-RR'\Big] ,
```

which is (5). In the Dirac theory write the small component as **σ·p** φ/2c. The current is ψ<sub>L</sub>†**σ**(**σ·p**)φ/2 plus its conjugate, and the same steps lead to

```math
j_\varphi\propto\sin^{2l+1}\theta\;R_L\Big[\frac{l R_\phi}{r}-R_\phi'\Big] , \qquad (A1)
```

with the radial functions R<sub>L</sub> of the large component and R<sub>φ</sub> of φ. Without relativity both are R.

### A.2 Averages

With dV = r² sin θ dr dθ dφ, the angular part of ⟨κ²⟩<sub>j</sub> is ∫sin<sup>2l</sup>θ dθ / ∫sin<sup>2l+2</sup>θ dθ = (2l+2)/(2l+1), and the radial part is ∫|w| dr / ∫|w| r² dr. That is (7). For a circular state R = r<sup>n−1</sup>e<sup>−Zr/n</sup>, so w = (Z/n)R² and the radial part is ⟨r⁻²⟩ = 2Z²/[n³(2n−1)].

For the 1s state of a point nucleus the Dirac functions are proportional to r<sup>γ−1</sup>e<sup>−Zr</sup> with γ² = 1 − Z²/c², and (A1) gives

```math
\langle\kappa^2\rangle_j(1s)=\frac{4Z^2}{\gamma\,(2\gamma-1)} . \qquad (A2)
```

The Hartree-Fock program stores orbitals of the exact two-component theory. They are normalized without the small component and differ from R<sub>L</sub> and R<sub>φ</sub> within a distance 1/c of the nucleus. The program goes back to R<sub>L</sub> and R<sub>φ</sub> before it uses (A1). It then agrees with (A2) to 0.1% at Z = 10 and 0.6% at Z = 30, where the finite size of its nucleus begins to matter. A first version of the program used the stored orbitals directly. Its values for s electrons were too large, by 1% in hydrogen and by a factor of 3 in heavy atoms. The error was found and removed before the unopened lists were read (`PROTOCOL.md`, B5).

The density average of m ≠ 0 uses ∫(P<sub>l</sub><sup>m</sup>)²(1−x²)⁻¹dx = (l+m)!/[m(l−m)!], which gives ⟨sin⁻²θ⟩ = (2l+1)/(2m) and with ⟨r⁻²⟩ = Z²/[n³(l+½)] equation (6).

**States of a p shell.** ψ = (**a** + i**b**)·**r** f(r) has the convection current f²(**a**×**b**)×**r**. These are circles around **a**×**b**, with |j| ∝ sin θ. So ⟨sin⁻²θ⟩<sub>j</sub> = 2 and (2/3)⟨κ²⟩r² = 4/3.

**States of a d shell.** All states of a shell have the same radial function, so the current has no radial part and its lines stay on spheres. A curve on the unit sphere with geodesic curvature κ<sub>g</sub> has κ² = 1 + κ<sub>g</sub>² and τ = κ<sub>g</sub>′/(1 + κ<sub>g</sub>²). Both averages over the current are finite. Near a vortex |j| ∝ d and κ ~ 1/d, with d the distance. Near a saddle point the torsion is large, about 1/d, but only in strips whose width is about d².

### A.3 The ground state does not depend on closure

The potential V(s) of an orbit repeats with the radial period ℓ. Let the loop close after N periods. The lowest eigenfunction of H<sub>γ</sub> on the loop of length Nℓ is unique and has no zero. Shifted by ℓ it is again a lowest eigenfunction, so it is a multiple of itself. The factor is positive, and its N-th power is 1. So it is 1, the function has the period ℓ, and λ₀ is the lowest eigenvalue on one period. The second eigenvalue belongs to the Bloch phase 2π/N as soon as N > 1 and approaches λ₀ for large N. The rule k = 4π/ln(λ₁/λ₀) then goes to infinity.

By symmetry V is even about both turning points, and half a period with Neumann conditions is enough for λ₀. We solve on 480 points per half period, spaced evenly in an angle that is regular at the turning points.

### A.4 Torsion from spin-orbit coupling

Take h = p²/2 + U(r) + ξ(r) **L·s** with ξ = U′/(2c²r) and s fixed; its precession is of higher order. Hamilton's equations give, to first order in ξ,

```math
\ddot{\mathbf r}=-U'\hat{\mathbf r}-\xi'(\mathbf L\cdot\mathbf s)\,\hat{\mathbf r}+2\xi\,\mathbf s\times\mathbf v+\dot\xi\,\mathbf s\times\mathbf r .
```

Let **n** be the normal of the orbital plane. The force along **n** is f = (U′/r) g with g = **s**·(**G**×**n**) and **G** from (12). The plane turns with ṅ = f **r**×**n**/L, and the binormal is tilted against **n** by f (**v**×**n**) r/(LU′) = −(v/L) g **N**. Along the principal normal **N** the two parts are −U′gṙ/(Lv) and (U′ṙg/v − vġ)/L. The terms with g cancel, and since dB/dt = −vτ**N**,

```math
\tau=\frac{\dot g}{L} ,
```

which is (12). A spin ½ has ⟨s<sub>x</sub>²⟩ = 1/4 in every direction. The average over directions gives ⟨τ²⟩ = ⟨|Ġ|²⟩/(4L²).

### A.5 A field locked to the frame

The frame turns with the Darboux vector ω, |ω|² = κ² + τ². A field of spin j that turns with it obeys ∂<sub>s</sub>ψ = −i ω·**J** ψ. Averaged over its states, |∂<sub>s</sub>ψ|² = ω² j(j+1)/3. For j = 1 this is (2/3)ω², in agreement with (2). For j = ½ it is ω²/4, and since (ω·σ)² = ω² it holds for every state. A numerical check on a trefoil knot gives 0.6667 and 0.2500 at all points.

Once around a plane circle the frame turns by 2π and a spinor changes its sign. The lowest wave on the circle then has the wave number 1/(2r), and λ = (1/4 + 1/4)/r².

## Appendix B. Audit of the earlier results

| Result | Status | What it means for the operator |
|---|---|---|
| Fe II, k = 31.33 [6] | p = 0.055 in 20 million simulated lists; not significant | nothing to explain beyond the arrays |
| Frequency 4π/ln(3/2) = 30.99 for all atoms [3] | p = 0.29 on 147 spectra; fails | operator (1) does not give it either: on a circle the first two modes have the ratio 5/2, and k = 13.71. The ratio 3/2 would need the weight 2 instead of 2/3, and no polarization of the field gives more than 1 |
| Every atom its own stable k [3] | fails: the waves do not go on beyond 50,000 cm⁻¹ (35 spectra, p = 0.33), and the peaks are not clearly higher than clumping of lines makes them (148 spectra, p = 0.034, 0.01 was required) | the k of a list is not a constant of the atom |
| Neighbours in an isoelectronic sequence have similar curves [3] | holds, 150 pairs, p = 0.0001 | expected by both theories (section 4.6) |
| Pt VIII, more than 5σ against smooth background [6] | explained by the interference of its arrays [4] | sets the standard for any new explanation |
| k from Hartree-Fock energies of the arrays [4] | holds on 335 lists predicted in advance; right within 3% in 20 to 32% of the lists | the yardstick of this paper |
| 2–3–6 geometry [7] | exact algebra: a map T from R to R³ with TᵀT = 6. Its own repository states that no derivation turns the numbers into a physical dilation | no curve, no modes and no map to energies; it makes no prediction for an atom |
| Tables 1 to 6 of the manuscript [1] | reproduced | the numbers are right; none refers to an atom |

## References

1. R. J. Reyes, Scale-Invariant Spectral Geometry of Curvature–Torsion Confinement, manuscript of 24 December 2026, supplied by the author.
2. A. Kramida, Yu. Ralchenko, J. Reader and NIST ASD Team, *NIST Atomic Spectra Database*, https://physics.nist.gov/asd, doi:10.18434/T4W30F.
3. Survey of 255 spectra, `validation/full_survey/MANUSCRIPT.md` in this repository.
4. Interference of transition arrays, Hartree-Fock theory and prospective test, `validation/scaling_law/MANUSCRIPT.md` in this repository.
5. R. C. T. da Costa, Quantum mechanics of a constrained particle, *Phys. Rev. A* **23**, 1982 (1981).
6. Simulations of single spectra, `validation/extreme_tail_20m` and `validation/high_precision` in this repository.
7. Repository `rickyjreyes/geometry_of_resonance`, commit `9c7664f`.
8. R. E. Langer, On the connection formulas and the solutions of the wave equation, *Phys. Rev.* **51**, 669 (1937).
9. H. A. Bethe and E. E. Salpeter, *Quantum Mechanics of One- and Two-Electron Atoms* (Springer, 1957).
10. S. Holm, A simple sequentially rejective multiple test procedure, *Scand. J. Statist.* **6**, 65 (1979).
11. J. P. Perdew and A. Zunger, Self-interaction correction to density-functional approximations for many-electron systems, *Phys. Rev. B* **23**, 5048 (1981).
12. R. A. Buckingham, The quantum theory of atomic polarization. I. Polarization by a uniform field, *Proc. R. Soc. Lond. A* **160**, 94 (1937).
13. J. Migdalek and W. E. Baylis, Influence of atomic core polarisation on oscillator strengths for ²S₁/₂–²P₁/₂,₃/₂ and ²P₁/₂,₃/₂–²D₃/₂,₅/₂ transitions in Cu I, Ag I and Au I spectra, *J. Phys. B* **11**, L497 (1978).
14. B. H. Botch, T. H. Dunning Jr. and J. F. Harrison, Valence correlation in the s²dⁿ, sdⁿ⁺¹, and dⁿ⁺² states of the first-row transition metal atoms, *J. Chem. Phys.* **75**, 3466 (1981).
