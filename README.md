# Rotating black holes in Lovelock gravity with a positive cosmological constant: existence at finite coupling for small rotation, and an instability

**Arhan Canli** (Quantavane). Preprint, version 1.0, 25 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## What was known
- Y. Brihaye and E. Radu ([arXiv:0812.3296](https://arxiv.org/abs/0812.3296)) constructed rotating Einstein–Gauss–Bonnet black holes with Λ > 0 numerically, in D = 5 with equal angular momenta, and gave the first order in the rotation in closed form. For other values of Λ see Brihaye and Radu ([arXiv:0801.1021](https://arxiv.org/abs/0801.1021)) and Brihaye, Kleihaus, Kunz and Radu ([arXiv:1010.0860](https://arxiv.org/abs/1010.0860)). First order in the rotation: H.-C. Kim and R.-G. Cai ([arXiv:0711.0885](https://arxiv.org/abs/0711.0885)) and others.
- T. Takahashi and J. Soda ([arXiv:1008.1385](https://arxiv.org/abs/1008.1385), [arXiv:1008.1618](https://arxiv.org/abs/1008.1618)) derived the equations for perturbations of the static black holes from one function T(r) and found that they are unstable at large multipole number if T or 1/T is not convex.
- H. S. Reall, N. Tanahashi and B. Way ([arXiv:1406.3379](https://arxiv.org/abs/1406.3379)) explained this by three effective light cones. Á. D. Kovács and H. S. Reall ([arXiv:2003.08398](https://arxiv.org/abs/2003.08398)) showed that the evolution problem is well posed at weak coupling. The results here do not need this, and they do not need weak coupling.
- The growing mode with l = 2 of the static black holes for Λ > 0 was discovered by M. A. Cuyubamba, R. A. Konoplya and A. Zhidenko ([arXiv:1604.03604](https://arxiv.org/abs/1604.03604)).

## Results
Lovelock gravity without charge, D ≥ 5, Λ > 0, the region between the event horizon r_h and the cosmological horizon r_c, both included. Conditions between the horizons: T' > 0; T'' > 0 and (1/T)'' > 0. They say that gravitons of vector, tensor and scalar type have a positive speed squared along the sphere. The time-independent linearised equations are elliptic exactly there.

**Theorem 1 (existence).** Near every static black hole with these three conditions, unless it is exceptional, there is a stationary black hole of the same theory for every small angular velocity ω in so(D−1), so in any combination of rotation planes. The coupling need not be small.

**Theorem 2 (odd D, equal angular momenta).** The condition on 1/T is not needed, and no black hole is excepted.

**Theorem 3 (exceptional black holes).** A static black hole is exceptional if it has a regular time-independent perturbation with l ≥ 2 (l even if D is odd) of scalar type. In Gauss–Bonnet gravity these black holes form a closed set of measure zero. For D ≥ 7 and positive coupling the exceptional masses of a given theory are isolated.

**Theorem 4 (persistence).** For each weight of the torus of rotations, the number of physical growing modes near a given rate is the same for the static black hole and for the slowly rotating ones near it. For odd D and equal angular momenta this needs only T' > 0.

**Corollary 5 (instability).** So slowly rotating black holes near a static one with a growing mode have a growing mode.

**Gauss–Bonnet gravity with positive coupling.** Let y_h = 1 − (1 + 4αλ)/(1 + 2α/r_h²)². All conditions hold for every static black hole if D ≥ 7, for y_h < 4/5 if D = 6, and for y_h < 1/2 if D = 5. Theorem 2 holds for every static black hole in every odd D. The two static black holes from which the main numerical examples of Brihaye and Radu start have y_h = 0.511 and 0.7; Theorem 2 applies to them, Theorem 1 does not.

**Which static black holes have a growing mode** is an input from an [earlier preprint](https://github.com/arhancanli/quantavane-lovelock-de-sitter-stability) and from Takahashi and Soda: on paper for D = 5 and y_h > 1/2 (large l), and for r_h/r_c close to 1 above a critical coupling (l = 2, how close is not known); by a computer-assisted proof for 19 explicit black holes in D = 5 to 11.

## What is not shown
- How fast the rotation may be. No bound is computed.
- Stability of any rotating black hole, and any statement on all modes together.
- Anything about the non-linear evolution.
- Rotation in different planes for D = 5, y_h ≥ 1/2, and D = 6, y_h ≥ 4/5.
- Uniqueness. Charge, Λ ≤ 0, extremal black holes and the interior are not treated.

## Programs
See [`programs/README.md`](programs/README.md); `./run_and_check.sh` runs everything. The proofs do not use a computer. The programs test the formulas.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. Artificial intelligence was used for assistance. The author takes responsibility for the content. Contact: arhan@quantavane.com

Text: CC BY 4.0 (`LICENSE`). Programs: MIT License (`LICENSE-CODE`).
