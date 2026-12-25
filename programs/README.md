# Programs
The proofs of the paper do not use a computer. These programs test its formulas. Python 3, no packages. `../run_and_check.sh` runs everything in less than two minutes on a laptop.

| program | what it does | arithmetic |
|---|---|---|
| `check_weights_and_ranges.py` | A: the weights of Lemma 2, by summation over all pairings of the remaining directions, D = 5 to 9. B: the conditions T'' > 0 and (1/T)'' > 0 for random Gauss-Bonnet black holes against the ranges of Proposition 1. C: y_h for eight static black holes with a growing l = 2 mode | A exact rational; B and C floating point on a grid in r, an illustration. In D = 6 black holes with y_h > 0.78 are left out in B, because a grid cannot find the double zero |
| `check_static.py` | the static perturbations of Section 3 for general l, built from one solution of the master equation at frequency zero, in all components of the linearised field equations, D = 5, 6 and D = 7 with a cubic term; the kernel of the principal symbol (Lemma 3), D = 5, 6 | exact modulo a prime, random black holes |
| `check_equal_rotation.py` | perturbations that are invariant under U((D-1)/2): the squashing of the sphere and the rotation (Section 5.4), D = 5, 7, quadratic and cubic; the symbol at covectors in the (t,r) plane; the numbers for the two black holes of arXiv:0812.3296 | exact |
| `field_equations_neutral.py` | the master equations of Takahashi and Soda with time dependence and a cubic term, D = 7; from quantavane-lovelock-de-sitter-stability 3.0 | exact modulo a prime |
| `field_equations_charged.py` | module with the arithmetic and the field equations, used by the others; from the same source | |

Every program contains controls: formulas with one change, which must fail. Every program prints one line `RESULT ALL CHECKS PASSED` or ends with an error and exit code 1. In the programs (EH) is the condition T'' > 0 and (1/T)'' > 0. Sections 4, 6 and 7 of the paper are not tested by a program.
