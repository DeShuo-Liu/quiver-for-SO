Coulomb branch quivers for all nilpotent orbit closures of so(9).
They belong to coulomb/so9_quivers_explained.pdf, which explains every quiver and says whether it was found in the literature.

so9_all.py             the table of quivers and the monopole formula.     python3 so9_all.py 10      through t^20
closed.py              H = N(x)/(1-x)^(2D), x = t^2: N for every orbit, and the test of every quiver through x^K.
                                                                          python3 closed.py 20       through t^40
second.py              second program: whole lattice, whole Weyl group; lists every lattice copy with integer or half-odd fluxes
                       that the matter allows and says which ones are summed.  python3 second.py 5   through t^10
grade9.py              the flux of the first SO(2) is the weight along e1 of so(9).   python3 grade9.py 5
orthogonal_choice.py   SO(2r) or O(2r) at the end of four quivers, and all choices for (3,2^2,1^2).   python3 orthogonal_choice.py 6
published.py           comparison with table 18 of arXiv:1707.06941 (numerators read from the text of the PDF)
normal.py              Kraft-Procesi test: which closures of so(9) are not normal

All orders
exact.py               the Hilbert series of every quiver as an exact rational function, compared with the orbit to all orders in t.
                                                                          python3 exact.py 5,6,7    rows of TABLE, or all (2 minutes, row 0 takes one)
oforms.py              the same for the four forms with an O(2r) node (2 minutes)

Section 3 of so9_quivers_explained.pdf: where ranks, groups and flavours come from.  X_n = n x n block of a matrix X in the orbit.
blocks9.py             ranks of the blocks X_n = ranks of the nodes
nodetypes.py           table 2: is the top Casimir of X_n the square of a function on the orbit?  Exact arithmetic over a finite field.
squares.py             the explicit formulas for these Casimirs that are quoted in section 4
onedelta.py            one function Delta for all chains of SO and Sp nodes
currents.py            the states with Delta = 1
dual.py                partitions rho of 8 and their dual orbits, for all 14 rho

Single statements of section 4
newrule.py             O(2r) nodes: the rule of arXiv:1707.06941 and that of arXiv:2505.03875, whose printed series are reproduced
f4rewrite.py           (2^4,1): U(1)-U(2)-U(3)=>Sp(1)-SO(2) is the affine F4 quiver with its U(1) removed in another way
unfold9.py             (2^2,1^5): the double edge Sp(1)=>SO(2) is a fold of a quiver for the minimal orbit of so(10).   python3 unfold9.py 10
bn_family.py           the two SO/Sp quivers of (2^2,1^5) as part of a family for so(2n+1)
alt.py                 the wreathed quiver of (3,2^2,1^2) and the quiver of (3,1^6) with an adjoint, from arXiv:2603.22433.   python3 alt.py 5
note/                  source of so9_quivers_explained.pdf; python3 build.py fills in the drawings and numbers

jm.py, graded.py       exact Hilbert series of an orbit (Jacobson-Morozov resolution), also graded by the weight along e1
signed_perm.py         Weyl groups as signed permutations
logs/                  output of the runs above, 23 December 2026

The searches that found no quiver, for (4^2,1) and (3,2^2,1^2), are not part of the repository.

All fluxes are integers unless `shifts' in the TABLE of so9_all.py says otherwise.
Needs numpy.  exact.py, oforms.py, onedelta.py, currents.py and nodetypes.py also need python-flint, blocks9.py and squares.py need mpmath.
