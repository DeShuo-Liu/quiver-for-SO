# Coulomb quivers for nilpotent orbit closures of so(N) and sp(n)

Eighteen notes, dated 20 December 2026 to 1 January 2027, with the scripts and logs behind every series they quote. The
table below says what is in each of them. Where to look first:

- **The quiver of a given orbit:** [`coulomb/general_quiver_rule.pdf`](coulomb/general_quiver_rule.pdf) has a rule
  that gives a chain for every orbit of so(N) and sp(n), and a second rule for the quivers with double edges.
  `python3 coulomb/code/general_rule/quiver.py so 5,2,2,1` prints the quivers of a partition.
- **How the quivers of one orbit are related:** [`coulomb/connecting_quivers.pdf`](coulomb/connecting_quivers.pdf).
- **All quivers that were found:** the lists for [so(5) to so(11)](coulomb/so5_to_so11_all_orbits_quivers.pdf),
  [so(12) and so(13)](coulomb/so12_so13_all_orbits_quivers.pdf),
  [sp(3) to sp(5)](coulomb/sp3_to_sp5_all_orbits_quivers.pdf) and [sp(6)](coulomb/sp6_all_orbits_quivers.pdf).
- **The formula and the flux lattice:** [`coulomb/monopole_formula_lattice.pdf`](coulomb/monopole_formula_lattice.pdf).
- **Orbit closures that are not normal:** [`coulomb/nonnormal_closures_all.pdf`](coulomb/nonnormal_closures_all.pdf).

## New on 1 January

- **A rule for the quivers with double edges:** [`coulomb/general_quiver_rule.pdf`](coulomb/general_quiver_rule.pdf) now has
  two rules. Rule 1 is the chain of 30 December. Rule 2 keeps one half of the known quiver of sl(N), with U nodes, and closes
  its end.
  - It covers (2^k,1^(2n-2k)) of sp(n), and (2^(2k),1^m), (3,1^(N-3)) and (3,2^(2k),1^m) of so(N). The end is a double edge for
    sp(n). For (2^(2k),1^m) and (3,1^(N-3)) it is a double edge if N is odd and a fork with two legs if N is even. For
    (3,2^(2k),1^m) it is the other way round.
  - Rule 2 follows from known theorems and, for (3,2^(2k),1^m), from a short argument in the note. It was also compared with
    the exact series of 81 orbits, to all orders.
  - For the smallest orbits, parts of the two rules can be exchanged for each other. This explains most quivers with double or
    triple edges in the lists for so(5) to so(13) and sp(3) to sp(6). Of these 440 quivers, 35 come from rule 2, 375 from the
    exchange, 14 from triality, and 16 from neither rule.
- **How the quivers of one closure are connected:** [`coulomb/connecting_quivers.pdf`](coulomb/connecting_quivers.pdf) goes
  from the chain with ordinary edges to the quiver with a double edge, one step at a time. A double edge is two ordinary edges
  to two nodes with the same flux.
  - For (2^2,1^(N-4)) and (3,1^(N-3)) of so(N) this is a proof for every N. For (2^4,1^(N-8)) the steps are checked by computer,
    for N up to 20. For six or more 2's this way goes through a theory without a Lagrangian, for six it is the E6 theory.
  - In the same lists 47 closures have more than one quiver, 517 quivers in total. In each of these closures all quivers are
    connected by such steps.
- **Correction:** one sentence of the note with the rules read as if (4^2,1) of so(9) were special. It is not.

## New on 30 December

- **One rule for every orbit:** rule 1 of [`coulomb/general_quiver_rule.pdf`](coulomb/general_quiver_rule.pdf) reads a chain of
  SO and Sp nodes with ordinary edges directly from the partition, for special and non-special orbits.
  - For so(N) the note has a proof for every N. The proof is new and has not been checked independently.
  - For sp(n) the rule is not proved, but it agrees with the orbits in all tests, up to sp(8). The Sp nodes of these chains
    are not ordinary nodes: the sum over their fluxes diverges, and a finite function takes its place. It is the contribution
    of the node at a singular point of its Coulomb branch.
  - If the closure is not normal, the chain gives its normalisation.
- **A chain for every orbit of sp(6):** [`coulomb/sp6_all_orbits_chains.pdf`](coulomb/sp6_all_orbits_chains.pdf) has these
  chains for all 39 non-zero orbits. It explains why ordinary Sp nodes are not enough for most of them. The chains of sp(2)
  to sp(7) as text: [`chains.txt`](coulomb/code/sp2_to_sp7_chains/chains.txt).

## New on 28 December

- **Every orbit of so(12) and so(13):**
  [`coulomb/so12_so13_all_orbits_quivers.pdf`](coulomb/so12_so13_all_orbits_quivers.pdf) lists the quivers that were found for
  each nilpotent orbit closure, 290 different ones. The same list as text:
  [`all_quivers.txt`](coulomb/code/so12_so13_all_orbits/all_quivers.txt).
  - Every orbit has a chain of SO and Sp nodes. Five of the 13 non-special orbits also have a quiver with a double edge:
    (3,2^4,1) and (3,2^2,1^5) of so(12), and (2^6,1), (2^4,1^5) and (2^2,1^9) of so(13).
  - For the six closures that are not normal the quiver gives the normalisation.
  - The search has bounds, stated in section 7 of the note, so the list is not a classification.
- **Orbits of sp(6):** [`coulomb/sp6_all_orbits_quivers.pdf`](coulomb/sp6_all_orbits_quivers.pdf) lists all quivers that a
  computer search found for the nilpotent orbit closures of sp(6) = usp(12): 15 quivers for 7 of the 39 non-zero orbits,
  (2^k,1^(12-2k)) with k = 1 to 6 and (3^2,1^6). The same list as text:
  [`all_quivers.txt`](coulomb/code/sp6_all_orbits/all_quivers.txt).
  - The quiver for (3^2,1^6) is a closed ring. The closure is not normal, and the quiver gives its normalisation. The closure
    itself follows from three monopole formulas, by the rule of 27 December.
  - For the other 32 orbits, among them the regular one, no quiver with ordinary nodes was found, and it is not proved that
    there is none. For 20 of them all quivers without double edges that the note describes are tested. For 11 this search is
    not finished, and for (3^2,2,1^4) there are no data to start from. Section 5 of the note has the bounds. The chains of
    30 December cover these orbits too, but their Sp nodes are not ordinary ones.
  - All trees of U(r) nodes with ordinary and double or triple edges, none of them counted twice, are tested for sp(3) to
    sp(6), without a bound on the over-balance. Only the known quivers for (2^k,1^(2n-2k)) fit.
- **Orbits of sp(3), sp(4) and sp(5), checked again:** a search over all trees in which every node is balanced, with up to six
  double or triple edges, finds nothing new for any of the 43 orbits.
- **Orbits of so(5) to so(11), checked again:** the search program missed some trees with five or more double edges. It is
  corrected, and the runs with five double edges were repeated. They give no new quiver.

## New on 27 December

- **The orbit closures that are not normal:**
  [`coulomb/nonnormal_closures_all.pdf`](coulomb/nonnormal_closures_all.pdf). A Coulomb branch is always normal, so a quiver
  alone gives only the normalisation of such a closure. One rule gives the closure itself, for all seven cases in the two
  lists below: (3,2^2) of so(7), (5,2^2) of so(9), (3^2,2^2) of so(10), (7,2^2) and (3,2^4) of so(11), (3^2,1^2) of sp(4) and
  (3^2,1^4) of sp(5).
  - Setting one flux of the quiver to 0 gives a smaller quiver with an extra Z2 symmetry. The rule keeps the functions whose
    restriction to the smaller Coulomb branch is even under this symmetry. It is a gluing and not a new gauge theory.
  - For so(N) and sp(4) the quiver, its fluxes and Delta stay the same, and only the dressing factor changes. For sp(5) the
    rule is a combination of the monopole formulas of three quivers.
  - The first note, [`coulomb/nonnormal_closures_OSp.pdf`](coulomb/nonnormal_closures_OSp.pdf), explains the case (3,2^2) of
    so(7) in detail.
  - The rule also works for (3^2,1^6) of sp(6), with the quiver found on 28 December (section 3 of that note). For the other
    two closures of sp(6) that are not normal, (4,3^2,1^2) and (5^2,1^2), and for sp(n) with n at least 7, only the chains
    of 30 December are known. The rule is not tested on them.
- **The same closures as Higgs branches:** [`coulomb/nonnormal_closures_Higgs.pdf`](coulomb/nonnormal_closures_Higgs.pdf). All
  seven are Higgs branches of the chains of Kraft and Procesi with O(n) gauge groups, and no rule has to be added there. The
  rule above corresponds to the quotient by the reflection in one O(n).
- **Every orbit of so(5) to so(11):**
  [`coulomb/so5_to_so11_all_orbits_quivers.pdf`](coulomb/so5_to_so11_all_orbits_quivers.pdf) lists all quivers that a
  computer search found for each nilpotent orbit closure, 269 different ones. Their edges are ordinary, double or triple. An
  edge marked x2 counts as two ordinary ones, and some U nodes have an adjoint loop. The note gives the lattice of each
  quiver and says whether it was found in the literature. The same list as text:
  [`all_quivers.txt`](coulomb/code/so5_to_so11_all_orbits/all_quivers.txt).
  - Every orbit has a chain of SO and Sp nodes. Eight of the 13 non-special orbits have a quiver with a double or triple edge.
    For the other five, (4^2,1) of so(9), (5,2^2,1) of so(10) and (4^2,3), (4^2,1^3), (3^2,2^2,1) of so(11), only a chain with
    one ordinary edge between two nodes of the same type was found.
  - One rule gives all quivers found for the two smallest orbits, (2^2,1^(N-4)) and (3,1^(N-3)) with N at least 6, except 11.
  - For the five closures that are not normal the quiver gives the normalisation.
  - The search has bounds, stated in section 6 of the note, so the list is not a classification.
  - All quivers of the notes on so(7), so(8) and so(9) are in the list. The notes on so(7) and so(8) count one quiver more for
    (3,1^4) and for (3,2^2), (3,1^5) and (2^4), because two forms listed there have the same monopole formula.
- **Orbits of sp(3), sp(4) and sp(5):**
  [`coulomb/sp3_to_sp5_all_orbits_quivers.pdf`](coulomb/sp3_to_sp5_all_orbits_quivers.pdf) lists all quivers that a computer
  search found for the nilpotent orbit closures of sp(n) = usp(2n) with n = 3, 4, 5: 32 quivers for 19 of the 43 non-zero
  orbits. For (4,2,1^2) of sp(4) there is a quiver divided by a Z2. The same list as text:
  [`all_quivers.txt`](coulomb/code/sp3_to_sp5_all_orbits/all_quivers.txt).
  - For the other 23 orbits, among them the regular ones, no quiver with ordinary nodes was found. Section 5 says why the
    standard chain fails there and what was searched. It is not proved that there is none. The chains of 30 December cover
    these orbits too, with Sp nodes that are not ordinary ones.
  - 21 of the 32 quivers sum only a part of the allowed fluxes. Section 4 says which part.
  - The closures of (3^2,1^2) of sp(4) and (3^2,1^4) of sp(5) are not normal, and there the quivers give the normalisation.
- **Corrections after a consistency check.** No flux lattice and no series of a quiver has changed:
  - so(5) to so(11): two of the quivers for (2^2,1^2) of so(6) were the same, so there are 269 and not 270. The rule for the
    two smallest orbits gives 79 quivers for (3,1^9) of so(12), not 78. The chains for special orbits are T_rho[SO(N)]
    theories for even N only, and T_rho[Sp(n)] for N = 2n+1. Section 4 now says why the sign of
    [arXiv:2505.03875](https://arxiv.org/abs/2505.03875) cancels in the seven chains with a common reflection.
  - sp(3) to sp(5): with all allowed fluxes, no. 2 for (2^3,1^2) of sp(4) gives the double cover of the orbit closure.
  - so(7): one more quiver of Table 2 is known. It is another form of a quiver that the table already marks as known.

## New on 24 December

- **Every orbit of so(7):** [`coulomb/so7_all_orbits_quivers.pdf`](coulomb/so7_all_orbits_quivers.pdf) gives a quiver for
  each of the seven nilpotent orbits and says which ones were found in the literature. In Table 1 only one was not found, the
  quiver with SO and Sp nodes for (2^2,1^3), the only non-special orbit. For (3,2^2), whose closure is not normal, the quiver
  gives the normalisation (section 2). Table 2 has 17 further quivers for (2^2,1^3), (3,1^4) and (3,2^2).
- **Higgs branch of the quiver for the nilpotent cone of so(7):** [`higgs/so7_higgs_hasse.pdf`](higgs/so7_higgs_hasse.pdf)
  has its Hasse diagram, with the quiver left over on each of the 8 leaves and the transverse slice on every line. It is the
  nilpotent cone of sp(3) (rank 3). This diagram is not new either: it agrees with Table 21 of
  [arXiv:1711.02378](https://arxiv.org/abs/1711.02378).
- **Higgs branches of the quivers for the nilpotent cones of so(9) and so(8):**
  [`higgs/so9_so8_higgs_hasse.pdf`](higgs/so9_so8_higgs_hasse.pdf) has their Hasse diagrams, computed by Higgsing the
  quivers step by step with their F- and D-terms. Every leaf has the quiver left over there, and every line its transverse
  slice. The so(9) quiver gives the nilpotent cone of sp(4) (rank 4), with 14 leaves, and the so(8) quiver that of so(8),
  with 12 leaves. The two diagrams are not new: they agree line by line with those that Cabrera and Hanany found with
  branes ([arXiv:1711.02378](https://arxiv.org/abs/1711.02378), Tables 15 and 22).
- **Finer fluxes:** the tree searches for so(7), so(8) and (4,4,1) of so(9) summed integer and half-odd fluxes only. They were
  repeated with all fractions ([`coulomb/code/fine_fluxes`](coulomb/code/fine_fluxes)). This gives one more quiver, for
  (2^2,1^4) of so(8): U(3) with a triple edge to U(2)[1], where the U(3) fluxes lie in Z, Z+1/3 and Z-1/3. It is a known quiver,
  [arXiv:2002.05716](https://arxiv.org/abs/2002.05716). There is nothing new for the non-special orbits.
- **Corrections after a check of the whole repository.** No quiver, flux lattice or series has changed, only what is said
  about them:
  - [`coulomb/new_quivers_summary.pdf`](coulomb/new_quivers_summary.pdf): row 13 of section 3 is a known quiver, row 4 is
    row 3 in another form, and row 9 is a rewriting of a known quiver. Remark 4 of section 5 now counts all allowed fluxes.
  - [`coulomb/monopole_formula_lattice.pdf`](coulomb/monopole_formula_lattice.pdf): rule 6 of section 4 now covers every
    quiver in which fluxes in Z+1/4 or Z+3/4 are allowed. The section also says why the sign that
    [arXiv:2505.03875](https://arxiv.org/abs/2505.03875) attaches to O(2k) nodes plays no role in the chains.
  - The so(7) and so(8) notes: one sentence on which quivers can have such fluxes.

## New on 23 December

- **Every orbit of so(8):** [`coulomb/so8_all_orbits_quivers.pdf`](coulomb/so8_all_orbits_quivers.pdf) gives a quiver for
  each of the 12 nilpotent orbits and says which ones were found in the literature. Section 2 explains the two quivers for
  (3,2^2,1), the only non-special orbit. Tables 2 and 3 have 22 further quivers for the small orbits (2^2,1^4), (3,1^5) and
  (2^4). Seven of them were added on 24 December, after wider searches.
- **Every orbit of so(9), one by one:** [`coulomb/so9_quivers_explained.pdf`](coulomb/so9_quivers_explained.pdf) gives a
  quiver for each of the 13 nilpotent orbit closures. It explains where the ranks, groups, flavours and the lattice come
  from, and says for each quiver whether it was found in the literature. For (5,2^2), whose closure is not normal, the
  quiver gives the normalisation.
- **Hasse diagrams** of all nilpotent orbits of so(5) to so(17), with the transverse slice on every line:
  [`coulomb/so_hasse_diagrams.pdf`](coulomb/so_hasse_diagrams.pdf). The slices as a plain list:
  [`coulomb/code/hasse/slices.txt`](coulomb/code/hasse/slices.txt).

The quivers are in [`coulomb/new_quivers_summary.pdf`](coulomb/new_quivers_summary.pdf).

- **(4,4,1) of so(9)** has a Lagrangian with Chern-Simons levels (section 2b):

  `SO(2) - Sp(1) - SO(4) - Sp(2) - SO(6) - Sp(3)_2 ~ SO(6)_-4 - Sp(1)`

  Here `-` is a half-hypermultiplet and `~` a twisted half-hypermultiplet in the bifundamental, and the subscripts
  are the levels. It agrees with the exact series of the orbit through t^20. All fluxes are integers.
- The same construction gives **16 of the 90 non-special orbits up to so(17)**, among them (2^6,1), (2^6,1^3) and
  (2^8,1), and also (2^8,1^3) of so(19). All agree through t^12 (table in section 2b).
- **The general pattern:** T[Sp(n)] with its Sp(n) symmetry gauged at level k gives the largest orbit of so(2n+1)
  whose parts are all at most 2k. Checked for all n from 2 to 9 and k up to n, through t^8 at least.
- [`coulomb/monopole_formula_lattice.pdf`](coulomb/monopole_formula_lattice.pdf) explains the theory behind it:
  - section 9 derives the rule for two nodes with a level from the superconformal index;
  - section 10 writes down the Lagrangian of (4,4,1), how the twisted half-hypermultiplet couples, and how the N=3
    supersymmetry of the Lagrangian becomes N=4 at low energies;
  - section 11 defines the Coulomb branch when nodes have levels, says which parts are convention, derivation or
    numerical test, and lists term by term what changes in the monopole formula.
- **Unitary quivers with one double edge** for (2^{2k},1^{N-4k}), N odd: row 13 of section 3. For example
  `u1 - u2 - u3 - u4 - u5 => u3[1]` for (2^6,1). They are known: Tables 11 and 12 of
  [arXiv:2603.22433](https://arxiv.org/abs/2603.22433).
- **Correction:** section 7 said before that no quiver with a double edge was known for these orbits. That was wrong.

| Note | Pages | Contents |
|---|---|---|
| [`coulomb/new_quivers_summary.pdf`](coulomb/new_quivers_summary.pdf) | 6 | *New Coulomb quivers with ordinary and non-simply laced edges: what works.* Section 2: a chain with ordinary edges for every non-special orbit of so(N), checked for all 90 of them from so(5) to so(17). Section 2b: Lagrangians with Chern-Simons levels for 16 of them. Section 3: thirteen rows of quivers, all but one with a non-simply laced edge. Section 4: the magnetic lattice of every quiver, and where it differs from the standard one. Section 6: a family whose Coulomb branch is a product of two orbit closures. Section 7: what was not found. |
| [`coulomb/monopole_formula_lattice.pdf`](coulomb/monopole_formula_lattice.pdf) | 11 | *The monopole formula and the flux lattice of the new quivers.* The formula, the nodes and dressing factors, the edges, six rules for the flux sectors that may be summed, parities shared by several O(2k) nodes, seven worked examples, and what was checked. Section 9 derives the rule for two nodes with a Chern-Simons level, with (2,2,1) and (4,4,1) worked out. Section 10: the Lagrangian of (4,4,1) and its N=4 supersymmetry. Section 11: the Coulomb branch with levels, and what changes in the formula. |
| [`coulomb/general_quiver_rule.pdf`](coulomb/general_quiver_rule.pdf) | 5 | *Rules for the Coulomb quivers of the nilpotent orbit closures of so(N) and sp(n).* Section 2: rule 1, a chain for every orbit, with five examples, and how the quiver shows whether an orbit is special. Section 3: rule 2, the quivers with double edges, and why it works. Section 4: the quivers that mix the two rules. Section 5: the monopole formula of rule 1 for so(N). Section 6: the proof of rule 1 for so(N). Section 7: the tests. Section 8: where the rules stop, and what is known in the literature. |
| [`coulomb/connecting_quivers.pdf`](coulomb/connecting_quivers.pdf) | 5 | *From ordinary edges to double edges: how the quivers of one orbit closure are connected.* Section 1: the answer. Section 2: orbits with two 2's, the whole calculation. Section 3: four 2's, one step at a time. Section 4: the reason, and six or more 2's. Section 5: sp(n). Section 6: all closures with more than one quiver, with a star on the non-special orbits. Section 7: what is proved, checked and open. Appendix: the other moves, and their lattices. |
| [`coulomb/so_hasse_diagrams.pdf`](coulomb/so_hasse_diagrams.pdf) | 6 | *Hasse diagrams of the nilpotent orbits of so(N), with transverse slices.* One page with the conventions, the table of slices of Kraft and Procesi, and the rule that gives the slice from the two partitions. Then one diagram for each N from 5 to 17, with the dimensions, and with a star on the non-special orbits. |
| [`coulomb/so9_quivers_explained.pdf`](coulomb/so9_quivers_explained.pdf) | 8 | *Coulomb quivers for the nilpotent orbit closures of so(9), one by one.* Table 1: the quivers, and whether each was found in the literature. Section 2: how to read them, and their lattices. Section 3: where the ranks, groups and flavours come from. Section 4: the orbits in turn. Section 5: the checks, and what is not proved. |
| [`coulomb/so8_all_orbits_quivers.pdf`](coulomb/so8_all_orbits_quivers.pdf) | 4 | *Coulomb quivers for all nilpotent orbit closures of so(8).* Table 1: the quivers, their fluxes, and whether each was found in the literature. Section 2: the two quivers for (3,2^2,1). Section 3: the formula and the lattice. Section 4: the checks, and what is not proved. Section 5: a search over tree quivers, and 22 further quivers for the small orbits. |
| [`coulomb/so7_all_orbits_quivers.pdf`](coulomb/so7_all_orbits_quivers.pdf) | 4 | *Coulomb quivers for all nilpotent orbit closures of so(7).* Table 1: the quivers, their fluxes, and whether each was found in the literature. Section 2: the orbit (3,2^2), whose closure is not normal. Section 3: the formula and the lattice. Section 4: the checks, and what is not proved. Section 5: a search over tree quivers, and 17 further quivers for the small orbits. |
| [`coulomb/so5_to_so11_all_orbits_quivers.pdf`](coulomb/so5_to_so11_all_orbits_quivers.pdf) | 15 | *Coulomb quivers for all nilpotent orbit closures of so(5) to so(11).* Section 1: the numbers of quivers. Section 2: the formula, the lattice, and which quivers count as the same. Section 3: the quivers, one table for each N, with a star on the non-special orbits. Section 4: the nine quivers that sum only a part of the allowed lattice, and those with a common reflection or an edge between nodes of the same type. Section 5: the rule for the two smallest orbits. Section 6: the checks, the bounds of the search, and what is not proved. Appendix: the remaining quivers of the two smallest orbits. |
| [`coulomb/so12_so13_all_orbits_quivers.pdf`](coulomb/so12_so13_all_orbits_quivers.pdf) | 14 | *Coulomb quivers for all nilpotent orbit closures of so(12) and so(13).* Section 1: the numbers of quivers. Section 2: the formula, the lattice, and which quivers count as the same. Section 3: one rule for the chain of every orbit. Section 4: the quivers, with a star on the non-special orbits. Section 5: the five quivers that sum only a part of the allowed lattice, and those with a common reflection or an edge between nodes of the same type. Section 6: the rule for the two smallest orbits. Section 7: the checks, the bounds of the search, and what is not proved. Appendix: the remaining quivers of the two smallest orbits. |
| [`coulomb/sp3_to_sp5_all_orbits_quivers.pdf`](coulomb/sp3_to_sp5_all_orbits_quivers.pdf) | 5 | *Coulomb quivers for the nilpotent orbit closures of sp(3), sp(4) and sp(5).* Section 1: the result. Section 2: the formula, the notation and the lattice. Section 3: the quivers of every orbit, and which were found in the literature. Section 4: the 21 quivers that sum only a part of the allowed lattice. Section 5: the orbits without a quiver, why the chain fails, and the searches with their bounds. Section 6: the checks, and what is not proved. |
| [`coulomb/sp6_all_orbits_quivers.pdf`](coulomb/sp6_all_orbits_quivers.pdf) | 4 | *Coulomb quivers for the nilpotent orbit closures of sp(6).* Section 1: the result. Section 2: the formula, the notation and the lattice. Section 3: the quivers. Section 4: the 13 quivers that sum only a part of the allowed lattice. Section 5: the orbits without a quiver, why the chain with ordinary nodes fails, and the searches with their bounds. Section 6: the checks, and what is not proved. |
| [`coulomb/sp6_all_orbits_chains.pdf`](coulomb/sp6_all_orbits_chains.pdf) | 5 | *A chain of SO and Sp nodes for every nilpotent orbit closure of sp(6), and why the usual quivers are missing for most of them.* Section 2: the rule, the formula, the lattice and the function that replaces an Sp node. Section 3: the 39 chains. Section 4: why the Sp nodes are not ordinary nodes. Section 5: further searches for quivers with ordinary nodes. Section 6: the checks, and what is not proved. |
| [`coulomb/nonnormal_closures_all.pdf`](coulomb/nonnormal_closures_all.pdf) | 2 | *One rule for the non-normal orbit closures of so(5) to so(11) and sp(3) to sp(5).* Section 1: the rule and the seven closures. Section 2: sp(4) and sp(5). Section 3: which node to cut and which nodes to reflect, for any orbit of so(N). Section 4: orbits that need two cuts. Section 5: why it works. Section 6: the checks, and what is open. |
| [`coulomb/nonnormal_closures_OSp.pdf`](coulomb/nonnormal_closures_OSp.pdf) | 2 | *Non-normal orbit closures from orthosymplectic Coulomb branches.* Section 1: the closure of (3,2^2) of so(7). Section 2: why it works. Section 3: the same reflection in so(5). Section 4: the rule for special orbits. Section 5: the checks, the limits, and the literature. |
| [`coulomb/nonnormal_closures_Higgs.pdf`](coulomb/nonnormal_closures_Higgs.pdf) | 2 | *Non-normal orbit closures: Higgs branch against Coulomb branch.* Section 1: the seven closures, with the theory and the quiver of each. Section 2: the comparison in formulas. Section 3: where the two cones meet. Section 4: the quantum theory. Section 5: other orbits. Section 6: the checks, and what is only expected. |
| [`higgs/so9_so8_higgs_hasse.pdf`](higgs/so9_so8_higgs_hasse.pdf) | 3 | *Higgs branch Hasse diagrams of the quivers for the nilpotent cones of so(9) and so(8).* Figures 1 and 2: the two diagrams, with the quiver left over on every leaf, the slice on every line, and a star on the non-special leaves. Section 2: the Higgsing rule. Section 3: the slice of every step. Section 4: SO or O nodes. Section 5: the quivers of the other special orbits, whose diagrams are the upper parts of the same two figures. Section 6: the checks. |
| [`higgs/so7_higgs_hasse.pdf`](higgs/so7_higgs_hasse.pdf) | 1 | *Higgs branch Hasse diagram of the quiver for the nilpotent cone of so(7).* Figure 1: the diagram, drawn in the same way. Section 2: the steps and their slices. Section 3: the Coulomb branch of the quiver on every leaf. Section 4: the checks. |

The LaTeX source of each note is next to its PDF. The list of all 90 chains is
[`coulomb/code/nonspecial_orbits/all_90_quivers.txt`](coulomb/code/nonspecial_orbits/all_90_quivers.txt).

## Status

Rule 1 for so(N) in `general_quiver_rule.pdf` comes with a proof, which has not been checked independently. It covers the
chain of SO and Sp nodes that the notes give for every orbit of so(N). Rule 2 rests on theorems about slices in the affine
Grassmannian, which the note cites. Together with moves 1 and 2 of `connecting_quivers.pdf`, which are proved, rule 1 also
covers many of the mixed quivers of the smallest orbits. All other quivers are tested by the agreement of Hilbert series,
which is not a proof. The larger moves in `connecting_quivers.pdf` are checked by computer, not proved.

In the summary, `new_quivers_summary.pdf`, the chains of section 2 agree through t^12 with the exact series of the orbit. A
family in section 3 is checked only for the values of n shown there.
An ordinary edge between two nodes of the same type (SO with SO, or Sp with Sp) is a rule for the dimension
Delta, as the non-simply laced edge is. It has no Lagrangian. In the chains of section 2b it stands for an ordinary
SO - Sp edge to a pair of nodes with Chern-Simons levels, and the quiver is a Lagrangian theory.

For all quivers of `so8_all_orbits_quivers.pdf` and `so7_all_orbits_quivers.pdf`, and for those of
`so9_quivers_explained.pdf` without Chern-Simons levels, the series agree to all orders. Equal series alone do not prove that
two spaces are equal: section 4 of the so(7) note has a quiver with the series of (5,1^2) to all orders and a different
symmetry. So the series with topological charges were compared as well, through t^10 for so(8) and so(7) and through t^6 for
so(9), and they agree. This is still not a proof.

The same holds for the quivers of `so5_to_so11_all_orbits_quivers.pdf` and `so12_so13_all_orbits_quivers.pdf`: the series
agree to all orders, and those with charges through t^6 at least. For so(5) to so(11) the charges ruled out 46 further
quivers that have the right series.

It also holds for the quivers of `sp3_to_sp5_all_orbits_quivers.pdf`, with charges through t^8 for sp(3) and sp(4) and
through t^6 for sp(5), and for those of `sp6_all_orbits_quivers.pdf`, with charges through t^6. The charges matter there too:
the chain SO(2) - Sp(1) - ... - SO(2n) with a box 2n has the series of the regular orbit of sp(n) to all orders, but its
symmetry is so(2n+1).

The chains for sp(n), with Sp nodes at a singular point, agree with the orbits with all charges: through t^18 at least for
sp(2) to sp(6), through t^10 for sp(7) and through t^6 for sp(8).

The rule for the closures that are not normal is tested on Hilbert series: through t^16 for the seven closures, further for
sp(4) and sp(5), and through t^10 at least for all 38 non-normal closures of so(7) to so(17) that are not very even. For
(3,2^2) of so(7) the currents and the number of functions were checked as well. It is not proved for the rings. That the
closures are Higgs branches is a theorem of Kraft and Procesi. How the two cones separate in the quantum theory is derived
only for a single node, and expected for the chains.

The Hasse diagrams are different: the closure order and the slices are known theorems, which the script applies.

In the Higgs branch notes the leaves, the quivers on them and the slices are derived from the F- and D-terms. The numerical
checks there confirm them.

## Magnetic lattice

- The chains of section 2 are summed over integer fluxes only, with no further condition. In many of them several
  O(2k) nodes share one parity. That is a choice of gauge group, not of lattice.
- The quivers of section 2b and row 13 are summed over integer fluxes only: the full lattice of the product of the
  groups drawn, not modified. Where half-odd fluxes would be allowed as well, they are left out, and the note says so.
- Rows 1, 2, 5, 7, 8, 10, 11 and 12 of section 3 use the full standard lattice, integer and half-odd fluxes.
- Rows 3, 4 and 6 use a modified lattice: half-odd fluxes on a node with a box, which needs a background flux of
  the flavour symmetry. The so(7) note draws row 3 with a box at the end of a double edge instead. The formula is the same,
  and in that form these fluxes are allowed.
- For the ten chains without a box, and for row 9, further copies of the lattice are allowed. They are left out,
  because with them the space is a different one.
- The quivers of `so9_quivers_explained.pdf` are summed over integer fluxes, with two exceptions: the long Sp(1) of
  (2^2,1^5) A has flux in (1/2)Z, which is its full standard lattice, and the U fluxes of (2^4,1) C are all integer or all
  half-odd. For (2^4,1) A, B and C more fluxes are allowed and are left out: with them the space is the minimal orbit of F4.
  In A and B they are half-odd. In C they are half-odd on Sp(1) and SO(2) and in Z+1/4 or Z+3/4 on the U nodes.
- In `so8_all_orbits_quivers.pdf` the quivers of the special orbits in Table 1 are summed over integer fluxes, the only ones
  that their matter allows. The two quivers for (3,2^2,1) use only a part of the allowed fluxes: A uses the integer
  ones, B two of the eight lattice copies. With all of them A gives (2^4,1) of so(9), and B the minimal orbit of F4. The
  quivers of Tables 2 and 3 use the full standard lattice, integer fluxes and one or three half-odd copies.
  In the last row of Table 2 the two further copies have the U(3) fluxes in Z+1/3 and Z-1/3 instead.
- Every quiver of `so7_all_orbits_quivers.pdf` uses the full standard lattice, with nothing left out or added. In Table 1 all
  fluxes are integers, except on the long Sp(1) of (2^2,1^3), whose flux is in (1/2)Z. Table 2 names the half-odd copies.
- In `so5_to_so11_all_orbits_quivers.pdf` primes mark the nodes whose fluxes can be half-odd together. This is the full
  standard lattice, except for nine quivers of (2^2,1), (3,2^2,1), (2^4,1) and (3,2^2,1^3), which sum a part of it. Section 4
  of the note says what is left out and which space all allowed fluxes give. The quiver with a triple edge for (2^2,1^4) of
  so(8) has the U(3) fluxes in Z, Z+1/3 and Z-1/3.
- In `sp3_to_sp5_all_orbits_quivers.pdf` primes have the same meaning. 21 of the 32 quivers sum a part of the full standard
  lattice, because all allowed fluxes give a different space. The column "copies" marks them, and section 4 of the note says
  what is left out. In `sp6_all_orbits_quivers.pdf` the same holds for 13 of the 15 quivers.
- `so12_so13_all_orbits_quivers.pdf` marks the half-odd copies with primes too. All quivers use the full standard lattice
  except five, of (3,2^4,1) and (3,2^2,1^5) of so(12) and (2^6,1) of so(13). Section 5 of the note says what is left out.
- The chains of rule 1 in `general_quiver_rule.pdf` are summed over integer fluxes only. If an so(N) chain has no box at all,
  half-odd fluxes on all nodes at once would be allowed as well. They are left out, because with them the space is a different
  one.
- The quivers of rule 2 are summed over integer fluxes too. One case has a further condition: for (3,2^(2k),1^m) of so(N) with N
  even, the sum of the fluxes on the short node must be even. In the mixed quivers of section 4 the fluxes of a run of U nodes
  can also be half-odd, all together, and both classes are summed.
- `connecting_quivers.pdf` keeps the lattice of every quiver. A move can change the names of the fluxes, and integer fluxes can
  become half-odd ones. The appendix says for each move which fluxes are summed.
- In the chains for sp(n) the fluxes of the SO nodes are integers, and the box on the first node allows no others. The Sp
  nodes have no flux in the formula, because the finite function of the node already contains the sum over it.
- In both kinds of chains several O(2k) nodes can share one reflection, which is gauged. For the non-special orbits of sp(n)
  it is fixed to -1 instead, written SO(2k)^-. This changes the group and the sum, as section 2 of
  `sp6_all_orbits_chains.pdf` explains.
- The notes on closures that are not normal keep the lattice of each quiver and change its dressing factor. The fluxes of
  the so(N) chains are integers, the only ones that their boxes allow. For sp(4) and sp(5) the fluxes are all integers or all
  half-odd, and both are summed. The quiver for (2^4,1^2) of sp(5) sums the integer half of its full lattice, and the
  half-odd half is what the rule subtracts for (3^2,1^4).

## Conventions

- Nodes: `d_k` = SO(2k), `o_k` = O(2k), `b_k` = SO(2k+1), `c_k` = Sp(k), `u_k` = U(k). Nodes are told apart by their
  labels only.
- A number f in a box is f half-hypermultiplets. A box `b_0` on `c_k` is f = 1; a box `c_1` on `d_k` is f = 2.
- The arrow of a non-simply laced edge points from the long node to the short node, and the weights of the
  long node are doubled in the edge term, or tripled for a triple edge.
- In the chains for sp(n) a double circle is an Sp node taken at a singular point of its Coulomb branch. In
  `connecting_quivers.pdf` it is a node at which move 1 is used.
- The series are in powers of t with t^2 standing for Delta = 1.

## Layout

```
coulomb/
  new_quivers_summary.tex, .pdf        the list of quivers
  monopole_formula_lattice.tex, .pdf   the formula and the lattice
  general_quiver_rule.tex, .pdf        the rules for the quivers of the orbits of so(N) and sp(n)
  connecting_quivers.tex, .pdf         how the quivers of one orbit closure are connected
  so_hasse_diagrams.tex, .pdf          the Hasse diagrams with transverse slices
  so9_quivers_explained.tex, .pdf      a quiver for every orbit of so(9)
  so8_all_orbits_quivers.tex, .pdf     quivers for every orbit of so(8)
  so7_all_orbits_quivers.tex, .pdf     quivers for every orbit of so(7)
  so5_to_so11_all_orbits_quivers.tex, .pdf
                                       all quivers found for every orbit of so(5) to so(11)
  so12_so13_all_orbits_quivers.tex, .pdf
                                       the same for so(12) and so(13)
  sp3_to_sp5_all_orbits_quivers.tex, .pdf
                                       the quivers found for the orbits of sp(3), sp(4) and sp(5)
  sp6_all_orbits_quivers.tex, .pdf     the quivers found for the orbits of sp(6)
  sp6_all_orbits_chains.tex, .pdf      a chain for every orbit of sp(6), with Sp nodes at a singular point
  nonnormal_closures_all.tex, .pdf     one rule for the orbit closures that are not normal
  nonnormal_closures_OSp.tex, .pdf     the case (3,2^2) of so(7), and the rule for special orbits
  nonnormal_closures_Higgs.tex, .pdf   the same closures as Higgs branches
  code/
    ospdp.py                 evaluator: monopole formula for orthosymplectic quivers, function hs(...)
    general_rule/            quiver.py: the quivers of both rules; the tests of the rules and the proof; see its README.txt
    connecting_quivers/      the moves between the quivers of one closure, and their checks; see its README.txt
    nonspecial_orbits/       the chains of section 2 and their checks; see its README.txt
    chern_simons/            the quivers of section 2b and their checks; see its README.txt
    unitary_bn.py            row 13, with two programs                         -> unitary_bn.log
    newquivers_checks.py     recomputes rows 1 to 12 and the product family    -> newquivers_checks.log
    lattice_rows.py          the allowed and the summed fluxes of rows 1 to 12 -> lattice_rows.log
    formula_note/            checks of the formula note, one .log per script; see its README.txt
    summary_checks.py, mixed.py, product_family/
                             earlier scripts that formula_note/run_all.sh runs again
    refs.py                  reference series of the orbit closures (Weyl dimension formula)
    hasse/                   orbits.py: orbits, closure order, slices and their checks -> orbits.log, slices.txt
                             draw.py: the drawings -> diagrams.tex
    so9_all_orbits/          the quivers of so(9), their checks and the source of the note; see its README.txt
    so8_all_orbits/          the same for so(8), with the search over tree quivers; see its README.txt
    so7_all_orbits/          the same for so(7); see its README.txt
    so5_to_so11_all_orbits/  the list for so(5) to so(11), its checks, the search and the note; see its README.txt
    sp3_to_sp5_all_orbits/   the same for sp(3), sp(4) and sp(5); see its README.txt
    so12_so13_all_orbits/    the same for so(12) and so(13); it uses the programs of so5_to_so11_all_orbits; see its README.txt
    sp6_all_orbits/          the same for sp(6); it uses the programs of sp3_to_sp5_all_orbits; see its README.txt
    sp2_to_sp7_chains/       the chains of sp(2) to sp(7), their checks and the source of the note; see its README.txt
    nonnormal_closures/      the scripts of the two notes with the rule for closures that are not normal; see its README.md
    nonnormal_higgs/         the scripts of the note on their Higgs branches; see its README.md
    fine_fluxes/             the search with all fractions, for so(7), so(8) and (4^2,1) of so(9); see its README.txt
higgs/
  so9_so8_higgs_hasse.tex, .pdf        Higgs branch Hasse diagrams of the quivers for the nilpotent cones of so(9) and so(8)
  so7_higgs_hasse.tex, .pdf            the same for so(7)
  code/hasse/                          the Higgsing, its checks and the source of the note; see its README.txt
  code/hasse_so7/                      the same for so(7); see its README.txt
```

## Running the checks

Python 3 with numpy is needed. `so8_all_orbits/`, `so7_all_orbits/` and a few scripts in `so9_all_orbits/` also need
python-flint or mpmath, and the scripts in `higgs/` need scipy. `so5_to_so11_all_orbits/`, `so12_so13_all_orbits/`,
`sp3_to_sp5_all_orbits/` and `sp6_all_orbits/` need python-flint and GNU g++ with OpenMP, and the last two also networkx. In
`nonnormal_closures/` one script needs python-flint and one needs GNU g++ with OpenMP. `sp2_to_sp7_chains/` and the tests in
`general_rule/` need GNU g++ with OpenMP, and some of these tests python-flint. `general_rule/quiver.py` needs only Python 3.
`connecting_quivers/` needs python-flint, and two of its checks GNU g++.

```
cd coulomb/code
python3 general_rule/quiver.py so 5,2,2,1  # the quivers of an orbit; "sp all 6" prints all orbits of sp(6)
python3 general_rule/test_series.py 10 general_rule/exact/so5_to_so13.json  # rule 1 against the exact series (under a minute)
python3 general_rule/test_folded.py so 5 13  # rule 2 against the exact series, to all orders (seconds)
python3 general_rule/test_mixed.py so 6 15  # the same for the quivers that mix the two rules (under a minute)
python3 connecting_quivers/check_two_twos.py    # from rule 1 to rule 2 for the two smallest orbits (seconds)
python3 connecting_quivers/check_all_fluxes.py  # the moves, for all neighbouring fluxes (ten seconds on four cores)
python3 connecting_quivers/connect.py 0 10      # all quivers of so(5) to so(10) and sp(3) to sp(6) (seconds)
bash nonspecial_orbits/run_all.sh       # every check of the chains (about seven minutes on eight cores)
bash chern_simons/run_all.sh            # the quivers of section 2b and the Lagrangian of (4,4,1) (about five minutes)
python3 unitary_bn.py                   # row 13 (about two minutes)
python3 newquivers_checks.py            # rows 1 to 12, the controls and remark 2 (about half a minute)
python3 newquivers_checks.py products   # the product family of section 6 (about a quarter of an hour, 4 processes)
python3 lattice_rows.py                 # the lattice of rows 1 to 12 (seconds)
bash formula_note/run_all.sh            # every check of the formula note (about a quarter of an hour)
python3 hasse/orbits.py                 # orbits, closure order and slices of the Hasse diagrams (one second)
python3 so9_all_orbits/exact.py         # the quivers of so(9), to all orders (about two minutes)
python3 so8_all_orbits/so8_all.py       # the quivers of so(8), to all orders (under a minute)
python3 so8_all_orbits/so8_fine.py 5    # the quiver of so(8) with a triple edge (seconds)
python3 so7_all_orbits/so7_all.py       # the quivers of so(7), to all orders (seconds)
bash so5_to_so11_all_orbits/run_checks.sh  # so(5) to so(11): series, charges, and the list against the search (three minutes)
bash sp3_to_sp5_all_orbits/run_checks.sh   # the same for sp(3), sp(4) and sp(5) (about three minutes)
bash so12_so13_all_orbits/run_checks.sh    # the same for so(12) and so(13) (about half an hour on four cores)
bash sp6_all_orbits/run_checks.sh          # the same for sp(6) (about ten minutes)
python3 sp2_to_sp7_chains/check_chains.py 6 12  # the chains of sp(6), with all charges (about two minutes on four cores)
bash nonnormal_closures/all/run_all.sh  # the closures that are not normal (three minutes on four cores)
bash nonnormal_higgs/run_all.sh         # the same closures as Higgs branches (20 seconds)
python3 nonnormal_closures/general_rule.py 3,2,2 8  # the first of them alone (seconds); more in its README.md
bash ../../higgs/code/hasse/run_all.sh  # every check of the Higgs branch diagrams of so(9) and so(8) (under a minute)
bash ../../higgs/code/hasse_so7/run_all.sh  # the same for so(7) (seconds)
```

`newquivers_checks.py`, `lattice_rows.py`, `unitary_bn.py` and `hasse/orbits.py` print to the terminal; the `.log` files
next to them hold the output. The seven `run_all.sh` and the four `run_checks.sh` rewrite the logs of their folders. The
other tests of the rules and of the moves are listed in `general_rule/README.txt` and `connecting_quivers/README.txt`.

To rebuild a PDF, run `pdflatex` three times on its `.tex` file in `coulomb/` or `higgs/`.

## Not included

The scripts and logs of the searches that found no quiver (section 7 of the summary, and those quoted in
`so9_quivers_explained.pdf`) are not part of this repository, except the search with all fractions in
`coulomb/code/fine_fluxes`. The search behind `so5_to_so11_all_orbits_quivers.pdf` is included, with its bounds and all
matches but without the raw output, in `coulomb/code/so5_to_so11_all_orbits/search`. The same goes for the searches of
`so12_so13_all_orbits_quivers.pdf`, `sp3_to_sp5_all_orbits_quivers.pdf` and `sp6_all_orbits_quivers.pdf`, in the folders
`search` next to their scripts, and of `sp6_all_orbits_chains.pdf`, in `coulomb/code/sp2_to_sp7_chains/searches`.
