Chains of SO(N) and Sp(k) nodes for the nilpotent orbit closures of sp(2) to sp(7), and why most orbits have no quiver with ordinary nodes.
The note is sp6_all_orbits_chains.pdf.  Python 3 (no packages) and g++ with OpenMP are needed.

chains.txt, chains.json   the chain of every nonzero orbit of sp(2) to sp(7)
rule.py                   the rule.  python3 rule.py 6 prints the chains of sp(6); python3 rule.py writes chains.txt and chains.json
check_chains.py           compares the series of a chain with the orbit closure, with all sp(n) charges.  python3 check_chains.py n K [seed [orbit ...]], for example python3 check_chains.py 6 12
                          (series through t^12; about two minutes on four cores)
  node.cpp                T_k(t;x;s), the contribution of an Sp(k) node at a singular point
  orbit.cpp               the series of an orbit closure (of its normalisation) from the resolution, without a quiver
check_ranks.py            compares the node numbers with random matrices of the orbits.  python3 check_ranks.py n
check_nodes.py            what T_1, T_2, T_3 are, what is left of T_4, T_5, T_6, and the branching identity for T_2, T_3, T_4
commuting/                counts the independent commuting Casimir invariants for chains of subalgebras on a random element of each orbit
  count_sp.py n           sp(n), results in count_sp3.txt to count_sp6.txt ("missing" in section 3 of the note)
  count_so.py N           so(3) to so(N), result in count_so.txt
searches/                 the searches of section 5: run.sh T (nodes T_2, T_3, T_4), run.sh regular (orbit (6) of sp(3)), program quiver_search.cpp, results in logs/
                          The trees for (4,1^6) and (4,2,1^4) of sp(5) were made with search/double of the package sp3_to_sp5_all_orbits: treeu with the bounds 10 10 3 and 8 8 1, then serx and post2.py
                          (logs/trees_sp5_*.log)
logs/                     outputs of the checks: orders through t^24 (sp(2), sp(3), sp(5)), t^32 (sp(4)), t^18 (sp(6)), t^8 (sp(7))
note/                     build.py makes the LaTeX file from note.tex.in, search.tex and the data above:  python3 build.py output.tex

Nothing here is a proof.  The series agree through the orders in logs/.
