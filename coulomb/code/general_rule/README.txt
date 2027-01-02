Rules for the Coulomb quivers of the nilpotent orbit closures of so(N) and sp(n).      Note: ../../general_quiver_rule.pdf

quiver.py     rule 1 (a chain for every orbit) and rule 2 (the quivers of U nodes, with double edges)      python3 quiver.py so 5,2,2,1        one orbit
                                                                                                          python3 quiver.py sp all 6          all orbits of sp(6)
mixed.py      section 4: the quivers that mix the two rules                                                python3 quiver.py so 3,1,1,1,1 mixed

The C++ programs are compiled at the first call; set BUILD=folder to put them somewhere else.

Tests of rule 1 (each takes less than about a minute)
python3 test_old_rules.py 28 8                                                same quivers as the two longer rules in ../nonspecial_orbits and ../sp2_to_sp7_chains
python3 test_series.py 10 exact/so5_to_so13.json                              Hilbert series of the chains against the exact orbit series, through t^20
python3 test_series.py 12 exact/so14.json exact/so15.json exact/so16.json     the same through t^24
python3 ../sp2_to_sp7_chains/check_chains.py 8 6 3                            sp(8) through t^6 with all charges (about 4 minutes);  "7 10 5" is sp(7) through t^10.  logs/sp*.log
python3 test_corners.py so 3 13 ;  python3 test_corners.py sp 2 14            section 6 (a): blocks of a random matrix of the orbit            (needs python-flint)
python3 test_matrix.py 3 13 ;  python3 test_entries.py                        section 6 (b), (c): the matrix built from the quiver data        (needs python-flint)
python3 test_covers.py N 9                                                    section 6 (f): functions on T*(SO(N)/P).  logs/test_covers.log for N = 5..12
python3 test_rank1.py                                                         (3,1^(N-3)), where neighbouring Sp(1)[2] nodes occur, through t^240
python3 test_energy.py                                                        section 5: the formula for 2 Delta
python3 test_special.py                                                       special orbits and alternating chains

Tests of rule 2 and of the mixed quivers (sections 3 and 4).  "All orders" means equal values at two points of the field with 2^61-1 elements.
python3 test_folded.py so 5 13 ;  python3 test_folded.py sp 2 7               rule 2 against the exact orbit series, all orders.  "so 14 16" takes about 4 minutes and 9 GB, six of its orbits are too large
python3 test_mixed.py so 6 15 ;  python3 test_mixed.py sp 3 9                 all mixed quivers against the exact orbit series, all orders
python3 test_lists.py                                                         all 440 quivers with a double or triple edge in the four lists (../so5_to_so11_all_orbits, ...): which rule gives them, and the 16 that no rule gives
python3 test_steps.py 16 8                                                    section 4: the parts that can be exchanged for each other are equal, through t^32
python3 test_corner_gl.py so 5 13 ;  python3 test_corner_gl.py sp 2 6         section 3: the roots of p_i for a random matrix of the orbit   (needs python-flint)

proof_details.md   derivations behind sections 3, 4 and 6 of the note

exact.py      python3 exact.py so 14 out.json    exact series of all orbits from the resolution of the closure, without a quiver (this made exact/so14.json, so15.json, so16.json; exact/so5_to_so13.json is from the earlier notes)
series.py     calls so_series.cpp (monopole formula of an so(N) chain), orbit_series.cpp (exact orbit series), cotangent_series.cpp (exact series of T*(SO(N)/P))
allorders.py  calls allorders.cpp (monopole formula of a tree quiver at two points of the field, no cutoff on the fluxes; ../so12_so13_all_orbits/allords.cpp with the exchange of two legs)
heighttwo.py  exact series of the orbits of height two from the decomposition of their functions into representations
normal_form.py  tells whether two quivers have the same monopole formula up to a linear change of the fluxes
