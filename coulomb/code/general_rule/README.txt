One rule for the Coulomb quivers of all nilpotent orbit closures of so(N) and sp(n).      Note: ../../general_quiver_rule.pdf

quiver.py     the rule.     python3 quiver.py so 5,2,2,1        one orbit
                            python3 quiver.py sp all 6          all orbits of sp(6)

Tests (each takes less than about a minute).  The C++ programs are compiled at the first call; set BUILD=folder to put them somewhere else.
python3 test_old_rules.py 28 8                                                same quivers as the two longer rules in ../nonspecial_orbits and ../sp2_to_sp7_chains
python3 test_series.py 10 exact/so5_to_so13.json                              Hilbert series of the chains against the exact orbit series, through t^20
python3 test_series.py 12 exact/so14.json exact/so15.json exact/so16.json     the same through t^24
python3 ../sp2_to_sp7_chains/check_chains.py 8 6 3                            sp(8) through t^6 with all charges (about 4 minutes);  "7 10 5" is sp(7) through t^10.  logs/sp*.log
python3 test_corners.py so 3 13 ;  python3 test_corners.py sp 2 14            section 4 (a): blocks of a random matrix of the orbit            (needs python-flint)
python3 test_matrix.py 3 13 ;  python3 test_entries.py                        section 4 (b), (c): the matrix built from the quiver data        (needs python-flint)
python3 test_covers.py N 9                                                    section 4 (f): functions on T*(SO(N)/P).  logs/test_covers.log for N = 5..12
python3 test_rank1.py                                                         (3,1^(N-3)), where neighbouring Sp(1)[2] nodes occur, through t^240
python3 test_energy.py                                                        section 3: the formula for 2 Delta
python3 test_special.py                                                       special orbits and alternating chains

proof_details.md   derivations behind section 4 of the note

exact.py      python3 exact.py so 14 out.json    exact series of all orbits from the resolution of the closure, without a quiver (this made exact/so14.json, so15.json, so16.json; exact/so5_to_so13.json is from the earlier notes)
series.py     calls so_series.cpp (monopole formula of an so(N) chain), orbit_series.cpp (exact orbit series), cotangent_series.cpp (exact series of T*(SO(N)/P))
