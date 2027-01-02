Programs for the note connecting_quivers.pdf (From ordinary edges to double edges: how the quivers of one orbit closure are connected).
Python 3 with numpy and python-flint; check_S5.sh and check_D.sh also need g++.  The quivers are read from ../*/quivers.json (the lists of the earlier notes).  Times are for 4 cores.

FROM THE CHAIN (RULE 1) TO THE DOUBLE EDGE OR THE FORK (RULE 2)
  python3 check_two_twos.py       section 2: (2^2,1^(N-4)) and (3,1^(N-3)) of so(N), N=5..23.  Move 1 on every second chain node gives rule 2.
                                  For N<=13 it also counts the quivers of the lists that move 1 alone gives, with any marked nodes: 209 of 424 (10 s)
  python3 check_four_twos.py      section 3: (2^4,1^(N-8)) of so(N), N=9..20.  Every step replaces a piece of the quiver, and the end is compared with rule 2 (45 s)
  bash check_D.sh                 section 3: step D for 72 background fluxes through t^40, step D' for 50 through t^36 (check_D.cpp, check_D1.cpp; 5 s)
  python3 check_integral.py       section 4: chain step, left end, unitary step, K_2 and right end as integrals over Sp(k), numbers at t=1/4 (1 min)
  python3 check_integral_O.py     section 5: the integral of a Hall-Littlewood function of U(k) over O(k), k<=4, at t=1/4
  python3 check_leg.py            section 4: the piece R_k between the leg U(k) and its dual tail, zero flux.  R_3 is the series of C^2/E6 through t^40
  python3 check_E6.py             section 4: R_3 for ten pairs of fluxes that are related by the Weyl group of E6, through t^36 (10 s)

ALL CLOSURES (SECTION 6)
  python3 connect.py 0 10         so(5)-so(10), sp(3)-sp(6): 33 closures, 208 quivers      10 s     logs/connect_n_up_to_10.log
  python3 connect.py 11 13        so(11)-so(13): 14 closures, 309 quivers                  30 s     logs/connect_n_11_to_13.log
     Every quiver becomes its formula (lattice, 2 Delta, reflections).  The program applies the moves and compares the formulas up to linear changes of the fluxes.
     For every closure it prints the parts that moves 1 and 2 alone connect, and the result with all moves.  A third argument is the time in seconds for moves 1 and 2 alone (default 20).
     With 240 s:  (3,1^9) of so(12): moves 1 and 2 connect no. 1-2,4-80, and only no. 3 needs F6.   (3,1^10) of so(13): they connect no. 1-103, and only no. 104 needs F6.
  python3 sp_chains.py 3 4        sp(n): the chains of rule 1 written with ordinary nodes, and the basic moves from them to the quivers of the lists and of rule 2.  Also with argument 5 or 6 (30 s)
  python3 compare.py              number of nodes, visible Cartan charges and Higgs branch dimension of the quivers of every closure

THE MOVES
  moves.py            moves 1 and 2, also with double and triple edges (1', 1'', 2', 2'').  In the logs "1-" is move 1 from U(1) to Sp(1)
  links.py            the larger moves A1, A2, T1-T4, E1-E3, F5, F6, S1-S6, as replacements inside a quiver.  The old piece is found exactly, or an error is raised
                      E2 is not in the note: it is all steps D, then D' or the fork, and moves 1 and 2 on the legs, done at once
  chains.py           which larger moves are used for which closure, and the path for (2^4,1^(N-8)) of so(N) with E2
  normal_form.py, flevel.py, pieces.py, joined.py, load.py      formulas, comparison up to linear changes, shortest lists of basic moves

CHECKS OF THE MOVES
  python3 check_proofs.py         the closed formulas in the proofs of moves 1 and 2
  python3 check_basic_series.py   moves 1 and 2 with all kinds of edges, as series through t^40 (independent of the next program)
  python3 check_all_fluxes.py     all moves except S1, S5, D and D', for all background fluxes and all orders in t (levelsum.py), 10 s.  Names of single moves as arguments, for example 'E2, M=10' (1 min)
                                  "reflected" = with the common reflection of the O nodes, "W for U(r)" = exchange of two NS5 branes, "Tail_M" = the formula for the chain of so(M) that is used for E2.
                                  The last line uses a wrong charge on purpose and must be False.
  python3 check_S1.py             S1 through t^40, 13 background fluxes
  bash check_S5.sh                S5 through t^28, 8 background fluxes
  python3 check_T2.py             sp(n): the nodes Sp(1) and Sp(2) at a singular point are U(1) and SO(2)-Sp(1), exactly in t, for all fluxes up to 5 and 4
  python3 check_reflection.py     (2^2,1^(2n-4)) of sp(n), n=2..6: the reflection of the chain is a minus sign for the half-odd fluxes of rule 2 (1 min)
  python3 check_exchange.py       (3,2^2,1^m) of so(9), so(11), so(13): the reflection of the chain of rule 1 is the exchange of the two legs of rule 2 (20 s)
  python3 check_larger_N.py       (2^4,1^(N-8)) of so(N), N=12..18: T1, E2, A1 and basic moves lead from rule 1 to rule 2 (the same path as check_four_twos.py, in larger steps)
  python3 check_examples.py       nine quivers of three closures, (3^2) of so(6), (2^4,1^4) and (2^6) of so(12): the quivers of one closure have the same Hilbert series, exactly in t

All logs are in logs/.
