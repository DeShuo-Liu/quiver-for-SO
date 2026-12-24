Higgs branch Hasse diagrams of the quivers for the nilpotent cones of so(9) and so(8)
Note: ../../so9_so8_higgs_hasse.pdf. Python 3 with numpy and scipy.

bash run_all.sh runs every check and rewrites the logs (under a minute).

higgsing.py     leaves, leftover quivers and minimal steps, from the rule in section 2 of the note
vacua.py        explicit vacuum of the full theory on every leaf: F- and D-terms, massless vectors and
                hypermultiplets with their charges. Argument so9 or so8. Output: vacua_so9.log, vacua_so8.log
hilbert.py      Hilbert series of Higgs branches as numerical integrals over the gauge group, small ranks
hs_fast.py      the same for large ranks
slices.py       small quiver of every step against its slice. Output: slices.log
residual.py     Higgs branch of the theory on every leaf, with SO and with O nodes, against the slice to the
                nilpotent orbit inside the nilpotent cone. Arguments: name part nparts. Output: res_*.log
closures.py     closure of every leaf against the closure of the nilpotent orbit. Output: closures.log
                (3^2,1^2) of sp(4) differs, because its closure is not normal
kp.py           leaves, lines and slices against Kraft and Procesi. Output: kp.log
figures.py      draws both diagrams and the table of steps from the data of higgsing.py and slices.py
make_note.py    writes the note: python3 make_note.py template.tex ../../so9_so8_higgs_hasse.tex
check_tex.py    reads the drawings back from the .tex and compares them with the partitions:
                python3 check_tex.py ../../so9_so8_higgs_hasse.tex
