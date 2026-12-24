Higgs branch Hasse diagram of the quiver for the nilpotent cone of so(7)
Note: ../../so7_higgs_hasse.pdf. Python 3 with numpy and scipy. The scripts are those of ../hasse with the so(7) quiver.

bash run_all.sh runs every check and rewrites the logs (seconds).

higgsing.py     leaves, leftover quivers and minimal steps
vacua.py        explicit vacuum of the full theory on every leaf. Output: vacua_so7.log
hilbert.py      Hilbert series of Higgs branches as numerical integrals over the gauge group, small ranks
hs_fast.py      the same for large ranks
slices.py       small quiver of every step against its slice. Output: slices_so7.log
residual.py     python3 residual.py so7 0 1: Higgs branch of the theory on every leaf, with SO and with O nodes, against
                the slice to the nilpotent orbit inside the nilpotent cone. Output: residual_so7.log
closures.py     closure of every leaf against the closure of the nilpotent orbit of sp(3). Output: closures_so7.log
kp.py           leaves, lines and slices against Kraft and Procesi. Output: kp_so7.log
monopole.py     python3 monopole.py 16: Coulomb branch of the theory on every leaf against the orbits of so(7), exact
                coefficients through t^16. Output: monopole_so7.log
figures.py      draws the diagram and the table of steps from the data of higgsing.py and slices.py
make_note.py    writes the note: python3 make_note.py template.tex ../../so7_higgs_hasse.tex
check_tex.py    reads the drawing back from the .tex and compares it with the partitions:
                python3 check_tex.py ../../so7_higgs_hasse.tex
