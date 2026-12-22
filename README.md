# Coulomb quivers for nilpotent orbit closures of so(N)

Two notes, dated 20 December 2026 and revised on 22 December, with the scripts and logs behind every series
they quote.

| Note | Pages | Contents |
|---|---|---|
| [`coulomb/new_quivers_summary.pdf`](coulomb/new_quivers_summary.pdf) | 3 | *New Coulomb quivers with ordinary and non-simply laced edges: what works.* The quivers whose monopole formula reproduces the Hilbert series of a nilpotent orbit closure of so(N): the minimal orbits, the orbits (3,1^(2n-2)) of so(2n+1), (2^4,1) of so(9) and (2^4,1^3) of so(11). Each of the 12 rows gives the quiver, the flux sectors summed and the order checked. Section 4: a family whose Coulomb branch is a product of two orbit closures. Section 5: what was not found. |
| [`coulomb/monopole_formula_lattice.pdf`](coulomb/monopole_formula_lattice.pdf) | 7 | *The monopole formula and the flux lattice of the new quivers.* The formula, the nodes and dressing factors, the normal, non-simply laced, reduced and mixed edges, six rules for the flux sectors that may be summed, six worked examples, and what was checked. |

The LaTeX source of each note is next to its PDF.

## Status

These are agreements of Hilbert series to a finite order, not proofs, and a family is checked only for the
values of n shown in the table. Every row of the summary was recomputed at two flux cutoffs. The formula
note recomputes its examples with a second program written from the printed formulas.

## Conventions

- Nodes: `d_k` = SO(2k), `b_k` = SO(2k+1), `c_k` = Sp(k), `u_k` = U(k).
- A box `b_0` on `c_k` is one half-hypermultiplet; a box `c_1` on `d_k` is one hypermultiplet.
- The arrow of a non-simply laced edge points from the long node to the short node, and the weights of the
  long node are doubled in the edge term.
- The series are in powers of t with t^2 standing for Delta = 1.

## Layout

```
coulomb/
  new_quivers_summary.tex, .pdf        the list of quivers
  monopole_formula_lattice.tex, .pdf   the formula and the lattice
  code/
    ospdp.py                 evaluator: monopole formula for orthosymplectic quivers, function hs(...)
    newquivers_checks.py     recomputes every row of the summary        -> newquivers_checks.log
    formula_note/            checks of the formula note, one .log per script; see its README.txt
    summary_checks.py, mixed.py, product_family/
                             earlier scripts that formula_note/run_all.sh runs again
    refs.py                  reference series of the orbit closures (Weyl dimension formula)
```

## Running the checks

Python 3 with numpy is needed.

```
cd coulomb/code
python3 newquivers_checks.py            # rows 1 to 12, the controls and remark 2 (about half a minute)
python3 newquivers_checks.py products   # the product family of section 4 (about a quarter of an hour, 4 processes)
bash formula_note/run_all.sh            # every check of the formula note (about a quarter of an hour)
```

`newquivers_checks.py` prints to the terminal; `newquivers_checks.log` holds the output of the first two
commands. `run_all.sh` rewrites the `.log` files in `formula_note/`.

To rebuild a PDF, run `pdflatex` three times on its `.tex` file in `coulomb/`.

## Not included

The scripts and logs of the searches that found no quiver (section 5 of the summary) are not part of this
repository.
