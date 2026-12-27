"""Import path of all scripts here: this folder, search/ and note/, then the neighbouring folders whose programs are reused (so8_all.py, jm.py, signed_perm.py, canon.py,
forms.py from so8_all_orbits, copies.py and hits.py from fine_fluxes, so7_refined.py from so7_all_orbits)."""
import os,sys
HERE=os.path.dirname(os.path.abspath(__file__)); CODE=os.path.dirname(HERE)
for _x in [HERE]+[os.path.join(HERE,y) for y in ('search','note')]+[os.path.join(CODE,y) for y in ('so8_all_orbits','so8_all_orbits/search','fine_fluxes','so7_all_orbits')]:
    if _x not in sys.path: sys.path.append(_x)
