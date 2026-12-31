"""Import path of all scripts here: this folder, search/ and note/, then ../so5_to_so11_all_orbits with everything it uses, and ../nonspecial_orbits (rule.py)."""
import os,sys
HERE=os.path.dirname(os.path.abspath(__file__)); CODE=os.path.dirname(HERE); OLD=os.path.join(CODE,'so5_to_so11_all_orbits')
for _x in [HERE]+[os.path.join(HERE,y) for y in ('search','note')]+[OLD]:
    if _x not in sys.path: sys.path.append(_x)
import paths
sys.path.append(os.path.join(CODE,'nonspecial_orbits'))
