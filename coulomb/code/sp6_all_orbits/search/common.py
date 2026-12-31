"""paths of the search programs of ../../sp3_to_sp5_all_orbits, with the closures and covers of sp(6) added to their targets"""
import os,sys,json
HERE=os.path.dirname(os.path.abspath(__file__)); TOP=os.path.join(HERE,'..'); OLD=os.path.join(HERE,'..','..','sp3_to_sp5_all_orbits','search')
sys.path[:0]=[TOP]+[os.path.join(OLD,x) for x in ('exact','gauge','double')]
import gqpy
gqpy.COV.update({k:dict(v,series=v['tseries'][::2]) for k,v in json.load(open(os.path.join(TOP,'covers.json'))).items()})
