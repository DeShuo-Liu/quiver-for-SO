"""Inputs of the search programs, from ../covers.json and ../numerators.json: t/T<D>.txt (name, coefficients of t^0, t^2, t^3, t^4 of every closure and cover of rank D) and d/<orbit>.t
(coefficients of t^0, t^2, ..., t^24 of the closure).  usage: python3 targets.py"""
import json,os,sys
from math import comb
HERE=os.path.dirname(os.path.abspath(__file__)); TOP=os.path.join(HERE,'..')
C=json.load(open(TOP+'/covers.json')); S=json.load(open(TOP+'/numerators.json')); T={}
os.makedirs(HERE+'/t',exist_ok=True); os.makedirs(HERE+'/d',exist_ok=True)
for k,v in C.items(): T.setdefault(v['D'],[]).append('%s 1 %d %d %d'%(k,v['tseries'][2],v['tseries'][3],v['tseries'][4]))
for D,L in T.items(): open(HERE+'/t/T%d.txt'%D,'w').write('\n'.join(L)+'\n')
for k,(D,N) in S.items(): open(HERE+'/d/%s.t'%k,'w').write(k+' '+' '.join(str(sum(N[j]*comb(2*D-1+i-j,i-j) for j in range(min(i,len(N)-1)+1))) for i in range(13))+'\n')
print(len(C),'closures and covers in',len(T),'files t/,',len(S),'files d/')
