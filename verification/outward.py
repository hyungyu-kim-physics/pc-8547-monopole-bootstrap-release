"""Instrument a disposable in-memory copy of the primary arithmetic kernel.
Run from the extracted certificates/work/primal directory."""
from pathlib import Path
import sys
s=Path('check.py').read_text()
assert s.count('assert e+z<1')==1
s=s.replace('assert e+z<1', '''assert e+z<1
 if N==13 and d==F(221,200):
  assert e<F(177,10**9) and z<F(348,100000)
  assert z/(1-e)<F(3481,10**6)
  print("Exact correction below 3481/1000000")''')
sys.argv=['check.py','P13.json']
exec(compile(s,'check.py','exec'))
