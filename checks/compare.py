"""Read original certificate data separately and compare all 17 baseline columns."""
import csv,sys
from pathlib import Path
def read(p):
    with open(p,newline="") as f:return list(csv.DictReader(f))
base=read(sys.argv[1])
new=read(sys.argv[2])
assert __debug__ and len(base)==len(new)==478 and len(base[0])==17
assert all(all(x[k]==y[k] for k in x) for x,y in zip(base,new))
print("Compared 478 rows and all 17 shared columns.")
