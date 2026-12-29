"""Cross-check all reported summaries using exact rational comparisons."""
import csv,sys
from fractions import Fraction as F
from statistics import median
from collections import Counter
from pathlib import Path
p=Path(sys.argv[1]) if sys.argv[1:] else Path(__file__).resolve().parents[1]/'results'
def rows(name):
    with open(p/(name+'.csv')) as src:
        yield from csv.DictReader(src)
if __name__=='__main__':
    assert __debug__
    L=list(rows('paths'));T=list(rows('thresholds'));C=list(rows('constants'))
    assert len(C)==len(L)==478 and len(T)==55951
    assert len(set(r['image'] for r in L))==37 and len(set(r['model'] for r in L))==20
    assert Counter(int(r['rank']) for r in L)=={31:112,47:97,63:269}
    assert sum(int(r['rank']) for r in L)==24978
    assert Counter((r['witness'],int(r['depth'])) for r in L)=={('adjacent',0):386,('adjacent',2):80,('adjacent',4):12}
    assert all(F(r['lower'])-F(r['rest'])>F(1,100000) and F(r['upper'])-F(r['lower'])<F(1,10**6) for r in L)
    assert all(int(r['last_e50'])>94*int(r['epsilon_e50']) and int(r['gap_e50'])>4764*int(r['epsilon_e50']) for r in L)
    for side in ('lower','upper'):
        z=[F(r[side]) for r in L]
        print(side,*[round(float(s),9) for s in (min(z),median(z),max(z))])
        assert [round(10000*(s-1)) for s in (min(z),median(z),max(z))]==[116,967,4038]
    for shift,target in [(0,(43,132,6,26)),(2,(120,293,24,91)),(4,(262,440,74,213)),(8,(466,475,342,456))]:
        tests=[r for r in T if int(r['shift'])==shift]
        actual=tuple(sum(r[a+'_min']==r[a+'_max'] for r in tests if int(r['factor'])==f) for f in (10,100) for a in ('old','new'))
        assert actual==target
        print('shift',shift,actual)
    for f,n in zip((2,4,10,20,100,1000,10000),(4,7,12,17,31,47,56)):
        v=[r for r in T if r['k']=='38' and int(r['factor'])==f]
        assert len(v)==478 and all(r['new_min']==r['new_max'] for r in v)
        w=[int(r['new_min']) for r in v]
        assert median(w)==n
        print('factor',f,'min, median, max',min(w),n,max(w))
    print('All numerical statements checked above passed.')
