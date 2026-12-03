from fractions import Fraction
from pathlib import Path
import random

w = Path(__file__).resolve().parent
rng = random.Random(6023)
x = list(range(1,121))
datasets = [
 ("line",x,[2*v+1 for v in x]),
 ("ties",[i for i in range(1,61) for _ in range(2)],[2*i+d for i in range(1,61) for d in [0,.25]]),
 ("duplicates",[i for i in range(1,61) for _ in range(2)],[2*i for i in range(1,61) for _ in range(2)]),
 ("nearly_tied",x,[2*v+(v%3)*1e-13 for v in x]),
 ("near_minus_one",x,[-v+(v%3)*1e-13 for v in x]),
 ("random",x,[2*v+rng.gauss(0,1) for v in x]),
 ("translated",[1e12+v for v in x],[2e12+2*v+rng.gauss(0,1) for v in x]),
 ("rounding_witness",[1.,4.,7.],[-.9999999999999,-3.9999999999999,-6.9999999999999]),
 ("mixed_witness",[1.,7.,8.,10.,12.,15.,20.,30.],[-.9999999999999,-6.9999999999999,5.,13.,22.,25.,55.,61.]),
 ("small_ties",[0,0,1,1,1,2,3,4],[0,1,2,2,3,3,8,7]),
]
def vector(xs):
 return 'c('+','.join(repr(float(v)) for v in xs)+')'
rows = []
for name,x,y in datasets:
 xx=list(map(Fraction,x)); yy=list(map(Fraction,y))
 slopes=sorted((yy[j]-yy[i])/(xx[j]-xx[i]) for i in range(len(x)) for j in range(i+1,len(x)) if xx[j]!=xx[i])
 ks=list(range(1,len(slopes)+1)) if len(x)<=8 else sorted(set(max(1,round(len(slopes)*p)) for p in [.01,.25,.5,.75,.99]))
 expected=[float(slopes[k-1]) for k in ks]
 thresholds=sorted(set([-1.,0.,1.5,2.]+expected))
 below=[sum(s<Fraction(t) for s in slopes) for t in thresholds]
 equal=[sum(s==Fraction(t) for s in slopes) for t in thresholds]
 vertical=sum(xx[i]==xx[j] and yy[i]!=yy[j] for i in range(len(x)) for j in range(i+1,len(x)))
 rows.append('list(name="'+name+'",x='+vector(x)+',y='+vector(y)+',ranks='+vector(ks)+',expected='+vector(expected)+',thresholds='+vector(thresholds)+',below='+vector(below)+',equal='+vector(equal)+',finite='+str(len(slopes))+',vertical='+str(vertical)+')')
(w/'exact-ranks.R').write_text('cases <- list(\n'+',\n'.join(rows)+'\n)\n')
print('Generated exact Fraction oracle for',len(rows),'bounded datasets')
