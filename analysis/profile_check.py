import csv
from collections import defaultdict
from statistics import mean
groups=defaultdict(dict)
with open('bands.csv') as f:
 for r in csv.DictReader(f):
  b=int(r['band'])
  if 800<=b<2200:
   groups[r['month'],r['control']][b]=float(r['upset'])
assert len(groups)==30
rising=positive=0
for key,g in sorted(groups.items()):
 assert sorted(g)==list(range(800,2200,200))
 y=[g[b] for b in sorted(g)]
 slope=sum((2*i-6)*v for i,v in enumerate(y))/112
 rising+=all(a<b for a,b in zip(y,y[1:]))
 positive+=slope>0
print('Positive fitted slopes',positive,'strictly rising profiles',rising)
assert (positive,rising)==(30,9)
