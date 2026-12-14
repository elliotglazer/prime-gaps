from fractions import Fraction as F
from pathlib import Path
import sys
def interval(t):
   x,r=map(F,t.split('+-'))
   assert r>=0
   return x-r,x+r
def upper(t):
   # displayed J3 output, worst outward decimal conversion at display precision
   return interval(t)[1]+F('0.0000001')
L=Path(sys.argv[1]).read_text().splitlines()
def line(s,src=L):
    a=[x for x in src if x.startswith(s)]
    assert len(a)==1,(s,a)
    return a[0]
def lower(t):
    x,r=map(F,t.strip().split(' +/- '))
    assert r>=0
    return x-r-F('1e-16')
pre=lower(line('pre ')[4:])
assert pre>F('-.00886605')
assert F(line('price mass ').split()[-1])+F('1e-18')<F('.000000223')
assert pre-F('.000000223')>F('-.008867')
j=L.index('ppm columns FI UI JI FO')
a,b,c,d=map(upper,L[j+1:j+5])
assert a<F('5.58534') and b<F('10.862') and c<F('2.52017') and d<F('5.15481')
sx,sy=map(F,line('erasure sup ').split()[-2:])
assert sx+F('1e-8')<F('4.2') and sy+F('1e-8')<F('2.1')
sv,su=map(upper,line('SF SU ppm ').split()[-2:])
assert sv<F('21.381') and su<F('.4061')
assert F(line('adjoints ppm ').split()[6])<F('487.386')
M=Path(sys.argv[2]).read_text().splitlines()
assert line('signed guards passed',M)
assert lower(line('C ',M)[2:])>F('.0097398')
assert F(line('tails ',M).split()[-1])<F('.000129')
assert F('.0097398')-F('.000130')>F('.009600')
A=[0,2,6,8,12,18,20,26,30,32,36,42,48,50,56,62,68,72,78,86,90,96,98,102,110,116,120,128,132,138,140,146,152,156,158]
assert A==sorted(set(A)) and len(A)==35 and A[-1]-A[0]==158
for p in (2,3,5,7,11,13,17,19,23,29,31):
    assert len({t%p for t in A})<p
margin=9600-8867-F('487.386')
assert margin>0
print('158 candidate margin exceeds',float(margin),'ppm.')
