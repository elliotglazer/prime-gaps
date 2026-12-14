"""Independent recurrence run on the final typeset records. Use after check.py."""
from fractions import Fraction as F
from math import ceil,floor
from check import txt,blocks,src,mixture,radii,re,levels,fields,E,Rp,Rq
from check import schedule,first,last
assert __debug__ and len(blocks)==282
assert all(end>previous and q>last_q and len(w)==82 and min(w)>=0 and min(w[-2:])>0
           for (end,q,w),(previous,last_q,_) in zip(blocks,[(3190,0,[])]+blocks[:-1],strict=True))
assert blocks[-1][0]==3477
a=[int(n) for l in txt.splitlines() if re.match(r'^\d+[−-]\d+ 4\d{5} ',l) for n in l.split()[1:]]
assert len(a)==81,(len(a),a[:2])
assert a[0]==400074 and a[-1]==428231
for index,example in ((1,first),(81,last)):
 value=a[index-1]
 expected=(schedule[index],value,F(value,2),0,10**6-F(3*value,2),F(3*value-10**6,2))
 assert example==' '.join(map(str,expected))
shells=fields(r'Put Y = (\.\d+), h = Y/(\d+), X′ = (\d+)h, X = ')
assert shells==('.286600','3477','3189')
Y,count,inner=F(shells[0]),int(shells[1]),int(shells[2])
constants=fields(r'D1 = 35Y \(([\d.]+)\)/34, Dq = max 1≤r≤(\d+) 35\(Y −zr\)qr, '
                 r'Dp = max 1≤r≤(\d+) [\x00-\x20]*(\.\d+)[\x00-\x20]*35X′ −33 max\((\.\d+), zr\)'
                 r'[\x00-\x20]*\+ 35\(X′ −zr\)\(1/pr −1\) \. The exponential series')
assert constants==('3.556',str(count),str(inner),'.694','.2133')
assert fields(r'The exponential series through degree 18 at ([\d.]+) exceeds 35 and through degree 6 at (\.\d+) exceeds 2\.')==(constants[0],constants[3])
parts=fields(r'Let Kx consist of (\d+)/(\d+) times this normalized mixture of actual squares plus '
             r'(\d+)/(\d+) times the unmarked component at radius (\.\d+)\. On products')
assert parts==('124','125','1','125','.0699')
weight,den,extra,den2,rad=map(F,parts)
assert weight+extra==den==den2
total,num,div,small,div2,kprinted=fields(
    r'Its exact value is (\d+)\. For j = 1, 2 form Lj = (\d+) (\d+)Tmix 3 X a=1 tarj a '
    r'\+ \((\.\d+)\)j (\d+) \. Then L1 = KP = (\d+/\d+) and L2')
assert (num,div,small,div2)==(parts[0],parts[1],parts[4],parts[3])
m=sum(w for _,w in mixture)
assert int(total)==m==999999999998
def power(j):
 return (sum(F(w,m)*weight*F(t,10000)**j for (_,w),t in zip(mixture[:3],radii,strict=True))+extra*rad**j)/den
kp=power(1)
assert kp==F(kprinted)==F(33537418276914897,124999999999750000)
D=[550808538222859167,625344697068963665,803723422765155538,1065134067272878168,1335845685298959493,ceil(10**18*(kp-power(2))/kp**2)]
def table(start,stop):
 assert txt.count(start)==1
 section=txt.split(start,1)[1]
 assert stop in section
 return section.split(stop,1)[0].split()
counts=[2990,4607,7480,21963,168233,1]
full=[*D[:5],ceil(10**18/kp)]
rows=[(f'C{i+1}' if i<5 else 'Terminal',str(counts[i]),str(n)) for i,n in enumerate(full)]
assert table("1018 times full price","The terminal entry")==[x for row in rows for x in row]
order=(1,4,2,5,3,6)
assert table("i\n1018di\ni\n1018di","The sixth entry")==[x for i in order for x in (str(i),str(D[i-1]))]
prices=[F(k,10**18) for k in D]
rates=fields(r'are Al = (.*?) The second branch occurs six times\.')
assert re.findall(r'\d+(?:\.\d+)?|\.\d+',rates)==(
 '3300 625 720 4 4 1 1230 1100 .0264 2 1 .0264 628 617 .1472 .2 2 2 .0264'.split())
d=[F(k-400000,10**6) for k in a];old=F(0);A=[];J=[]
for v in d:
 A.append(F(3300*625,720)*(v**4-old**4));old=v
 J.append(v*v*(1230-1100*min(v,F('.0264')))*(1 if v<=F('.0264') else F(628,617)*(F('.1472')/(F('.2')-2*v))**2))
cuts=[floor(t*count/(10**6*Y)) for t in (*schedule,*levels,1000000)]
assert cuts[-6:]==[6464,6478,6492,6520,6566,12131]
I=[0]*inner;Q=[0]*(cuts[0]-inner)
for b,(end,q,u) in enumerate(blocks):
 Q.extend([q]*(end-len(Q)))
 rho=F(Rq,q)-(F(Rq,blocks[b+1][1]) if b+1<len(blocks) else 0)
 w=[F(x,sum(u)) for x in u]; suff=[0]*82
 for j in range(80,-1,-1):suff[j]=suff[j+1]+floor(E*w[j]/J[j])
 N=0;V=[]
 for j in range(81):
  N+=ceil(E**2*A[j]/suff[j])
  V.append(ceil(F(E**2,E**2//N+floor(E*w[-1]/prices[0]))))
 V.extend(ceil(E*t/w[-1]) for t in prices)
 for j,v in enumerate(V):
  cost=ceil(v*rho)
  for ix in range(max(cuts[j]-end,0),min(cuts[j+1]-end,inner)): I[ix]+=cost
P=[Rp*E//(E+t) for t in I]+[0]*(count-inner)
assert (sum(P),sum(Q))==(3103179033958398815,20868669072882575)
real=[list(map(int,l.split())) for l in (src/'J3/lower/lean/hat35prices.dat').read_text().splitlines()]
assert [[p,q]for p,q in zip(P,Q,strict=True)]==real
step=Y/count
X=inner*step
d1=35*Y*F(constants[0])/34
dp=max((F(constants[3])*(35*X-33*max(F(constants[4]),i*step))
        +35*(X-i*step)*(F(Rp,p)-1),i+1) for i,p in enumerate(P[:inner]))
dq=max((35*(Y-i*step)*q/Rq,i+1) for i,q in enumerate(Q))
record=fields(r'D1 = (\d+/\d+)\. The maxima for Dq, Dp are attained at (\d+), (\d+), '
              r'respectively, with ⌈109Dq⌉= (\d+), ⌈109Dp⌉= (\d+)\.')
assert tuple(map(F,record))==(d1,dq[1],dp[1],ceil(10**9*dq[0]),ceil(10**9*dp[0]))
print('81 thresholds and all 3477 pairs verified from extracted PDF.')

