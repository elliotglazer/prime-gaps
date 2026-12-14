from fractions import Fraction as F
from math import factorial,isqrt
from pathlib import Path
def root(x):
    return F(1+isqrt(x.numerator*10**24//x.denominator),10**12)
def expup(x):
    assert 0<=x<11
    return sum(x**k/factorial(k) for k in range(60))+2*x**60/factorial(60)
def data():
    raw=iter(Path('hat35.dat').read_text().splitlines())
    scale=int(next(raw).split()[0]);profiles=[]
    for i in range(2):
        pts=[]
        for j in range(int(next(raw))):
            t=[F(int(u),scale) for u in next(raw).split()];pts.append((t[0],t[1:]))
        profiles.append(pts)
    A,B=profiles
    assert A[0][0]==B[0][0] and set(x for x,_ in B[:-1])<=set(x for x,_ in A)
    grid=sorted(set(x for p in profiles for x,_ in p))
    def value(p,s,t):
        for (u,f),(v,g) in zip(p,p[1:]):
            if u<=s and t<=v:
                return [max(abs(x+(y-x)*(z-u)/(v-u)) for z in (s,t)) for x,y in zip(f,g)]
        assert s>=p[-1][0] or t<=p[0][0]
        return [F(0)]*4
    totals=[[F(0)]*4 for _ in range(4)]
    for s,t in zip(grid,grid[1:]):
        fv=value(A,s,t)
        # exact difference via the fixed common sub-grid
        def linear(p,z):
            if t>p[-1][0]:return [F(0)]*4
            for (u,f),(v,g) in zip(p,p[1:]):
                if u<=s and t<=v:return [x+(y-x)*(z-u)/(v-u) for x,y in zip(f,g)]
            assert False
        rr=[[x-y for x,y in zip(linear(A,z),linear(B,z))] for z in (s,t)]
        rv=[max(map(abs,col)) for col in zip(*rr)]
        y=expup(34*t)
        for i,m in enumerate([fv,rv,fv,rv]):
            for j,v in enumerate(m):totals[i][j]+=(t-s)*v*v*(y if i<2 else 1)
    for i,t in enumerate([390,320,10,5]):
        z=sum(map(root,totals[i]));print(i,float(z),'guard',t);assert z<t
def extra():
    q=lambda x:F(str(x))
    A=q('.2866')/164
    # Integral of g^2 on [0,.59] using log(1+.59/A)<6.
    assert sum(F(6)**j/factorial(j) for j in range(20))>1+q('.59')/A
    assert int(Path('hat35.dat').read_text().split()[2])>12*10**15
    assert 576*(A+2*q('.018')*A*6+q('.018')**2/12)<q('1.25')
    assert sum(q('.70')**j/factorial(j) for j in range(8))>2
    ends=[18,33,47,62,77,93,110,135,148]
    H=[-22178,-33413,-13695,-7615,-2040,-57,0,0,0]
    L=[1199,5083,7039,6487,5601,4808,3552,2939,1042]
    low=F(28939*34,10**6)
    L=[x+y*low for x,y in zip(L,H)]
    def tv(x):
        f=[F(b)/(1000*(r-l)) for b,l,r in zip(x,[0]+ends,ends)]
        w=[abs(b-a) for b,a in zip(f,f[1:]+[0])]
        assert sum(w)<q('3.23')
        return sum(x*y/1000 for x,y in zip(w,ends))
    a,b=map(tv,[L,H]);m=F(17,10)*F(5,4)
    assert m*a<q('.30') and m*b<q('.25')
    assert m*F(35,8)*a*a<q('.175') and m*F(35,8)*b*b<q('.125') and m*F(35,8)*a*b<q('.15')
    assert F(35*34,2)*F(28939,10**6)**2-F(9998+35*6519,10**6)==q('.260129103995')
    assert (q('.00126')/q('.14825'))**11/(11*(1-q('.00126')/q('.14825')))<q('1e-23')
    print('whole variation and jump guards passed')
data();extra()
