"""Check local quadrature and analytic majorants under the manuscript's domains."""
from check_fourier import F,root,isolate,factorial,exp,grid,pi
H=root
D=10**18
data=(H/'hat35gauss.dat').read_text().splitlines()
assert (H/'hat35gauss.dat').read_bytes()==(H.parent/'J3/lower/lean/hat35gauss.dat').read_bytes()
first=data.index('20')+1
values=(H/'mark35leg.dat').read_text().splitlines()
assert len(values)==20
for l,row in enumerate(values):
    x0,w0=map(int,data[first+l].split())
    x,w=isolate(20,x0,w0)
    p=[1,x]
    for k in range(1,19):
        p.append(((2*k+1)*x*p[-1]-k*p[-2])/(k+1))
    for j,(c,y) in enumerate(zip(map(int,row.split()),p,strict=True)):
        assert abs(D*y-c)<=(1+j*j)
        assert abs(grid(w0)*c/D**2-w*y)<w*grid('1e-11')
print('400 Legendre samples and unscaled weights enclosed at true nodes')

# Band jumps and resulting weighted variation bounds.
a=[0,18,33,47,62,77,93,110,135,148]
l=[1199,5083,7039,6487,5601,4808,3552,2939,1042]
h=[-22178,-33413,-13695,-7615,-2040,-57,0,0,0]
def bands(b):
    v=[F(z)/(1000*(y-x)) for x,y,z in zip(a[:-1],a[1:],b,strict=True)]+[0]
    jump=[abs(x-y) for x,y in zip(v,v[1:])]
    assert sum(jump)<F('3.23')
    return sum(t*y for t,y in zip(jump,a[1:]))/1000
f=bands([x+34*y*F(28939,10**6) for x,y in zip(l,h)])
v=bands(h)
assert f<F('.136') and v<F('.115')
amp=F('1.7')*F('1.25')
for x,y in zip([f,v,F(35,8)*v*v,F(35,8)*f*f,F(35,8)*f*v],['.30','.25','.125','.175','.15']):
    assert amp*x<F(y)
Y=F('.2866')
rho=F('.14825')
T=F('.29325')
def exp_low(x):
    return sum(x**j/factorial(j) for j in range(25))
assert T/rho<exp_low(F('.7'))
assert 1+F('.59')*164/Y<exp_low(F(6))
assert 24**2*(Y/164*(1+2*F('.018')*6)+F('.018')**2/12)<F('1.25')
assert 2*24**2*(Y/164+F('.018')**2*rho)<F('2.2')
print('five mass majorants and auxiliary integrals verified')

# Arithmetic implications of the ellipse bounds in the text.
S=F('4.8')
assert F('.00501')*(S-1/S)/4<F('.00576')
assert max(d*(S+1/S-2)/4-start for start,d in
           [(0,F('.002')),(F('.002'),F('.003')),(F('.005'),F('.00501'))])<F('.001505')
assert 190**2*9**2*1100*24<10**11
assert F('.294')*4*10**11*S**(-40)/(1-1/S)<F('1e-16')
assert F('.15')/rho*F('1.85')*F('8.5')*6*9*F('3.5')*F('2.2')<6800
assert 6800*5+210+1200<50000
err=F('.592')*(4*50000*F(1,8)**20/F(7,8)+F('1e-16'))+90*F('1e-16')
assert err<F('2e-13')
print('integrated local error given ellipse suprema',float(err))

# Check the numerical majorants used on the two families of ellipses.
# For Re z >= s - delta and s>=0, bound g by a multiple of W(s).
def shape(delta):
    return exp(grid('6.5')*delta)/(1-164*delta/grid('.2866'))
def angular(delta):
    t=(grid('.01')+delta)/(grid('.01')-delta)
    return (5*t**3+3*t)/2
d=grid('.001505')
assert 24*shape(d)<190 and angular(d)<9
assert exp(34*d+2*pi*191*grid('.00576'))<1100
q=grid('.001532')
assert shape(q/2)<grid('1.85') and shape(q)<grid('8.5')
assert angular(q/2)<6 and angular(q)<9
assert exp(34*q/2+pi*191*grid('.001969'))<grid('3.5')
assert 24*(F('.982')/(1+164*F('.146')/Y)+F('.018'))<1
assert F('.15')*4*4*F('3.5')*24<210
assert 24*shape(q/2)<45 and 45**2*6**2*F('.016')<1200
assert F('.149')**2/16<F('.0015') and F('.0015')*F('10.44')<F('.016')
assert F('3.23')**2<F('10.44')
lo=F('.144');hi=F('.301');sp=F('.006')
assert 1/lo<7 and (hi-rho)**2+sp**2<F('.153')**2
assert hi/rho<exp_low(F('.75')) and rho/lo<exp_low(F('.75'))
assert F('.75')+sp/lo<F('.8')
assert hi*F('1.8')+F('.153')<F('.71')
assert hi**2*F('1.8')+2*hi*F('.153')+F('.153')*(hi+rho)/2<F('.33')
for L,B,P,C,limit in [('1.8','.71','.33','7',24),('1','.15','.0225','0',5)]:
    L,B,P,C=map(F,[L,B,P,C])
    assert F('3.23')*F('1.5')*L<limit
    assert F('10.44')*(F('.149')*F('1.125')*L+B+F('.0015')*C)<limit
    assert F('10.44')*(F('.037')*B+P/4)<limit
print('ellipse shape and row majorants verified under the stated domains')

# Close the domain check in marked:ellipse. All real tests below are
# affine on the open cell. Units in the loop are millionths, doubled for
# row endpoints. r=0 denotes a fixed start, otherwise u=(r-q)/2.
assert [1000*x for x in (2*(T-rho),2*rho)]==[290,F('296.5')]
assert F('.001')*(8+F(1,8)-2)/4<F('.001532')
assert F('.001')*(8-F(1,8))/4<F('.001969')
ext=F('.00501')*(S+1/S-2)/4
assert rho-ext>lo and (T+ext)**2+F('.00576')**2<hi**2
assert F('.001532')<min(F('.01'),Y/164,10*Y)
count=short=0
for cell in range(296):
    starts=set()
    for x in a[1:]:
        if cell<x: starts.update((0,x))
        for y in a[1:]:
            d,total=abs(x-y),x+y
            if cell<total:
                starts.update((0,total))
                if cell<d: starts.add(d)
                if total-cell>290: assert x==y==148 and cell<6
    assert starts
    for r in sorted(starts):
        assert r==0 or r>=cell+1
        # The cap switch is at a cell edge. Half-slopes of the mean
        # follow from those at u and T, by affine interpolation.
        second=(r-cell<=290)
        if not second: assert r==296 and cell<6
        short+=int(not second)
        count+=1
        for qreal in (cell*1000-1532,(cell+1)*1000+1532):
            u=(r*1000-qreal) if r else 0
            im=1969 if r else 0
            assert u*u+im*im<(2*149000)**2
            assert u>=-1532 and u+2*qreal>=-3064
            if r:  # negative line at the sum of the tops
                assert u+2*qreal>=-1532 and u+qreal>0
            end=u+2*148250 if second else 2*293250
            assert end>=2*148250-1532 and end+2*qreal>=2*148250-3064
            if not second:
                assert u>2*144000 and (end-u)**2+im**2<(2*150000)**2
            else:
                assert min(end,end+2*qreal)>2*146000
                assert (2*293250-end)**2+im**2<(2*150000)**2
                # Endpoint bounds for w on the logarithm segment.
                w=2*293250-u
                assert w>2*144000 and w*w+im*im<(2*301000)**2 and im<2*6000
assert short==6
print('296 displacement cells,',count,'distinct cell/start cases,',short,'short, ellipse domain inequalities verified')

# Series remainder and arithmetic checks.
def atan(x):
    s=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(23))
    return s-x**47/47,s
a,b=atan(F(1,5));c,d=atan(F(1,239))
p=F('3.14159265358979323846')
assert p-F('1e-18')<16*a-4*d<16*b-4*c<p+F('1e-18')
assert 2*F(1,2)**26/factorial(26)<F('1e-32')
x=F('.34')
assert 2*x**61/(61*(1-x*x))<F('1e-28')
x=F('.00126')/rho
assert x**11/(11*(1-x))<F('1e-23')
u=F(1,2**53)
def gamma(n):return n*u/(1-n*u)
assert gamma(5001)<F('6e-13') and gamma(200)<F('3e-14')
# Complex product error relative to the exact b times the exact unit phase.
r=F('2e-15')
mul=r+2*gamma(2)*(1+r)
stage=mul+u*(1+mul)
assert stage<F('4e-15') and (1+stage)**10*(1+u)-1<F('5e-14')
print('series remainders, gamma and radix-2 allowances fit')
