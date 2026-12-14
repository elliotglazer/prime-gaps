"""Bind operative masks, profiles and probe constants to frozen inputs."""
from fractions import Fraction as F
from pathlib import Path
import re

root = Path(__file__).resolve().parents[1]/'.'
team = root/'computations/team/H32/gap158-v1/sources/team'
h32 = team/'H32'
lean = team/'J3/lower/lean'
paper = root/'manuscript'


def compact(p):
    return ''.join(p.read_text(encoding='utf8').split())


def only(s,pat):
    hits=re.findall(pat,s)
    assert len(hits)==1,pat
    return hits[0]


def vector(s,pat):
    return list(map(int,only(s,pat).split(',')))


def probes(s):
    ends=vector(s,r'\(a_1,\\ldots,a_9\)=10\^\{-3\}\(([\d,]+)\)')
    L=vector(s,r'10\^6l&=\(([-\d,]+)\)')
    H=vector(s,r'10\^6h\^\*&=\(([-\d,]+)\)')
    v=F(only(s,r'V=(-\.\d+)\+\\sum_iL_i'))
    assert len(ends)==9 and len(L)==len(H)==10
    assert 'k=35' in s and r'\rho=.148250' in s
    cpp=compact(h32/'mark35local.hpp')
    py=compact(h32/'mark35guards.py')
    for c,p,n in [('ends','ends',ends),('l','L',L[1:]),('h','H',H[1:])]:
        assert vector(cpp,c+r'\[9\]=\{([-\d,]+)\}')==n==vector(py,p+r'=\[([-\d,]+)\]')
    assert H[0]==28939 and L[0]==-6519 and v==F('-.009998')
    assert 'g[i]*34*28939/1000000' in cpp and 'low=F(28939*34,10**6)' in py
    assert 'F(9998+35*6519,10**6)' in py
    c=v+35*F(L[0],10**6)+595*F(H[0],10**6)**2
    assert c==F('.260129103995') and r'(h_0^*)^2=.260129103995' in s
    for p in [h32/'mark35prod.cpp',h32/'mark35guards.py',h32/'mark35err.py',Path(__file__).with_name('check_marked.py')]:
        assert '.260129103995' in compact(p)
    amps=[F(l,10**6)+34*F(H[0]*h,10**12) for l,h in zip(L[1:],H[1:])]
    assert 'f[i]=B(l[i])/t+g[i]*34*28939/1000000' in cpp
    assert 't=1000*(ends[i]-(i?ends[i-1]:0))' in cpp
    assert 'L=[x+y*lowforx,yinzip(L,H)]' in py
    for i,amp in enumerate(amps):
        d=ends[i]-(ends[i-1] if i else 0)
        assert d>0
        assert amp/F(d,1000)==F(L[i+1],1000*d)+F(H[i+1],1000*d)*34*F(H[0],10**6)
    top1=max(F(a,1000) for a,x in zip(ends,amps) if x)
    top2=max(F(a,1000) for a,x in zip(ends,H[1:]) if x)
    delta=F('.0001')
    assert top1+delta<F('.14825') and top2+delta<F('.14825')
    assert F('.2866')+max(top1+delta,2*(top2+delta))<=F('.4728')


def trial(spec,slabs,virt):
    assert r"Y=.286600,\quadh=Y/3477,\quadX'=3189h" in spec
    assert r'$.14825$' in spec
    assert r'g(u)&=c\,e^{-bu/2}\left(\frac{.982}{1+164u/Y}+\frac{.018}{1+.1u/Y}\right)' in spec
    assert 'c=23.680632001327476' in spec and 'b=12.950966720631120' in spec
    assert (h32/'hat35.dat').read_text().splitlines()[0]=='1000000000000000 23680632001327476 12950966720631120'
    assert r'v_i=.007+.0015i\quad(0\lei\le28)' in slabs
    assert r'd_{\rmI}(v)&=\max(.1798,\min(.252920-1.5v,.325858-3v))' in slabs
    assert r'd_{\rmO}(v)&=\max(.200,\min(.272938-1.5v,.346058-3v))' in slabs
    assert r'c\delta\ge.148250' in slabs
    assert r'v=.007+.0015l' in virt and r'0\lel<28' in virt
    for s in (slabs,virt):
        assert r'\delta=.0005' in s and r'P_*=.64' in s
        assert r'\omega=2\pi/P_*' in s and r'z_f=18+' in s
    formula=compact(lean/'formula.py')
    assert 'max(179800,min(252920-3*v/2,325858-3*v))' in formula
    assert 'max(200000,min(272938-3*v/2,346058-3*v))' in formula
    assert ".replace('42000','49000')" in formula
    run=compact(lean/'run.sh')
    assert '-DNODE=500' in run and '"$TMPDIR/mass"1500' in run
    assert 'v=7000;v<42000;v+=1500' in compact(team/'H14/gap-vcert.cpp')
    assert 'v=7000;v<42000;v+=step' in compact(team/'H31/gapgatecert31.cpp')
    for f in (team/'H14/gap-vbase.hpp',team/'H31/gapgatecert31.cpp'):
        x=compact(f)
        assert 'per=B(64)/B(100),ang=pi.scale(2)/per' in x and 'tilt=18;' in x
        assert 'c=(148250+d-1)/d' in x and 'n=(286600+d-1)/d' in x
        assert 'B(982)/(B(1)+y.scale(164))+B(18)/(B(1)+y/B(10))' in x
        assert 'norm0=B(g)/B(DEN);til0=B(b)/B(DEN)' in x
    for v in range(7000,49001,1500):
        assert v%2==0
        for x,y,z in [(179800,252920,325858),(200000,272938,346058)]:
            assert max(x,min(y-3*v//2,z-3*v))==max(x,min(y-F('1.5')*v,z-3*v))


def marked_shape(s):
    # Bind the active one-site functions in H32 to the same datum as the TeX.
    for exact in [
        'Y=B(286600)/1000000,cap=B(148250)/1000000;',
        'ifstreamin("hat35.dat");i64d,c,b;assert(in>>d>>c>>b);assert(d==1000000000000000LL);',
        'scale=B(c)/d;tilt=B(b)/d;',
        'Vtag(Bx){Bu=(x-B(1)/100)/(x+B(1)/100);return{B(1),u,(3*u*u-1)/2,u*(5*u*u-3)/2};}',
        'Bshape(Bx){returnscale*ex(-tilt*x/2)*(B(982)/(1+164*x/Y)+B(18)/(1+x/(10*Y)))/1000;}',
        'Bden(Bx){returnx.v<cap.v?B(1):1-logsmall(x/cap);}',
    ]:
        assert s.count(exact)==1,exact


def verify():
    p=compact(paper/'chapters/probes.tex')
    spec=compact(paper/'specification.tex')
    slabs=compact(paper/'chapters/slabs.tex')
    virt=compact(paper/'chapters/virtual.tex')
    probes(p)
    trial(spec,slabs,virt)
    assert r'\phi_a(u)&=\mathsf{P}_a\left(\frac{2u}{.01+u}-1\right)' in spec
    header=compact(h32/'hat35ball.hpp')
    marked_shape(header)
    for old,new in [('Y=B(286600)','Y=B(286610)'),('cap=B(148250)','cap=B(148260)'),
                    ('in>>d>>c>>b','in>>d>>b>>c'),('scale=B(c)/d','scale=B(b)/d'),
                    ('5*u*u-3','5*u*u+3'),('164*x/Y','165*x/Y'),
                    ('/1000;}','/1001;}'),('1-logsmall(x/cap)','1+logsmall(x/cap)')]:
        assert header.count(old)==1,old
        try:
            marked_shape(header.replace(old,new))
        except AssertionError:
            continue
        raise AssertionError('missed altered marked header '+old)
    for kind,old,new in [(0,'1042)','1043)'),(0,'135,148','135,180'),(0,'-22178','-22177'),
                         (0,'V=-.009998','V=-.009997'),(1,'1+164u/Y','1+165u/Y'),
                         (2,'.252920-1.5v','.252921-1.5v'),(2,'v_i=.007','v_i=.008'),
                         (3,'P_*=.64','P_*=.63'),(3,'z_f=18+','z_f=19+')]:
        inputs=[p,spec,slabs,virt]
        assert old in inputs[kind]
        inputs[kind]=inputs[kind].replace(old,new,1)
        try:
            probes(inputs[0])
            trial(*inputs[1:])
        except AssertionError:
            continue
        raise AssertionError('missed altered trial input '+old)
    print('Trial constants, probe coefficients and 29 cut endpoints checked including H32 scale, shape, tags and cap, 17 mutations rejected')


if __name__=='__main__':
    assert __debug__
    verify()
