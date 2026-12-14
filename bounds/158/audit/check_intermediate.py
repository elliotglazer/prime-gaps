"""Check the TeX tables against the two original logs in the verified replay."""
from fractions import Fraction as F
from pathlib import Path
import re
import sys

paper = Path(__file__).resolve().parents[1] / 'manuscript/chapters'


def rows(text, tag, labels):
    assert text.count(tag) == 1
    body = text.split(tag)[1].split(r'\end{array}', 1)[0]
    lines = body.removesuffix(r'\bottomrule').removesuffix(r'\\').split(r'\\')
    for label,line in zip(labels,lines,strict=True):
        name,*cells = line.split('&')
        assert name.strip() == label
        yield [x.strip() for x in cells]


def balls(text, title, labels, measured):
    header = r'\text{'+title+r'}&\text{Centre}&\text{Absolute radius}\\\midrule'
    data = rows(''.join(text.split()),header.replace(' ',''),labels)
    result = []
    for (centre,radius),(x,r) in zip(data,measured,strict=True):
        m = re.fullmatch(r'(\d*\.\d+)\\cdot10\^\{(-\d+)\}',radius)
        assert m and r >= 0
        c,e = F(centre),F(m[1])*F(10)**int(m[2])
        # B::show prints 17 significant digits for the centre and 8 for
        # the radius. Cover a full last place of each plus a safety factor.
        assert abs(x-c)+r+F('1e-16')*abs(x)+F('1e-7')*r < e, 'ball containment'
        result.append((c,e))
    return result


def unmarked(text, measured):
    labels = [r'\|F\|^2',r'2\langleEF,EU\rangle',r'\|\sqrtq\,EF\|^2',r'\|EU/\sqrtp\|^2']
    values = balls(text,'Integral',labels,measured)
    balance = sum(s*c-e for s,(c,e) in zip((-1,1,-1,-1),values,strict=True))
    assert balance-F('.223e-6') > F('-.008867')


def marked(text, measured):
    labels = [r'\mathcalM(F,R)',r'\mathcalN(F,F)',r'\mathcalN(R,R)']
    values = balls(text,'Finite contraction',labels,measured)
    balance = sum(s*c-abs(s)*e for s,(c,e) in zip((2,F(-26,25),F(-14,13)),values,strict=True))
    assert balance > F('.0097397') and balance-F('.000130') > F('.0096')


def virtual(text, measured):
    text = ''.join(text.split())
    tag = (r'Entriesincludethefactor$35$andareinunitsof$10^{-6}$.'
           r'\[\begin{array}{c|rrr}l&(F,I)&(F,O)&(U,I)\\\hline')
    labels = [str(i)+r'\text{--}'+str(i+6) for i in range(0,28,7)]
    totals = [0,0,0]
    for i,row in enumerate(rows(text,tag,labels)):
        assert len(row)==3
        for j,limit in enumerate(map(F,row)):
            # The virtual certificate prints both quantities with 11
            # significant digits after scaling by 35 and 10^6.
            cost = 0
            for cut in measured[7*i:7*i+7]:
                x,r = cut[j]
                assert r>=0
                cost += x+r+F('2e-10')*(abs(x)+r)
            assert cost < limit, 'virtual block'
            totals[j] += limit
    assert totals[0]+totals[1]<F('21.381') and totals[2]<F('.4061')


def rounding(x, digits):
    # Reserve two units of the last displayed place, including when
    # trailing zeroes are suppressed by %g.
    v = abs(x)
    assert v > 0
    e = 1-digits
    while v >= 10:
        v /= 10
        e += 1
    while v < 1:
        v *= 10
        e -= 1
    return 2*F(10)**e


def diagnostics(lean, slabs, loss, prices):
    def only(text, pattern):
        value, = re.findall(pattern, text)
        return value

    header = 'ppm columns FI UI JI FO'
    assert lean.count(header)==1
    j = lean.index(header)+1
    limits = ['5.58534','10.862','2.52017','5.15481']
    for label,line,limit in zip(('FI','UI','JI','FO'),lean[j:j+4],limits,strict=True):
        x,b = map(F,line.strip().split('+-'))
        c,r,u = map(F,only(slabs,r'\\mathrm\{'+label+r'\}&([\d.]+)&([\d.]+)&([\d.]+)(?=\\)'))
        assert b>0 and abs(x-c)+b+rounding(x,9)+rounding(b,9)<r, 'slab ball'
        assert c+r<u==F(limit), 'slab cap'
    assert r'5.58534+5.15481+.028,\qquad10.862+.028,\qquad2.52017+5.15481+.028,' in slabs
    fi,ui,ji,fo = map(F,limits)
    bounds = re.findall(r'\\int_\{\\mathcalB\}[FUR]\^2<([\d.]+)\\cdot10\^\{-6\}',slabs)
    for subtotal,limit in zip((fi+fo,ui,ji+fo),bounds,strict=True):
        assert subtotal+F('.028')<F(limit)
    top, = [s.split()[5:] for s in lean if s.startswith('n 574 c 297 top ')]
    caps = only(slabs,r'respectivelybelow\$([\d,]+)\$').split(',')
    for x,u in zip(map(F,top),map(F,caps),strict=True):
        assert 0<x and x+rounding(x,9)<u, 'K'
    assert caps==['1333','458','511','868']
    levels = list(map(F,only(slabs,r'\$L_0<(\d+)\$,\$V_0<(\d+)\$foreverycut')))
    cuts = [s.split() for s in lean if s.startswith('v ')]
    assert [int(s[1]) for s in cuts]==list(range(7000,49000,1500))
    for s in cuts:
        assert s[2:5:2]==['l1','var']
        for x,u in zip(map(F,s[3:6:2]),levels,strict=True):
            assert 0<x and x+rounding(x,8)<u, 'cut norm'
    assert levels==[2,1900]
    sup, = [s.split()[2:] for s in lean if s.startswith('erasure sup ')]
    for key,x in zip(('F','U'),map(F,sup),strict=True):
        u = F(only(loss,r'([\d.]+)&\(H='+key+r'\)'))
        assert 0<x and x+rounding(x,11)<u, 'erasure'
    q,p,digits = only(prices,r'\\intq=([\d.]+)\$and\$\\intp\^\\dagger=([\d.]+)\$towithin\$10\^\{-(\d+)\}\$')
    assert digits=='14'
    for key,centre in [('qint',q),('pint',p)]:
        value, = [s[len(key)+1:] for s in lean if s.startswith(key+' ')]
        x,r = map(F,value.split(' +/- '))
        assert r>0 and abs(x-F(centre))+r+rounding(x,17)+rounding(r,8)<F(10)**-int(digits), 'price integral'


def check(lean, signed):
    def read_ball(s):
        x,r = s.split(' +/- ')
        return F(x),F(r)
    base = []
    for key in ('F2','cross','qF','pU'):
        line, = [s for s in lean if s.startswith(key+' ')]
        base.append(read_ball(line[len(key)+1:]))
    # mark35pair loops M, N outside FF, FR, RR.
    pairs = [read_ball(s[7:]) for s in signed if s.startswith('paired ')]
    assert len(pairs)==6
    cuts = [s.split() for s in lean if re.match(r'^\d+ last \d+ sum ',s)]
    assert [int(c[0]) for c in cuts]==list(range(7000,49000,1500))
    assert all(len(c)==8 for c in cuts)
    points = [[tuple(map(F,t.split('+-'))) for t in c[5:]] for c in cuts]
    for fn,data,bad,reason in (
        (unmarked,base,[('.999841951705476','.999841851705476'),('3.6\\cdot10^{-9}','3.4\\cdot10^{-9}')],'ball containment'),
        (marked,[pairs[i] for i in (1,3,5)],[('.00995429787405','.00995419787405'),('5.0\\cdot10^{-8}','1.0\\cdot10^{-8}')],'ball containment'),
        (virtual,points,[('.004921','.004920'),('11.229363','11.229362')],'virtual block')):
        text = (paper/(fn.__name__+'.tex')).read_text(encoding='utf8')
        fn(text,data)
        for old,new in bad:
            assert text.count(old)==1,old
            try:
                fn(text.replace(old,new),data)
            except AssertionError as exc:
                assert exc.args==(reason,),exc
            else:
                raise AssertionError('missed changed '+fn.__name__+' entry')
    texts = [''.join((paper/(n+'.tex')).read_text(encoding='utf8').split())
             for n in ('slabs','virtual','unmarked')]
    diagnostics(lean,*texts)
    for i,old,new,why in (
            (0,'.000022','.000020','slab ball'),
            (0,'&5.58534','&5.58535','slab cap'),
            (0,'1333,458','1332,458','K'),
            (0,'V_0<1900','V_0<1100','cut norm'),
            (1,'4.178365','4.178364','erasure'),
            (2,'.1720149714204241','.1720149714205241','price integral')):
        altered = texts.copy()
        assert altered[i].count(old)==1,old
        altered[i] = altered[i].replace(old,new)
        try:
            diagnostics(lean,*altered)
        except AssertionError as exc:
            assert exc.args==(why,),exc
        else:
            raise AssertionError('missed changed '+why)
    print('Verified 4 integrals, 3 contractions, 12 virtual blocks, 4 slabs, cut norms, K, erasure and price bounds. Rejected 12 mutations.')


if __name__ == '__main__':
    assert __debug__
    check(Path('lean.new').read_text().splitlines(),Path('mark.new').read_text().splitlines())
