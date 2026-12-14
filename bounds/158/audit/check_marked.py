"""Compare regenerated bounds with individual entries of the marked tables."""
from decimal import Decimal as D, localcontext, ROUND_CEILING
from pathlib import Path
import hashlib
import sys
import re
from math import factorial as fac
from fractions import Fraction as F


def correlation_budget():
    # One real component of Work::make in H5/dualhat.hpp. Conditioned on
    # the input balls, binary round-to-nearest and absence of overflow.
    u=F(1,2**64)
    def gamma(n):
        return n*u/(1-n*u)
    eta=F(1,10**16)
    size=12+eta
    # Perturb both stored profile factors, then two products and <=400 adds.
    mag=2*12*eta+eta**2+size**2*gamma(402)
    # Include rounding of r, mag, constants and final positive expression.
    remaining=1-gamma(420)
    assert size**2 < 150*remaining
    assert mag < F(1,10**14)*remaining
    # Even a flushed contribution at the minimum normal, propagated through
    # this finite sum with the remaining profile multiplier, is negligible.
    assert 10000*size*F(1,2**16382) < F(1,10**25)*remaining
    print("H5 direct correlation error coefficients fit for 400 summands")

paper = Path(__file__).resolve().parents[1] / 'manuscript/chapters/marked.tex'


def table(text, tag, labels, width, header):
    assert text.count(tag) == 1
    lead, section = text.split(tag)[1].split(r'\midrule', 1)
    assert ''.join(lead.rstrip().splitlines()[-1].split()) == header+r'\\', tag
    section = section.split(r'\end{array}', 1)[0]
    rows = []
    for line in section.splitlines():
        if not line.strip() or line.strip()==r'\bottomrule':
            continue
        assert line.strip().endswith(r'\\') or len(rows)==len(labels)-1
        label,*cells=line.strip().removesuffix(r'\\').split('&')
        assert label.strip()==labels[len(rows)] and len(cells)==width
        values=list(map(D,cells))
        assert all(x.is_finite() and x>=0 for x in values)
        rows.append(values)
    assert len(rows)==len(labels)
    return rows


def printed(text):
    labels=[r'\text{atom }(10^{-5})',*map(str,range(12)),r'e\ (10^{-12})']
    header='&B&C_1&D&E&J'
    local=table(text,r'\label{marked:localtable}',labels,5,header)
    freq=table(text,r'\label{marked:freq}',list(map(str,range(5))),3,
               "m&W_m&10^{13}U_m'&10^{15}T_m'")
    partial=table(text,'For checks on the local sums,',
                  ['e_d','e_a',r'\sum_{l=12}^{19}b_l','S(a)'],5,header)
    compact=' '.join(text.split())
    assert (r'For checks on the local sums, the bounds below include both signs of the '
            r'displacement. The entries in the first three rows are in units of $10^{-12}$. '
            r'\[ \begin{array}{c|rrrrr}') in compact
    assert (r'In density row $l$ multiply the first two entries by $10^{-l-2}$ '
            r'and the last three by $10^{-l-3}$. The atom and error rows have '
            r'the explicit common scale shown on the left. '
            r'\begin{equation}\label{marked:localtable}') in compact
    return partial,local,freq


def downstream(text):
    tag='tables into the recurrence gives the following upper bounds.'
    assert text.count(tag)==1
    s=text.split(tag)[1].split(r'\end{array}',1)[0]
    head,body=s.split(r'\midrule')
    assert ''.join(head.split()).endswith(r'&S&X_1&X_2&\text{boundin\eqref{marked:total}}\\')
    caps=[]
    for label,line in zip(('M','N'),body.strip().splitlines(),strict=True):
        name,*cells=line.strip().removesuffix(r'\\').split('&')
        assert name.strip()==r'\mathcal '+label and len(cells)==4
        row=[]
        for cell in cells:
            m=re.fullmatch(r'(\d*\.\d+)(?:\\cdot10\^\{(-?\d+)\})?',cell.strip())
            assert m
            row.append(F(m[1])*F(10)**int(m[2] or 0))
        caps.append(row)
    return caps


def recurrence(local,freq,caps):
    rows=[[F(v) for v in row] for row in local]
    freq=[[F(v) for v in row] for row in freq]
    root=paper.parents[2]
    def e(n):return F(1,10**n)
    # Shifted polynomials by Bonnet recurrence.
    P=[[1],[-1,2]]
    for k in range(1,23):
        nxt=[0]*(k+2)
        for j,x in enumerate(P[-1]):
            nxt[j]-=(2*k+1)*x
            nxt[j+1]+=2*(2*k+1)*x
        for j,x in enumerate(P[-2]):nxt[j]-=k*x
        assert all(x%(k+1)==0 for x in nxt)
        P.append([x//(k+1) for x in nxt])
    # u=x+y, z=x/(x+y). Jacobian u. Precompute the u integral.
    W=[[sum(F(c,d+k+2) for k,c in enumerate(p))*(2*l+1) for d in range(23)] for l,p in enumerate(P)]
    def triangle(i,j):
        vec=[F(0)]*23
        for r,a in enumerate(P[i]):
            for s,b in enumerate(P[j]):
                vec[r+s]+=F(a*b*fac(r)*fac(s),fac(r+s+1))
        return [sum(x*y for x,y in zip(w,vec)) for w in W]
    archive=(root/'computations/team/H32/gap158-v1/sources/team/H32/mark35tri.dat').read_text().splitlines()
    assert len(archive)==144
    T=[]
    for n,line in enumerate(archive):
        i,j=divmod(n,12)
        actual=triangle(i,j)
        for x,t in zip(actual,map(int,line.split()),strict=True):
            assert abs(x)<=1 and (x==0)==(t==0)
            assert abs(x*10**18-t)<F(1,2)
        T.append([(abs(u)+1)*e(18) if u else F(0) for u in map(int,line.split())])
    assert len(rows)==14 and all(len(row)==5 for row in rows)
    def initial(j):
        return ([rows[0][j]*e(5)]+[rows[i+1][j]*e(i+2+(j>=2)) for i in range(12)],rows[13][j]*e(12))
    def plus(X,Y):
        a,r=X;b,s=Y
        u=[x+y for x,y in zip(a,b,strict=True)]
        return ([v*(1+e(12)) for v in u],r+s+sum(u)*e(15))
    def times(X,Y):
        a,r=X;b,s=Y
        u=[a[0]*b[0]]+[a[0]*y+b[0]*x for x,y in zip(a[1:],b[1:],strict=True)]
        err=r*(sum(b)+s)+s*sum(a)+e(16)*sum(a)*sum(b)
        for n,row in enumerate(T):
            i,j=divmod(n,12)
            for l,t in enumerate(row):
                if t==0:continue
                w=2*t*a[i+1]*b[j+1]
                if i+j<=14 and l<=11:u[l+1]+=w
                else:err+=w
        return ([v*(1+e(12)) for v in u],err+sum(u)*e(13))
    B,C,D,E,J=map(initial,range(5))
    c=F('.260129103995')
    I=([1]+[0]*12,0)
    C2=times(C,C)
    M=[(c,0,I),(35,1,B),(595,2,C2)]
    N=[(2*c*v,m,h) for v,m,h in M]+[(c*c,0,I),(35,1,E),(1190,2,times(B,B)),(2380,2,times(J,C)),(595,2,times(D,D)),(39270,3,times(plus(B,D),C2)),(314160,4,times(C2,C2))]
    def total(items,caps):
        S=X=Y=0
        for v,m,(a,err) in items:
            w,u,t=freq[m];u*=e(13)
            S+=v*sum(a)*(w+u)
            X+=v*err*w
            Y+=v*sum(a)*u
        out=X+Y+(e(13)+445*5*e(14)+2*e(12))*S
        assert all(z<F(cap) for z,cap in zip([S,X,Y,out],caps,strict=True)), 'downstream bound'
        return out
    x=total(M,caps[0])
    y=total(N,caps[1])
    # Omitted frequencies use the printed T'_i column, not a regenerated log.
    A=2*390*320
    Bp=F(14,13)*320**2+F(26,25)*390**2
    b,h,v,w,j=map(F,['.30','.25','.125','.175','.15'])
    m=[c,35*b,595*h*h,0,0]
    n=[c*c,2*c*m[1]+35*w,2*c*m[2]+1190*(b*b+2*j*h+v*v/2),
       39270*(b+v)*h*h,314160*h**4]
    tail=sum((A*r+Bp*s)*row[2]*e(15) for r,s,row in zip(m,n,freq,strict=True))
    alias=3*e(12)*(100*sum(m)+(F(14,13)*25+F(26,25)*100)*sum(n))
    cost=A*x+Bp*y
    assert tail<F('.0000163'), 'frequency tail'
    assert cost<F('.000101') and alias<F('.0000011')
    assert cost+tail+alias<F('.000130')
    print('Total marked allowance from printed caps in ppm',float((cost+tail+alias)*10**6))
    print('3456 triangle entries and all eight printed recurrence bounds checked')

def controls(text):
    def swapped(a,b):
        return text.replace(a,'@@@').replace(b,a).replace('@@@',b)
    cases=[swapped('10^{-l-2}','10^{-l-3}'),
           text.replace('in units of $10^{-12}$.','in units of $10^{-11}$.')]
    header='&B&C_1&D&E&J'
    assert text.count(header)==2
    for idx in (0,1):
        parts=text.split(header)
        cases.append(header.join(parts[:idx+1])+'&C_1&B&D&E&J'+header.join(parts[idx+1:]))
    for mutant in cases:
        assert mutant!=text
        try:
            printed(mutant)
        except AssertionError:
            continue
        raise AssertionError('missed header or scale change')
    _,local,freq=printed(text)
    mutant=text.replace(r'3.13\cdot10^{-10}',r'3.13\cdot10^{-11}')
    assert mutant!=text
    reduced=downstream(mutant)
    try:
        recurrence(local,freq,reduced)
    except AssertionError as exc:
        assert exc.args==('downstream bound',)
    else:
        raise AssertionError('missed reduced downstream cap')
    _,local,raised=printed(text.replace('4&.1391 &2.100&37.82','4&.1391 &2.100&378.2'))
    try:
        recurrence(local,raised,downstream(text))
    except AssertionError as exc:
        assert exc.args==('frequency tail',)
    else:
        raise AssertionError('missed inflated high frequency allowance')
    print('Six isolated marked table mutations rejected')


def check(directory):
    text=paper.read_text(encoding="utf8")
    partial,local,freq=printed(text)
    recurrence(local,freq,downstream(text))
    controls(text)
    sums=[[D(0)]*26 for _ in range(5)]
    digest=hashlib.sha256()
    for n in range(296):
        raw=(directory/f'p{n}.bnd').read_bytes()
        digest.update(raw)
        for j,(tot,line) in enumerate(zip(sums,raw.decode('ascii').splitlines(),strict=True)):
            for k,cell in zip(range(26),line.split(),strict=True):
                x=D(cell)
                assert x.is_finite() and x>=0
                # The one-probe atoms are absent. The C++ error can include
                # a tiny absolute rounding floor even when no value contributes.
                if j<2 and 3<=k<=5:
                    assert x==0 if k!=5 else x<D('1e-150')
                    continue
                tot[k]+=D('2.00000000000001')*x+D('1e-100')
    for j,v in enumerate(sums):
        a=[v[3]+v[5],*v[6:18]]
        for i,x in enumerate((v[2],v[5],sum(v[18:]),sum(a))):
            cap=partial[i][j].scaleb(-12 if i<3 else 0)
            assert x<=cap, ('initial',i,j,x,cap)
        error=20*v[2]+v[5]+sum(v[18:])+D('5e-14')*sum(a)+D('2e-13')
        inflated=[x*D('1.000000000001') for x in a]+[error]
        powers=[-5,*[-l-(2 if j<2 else 3) for l in range(12)],-12]
        for i,(x,power) in enumerate(zip(inflated,powers,strict=True)):
            cap=local[i][j].scaleb(power)
            assert x<=cap, (i,j,x,cap)
    raw=(directory/'freq.log').read_bytes()
    digest.update(raw)
    for i,(line,row) in enumerate(zip(raw.decode('ascii').splitlines(),freq,strict=True)):
        m,*entries=line.split()
        assert m==str(i)
        for value,limit,power in zip(entries,row,(0,-13,-15),strict=True):
            x=D(value)
            assert x.is_finite() and 0<x
            assert x*D('1.000001')<=limit.scaleb(power),(i,x,limit,power)
    print('296 regenerated cells, 20 initial, 70 local and 15 frequency entries checked')
    print('SHA256 of ordered cell bounds followed by frequency log',digest.hexdigest())


if __name__=='__main__':
    correlation_budget()
    with localcontext() as ctx:
        ctx.prec=60
        ctx.rounding=ROUND_CEILING
        check(Path(sys.argv[1]))
