"""H31. Tiny cuts. Rational bounds with exact integer accumulation."""
from fractions import Fraction as Q
def hat():
    with open('../H32/hat35.dat') as F:
        D,C,B=map(int,next(F).split())
        assert 23*D<C<Q('23.681')*D and B>Q('12.95')*D
        for _ in range(2):
            a=[list(map(int,next(F).split())) for j in range(int(next(F)))]
            M=max(sum(map(abs,R)) for x,*R in a if x>=210*D//1000)
            assert M<23*D
            assert any(210*D//1000<x<213*D//1000 for x,*_ in a)
if __name__=="__main__":hat()

def certify():
    # Right side only uses the exact constants and f_j=ceil(1e18*up(E)).
    W=10**18
    def up(x,y):return (x+y-1)//y
    g2=[];a=W
    for i in range(286600):
        p=286600+164*i;q=2866000+i
        num=23681*(982*286600*q+18*2866000*p)
        den=1000000*p*q
        g2.append(up(num*num*a,den*den))
        a=up(a*10**8,10**8+1295)
    I=Q(sum(g2),W*10**6)
    assert I<Q('1.002')
    assert Q(103,100)**280>3500
    c=15; C=Q(3*c*103,200)
    assert (1-C/10000)**10000 * 13000000000>1
    jcost=Q(0)
    for j in range(1,19):
        rate=(1+Q(c*103**j,8*7000*100**j))**-8
        mult=up(W*rate.numerator,rate.denominator)
        a=W; s=0; low=up(W,c)
        for i,g in enumerate(g2):
            if a<=low:
                s+=sum(g2[i:])*low
                break
            s+=a*g
            a=up(a*mult,W)
        J=Q(s,W**2*10**6)
        e=1 if j<18 else 280-17
        jcost+=e*J**34
        if j in [1,2,3,10,18]:print('level',j,float(J),'rep',e)
    cost=35*46**2*13000000000*I*jcost
    print('exempt',float(I),'max ppm',float(10**6*cost))
    assert cost<Q(28,1000000000)
if __name__=='__main__':certify()
