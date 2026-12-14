# Independent calculation from the manuscript by Claude Fable 5.2.
# Integration adds failure checks. This is a numerical test, not a review verdict.
import cmath,itertools
def run(p):
    w=[cmath.exp(2j*cmath.pi*k/p) for k in range(p)]
    e=lambda t:w[t%p]
    inv=[0]+[pow(x,-1,p) for x in range(1,p)]
    def pK3(t): return sum(e(u+v+t*inv[u]*inv[v]) for u in range(1,p) for v in range(1,p))
    K=[pK3(t) for t in range(p)]
    worst=0;n=0;worst_rev=0;worstX=0
    for C in range(1,p):
        for h in range(p):
            for nu in range(p):
                def R(E,j,b):
                    m=(E*j+E*E*b)%p
                    return e(C*inv[m]) if m else 0
                for b in range(p):
                    for b2 in range(p):
                        if b==b2: continue
                        d=(b2-b)%p
                        D=sum(e(h*E+nu*j)*R(E,j,b).conjugate()*R(E,j,b2) if R(E,j,b) and R(E,j,b2) else 0 for E in range(p) for j in range(p))
                        arg=C*(h-nu*b)*(h-nu*b2)*inv[d]%p
                        T=sum(e(-C*d*inv[u]*inv[u]+nu*u) for u in range(1,p))
                        F=K[arg]-T-(p if h==0 and nu==0 else 0)
                        worst=max(worst,abs(D-F)); n+=1
                        # reversed-sign variant must fail somewhere
                        Frev=K[(-arg)%p]-T-(p if h==0 and nu==0 else 0)
                        worst_rev=max(worst_rev,abs(D-Frev))
                        # coordinate identity arg == a/(X(b)-X(b'))
                        if nu==0:
                            a=-C*h*h; X=lambda t:t
                            ok=True
                        else:
                            if (h-nu*b)%p==0 or (h-nu*b2)%p==0: continue
                            a=-C; X=lambda t:inv[nu*(h-nu*t)%p]
                        dx=(X(b)-X(b2))%p
                        if dx: worstX=max(worstX,(a*inv[dx]-arg)%p)
    return p,n,worst,worst_rev,worstX
assert __debug__
cases=0
for p in (3,5,7,11):
    _,n,err,reversed_err,coordinate=run(p)
    assert n==(p-1)**2*p**3 and err<1e-12 and reversed_err>1 and not coordinate
    cases+=n
    print("Local D at",p,n,"entries",err,"reversed",reversed_err)
assert cases==147556
