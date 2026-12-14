"""H17. Exact integer guard, millionths of log_x. Run from team/H17."""
def guards(T,A,n):
    # T..T+2 , a = 4T-1700000-A
    t=T+2
    a=4*T-1700000-A
    e=5*A+68
    z=t-525000
    y=a-400000
    L=[99988-((5*2**i-3)*e+4)//5 for i in range(n)]
    # E>= -1 forces y_actual<=y+ceil((e+1)/5) and bounds loss G,xi
    ymax=y+(e+5)//5
    xi=(2*(e+1)+4)//5
    G=(2*(e+1)+2)//3
    j=T-400000-ymax
    h=2*T-1000000
    c=4*T-2000000
    qmin=400000+8*(z-2)-2*ymax-xi-G
    d=a+2000000-4*t-17
    p={'min a':a-399998,'e':e,'d':d-296500,'e cap':c-1-100000,
       'cross':c-1-2*(347500-d),'primes':100000*3-(t-347500),
       'marg2':100000-2*A-50, 'new d':d+c-1-378000,
       'QZ':qmin-(200000+8*z+12),
       'V':h,'A1':L[0],'j':j, 'Tmin':100000-2-(G+9)//10,
       'short':100000-2-(G+9)//10-(2**n)*e,
       'comp':qmin-sum(L)-2*(2**n)*e}
    for i,l in enumerate(L):
        p['diag'+str(i+1)]=5*(100000-1-l)-(5*2**i-3)*e
    if n==2:
        if j>L[0]:pass
        else:
            p['anchor low']=L[0]-(h+8)
            p['anchor high']=j+h-L[0]
            if j<=L[1]:
                p['esum']=c-100000-30000
                p['e high']=L[1]-90000
                p['e low']=j+30000-L[1]
        P0=sum(L)-4
    elif n==3:
        # e' in [34000,90000], unused sample ≈V in [h,h+8]
        p['esum']=c-100000-34000
        p['e high']=L[0]-90000
        p['e low']=j+34000-L[0]
        p['V high']=L[2]-(h+8)
        p['V low']=j+h-L[2]
        # At least J2 rem + its allowed density gap >= j.
        p['fill']=j+34000-L[0]
        P0=min(34000+h+2*j,L[0]+L[1]+h-6)
    else: raise ValueError
    p['last']=P0-8*z-2*y-12-2*(2**n)*e
    return p
def opt(T,n):
    if n==3 and T<534001:return None
    # high caps below. May be conservative if the e-subproduct switch is active
    lo,hi=0,min(3480,4*T-1700000-399999)
    while lo<hi:
        k=(lo+hi+1)//2
        if min(guards(T,k,n).values())>0:lo=k
        else:hi=k-1
    if min(guards(T,lo,n).values())>0:return lo
    return None
def choose(T):
    return max((val,n) for n in (2,3) if (val:=opt(T,n)) is not None)
def threshold(T):
    return 4*T-1700000-choose(T)[0]
def report():
    best={};lastn=None
    for T in range(525850,541221):
        A,n=choose(T)
        p=guards(T,A,n)
        assert min(p.values())>0
        for l,b in p.items():best[l]=min(best.get(l,b),b)
        if T%1000==0 or lastn!=n or T in [525887,528855,531575,531580,532490,533740,534990,537370,537470,541220]:
            print(T,n,A,4*T-1700000-A,p['last'])
        lastn=n
    print(best)
if __name__=='__main__':report()
