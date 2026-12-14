# Independent calculation from the manuscript by Claude Fable 5.2.
# Integration adds failure checks. This is a numerical test, not a review verdict.
# Independent check of the 85-row table in bilinear.tex ("Checking the powers") and of
# D >= D_0, E_r >= .103431 in Lemma arithmetic:allocation, written from the manuscript text
# at 1b2ec8f7 (specification.tex spec:rows; arithmetic.tex; bilinear.tex). Exact arithmetic only.
from fractions import Fraction as Fr
def ceil(n,d=1):
    f=Fr(n,d); return -((-f.numerator)//f.denominator)
S_a=[400074,400406,400734,401062,401394,401722,402054,402382,402714,
403042,403370,403702,404030,404362,404690,405022,405350,405691,
406052,406408,406768,407124,407484,407840,408196,408556,408912,
409272,409628,409989,410344,410700,411061,411417,411777,412133,
412493,412849,413205,413565,413921,414281,414637,414997,415353,
415709,416069,416425,416786,417142,417502,417858,418214,418574,
418930,419290,419646,420006,420362,420718,421078,421434,421794,
422150,422511,422867,423222,423583,423939,424299,424655,425015,
425371,425727,426087,426443,426803,427159,427519,427875,428231]
assert len(S_a)==81
rows=[("P",525858,399999,399999)]
for i,a in enumerate(S_a,1):
    rows.append((f"S{i}",ceil(286600*(6379+i),3477),a,a))
rows+= [("C1",532888,430000,429998),("C2",534040,435000,434998),("C3",535192,440000,439998)]
assert rows[1][1]==525887 and rows[81][1]==532481, (rows[1],rows[81])   # printed S1, S81 levels
assert len(rows)==85
extra=[("C4",537470,450000),("C5",541220,465000)]
lines={k:[] for k in ("1 100000-2(A+8)-12","2 q- -(200000+8z0+12)","3 min_i 5(99999-L_i)-(5*2^(i-1)-3)e",
 "4 U- -4e","5 q- -L1-L2-8e","6 L1+L2-4-8z0-2y0-12-8e","7 early","8 late","D (a+2000000-4T-25)","E_r (4T-2000001)",
 "U- >= L_i (min U- - max L)","e")}
for name,T,a,a0 in rows:
    A=4*T-1700000-a0; e=5*A+68; z0=T+2-525000; y0=a0-400000; h0=2*T-1000000
    yp=y0+ceil(e+1,5); xp=ceil(2*(e+1),5); Gp=ceil(2*(e+1),3)
    qm=400000+8*(z0-2)-2*yp-xp-Gp; Um=99998-ceil(Gp,10)
    L1=99988-ceil(2*e,5); L2=99988-ceil(7*e,5)
    lines["1 100000-2(A+8)-12"].append((100000-2*(A+8)-12,name))
    lines["2 q- -(200000+8z0+12)"].append((qm-(200000+8*z0+12),name))
    lines["3 min_i 5(99999-L_i)-(5*2^(i-1)-3)e"].append((min(5*(99999-L1)-2*e,5*(99999-L2)-7*e),name))
    lines["4 U- -4e"].append((Um-4*e,name))
    lines["5 q- -L1-L2-8e"].append((qm-L1-L2-8*e,name))
    lines["6 L1+L2-4-8z0-2y0-12-8e"].append((L1+L2-4-8*z0-2*y0-12-8*e,name))
    lines["U- >= L_i (min U- - max L)"].append((Um-max(L1,L2),name))
    lines["e"].append((e,name))
    jm=T-400000-yp; jp=T-a0+4
    up=min(Fr(83299),max(Fr(179800,3),Fr(179800-(2*h0-1))))
    if name[0] in "PS":
        d=[L1-(up+3),(jm-3)-L1,L2-(h0+9),(jm-up+h0-4)-L2]
        lines["7 early"].append((min(d),name))
    else:
        d=[L1-(h0+9),(h0+jm-4)-L1,L2-(jp+h0+11-L1),(2*jm+h0-L1-4)-L2]
        lines["8 late"].append((min(d),name))
    lines["D (a+2000000-4T-25)"].append((a+2000000-4*T-25,name))
    lines["E_r (4T-2000001)"].append((4*T-2000001,name))
printed={"1":93024,"2":114227,"3":59,"4":29083,"5":73280,"6":1,"7":5966,"8":17185,"D":296501,"E":103431}
ok=True
for k,v in lines.items():
    m=min(x for x,_ in v); at=[n for x,n in v if x==m]
    p=printed.get(k.split()[0]) if k[0].isdigit() else printed.get(k[0]) if k[0] in "DE" and k!="e" else None
    flag="" if p is None else ("  == printed" if p==m else f"  PRINTED {p}  <<< DIFFERS")
    if p is not None and p!=m: ok=False
    print(f"{k:42s} min {str(m):>8s} at {','.join(at)}{flag}")
print("e range:",min(lines['e']),max(lines['e']))
print("rows with line 6 <= 3:",[(x,n) for x,n in lines["6 L1+L2-4-8z0-2y0-12-8e"] if x<=3])
print("rows with D <= 296510:",[(x,n) for x,n in lines["D (a+2000000-4T-25)"] if x<=296510])
for n,T,a in extra: print(n,"D",a+2000000-4*T-25,"E_r",4*T-2000001)
print("ALL PRINTED LOWER BOUNDS REPRODUCED" if ok else "MISMATCH")

assert __debug__ and ok
assert [(v,n) for v,n in lines["6 L1+L2-4-8z0-2y0-12-8e"] if v==1]==[(1,"S18"),(1,"S79")]
assert [n for v,n in lines["D (a+2000000-4T-25)"] if v==296501]==[f"S{i}" for i in range(1,18)]
assert all(a+2000000-4*T-25==300095 for n,T,a in extra)
assert all(v==59 for v,n in lines["3 min_i 5(99999-L_i)-(5*2^(i-1)-3)e"])
