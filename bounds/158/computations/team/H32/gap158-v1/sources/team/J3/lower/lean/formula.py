from pathlib import Path
old=""" int a=inner?179800:200000,b=inner?239258:262938;
 return max(a,b-3*v/2)/d;"""
new=""" assert(v%2==0);
 return (inner ? max(179800,min(252920-3*v/2,325858-3*v))
               : max(200000,min(272938-3*v/2,346058-3*v)))/d;"""
for src in ('H14/gap-vbase.hpp','H14/gap-vcert.cpp','H31/gapgatecert31.cpp','H32/hat35base.cpp'):
 p=Path('../../..')/src
 t=p.read_text()
 if src.endswith(('hpp','31.cpp')):assert t.count(old)==1
 if src.endswith(('cert.cpp','31.cpp')):assert t.count('42000')==2
 if src.endswith('base.cpp'):assert t.count('0.00808834L')==1
 t=t.replace(old,new).replace('42000','49000').replace('../H32/hat35.dat','hat35.dat').replace('gap-vprices.dat','hat35prices.dat').replace('0.00808834L','0.008870L')
 Path(p.name).write_text(t)
