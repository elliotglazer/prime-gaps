"""Roundtrip frozen inputs using text from the typeset PDF."""
from pathlib import Path
from itertools import combinations_with_replacement as multisets
import json,string,sys,re,pymupdf as fitz,hashlib
root=Path('../..')
src=root/'team/H32/gap158-v1/sources/team'
pdf=fitz.open(sys.argv[1]);txt='\n'.join(p.get_text() for p in pdf)
print('Pages',len(pdf))
if 'partial' not in sys.argv[1]:
 assert '??' not in txt
 for bad in ('162-v08','H32/','H17/','H34/','Twin Prime','twin prime','scratch/','TODO','.py ','.tex ','.cpp','.json','.dat ','[?]'):
  assert bad not in txt,bad
alphabet=string.digits+string.ascii_uppercase+string.ascii_lowercase
def val(vec):
 ans=0
 for v in vec:ans=62*ans+alphabet.index(v)
 return ans
def decode(k):
 lines=[x.split() for x in txt.splitlines() if re.match('^'+k+r'\d{3}\s',x)]
 st=''
 for i,(l,m,c) in enumerate(lines,1):
  assert l==f'{k}{i:03d}' and (len(m)==104 or i==len(lines)) and val(m)%65521==int(c),(i,l,c)
  st+=m
 print(k,len(lines),len(st));return st
data=decode('Z')
assert len(data)==11315
cursor=0
def read(n):
 global cursor
 assert 0<n<=len(data)-cursor, "short record"
 r=val(data[cursor:cursor+n]);cursor+=n;return r
def at(i):assert cursor==i-1,(cursor,i)
flat=' '.join(txt.split())
def fields(pattern):
 matches=re.findall(pattern,flat)
 assert len(matches)==1,pattern
 return matches[0]
rows=re.findall(r'\bC([1-5]) (\d{6}) (\d{6}) (\d{6}) (\d+) (\d{6}) (\d+|—)(?= )',flat)
assert [row[0] for row in rows]==list('12345')
levels=[int(row[1]) for row in rows]
assert levels==[532888,534040,535192,537470,541220]
P,first,last=fields(r'Row t a ζ r I µ P (.*?) S1 (.*?) S81 (.*?) C1 ')
assert P=='525858 399999 0 0 — 199997/2'
start=int(fields(r'For 1 ≤i ≤81, row Si has, in the same units, t = ⌈286600\((\d+) \+ i\)/3477⌉, '
                 r'ζ = a/2, r = 0, I = 106 −3a/2, µ = \(3a −106\)/2\. Read the successive thresholds'))
assert start==6379==int(fields(r'These are ki = (\d+) \+ i through i = 81, followed by'))
schedule=[int(P.split()[0])]+[(286600*(start+i)+3476)//3477 for i in range(1,82)]
assert all(t*3477//286600==start+i for i,t in enumerate(schedule))
# Anchor each declaration independently. Text extraction alone also renders
# 10 followed by two baseline digits as the same string as a power of ten.
def printed_powers():
 for page in pdf:
  # Check every page. Two occurrences of the signed scale may move
  # to opposite sides of a page break after an unrelated edit.
  chars=[];heights=[]
  for block in page.get_text('rawdict')['blocks']:
   for line in block.get('lines',[]):
    for span in line['spans']:
     for c in span['chars']:
      if not c['c'].isspace():
       chars.append(c['c'])
       heights.append(c['origin'][1])
  text=''.join(chars)
  assert len(text)==len(heights)
  yield text,heights
pages=list(printed_powers())
def exponent(before,after,expected):
 pattern=re.escape(before)+'10(−?[0-9]+)'+re.escape(after)
 hits=[(m,g) for s,g in pages for m in re.finditer(pattern,s)]
 assert len(hits)==1, before
 m,g=hits[0]
 assert m[1]==str(expected).replace('-','−'),before
 start,end=m.span(1)
 baseline=g[start-1]
 assert abs(g[start-2]-baseline)<.1
 assert all(1<baseline-y<7 for y in g[start:end]),before
 return int(m[1].replace('−','-'))
offset=5*10**exponent('andsubtract5·','.Thisgives',9)
exponent('ζ=a/2,r=0,I=','−3a/2,µ=',6)
exponent('µ=(3a−',')/2.Readthesuccessive',6)
signed_power=exponent('Itsfactor','isappliedexactlyonce',-9)
exponent('contributions,inunitsof','.First,',signed_power)
exponent('whereVincludesthescale','.ByProposition',signed_power)
E=10**exponent('Integerrecurrence.SetE0=',',Rp=',34)
Rp=10**exponent(',Rp=','andRq=',15)
Rq=10**exponent('andRq=','.Indextherows',13)
assert Rq==10**(-exponent('Thescale','isappliedonlyafterdecoding',-13))
starts=list(map(int,fields(r'numbered from one, are C1 C2 C3 C4 C5 mixture ((?:\d+ ){5}\d+)\.').split()))
totals,nonzero=fields(r'The respective numbers of keys are ([\d, ]+), of which ([\d, ]+) have nonzero value\.')
totals,nonzero=[list(map(int,x.split(', '))) for x in (totals,nonzero)]
assert len(totals)==len(nonzero)==5
C=[]
for n,row in enumerate(rows):
 triple=list(map(int,row[2:5]))
 A,Z,R=triple
 assert int(row[5])==10**6-A-Z
 if n<3:
  assert 2*int(row[6])==min(3*A-10**6,2*(R+2*A-10**6))
 else:
  assert row[6]=='—' and R==0
 assert all(x%5000==0 for x in triple)
 a,z,r=(x//5000 for x in triple)
 at(starts[n]);m=200-2*a
 keys=list(range(1-r,1-m))+[0]
 for d in range(1,5):
  for b in multisets(range(m//4,(a-1)//4+1),d):
   q=[max(m,4*i) for i in b]
   if sum(q)<a or any(i<z and sum(q)-i<a for i in q):
    keys.append(d*2**52+sum(t*128**l for l,t in enumerate(b[::-1])))
 keys.extend(d*2**52 for d in range(5,2+(a-1)//m))
 assert len(keys)==totals[n]
 record=[]
 for key in keys:
  if data[cursor]=='0':cursor+=1
  else:record.append([key,read(6)-offset])
 assert len(record)==nonzero[n]
 C.append([a,z,r,record])
at(starts[-1])
unmarked=re.findall(r'Use the unmarked integer shares\s+(\d+),\s*(\d+),\s*(\d+)\s+at radii\s+'
                    r'\.(\d{4}),\s*\.(\d{4}),\s*\.(\d{4}),\s*respectively\.',txt)
assert len(unmarked)==1
shares=tuple(map(int,unmarked[0][:3]))
radii=tuple(map(int,unmarked[0][3:]))
assert radii==(999,2199,2760)
price_radii=re.findall(r'unmarked radii\s+r1\s*=\s*\.(\d{4}),\s*r2\s*=\s*\.(\d{4}),\s*'
                        r'r3\s*=\s*\.(\d{4}),\s*and let',txt)
assert len(price_radii)==1 and tuple(map(int,price_radii[0]))==radii
mixture=[[label,weight] for label,weight in zip(('small','r2199','r2760'),shares,strict=True)]
ranks,lengths=fields(r'rank ([1-4 ]+) length ([0-9 ]+) At rank one')
for rank,count in zip(map(int,ranks.split()),map(int,lengths.split()),strict=True):
 assert 0<count<=len(data)
 for _ in range(count):
  bins=[read(2)] if rank==1 else [20+read(1) for i in range(rank)]
  mixture.append([bins,read(6)])
assert cursor==len(data)
assert C==json.loads((root/'gap162/source/v1/rows.json').read_text())
assert mixture==json.loads((src.parent/'gap162/source/v1/mix.json').read_text())
print('All five signed tables & mixture exact')
knots=(src/'H32/hat35.dat').read_text().splitlines()
header=tuple(map(int,knots[0].split()))
assert header==(10**15,23680632001327476,12950966720631120)
# Text extraction alone conflates a power of ten with a four-digit integer.
scale_lines=[line["spans"] for page in pdf if "common denominator" in page.get_text()
             for block in page.get_text("dict")["blocks"] for line in block.get("lines",[])
             if "with common denominator" in "".join(s["text"] for s in line["spans"])]
assert len(scale_lines)==1
base,exp,dot=scale_lines[0][-3:]
assert (base["text"],exp["text"],dot["text"])==("10","15",".")
assert exp["origin"][1]<base["origin"][1] and int(base["text"])**int(exp["text"])==header[0]
printed=re.findall(r'\bc\s*=\s*(\d+\.\d{15})\s+and\s+b\s*=\s*(\d+\.\d{15})\.(?=\s|$)',txt)
assert len(printed)==1 and tuple(int(s.replace('.','')) for s in printed[0])==header[1:]
assert fields(r'cg = (\d+\.\d+) is the prefactor of g\.')==printed[0][0]
assert (src/'J3/lower/lean/hat35.dat').read_bytes()==(src/'H32/hat35.dat').read_bytes()
for z,N in [('F',202),('U',180)]:
 assert int(knots.pop(1))==N
 rs=re.findall(r'^'+z+r'(\d{3})'+r'\s+(-?\d+)'*5+r'(?=\s|$)',txt,re.M)
 assert len(rs)==N,(z,len(rs))
 for j,(num,*v) in enumerate(rs,1):
  assert int(num)==j and ' '.join(v)==knots.pop(1)
assert len(knots)==1
print('382 profile records exact')
data=decode('W');cursor=0;blocks=[]
assert len(data)==86962
lo,hi,lo2,hi2=map(int,fields(r'consecutive integers (\d+) through (\d+), then (\d+) through (\d+)\.'))
assert 0<lo<=hi<lo2<=hi2==3477
for j in [*range(lo,hi+1),*range(lo2,hi2+1)]:
 q=read(9);w=[]
 while len(w)<82:
  k=read(1)
  assert 0<=k<=9
  if k:w.append(read(k))
  else:
   copies=read(2)
   assert w and 0<copies<=82-len(w)
   w.extend([w[-1]]*copies)
 assert len(w)==82 and w[-1]>0 and w[-2]>0
 assert q>0 and j>3190 and (not blocks or (j>blocks[-1][0] and q>blocks[-1][1]))
 blocks.append([j,q,w])
assert cursor==len(data)
assert blocks==json.loads((src/'J3/lower/bare35seed.json').read_text())
print('282 blocks and 23124 shares exact')
print('sha256',hashlib.sha256(Path(sys.argv[1]).read_bytes()).hexdigest())
print('short pages',[(i+1,len(p.get_text())) for i,p in enumerate(pdf) if len(p.get_text())<820])
print('page bounds',[(p.number+1,tuple(round(x) for x in b[:4])) for p in pdf for b in p.get_text('blocks') if b[0]<65 or b[2]>530 or b[3]>805][:20])

# The decoder cannot infer these integer conventions from agreement on
# one data stream. Check their printed definitions and the script heights.
import unicodedata
plain=unicodedata.normalize("NFKC",''.join(s for s,_ in pages))
for rule in (
 'alphabet0–9,A–Z,a–z,inthatorder,withvalues0through61',
 'replacingtheaccumulatorby62timesitselfplusd',
 'modulo65521asafive-digitdecimalinteger,left-paddedwithzeros',
 'Thelengthofafieldis104exceptonthelastline',
 'Ifthenextdigitiszero,consumeonlythisdigitandusevaluezero.Otherwisereadsixdigits',
 'Atrankonereadtwodigitsforthesinglebin.Athigherrankdreaddindividualdigitsandadd20toeach',
 'Ineithercasereadsixmoredigitsfortheintegershare',
 'TakeninedigitsfortheintegerQ', 'Read82sharesinorder',
 'If1≤e≤9,reademoredigitsandappendtheirvalueasoneshare',
 'Ife=0,readtwomoredigitsforanintegerrandappendradditionalcopiesoftheprecedingshare',
 'Repetitionnevercrossesarecordboundary'):
 assert plain.count(rule)==1,rule

def script_positions(token,base,upper=(),lower=(),count=1):
 hits=[y[m.start():m.end()] for s,y in pages for m in re.finditer(re.escape(token),s)]
 assert len(hits)==count,token
 for y in hits:
  assert all(1<y[base]-y[i]<7 for i in upper),token
  assert all(1<y[i]-y[base]<8 for i in lower),token
script_positions('k=d252+',3,[4,5])
script_positions('d·252',2,[3,4],count=2)
script_positions('128d−i',2,[3,4,5],count=2)
script_positions("K0(q)'38'18",4,lower=[6,7,9,10])
script_positions('∅)⌉18',2,lower=[3,4])
script_positions('RowLists1018times',9,[10,11])
script_positions('d6=10−18⌈1018',4,[5,6,7,11,12])
script_positions('i1018di',2,[3,4],count=2)
script_positions('E20',0,[1],[2],3)
for index in 'qp':
 script_positions('⌈109D'+index+'⌉',2,[3],lower=[5])
script_positions('3300·54',5,[6])
script_positions('d4i−d4i−1',0,[1,5],[2,6,7,8])
script_positions('Ji=d2iL(di)',3,[4],[5])
print('Printed alphabet, widths, repetitions, key powers, ceilings and price scales checked')
