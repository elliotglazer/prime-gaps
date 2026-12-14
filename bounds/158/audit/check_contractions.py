"""Sum binary64 inputs exactly, independently of the archived contraction code.
Argument is the scratch dir with mn0.bin through mn191.bin and dual.bin.
"""
from fractions import Fraction as F
from array import array
from pathlib import Path
import sys
from check_intermediate import marked as check_marked_intervals, paper
assert __debug__ and sys.byteorder=='little' and array('d').itemsize==8
directory=Path(sys.argv[1])
N=2*4*4*222*13
def read(file,n):
    block=array('d')
    block.fromfile(file,n*N)
    return block
def integers(block):
    # Scale by 2^512. Reject a nonzero value with a finer binary denominator.
    out=[]
    for v in block:
        x,d=v.as_integer_ratio()
        assert d.bit_length()<=513
        out.append(x<<(513-d.bit_length()))
    return out
S=[0]*3
L=[0]*2
with (directory/'dual.bin').open('rb') as dual:
    for h in range(192):
        with (directory/f'mn{h}.bin').open('rb') as product_stream:
            A=read(product_stream,2)
            assert not product_stream.read(1)
        D=read(dual,3)
        M=integers(A[:N])
        T=integers(A[N:])
        L[0]+=sum(map(abs,M))
        L[1]+=sum(map(abs,T))
        # Dual output order FF, FR, RR. Marked output order M, N.
        for k,(b,j) in enumerate([(M,1),(T,0),(T,2)]):
            a=integers(D[N*j:N*(j+1)])
            S[k]+=sum(a[i]*b[i]-a[i+1]*b[i+1] for i in range(0,N,2))
        if h%48==47:print('processed',h+1,flush=True)
    assert not dual.read(1)
L=[F(x,1<<512) for x in L]
assert L[0]<F('.23229') and L[1]<F('.04965')
assert F('1.001e-7')*L[0]<F('2.33e-8') and F('1.001e-7')*L[1]<F('4.98e-9')
print('absolute sums',*[float(x) for x in L])
text=(paper/'marked.tex').read_text(encoding='utf8')
values=[(F(s,1<<1024),F('1.001e-7')*L[int(k!=0)]) for k,s in enumerate(S)]
check_marked_intervals(text,values)
for k in range(3):
    changed=values.copy()
    changed[k]=(changed[k][0]+F('1e-6'),changed[k][1])
    try:
        check_marked_intervals(text,changed)
    except AssertionError as e:
        assert e.args==('ball containment',),e
    else:
        raise AssertionError('bad contraction accepted')
low=0
for k,w in enumerate([2,F(-26,25),F(-14,13)]):
    actual,uncertainty=values[k]
    print(k,'exact sum rounded for display',float(actual),'uncertainty',float(uncertainty))
    low+=w*actual-abs(w)*uncertainty
assert low>F('.0097397') and low-F('0.000130')>F('.0096')
print('All three perturbed contraction centres rejected')
print('conditional Q lower bound rounded for display',float(low-F('0.000130')))
