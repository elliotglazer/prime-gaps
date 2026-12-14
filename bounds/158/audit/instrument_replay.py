"""Add checks to disposable drivers after verifying the release manifests."""
from hashlib import sha256
from pathlib import Path
import sys


def once(text,old,new):
    assert text.count(old)==1,old
    return text.replace(old,new)


PINNED = {
    "bare35.py": "653b17b22d30333457e08ce9e3ad0a959c67bf99d518c535282692e35ebed4ec",
    "gap-vbase.hpp": "3f1a785245388402898e8f9412e9c81392ac631c64c7b9b896226bff57fcaf9f",
    "gap-vcert.cpp": "c3fd19d66ccd4066320669b26a345e0cc29add49003cc72ff2424fd4aa94568a",
    "gapgatecert31.cpp": "1fef345390f14118a00d4448881ff508d96973071f52c381767f17d3bbce335c",
    "hat.sh": "8c6b4f88d12f22178839f53d5f1c802ce4aac20f2ca75d859b5aecf85c2cc55d",
    "hat35base.cpp": "aec279076cbe8dd6f9eed38c50a552a092431ec525d5b093fe0e4be9a61cb732",
    "lean.sh": "6de4ab3962e05635b37d1d89c3860585e68821d7ef27cf20084aae98d0740c0a",
    "mark35freq.cpp": "84c9381e695b4d917123ea3ca6096849d8df42096f10f57034e57c1ebfec49f3",
    "mark35go.cpp": "ebcf4d9eb4dcf35c3606921c30c4a101f09f157fd58d266d4952493910b0e165",
    "mark35pair.cpp": "760c67b4bfc57ad9a4afdb4638726259fea68cbcde8b0841af0e1d179c9cf2b3",
    "mark35prod.cpp": "9e1783d0b30c0ddf16c065dc8437a0ede72845aba8eafa622f798c50c6d21770",
    "measured.sh": "2fd59d98a44ce1d3a88fad172291e671aadfa9ea1e8d1e81913f0547cf892a84",
    "replay.sh": "80238bdd6b74b5fd1a3e6a5d278375cd3f3baf3879f3f6690cae68596bc90ff6",
    "run.sh": "f90ec9ac570f8db82e25e9ea0c59cb28756f9c5199cfedb98a8bfc742c0410e5",
    "split_exact.py": "604c69ecb9046a62c289f8cbcf1e0981d1b3736f708f2629753b4a3e6ec9c632"
}


def verify(root,names):
    for name in names:
        digest=sha256((root/name).read_bytes()).hexdigest()
        assert digest==PINNED[name],name
        print("Executed source",digest,name,flush=True)


def drivers(out):
    driver=Path("replay.sh").read_text()
    marked=Path("sources/team/H32/mark35run.sh").read_text()
    lean=Path("checklean.sh").read_text()
    run=Path("sources/team/J3/lower/lean/run.sh").read_text()
    hat=Path("sources/team/H32/hat35run.sh").read_text()
    include='g++ -include "$AUDIT/check_worker.hpp" '
    for code,name,count in [(hat,"hat.sh",1),(run,"run.sh",4)]:
        assert code.count("g++ ")==count
        code=code.replace("g++ ",include)
        if name=="run.sh":
            code=once(code,"  python3 -B formula.py",
                      '  python3 -B formula.py\n  python3 -B "$AUDIT/instrument_replay.py" disks')
        (out/name).write_text(code)
    # Reproduce the exact, schedule-specific check without executing
    # either fitting archive or any historical price diagnostic.
    bare=Path('sources/team/J3/lower/bare35.py').read_text()
    current=bare[:bare.index('def setup(use,fit):')]+'''def setup(use,fit):
 assert fit is False
 os.chdir(team/'H20')
 import split_exact
 split_exact.use=use
 return split_exact.check(here/'bare35seed.json',True,1)
'''
    (out/"bare35.py").write_text(current)
    split=Path('sources/team/H20/split-check.py').read_text().split("if __name__=='__main__':")[0]
    a=split.index("    row=read(Path('../H17/freshrows.json'))")
    b=split.index("    last=3189;free=3190")
    split=split[:a]+'''    starts=[row[0] for row in use]+[10**6]
    a=[row[1] for row in use[1:-5]]
'''+split[b:]
    (out/"split_exact.py").write_text(split)
    lean=once(lean,'cd "$s/team/J3/lower/lean"', '''cd "$s/team/J3/lower/lean"
cp "$TMPDIR"/{bare35,split_exact}.py ../''')
    lean=once(lean,"for n in prep base mass virt;",
              'cp "$TMPDIR/run.sh" run.sh\nfor n in prep base mass virt;')
    (out/"lean.sh").write_text(lean)
    driver=once(driver,"bash checklean.sh",'bash "$TMPDIR/lean.sh"')
    # The older H32 computation is a quarantined reproducibility check.
    # Its prices and output must never feed the present marked contraction.
    driver=once(driver,"bash hat35run.sh >hat.new",'''bash "$TMPDIR/hat.sh" >hat.new
active=("$TMPDIR"/lean.*/team/J3/lower/lean)
test "${#active[@]}" = 1
for table in hat35freq.dat hat35gauss.dat; do cmp "$table" "${active[0]}/$table"; done
cmp "${active[0]}/hat35prices.dat" ../J3/lower/lean/hat35prices.dat
test "$(sha256sum hat35prices.dat | cut -c1-64)" != "$(sha256sum "${active[0]}/hat35prices.dat" | cut -c1-64)"
cp "${active[0]}/hat35prices.dat" hat35prices.dat
echo "Historical base isolated. Marked consumer uses the verified J3 price table."
sha256sum hat35prices.dat hat35gauss.dat hat35freq.dat''')
    driver=once(driver,"bash mark35run.sh",'bash "$TMPDIR/measured.sh"')
    marked=once(marked,'    g++ "${gccopts[@]}" -fopenmp "$n.cpp"',
                '    '+include+' -I. "${gccopts[@]}" -fopenmp "$TMPDIR/$n.cpp"')
    marked=once(marked,'g++ "${gccopts[@]}" ../H5/exportdual.cpp',
                include+'"${gccopts[@]}" ../H5/exportdual.cpp')
    marked=once(marked,'python3 -B mark35tri.py','''python3 -B mark35tri.py
for f in mark35leg.dat mark35tri.dat; do
    cmp "$f" "$AUDIT/../computations/team/H32/gap158-v1/sources/team/H32/$f"
done
sha256sum mark35leg.dat mark35tri.dat''')
    prod='"$S/mark35prod" 0 192 "$S"'
    pair='"$S/mark35pair" "$S" "$S/dual.bin"'
    marked=once(marked,prod,'''(cd "$S" && sha256sum p{0..295}.{bin,bnd} freq.log >"$TMPDIR/cell.sha256")
'''+prod+'''
cat "$S"/centres-{0..191}.txt >"$TMPDIR/centres.txt"
python3 -B "$AUDIT/check_background.py" hat35freq.dat "$TMPDIR/centres.txt"''')
    marked=once(marked,pair,'''(cd "$S" && sha256sum mn{0..191}.bin dual.bin >"$TMPDIR/pair.sha256")
'''+pair+'''
python3 -B "$AUDIT/check_contractions.py" "$S"
(cd "$S" && sha256sum -c --quiet "$TMPDIR/cell.sha256" && sha256sum -c --quiet "$TMPDIR/pair.sha256")
sha256sum "$TMPDIR/cell.sha256" "$TMPDIR/pair.sha256"
echo "Checked every marked work item: 296 cells and 192 frequency products"''')
    (out/"measured.sh").write_text(marked)
    (out/"replay.sh").write_text(driver)
    for target in ("mark35go","mark35prod","mark35pair","mark35freq"):
        name=target+".cpp"
        s=(Path("sources/team/H32")/name).read_text()
        if target=="mark35go":
            marker="void cell(int n,string path){"
            s=once(s,marker,marker+"\n arithmetic_check::Guard guard;")
        if target=="mark35prod":
            # The writer stores a double[80][13][384]. Treat the POSIX
            # mapping as bytes only. Never dereference it as an array of Z.
            s='#include <cstring>\n#include <cstddef>\n#include <type_traits>\n'+s
            a=s.index("using Data=Z[5][16][J+1][HZ];")
            b=s.index("struct Output{")
            s=s[:a]+'''static_assert(sizeof(double)==8 && sizeof(Z)==2*sizeof(double));
static_assert(std::is_standard_layout_v<Z> && offsetof(Z,y)==sizeof(double));
constexpr size_t cellbytes=5*16*(J+1)*HZ*2*sizeof(double);
const unsigned char* files[296];
void load(const string&dir){
 for(int j=0;j<296;j++){
    string s=dir+"/p"+to_string(j)+".bin";
    int fd=open(s.c_str(),O_RDONLY);assert(fd>=0);
    struct stat st;assert(fstat(fd,&st)==0&&st.st_size==cellbytes);
    void *p=mmap(nullptr,cellbytes,PROT_READ,MAP_PRIVATE,fd,0);
    assert(p!=MAP_FAILED);
    files[j]=static_cast<const unsigned char*>(p);
    assert(close(fd)==0);
 }
}
'''+s[b:]
            s=once(s,'Z z=(*files[q])[k][4*i+j][t][h];','''double xy[2];
       const size_t offset=(((16*k+4*i+j)*(J+1)+t)*HZ+h)*sizeof(xy);
       assert(offset+sizeof(xy)<=cellbytes);
       std::memcpy(xy,files[q]+offset,sizeof(xy));
       assert(std::isfinite(xy[0])&&std::isfinite(xy[1]));
       Z z(xy[0],xy[1]);''')
            s=once(s,'sizeof(Output));f.close();','sizeof(o->d));f.close();')
            s=once(s,'const char*>(o.get())','const char*>(o->d)')
            marker="void run(int h,const string&path,const array<Fourier,5>&bg){"
            s=once(s,marker,marker+'''
 arithmetic_check::Guard guard;
 FILE *centres=fopen((path+"/centres-"+to_string(h)+".txt").c_str(),"w");
 assert(centres);''')
            marker="A[s].v[4*i+j]={double(x.x.v*a),double(x.y.v*a)};"
            s=once(s,marker,marker+r'''
    auto converted=A[s].v[4*i+j];
    assert(fprintf(centres,"%d %d %d %d %a %a\n",s,h,i,j,converted.x,converted.y)>0);''')
            s=once(s,'auto left=make_unique<Field>()','assert(!fclose(centres));\n auto left=make_unique<Field>()')
        if target=="mark35pair":
            s=once(s,"struct Z2 {double x,y;};",
                   "struct Z2 {double x,y;}; static_assert(sizeof(Z2)==2*sizeof(double));")
        (out/name).write_text(s)
    verify(out,("hat.sh","run.sh","lean.sh","replay.sh","measured.sh",
                "bare35.py","split_exact.py","mark35go.cpp","mark35prod.cpp",
                "mark35pair.cpp","mark35freq.cpp"))


def disks():
    for src in ("gapgatecert31.cpp","gap-vbase.hpp"):
        path=Path(src)
        s=once(path.read_text(),"return up(sqrtl(x*x+y*y));",
               "R s=x*x+y*y;return arithmetic_check::norm(s,up(sqrtl(s)));")
        path.write_text(s)
    verify(Path("."),("gapgatecert31.cpp","gap-vbase.hpp","gap-vcert.cpp","hat35base.cpp"))


if __name__=="__main__":
    assert __debug__
    if sys.argv[1]=="disks":
        disks()
    else:
        drivers(Path(sys.argv[1]))
