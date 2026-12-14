"""Exercise the actual PDF-to-price checker against isolated mutated inputs."""
import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from concurrent.futures import ThreadPoolExecutor

root = Path(__file__).resolve().parents[1] / "."
pdf = root / "manuscript/prime-gaps.pdf"
work = Path("gap158/manuscript")
team = Path("team/H32/gap158-v1/sources/team")
rows = Path("gap162/source/v1/rows.json")
prices = team / "J3/lower/lean/hat35prices.dat"


def run(expected=None, document=pdf):
    proc = subprocess.run(
        [sys.executable, "-X", "utf8", "-B", "reprice.py", str(document)],
        cwd=tmp / work, capture_output=True, encoding="utf8", timeout=120)
    if expected is None:
        if proc.returncode or "3477 pairs verified" not in proc.stdout:
            raise RuntimeError(proc.stdout + proc.stderr)
        print("Positive control passed")
    elif (proc.returncode != 1 or "AssertionError" not in proc.stderr
          or expected not in proc.stderr):
        raise RuntimeError(f"Expected refusal at {expected}\n{proc.stdout}{proc.stderr}")
    else:
        print("Rejected mutation at", expected)


with TemporaryDirectory() as directory:
    tmp = Path(directory)
    for path in (work / "check.py", work / "reprice.py", rows, prices,
                 team / "H32/hat35.dat", team / "J3/lower/lean/hat35.dat",
                 team / "J3/lower/bare35seed.json",
                 team.parent / "gap162/source/v1/mix.json"):
        (tmp / path).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(root / "computations" / path, tmp / path)
    run()
    # Alter the printed input alone. Rebuild in isolation and require rejection
    # at the intended comparison. A failed build cannot satisfy this test.
    cases = [
        ("chapters/data.tex", b"field is $104$", b"field is $103$", "plain.count(rule)"),
        ("chapters/data.tex", rb"Use $d\cdot2^{52}$", rb"Use $d\cdot252$", "y[base]-y[i]"),
        ("chapters/prices.tex", rb"10^9D_q\rceil", rb"109D_q\rceil", "y[base]-y[i]"),
        ("chapters/prices.tex", b"E_0^2/N_i", b"E_0^3/N_i", "len(hits)==count"),
        ("chapters/costs.tex", rb"\right\rceil_{38}", rb"\right\rceil_{37}", "len(hits)==count"),
        ("chapters/costs.tex", rb"3300\cdot5^4", rb"3300\cdot54", "y[base]-y[i]"),
        ("chapters/data.tex", b"Z001 6CiJ", b"Z001 7CiJ", "and val(m)%65521"),
        ("chapters/data.tex", b"W001 000000Q0u", b"W001 000000Q0v", "and val(m)%65521"),
        ("chapters/data.tex", b"F001  65064868207467", b"F001  65064868207468", "assert int(num)==j"),
        ("chapters/data.tex", b"U001  65064868207467", b"U001  65064868207468", "assert int(num)==j"),
        ("specification.tex", b"&417142&417502&", b"&417142&417503&", "assert (sum(P),sum(Q))"),
        ("chapters/costs.tex", b"124/125", b"123/125", "assert parts=="),
        ("chapters/costs.tex", b"$.0699$. On products", b"$.0698$. On products", "assert parts=="),
        ("chapters/prices.tex", b"999999999998", b"999999999997", "assert int(total)"),
        ("chapters/prices.tex", b"33537418276914897", b"33537418276914896", "assert kp=="),
        ("chapters/prices.tex", b"(.0699)^j", b"(.0698)^j", "assert (num,div,small,div2)"),
        ("chapters/prices.tex", b"+35(X'-z_r)(1/p_r-1)", b"+36(X'-z_r)(1/p_r-1)", "assert len(matches)"),
        ("chapters/prices.tex", b"35Y(3.556)", b"35Y(3.555)", "assert constants=="),
        ("chapters/prices.tex", rb".694\bigl", rb".693\bigl", "assert constants=="),
        ("specification.tex", b"Y=.286600,", b"Y=.286601,", "assert shells=="),
        ("specification.tex", b"h=Y/3477", b"h=Y/3476", "assert shells=="),
        ("specification.tex", b"X'=3189h", b"X'=3188h", "assert shells=="),
        ("specification.tex", b"525858&399999", b"525858&399998", "assert P=="),
        ("specification.tex", b"286600(6379+i)", b"286600(6378+i)", "assert start=="),
        ("specification.tex", b"525887&400074", b"525888&400074", "assert example=="),
        ("specification.tex", b"532481&428231", b"532481&428232", "assert example=="),
        ("chapters/prices.tex", b"k_i=6379+i", b"k_i=6378+i", "assert start=="),
        ("specification.tex", b"350000&130000", b"350001&130000", "assert int(row[5])"),
        ("specification.tex", b"350000&130000", b"350000&130001", "assert 2*int(row[6])"),
        ("specification.tex", b"365000&---", b"365000&0", "assert row[6]"),
        ("chapters/data.tex", rb"subtract $5\cdot10^9", rb"subtract $6\cdot10^9", "assert len(hits)"),
        ("chapters/data.tex", b"Its factor $10^{-9}", b"Its factor $10^{-8}", "assert m[1]"),
        ("chapters/signed.tex", b"in units of $10^{-9}", b"in units of $10^{-8}", "assert m[1]"),
        ("chapters/signed.tex", b"includes the scale $10^{-9}", b"includes the scale $10^{-8}", "assert m[1]"),
        ("chapters/prices.tex", b"E_0=10^{34}", b"E_0=10^{33}", "assert m[1]"),
        ("chapters/prices.tex", b"R_p=10^{15}", b"R_p=10^{16}", "assert m[1]"),
        ("chapters/prices.tex", b"R_q=10^{13}", b"R_q=10^{14}", "assert m[1]"),
        ("chapters/prices.tex", b"R_q=10^{13}", b"R_q=1013", "assert all(1<baseline"),
        ("chapters/data.tex", b"10^{-13}", b"10^{-14}", "assert m[1]"),
        ("specification.tex", b"532888&430000", b"532889&430000", "assert levels=="),
        ("chapters/slabs.tex", b"23.680632001327476", b"23.680632001327477", "assert fields("),
        ("chapters/prices.tex", rb"3300\cdot625", rb"3301\cdot625", "assert re.findall("),
        ("chapters/data.tex", b"$3192$ through", b"$3193$ through", "assert cursor==len(data)"),
        ("chapters/data.tex", b"common denominator $10^{15}", b"common denominator $10^{16}", "assert (base["),
        ("chapters/costs.tex", b"3727180159415918365", b"37271801594159183650", "assert table("),
        ("chapters/prices.tex", b"2700172048053611395", b"27001720480536113950", "assert table("),
        ("chapters/data.tex", b"1000002,543023126", b"1000003,543023126", "assert mixture=="),
        ("chapters/data.tex", b".0999,.2199,.2760", b".0999,.2198,.2760", "assert radii=="),
        ("chapters/prices.tex", b"r_3=.2760", b"r_3=.2761", "assert len(price_radii)"),
        ("specification.tex", b"12.950966720631120", b"12.9509667206311209", "assert len(printed)")
    ]

    def test_pdf(case):
        index, (name, old, new, message) = case
        paper = tmp / f"mutant-{index}"
        shutil.copytree(root / "manuscript", paper)
        tex = paper / name
        original = tex.read_bytes()
        assert original.count(old) == 1
        tex.write_bytes(original.replace(old, new))
        subprocess.run(["tectonic","--untrusted","-C","main.tex"], cwd=paper,
                       check=True, timeout=120)
        run(message, paper / "main.pdf")

    # Every edit has its own working tree. The common data are read-only here.
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(test_pdf, enumerate(cases)))
    for name in ("H32/hat35.dat", "J3/lower/lean/hat35.dat"):
        profile = tmp / team / name
        original = profile.read_bytes()
        header, rest = original.split(b"\n", 1)
        for index in range(3):
            fields = header.split()
            fields[index] = str(int(fields[index]) + 1).encode()
            profile.write_bytes(b" ".join(fields) + b"\n" + rest)
            run("assert header==" if name.startswith("H32") else "assert (src/'J3/lower/lean/hat35.dat')")
        profile.write_bytes(original)
    signed = json.loads((tmp / rows).read_bytes())
    signed[0][3][0][1] += 1
    (tmp / rows).write_text(json.dumps(signed), encoding="ascii")
    run("assert C==json.loads")
    shutil.copyfile(root / "computations" / rows, tmp / rows)
    entries = (tmp / prices).read_text(encoding="ascii").splitlines()
    p, q = entries[2587].split()
    entries[2587] = f"{int(p)+1} {q}"
    (tmp / prices).write_text("\n".join(entries)+"\n", encoding="ascii")
    run("assert [[p,q]")
