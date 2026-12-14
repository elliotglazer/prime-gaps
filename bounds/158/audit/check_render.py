"""Compare fresh and distributed page images. Verify the finite change of variables."""
from pathlib import Path
from itertools import product
import sys
import pymupdf as pdf

assert __debug__
paper = Path(__file__).resolve().parents[1] / "manuscript/prime-gaps.pdf"
with pdf.open(paper) as a, pdf.open(sys.argv[1]) as b:
    assert len(a) == len(b) == 146
    assert not a.needs_pass and a.embfile_count() == 0
    links = 0
    for p, q in zip(a, b, strict=True):
        assert p.rect == q.rect and len(p.get_text()) >= 820
        assert all(p.rect.contains(pdf.Rect(w[:4])) for w in p.get_text("words"))
        assert "??" not in p.get_text()
        for link in p.get_links():
            if link["kind"] in (pdf.LINK_GOTO, pdf.LINK_NAMED):
                assert 0 <= link["page"] < len(a)
                links += 1
        rendered = [t.get_pixmap(dpi=144, alpha=False, annots=False).samples for t in (p, q)]
        assert rendered[0] == rendered[1], ("page pixels", p.number+1)
    assert links == 774
    print("All 146 pages match at 144 dpi in RGB, 774 internal link destinations valid")

total = changes = 0
for p in (3, 5, 7, 11, 13):
    def inv(i):
        return pow(i, -1, p)

    for h, nu, b, c in product(range(p), repeat=4):
        left, right, d = (h-nu*b) % p, (h-nu*c) % p, (c-b) % p
        if not d or not left or not right:
            continue
        x, y, a = (inv(nu*left), inv(nu*right), -1) if nu else (b, c, -h*h)
        # C=1 suffices since both sides scale by the same unit C.
        arg = left * right * inv(d) % p
        assert a * inv(x-y) % p == arg
        assert a * inv(y-x) % p != arg
        total += 1
        changes += nu != 0
print("Checked (4.4) with d=b'-b in", total, "cases including", changes, "nonlinear changes")
print("Reversing the denominator alone failed in every tested case")
