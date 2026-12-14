"""Verify the ten calculation inputs directly against the public record."""
from pathlib import Path
import hashlib

root = Path(__file__).resolve().parents[1]
source = root / 'verification/INPUTS.sha256'
frozen = 'computations/team/H32/gap158-v1/'
names = ['enumeration/specification.py',
         'computations/gap162/source/v1/rows.json',
         'manuscript/manifest.sha256',
         frozen+'manifest.sha256']
names += [frozen+'sources/'+name for name in (
    'gap162/source/v1/mix.json', 'team/H17/freshrows.json', 'team/H32/hat35.dat',
    'team/J3/lower/bare35seed.json', 'team/J3/lower/lean/hat35prices.dat',
    'team/H32/mark35proof.sha256')]


def packet():
    return ''.join(hashlib.sha256((root/name).read_bytes()).hexdigest()+'  '+name+'\n'
                   for name in names).encode('utf8')


def check():
    if source.read_bytes() != packet():
        raise ValueError("The public calculation inputs do not match the release.")
    print("Verified",len(names),"calculation input digests")


if __name__ == "__main__":
    check()
