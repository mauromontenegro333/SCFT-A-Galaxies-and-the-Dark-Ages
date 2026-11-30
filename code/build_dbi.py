"""Build a distinct executable with the added spatial operators set to zero.
Start from an independent copy of the already-built and patched CLASS tree."""
from pathlib import Path
import os
import shutil
import subprocess
import sys
from common import EARLY,ROOT
src=EARLY/'build/class_scft/classy-3.3.4.0'
dest=Path(os.environ.get('BS_BUILD',ROOT/'build/bs-class')).resolve()
if not dest.exists():
    shutil.copytree(src,dest)
file=dest/'source/perturbations.c'
old=file.read_text()
a='const double b=0.5e-170*x, L=2.+3.*b, lx=0.5e-30*x;'
b='const double hi=4.e-30*x+(double)(3.e-340L*(long double)x*x);'
if a in old:
    assert old.count(a)==1 and old.count(b)==1
    file.write_text(old.replace(a,'const double b=0., L=2., lx=0.;').replace(b,'const double hi=0.;'))
else:
    assert 'const double b=0., L=2., lx=0.;' in old
subprocess.run(['make','-j2','class'],cwd=dest,check=True)
