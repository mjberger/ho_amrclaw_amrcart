"""
Convergence test for the flat channel with cut cells of fraction 1/2 on every grid.

The walls in fbody.f are at y = 4.5/44 and y = 35.5/44, through the middle of a
cell on the 43x44 grid.  Refining by an ODD factor keeps them in the middle of a
cell, so every cut cell has volume fraction 1/2 on every grid and no SRD is
needed.  (An even factor would put the walls on grid lines.)  The density
sin(2 pi x) cos(2 pi y) + 2 is advected with u = 1, v = 0, p = 1 to t = 0.5.

Usage, with CLAW and PYTHONPATH set and xamr built in this directory:
    python convergence.py              # runs nref = 1 3 5 7 9, then prints the table
    python convergence.py 1 3 5        # a subset
    python convergence.py --analyze    # only recompute the table from existing runs
Each run goes in a subdirectory conv_<nref>/ and takes about 1, 11, 35, 86 and
170 s for nref = 1, 3, 5, 7, 9 with the debug flags in the Makefile.

The error columns come from disjointErrPlanes*.dat written by outtec.f/dumptec.f:
x, y, ErrRho, ErrRhoU, ErrRhoV, ErrE, Xcent, Ycent, ncount, numHoods, iir, jjr,
i, j, k, volFrac, mptr   (every cell is listed four times, once per corner).
"""
import glob
import os
import shutil
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TFINAL = 0.5
NX, NY = 43, 44           # the coarse grid; nref multiplies both


def run(nref):
    d = os.path.join(HERE, 'conv_%d' % nref)
    if os.path.isdir(d):
        shutil.rmtree(d)
    os.makedirs(d)
    os.chdir(d)
    sys.path.insert(0, HERE)
    import setrun
    rundata = setrun.setrun('amrclaw')
    c = rundata.clawdata
    c.num_cells = [NX * nref, NY * nref]
    c.output_style = 1
    c.num_output_times = 1
    c.tfinal = TFINAL
    c.output_t0 = False
    c.checkpt_style = 0
    rundata.write()
    shutil.copy(os.path.join(HERE, 'xamr'), 'xamr')
    t0 = time.time()
    with open('run.log', 'w') as log:
        rc = subprocess.call(['./xamr'], stdout=log, stderr=subprocess.STDOUT)
    nsteps = sum(1 for l in open('run.log') if 'AMRCLAW: level' in l)
    print('nref=%d  %dx%d  exit=%d  steps=%d  %.0f s' %
          (nref, NX * nref, NY * nref, rc, nsteps, time.time() - t0))
    os.chdir(HERE)


def errors(nref):
    files = sorted(glob.glob(os.path.join(HERE, 'conv_%d' % nref, 'disjointErrPlanes0*.dat')))
    if not files:
        return None
    a = np.array([[float(v) for v in l.split()] for l in open(files[-1])
                  if len(l.split()) == 17 and not l.startswith(' ZONE')])
    _, idx = np.unique(a[:, 12] * 100000 + a[:, 13], return_index=True)   # one copy per cell
    a = a[idx]
    h = 1.0 / (NY * nref)
    err, vf, j = np.abs(a[:, 2]), a[:, 15], a[:, 13].astype(int)
    cut = vf < 0.999
    band = np.zeros_like(cut)          # cut rows and 3 rows on either side
    for jr in np.unique(j[cut]):
        band |= np.abs(j - jr) <= 3
    return dict(h=h, ncell=len(a),
                L1=(err * vf).sum() * h * h,
                L1cut=(err * vf)[cut].sum() / vf[cut].sum(),   # volume-averaged over cut cells
                max=err.max(), maxcut=err[cut].max(),
                maxint=err[~band].max(),
                L1int=(err[~band] * vf[~band]).sum() * h * h,
                maxv=np.abs(a[:, 4]).max(),
                fractions=sorted(set(float(v) for v in np.round(vf[cut], 3))))


def table(nrefs):
    keys = [('L1', 'L1 rho'), ('L1cut', 'L1 cut'), ('max', 'max rho'), ('maxcut', 'max cut'),
            ('maxint', 'max int'), ('L1int', 'L1 int')]
    print('%-10s %8s' % ('grid', 'cells') +
          ''.join(' %9s %5s' % (lab, 'rate') for _, lab in keys) + '  max |rho v|')
    prev = None
    for n in nrefs:
        r = errors(n)
        if r is None:
            print('nref=%d: no output' % n)
            continue
        line = '%4dx%-5d %8d' % (NX * n, NY * n, r['ncell'])
        for k, _ in keys:
            rate = '' if prev is None else '%5.2f' % (np.log(prev[k] / r[k]) / np.log(prev['h'] / r['h']))
            line += ' %9.2e %5s' % (r[k], rate)
        print(line + '  %9.1e' % r['maxv'])
        prev = r
    print('cut-cell fractions:', ', '.join('%dx: %s' % (n, errors(n)['fractions']) for n in nrefs if errors(n)))
    print('(L1 rho = sum |err| vol; L1 cut = sum |err| vol / sum vol over cut cells;'
          ' max int, L1 int: excluding the cut rows and 3 rows on either side;'
          ' v and p are exact, so max |rho v| shows the roundoff level)')


if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if a != '--analyze']
    nrefs = [int(a) for a in args] or [1, 3, 5, 7, 9]
    if any(n % 2 == 0 for n in nrefs):
        sys.exit('use odd refinement factors: an even factor puts the walls on grid lines')
    if '--analyze' not in sys.argv:
        for n in nrefs:
            run(n)
    table(nrefs)
