"""
Convergence test for the tilted channel (walls y = 0.1x + 0.11 and 0.1x + 0.81,
flow u = 1, v = 0.1 along the walls) with SRD on.  The walls cut every row at
every volume fraction, so any refinement factor is fine; the default sequence
doubles.  The density sin(2 pi x) cos(2 pi y) + 2 is advected to t = 0.5.

Usage, with CLAW and PYTHONPATH set and xamr built in this directory:
    python convergence.py              # runs nref = 1 2 4 8, then prints the table
    python convergence.py 1 2 4        # a subset
    python convergence.py --analyze    # only recompute the table from existing runs
Each run goes in a subdirectory conv_<nref>/; nref = 1, 2, 4, 8 take about
1, 5, 22 and 140 s with the debug flags in the Makefile.

The error columns come from disjointErrPlanes*.dat written by outtec.f/dumptec.f:
x, y, ErrRho, ErrRhoU, ErrRhoV, ErrE, Xcent, Ycent, ncount, numHoods, iir, jjr,
i, j, k, volFrac, mptr   (every cell is listed four times, once per corner).
With ghostOut = True the file also holds ghost cells; only interior cells are used.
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
NGHOST = 4                # must match setrun.py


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
    i, j = a[:, 12].astype(int), a[:, 13].astype(int)
    interior = (i > NGHOST) & (i <= NX * nref + NGHOST) & (j > NGHOST) & (j <= NY * nref + NGHOST)
    a, i, j = a[interior], i[interior], j[interior]
    h = 1.0 / (NY * nref)
    err, vf = np.abs(a[:, 2]), a[:, 15]
    cut = vf < 0.999
    small = vf < 0.5                    # the cells SRD merges (areaFrac = 0.5)
    ci, cj = i[cut], j[cut]
    dist = np.array([np.max(np.abs([ci - ii, cj - jj]), axis=0).min() for ii, jj in zip(i, j)])
    band = dist <= 3                    # cut cells and 3 cells around them
    return dict(h=h, ncell=len(a), ncut=int(cut.sum()), nsmall=int(small.sum()),
                L1=(err * vf).sum() * h * h,
                L1cut=(err * vf)[cut].sum() / vf[cut].sum(),   # volume-averaged over cut cells
                max=err.max(), maxcut=err[cut].max(),
                maxsmall=err[small].max() if small.any() else 0.0,
                maxint=err[~band].max(),
                L1int=(err[~band] * vf[~band]).sum() * h * h,
                minfrac=vf[cut].min())


def table(nrefs):
    keys = [('L1', 'L1 rho'), ('L1cut', 'L1 cut'), ('max', 'max rho'), ('maxcut', 'max cut'),
            ('maxsmall', 'max small'), ('maxint', 'max int'), ('L1int', 'L1 int')]
    print('%-10s %7s %5s %5s' % ('grid', 'cells', 'cut', 'small') +
          ''.join(' %9s %5s' % (lab, 'rate') for _, lab in keys) + ' min frac')
    prev = None
    for n in nrefs:
        r = errors(n)
        if r is None:
            print('nref=%d: no output' % n)
            continue
        line = '%4dx%-5d %7d %5d %5d' % (NX * n, NY * n, r['ncell'], r['ncut'], r['nsmall'])
        for k, _ in keys:
            rate = '' if prev is None or r[k] == 0 or prev[k] == 0 else \
                '%5.2f' % (np.log(prev[k] / r[k]) / np.log(prev['h'] / r['h']))
            line += ' %9.2e %5s' % (r[k], rate)
        print(line + ' %8.1e' % r['minfrac'])
        prev = r
    print('(L1 rho = sum |err| vol; L1 cut = sum |err| vol / sum vol over cut cells;'
          ' small = volume fraction < 1/2, the cells SRD merges;'
          ' max int, L1 int exclude cut cells and the 3 cells around them)')


if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if a != '--analyze']
    nrefs = [int(a) for a in args] or [1, 2, 4, 8]
    if '--analyze' not in sys.argv:
        for n in nrefs:
            run(n)
    table(nrefs)
