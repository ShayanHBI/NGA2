# Spec: donor value of cells that pass more gas in a step than they hold (Python, `python lowgas.py`)
Import ../modflux/modflux.py (m), ../modflux/fitdiag.py, ../oblique/oblique.py (o); do not edit them. ../newcases/newcases.py shows how a case is set up and has cached flow solves in ../newcases/nscache.
Env: source ~/venv/combustion/bin/activate, OMP_NUM_THREADS=1, up to 8 processes, foreground, each part about one minute at most. Report failures as numbers, tune nothing.

## 1. Scheme (y = Y - Y_I, one plane value; per cell: gas mass before/after the step m0, m1; per face: mass flux M_f>=0 from donor U to receiver, ratio r_f>=0, G_f=M_f*r_f)
Continuity: m1 = m0 + dt*(sum_in M - sum_out M).
Ample cell: dt*sum_out G <= m0. Donor value yb = y0 (start value). Other cells ("low"):
  yb_i = (m0 y0 + dt*sum_in G yb_U)/(m1 + dt*sum_out G).
Low cells feeding low cells: Jacobi passes, starting from yb=0 in the low cells, K passes.
Update of every cell in flux form with the final yb: m1 y1 = m0 y0 + dt*sum_in G yb_U - dt*sum_out G yb_i.

## 2. Part A, random networks (exact algebra)
Random directed graphs of 50 cells, div-free or not (m1 from continuity, reject m1<0), m0 over 12 decades including exact zeros, M over 3 decades, r uniform in [0,1.5] and a second set r=1, y0 in [0,1]; include chains and closed loops of low cells. 1e4 networks.
Print: conservation of sum(m1 y1) (relative); min y1 for K=1,2,3,10 (claim: never negative for any K); for r=1 max y1 with K converged (claim: <=1) and uniform y0=1 stays 1; residual |y1-yb| of low cells against K for chain length L (claim: zero to round-off for K>=L, L = number of low cells in the longest chain); donor value y0 used in all cells (naive explicit): fraction of networks with y1<0 and the worst value.

## 3. Part B, time marching in 2D against the steady coupled solution
Geometries: flows S and P, r = 0.6, 1.2, 3.1, 5.0, angles 10, 22, 37, 52, plane positions: 24 uniformly spaced over one period (so that small cells occur; use exact flow, no Navier-Stokes solve: phi = exact face fluxes). Unit density, m = gas area of the cell, steady flow so m0=m1. Convected value: `mod` on the set I+1 with the ratio of Faces.ratio, true ell, WENO on the other faces with frozen weights taken from the converged steady solution (so the scheme is linear). Plane exchange D*AI/deff (Leveque), conduction as in Energy.
Steady reference: m.solve on the same geometry.
March: (1) transport by section 1 (faces outside the set I+1: explicit WENO value of the start state); (2) backward Euler for conduction and plane exchange over dt, all cells coupled (one factorisation). Start from the reference solution and march until the plane flux changes by less than 1e-9 relative per flow time dx/U, or 60 flow times (U: largest speed on the wetted faces within 4 cells of the plane).
Time steps: CFL = U dt/dx = 0.035, 0.1, 0.35. Cells with volume below 1e-9 are not interfacial (as in oblique.py).
Variants: V1 the scheme; V2 naive explicit donor in all cells; V3 = V1 with the exchange step seeing the gas that passes through: for a low cell without low receivers, in step (2) add dt*sum_out G to its capacity (rows: (m1+dt*sum_out G)*(y'-y1) + exchange terms = 0) and give each receiver dt*G_f*(y'_i - y1_i) as a source in the same implicit solve (one linear system; conservative).
Print per CFL and variant: stable or not (number of geometries that blow up or go negative below -1e-10); plane flux over the windows relative to the reference: mean, rms, max of the error in %; the same for the plane flux of the low cells alone; number of low cells, their share of the plane length, largest nu = dt*sum_out G/m0.

## 4. Output
lowgas.py, results.txt. Return: the numbers (max 40 lines) and every departure from this spec.
