# Chapman–Jouguet evaporation front at a sharp interface

**Status (2026-11-12): trial, not adopted.** Components verified standalone; in the solver the liquid-ahead state is not
selected and the front speed misses the experiment by 0.5x–8x. See `src/amrmpsolvers/staggered_port.md` §12.

Derivation of the interface mass flux used by `amrmpcompstag_cj` (removed from the repo on 2026-12-22; last in commit dbd82046), following Le Métayer, Massoni & Saurel,
*J. Comput. Phys.* 205 (2005) 567–610 (LMS05, Sec. 2–3), with the equation-of-state machinery written for any
`material`.

## 1. Two fluids

A superheated liquid evaporating through a front produces a liquid–vapor mixture in thermodynamic equilibrium (LMS05
Sec. 1). The flow therefore holds two fluids:

* **fluid 1, the metastable liquid**: one `material` (the liquid EOS), with pressure $p_l$, temperature $T_l$,
  density $\rho_l$, specific internal energy $e_l$. It is never relaxed toward saturation.
* **fluid 2, the equilibrium products**: the homogeneous-equilibrium mixture (HEM) of the same liquid EOS and a vapor
  EOS, in mechanical, thermal and chemical equilibrium. Pure vapor is the special case of a fluid-2 state outside the
  saturation dome.

Fluid 1 occupies volume fraction $\alpha$, fluid 2 the rest. The sharp interface between them is the front.

## 2. Equilibrium products (fluid 2)

**Saturation.** For a liquid EOS $L$ and a vapor EOS $V$ with Gibbs functions $g_L(p,T)$, $g_V(p,T)$, the saturation
pressure $p_s(T)$ is the root of
$$ g_L(p,T)=g_V(p,T). \tag{1}$$
For stiffened-gas or NASG pairs, (1) has two roots at fixed $T$; the physical one is the lowest, where the vapor is
less dense than the liquid. $T_s(p)$ is the inverse of $p_s(T)$.

**State from $(\rho,e)$.** Given the fluid-2 density $\rho$ and specific internal energy $e$:

1. *Vapor branch.* Let $p_V=p_V(\rho,e)$ and $T_V=T_V(\rho,e)$ from $V$. If $p_V\le p_s(T_V)$, the vapor is not
   supersaturated and the state is pure vapor: $Y=1$, $p=p_V$, $T=T_V$.
2. *Dome branch.* Otherwise the state is a saturated mixture at $T$, $p=p_s(T)$, with vapor mass fraction $Y$:
   $$ \frac1\rho = Y v_V(p,T)+(1-Y)v_L(p,T),\qquad e=Y e_V(p,T)+(1-Y)e_L(p,T). \tag{2}$$
   The first relation gives $Y(T)=\big(1/\rho-v_L\big)/\big(v_V-v_L\big)$, so (2) reduces to one equation in $T$:
   $$ r(T)=Y(T)\,e_V+\big(1-Y(T)\big)e_L-e=0. \tag{3}$$
3. *Liquid branch.* If the root of (3) has $Y<0$, the state is compressed liquid: $p=p_L(\rho,e)$, $T=T_L(\rho,e)$.

**Sound speed.** $c^2=(\partial p/\partial\rho)_s=(\partial p/\partial\rho)_e+\dfrac{p}{\rho^2}(\partial p/\partial e)_\rho$,
both derivatives of the map $(\rho,e)\mapsto p$ of the three branches. In the dome this is the equilibrium (HEM) sound
speed of LMS05 eq. (29).

## 3. Jump conditions across the front

Let subscript 0 denote the superheated liquid ahead of the front and the unsubscripted variables the products behind
it; $v=1/\rho$. In the frame of the front (speed $\sigma$) the mass flux is
$m=\rho_0(u_0-\sigma)=\rho(u-\sigma)$. Conservation of mass, momentum and energy (LMS05 eq. 12) give

* the **Rayleigh line**: $\;p-p_0=-m^2\,(v-v_0)$, i.e. $\;m^2=\dfrac{p_0-p}{v-v_0}$; $\hfill(4)$
* the **Hugoniot (Crussard) curve**: $\;e-e_0+\tfrac12(p+p_0)(v-v_0)=0$. $\hfill(5)$

Three relations (4, 5 and the fluid-2 EOS) hold four unknowns $(p,v,e,m)$: a **kinetic relation** closes the system.

## 4. Mixture Crussard curve

Fix the products pressure $p<p_0$. In the dome, $T=T_s(p)$ and $(v,e)$ follow from (2); (5) is linear in $Y$:
$$ Y(p)=-\frac{H_L}{H_V-H_L},\qquad H_k=e_k-e_0+\tfrac12(p+p_0)(v_k-v_0),\quad k=L,V, \tag{6}$$
with $v_k,e_k$ at $(p,T_s(p))$; this is LMS05 eq. (30) written with mass fractions. Then $v(p)=v_L+Y(v_V-v_L)$ and,
from (4), $m^2(p)$. If $Y(p)>1$ the products are superheated vapor: $v$ solves (5) with $e=e_V(p,v)$ instead. If
$Y(p)<0$ no products exist at that pressure.

## 5. Chapman–Jouguet kinetic relation

Differentiating (4) along the Crussard curve, $dp=-m^2dv-(v-v_0)\,dm^2$; where the Rayleigh line is tangent to the
Crussard curve, $dp/dv=-m^2$, hence $dm^2/dp=0$ (LMS05 eq. 32). On the deflagration branch $p<p_0$ this point is the
**maximum** of $m^2$; there the products leave at their own sound speed, $u-\sigma=c$ (LMS05 eq. 33), and the entropy
jump is maximal. Following Simões-Moreira & Shepherd and LMS05, the front runs at this point:
$$ m_{CJ}(p_0,T_0)=\max_{0<p<p_0} m(p). \tag{7}$$

**Existence.** The branch $p<p_0$ ends at $p=p_0$ with $v>v_0$ (constant-pressure deflagration, $m=0$) only if the liquid
ahead is superheated, $p_0<p_s(T_0)$. If $p_0\ge p_s(T_0)$ the liquid is stable and $m_{CJ}=0$: no front.

**Front speed.** Relative to the liquid ahead the front moves at $U=m_{CJ}/\rho_0$; a front facing liquid that moves at
$u_0$ has $\sigma=u_0-m_{CJ}/\rho_0$ along the direction from liquid to products.

## 6. Coupling to a sharp-interface finite-volume scheme

LMS05 solve a reactive Riemann problem at each interface inside a discrete-equations method. Here the front is the
VOF interface of a two-fluid finite-volume scheme in which both fluids share one velocity, and the CJ relation acts as
an interfacial source applied after the transport step (operator splitting, a departure from LMS05).

**Interface area.** The front lies where the interface is, and nowhere else. In a mixed cell of volume $V$ the front
area per unit volume $\Sigma$ is the area of its PLIC polygon divided by $V$. In a pure-liquid cell it is the area of
the faces shared with pure-products cells divided by $V$, so the front enters a liquid cell once its neighbour has
evaporated completely. A pure-liquid cell next to a mixed cell has $\Sigma=0$: the mixed cell carries the front. (A
smoothed indicator such as $|\nabla\alpha|$ would place front area inside the bulk liquid and let products creep into
it one cell per step.)

**State ahead of the front.** The liquid is stiff: in a mixed cell its pressure follows from $\rho_l=\alpha\rho_l/\alpha$,
and transport errors of relative size $\epsilon$ in that ratio change it by $\epsilon\rho_lc_l^2$, a large amount. Taking
$p_l$ of the cell as $p_0$ makes $m_{CJ}$, hence the recoil (10) below, follow that noise, with a feedback toward
tension. The products are compressible and their pressure $p_2$ in the cell is well conditioned. The front state is
therefore taken from the products side, as in the reactive Riemann problem of LMS05 where the products pressure is the
CJ pressure of the liquid ahead: with the liquid temperature $T_l$ of the cell,
$$ p_0:\quad p_{CJ}(p_0,T_l)=p_2,\qquad m=m_{CJ}(p_0,T_l), \tag{11}$$
solved by bisection on $p_0\in(p_2,p_s(T_l))$, $p_{CJ}$ being increasing in $p_0$. If no such $p_0$ exists ($p_2$ too
high for the superheat of the liquid) there is no front, $m=0$. In a mixed cell $p_2$ is the pressure of its products;
in a pure-liquid cell it is the mean pressure of its pure-products face neighbours.

**Conversion.** With the state 0 of (11), the liquid mass converted per unit volume in a step $\Delta t$ is
$$ \Delta m=\min\big(m_{CJ}(p_l,T_l)\,\Sigma\,\Delta t,\;\alpha\rho_l\big). \tag{8}$$
The demand $m_{CJ}\Sigma\Delta t$ belongs to the front, not to the liquid content of its cell. When a mixed cell holds
less liquid than its front demands (a thin sliver behind the plane), the rest is drawn from the liquid cell on the
liquid side of its PLIC plane (the neighbour across the face the normal points away from, along its largest
component):
$$ \Delta m_c=\min\Big(D_c+\sum_{n\to c}\max\big(D_n-\alpha_n\rho_{l,n},\,0\big),\;\alpha_c\rho_{l,c}\Big),\qquad
   D=m_{CJ}\Sigma\Delta t, \tag{12}$$
the sum running over the mixed neighbours $n$ whose liquid side is cell $c$, all quantities taken before the update.
Without (12) a front whose cell has been emptied to a sliver converts only the liquid that flows into that cell, and
never moves into the liquid behind it.

It leaves fluid 1 with the liquid's specific internal energy and specific volume and enters fluid 2:
$$ \alpha\rho_l \mathrel{-}= \Delta m,\quad (1-\alpha)\rho_2 \mathrel{+}= \Delta m,\quad
   \alpha\rho_le_l \mathrel{-}= \Delta m\,e_l,\quad (1-\alpha)\rho_2e_2 \mathrel{+}= \Delta m\,e_l,\quad
   \alpha \mathrel{-}= \Delta m/\rho_l. \tag{9}$$
Mass, total internal energy and volume are conserved; the momentum and kinetic energy of the cell are unchanged because
both fluids share the cell velocity. Fluid 2 receives the converted liquid at its own $(v,e)$ and, being an equilibrium
EOS, flashes it instantly (Sec. 2).

**Mechanical relaxation with recoil.** The cell's two fluids are then relaxed at constant total internal energy,
exchanging $p\,dV$ work at the interface pressure (the pressure relaxation of `relax_numerical`), but not to one
pressure: across the front the momentum balance (4) holds the liquid above the products by the recoil
$$ p_l-p_2=p_0-p_{CJ}=m_{CJ}^2\,(v_{CJ}-v_0), \tag{10}$$
which enters the relaxation as an interface pressure jump, added to any capillary jump. At the fixed point the products
pressure in the cell equals $p_{CJ}$ of the liquid state ahead, the closure of the reactive Riemann problem of LMS05
(products state at the CJ pressure of the superheated liquid). Without (10) the products expanding away from the front
pull the liquid of the cell into tension, $p_l<0$, where no deflagration exists and the front stops. No thermal or
chemical relaxation acts between the fluids: the front is the only phase-change mechanism, as in LMS05.

**What the kinetic relation controls.** Instantaneous equilibrium inside the products already converts each parcel of
liquid as completely as thermodynamics allows. What it cannot supply is the rate at which liquid reaches the front:
(8) sets that rate, and the conservation laws of the scheme then select the products state, which (4–5) say is the
CJ state for a steady front.
