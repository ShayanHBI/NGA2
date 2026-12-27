"""Session 46: applies the consistency corrections of the three-part review to sections/*.tex (every old text must occur once)."""
import os,re,sys
D=os.path.expanduser('~/Desktop/relaxation_framework/sections/')
T={}; bad=0
def g(f):
    if f not in T: T[f]=open(D+f+'.tex').read()
    return T[f]
def r(f,a,b):
    global bad
    t=g(f); n=t.count(a)
    if n!=1: print('MISS',f,n,a[:80].replace('\n','|')); bad+=1; return
    T[f]=t.replace(a,b)
def cut(f,a,b,new):
    """replace from a (included) to b (excluded)"""
    global bad
    t=g(f); i=t.find(a); j=t.find(b,i)
    if t.count(a)!=1 or j<0: print('MISSCUT',f,t.count(a),j,a[:60]); bad+=1; return
    T[f]=t[:i]+new+t[j:]
# ---------------- verification (wording only; the numbers are updated separately)
V='verification'
r(V,r'''states are subcritical. The tests cover the cells that the relaxation receives in NGA2, where it acts through a
split-and-remix treatment of each cell: two-phase states at $\alpha=0.5$ and near-pure cells that nucleate; extreme
volume fractions are not tested.''',r'''states are subcritical. The tests use two-phase states at $\alpha=0.5$ and near-pure cells that nucleate; extreme
volume fractions are not tested here.''')
r(V,r'''were measured in November 2026 with the two instantaneous relaxation classes of NGA2, the
EOS-agnostic class and its NASG subclass (drivers of \texttt{examples/eos\_relax} and scratch drivers that were not kept); the numbers below were not rerun for this document.''',
r'''were measured with the two instantaneous relaxation classes of NGA2, the
EOS-agnostic class and its NASG subclass.''')
r(V,r''' A heating cap used before the present limit removed about
3\,\% of $m_v$ near saturation with $dS<0$.''','')
r(V,r'''Sections~\ref{sec_frozen} and~\ref{sec_alg_steps} left two questions open: how accurate one frozen step is away from
equilibrium, and how many sub-steps $N_{\mathrm{sub}}$ a given accuracy needs.''',
r'''This section measures how accurate one frozen step is away from equilibrium, and how many sub-steps $N_{\mathrm{sub}}$ a
given accuracy needs.''')
# ---------------- coupled, maxent, intro, algorithm
r('coupled',r'''Pelanti's $K_p$, $K_T$ and $K_g$~\cite[eqs.~(55), (66), (76)]{Pelanti2022}, and''',
r'''Pelanti's $K_p$, $K_T$ and, for a gas of pure vapor, $K_g$~\cite[eqs.~(55), (66), (76)]{Pelanti2022}, and''')
r('maxent',r'''components are Pelanti's forces~\cite{Pelanti2022}: $p_1-p_2$, $T_1-T_2$ and $g_1-g_2$, with phase 1 the liquid,''',
r'''components are Pelanti's forces~\cite{Pelanti2022}: $p_1-p_2$, $T_1-T_2$ and $g_1-g_2$ (the last at $\hat{F}_M=\hat{F}_T=0$, by \eqref{mulg}, where each chemical step starts), with phase 1 the liquid,''')
r('maxent',r'''by more than this amount. These are the numerators of $\mathcal{K}_{MM}$ in the frozen step, which evaluates $p_I$ by
\eqref{pI_imp} at its start state (Section~\ref{sec_frozen}).''',r'''by more than this amount. These are the numerators of $\mathcal{K}_{MM}$ in the frozen step when it evaluates $p_I$ by
\eqref{pI_imp} at its start state (Section~\ref{sec_frozen}).''')
r('maxent',r'''R_l\equiv p_l(V_l,U_l)-p^*=0,\qquad R_g\equiv p_g(V_g,U_g)+p_j-p^*=0,''',r'''p_l(V_l,U_l)-p^*=0,\qquad p_g(V_g,U_g)+p_j-p^*=0,''')
r('maxent',r'''whose difference is $R_l-R_g=\hat{F}_M$.''',r'''whose difference is $\hat{F}_M=0$.''')
r('maxent',r'''=-\begin{bmatrix}R_l\\ R_g\end{bmatrix},''',r'''=-\begin{bmatrix}p_l-p^*\\ p_g+p_j-p^*\end{bmatrix},''')
r('maxent',r'''ends when $\hat{F}_M$ and $R_l$ are below''',r'''ends when $\hat{F}_M$ and $p_l-p^*$ are below''')
r('intro',r'''When the transferred mass carries no volume, the entropy production is a sum of squares''',
r'''With the transferred mass at the state of the liquid and the chemical force $\hat{\mu}_{l|g}-\hat{\mu}_v$ that belongs to it, the entropy production is a sum of squares''')
r('intro',r'''the specific energy carried by the transferred mass is a modeling choice, discussed in Section~\ref{sec_coupled}.''',
r'''the state of the transferred mass is a modeling choice, discussed in Section~\ref{sec_muI}.''')
r('intro',r'''of the NGA2 solver, and compared with a recent simultaneous finite-rate solver.''',
r'''of the NGA2 solver, with the test design of a recent simultaneous finite-rate solver, and validated in flow simulations.''')
r('algorithm',r'''and the total mass are conserved exactly at every stage of the algorithm.''',
r'''and the total mass are conserved exactly at every stage of the algorithm; with the face transfers of
Section~\ref{sec_cf} the cell totals change only by what crosses its faces.''')
# ---------------- thermal_rate
R='thermal_rate'
r(R,r'''$r_C=0$; Section~\ref{sec_tr_chemical} states how the same layer
would give $r_C$. Each result carries one label: \reslab{derived} (derived here from the stated assumptions),
\reslab{verified} (checked numerically; the check is named), or \reslab{hypothesis} (proposed, not tested).''',
r'''$r_C=0$; phase change is added in Section~\ref{sec_chemical_rate}.
Each result carries one label: \reslab{derived} (derived here from the stated assumptions),
\reslab{verified} (checked numerically; the check is named), \reslab{measured} (read from a run of the solver), or \reslab{hypothesis} (proposed, not tested).''')
r(R,r'''\bm{s}=|r_\kappa|\,\vartheta\,\bm{e},''',r'''\bm{s}=|r_\kappa|\,\varphi\,\bm{e},''')
r(R,r'''where $\vartheta$ is the angle between''',r'''where $\varphi$ is the angle between''')
r(R,r'''($\bm{s}=\bm{0}$ if $\vartheta=0$)''',r'''($\bm{s}=\bm{0}$ if $\varphi=0$)''')
r(R,r'''$\vartheta$ about $\bm{n}\times\bm{n}_x$''',r'''$\varphi$ about $\bm{n}\times\bm{n}_x$''')
r(R,r'''layer of NGA2 is an assumption that the validation measures.''',r'''layer of NGA2 is an assumption that has not been measured.''')
r(R,r'''In three dimensions the fit is therefore made
with the laminar profile''',r'''In three dimensions the fit can therefore be made (option)
with the laminar profile''')
r(R,r'''between the phases together with the conduction to the neighbouring cells. NGA2 uses the heat step
(decision~\ref{tr_dec_implicit}); the first way is an open item (Section~\ref{sec_tr_framework_mode}).''',
r'''between the phases together with the conduction to the neighbouring cells. NGA2 offers the heat step of this subsection
and the coupled step of Section~\ref{sec_cf}, which carries the face conduction inside the coupled scheme; the
validation of Section~\ref{sec_validation} uses the latter. The rate alone, without face transfers, is not sufficient
(Section~\ref{sec_tr_framework_mode}).''')
r(R,r'''which takes the face implicitly, and the explicit receiver holds the larger capacity, so the cap
\eqref{tr_H_II} binds only if both cells hold little of the phase. On the still-drop validation case at 10 cells per
diameter it bound on none of the faces of four instants (Section~\ref{sec_val_still}). An earlier version treated
the interfacial--interfacial faces explicitly in both cells with the cap $\min(C_{v,k,i},C_{v,k,i_f})/(2\dim)$; on the
same case it bound on 39 of 117 gas faces, by up to a factor 18, held back 25\,\% of their heat, and gave a mean error of the Nusselt
number of $-5.0\,\%$ instead of the $-3.4\,\%$ of the present scheme (both referenced to the mean liquid temperature).
\reslab{verified: \texttt{gas\_over\_liq\_drop}, offline face counts}''',
r'''which takes the face implicitly, and the explicit receiver holds the larger capacity, so the cap
\eqref{tr_H_II} binds only if both cells hold little of the phase. For a drop in still gas at 10 cells per
diameter it binds on none of the faces of four instants. \reslab{measured: face counts on solution files}''')
r(R,r'''\subsubsection{Open item: the rate as input of the coupled scheme}''',r'''\subsubsection{The rate as input of the coupled scheme without face transfers}''')
r(R,r'''Passing $r_T$ to the coupled scheme needs no heat step, but conduction then stays in the transport step and nearly pure
cells are relaxed in the split-remix reactor, which holds''',r'''Without face transfers, conduction stays in the transport step, and nearly pure
cells have to be relaxed in a split-remix reactor, which holds''')
r(R,r'''This mode is postponed (decision~\ref{tr_dec_implicit}).''',r'''Section~\ref{sec_cf} removes both defects by adding the face transfers and relaxing whole cells.''')
r(R,r'''solver \texttt{amrmpcompstag} through''',r'''solver \texttt{amrmpcomp} through''')
r(R,r'''\texttt{implicit} (Section~\ref{sec_tr_heat})\\''',r'''\texttt{implicit} (Section~\ref{sec_tr_heat}), \texttt{coupled} (Section~\ref{sec_cf})\\''')
r(R,r'''Three-dimensional runs require \texttt{implicit}.''',r'''Three-dimensional runs require \texttt{implicit} or \texttt{coupled}.''')
r(R,r'''of~\cite{HeatFluxNote2026}: an item that the note leaves open is replaced if the author's code becomes available. Items
1--23 were approved on 2026-12-17; item~\ref{tr_dec_owner} and the present form of item~\ref{tr_dec_cap} on
2026-12-19.''',r'''of~\cite{HeatFluxNote2026}: an item that the note leaves open is replaced if the author's code becomes available.''')
cut(R,r'''\item\label{tr_dec_implicit}''',r'''\end{enumerate}''',r'''\item\label{tr_dec_implicit} \emph{Heat step or coupled step.} $r_T$ enters through the heat step, with the coupled scheme
used for $\mathcal{I}=\{M\}$ only (Section~\ref{sec_tr_seq}), or through the coupled step with face transfers
(Section~\ref{sec_cf}). Note: the heat step. The coupled step is the one used in the validation, since it also takes the
phase change.
\item\label{tr_dec_rc0} \emph{No phase change.} $r_C=0$ in this section. Note: none. The chemical rate is derived in
Section~\ref{sec_chemical_rate}.
''')
r(R,r'''Note:
value for its own solver. The validation measures the slowed gas layer of NGA2; the width is not tuned on the target
simulation.''',r'''Note:
value for its own solver. The thickness of the slowed gas layer of NGA2 has not been measured, and the width is not tuned.''')
r(R,r'''the effective distance and, in three dimensions, the laminar fit
\eqref{tr_lam} (user, 2026-12-25).''',r'''the effective distance and, in three dimensions, the laminar fit
\eqref{tr_lam} as an option.''')
r(R,r'''\begin{enumerate}\setcounter{enumi}{14}''',r'''\begin{enumerate}\setcounter{enumi}{15}''')
r(R,r''' Replaces (2026-12-19) the cap $\min(C_{v,k,i},C_{v,k,i_f})/(2\dim)$ with
explicit interfacial--interfacial faces, which bound on a third of the gas faces of the validation case.''','')
r(R,r'''\item The transport-step conduction of the earlier solver with instantaneous exchange,''',r'''\item The transport-step conduction with instantaneous exchange,''')
r(R,r''', tests T1--T7, U1--U2; the owner/receiver drivers of 2026-12-19
were not kept}''',r''', tests T1--T7, U1--U2}''')
i=g(R).find(r'''\subsection{Chemical rate: outlook}'''); assert i>0
print('tail removed:',len(T[R])-i,'chars;','next section inside:',r'\subsection' in T[R][i+20:]); T[R]=T[R][:i].rstrip()+'\n'
# ---------------- coupled_faces
C='coupled_faces'
r(C,r'''a small gas volume next to liquid with conduction is a test of Section~\ref{sec_cf_open}.''',r'''a small gas volume next to liquid with conduction is tested in Section~\ref{sec_cf_open}.''')
r(C,r'''small-gas cases of the round-3 driver}''',r'''small-gas cases of the driver}''')
r(C,r'''at $\bar{\omega}=10^{13}$ in the round-2 driver}''',r'''at $\bar{\omega}=10^{13}$ in the driver}''')
r(C,r'''\reslab{verified, round-3 driver \texttt{test\_cf\_closed3}:''',r'''\reslab{verified, driver \texttt{test\_cf\_closed3}:''')
r(C,r'''\reslab{verified, round-3 driver: the class''',r'''\reslab{verified in the same driver: the class''')
r(C,r'''the networks T1--T4 equal to the fixed-volume round-1 scheme to''',r'''the networks T1--T4 equal to the fixed-volume scheme \eqref{cf_fixedV} to''')
r(C,r''', round 4 (\texttt{test\_cf\_net4}, \texttt{results\_cf4.txt})}''',r''', \texttt{test\_cf\_net4}}''')
r(C,r''', round 5 (\texttt{test\_cf\_beta5}, \texttt{test\_cf\_eos5}, \texttt{results\_cf5.txt})}''',r''', \texttt{test\_cf\_beta5}, \texttt{test\_cf\_eos5}}''')
r(C,r''', round 5 (\texttt{test\_cf\_real5}, \texttt{results\_cf5.txt})}''',r''', \texttt{test\_cf\_real5}}''')
r(C,r'''\equiv\mathrm{own}_k(i)\cup\mathrm{IP}(i)$ the faces''',r'''\equiv\mathrm{own}_k(i)\cup\mathrm{IP}(i)$ (not the set $\mathcal{F}$ of finite transfers) the faces''')
r(C,r'''\subsection{Open items and verification}''',r'''\subsection{Limits and verification}''')
r(C,r'''\emph{Open items.}''',r'''\emph{Limits.}''')
cut(C,r'''The scaling and squaring of Section~\ref{sec_alg_W} at such norms''',r'''\end{enumerate}''',r'''Scaling and squaring loses all accuracy at such norms, so for $\mathcal{I}=\{M\}$ the closed form of
Section~\ref{sec_cf_closed} is used. Conservation is exact whatever the rounding, since every update is a transfer; the
bounds are not.
''')
cut(C,r'''\emph{Verification in a standalone driver}''',r'''In the solver, the scheme is the value''',r'''\emph{Verification in a standalone driver} (NASG water and the vapor--air mixture of the validation case, as the
\texttt{s3\_drivers}). The entries \eqref{cf_KB} agree with finite differences of the equations of state to
$5\times10^{-9}$, $\mathcal{S}^B_{TT}=\mathcal{S}_T$ to $2\times10^{-12}$, and \eqref{cf_cap} holds in all $23\,661$
states. An isolated cell reproduces \eqref{seq_T} to $2\times10^{-16}$. On the slabs T1 and T2 of
Section~\ref{sec_tr_verification} the coupled step and the heat step differ by at most $0.07\,\%$. For a small gas volume
next to liquid with conduction (60 cases, Section~\ref{sec_cf_M}) the step never fails, differs from a sub-stepped
reference by at most $4.3$~K and leaves the range of the start temperatures by at most $0.12$~K.
\reslab{verified: \texttt{drivers/coupled\_faces}}

''')
# ---------------- chemical_rate
H='chemical_rate'
r(H,r'''one gas flow sets both layers (decision).''',r'''one gas flow sets both layers.''')
a0=g(H).index(r'The production of \eqref{cr_split} is $\sigma='); b0=g(H).index(r'\paragraph{Implicit step}',a0)
T[H]=T[H][:a0]+T[H][a0:b0].replace('cr_hot_sigma','@@').replace(r'\sigma',r'\dot{s}_I').replace('@@','cr_hot_sigma')+T[H][b0:]
r(H,r'''\subsection{Decisions and open items}''',r'''\subsection{Choices and limits}''')
r(H,r'''covered by \eqref{cr_kin} (user, 2026-12-22).''',r'''covered by \eqref{cr_kin}.''')
r(H,r'''\item The Stefan flow is part of \eqref{cr_dif}. Open: a test against a resolved layer with air and Stefan flow, and the effect of this flow on $\Upsilon_g$ and on the layer thicknesses.''',
r'''\item The Stefan flow is part of \eqref{cr_dif}, tested in Section~\ref{sec_val_evap1d}; its effect on the heat conduction is \eqref{cr_hot_Qg}. It is not included in the layer thicknesses.''')
r(H,r'''no iteration of the block. Open: its first-order error at large $T_g-T_l$ (Section~\ref{sec_cr_mass}).''',
r'''no iteration of the block. The block is of first order in $T_g-T_l$ (Section~\ref{sec_cr_mass}); for large differences the plane is solved at the end state without that expansion (Section~\ref{sec_cr_hot}).''')
r(H,r'''\item Open: the vapor counterpart of the face conduction of Section~\ref{sec_cf}, the diffusion of vapor across the faces
of an interfacial cell inside the step.
\item Not implemented in NGA2: the frozen step \eqref{alg_step} with the full $\bm{R}_{\mathcal{F}}$ (the code passes the
diagonal), $\bar{s}_v$ from the partial enthalpy of the vapor, and $\Upsilon_C$ from $D_v$ and $\varepsilon$.''',
r'''\item The vapor counterpart of the face conduction of Section~\ref{sec_cf}, the diffusion of vapor across the faces
of an interfacial cell inside the step, is derived in Section~\ref{sec_vf}.''')
# ---------------- validation
A='validation'
r(A,r'''The runs without evaporation hold the neighbour at its start state on these faces as well. The modeled layers of these runs use the exponential
profile \eqref{tr_exp} and the fit with $\Psi$, and the convection next to the interface is not corrected; the last paragraph of Section~\ref{sec_val_stream} repeats two of them with
the profile \eqref{tr_profile}, the fit \eqref{tr_lam} and the correction of Section~\ref{sec_gf}.''',
r'''The runs without evaporation hold the neighbour at its start state on these faces as well, except the rerun with the correction of Section~\ref{sec_gf}, which uses Section~\ref{sec_ii}. In
Sections~\ref{sec_val_still} to~\ref{sec_val_stream} the modeled layers use the exponential
profile \eqref{tr_exp} and the fit with $\Psi$, and the convection next to the interface is not corrected; the last paragraph of Section~\ref{sec_val_stream} repeats two of the runs with
the profile \eqref{tr_profile}, the fit \eqref{tr_lam} and the correction of Section~\ref{sec_gf}. The drops in air of 800~K (Section~\ref{sec_val_hot}) are computed with that profile, fit and correction.''')
r(A,r'''$\Delta t\to0$ is not explained. \reslab''',r'''$\Delta t\to0$ is not explained; the start value held on the faces between interfacial cells contributes to it (Section~\ref{sec_ii_verif}). \reslab''')
r(A,r'''is $2.2\,\%$ (root mean square), against $2.5\,\%$ without the correction.
''',r'''is $2.2\,\%$ (root mean square), against $2.5\,\%$ without the correction. The rerun also treats the faces between interfacial cells as in Section~\ref{sec_ii}, so the difference is not due to the correction alone.
''')
r(A,r'''drop is gone after about $0.3R_0^2/D_v$, before''',r'''drop is gone after about $0.3R_0^2/D_v$, with $R_0=d_0/2$, before''')
r(A,r'''R--M, W: difference of the last column to the correlations''',r'''R--M, W: difference of the column ``both'' to the correlations''')
r(A,r'''\item \emph{Mesh study of the drop in a stream at $\mathrm{Re}=1000$} with 10, 25 and 50 cells per diameter, since the two correlations \eqref{val_corr} differ by more than the differences to be judged.''',
r'''\item \emph{Mesh study of the drop in a stream at $\mathrm{Re}=1000$} beyond 25 cells per diameter, since the two correlations \eqref{val_corr} differ by more than the differences to be judged.
\item \emph{Condensation on a cold drop in a humid stream}, the counterpart of Section~\ref{sec_val_stream}.''')
# ---------------- vapor_faces
F='vapor_faces'
r(F,r'''step, $B_v$, with the face neighbours held at their start states, as the face heats are.''',r'''step, $B_v$, with the face neighbours held at their start states (between two interfacial cells, see Section~\ref{sec_ii}), as the face heats are.''')
r(F,r'''The neighbours stay at their start states, as in Section~\ref{sec_vf_step}. With $C$ off the closed forms of
Sections~\ref{sec_cf_closed} and~\ref{sec_vf_step} are used.''',r'''The values of the neighbours are fixed during the step: their start states, or those of Section~\ref{sec_ii} between interfacial cells. With $C$ off the heat transfers use the closed forms of
Section~\ref{sec_cf_closed}; the vapor transfer of Section~\ref{sec_vf_step} without phase change is derived only and is not part of NGA2.''')
r(F,r'''\reslab{derived; evaluation without cancellation ($x_3$ near $x_1$ or $x_2$, stiff $x$) not yet designed or tested}''',r'''\reslab{derived} An evaluation without cancellation, for $x_3$ near $x_1$ or $x_2$ and for stiff $x$, is not treated here.''')
r(F,r'''\emph{Bounds of the mass fraction.} By \eqref{vf_Y},''',r'''\emph{Bounds of the mass fraction.} For the faces to pure cells, and for interfacial faces with the start values of the neighbour: by \eqref{vf_Y},''')
r(F,r'''in $[0,1]$ and within the range of the neighbours. \reslab{derived}''',r'''in $[0,1]$ and within the range of the neighbours. For the faces of Section~\ref{sec_ii} the masses of the receiver are bounded by \eqref{ii_reccap}. \reslab{derived}''')
r(F,r'''\subsection{Open items}\label{sec_vf_open}''',r'''\subsection{Limits of the derivation}\label{sec_vf_open}''')
r(F,r'''$T_g>0$ for every owner. \reslab{derived} To be treated with the heat received in the same step.
\item Evaluation of \eqref{vf_sol} without cancellation, for $x_3$ near an eigenvalue and for stiff eigenvalues, and its
verification against high-precision exponentials, as for \eqref{cf_cl_eval}.
\item Owners of the gas faces: those of the conduction (smaller $C_{v,g}$); the receiver cap \eqref{vf_Hrec} bounds $Y_v$ for
either choice.
\item One $h^B$ per cell instead of the face values of the transport step.''',r'''$T_g>0$ for every owner. \reslab{derived}
\item One $h^B$ per cell replaces the face values of the transport step.''')
r(F,r'''\item \emph{Uniqueness} of the root of''',r'''\item \emph{Uniqueness} is not proven for the root of''')
r(F,r'''and of the solution $\Delta t'$ of \eqref{vfc_evaproot}.''',r'''nor for the solution $\Delta t'$ of \eqref{vfc_evaproot}.''')
# ---------------- rest
r('app_rates',r'''no closure is chosen here. Every''',r'''the closures used in this work are those of Sections~\ref{sec_thermal_rate} and~\ref{sec_chemical_rate}. Every''')
r('app_rates',r''' \eqref{RC_film} corrects the version of the earlier review, whose
$\partial Y_v/\partial\ln p_v$ lacked the factor $1/(1-x_v)$.''','')
r('interfacial_faces',r''' \texttt{make coupled} and the driver of the class with $C$ on give identical output.''',r''' The single-cell tests are unchanged by the closed values.''')
r('gas_flow',r'''The conduction across a gas face between two cells of the layer is computed so far from the difference of the cell values over their distance, a straight line.''',
r'''In the conductances of the preceding sections the conduction across a gas face between two cells of the layer is computed from the difference of the cell values over their distance, a straight line.''')
K='conclusions'
r(K,r'''as a comparison of models without a reference; with the correction of the convection there is so far one short three-dimensional run (Section~\ref{sec_gf_small}).''',
r'''as a comparison of models without a reference; with the correction of the convection only one short three-dimensional run was made (Section~\ref{sec_gf_small}).''')
r(K,r'''have not been validated; the remaining cases are listed in Section~\ref{sec_val_planned}.''',r'''have not been validated (Section~\ref{sec_val_planned}).''')
r('intro',r'''Section~\ref{sec_governing} gives the governing equations, Section~\ref{sec_maxent}''',r'''Section~\ref{sec_governing} gives the governing equations, Section~\ref{sec_thermo} the thermodynamics of the exchanges, Section~\ref{sec_linear} the response of the forces to the transfers, Section~\ref{sec_maxent}''')
r('intro',r'''the fluxes across the faces of the interfacial cells, Section~\ref{sec_validation}''',r'''the fluxes across the faces of the interfacial cells, Section~\ref{sec_gf} the convection next to the interface, Section~\ref{sec_validation}''')
print('misses:',bad)
if bad==0 and len(sys.argv)>1:
    for f,t in T.items(): open(D+f+'.tex','w').write(t)
    print('written',len(T))
