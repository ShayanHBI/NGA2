import os,re
D=os.path.expanduser('~/Desktop/relaxation_framework/'); S=D+'sections/'
def ed(f,reps):
    t=open(f).read()
    for a,b in reps:
        assert t.count(a)==1,(f,t.count(a),a[:80]); t=t.replace(a,b)
    open(f,'w').write(t)
# the section itself: symbols and wording
f=S+'interfacial_faces.tex'; t=open(f).read()
t=t.replace(r'\bm{\Theta}',r'\bm{\mathcal{X}}')
t=t.replace(r'\bm{H}\equiv\mathrm{diag}',r'\bm{\mathcal{H}}\equiv\mathrm{diag}').replace(r'\bm{H}',r'\bm{\mathcal{H}}').replace(r'\mathrm{diag}(H_{gg},H_{ll})',r'\mathrm{diag}(\mathcal{H}_{gg},\mathcal{H}_{ll})')
t=t.replace(r'\bm{q}=[q_l,q_g]^T',r'\delta\bm{Q}=[\delta Q_l,\delta Q_g]^T').replace(r'\bm{q}',r'\delta\bm{Q}')
open(f,'w').write(t)
i=t.index('This section replaces'); j=t.index(r'\subsection{Defect of the start value}')
t=t[:i]+r'''In Sections~\ref{sec_cf} and~\ref{sec_vf} a cell sees each neighbour at its start state during the whole step. For the faces between two interfacial
cells this section replaces that value in \eqref{cf_rate}, \eqref{cf_dQ}, \eqref{vf_rate} and \eqref{vf_dm}, and the weight in the receiver cap
\eqref{cf_Hrec}. The faces to pure cells do not change.

'''+t[j:]
open(f,'w').write(t)
ed(f,[(r'\label{sec_ii}',r'\label{sec_ii}'),
(r'is now its closed temperature, not its start temperature, so',r'is its closed temperature, not its start temperature, so'),
(r'with $C$ on. With',r'with $C$ on. With') if r'with $C$ on. With' in t else (r'\label{sec_ii_bounds}',r'\label{sec_ii_bounds}'),
(r'$C$ on $14\,\%$ before, below'+'\n'+r'$10^{-6}$ now; $C$ off $12\,\%$ before, $4.0\,\%$ now',r'with $C$ on $14\,\%$ with the start value and below'+'\n'+r'$10^{-6}$ with the closed value; with $C$ off $12\,\%$ and $4.0\,\%$'),
(r'the error is 1.5 to 5 times the former one.',r'the error is 1.5 to 5 times that with the start value.'),
(r'is within $25\,\%$ of the former one',r'is within $25\,\%$ of that with the start value'),
(r'The face heat stays first order',r'The face heat is first order'),
(r'as before.'+'\n'+r'\item \emph{Cost.}',r'as in Section~\ref{sec_cf_props}.'+'\n'+r'\item \emph{Cost.}'),
(r'\begin{table}[h]\centering\footnotesize',r'Table~\ref{tab_ii} gives the differences between the columns of a planar interface that is uniform along $y$: with the closed value they fall by five orders of magnitude or more.'+'\n'+r'\begin{table}[!htbp]\centering'),
(r'Largest difference between columns in the interfacial row.}',r'Largest difference between columns in the interfacial row, with the start value and with the closed value of the neighbour.}\label{tab_ii}'),
(r'\multicolumn{2}{c}{before} & \multicolumn{2}{c}{now}',r'\multicolumn{2}{c}{start value} & \multicolumn{2}{c}{closed value}'),
(r'$-1.41\,\%$ and $-1.70\,\%$ before;',r'$-1.41\,\%$ and $-1.70\,\%$ with the start value;'),
(r' The run was not continued to $t^*=2$.',''),
])
ed(S+'coupled_faces.tex',[
(r'$\mathcal{H}_{k,f}/\Delta t=k_{k,f}w_{k,f}A_f/d_{k,f}$ by \eqref{tr_HF}, so $r_{B_k}$ does not depend on $\Delta t$.',
 r'''$\mathcal{H}_{k,f}/\Delta t=k_{k,f}w_{k,f}A_f/d_{k,f}$ by \eqref{tr_HF}, so $r_{B_k}$ does not depend on $\Delta t$.

\emph{Interfacial neighbours.} Where the neighbour is itself an interfacial cell, its start temperature is a poor estimate of
what the face sees during the step, and two equal cells would exchange heat. Section~\ref{sec_ii} gives the value used for these
faces, with the face heat and the cap that belong to it. The present section is written with the start value for all faces and
applies as it stands to the faces to pure cells.'''),
(r'heat enters its two cells with opposite signs, so total energy is conserved exactly. \reslab{derived}',
 r'''heat enters its two cells with opposite signs, so total energy is conserved exactly. \reslab{derived} On a face between two
interfacial cells \eqref{ii_dQ} takes the place of \eqref{cf_dQ}, and is conservative for the same reason.'''),
('the neighbours at their start temperatures.\n',
 '''the neighbours at their start temperatures. For the faces between two interfacial cells the step is made twice, first with
these faces closed and then with the end temperatures of the closed steps as neighbour values (Section~\\ref{sec_ii}).
'''),
('before step~3 of Section~\\ref{sec_cf_step}.\n',
 '''before step~3 of Section~\\ref{sec_cf_step}. With the face heat \\eqref{ii_dQ} the receiver gives heat at the end temperature of its
closed step, and the weight to compare with is that of this temperature: $\\beta^{\\mathrm{cl}}_r$ of \\eqref{ii_betacl} takes the place of
$\\underline{\\beta}_{k,r}$ in \\eqref{cf_Hrec}. The bound and the tests of this section are those of \\eqref{cf_dQ} with \\eqref{cf_beta}.
'''),
(r'receivers; and the receiver cap \eqref{cf_Hrec} in place of \eqref{tr_H_II}.',
 r'receivers; and the receiver cap \eqref{cf_Hrec} in place of \eqref{tr_H_II}. Section~\ref{sec_ii} changes the last two for the'+'\n'+r'faces between interfacial cells.'),
(r'\item \emph{Receiver lag.} The analysis of Section~\ref{sec_tr_heat} assumes $T^A$ and is to be redone with $\langle T_k\rangle$.',
 r'\item \emph{Receiver lag.} Section~\ref{sec_ii_steady} removes the lag of Section~\ref{sec_tr_heat} in the implicit step for a receiver that owns'+'\n'+r'no interfacial face. In the exponential step, and for the other receivers, an error of first order in $\Delta t$ remains.'),
])
ed(S+'vapor_faces.tex',[
(r'\emph{Departure from the transport step: one $h^B$ per cell.}',
 r'\emph{Departure from the transport step: one $h^B$ per cell.} In a cell with interfacial neighbours $h^B$ is taken from the faces to pure cells'+'\n'+r'(Section~\ref{sec_ii_vapor}).'),
(r'$(\mathcal{H}_{v,f}/\Delta t)(Y^0_{v,i_f}-Y_v)$, with the neighbour at its start mass fraction.',
 r'$(\mathcal{H}_{v,f}/\Delta t)(Y^0_{v,i_f}-Y_v)$, with the neighbour at its start mass fraction (for an interfacial neighbour see'+'\n'+r'Section~\ref{sec_ii_vapor}).'),
('Each face transfer enters its two cells with opposite signs, so vapor,\nair and energy are conserved exactly.\n',
 'Each face transfer enters its two cells with opposite signs, so vapor,\nair and energy are conserved exactly. On a face between two interfacial cells the transfer is that of Section~\\ref{sec_ii_vapor}, with the\nmass fraction at which the closed step of the receiver ends in place of $Y^0_{v,i_f}$.\n'),
(r'm_v\'\ge Y_v^0\,\mathcal{H}^{\mathrm{rec}}_v,\qquad m_a\'\ge(1-Y_v^0)\,\mathcal{H}^{\mathrm{rec}}_v .'.replace("\\'","'")+'\n'+r'\end{equation}'+'\n',
 r"m_v'\ge Y_v^0\,\mathcal{H}^{\mathrm{rec}}_v,\qquad m_a'\ge(1-Y_v^0)\,\mathcal{H}^{\mathrm{rec}}_v ."+'\n'+r'\end{equation}'+'\n'+r'With the face transfers of Section~\ref{sec_ii_vapor} the receiver gives gas at the mass fraction of its closed step. This value takes the place of $Y_v^0$ in \eqref{vfc_rec} and in \eqref{vfc_recsub} below, and'+'\n'+r'\eqref{ii_reccap} is imposed together with \eqref{vfc_reccap}.'+'\n'),
])
ed(S+'thermal_rate.tex',[(r'\texttt{toy\_m5\_series.py}} On the validation case this term was not the dominant time error',r'\texttt{toy\_m5\_series.py}} Section~\ref{sec_ii_steady} treats this error in the coupled step. On the validation case this term was not the dominant time error')])
ed(S+'intro.tex',[(r'Sections~\ref{sec_thermal_rate} to~\ref{sec_vf}',r'Sections~\ref{sec_thermal_rate} to~\ref{sec_ii}')])
ed(S+'nomenclature.tex',[(r"$\underline{\beta}_k$ & lower bound of the weight of a cell's start temperature in its heat-step solve\\",
 r"$\underline{\beta}_k$ & lower bound of the weight of a cell's start temperature in its heat-step solve\\"+'\n'+
 r'$T^{\mathrm{cl}}_k,\,Y^{\mathrm{cl}}_v$ & end temperature and vapor mass fraction of the closed step, with all faces to interfacial neighbours closed (Section~\ref{sec_ii})\\'+'\n'+
 r'$\beta^{\mathrm{cl}}$ & weight of $T^{\mathrm{cl}}_k$ in the end temperature of the cell\\'+'\n'+
 r'$\bm{\mathcal{X}}_1,\,\bm{\mathcal{X}}_2$ & change of the end and of the mean temperatures of the cell per unit heat received at a constant rate\\')])
ed(D+'main.tex',[('\\input{sections/vapor_faces}\n','\\input{sections/vapor_faces}\n\\input{sections/interfacial_faces}\n')])
ed(S+'validation.tex',[(r'''are exchanged in the coupled step of Sections~\ref{sec_cf} and~\ref{sec_vf}, with the conductances of
Sections~\ref{sec_thermal_rate} and~\ref{sec_chemical_rate} and one sub-step. In the runs with evaporation, the receiver of
a face between two interfacial cells enters with the state that its own step gives when the faces to other interfacial cells
are closed, instead of its start state. The runs without evaporation were made before this change.''',r'''are exchanged in the coupled step of Sections~\ref{sec_cf} and~\ref{sec_vf}, with the conductances of
Sections~\ref{sec_thermal_rate} and~\ref{sec_chemical_rate} and one sub-step. The runs with evaporation treat the faces between two interfacial
cells as in Section~\ref{sec_ii}. The runs without evaporation hold the neighbour at its start state on these faces as well.''')])
print('ok')
