# T10 start: vapor cap of a receiver with C on, and boiling with air (written at the end of session 19; nothing here is in the tex)

Labels: "tex" = already in the framework; everything else is the lead's first thoughts (hypothesis), to be derived again.

## A. Receiver cap vf_Hrec with C on (do first)
Setting (tex, sec_vf_faces, sec_cf_cap): a gas face between two interfacial cells is stepped by its owner i; the receiver r adds the opposite of the owner's face transfers
AFTER its own step. The caps are fixed at the start of the step, before any cell is solved. vf_Hrec bounds the sum of the received conductances H_v,f by beta_v,r*m_g,r,
with beta_v = exp(-x_3) from the C-off step.
1. Why it fails with C on: r may have lost vapor by condensation in its own step, so m_v,r' < Y_v^0*m_g^0*beta_v is possible. r then gives sum H_v,f (Y_r^0 - Y_i').
2. Condition for the vapor, worst case Y_i' = 0:  sum H_v,f * Y_r^0 <= m_v,r'.  For the air, worst case Y_i' = 1:  sum H_v,f * (1-Y_r^0) <= m_a,r'.
   With C off and no own faces both give sum H_v,f <= m_g, which is vf_Hrec with beta_v = 1.
3. C does not change the air, so the air bound only needs the own faces of r (vfc_comp gives m_a' explicitly for each m_g'). The vapor bound needs a lower bound of m_v,r',
   and m_v,r' is known only after the step of r.
4. Candidates: (a) a lower bound of m_v,r' from the start state, using the equilibrium that condensation cannot pass; (b) step the receivers first, then cap by their end state
   (order of the cells and MPI to be checked; r can also be an owner of other faces); (c) limit the owner's transfer by what r holds, applied equally to both cells (conservative,
   but it changes B_v after the solve). User rule: no flux clipping. (c) is close to that, so do not propose it without saying so.
5. A receiver whose gas vanishes (complete condensation, vfc_condU) has no gas to receive with; a receiver that evaporates completely has. Say what the face does in both cases.
6. Check also T_g of the receiver: the energy h^B*dm_v,f arrives with the vapor; heat cap cf_Hrec is separate (receiver lag with end values is an open item).
Outcome wanted: the bound in one page (PDF, as T8_note, T9_note), with a recommendation, before any tex edit. Quick check on a few two-cell states with dbl.py; no random draws.

## B. Boiling with air, p_v^e >= p_g (sec_cr_open 3)
Upsilon_C comes from the diffusion secant cr_dif, undefined for x_v^e >= 1. Not met below boiling (Stefan, d^2 drop), but the code needs a defined behaviour. To propose with A:
what Upsilon_C becomes there (kinetic conductance cr_kin alone is one candidate: hypothesis), whether it joins cr_dif continuously, and what it means for pure vapor,
where no diffusion resistance exists. Read sec_cr in chemical_rate.tex around cr_dif and cr_kin first.
