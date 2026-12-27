# P3: why the V_CB integrations stop with ierr 2 (step < 1e-45) and ierr 1 (20000 steps)

Code: ~/Desktop/relaxation_framework/drivers/vapor_faces/vfc_t5d/vfc_t5d.f90 (types prob, seld; xifun 768, rhsf 808, build_prob 743, radau5 903, run_t5 1209).
Model V_CB: d xi/dt = J = JB - L Xi(xi), xi=[Bl,Bg,C,Bv], xi(0)=0, t in [0,1];
 m_v=m_v0+xi_3+xi_4, m_a=m_a0-xi_4, m_g=m_v+m_a, Y=m_v/m_g; Xi_4=Y, Xi_3 has RT ln x(Y). dm_v/dt=J_3+J_4, dm_a/dt=-J_4, J_4=rBv(Y^B-Y).
Hypothesis (lead): the exact m_a cannot cross 0 (at Y=1, dm_a/dt=rBv(1-Y^B)>=0); it crosses numerically because of the absolute tolerance
 1e-14 m_g0 on the masses, and the run then stalls. 392 of the 394 ierr 2 runs of set E end with min(m_v,m_a)/m_g0 in (-1e-12,0).

Data: ../t5d_bins/res_E_{1,2}.bin, res_D_{1..5}.bin (selected draws of the last session, read as run_t5 does with chunk<0); index variant 4 = V_CB.
1. Trajectories with the present radau5 of draws 253, 13106, 25476, 42951 (ierr 2) and 2663 (ierr 1) of set E: t, h, m_v/m_g0, m_a/m_g0, m_g/m_g0,
   1-Y, the four J, about 40 lines per draw log-spaced towards the stop, to files; a 6-line summary per draw.
2. Same problem in the variables u=[xi_1, xi_2, ln m_v, ln m_a] (d ln m_v/dt=(J_3+J_4)/m_v, d ln m_a/dt=-J_4/m_a; 1-Y=m_a/m_g and 1-x computed from
   m_a, never as a difference from 1; xi_3=(m_v-m_v0)+(m_a-m_a0), xi_4=m_a0-m_a), same Radau IIA 5, relative tolerance 1e-12 on the masses,
   analytic Jacobian; stop with ierr 4 when m_g<1e-8 m_g0. Validate on 200 draws with ierr(4)=0: xi equal to the stored V_CB to the old tolerance.
3. Run all V_CB ierr 1 and ierr 2 draws of E and of D in these variables: how many reach t=1, how many end with m_g->0 (and at which t), how many
   still fail and why. For those that reach t=1: smallest m_a/m_g0 along the path.
4. For ALL ierr 4 draws (old ones plus the new ones): table of the time at which the gas vanishes (decades), VF, S, S^B, mu_C, mu_Bv
   (min, median, max), Y at the stop, the mass rate J_3 at the stop times dt over m_g0, and whether J_3 still condenses there.
Save the end states of item 3 to a text file (draw, ierr, xi(1:4)) with 33 digits.
