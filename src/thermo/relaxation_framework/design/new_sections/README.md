# Sections waiting for main.tex (session 36)
- hot_plane.tex: IN main.tex (chemical_rate.tex).
- curved_layer.tex: left out of the document (user, 2026-12-26). NOT the accepted variant (Re 1000 +5.7 %, limit 5). Use only as a tested variant, if the user wants it.
- gas_flow.tex: IN main.tex since session 37 as sections/gas_flow.tex (that copy is the current one; symbols agreed; results in validation.tex). Older note: new section after vapor_faces (\input{sections/gas_flow}); the runs passed 2026-12-26 with the flat profile. Condensed from design/{modeled_face_flux,missing_flow,bounded_value,low_gas}.tex. It still needs a results subsection (sphere test, Re 100, Re 1000, still drop).
  New symbols, the USER must agree: \dot{M}_f, \dot{M}_f^c (gas mass flux of the solver, corrected), \dot{V}_e, \dot{V}_e^mod (volume flux through the strip of an edge), \varsigma_e (cut-off), y (value relative to the plane), y_f, y_s, \ell_U, m_{v,i}^r, \bar{Y}_i. None is used elsewhere in the document.
- DONE in session 37: thermal_rate.tex described the exponential profile as the one kept; the user chose the Leveque profile and the laminar fit (2026-12-25). tr_profile to tr_deff must change with it.
