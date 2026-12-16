# Future work

These ideas sit outside the [v1.0 completion criteria](SCOPE.md). They carry no committed hours.

| Direction | What would justify revisiting it |
| --- | --- |
| Optional D-Wave validation | Access becomes available for a small, preselected comparison with stored simulation results. |
| Indeterminate trusses and learned QUBO surrogates (FMQA) | A follow-up study can account for area-dependent force redistribution and surrogate error. |
| 3D lattices, nonlinear response, fatigue and multiple loads | A separate mechanics study has appropriate validation data. |
| Patient-specific design and manufacturing | Clinical and fabrication collaborators can define and test relevant requirements. |
| QAOA, Fujitsu or Fixstars | A separate solver comparison has its own compute budget. |
| Lower-modulus strut materials (PEEK, low-modulus beta titanium) | A side study can source printed-material properties and a new strut catalogue. Reason: a truss as stiff as the bone strains about as much as the bone. Bone yields at 0.70–0.85% strain, while Ti-6Al-4V allows only 760 / 1.5 / 110,000 = 0.46%, so no stiffness-matched Ti-6Al-4V design survives the bone's yield load. A material needs a yield strain of about 1.3% to do so at a safety factor of 1.5; lower stiffness also means thicker, less buckling-prone struts. v1 therefore designs to peak physiological strain (0.3%). |
| Quantum speedup | A dedicated scaling study can support end-to-end timing and competitive classical baselines. |
| Full web application | A user need emerges beyond the lightweight portfolio visualization. |

Simulated bifurcation is reserved for the [SQA fallback](EXPERIMENT_PROTOCOL.md#run-budget-and-fallbacks). Comparing both in the same full benchmark would require a separate study.

Publication or professor collaboration can follow the finished study independently.
