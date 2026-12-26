# PC-3973: Formation of a Viscous Layer from an Analytic Vortex Sheet

**Author:** Bo Chen (University of Hong Kong)

Complete resolution of OpenPhysics Commons problem **PC-3973** (justification of the viscous inner profile of an analytic vortex sheet in 2D and 3D).

## Main Result

Starting from the **exact discontinuous initial velocity** of an analytic Euler vortex sheet $X(t,x)$ (covering 2D closed and horizontally periodic analytic curves, 3D compact and doubly periodic analytic surfaces, and 3D analytic graph perturbations of a plane), there exist a viscosity-independent profile $L(t,x,\eta)$ solving the closed layer equations (2) with order-$\sqrt{\nu t}$ normal drift matching and constants $T > 0, C, \nu_* > 0$ such that for all $0 < t \le T$ and $0 < \nu \le \nu_*$,
$$\left\|u^\nu - u_E - \chi(r) D_x X\, g_0^{-1}\big[L(t,x,r/\sqrt{\nu t}) - L^{\operatorname{sgn} r}(t,x)\big]\right\|_\infty \le C\sqrt{\nu t}.$$
A circular vortex sheet confirms that the $O(\sqrt{\nu t})$ leading composite rate is sharp.

## Repository Contents

- `paper.pdf` / `paper/main.pdf` / `paper.tex` — Compiled manuscript and LaTeX source.
- `PROOF.md` — Full proof in Markdown (Sections 1--13).
- `check_3973.py` — Pure standard-library Python exact and numerical verification of Hermite orthogonality/dissipation (through $n=14$), mixed curvature flux and signed jump cancellation across 12 metrics, flat Fourier first-variation scaling, and circular deficit limit.
- `check_output.txt` — Recorded output of `python3 check_3973.py`.
- `AI_TRAJECTORY.md` & `trace/session_trace.jsonl` — Sanitized AI-assisted derivation and independent-review trajectory (42 events).
- `CITATION.cff` & `SHA256SUMS` — Citation metadata and file checksums.
