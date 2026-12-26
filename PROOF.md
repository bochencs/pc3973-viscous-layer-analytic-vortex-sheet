# Formation of a viscous layer from an analytic vortex sheet

Solution to OpenPhysics Commons problem PC-3973 (PC-003973).

## 1. Result

Let \(S\) be a compact analytic manifold of dimension \(m=d-1\), \(d=2,3\). Use free space, or the horizontal periodic cylinder in dimension two. Consider an analytic Euler sheet
\[
 X=X(t,x),\qquad x\in S,\qquad 0\le t\le T_*.
\]
It is embedded, two-sided, with unit normal \(n\) pointing into the plus side. The initial velocity is solenoidal and irrotational on each side, with only a tangential jump. We use the Biot–Savart normalization, allowing a constant velocity fixed in time by the far-field condition. Two bounded velocities with the same divergence and curl differ by a constant, since their difference has bounded harmonic components. In a periodic geometry apply this argument to the lift. In the periodic case the two horizontal end velocities need not agree. The same result holds in three dimensions for doubly periodic sheets and analytic perturbations of planes, as specified in §11. Assume the analytic Euler evolution in the question. More precisely, use a regular parametrization with a common positive analytic radius for \(X,X_t\), the jump and the Euler traces, after shortening time. The traces obey Euler on the two sides, with common pressure and common normal speed \(w=n\cdot X_t\). The assertions below concern this short existence interval. They do not require a sign, a nonvanishing lower bound on the strength, or a smallness condition. They cover closed analytic curves, periodic analytic curves, and compact analytic embedded surfaces of arbitrary topology in three dimensions. No assertion about arbitrary noncompact surfaces without control at infinity is intended.

Write \(g_r\) for the induced metric of \(X_r=X+rn\) and \(g_0\) for that of \(X\). The covariant tangential traces and their difference are
\[
 L^\pm=(D_xX)^T u_E^\pm(X),\qquad \gamma=L^+-L^-,
 \qquad \bar L=(L^++L^-)/2 .
\]
Use \(a=\sqrt{\nu t}\), \(\eta=r/a\), with \(r\) signed distance. There is a profile \(L(t,x,\eta)\) independent of \(\nu\) and there are constants \(T>0,C,\nu_*>0\) such that the Navier–Stokes mild solution with **the original discontinuous data** exists on \([0,T]\) and satisfies the following bound for \(0<t\le T,\ 0<\nu\le\nu_*\).
\[
 \left\|u^\nu-u_E-\chi(r) D_x X\,g_0^{-1}
          \big[L(t,x,r/a)-L^{\operatorname{sgn}r}(t,x)\big]\right\|_\infty
      \le C\sqrt{\nu t}.                       \tag{1}
\]
Use tubular coordinates in the correction, extended by zero outside, with any fixed smooth cutoff equal to one near the sheet and supported inside the tube. On the sheet use the continuous value of the sum. In particular the tangential velocity on bounded intervals of the rescaled variable converges on the *Euler* sheet, without a fitted translation.

With \(W=g_0^{-1}(D_xX)^T X_t\), \(U^0=g_0^{-1}L-W\), and \(p_*\) the common Euler pressure, the layer equations in these coordinates are
\[
\begin{split}
 L_t&+(V^0-\eta/(2t))\,L_\eta+i_{U^0}d_xL
       +d_x\big(\tfrac12 |L|_{g_0}^2-L(W)\big)\\
     &\qquad=t^{-1} L_{\eta\eta}+d_x\big(\tfrac12 w^2-p_*\big),\\
 &\partial_\eta V^0=-\operatorname{div}_{g_0}(g_0^{-1}L)
                         -H_0 w,\qquad L(\pm\infty)=L^\pm,\\
 &L(0,x,\eta)=\bar L(0,x)+\gamma(0,x)
       \left(\int_{-\infty}^\eta g(z)\,dz-\tfrac12\right),\\
 &g(z)=(4\pi)^{-1/2}e^{-z^2/4},\qquad
 H_r=\partial_r\log\sqrt{\det g_r}.
\end{split}                                                     \tag{2}
\]
Here \(i\) denotes contraction in the first slot of a form. The matching rule in §§3–5 fixes the integration constant in \(V^0\). This constant includes a global order-\(a\) change in sheet strength. Dropping it in a formal tangential balance need not give the correct profile.

The proof has two parts. We first construct an analytic profile at *positive* viscosity in a tube. All its equations are exact in the tube up to Gaussian tails. The only artificial truncation occurs a fixed distance from the sheet. We then absorb the exponentially small residual in the ordinary ambient mild equation. In particular an \(e^{CT/\nu}\) stability loss in the second part causes no difficulty on a sufficiently short interval.

## 2. An equation for a density in the tube

Choose \(b>0\) so that \(|r|\le 8b\) is an embedded tube throughout the interval. Take \(\chi=1\) on \([-b/2,b/2]\), supported in \((-b,b)\), nonnegative and smooth. For coefficient evaluation on the entire \(\eta\)-line use
\[
 r=c(a\eta),
\]
where \(c(s)=s\) on \(|s|\le 2b\), is nondecreasing, smooth, and equals \(\pm 3b\) on \(\pm s\ge4b\). The physical tube always uses the actual distance. Write \(d=d_x\) in formulas on \(S\). For tangential forms let \(D_r\) be negative codifferentiation in \(g_r\), i.e. covariant divergence in the first slot. Put
\[
 S_r=\tfrac12g_r^{-1}\partial_r g_r,\qquad
 B_r=H_r I-2S_r^*
\]
on one-forms, with the dual action \(S_r^*\). For a tangential one-form density \(F(t,x,\eta)\) set
\[
 \begin{gathered}
 M=\int_{\mathbb R}F\,d\eta,\qquad
 JF=\int_{-\infty}^{\eta}F\,dz-\tfrac12M,\\
 A=PF=\int_{-\infty}^{\eta}(F-gM)\,dz,\qquad C=dA .
 \end{gathered}
\]
The letter \(P\) here denotes a one-dimensional primitive. Use \(\mathbb P\) for the ambient solenoidal projection. The model vorticity two-form is \(d\eta\wedge F+C\). When \(dM=0\), it is closed and \(\partial_\eta C=dF\). In dimension two \(C=0\).

Reconstruct an ambient velocity \(u\) from \(F\) by
\[
 \begin{split}
 g_a(z)&=\chi(az)g(z)\big/\int_{\mathbb R}\chi(as)g(s)\,ds,\\
 \Omega_a&=d_{\rm all}(\chi(a\eta) A)+d\eta\wedge g_a(\eta)M,\\
 u^\flat&=u_{\rm bg}^\flat+\mathcal K\Omega_a,\qquad
 \mathcal K=\delta_{\rm H}(-\Delta)^{-1}.
 \end{split}                                                     \tag{3}
\]
Use actual tube coordinates in this formula, extend forms by zero, and identify vectors and covectors by the Euclidean metric. Here \(\delta_{\rm H}\) is ambient codifferentiation, \(\Delta=\sum \partial_i^2\). Thus \(\mathcal K d_{\rm all}=\mathbb P\) on compactly supported one-forms, and \(d_{\rm all}\mathcal K\Omega_a=\Omega_a\) when it is closed. These follow by the Euclidean Hodge identity, also for the periodic Green function with its one-dimensional zero mode. The constant background \(u_{\rm bg}\) is fixed. Define
\[
 U=g_r^{-1}(D_xX_r)^T(u(X_r)-\partial_t X_r),\qquad
 V=(n\cdot u(X_r)-w)/a .                                        \tag{4}
\]
The time derivative of \(X_r\) here holds \(r\) fixed. Solve the following equation with \(F(\tau)=g\gamma(\tau)\), first for \(0<\tau<T\), then let \(\tau\) decrease to zero.
\[
\begin{split}
 F_t={}&t^{-1}\mathcal L F-\partial_\eta(VF+i_U C)-d(F(U))
       +\frac{\nu}{a}\partial_\eta(B_r F)\\
      &+\nu\big(\partial_\eta D_r C+dD_r F+g D_0dM\big),\\
 \mathcal L F={}&F_{\eta\eta}+\tfrac12\partial_\eta(\eta F).
\end{split}                                                     \tag{5}
\]
The extra term \(gD_0dM\) supplies an elliptic evolution off the constraint. It vanishes on every solution with the given data. In fact integration gives
\[
 M_t=-d\int F(U)\,d\eta+\nu d\int D_r F\,d\eta+\nu D_0 dM .      \tag{6}
\]
Thus \(dM\) solves \(\partial_t(dM)=\nu d D_0(dM)\) with zero data. Integration by parts in the time-dependent metric proves \(dM=0\).

To verify (5), use the vorticity equation in moving coordinates. For \(\Omega=d\eta\wedge F+C\) the relative velocity is \((U,V-\eta/(2t))\). The transport primitive has tangential component \((V-\eta/(2t))F+i_U C\) and normal coordinate component \(-F(U)\). With metric \(a^2 d\eta^2+g_r\), the components of \(-\nu\delta_{\rm H}\Omega\) are
\[
 t^{-1}F_\eta+(\nu/a) B_r F+\nu D_r C,\qquad -\nu D_r F .
\]
Indeed in the \(r\) coordinate the two mixed Christoffel contributions are each \(-S_r^*(F/a)\), and the volume term is \(H_r F/a\). Taking the exterior derivative of the difference of the two primitives gives (5) in the \(d\eta\)-slot. The other slot follows by closure and integration from \(-\infty\). This last algebraic argument works also for the extended coefficients, with the displayed primitives as definitions outside the true tube. Consequently (5) gives the exact equation for \(\Omega\) where \(|a\eta|<2b\), with the velocity (3). The tiny difference between \(\Omega\) and the actual vorticity in (3) will be estimated separately.

## 3. The order-one normal drift

Let \(\bar U(\Gamma),\bar u_n(\Gamma)\) be the mean tangential relative velocity and normal velocity obtained from the surface form \(\delta(r)dr\wedge\Gamma\) in (3), evaluated at \(r=0\). Use the two one-sided values averaged at \(X\), and the same background and grid velocity as in (4). Denote their linear parts by \(\mathcal B_T,\mathcal B_n\). The trace jump in the tangential velocity is \(g_0^{-1}\Gamma\), the normal jump is zero. In particular
\[
 \bar u_n(\gamma)=w,\qquad \bar U(\gamma)=g_0^{-1}\bar L-W .
\]
Define the remainders exactly by
\[
 \begin{split}
 U&=\bar U(M)+g_0^{-1}JF+a R_T^a(F),\\
 n\cdot u(X_r)&=\bar u_n(M)+a R_n^a(F).
 \end{split}                                                     \tag{7}
\]
The operators \(R^a\) lose at most one tangential derivative uniformly, as proved below. For fixed \(x,\eta,t\), their limits are denoted by \(R^0\).

The inviscid trace satisfies
\[
 d\gamma=0,\qquad \gamma_t=-d\Theta(\gamma),\qquad
 \Theta(\Gamma)=\Gamma(\bar U(\Gamma)).
\]
Indeed the tangential trace on each side is closed by irrotationality and its time derivative is
\(d(X_t\cdot u^\pm-\tfrac12 |u^\pm|^2-p_*)\).
Subtract the traces. Moreover \(\int F(g_0^{-1}JF)\,d\eta=0\), by the antisymmetry of the sign kernel. Equation (6) therefore gives
\[
 \begin{split}
 M&=\gamma+a\,dQ,\qquad V=\mathcal B_n dQ+R_n^a(F),\\
 Q_t+\tfrac{1}{2t}Q
   &=-dQ(\bar U(\gamma))-M(\mathcal B_T dQ)\\
       &\quad-\int F(R_T^a(F))\,d\eta +\tfrac{\nu}{a}\int D_r F\,d\eta ,
       \qquad Q(\tau)=0 .
 \end{split}                                                     \tag{8}
\]
For clarity, first define \(aQ\) by integrating
\(\Theta(\gamma)-\int F(U)+\nu\int D_r F\) in time. This proves the identity for \(M\) without assuming that a closed form on \(S\) is exact. Expanding \(\Theta(M)-\Theta(\gamma)\) gives the displayed scalar equation. The cancellation in (8) replaces the singular factor \(1/a\) in (4) by a single tangential derivative. No assumption on a first-order outer velocity is needed.

## 4. Estimates on parallel surfaces

We give details of the analytic operator estimates. All norms on \(S\) can use a fixed reference metric. Use finitely many global analytic tangent fields \(Z_i\) spanning its tangent spaces, for instance the projections of the ambient coordinate fields for \(X(0)\). They also give analytic redundant frames for tensor components. Use words \(Z_I\) in these fields, acting on scalar components. The norm \(|h|_p\) is the square sum over words of length \(p\), with a square root, in \(H^s(S)\), for a fixed integer \(s\ge4\). For a function of \(\eta\) put
\[
 f_{p,j}=\left(\sum_{|I|=p}
 \|\partial_\eta^j Z_I F\|_{L^2(g^{-1}d\eta\,;\,H^s)}^2\right)^{1/2},
 \qquad f_{p,\le j}=\sum_{i=0}^j f_{p,i}.
\]
In \(L^\infty_\eta\) estimates take the supremum *inside* the square sum over words. A bound by \(f_{p,\le j}\) with analytic coefficients below means a bound by
\[
 C\sum_{k=0}^p \binom{p}{k} C_1^k k!\, f_{p-k,\le j}.             \tag{9}
\]
One lost derivative permits \(f_{p-k+1,\le j}\) as well. For affine operators include a constant at \(p=0\) before convolution. Constants are uniform in time and small \(a\). The same convention applies to operators on \(S\) alone.

Here are the estimates used in the proof, with \(\langle\eta\rangle=(1+\eta^2)^{1/2}\).

1. The mean trace operators are bounded on \(H^s\) with (9). For \(0\le j\le 2\), \(\partial_\eta^j U\) in \(L^\infty_\eta H^s\) is bounded by \(f_{p,\le j}\) with (9), **without** a lost derivative. At \(j=1\) there is also a bound by \(f_{p,0}\) in \(L^\infty_\eta H^s+L^2_\eta H^s\) with unweighted \(L^2_\eta\).
2. In \(L^\infty_\eta H^s\), \(R_T^a/\langle\eta\rangle\) and \(R_n^a/\langle\eta\rangle\) are bounded by \(f_{p,0}\) with one lost derivative. The same estimate for \(\partial_\eta^i R_n^a/\langle\eta\rangle\), \(i=1,2\), uses \(f_{p,\le i-1}\). For \(\partial_\eta R_T^a/\langle\eta\rangle\) it uses \(f_{p,\le1}\).
3. At \(a=0\) the estimates persist. For either remainder the difference \(R^a-R^0\), divided by \(a\langle\eta\rangle^2\), is bounded by \(f_{p,0}\) with at most two lost derivatives. Its first \(\eta\)-derivative with the same divisor is bounded using \(f_{p,\le1}\) and two lost derivatives.

**Parallel layer kernels.** Let \(G\) be the Green function of \(-\Delta\). Integrate \(\nabla G(X_r(x)-X_{r'}(y))\) against a density in \(y\), allowing multiplication by analytic frames, surface Jacobians and contractions at both levels. Denote any such operator by \(K(r,r')\). The operators on either side of the diagonal have uniform bounds (9) of order zero. The same holds after any fixed finite number of joint derivatives \(\partial_r+\partial_{r'}\). An independent derivative in either variable costs at most one tangential derivative. These bounds extend to the corresponding one-sided limits in the strong topology, with the indicated loss.

Here is a proof, including the factorial dependence. Conjugate an operator on scalars by composition with a word of flows \(\phi=\exp(z_1 Z_{i_1})\cdots\exp(z_k Z_{i_k})\). For real parameters this changes both points by the same map and includes the source Jacobian. For \(\sum|z_i|<c_0\) the deformed embeddings and Jacobians are holomorphic in the parameters, with uniform fixed-order spatial derivative bounds, by analytic continuation in a finite atlas. Indeed each local flow moves points by at most \(C|z_i|\) in a common complex neighborhood, and one can use smaller nested charts and Cauchy estimates. The far kernel is uniformly smooth. On a chart near the diagonal, put \(h=r-r'\), \(v=x-y\). Freeze smooth factors at \(x\), and linearize the difference of the deformed points as
\[
       D(X_{r'}\circ\phi)(x)v+h(n\circ\phi)(x).
\]
The error is \(O(|v|^2)\). The squared complex distance in the principal kernel has real part at least \(c(|v|^2+h^2)\) for small deformations. The error in the kernel, including replacement of smooth factors, is \(O((|v|+|h|)^{1-m})\). It has a uniform Schur bound. These statements still hold for joint level derivatives since they keep \(h\) fixed. In the cylinder the Green function differs locally from the Euclidean one by an analytic function.

For the frozen kernel, the tangential Fourier transform in \(v\) is a combination of
\[
    \frac{i\xi_j}{|\xi|_G}e^{-|h||\xi|_G},
      \qquad \operatorname{sgn}(h)e^{-|h||\xi|_G},\qquad
 |\xi|_G=(\xi^T G^{-1}\xi)^{1/2},
\]
with bounded frame factors. Here \(G\) in the subscript denotes the deformed tangential metric matrix. These formulas follow by solving the flat transformed Green equation in the normal coordinate and then continuing the matrix coefficients analytically. The symbols and any fixed number of \(x\)-derivatives are uniformly bounded, since \(\Re|\xi|_G\ge c|\xi|\). Localizing the kernel in \(v\) convolves the symbol with a rapidly decreasing function. On a bounded chart insert a compact target cutoff and take Fourier transform also in \(x\). The resulting bound \(C(1+|\xi_{\rm out}-\xi_{\rm in}|)^{-m-1}\) gives the claimed \(L^2\) estimate. Fixed chart cutoffs in this argument are applied *after* deformation, so their high derivatives are never needed. Strong one-sided convergence follows on smooth functions from these symbols and dominated convergence in the integrable error, then by uniform boundedness.

Mixed Cauchy estimates on radii \(c_0/(2k)\) give \((2k/c_0)^k\le C_1^k k!\) for iterated commutators. Commuting the remaining \(Z_i\)'s onto the input gives (9) by the product rule for words and the triangle inequality in their square sum. A fixed \(H^s\) on both sides follows by commuting at most \(s\) extra fields, increasing \(C_1\) if necessary. For an independent target derivative, first apply the argument to the ambient gradient of a scalar single-layer potential. Its normal derivative in a tangent slot equals a tangential derivative of its normal component plus a bounded frame term, by symmetry of the Hessian. In the normal slot use harmonicity off the source surface to express it by tangential divergence and curvature times the normal component. Repetition gives the assertion for any fixed number of target derivatives. A source derivative is the joint derivative minus the target derivative. The same reasoning works for the differentiated amplitudes, or by commuting fixed level derivatives with the deformation. The normal jump of the scalar gradient follows from the flat kernel, with the Schur error continuous. For \(\mathcal K(\delta(r-r')dr\wedge M)\) the jump in ambient velocity is
\(D_xX_{r'}\,g_{r'}^{-1}M\), and its normal component vanishes. The sign follows from \(-\partial_r G\) acting on \(dr\wedge M\).

**Application to (7).** Write \(K(r,r')M\) now for this mass velocity, with target projection either \(g_r^{-1}(D_xX_r)^T\) or \(n^T\). Write \(K^\sigma\) for its extensions from \(r-r'\) of sign \(\sigma\), and \(N(r,r')h\) for the analogous projection of the gradient single layer of scalar surface density \(h\). The mass part is
\(\int g_a(z)K(r,az)M\,dz\). Its value with \(K\) replaced by \(K^{\operatorname{sgn}(\eta-z)}(0,0)\) and \(g_a\) by \(g\) is the mean plus the jump term of (7) for \(gM\). Outside the support of clipping transitions, and also in those transitions for sources in the support of \(\chi(az)\), the sign agrees with that of \(r-az\). The neglected Gaussian tails are exponentially small. One-sided Taylor expansion gives the following mass contribution to \(R^0\).
\[
  \int g(z)(\eta\partial_r+z\partial_{r'})
          K^{\operatorname{sgn}(\eta-z)}(0,0)M\,dz.                \tag{10}
\]
In addition the background and grid in (4) give their ordinary \(r\)-derivative times \(\eta\) at zero. The first and second Taylor bounds have factors \(Ca(\langle\eta\rangle+|z|)\) and \(Ca^2(\langle\eta\rangle^2+z^2)\). These hold for clipped targets as well, since there \(a|\eta|\ge2b\).

For the primitive term use
\[
 \mathbb P(\chi A)^\sharp=(\chi A)^\sharp+
           \nabla(-\Delta)^{-1}\operatorname{div}(\chi A)^\sharp,
 \qquad \operatorname{div}(\chi A)^\sharp=\chi D_r A.
\]
Here \(\sharp\) denotes raising indices in the physical metric. The direct contribution to \(U\) is \(\chi(a\eta)g_r^{-1}A\), with zero normal component. The gradient contribution, divided by \(a\), is
\[
    \int \chi(az) N(r,az)D_{az}A(z)\,dz .                        \tag{11}
\]
Thus add \(\eta(\partial_r g_r^{-1})_{r=0}A\) to the tangential remainder at zero and add (11) at the one-sided values \(N^{\operatorname{sgn}(\eta-z)}(0,0)\), with \(D_0\) and without cutoff, to both components. Equations (10)–(11) and the indicated elementary derivatives define the matching operators without any viscosity limit.

For normal derivatives of the integrals, where \(r=a\eta\) set \(z=\eta+y\). Derivatives then fall on the density in \(z\) or produce \(a(\partial_r+\partial_{r'})\) on a layer kernel. This argument retains all jump terms, since the half-lines in \(y\) are fixed. The same change in (10) differentiates the one-sided Taylor polynomial. Taylor remainders of first derivatives in \(\eta\) have the bounds claimed in item 3, by applying the same joint derivative to the kernels. In the clipping region sources are separated by at least \(b\), and differentiation of the clipped level costs \(O(a^j)\) at order \(j\). In (10) there the remote change of sign in the Gaussian tail is exponentially small. All integrals with a fixed polynomial in \(z\) are bounded by Cauchy–Schwarz with Gaussian weight. In (11) at most \(i-1\) derivatives of \(F\) occur after \(i\ge1\) derivatives of \(A\). The direct term uses \(A_\eta=F-gM\), together with weighted one-dimensional Sobolev embedding as detailed in §6. This proves the estimates for the remainders. The mass part of \(U\) itself uses only joint derivatives and Gaussian factors and therefore has no loss.

**The full primitive velocity without tangential loss.** Estimating (11) alone by \(D_{az} A\) would lose a derivative. Instead use the ambient projection in \(L^2\). Extend \(Z_i\) into the tube by keeping the distance fixed, with a smooth cutoff in \(r\) equal to one on \(|r|\le6b\) and zero before \(8b\). Extend \(\partial_r\) by a cutoff equal to one up to \(4b\) and zero beyond \(5b\), and denote this field by \(Y\). The extended tangential fields commute with \(Y\). The conjugated \(\mathbb P\) is bounded holomorphically in the above tangential parameters on ambient \(L^2\), also after up to three commutators with \(Y\). To see this, for a real near-identity diffeomorphism \(\Phi\) use composition on Cartesian components. The transformed pressure gradient is \(D\Phi^{-T}\nabla q\), with \(q\) given in the homogeneous energy space by
\[
 \int \det D\Phi\,D\Phi^{-1} D\Phi^{-T}\nabla q\cdot\nabla v
     =\int \det D\Phi\,D\Phi^{-1} f\cdot\nabla v .
\]
Equivalently take the completion of compact test gradients in \(L^2\). The transformed coefficients are uniformly close to their identity values. The inverse has a convergent Neumann series there. The tangential flows are holomorphic in their parameters even with the cutoff since \(r\) stays fixed. Composing also with the real \(Y\) flow gives uniformly bounded derivatives through order three of the coefficients in that parameter. The same follows for the inverse by differentiation. Mixed Cauchy bounds therefore prove (9) for the ambient projection and these fixed commutators.

On the source tube and the target \(|r|\le 3b\), physical \(L^2\) is equivalent to \(a^{1/2}L^2_{x,\eta}\) in norm. Apply the commutator bounds with \((aY)^i\), \(0\le i\le j+1\), to the compact primitive. Its norm after division by \(a^{1/2}\) costs at most \(f_{p,\le j}\), by \(A_\eta=F-gM\). One-dimensional Sobolev embedding in the actual scaled distance gives the \(L^\infty_\eta\) bound for \(j\) derivatives, including evaluation at clipped targets by the chain rule. For one derivative without the supremum, retain just the \(L^2\) estimate up to \(|a\eta|\le2b\). In the rest the smooth separated kernel gives an \(L^\infty\) bound with no loss, by moving the divergence onto the kernel. This proves item 1 and completes the layer estimates.

## 5. The closed limiting system

For the limiting unknowns \(F^0,Q^0\) use (5) and (8) with
\[
 \begin{split}
 &\nu=0,\quad \nu/a=0,\quad
 M^0=\gamma,\quad C^0=dPF^0,\\
 &U^0=\bar U(\gamma)+g_0^{-1}JF^0,\quad
 V^0=\mathcal B_n dQ^0+R_n^0(F^0).
 \end{split}                                                     \tag{12}
\]
Use \(R_T^0\) in the scalar equation. The prescribed traces at zero are \(g\gamma(0)\) and 0. Existence, preservation of \(M^0=\gamma\) and uniqueness in the bounded analytic class used here are proved below. This system fixes the order-one normal drift through (8), (10) and (11).

Set \(L=\bar L+JF^0\). Then \(L_\eta=F^0\), \(dL=C^0\) since \(d\bar L=d\gamma=0\). The first line of (2), differentiated in \(\eta\), is exactly the first equation of (12), since
\[
  \partial_\eta\big(\tfrac12|L|_{g_0}^2-L(W)\big)=F^0(U^0).
\]
The integration constant is fixed by the trace at \(-\infty\) and the Euler identity from §3. This holds distributionally by integrating against test functions in \(t,x\) and translating an \(\eta\)-test function to \(-\infty\). All nonconstant tails tend to zero even with one factor \(\eta\). The second line of (2) follows by passing to the limit in
\[
 \partial_\eta V
   =-\operatorname{div}_{g_r}\big(g_r^{-1}(D_xX_r)^T u(X_r)\big)
       -H_r\, n\cdot u(X_r)
\]
on compact \(\eta\)-intervals where clipping is absent. This is the exact incompressibility identity. These verifications identify the limiting profile in velocity variables.

## 6. Analytic energy and product estimates

Here and below we decrease the analytic radius by fixed factors when taking a fixed number of additional tangential derivatives. All time intervals can be shortened independently of viscosity.

In \(L^2(g^{-1}d\eta)\) the functions \(g^{(n)}\), \(n\ge0\), form an orthogonal basis, with squared norm \(n!/2^n\), and \(\mathcal L g^{(n)}=-(n/2)g^{(n)}\). This follows by multiplying by \(g^{-1}\) and using Gaussian orthogonal polynomials. Differentiation sends each basis element to the next. The primitive \(P\) kills \(g\) and sends \(g^{(n)}\) to \(g^{(n-1)}\) for \(n\ge1\). In particular for \(j\le2\), with Hilbert-valued functions and any tangential words,
\[
 \begin{split}
 -\langle\partial_\eta^j F,\partial_\eta^j\mathcal L F\rangle
    &\ge (j+2)^{-1}
         \|\partial_\eta^{j+1}(F-gM)\|^2,\\
 \|\langle\eta\rangle h\|+\|g^{-1/2}h\|_{L^\infty_\eta}
    &\le C\|\partial_\eta h\|,\qquad
 \|\partial_\eta^{j+1}PF\|\le C\|\partial_\eta^j F\|.
 \end{split}                                                     \tag{13}
\]
For the second line use the Hermite recurrence for multiplication by \(\eta\) and Sobolev embedding on \(g^{-1/2}h\). An integration by parts of one \(\eta\)-derivative onto a test function \(h\) costs at most \(C\|\partial_\eta h\|\) by this line. We will use the same inequalities with the \(H^s\) algebra estimate, also for products of sections in a redundant frame.

Fix \(P_*=14\) and put
\[
 \lambda_{p,j}=\rho^p(p+1)^{P_*-2j}/p!,\qquad
 \rho=\rho_0-K\sqrt t,\quad \rho_0/2\le\rho\le\rho_0.
\]
For finite \(N\) define
\[
\begin{split}
 E &=\sum_{p\le N}\left[\lambda_{p,0}^2 |Q|_p^2+
                          \sum_{j=0}^2\lambda_{p,j}^2 f_{p,j}^2\right],\\
 \mathcal A&=\text{the same sum weighted also by }p+1,\\
 \mathcal D&=\sum_{p\le N,j\le2}\lambda_{p,j}^2
        \|\partial_\eta^{j+1}(F-gM)\|_p^2,\qquad
 \mathcal H=\sum_{p\le N,j\le2}\lambda_{p,j}^2 f_{p+1,j}^2 .
\end{split}                                                     \tag{14}
\]
The notation \(\|\cdot\|_p\) uses the Gaussian \(L^2\) norm in addition to \(|\cdot|_p\). The square sum of \(\lambda_{p,j} f_{p,j+1}\) is bounded by \(C(E+\mathcal D)\) in squared norm. In estimates involving smaller \(j\) we can always replace \(f_{p,j}\) by \(f_{p,\le j}\), by (13). Choose \(\rho_0\) small compared with all geometric radii so every analytic coefficient estimate of type (9) is summable with an exponential margin. The norms of \(\gamma,\bar U(\gamma)\) and the background data with this margin are fixed.

We record the summation details to specify how the single lost derivative is paid for. In a Leibniz term split \(p=h+l\) with \(h\ge l\). Square summation over words for each fixed split of positions costs the product of the two square sums. For \(0\le j'\le2\),
\[
 \binom{p}{l}\,\frac{\lambda_{p,j}}
              {\lambda_{h,j'}\lambda_{l,2}}
 \le C (p+1)^{2(j'-j)}(l+1)^{-P_*+4}.                           \tag{15}
\]
Extra coefficient derivatives \(k\) as in (9) give the summable factor
\(C(C_1\rho)^k(k+1)^{P_*+4}\), by taking \(k\) positions out first. Apply (15) to the remaining positions. Any factors \(p+1\) in subsequent bounds may instead use \(p-k+1\) for those positions. This convention covers analytic changes of frame as well.

One tangential derivative on an input of order \(h\) costs at most \(C(h+1)/\rho\) times its weighted value at \(h+1\). If on the low input, the factor \(l+1\) is summable against the low weight in (15). If on the high input and paired with the undifferentiated test value at \(p\), distribute \(h+1\le \sqrt{(h+2)(p+1)}\) between them. Cauchy–Schwarz in the high index and summation of the low and coefficient indices then cost at most \(C\mathcal A\) times the low norm. If the high index in (15) uses \(j'\le j-1\), the gain \((p+1)^{-2}\) already pays the high derivative, leaving ordinary square summation. A derivative placed outside a product can be put on either input by the product rule. On a fixed input with an exponential analytic margin the full cost is bounded by a fixed constant. These rules follow by summing the indicated shifts of sequences in \(\ell^2\). No estimate assumes a commutation of the \(Z_i\)'s with one another.

For the finite cutoff the only missing values in this procedure occur when \(h=N\) with one extra tangential derivative. Then \(p=N,l=k=0\). Retain \(f_{N+1,j}\) at weight \(\lambda_{N,j}\) for the horizontal dissipation. For \(Q\) use
\[
 \lambda_{N,0}|dQ|_N
   \le C a^{-1}\lambda_{N,0}(|M|_N+|\gamma|_N)
\]
in fixed form components, by (8). A change of analytic components adds just the lower-index terms of (9). We give the absorption below. This avoids assuming analytic regularity of a solution before estimating it.

## 7. Uniform estimate

Take \(0<\nu\le1\). Suppose \(E\le B^2\) on an interval, where \(B\) is a fixed large number. Constants \(C_B\) can depend on the fixed \(\rho_0\). For fixed \(\nu,\tau>0\), all sufficiently large \(N\), and small \(\rho_0,T\), we prove the energy bound
\[
 \begin{split}
 &\frac12 E' +\frac{K}{2\rho\sqrt t}(\mathcal A-E)
         +\frac{c}{t}\mathcal D+c\nu\mathcal H\\
 &\qquad\le C_B(1+t^{-1/2})(1+\mathcal A)\\
       &\quad+C_B(\nu^{-1}+a^{-1}+t^{-1}) E_{\rm top}
       +C_B (a^{-1}+\nu^{-1}) e^{-c_1N}.
 \end{split}                                                       \tag{16}
\]
Here \(E_{\rm top}\) is just the \(p=N\) contribution. The two terms with explicit dependence on the upper cutoff are absent in the infinite sum whenever all differentiations converge. The nonnegative \(Q/(2t)\) term was discarded. The first two damping terms on the left come from differentiating \(\lambda\) and (13).

**Tangential diffusion.** The last bracket of (5) equals
\[
 (D_r d+dD_r) F+(\partial_\eta D_r)dPF+g(D_0-D_r)dM.             \tag{17}
\]
In the middle term \(\partial_\eta\) acts only on the coefficients of \(D_r\). In the last term the coefficients of the difference are \(O(a|\eta|)\), also in the analytic coefficient bounds. Positive \(\eta\)-derivatives of any metric coefficient are \(O(a)\) through every fixed order. In particular the last two terms of (17) cost \(Ca(\mathcal H+E)\) in the energy pairing, by integrating one tangential derivative by parts. Use \(\partial_\eta^i PF\) at level \(\max(i-1,0)\), and use \(M\) at level zero, so that (15) incurs no adverse power of \(p\). The Gaussian in the last term absorbs \(|\eta|\). The same \(Ca\) estimate applies when a positive \(\eta\)-derivative hits a principal metric coefficient in the first term.

Here are further details about tangential commutators in this calculation. In redundant components the principal part of \(D_r d+dD_r\) is scalar on each component, in divergence form
\(\sum Z_i(b_{ij}Z_j)\), up to analytic first and zeroth order terms. Choose a symmetric uniformly positive matrix \(b\) by lifting the inverse metric through the spanning fields and adding a positive multiple of the projection on their relations. Use a fixed smooth reference measure and the equivalent \(H^s\) norm given by words up to length \(s\). Integration by parts then gives \(-c_0\mathcal H\) plus lower terms. The fixed adjoint divergences and first-order terms cost at most \(\epsilon\mathcal H+C_\epsilon E\). The terms where positive word derivatives hit \(b\) in the flux have square-sum bound \(C\rho_0\sqrt{\mathcal H}+C_s\sqrt E\) before the outer integration by parts, by (9) with \(k\ge1\). The second summand covers differentiation by a fixed Sobolev field alone. For \([Z_I,Z_i]\) expand at each of the \(p\) positions and write \([Z_j,Z_i]\) as analytic coefficients times spanning fields. After \(k\) further fields hit such a coefficient, there are at most \(p\binom{p-1}{k}\) terms with a word of length \(p-k\). Thus an inner commutator has the same bound, using
\[
      p\lambda_{p,j}\le C\rho_0\lambda_{p-1,j}\quad(p\ge1)
\]
and summing the coefficient shifts. In the pairing for an outer commutator, move \(p\lambda_{p,j}\) onto the test factor and bound it by \(C\rho_0\lambda_{p-1,j}\). The test at order \(p\) then uses the extra derivative in \(\mathcal H\). The flux contains words of length at most \(p\) on a first derivative. Its weighted norm is at most \(C(\sqrt{\mathcal H}+\sqrt E)\) by the same summation, including the fixed Sobolev orders. Commuting any of the fixed \(s\) fields produces only a fixed constant or further lower shifts. In the former case use \(\epsilon\mathcal H+C_\epsilon E\). These arguments apply also to the two small terms of (17) in divergence form, with the additional coefficient \(Ca\). Thus the full horizontal contribution is at most \(-c\nu\mathcal H+C\nu E\) for small \(\rho_0,a\).

The curvature term \((\nu/a)\partial_\eta(B_rF)\) costs at most
\(C\sqrt{\nu/t}\sqrt{E}(\sqrt{\mathcal D}+\sqrt E)\)
after integration by parts. Young's inequality absorbs its \(\mathcal D\) term in a small fraction of \(t^{-1}\mathcal D\).

**Scalar and tangential transport.** For (8), the trace estimates, (9) and the Gaussian integral bounds give just products with at most one tangential derivative. In particular \(\int F(R_T^a(F))\) uses the \(L^1\) moment with one power of \(\langle\eta\rangle\) on \(F\), controlled by \(f_{p,0}\). For \((\nu/a)\int D_r F\) use \(\nu/a=\sqrt{\nu/t}\). For \(d(F(U))\) at level \(j\), distribute the normal derivatives before estimating. The undifferentiated-in-\(x\) operator producing \(\partial_\eta^i U\) uses \(f_{p,\le i}\) with \(i\le j\) by §4. There is just one tangential derivative in the product. Consequently (15) bounds these pairings by \(C_B(1+t^{-1/2})(1+\mathcal A)\), apart from the top terms.

**Normal transport at level zero.** Expand \(\partial_\eta(VF)\). If \(V\) or \(V_\eta\) has the high word, use (8) and item 2 of §4. They cost one tangential derivative of \(Q\) or \(F\) at level zero. The low factor uses at most \(\|\langle\eta\rangle F_\eta\|\) or \(\|\langle\eta\rangle F\|\), controlled by level two. Thus (15) applies. If \(F\) has the high word, put the linear growth of the low coefficient on the test by (13). The two high factors then use at most one additional normal derivative each, bounded in the square sum by \(C(\sqrt E+\sqrt{\mathcal D})\). The low tangential derivative is summable. The extra cost is \(C_B(1+\mathcal D)\).

Next expand \(\partial_\eta(i_U C)\). For a high \(C\) or \(C_\eta\) use \(dPF\) or \(d(F-gM)\). Both lose just one tangential derivative at level zero. The low \(U,U_\eta\) are bounded in the supremum by level one. For a high \(U\) use the level zero estimate. For a high \(U_\eta\) use the sum-space estimate of §4. Pair its unweighted \(L^2_\eta\) part with the low \(g^{-1/2}C\) in the supremum, controlled by \(d(F-gM)\) by (13). This term requires no normal derivative on the high input.

**Normal transport at levels one and two.** Integrate the outer \(\partial_\eta\) by parts onto the weighted test. The test now costs \(C(\sqrt E+\sqrt{\mathcal D})\). In \((\partial_\eta^i V)(\partial_\eta^{j-i}F)\) put \(\langle\eta\rangle\) on the second factor. If \(V\) is high, its single tangential derivative uses level \(\max(0,i-1)\le j-1\) by §4. It is paid by (15) without any radius damping. If \(V\) is low, its derivative is summable. The remaining factor with its weight costs at most one extra normal derivative at its own level, allowed by \(\sqrt E+\sqrt{\mathcal D}\), even when this factor is low. For \((\partial_\eta^i U)(\partial_\eta^{j-i}C)\) the first factor needs only level \(i\) and no tangential derivative, the second needs a single tangential derivative at level \(\max(0,j-i-1)\le j-1\). Again (15) applies. The total additional cost is \(C_B(1+\mathcal D)\).

**End of the finite sum.** There is one special case. At \(p=N\), if all tangential derivatives are on \(V\) and all \(j\ge1\) normal derivatives on \(F\), use (4) directly for the entire high factor. The proof of item 1 of §4 works also for the normal projection, and gives
\[
    \lambda_{N,j}\,|V|_{N,L^\infty_\eta}
      \le C_B a^{-1}(N+1)^{-2j}.
\]
No \(\langle\eta\rangle\) factor is needed. The low \(F\) now costs only its bounded level \(j\) norm. Young with the test costs a small fraction of \(t^{-1}\mathcal D\) plus \(C_B[(N+1)^{-4}/\nu+(N+1)^{-2}/a]\), bounded by \(C_B(1+t^{-1/2})\) for sufficiently large \(N\). This avoids multiplying two uncontrolled third normal derivatives by a missing tangential derivative.

In the other high-index terms where (15) already pays the derivative by a gain of two powers, a missing horizontal derivative of \(F\) at the top has coefficient \(C_B(N+1)^{-2}\sqrt{\mathcal H}\) instead of a bounded high norm. Its pairing costs a small fraction of \(\nu\mathcal H\) plus \(C_B\nu^{-1}(N+1)^{-4}(E+\mathcal D)\). For \(Q\) in these same terms the corresponding factor is \(C_B(N+1)^{-2}a^{-1}(\sqrt{E_{\rm top}}+e^{-c_1N})\), by (8). Pair with the test at \(p=N\) and use Young with \(t^{-1}\mathcal D\), so \(t/a^2=1/\nu\). In the level-zero and ordinary first-order pairings the missing \(F\) derivative is bounded by Young with \(\nu\mathcal H\), at a cost \(C_B\nu^{-1}E_{\rm top}\). The multiplier \(\nu/a\) in the scalar integral deserves a separate estimate. At the top it gives
\[
 C(\nu/a)\sqrt{\mathcal H}\,\lambda_{N,0}|Q|_N
      \le \epsilon\nu\mathcal H+C_\epsilon t^{-1}\lambda_{N,0}^2|Q|_N^2 .
\]

Finally the missing derivative of \(Q\) in a level-zero pairing costs \(C_B a^{-1}(E_{\rm top}+e^{-c_1N})\) directly. All discarded terms \(C_B\mathcal D\) are absorbed on shortening \(T\), and terms with \(\nu^{-1}(N+1)^{-4}\) can use \(N\) sufficiently large for each fixed \(\nu\). This proves (16).

Choose \(B^2\) larger than four times the initial bound plus one. Then choose \(K\) large enough to absorb the \(\mathcal A-E\) part on the right. For fixed \(\nu,\tau>0\), take \(N\) so large that the top multiple of \(E_{\rm top}\) is absorbed by \(KN E_{\rm top}/(4\rho\sqrt{t})\) on \([\tau,T]\) and the exponentially small term is bounded by 1. After integration, choosing \(T\) small depending on \(B,K,\rho_0\), the energy stays strictly below \(B^2\) and the radius stays above \(\rho_0/2\). There was no viscosity dependence in the choice of \(B,K,T\). Let \(N\to\infty\).

## 8. Construction and the initial trace

We detail the local justification of these estimates to avoid an implicit analytic existence hypothesis. For fixed \(\tau,\nu>0\) use (5) alone with (4), so \(1/a\) is just a bounded coefficient. Take a reference positive Hodge operator \(\Lambda=1+\Delta_{\rm Hodge}\) on one-forms for the fixed metric. Approximate in the product of its first eigenspaces and the first Hermite modes, projecting the whole right-hand side orthogonally. For integer \(q\) large, test in the norm
\[
    Y_q^2=\sum_{j=0}^2\|\partial_\eta^j \Lambda^q F\|^2
\]
with Gaussian weight and reference surface measure. This commutes in the quadratic form with both projections, by the orthogonal shift of differentiated Hermite modes. Write \(Z_q^2\) for the sum of the same squares with one extra tangential derivative or one extra normal derivative. For a fixed \(q_0\) with \(2q_0\ge s+2\), the projected equation has an estimate
\[
 \frac{d}{dt}Y_{q_0}^2+c_{\tau,\nu} Z_{q_0}^2
       \le C_{\tau,\nu}(1+Y_{q_0})^4 .                          \tag{18}
\]
The constants in this local existence argument may deteriorate as \(\tau,\nu\downarrow0\).

Indeed the horizontal principal part in (17) acting on \(\Lambda^{q_0}F\) has uniformly negative scalar symbol. Its two other terms have principal flux norm \(O(a)\) times the corresponding differentiated norm, by (13), with all fixed normal-derivative commutators of the principal coefficients also \(O(a)\). Lower terms, including commutators of \(\Lambda^{q_0}\) with second-order operators, have tangential order at most \(2q_0+1\). Use Young's inequality on them. The coercivity of the principal part is independent of \(q_0\) because it acts on \(\Lambda^{q_0}F\) itself. The zero Hermite mode in the normal dissipation adds only a lower term for fixed \(\tau\). For transport, expand the normal derivative, using \(C_\eta=d(F-gM)\). For any fixed tangential Sobolev order the no-loss estimate of §4 applies to \(U,V\) through three normal derivatives with constant depending on \(1/a\), by using four fixed \(Y\)-commutators in the same proof. In each product there is at most one factor needing the extra derivative measured by \(Z_{q_0}\). In particular, when three normal derivatives hit \(U\) in \(i_U dPF\), one may use its unweighted \(L^2_\eta+L^\infty_\eta\) bound from level two and the supremum of \(g^{-1/2}dPF\) from level zero with one tangential derivative.

For precision, the term \((\partial_\eta^3 U)dPF\) is estimated by the **sum-space** bound just given, so no product of two extra derivatives occurs. This bound follows by retaining the \(L^2\) estimate for \((aY)^3\mathbb P(\chi A)^\sharp\) on the central region, and using the separated kernel outside, as for the first derivative in §4. In all other terms with \(dPF\) one has at most two normal derivatives on \(U\), or at most two normal derivatives on \(F-gM\) in a tangential first derivative. In \(\partial_\eta^3(VF)\) the possible level-three factor costs at most \(Z_{q_0}\) against a level-zero factor. This gives a transport norm bounded by \(C_{\tau,\nu}(1+Y_{q_0})(Y_{q_0}+Z_{q_0})\) and proves (18). The projected constraint is not used.

For \(q>q_0\) the same calculation yields
\[
     (Y_q^2)' + c_{\tau,\nu} Z_q^2
        \le C_{\tau,\nu,q}(1+Y_{q_0}^2+Z_{q_0}^2)(1+Y_q^2).
\]
Indeed in each product put either factor at order \(2q\) and the other at the base order, using the fixed Sobolev product inequality. For the exceptional term with \(\partial_\eta^3U\) use the sum-space estimate for both choices. The small principal perturbation still acts on \(\Lambda^qF\) itself. The bounds first give a projection-independent existence interval from (18), and propagate all finite tangential orders there. The right-hand side of (5) is bounded in Gaussian \(L^2\) with two fewer tangential derivatives, by (13) and the same estimates. Spectral truncation in the two variables is compact upon dropping one derivative in each, by the Hermite and Hodge norm formulas. Equicontinuity in the weaker norm and interpolation therefore give strong convergence along a subsequence locally in time in level one and every fixed tangential order. This suffices for all products by (3)–(5) and §4. The two top derivative bounds pass weakly. For fixed positive \(\tau\) the energy identities follow by finite spectral testing and passage to the limit, since the solution has the extra derivatives in \(L^2\) in time and the nonlinear terms just estimated are in \(L^2\) at the test level. For \(\mathcal L\) use its diagonal form. This also gives time continuity at each finite test level. Differences at the base order satisfy (18) with a right side \(C_{\tau,\nu}(1+Y_{q_0,1}^2+Y_{q_0,2}^2+Z_{q_0,1}^2+Z_{q_0,2}^2)Y_{q_0,\rm diff}^2\), by the same product estimates. Thus the solution continues as long as the base norm stays bounded. Equation (6) now applies to the actual local solution. Define \(Q\) by §3 and apply the finite sums in §7. Their limit controls every finite tangential order, so continuation gives the common interval through \(T\).

To let \(\tau\downarrow0\), take the same compact limits away from zero, now using the infinite bounds of (14). At any strictly smaller fixed radius and at level zero,
\[
 \|F_t-t^{-1}\mathcal L F\|+\|Q_t+Q/(2t)\|
     \le C(1+\sqrt{\nu/t}).                                    \tag{19}
\]
The norms here are the analytic sums with square root and \(j=0\), using no normal variable for \(Q\). For the term \(VF_\eta\) use \(\langle\eta\rangle F_\eta\) bounded by level two. The second tangential derivatives in (17) cost only a fixed radius decrease. All other terms follow directly from §4 and (13). Integrating the Hermite equations with multipliers \((s/t)^{n/2}\) and the scalar equation with \((s/t)^{1/2}\) gives
\[
       \|F-g\gamma(0)\|+\|Q\|\le C(t+\sqrt{\nu t})              \tag{20}
\]
for \(t\ge\tau\), using \(\gamma(\tau)-\gamma(0)=O(\tau)\). Thus the limiting initial traces are the prescribed ones. Nothing in this construction smooths the ambient initial sheet over a positive thickness.

## 9. Identification, uniqueness and rate

With the same compactness on any interval separated from zero, let \(\nu\downarrow0\) along a sequence in (5), (8). Equation (8) gives \(M\to\gamma\). All operators in (7) converge on bounded \(\eta\) intervals as in §4, while Gaussian control suffices to pass to all integrals in the scalar equation. The terms containing \(\nu/a\) tend to zero there. We obtain a solution of (12) with (20), the uniform bounds of (14) and the velocity interpretation (2).

Here is a direct comparison that avoids estimating any normal derivative of a difference beyond level zero in the energy. Use (14) with just \(j=0\), no finite truncation, at a radius \(\rho_d=\rho_0/4-K_d t\ge\rho_0/8\). Write \(E_d,\mathcal A_d,\mathcal D_d\) for these quantities on the differences of \(F,Q\). All fixed additional tangential derivatives of either individual solution at this radius are bounded, with an exponential margin. In the limiting right-hand sides take \(U^0(F)=\bar U(\gamma)+g_0^{-1}JF\) and \(V^0(F,Q)=\mathcal B_n dQ+R_n^0(F)\) also on the positive-viscosity pair, even though \(M\) may differ from \(\gamma\).

The errors in replacing the positive-viscosity equations by these right-hand sides can be written as ordinary level-zero sources of size \(C(\nu+\nu/a+a)\) and one term \(\partial_\eta h\) with \(\|h\|\le Ca\). Indeed
\[
 U-U^0(F)=a(\mathcal B_T dQ+R_T^a(F)),\qquad
 V-V^0(F,Q)=(R_n^a-R_n^0)(F).
\]
The first difference is bounded by \(Ca\langle\eta\rangle\) in the surface norm with margin. The second costs \(Ca\langle\eta\rangle^2\). Keep both errors in the normal flux in divergence form and use \(\|\langle\eta\rangle^2 F\|\le C\|\partial_\eta^2 F\|\), a consequence of (13) or the Hermite recurrence, and the corresponding bound for \(dPF\). In \(d(F(U))\) only one moment is needed. The scalar integrals use the same bounds with Gaussian tails and \(M-\gamma=a\,dQ\). Formula (17) and the first normal derivative of \(B_rF\) give the ordinary viscous sources. These estimates hold also when both solutions solve (12), with all sources zero.

For clarity, the difference of the limiting right-hand sides themselves costs
\[
        C(\mathcal A_d+\mathcal D_d)
\]
in the energy pairing. The term with \(V^0\partial_\eta(F_1-F_2)\) puts the growth of the fixed coefficient on the test, both factors controlled by (13). The derivative of the fixed \(V^0\) satisfies the same growth estimate. When the difference is on \(V^0\) or its normal derivative instead, use item 2 of §4 on the difference at level zero with one tangential derivative. The fixed \(\langle\eta\rangle F\) and \(\langle\eta\rangle F_\eta\) are bounded with the margin. For the remaining flux use
\[
   U^0(F_1)-U^0(F_2)=g_0^{-1}J(F_1-F_2),\qquad
   \partial_\eta J(F_1-F_2)=F_1-F_2.
\]
The differentiated difference here pairs with the fixed \(C\) in the supremum, and a difference on \(C\) or \(C_\eta\) costs one tangential derivative at level zero. Finally the tangential product and scalar terms have at most one such derivative on a difference. In these estimates (15) with the fixed factor exponentially bounded gives ordinary convolution on the difference indices, with the single derivative shared between the test and input. Equivalently for a fixed coefficient of word length \(l\) the convolution kernel is bounded by a polynomial in \(l+1\) times \(q^l\) for some \(q<1\), independently of the difference index.

With \(K_d\) large and \(T\) shortened, (13) now gives
\[
       E_d' + c\,t^{-1}\mathcal D_d
          \le C E_d+C(\nu+\nu/a+a)\sqrt{E_d}+Ct a^2 .           \tag{21}
\]
The last term comes from Young applied to \(Ca\sqrt{\mathcal D_d}\) after integrating \(\partial_\eta h\) by parts. In the uniqueness comparison of two limiting solutions all sources are omitted. Start at any positive time and let it decrease to zero using (20). Uniqueness follows. In the viscosity comparison apply Gronwall and take the supremum of \(\sqrt{E_d}\) up to \(t\). Since
\(\int_0^t(\nu+\nu/a(s)+a(s))\,ds\le C\sqrt{\nu t}\)
and \(\int_0^t s a(s)^2\,ds\le C\nu t^3\), the resulting quadratic inequality gives
\[
     \|F-F^0\|+\|Q-Q^0\|\le C\sqrt{\nu t}.                      \tag{22}
\]
Here \(a(s)=\sqrt{\nu s}\), and the norms use the reduced radius. This proves the asserted limiting system and the convergence rate for the reconstructed density.

## 10. From a tube solution to a Navier–Stokes solution

We first compare \(u\) of (3) to the composite in (1). All one-sided layer estimates in §4 also hold for ambient Cartesian projection. For \(|r|\le 2b\), compare the mass term in (3) to \(K(r,0)\gamma\), the Euler velocity minus background. Replacing \(M\) by \(\gamma\) costs \(O(a)\) by (8). Moving the source level \(az\) to zero within one side of the kernel costs \(C a|z|\). If the path crosses \(r\), there is also the signed jump at that level. Its integral is
\[
 D_xX_r\,g_r^{-1}\gamma
     \left(\int_{-\infty}^{r/a}g(z)\,dz-\tfrac12
                             -\tfrac12\operatorname{sgn}r\right)
        +O(e^{-c/a^2}).
\]
The jump multiplier can be evaluated at zero with \(O(a)\) error, by the Gaussian tail. For the primitive term (11) is uniformly bounded before multiplication by \(a\). Its direct part equals \(\chi(r)D_xX\,g_0^{-1}PF^0+O(a)\), by (22) and the Gaussian tails of \(PF\). Combining the two terms gives exactly (1) for \(u\). Outside \(|r|<2b\) sources are a fixed distance away, so the same bound without the layer follows by moving the mass source and integrating by parts in the primitive. In particular
\[
             \|u(t)\|_\infty\le C_0 .                             \tag{23}
\]
The velocity tends locally in distributions, and weak star in bounded functions, to the original discontinuous initial data.

**Vorticity residual.** In ambient coordinates let
\[
    \mathcal R=\partial_t\Omega_a+d_{\rm all} i_u\Omega_a
                                    -\nu\Delta\Omega_a.
\]
Then
\[
           \|\mathcal R\|_1+\|\mathcal R\|_2
                   \le C e^{-\kappa/(\nu t)}                    \tag{24}
\]
for some \(\kappa>0\). Here is a verification. In the moving tube the transport field for the residual is the relative one of §2. For \(|r|<b/2\), \(\Omega_a-\Omega=d\eta\wedge(g_a-g)M\). The normalization error, its time derivative and its first two normal derivatives there are bounded by a fixed polynomial in \(a^{-1},t^{-1}\) times \(e^{-c/a^2}\), including any fixed number of surface derivatives. The equation for \(\Omega\) is exact there. For \(b/2\le |r|\le b\), use the Gaussian bounds for \(F,\partial_\eta F,\partial_\eta^2 F\) and \(PF\) and its first three normal derivatives. They give exponentially small unweighted \(L^2\) norms on that set, with all fixed tangential derivatives. For a time derivative, (19) and (13) give a bound \(C(1+t^{-1}+\nu/a)\) in the weighted level-zero norm for \(F_t\) and hence for \(PF_t,M_t\) in their respective norms. Derivatives of the fixed cutoff and coordinate changes cost polynomial factors. The velocity and its first spatial derivatives are bounded by such polynomial factors by §4, including in the normal projection. Thus the same exponential estimate holds in the annulus. There is no residual outside. Converting forms, coordinates and volume back to physical ones costs only further polynomial factors, absorbed by decreasing \(\kappa\), since \(t^{-1}\le a^{-2}\) for \(\nu\le1\). Compact support gives the \(L^1\) estimate. The argument needs only two \(L^2\) normal derivatives of \(F\).

**Velocity residual.** The projected momentum residual is \(\mathcal K\mathcal R\). Indeed \(u_t^\flat=\mathcal K\partial_t\Omega_a\), and \(\mathcal K d_{\rm all} i_u\Omega_a=\mathbb P((u\cdot\nabla)u)^\flat\) by the gradient identity for \(i_u d_{\rm all}u^\flat\). The Laplacian commutes with \(\mathcal K\). The gradient of \(|u|^2/2\) can be discarded also on the cylinder, where its limits at both ends are constants and its gradient lies in the closure of compact gradients. Equivalently use the periodic Fourier modes and remove the full normal gradient in the zero mode. We have
\[
                 \|\mathcal K\mathcal R\|_{L^6}
                           \le C e^{-\kappa/(\nu t)} .            \tag{25}
\]
In three dimensions this follows by the homogeneous Sobolev inequality and the \(L^2\) bound for \(\nabla\mathcal K\). In the plane split the order-\(-1\) kernel near and far. Its local \(L^{3/2}\) and far \(L^6\) norms give (25) by Young. On the cylinder the only nondecaying kernel part is a multiple of \(\operatorname{sgn}(y)\) in the horizontal velocity. The total residual circulation is zero, so its convolution vanishes outside a fixed strip. In fact \(\int\Omega_a\) is constant by (3), (6), the compact support of the primitive, and \(dM=0\), while the transport and diffusion terms have zero integral. The remaining kernel has the same local singularity and exponential decay at the ends.

**Correction in ambient space.** The bounded \(u\) therefore obeys the mild equation with forcing \(\mathcal K\mathcal R\). This follows first between positive times from the projected equation and then from time zero by (23), (25) and the initial weak star limit. The projected heat-divergence kernel has \(L^1\) norm at most \(C(\nu s)^{-1/2}\) at lapse \(s\). For example write the nonlocal part as the integral of third heat-kernel derivatives from \(\nu s\) to infinity, then periodize if needed. The heat map from \(L^6\) to \(L^\infty\) has bound \(C(\nu s)^{-d/12}\) for \(0<\nu s\le1\).

Solve for \(z=u^\nu-u\) with zero initial data. Its Duhamel terms are minus the forcing in (25) and minus the projected divergence of \(u\otimes z+z\otimes u+z\otimes z\). Put
\[
    \|z\|_*=\sup_{0<t\le T} e^{-Lt/\nu}\|z(t)\|_\infty .
\]
On functions bounded by one in unweighted supremum, the Lipschitz constant of the tensor part is at most
\[
     C(C_0+1)\int_0^\infty (\nu s)^{-1/2}e^{-Ls/\nu}\,ds
                       \le C'(C_0+1)L^{-1/2}.
\]
Choose \(L\) large enough that this is less than \(1/2\). On any interval \((0,t]\) the weighted forcing norm is at most \(C e^{-\kappa/(2\nu t)}\), by heat smoothing and absorption of a fixed polynomial. Choose \(T\) so small that \(LT^2<\kappa/4\), then \(\nu_*\) so small that the ball of twice the forcing bound at \(T\) in \(\|\cdot\|_*\) lies in the unweighted unit ball. Contraction produces a bounded mild solution with the original data, unique among bounded mild solutions by the same local estimate. Applying the bound also on \((0,t]\) gives
\[
                   \|z(t)\|_\infty\le 2C e^{-\kappa/(4\nu t)} .
\]
Together with (22) and the composite comparison this proves (1).

## 11. Periodicity in three dimensions and noncompact surfaces

The conclusion extends to a horizontally doubly periodic sheet in three dimensions, viewed in \(\mathbb T^2\times\mathbb R\), with a compact embedded quotient as in §1. Indeed the periodic kernel is locally Euclidean plus an analytic remainder. Its nonzero horizontal modes decay exponentially at the ends. The zero mode has the same sign kernel as on the two-dimensional cylinder. For the zero mode of the residual one needs the integrals of the corresponding components to vanish. Pair \(\Omega_a\) with any constant one-form \(\beta\). Its integral is
\(\int_S M\wedge X^*\beta\), up to the fixed orientation. The compact primitive gives zero and \(X_r^*\beta-X^*\beta=r\,d(\beta(n))\) pairs to zero with closed \(M\). By (6) and the exact variation of \(X^*\beta\), that integral is constant. This proves the cancellation for (24). The zero-mode part of \(\mathcal K\mathcal R\) is thus supported in a fixed strip with an exponential bound. On the other modes apply the \(L^2\) bound on \(\nabla\mathcal K\), horizontal Poincaré and \(H^1\subset L^6\). The rest of the proof is unchanged.

Here is also a nonperiodic version in \(\mathbb R^3\). Assume
\[
   X(t,x)=(x,h(t,x)),\qquad x\in\mathbb R^2,
   \qquad \gamma=\gamma_\infty+\widetilde\gamma ,
\]
where \(h,h_t,\widetilde\gamma\) and the perturbations of the Euler traces from their planar constants have a uniform positive analytic radius in \(H^s(\mathbb R^2)\). Allow any constant tangential jump \(\gamma_\infty\). Use a Galilean frame with zero normal speed at infinity, uniform tube as before, and the planar Biot–Savart normalization. No smallness of the graph in its analytic norm is required. We give the changes to the proof since uniform-in-space estimates do not follow merely by localizing a compact result.

Use the fixed fields \(\partial_{x_i}\). For the analytic layer estimates, take joint complex translations of the graph variables in the conjugation argument. Near the diagonal the proof of §4 is local on unit charts with uniformly bounded overlap. Away from it the leading kernel, before multiplication by surface frames, is the flat kernel at level difference \(r-r'\), with error \(O(|x-y|^{-3})\) for \(|x-y|\) large. Indeed the displacement from the flat difference is bounded. The flat operator is bounded by its Fourier multipliers and its local part by the same chart argument. The error is uniformly integrable. For a constant input, the output minus its flat value belongs to \(H^s\), also under small complex translations. To see this, subtract the constant factors first. Changes in source factors are \(H^s\) inputs, and changes in target factors multiply the bounded constant or the \(H^s\) output. In the far kernel difference one can retain the displacements at \(x,y\) in the bound \(C|x-y|^{-3}\) times their sum in modulus. Use Young's inequality. In a near chart the difference of the frozen symbols and of the Schur remainders is bounded by the same estimates multiplied by a local supremum of finitely many derivatives of the perturbation, including order zero. This follows by differentiating the linearization and its quadratic Taylor error, or subtracting them directly. For the symbols use that their matrix arguments remain uniformly elliptic and close to real positive definite ones. For the remainders take the chart radius small enough to keep the Taylor correction uniformly small relative to the frozen distance. These local suprema are square summable on the unit lattice by Sobolev embedding on enlarged charts. The intermediate bounded annulus away from the diagonal uses the same displacement estimate with a bounded kernel. This proves the assertion in \(L^2\) for the translated perturbation, hence in \(H^s\) with analytic margin by Cauchy estimates. Joint and independent level derivatives follow as in §4. In particular all constants at infinity in (7) are the values calculated on the plane. The Leray projection argument applies without any change to square-integrable primitives. All formulas with nondecaying input can equivalently be defined by adding the planar velocity to the kernel on the difference of physical vorticities. The latter difference is in \(L^2\) at fixed positive thickness, and the layer formulas agree by truncating at large horizontal radius. The displacement of the horizontal truncation boundary is bounded and its kernel contribution is \(O(1/R)\) at radius \(R\).

Take \(\chi\) even and \(c\) odd. Work on \(F-g\gamma_\infty,Q\). The flat pair at infinity is \(g\gamma_\infty,0\). It solves (5), (8) exactly with flat coefficients. The cutoff mass distribution there is \(g_a\), so the tangential remainder at infinity is \(\gamma_\infty(Jg_a-Jg)/a\), an odd function. Its scalar integral against \(g\gamma_\infty\) is zero. The normal remainder vanishes. Also \(P(g\gamma_\infty)=0\). Subtract the flat equations before taking energies. Each remaining term is a product containing a perturbation or a coefficient difference, with the same estimates as in §§6–9. In particular the planar constants have bounded normal norms or the indicated velocity supremum bounds and have zero positive tangential derivatives. The geometric coefficients minus their planar values obey (9) on constant inputs by the analytic graph assumption.

In §8 use a horizontal Fourier cutoff and Hermite projection on the perturbation. The projected equation is an ordinary differential equation on a closed band-limited Hilbert space with locally Lipschitz right-hand side, by the fixed-cutoff derivative bounds. The energy estimates use constant coefficient Sobolev powers. Compactness in the horizontal variables holds on each bounded ball. For passing to the equation with compact tests, the tails of the nonlocal operators converge uniformly to zero as the radius of localization increases, by the \(L^2\) tail of the kernel \(O(|x-y|^{-2})\) against bounded \(L^2\) perturbations. In the primitive formula use (11) with a tangential derivative of the input. Constants at infinity have already been subtracted. Fourier projections on tests converge strongly globally. This justifies the same limits by diagonal extraction, with global bounds by lower semicontinuity. The integration by parts for \(dM\) uses the square-integrable difference from the flat constant. For the comparison exterior to the tube, moving the mass source by \(az\) now costs a kernel integrable at horizontal infinity after differentiation of the physical kernel. Derivatives of source frames and area factors are \(L^2\) there and pair with the \(L^2\) tail of the undifferentiated kernel. Separated targets have uniform bounds by the graph geometry. Thus the pointwise composite estimate for the tube velocity still holds.

For the last step let \(\Omega_f,u_f,\mathcal R_f\) denote the cutoff flat counterparts of (3), (24). The velocity \(u_f\) is a unidirectional shear plus a tangential constant. It has zero convective derivative. Its momentum residual \(\partial_t u_f-\nu\Delta u_f\) is exponentially small in the supremum, by the Gaussian tails of the cutoff and its normalization. Its curl residual and the first spatial derivative of that residual have the same bound with possibly smaller exponent. In place of (24) we have
\[
          \|\mathcal R-\mathcal R_f\|_2\le C e^{-\kappa/(\nu t)} .
\]
Indeed in \(|r|\le 2b\) compare physical Cartesian components pulled back by \(X_r(x)\) to the flat calculation at \((x,r)\). In \(|r|<b/2\) only the Gaussian normalization error occurs. In the annulus every residual term contains an exponentially small tail factor as in §10. Subtracting its flat counterpart inserts either a perturbation controlled in horizontal \(L^2\) with the same Gaussian bounds or a difference of coefficients or velocities controlled in horizontal \(L^2\) times an exponentially small planar factor. The change of the argument of the flat residual from \(r\) to \(h+n_3 r\) is bounded in \(L^2_x\) and multiplies the exponentially small supremum of its derivative. The volume Jacobian is uniformly comparable to one. Exterior to the tube the flat residual can only contribute where \(|y_3|\le b\) and \(|h(y_1,y_2)|\ge b\), of uniformly finite volume by \(h\in L^2\).

The perturbation of physical vorticity and its time derivative are square integrable at each positive time by the same coordinate comparison without the exponential gain. The velocity perturbation is in \(L^6\) with gradient in \(L^2\) by the ambient kernel. The projected perturbation momentum residual is \(\mathcal K(\mathcal R-\mathcal R_f)\) as before. For this identity the change in the nonlinear term is in \(L^2\). Besides the square-integrable gradient of the perturbation, the only other term uses the velocity perturbation on the support of \(\nabla u_f\). There it is in \(L^2\) by the layer estimates on the tube and the finite-volume exterior observation. The gradient of the changed kinetic energy is treated identically. Thus (25) holds for the difference and the remaining planar forcing is exponentially bounded in the supremum. The same contraction proves (1) in this geometry as well.

## 12. Two checks and sharpness of the rate

On a flat sheet with constants on the two sides, remove the common normal velocity by translation. The profile system has \(F^0=g\gamma\), \(Q^0=0\) and \(V^0=0\). Thus the normalized jump from \(-1\) to \(+1\) gives \(\operatorname{erf}(\eta/2)\) exactly.

On the circle of radius \(R\) in the plane let the exterior swirl be \(k/r_{\rm polar}\), \(k\ne0\), with stationary interior fluid. The jump one-form is \(k\,d\theta\). By rotational symmetry the normal velocities vanish, all scalar integrals in (8) are independent of angle, and \(F^0=g k\,d\theta\) solves (12) with spatially constant \(Q^0\). The composite has tangential speed \(k/(2R)\) on the circle. The exact swirl has vorticity equal to the heat evolution of the circular measure, since the velocity is tangential. Stokes' theorem gives
\[
        u^\nu_\theta(t,R)
          =\frac{k}{R}\Pr\{|(R,0)+a(Z_1,Z_2)|\le R\}
          =\frac{k}{R}\left(\tfrac12-\frac{a}{R}g(0)+O(a^2)\right),
\]
where \(Z_1,Z_2\) are independent with density \(g\). For fixed \(Z_2\) the upper endpoint in \(Z_1\) is
\(-a Z_2^2/(2R)+O(a^3 Z_2^4)\) when \(|aZ_2|\le R/2\). The lower endpoint and the complement of this range contribute exponentially small errors. Use \(\mathbb E Z_2^2=2\). This verifies the curvature sign and proves that the order of (1) for the leading composite cannot in general be improved.

## 13. Relation to earlier results

The [handbook survey, §2 (II-2)](https://arxiv.org/abs/1610.05372) separates solvability of the reduced equations from justification of the expansion. The [Caflisch–Sammartino chapter](https://iris.unipa.it/handle/10447/16409) treats the analytic reduced problem. [Sueur, §4.12, equations (270)–(271)](https://arxiv.org/pdf/0812.2145) identifies the next normal component needed for nonlinear closure. In (2), subtract the appropriate Euler trace from \(L\) on each half-line to obtain the tangential correction. Its jump cancels the inviscid one and its normal derivative agrees at zero. The normal coefficient \(V^0\) includes the first Taylor variation of the exterior normal velocity in the distance coordinate, and (8), (10)–(12) determine the rest. The proof uses neither prepared initial layers nor a separately prescribed first-order exterior correction.

The [Caflisch–Lombardo–Sammartino analysis](https://iris.unipa.it/bitstream/10447/386700/2/Vortex_Layer_CPAM.pdf) and the [planar](https://arxiv.org/abs/2505.18655) and [three-dimensional](https://arxiv.org/abs/2607.19233) desingularization results concern smooth Euler approximations. [Sueur's energy criterion](https://arxiv.org/abs/1708.08866) gives conditional velocity convergence in the energy norm. Estimate (1) resolves the inner velocity on the diffusive scale itself for the analytic geometries specified above.



## References

- C. Bardos, E. Tadmor, and collaborators / Handbook survey on vortex sheets, §2 (II-2), [arXiv:1610.05372](https://arxiv.org/abs/1610.05372).
- R. E. Caflisch and M. Sammartino, *Existence and singularities for the Prandtl boundary layer equations / analytic reduced vortex layer*, IRIS UniPA [10447/16409](https://iris.unipa.it/handle/10447/16409).
- F. Sueur, *Viscous profiles of vortex sheets*, [arXiv:0812.2145](https://arxiv.org/abs/0812.2145) (§4.12, equations (270)--(271)); *On the inviscid limit for the Navier--Stokes system with a vortex sheet initial data*, [arXiv:1708.08866](https://arxiv.org/abs/1708.08866).
- R. E. Caflisch, M. C. Lombardo, and M. Sammartino, *Vortex layers of small thickness*, Comm. Pure Appl. Math.
- Planar and three-dimensional vortex sheet desingularization results, [arXiv:2505.18655](https://arxiv.org/abs/2505.18655) and [arXiv:2607.19233](https://arxiv.org/abs/2607.19233).
