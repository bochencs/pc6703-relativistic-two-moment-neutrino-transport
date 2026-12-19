# Independent audit of the four-number step

19 December 2026 UTC. I checked the problem wording and earlier [domain solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/373), [positive transport construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/451) and [updated review](https://github.com/OpenRSI-Foundation/physics-commons/issues/1989). The polar quadrature objection to the earlier method was resolved. The remaining distinction here is the cost and implementation of a **moment-only** evolution in the general prescribed geometry. A separate reference integration for checking closure accuracy is appropriate.

## Checks on the proof

* Multiplying the spectral stress by the normal gives four independent components in any basis. Number and energy weights need the constant-bin prescription in §2. One does not generally infer the energy integral from the number integral alone. In the cap solve the two inequalities for $c\pm3b$ give real square roots on the entire bracket. At a root the cap lies on the desired positive ray. The weighted profile of a supporting cap is unique up to a set of area zero. For the near-center affine inverse, $D^2-k^2=9+6k(v\cdot d)-k^2(1-|v|^2)>0$, since $k(v\cdot d)=k^2(1-|v|^2/3)$. Thus both constraints remain finite. At an affine/cap switch both witnesses agree with the prescribed four data.
* The angular generator can be obtained without coordinate poles. Multiplying $(\omega+n\times b)$ by cross product with $n$ gives $\omega\times n+b-n(b\cdot n)$. The correction in (5) cancels the mean via the energy coefficient and cancels the other two spherical harmonics by the negative Casimir eigenvalues. Centered angular differencing maps the first frequency correctly. Its second-frequency derivative is too small by a factor $\cos\theta$, so dividing that mode by $\cos\theta$ is essential. This factor is bounded below by $3/5$ on the stated interval. The weak drift in (7) needs at most degree three even after correction. All diagonal losses are bounded before enforcing (9). Evaluating the update on a completely occupied cell with occupied neighbors gives the *new* weight exactly. Positivity and the complement then establish the same upper bound for arbitrary admissible data.
* For the dilute option, dividing a cap by $1+v\cdot n$ after the prescribed rescaling gives an explicit witness on the new ray. The upper bound on the boosted affine mean in §7 implies its scaled angular maximum is at most $(1-|v|)/(1-|v|/3)$. The cone derivative signs reduce to a positive quadratic $6x^2-8x+3$ and the cubic in §7.2, whose derivative is $10(3x-2)^2$ and whose value at $1/2$ is $-1/4$. These cone errors refer to scalar longitudinal moments. The optical-depth test uses tensor norms.
* For the implicit-rate option in §10, write $u=\alpha(b+\sigma)$ and $a=\alpha b$. Direct substitution gives $q(1-L)=a/(1+a)$. The excess diagonal weight times $(1+u)(w+u)$ is $pw+u[p(1+w)-w]$, nonnegative since $p\ge w>0$. Integrating the convex combination against a convex entropy first bounds the contribution involving $T$ by $L\langle G\Phi(f^*)\rangle$ when $\Phi(f_{\rm eq})=0$. This is an estimate for the formal angular witness. Reclosure is not proved to dissipate that entropy. The reported stiff limits concern the collision map in one cell.

## Independent calculation for the stellar comparison

I checked the [Garching file instructions](https://wwwmpa.mpa-garching.mpg.de/ccsnarchive/data/Tamborra2017/data/readme.pdf). Integrating the single-helicity measure over azimuth supplies a factor $1/(4\pi^2)$ in the density per unit cosine, consistent with §12. I verified all four source digests, formed a second reference from the printed numbers, and independently recomputed the closure using 60-decimal-digit arithmetic in radial symmetry. See [program](radial_reference.py), [derived angle integrals](radial_moments.csv) and [log](radial_reference.log).

On an interval $[a,b]$ between two successive angular nodes with values $A,B$, the integral with weight $\mu^k/2$ of the linear interpolant is
$$
 \frac{b-a}{2(k+1)(k+2)}
   \sum_{j=0}^k a^{k-j}b^j[(k-j+1)A+(j+1)B].
$$
This comes from the binomial theorem and elementary beta integrals. It avoids angular quadrature. For the separate radial closure solve, the slope $d$ of an affine profile is clipped by the two endpoints at $\mu=\pm1$. Beyond these endpoints solve the cap mass explicitly with cap sign $\sigma$ and $u=\sigma v$,
$$
   h= \frac{2m}{1+u+\sqrt{(1+u)^2-4um}} .
$$
The cap moments then come from direct antiderivatives of monomials. The weight on the cap is found from the weighted scalar flux alone. This avoids the vector bisection, integrated tensor formulas and ray-distance calculation of the production algorithm. It works here because the velocity is radial and the input masses are below one half.

Over all 372 locations and three parameter choices the maximum difference of the four axial outputs between this computation and the transport closure was below $9\cdot10^{-16}J$ on the reference run. All 18 rounded mean and maximum values of §12 were recovered. The agreement checks implementation. The actual discrepancies against the input data are much larger and are reported in §12. Duplicate printed cosines in the exterior and the broad energy group limit interpretation.

## Disposition

The analysis supports the stated realizability result for massless particles under its geometry, explicit streaming timestep and collision hypotheses. The preservation theorem is in exact arithmetic. The floating-point guards do not constitute an interval-arithmetic proof of every machine iterate. The method is first order on smooth closed-moment data, with substantial model error in some anisotropic cases. No full-physics supernova evolution, closure uniqueness for arbitrary inputs, or external grade follows from these checks.
