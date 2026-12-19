# Four evolved numbers per cell for relativistic Fermi transport without an angular grid

## 1. Setting and result

Consider massless neutrinos in a smooth time-dependent spacelike $3+1$ chart, with a smooth fluid tetrad $e_a{}^\mu$, $e_0=u$, arbitrary subluminal fluid speed and signature $(-+++)$. Use comoving energy $\epsilon>0$ and direction $n\in S^2$, so $p^\mu=\epsilon e_a{}^\mu l^a$ where $l=(1,n)$. Angle brackets mean $d\Omega/(4\pi)$ integration. We assume prescribed geometry, fluid and collision data during the step. They may change between and within steps. Units and a common positive spectral normalization can be scaled out.

The construction below gives a first-order finite-volume scheme in time, three spatial coordinates and comoving energy. It evolves exactly four real numbers per cell and uses only fixed-size tensor operations and a scalar bracketed closure solve. There is no angular partition, quadrature or angular array in the transport algorithm. The proof uses six rotations of a continuum witness that never have to be evaluated on individual rays. All cells, including the exact boundary of the continuum Pauli domain, admit the same update. Under a stated CFL condition and a positive collision step, every iterate admits a common $0\le f\le1$ for all its angular moments through degree three. The transport number budget telescopes. A discrete geometric identity preserves both constant extremes even on time-dependent backgrounds.

The problem asks for a realizability-preserving moment scheme and closure error tests. A chosen closure is an approximation. Two moments cannot in general identify the full angular distribution. The proof does not establish convergence to the full kinetic solution for arbitrary angular data or solve the coupled matter and metric equations.

## 2. Data, frame conversion and closure

Put $H=\sqrt{-\det g_{\mu\nu}}$, $W(n)=H e_a{}^t l^a=W_0(1+v\cdot n)$ with $W_0=H u^t>0$ and $|v|<1$. On a spatial cell use the center tetrad on each time slice. On an energy bin $[\epsilon_-,\epsilon_+]$ use the number weight $w_\epsilon=(\epsilon_+^3-\epsilon_-^3)/3$, with a piecewise constant angular occupation across the bin. Evolve
$$
           U=\langle W(n)\,l f\rangle,\qquad
           (m,j)=U/W_0=\langle(1+v\cdot n)(1,n) f\rangle .                 \tag{1}
$$
These are the four Eulerian moments in a fluid-tetrad basis, with the number normalization. Indeed, let $N$ be the Eulerian unit normal, with $N_\mu=-\alpha\partial_\mu t$ and $\alpha$ the lapse. Strip the positive known spectral factor from the stress, so $T^{ab}=\langle l^a l^b f\rangle$. Then $-T^{\mu\nu}N_\nu=\mathcal E N^\mu+\mathcal F^\mu$, $\mathcal F\cdot N=0$, has fluid-tetrad components $\alpha U/H$. The inverse is the same linear basis conversion in reverse. With a different group normalization use the ratio of integrals of its spectral weight to $w_\epsilon$ under the stated constant-bin prescription. There is no universal conversion between energy- and number-weighted bin integrals for arbitrary variation within a bin. After closure the unweighted angular moments supply the comoving data and either tetrad can be used for the stress and rank-three tensor by the usual tensor transformations.

### 2.1. A well-conditioned cap solve

Use the continuum weighted-cap geometry of [Titov, PC-6703 #373](https://github.com/DTitovAI/physics-commons-research/blob/3a217a891e3125347515caad64a1929b8e981a87/pc-6703/proof.md). Here is a direct scalar inversion avoiding optimization over supporting planes. It also gives a closure exact on all physical affine angular profiles.

The feasible set of (1) is compact convex by weak-star compactness. At $m=0,1$ use respectively $f=0,1$ with $j=0,v/3$. These witnesses are unique since $W$ is strictly positive. For $m>1/2$ optionally reconstruct vacancies from $(1-m,v/3-j)$, then complement all moments. For $0<m<1$ put $\delta=j-mv/3$. At $\delta=0$ take the constant $m$. Otherwise let $d=\delta/|\delta|$. At fixed $m$ the center $j_0=mv/3$ is interior, for example by small variations through affine occupations. The boundary on this ray comes from a cap $f=\mathbf 1_{e\cdot n\ge1-2h}$. Indeed maximizing $e\cdot j$ with mass fixed fills the angles with largest $e\cdot n$ since the weight is common and positive. The boundary circle has measure zero, so the maximizing occupation is unique for each supporting direction. Existence of a supporting plane at the ray endpoint then suffices.

Put $q=h(1-h)$ and $B=h^2(1-2h/3)$. Integrating the cap gives
$$
 m=h+q(e\cdot v),\qquad
 j=Bv+c e,\qquad c=h^2+(1-2h)m>0 .
$$
Let $b=m/3-B$, $a=v\cdot d$ and $v_\perp=v-ad$. For the boundary direction, $ce-bv$ is a positive multiple of $d$ and $e\cdot d>0$. Thus
$$
 e(h)=d\sqrt{1-(b/c)^2|v_\perp|^2}+(b/c)v_\perp .
$$
Solve
$$
 h+h(1-h)\,e(h)\cdot v-m=0,\qquad
                  1-\sqrt{1-m}\le h\le\sqrt m.                           \tag{2}
$$
On the entire bracket $c-3b=2h(2h-h^2-m)\ge0$ and $c+3b=2(1-h)(m-h^2)\ge0$. Hence $|b/c|\le1/3$. The signs at the endpoints are strictly negative and positive by $|v|<1$. Every zero gives a boundary cap on the desired ray, with distance
$$
           \rho=c\sqrt{1-(b/c)^2|v_\perp|^2}-ba>0 .
$$
There is exactly one zero. Two would give the same endpoint by convexity and then the same cap by uniqueness for a supporting direction. The data are feasible exactly when $|\delta|\le\rho$ after the mass and endpoint tests. Bisection needs no derivative. At small $m$ use the variable $h/m$, with the additional bounds $1/(1+|v|)\le h/m\le1/(1-|v|)$, and form $c/m,b/m$ before dividing. This avoids representing a thin cap by subtracting its threshold from one.

### 2.2. Affine and cap interpolation

For angular profiles $f=c_0+d_0\cdot n$ the inverse of (1) is
$$
 c_0=\frac{m-v\cdot j}{1-|v|^2/3},\qquad d_0=3j-c_0v .
$$
Use it whenever $|d_0|\le\min(c_0,1-c_0)$. Otherwise the last feasible affine profile on the same ray has amplitude $r$ obtained by inserting $j=mv/3+r d$ into this test. Explicitly, with $k=(v\cdot d)/(1-|v|^2/3)$ and $D=|3d+k v|$, use
$$
          r=\min\{m/(D+k),(1-m)/(D-k)\}.
$$
Indeed $c_0=m-kr,\ d_0=r(3d+k v)$ and $D>|k|$. Interpolate this profile and the cap at $\rho$ with cap weight $(|\delta|-r)/(\rho-r)$. The denominator is positive since the nonconstant affine profile cannot coincide almost everywhere with a cap. Convexity gives a physical witness and the required data.

Writing tensors without indices, the cap moments through order three are
$$
 h,\quad q e,\quad BI+q(1-2h)ee,\quad
       q^2\,\operatorname{sym}(eI)+q(1-5q)eee ,                           \tag{3}
$$
where $\operatorname{sym}$ sums the three placements. The affine moments are
$$
 c_0,\quad d_0/3,\quad c_0 I/3,\quad \operatorname{sym}(d_0 I)/15 .
$$
These follow by integrating powers of $e\cdot n$ with density $1/2$ and uniform transverse azimuth, or by rotational symmetry. The formulas remain scaled at $m\ll1$ without a rounded angular threshold. The first and second displayed tensors in each list are unweighted density and flux. Pressure and the rank-three angular moments come from the very same witness.

## 3. Relativistic transport in rotational form

The starting point is the conservative mass-shell equation in mixed coordinates, as in [Cardall, Endeve and Mezzacappa](https://arxiv.org/abs/1305.0037). For clarity, derive the form needed here. Write $\nabla_{e_c}e_b=\Gamma^a{}_{bc} e_a$. Geodesic motion with affine parameter $\tau$ gives $dp^a/d\tau=\epsilon^2 \Lambda^a{}_b(n)l^b$ where $\Lambda^a{}_b=-\Gamma^a{}_{bc}l^c$. With the first index lowered this matrix is skew by metric compatibility. Therefore there are affine three-vectors $b(n), \omega(n)$ such that
$$
 \Lambda l=(b\cdot n,\ b+\omega\times n),\qquad
 \dot\epsilon=\epsilon^2 b\cdot n,\qquad
 \dot n=\epsilon[\,b-(b\cdot n)n+\omega\times n\,].
$$
Write $T_i=(\mathbf e_i\times n)\cdot\nabla_{S^2}$ for the three rotation generators. They are divergence-free on the sphere. Set
$$
 A^j=H e_a{}^j l^a,\qquad B=H b\cdot n,\qquad
 C=H(\omega+n\times b).
$$
Here $B$ is an energy-drift coefficient, separate from the cap coefficient in §2. The angular velocity divided by $\epsilon$ equals $C\times n/H$. Both $B$ and $C$ are polynomials of degree at most two on $S^2$.

The invariant mass-shell volume is proportional to $H\epsilon\,d^4x\,d\epsilon\,d\Omega$. Indeed in canonical coordinates the Hamiltonian vector field is divergence-free and preserves the future null shell, hence the density $\delta(g^{\mu\nu}p_\mu p_\nu/2)$ on its positive branch times $d^4x\,d^4p_\mu$. Changing to tetrad momenta contributes $H$, and integrating out the positive temporal component contributes $1/\epsilon$. This gives the conservative streaming equation
$$
 \partial_t(W f)+\sum_j\partial_j(A^j f)
 +\epsilon^{-2}\partial_\epsilon(\epsilon^3 Bf)
 +\sum_i T_i(C_i f)=0 .                                                   \tag{4}
$$
The same formula evaluated at $f=1$ gives an identity among the coefficients. Pairing with $l$ and integrating gives the four spectral number-normalized moment equations. Angular integrations by parts use $\langle l T_i(C_i f)\rangle=-\langle (T_i l) C_i f\rangle$, valid even for discontinuous cap witnesses. There is no small-speed or weak-field expansion here.

## 4. A discrete geometric identity

Take rectangular coordinate cells. At the cell center use $W^0,W^1$ on consecutive time slices spaced by $\Delta t$. At each spatial face use its midpoint value of $A^j$ at the intermediate time, shared by both cells. Use $B,C$ at the space-time center of the cell. The following correction avoids any need for exact geometric quadrature. Form the polynomial
$$
       D=(W^1-W^0)/\Delta t+\sum_j(A^j_+-A^j_-)/\Delta x_j ,
$$
where $+,-$ indicate upper and lower faces. Replace $B$ by
$$
       B'=B-\langle D+3B\rangle/3 .
$$
This is common to all energy faces at that spatial location. Compute $R=D+3B'+\sum_iT_i C_i$. Its mean is zero and its degree is at most two. Write $R=R_1+R_2$ as a linear polynomial and a trace-free quadratic on the sphere. Replace
$$
       C_i'=C_i+T_i(R_1/2+R_2/6).
$$
Since $\sum_i T_i^2$ is the spherical Laplacian with eigenvalues $-2,-6$ on these pieces, one obtains identically
$$
                    D+3B'+\sum_i T_i C_i'=0 .                              \tag{5}
$$
All operations are on constants, three-vectors and symmetric $3\times3$ matrices. For example, subtracting one third of the trace times the identity extracts the trace-free quadratic. For smooth data and exact midpoint connection values the changes are $O(\Delta t^2+\sum_j\Delta x_j^2)$ by (4) at one. The same order follows from second-order connection differences. Preservation below needs only (5), even if the geometry is supplied approximately.

## 5. Six rotations as a positivity proof

Fix a parameter $0<h\le1$, distinct from the cap area in §2. Use rotations $R_{i,\pm}$ about axis $i$ by angles $\pm\theta$, with
$$
 \tan(\theta/2)=h/2,\qquad s=\sin\theta=\frac{h}{1+h^2/4},\qquad
            z=\cos\theta=\frac{1-h^2/4}{1+h^2/4}.
$$
For a polynomial $C_i'$ let $C_{i,2}'$ be its azimuthal frequency-two part about axis $i$. To obtain this part, take the quadratic matrix on the perpendicular two-plane, subtract half its two-dimensional trace times the planar identity and extend by zero in direction $i$. Set
$$
               c_i=C_i'+(1/z-1) C_{i,2}' .
$$
A frequency-one sine or cosine has centered rotated difference divided by $2s$ equal to its azimuthal derivative. A frequency-two mode has the additional factor $z$. Constants have zero difference. Hence
$$
       [c_i(R_{i,+}n)-c_i(R_{i,-}n)]/(2s)=T_i C_i'(n).                     \tag{6}
$$
Choose a scalar $a_i\ge\|c_i\|_\infty$ and rates $r_{i,\pm}=(a_i\pm c_i)/(2s)\ge0$. Define the conservative angular jump operator on densities
$$
    L^* f(n)=\sum_{i,\pm}\{ (r_{i,\pm} f)(R_{i,\mp} n)-r_{i,\pm}(n) f(n)\}.
$$
Rotation invariance and (6) give $\langle L^* f\rangle=0$ and $L^*1=-\sum_iT_i C_i'$. The only nonzero components of its four-moment contribution are
$$
 \boxed{\displaystyle
    \langle n L^* f\rangle
       =\sum_i\left\{\mathbf e_i\times\langle n c_i f\rangle
          -\frac{h a_i}{2}\left(\langle n f\rangle-
                    \mathbf e_i\langle n_i f\rangle\right)\right\}.}        \tag{7}
$$
Indeed one may move the rotations onto the linear test $n$ under the integral. The odd difference gives the cross product and the even term uses $(1-z)/s=h/2$. Formula (7) is the implemented angular update. **No rotated witness is sampled.** Its first term differs from the continuum drift with $C_i'$ by $O(h^2)$ and its second term is an explicit $O(h)$ numerical diffusion for bounded coefficients. The correction of the frequency-two part ensures exact preservation at full occupation even at finite $h$.

## 6. Four-component update, timestep and collisions

For any polynomial $P(n)$ of degree at most two choose a scalar $a(P)\ge\|P\|_\infty$. For example for $P=p_0+p\cdot n+n^TQn$ use $|p_0|+|p|+\|Q\|_F$. Write $P^\pm=(P\pm a(P))/2$ and $\mathcal M(P,f)=\langle l P f\rangle$, obtained by contraction with (3) and the affine tensors. On each face use the common oriented flux
$$
      \widehat F(P;f_L,f_R)=\mathcal M(P^+,f_L)+\mathcal M(P^-,f_R).
$$
The left cell is the one at smaller coordinate. In space use $P=A^j$, in energy use $P=B'$, taking an admissible ghost state at an exterior boundary. This is a Lax–Friedrichs split of the continuum angular flux with scalar dissipation. Prescribed inflow can be completed by any specified admissible exterior moment state. At $\epsilon=0$ the face flux vanishes.

Denote the upper minus lower face difference of a flux by $\Delta_j$ or $\Delta_\epsilon$. With $f$ denoting the local witness reconstructed from (1), the transport step is
$$
  U^* = U^0-\Delta t\left[
      \sum_j\frac{\Delta_j\widehat F(A^j)}{\Delta x_j}
      +\frac{\Delta_\epsilon(\epsilon^3\widehat F(B'))}{w_\epsilon}\right]
        +\Delta t\,(0,\langle n L^* f\rangle).                             \tag{8}
$$
The new state uses $W^1$ in (1). Its first component times coordinate volume and $w_\epsilon$ counts particles up to a common constant, so the global number balance has only the signed boundary fluxes. This follows directly by summation since the spatial and energy fluxes are shared.

A sufficient explicit timestep in every cell is
$$
 \Delta t\left[
   \sum_j\frac{a(A^j_+)+a(A^j_-)}{\Delta x_j}
   +\frac{(\epsilon_+^3+\epsilon_-^3)a(B')}{w_\epsilon}
   +\sum_i a_i/s\right]\le W_0^0(1-|v^0|).                              \tag{9}
$$
If all relevant rates vanish the bound is vacuous. On a fixed smooth background one may for instance choose $h$ proportional to a dimensionless mesh spacing as the mesh is refined. Bounded geometry on a compact range, a positive time-slice weight bounded away from zero and quasiuniform refinement then allow timesteps of first order in the mesh spacing. Near a light-speed boost (9) can be restrictive.

**Proof of preservation.** Temporarily apply (8) to the full angular density $Wf$ using the scalar split $P^+ f_L+P^- f_R$ and $L^*f$ itself. The self-loss coefficient uses $(A^j_+)^+-(A^j_-)^-$ in each spatial direction, the corresponding two $\epsilon^3$-weighted energy terms and $\sum_i a_i/s$ for the angles. It is bounded by the bracket of (9). The diagonal coefficient after loss is therefore nonnegative at every $n$, and all gains are nonnegative. Applying the same map to the constant one, energy differencing gives exactly $3B'$ since $\Delta_\epsilon(\epsilon^3)=3w_\epsilon$. Equations (5) and (6) then give exactly $W^1$. By linearity the result for the old occupations lies between zero and $W^1$, including in the presence of bounded ghost data. Divide by $W^1$ and integrate with the four weights to obtain a physical witness for (8). Reconstruction by §2 may replace that witness while keeping its four weighted moments. Induction gives the property after arbitrarily many steps.

**Collisions.** For example, after streaming reconstruct $f^*$ at the new geometry, put $J=\langle f^*\rangle$ and take nonnegative groupwise coefficients $j,\kappa,\sigma$ for emission, absorption and isotropic elastic scattering. Use a collision increment in (1) equal to
$$
       \Delta t\, H\langle l [ j(1-f^*)-\kappa f^*+\sigma(J-f^*) ]\rangle .
$$
The covariant collision term here has the standard comoving energy factor $\epsilon$ multiplying the bracket. Require $\Delta t H(j+\kappa+\sigma)\le \min W^1$, or subcycle and reconstruct between substeps. Pointwise after dividing by $W^1$ this is a convex combination of $f^*,1,0,J$. Scattering preserves the number component exactly. This suffices also for coefficients chosen explicitly from the current cell state. These conditions specify a collision class, without asserting unconditional stability for arbitrary implicit reactions.

**Consistency.** On smooth reconstructed moment fields pair (4) with $l$ and use the tensor formulas for each coefficient. Spatial and energy splits give the physical flux at equal states. Their artificial dissipation contributes first-order truncation error on smooth uniform grids with locally Lipschitz dissipation coefficients and smooth moment fields. The geometry correction has second-order size under the midpoint hypotheses, and (7) has first-order angular error for $h$ of first order. The time difference and explicit collision split are first order. This is consistency with the closed four-moment equations away from nonsmooth states, independent of the unconditional-in-data invariant-domain argument under (9).

## 7. Conditioning and a dilute modification of the closure

### 7.1. Simplicity of the scalar root

The scalar solve (2) has a simple root for any strictly subluminal velocity. Let $u=b/c$, $P=|v_\perp|^2$, $s=\sqrt{1-u^2P}$, $x=e(h)\cdot v=as+uP$, $w=1-2h$. At the root,
$$
 c=q(1+wx),\qquad
 u'=\frac{-2q-2(h-m)u}{c}=-\frac{2(1-ux)}{1+wx}.
$$
As $dx/du=P(1-ux)/s^2$ and $|v|^2-x^2=P(1-ux)^2/s^2$, the left side $g$ of (2) has derivative there
$$
 g'(h)=1+wx-\frac{2q(|v|^2-x^2)}{1+wx}
       \ \ge\ \tfrac12(1+wx)\ \ge\ \tfrac12(1-|v|).
$$
This follows from $4q=1-w^2$ and $(1+wx)^2-(1-w^2)(1-x^2)=(w+x)^2$. It also proves local smooth dependence away from the branch changes. Uniform conditioning up to the speed of light is not assumed.

### 7.2. A rescaling for dilute beams

For the computations below use the following option before applying §2.2. First pass to vacancies if $m>1/2$. For $0<m\le1/2$ put $z=j/m$, choose $0\le\lambda\le1$ and set
$$
   m'=\max\{m,\ (1-|v|)\min(1/2,\lambda(1-|z|))\}.
$$
Close the data $(m',m'z)$ by §2 and multiply every resulting moment by $m/m'$. Finally complement the moments if using vacancies. The default in the reference program is $\lambda=1/2$, while zero gives §2 unchanged.

**Proof.** For any positive feasible mass $|z|<1$ by strict positivity of the angular measure of the occupied set. A uniform spherical cap of area fraction $1-|z|$ about $z/|z|$ has unweighted mean direction $z$, using the full sphere at zero. Dividing its indicator by $1+v\cdot n$ and multiplying by $1-|v|$ gives an admissible occupation with weighted mass $(1-|v|)(1-|z|)$ and weighted mean direction $z$. Thus all masses up to this value are feasible along the ray. This proves feasibility when the option raises the mass. Scaling back preserves both bounds and gives exactly the requested weighted moments. Feasibility checking can be performed before or during this step, since any successful reconstruction also supplies a witness for the original data.

Every affine physical profile is still recovered exactly. If the mass is raised, the scaled affine profile is nonnegative, and its maximum is at most $2m'/(1-|v|/3)\le1$ by $|d_0|\le c_0$ and $m=c_0+v\cdot d_0/3$. The uniqueness argument for boundary data also continues to apply.

**Exact uniform cones.** At $v=0$ let $f$ be any constant brightness in $[0,1]$ on a cap of area fraction $h\le1/2$, zero elsewhere. If nonempty, $|z|=1-h$. With $\lambda=1$ the mass is raised to $h$ and the new data force the unique saturated cap. Hence every moment through order three is exact for all such brightnesses and openings. This includes the exterior distribution of an opaque uniformly emitting sphere in its rest frame. It does not require resolving a narrow beam by quadrature.

For the default $\lambda=1/2$ there is also a sharp error formula on this example. Write $u=\max(\text{brightness},1/2)$, $x=uh$ and $\beta=(2-3h)/(2-3x)$. For the longitudinal pressure and third moment divided by the unweighted density, the errors are
$$
 F_i^0+\beta(F_i(x)-F_i^0)-F_i(h),\qquad
 F_2^0=1/3,\quad F_3^0=1/5,\quad
 F_2(h)=1-2h+4h^2/3,\quad F_3(h)=(1-h)(1-2h+2h^2).
$$
These follow by (3) and the limiting positive affine profile at unweighted flux fraction $1/3$. Both errors decrease with $u$ to zero at one. Differentiating, the signs are those of $-(6x^2-8x+3)$ and $30x^3-60x^2+40x-9$, respectively, both negative for $0\le x\le1/2$. At $u=1/2$ the errors reduce to
$$
 \frac{2h(1-h)^2}{4-3h},\qquad
 \frac{h(36-120h+130h^2-45h^3)}{10(4-3h)} .
$$
The first maximum is attained at $1-1/\sqrt3$. The second is attained at the sole root in $(0,1/2)$ of $135h^4-500h^3+640h^2-320h+48$. To see uniqueness, substitute $h=t/(2(1+t))$ and apply Descartes' rule to the numerator. Thus the sharp maxima are about $0.10313$ and $0.10333$. These are component errors on uniform cones, distinct from the tensor norms below.

## 8. Implementation and transport verification

[transport.py](transport.py) is a vectorized CPU reference implementation. The persistent radiation state has four real numbers per space-energy cell. Temporary angular tensors have $1+3+9+27$ entries in this implementation without symmetry compression. The geometry uses the four coefficients of each time and spatial face and fixed-size quadratic coefficients in space only. There are no angular faces or angular degrees of freedom, including in temporary storage. Computational work is linear in the number of space-energy cells at fixed precision. The scalar inversion takes at most 51 bisections here. The implementation can process independent batches given neighboring states.

The practical distinction relative to [Damböck, #451](https://github.com/OpenRSI-Foundation/physics-commons/issues/451) is the direct contraction of a positivity-preserving angular update into moment space. The earlier scheme uses angular tiles and a phase-volume balance. Its [updated review](https://github.com/OpenRSI-Foundation/physics-commons/issues/1989) reports that its polar-face quadrature objection was resolved. Our scheme uses the rotation generators, the degree-two correction in §4 and the dual action (7). Its geometry has no polar-coordinate singularity. Both schemes use the same underlying massless Liouville identity, and both share the earlier continuum cap geometry cited in §2.

In [verify.py](verify.py) space is periodic. Unless specified, the spectral exterior copies the neighboring bin. The tables summarize the [reference run](verify.log), made with a single BLAS thread. In the 1,890-cell cap test, with coefficients prepared and including fresh cap initialization and reconstruction, ten successive timing repetitions took about three microseconds per cell per step. These timings describe this Python test, without a claim of production throughput. The proof is in exact arithmetic. The numerical code admits an absolute boundary tolerance of $2\,10^{-13}$ in normalized inputs and clamps the final mixture to $[0,1]$. Thus small projection errors are possible for rounded data. The code reports a failure outside the tolerance. Extreme boosts, very small occupations, or vacancies below representable differences from one can require additional precision or carrying vacancy data separately.

### 8.1. Geometry against canonical Hamilton equations

On the periodic $[0,2\pi)^3$ box, write the metric as $-\alpha^2dt^2+\sum s_i^2(dx^i+\beta_i dt)^2$. Use
$$
\begin{aligned}
 \alpha&=1+0.11\sin(t+y)\cos z,\\
 \beta&=(0.07\cos(x+t),-0.08\sin(y+z-t),0.055\cos(x-z+t)),\\
 \log s&=(0.12\sin(y+t),0.15\cos(z-t),0.10\sin(x+t)),\\
 v&=(0.78+0.07\sin(y+2t),0.22\sin(z-x+t),0.16\cos(x+y-t)).
\end{aligned}
$$
Boost the Eulerian orthonormal frame without a further rotation. The transport code centers differences of the tetrad at spatial faces and the two time slices, obtains metric derivatives algebraically from them, forms the Christoffel and tetrad connections, and projects out roundoff in the metric-skew symmetry.

For an independent calculation use canonical spatial covector $k$, $q_i=k_i/s_i$ and the coordinate-time Hamiltonian $\mathcal H=\alpha|q|-\beta\cdot k$. Differentiate directly to obtain $(dx/dt,dk/dt)=(\partial_k\mathcal H,-\partial_x\mathcal H)$. Compute
$$
 \epsilon=\gamma(|q|-v\cdot q),\qquad
 n=\left(q-\frac{\gamma(\epsilon+|q|)}{1+\gamma}v\right)/\epsilon .
$$
Take the total derivatives of these explicit functions along the Hamiltonian vector field, including explicit time dependence. The reference routine uses complex-step differentiation with step $10^{-24}$ and independently written scalar expressions, without the transport tetrad, connection, drift or finite differences. At $t=0.37$ use
$k=(0.45+0.4\cos z,-0.8+0.6\sin(x-y),1.2+0.9\sin(y+z))$.
On $N^3$ cells use $\Delta t=0.017/N$. The reference is compared to $\epsilon B'/W$ and $C'\times n/W$ before angular jump diffusion. RMS for direction uses the Euclidean norm. The transport space velocity agrees within $3\,10^{-15}$ in components. The last column is the largest coefficient bound of the uncorrected residual in (5). After correction it is below $10^{-15}$.

| $N$ | Energy derivative RMS | Direction derivative RMS | Uncorrected residual |
|---:|---:|---:|---:|
|4|0.10667|0.02672|0.21919|
|8|0.03071|0.00788|0.08728|
|16|0.00760|0.00199|0.02284|
|32|0.00191|0.00050|0.00584|

### 8.2. Realizability and balance

On the same moving background, use $7\times6\times5$ spatial cells and nine energy bins with faces at zero and nine geometric points from $0.25$ to $3$. Take $\Delta t=0.00165$ and $h=0.18$ for 20 steps starting from $t=0.27$. Use random oblique caps including area fractions $0,1,0.999$ at respectively the first three indices in each block of seven. Check the reconstructed four moments after every step. The largest CFL ratio of (9) was 0.453 rounded up. The largest absolute reconstruction residual was below $7\,10^{-16}$. The maximum relative number discrepancy after subtracting the signed energy boundary budget was below $2\,10^{-16}$.

The separate empty and filled runs gave maximum component errors $0$ and $4.45\,10^{-16}$ or less. Evolving complementary data separately and summing their results recovered the filled state within $9\,10^{-16}$. A pure scattering check preserved the density bit for bit. A separate combined collision update reconstructed successfully and an excessive rate triggered the CFL guard. Random tests of 10,000 cap profiles per category included $|v|\le0.999$, area fractions below $10^{-20}$ and vacancy fractions below $0.001$. The largest component error for the thinnest caps divided by their area fraction was below $2.8\,10^{-13}$. At rest the rounded input $m=j_z=10^{-20}$ returned a longitudinal third moment of the same magnitude. In exact arithmetic the saturated cap has $j_z=m(1-m)$.

### 8.3. End-to-end convergence with a moving fluid

Take a conformally flat metric $a^2(-dt^2+dx^2+dy^2+dz^2)$ with
$$
 \log a=0.12\sin(x+y-1.3t)+0.08\cos(z+x+0.7t),\qquad
 v=(0.24\sin(y+2t),0.20\cos(z-t),0.18\sin(x+2y+t)).
$$
The coordinate vector $\partial_t$ is conformal Killing. Hence the covariant $p_t$ is constant on null geodesics since its derivative is proportional to the null norm. Use the exact solution $f=0.5-0.12p_t$ on the bounded energy region. It is affine in $n$ at each comoving energy and lies between zero and one on the test cells and ghost values. In a bin the exact number-weighted occupation uses $\bar\epsilon=3\Delta(\epsilon^4)/(4\Delta(\epsilon^3))$. This provides exact initial and exterior data and tests the full transport step, including the jump term, with no closure error on the analytical solution.

Take $N^3$ spatial cells, $N$ uniform bins on $[0,1.8]$ and one further exact bin at the upper boundary. Evolve $N$ steps from $t=0.25$ to $0.31$ with $h=1/N$. The maximum CFL ratio was below $0.473$. The table gives mean absolute errors in the four components of $U/W_0$, averaged over space and weighted by $w_\epsilon$ in energy.

| $N$ | Density | Flux 1 | Flux 2 | Flux 3 |
|---:|---:|---:|---:|---:|
|4|0.003801|0.000287|0.000228|0.000740|
|8|0.002075|0.000166|0.000134|0.000617|
|12|0.001410|0.000116|0.000090|0.000461|
|16|0.001066|0.000089|0.000067|0.000361|

## 9. Closure error at finite optical depth

The [uniform-sphere comparison](sphere.py) uses a static unit ball with constant source function $(1+\exp(\epsilon_s/T-3))^{-1}$ and absorption coefficient $\kappa$ in the source frame. For no incident radiation the emergent occupation at radius $r$ on a ray of radial cosine $\mu$ is the source function times $1-\exp(-\kappa L)$. For $r<1$, $L=r\mu+\sqrt{1-r^2(1-\mu^2)}$. For $r\ge1$ use twice the square root in the cone $\mu\ge\sqrt{1-r^{-2}}$ and zero elsewhere. This follows by integrating the constant-coefficient transfer equation along a straight line.

Use all combinations of $r=0,0.5,0.95,1,1.05,2,5$, $\kappa=0.2,3,20$, and comoving $\epsilon/T=0.05,2,8$. At each point observe from the rest frame or one of the frames with velocity $(0,0,-0.8)$ or $(0.7,0,0.4)$ relative to the source, taking axis 3 radial. For source directions $n_s$ put $D=1/[\gamma(1-v\cdot n_s)]$. Aberrate to $n=D n_s-\gamma(1+D)v/(1+\gamma)$, use $\epsilon_s=D\epsilon$ and integrate with $d\Omega=D^2 d\Omega_s$. The spherical Jacobian follows by differentiation along the boost axis. This computes the reference moments and the four weighted inputs. Quadrature is confined to the reference data. Use 160 Gauss points in the polar parameter, with a quadratic change of variable from the limb when $r\ge1$, and 160 equispaced azimuths. Repeating with 96 each changes all rank-zero through rank-three tensors by less than $2\,10^{-13}$ times the reference density in Frobenius norm.

Here are the [results for all 189 inputs](sphere.log), reporting the Frobenius error in rank two and three divided by the reference unweighted density. Mean and maximum are taken over the indicated cases. Each input gives the same four evolved moments under the three choices of $\lambda$.

| $\lambda$ | Cases | Rank 2 mean | Rank 3 mean | Rank 2 max | Rank 3 max |
|---:|---|---:|---:|---:|---:|
|0|All|0.07675|0.09026|0.43495|0.50906|
|0.5|All|0.05587|0.05995|0.34009|0.27396|
|1|All|0.02805|0.02602|0.34242|0.27613|
|1|Rest|0.00913|0.00872|0.10206|0.07427|
|1|Radial boost|0.02402|0.02222|0.34242|0.27613|
|1|Oblique boost|0.05100|0.04713|0.21008|0.14634|

For both nonzero parameters the largest errors occur at $r=0.95$ with the radial boost, $\kappa=0.2$ and $\epsilon/T=0.05$. These sizable errors show the limitations even in a single-source problem. For $\lambda=1$ the mean relative errors in *unweighted* density and flux were 0.01067 and 0.01595, although the weighted Eulerian data were recovered within $2.3\,10^{-16}$ in absolute components. These quantities differ in a moving frame. The reference [run](sphere.log) also checked 12,000 uniform cones at rest with random axes, openings and brightnesses. For $\lambda=1$ both tensor errors divided by the unweighted density were below $1.4\,10^{-15}$, as expected from §7.2.

## 10. A collision step without a collision CFL

Here is a second option for precisely the nonnegative, frozen emission, absorption and isotropic elastic scattering coefficients of §6. It is first-order, positive at **arbitrary** rates, conserves number in pure scattering and has the correct homogeneous stiff equilibria. It needs neither iteration nor extra tensors beyond the reconstructed zeroth and first moments. The separate streaming CFL (9) remains in force.

In this section let $p=1+v\cdot n$, $w=1-|v|$ and $W=W_0p$ be the new time coefficient. Write $e$ for emissivity and $b=e+\kappa$, $r=b+\sigma$, $\alpha=\Delta t H/W_0$, $a=\alpha b$, $u=\alpha r$. If $r=0$ do nothing. Otherwise define
$$
 q=\frac{u}{1+u},\quad k=\frac{u}{w+u},\quad
 G=1-k+kp,\quad J_g=\langle G f^*\rangle,\quad
 L=\frac{\sigma}{r(1+a)},\quad
 T=(1-L)f_{\rm eq}+LJ_g ,
$$
where $f_{\rm eq}=e/b$ for $b>0$, and its arbitrary value at $b=0$ has zero coefficient. Since $\langle G\rangle=1$, the target $T$ lies in $[0,1]$. Use the formal angular update
$$
         p f^+ = (p-qG)f^*+qG T.                                         \tag{10}
$$
It respects both bounds since $G\ge0$ and
$$
 (1+u)(w+u)(p-qG)=p w+u[p(1+w)-w]\ge0.
$$
With $U^*/W_0=(m,j)$, $J=\langle f^*\rangle$, $F=\langle n f^*\rangle$, one has $J_g=(1-k)J+km$. The entire implementation of (10) following this reconstruction is
$$
 \begin{aligned}
 m^+ &=m+\frac{a}{1+a}(f_{\rm eq}-J_g),\\
 j^+ &=(1-q)j+q(1-k)(j-F)+q k T\,v/3,\qquad U^+=W_0(m^+,j^+).
 \end{aligned}                                                           \tag{11}
$$
Indeed $q(1-L)=a/(1+a)$. In particular number is preserved exactly under elastic scattering. The admissibility proof is again independent of how the new witness is replaced at the next step. For small $\Delta t$, $G=1+O(\Delta t)$ and $rT=e+\sigma J+O(\Delta t)$ at fixed rates and geometry. Equation (10) therefore agrees with §6 through first order. For $v=0$, (11) is exactly backward Euler for the homogeneous collision equation, with $J^+=(J+\alpha e)/(1+a)$ and $F^+=F/(1+u)$.

If $u\to\infty$ at fixed subluminal boost, then $q,k\to1$, $G\to p$, $J_g-m\to0$ and the witness becomes isotropic. If $a$ remains fixed, its limiting value is $(m+\alpha e)/(1+a)$ for fixed emission and absorption. For pure scattering it is $m$. If $a\to\infty$ the result approaches $f_{\rm eq}$. Thus collision subcycling is unnecessary for these limits. This is a local collision statement. It does not claim an asymptotic-preserving discretization of the spatial diffusion limit.

The collision witness also dissipates convex relative entropies. For any convex $\Phi\ge0$ with $\Phi(f_{\rm eq})=0$, Jensen applied to (10), to $T$, and to $J_g$ yields
$$
 \langle p\Phi(f^+)\rangle
 \le\langle p\Phi(f^*)\rangle-\frac{a}{1+a}\langle G\Phi(f^*)\rangle .
$$
In pure scattering this holds for every convex $\Phi$ without a normalization. These statements pertain to (10) before reclosure.

The [collision run](collision.log) from [collision.py](collision.py) covers 226,800 moving-cell cases, with rate multipliers from $10^{-12}/\Delta t$ to $10^{16}/\Delta t$. The maximum four-component reconstruction error was below $9\,10^{-16}$. The pure scattering tests retained the floating-point number component exactly. At rate scale $10^{14}/\Delta t$ the three stiff limits above agreed within $1.4\,10^{-14}$ in normalized components. At rest the independent backward Euler formula matched within $2.3\,10^{-16}$. Differences from the explicit step at four decreasing rate scales are also logged.

## 11. Independent arithmetic and ray checks

[exact_cases.py](exact_cases.py) generates all 40 unweighted entries by rational arithmetic. It uses axial integrals $(1-(1-2h)^{k+1})/(2(k+1))$, $k=0,1,2,3$, and the transverse traces to form the tensors. The axes, boosts, input moments and reference answers are exact rationals. Each actual binary64 output is converted to its exact fraction before the comparison. This includes input rounding in the error. For axis $(2,3,6)/7$ and boost $(-19/25,7/25,-1/2)$ the [results](exact_cases.log) give the following bounds.

| Area fraction | Maximum over all components divided by $\min(h,1-h)$ |
|---:|---:|
| $10^{-20}$ | $1.56\,10^{-15}$ |
| $13/100$ | $2.90\,10^{-16}$ |
| $4/5$ | $3.83\,10^{-16}$ |
| $1-10^{-9}$ | $8.28\,10^{-8}$ |

The last value illustrates the relative loss after subtracting near-full data. Three further profiles mix a hemisphere with $(1+e\cdot n)/2$ using boost $(3/4,-1/2,0)$ perpendicular to the axis. Their weighted mass is $1/2$ and their weighted fluxes lie on the ray from $v/6$ along $e$. Thus the two endpoints are precisely the cap and limiting affine profile from §2. The maximum component error divided by the area fraction was below $2.3\,10^{-16}$. The final test uses a cone of area fraction $1/17$ diluted to brightness $10^{-15}$ at rest and $\lambda=1$. The component error divided by its mass was below $1.3\,10^{-16}$. These checks concern the specific inputs and implementation, separate from the general invariant-domain proof.

[packet_check.py](packet_check.py) independently pushes positive contributions from $3\times4\times3\times4$ cells on the moving geometry of §8.1. Starting from caps of varying orientations and areas including zero and one, form two Gauss axial samples on each cap and four equidistant azimuths per axial node. For these tests, each integrand on a source cap has degree at most three since it is a quadratic coefficient times a linear test evaluated on a rotation or the identity. The four azimuths remove all nonconstant harmonics through degree three. The surviving axial polynomial is integrated exactly by the two Gauss nodes. Explicitly move scalar contributions to adjacent cells, energy bins and six rotated directions, including remaining diagonal mass and the exterior contribution. This verifies (8) independently of its tensor contraction and avoids testing an ill-resolved cap. At $h=0.07,0.5,1$ the [maximum discrepancy](packet.log) from the solver is below $9\,10^{-16}$, the direct identity (6) summed over axes is accurate to $8\,10^{-15}$, and the smallest retained diagonal coefficient exceeds $0.145$. These rays appear only in this verification.

The checks above require Python and NumPy. Run in this directory with a single BLAS thread.

~~~sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python verify.py
python exact_cases.py
python packet_check.py
python sphere.py
python collision.py
~~~

## 12. Test on a published supernova angular distribution

The data are from [Tamborra et al. (2017)](https://arxiv.org/abs/1702.00060) and the [Garching Core-Collapse Supernova Archive](https://wwwmpa.mpa-garching.mpg.de/ccsnarchive/data/Tamborra2017/). I use the electron neutrino angular table for the $25\,M_\odot$ progenitor at 352 ms after bounce, its 372 radial centers, velocity profile and energy boundaries. This is a test on one snapshot with a **single broad number-weighted group**. The archive distinguishes these public energy-integrated angular data from full spectral intensities. The comparison measures errors in the remaining angular moments for these inputs. It cannot establish spectral accuracy, accuracy of time evolution through the explosion, or accuracy on other stars.

By the [archive instructions, §§I.A–B and Eq. (6)](https://wwwmpa.mpa-garching.mpg.de/ccsnarchive/data/Tamborra2017/data/readme.pdf), the sixth angular column is the fluid-frame number density per unit radial cosine $\mu$ in $\mathrm{cm}^{-3}$. For one helicity the phase space density is $d^3p/(2\pi\hbar)^3$. After azimuthal integration form
$$
 f_B(\mu)=\frac{4\pi^2(\hbar c)^3}{\int_0^{380}\epsilon^2\,d\epsilon}
              \frac{dn}{d\mu},\qquad
 (J,F,K,L)=\frac12\int_{-1}^1(1,\mu,\mu^2,\mu^3) f_B(\mu)\,d\mu .
$$
Energies are in MeV and $\hbar c=1.973269804\,10^{-11}$ MeV cm in this test. On the 290,932 rows where both are positive, column three agrees with $4\pi r^2 c$ times column six to a maximum relative difference below $0.00094$. The final row at every radius has zero column three despite a positive column six. We consistently use column six. The largest $f_B$ is below 0.063. The 21 spectral cells are collapsed into the one group before closure.

At each radius take the 784 printed angle entries, average coincident values of $\mu$, interpolate the densities linearly in $\mu$, and extend them constantly to the endpoints if necessary. Use three Gauss points per subinterval for these **reference** moments, exact through the required fourth polynomial degree. The archive warns about degenerate angular bins and the printed cosines also coincide near the beam. There is a significant limitation in the far field. Substituting the minimum or maximum of each group of coincident samples can change $J$ by as much as 1.423 times the average-merge reference $J$ across the complete table. In the $20$–$300$ km band the largest such change is below $0.013J$. We report this band separately. This sensitivity check addresses the merge rule alone, without recovering the unrounded grid.


Use the tabulated radial material velocity divided by $c$ as a local boost $v$ and take as inputs the four evolved moments normalized by $W_0$,
$$
          U/W_0=(J+vF,\,0,\,0,\,F+vK).
$$
The [comparison code](stellar.py) sends only these inputs and the boost to the closure. It recovers the specified weighted moments to within $9\,10^{-16}J$ in components, including both alternative merge rules. For each reconstructed radial component below the error is its absolute discrepancy divided by $J$ in that cell. Means give each radial center equal weight. Maxima for both components lie in the indicated band for all three parameters.

| $\lambda$ | Mean $K$ all 372 | Mean $L$ all 372 | Mean $K$ band 222 | Mean $L$ band 222 | Max $K$ | Max $L$ |
|---:|---:|---:|---:|---:|---:|---:|
|0|0.01695|0.02829|0.02814|0.04708|0.12046|0.18889|
|0.5|0.00743|0.00689|0.01146|0.01059|0.07343|0.05848|
|1|0.02017|0.01522|0.03207|0.02329|0.17274|0.13847|

For $\lambda=0.5$ the largest discrepancies in $K$ and $L$ respectively occur at $51.008$ and $54.008$ km. The alternate merges give mean discrepancies in the band within $7\,10^{-6}$ of the average-merge means for this parameter. At $40.087$ km the reference $F/J=0.69006$, $K/J=0.58244$, $L/J=0.46907$, and the two signed discrepancies are $0.02191J$ and $0.02616J$. The parameter with the smallest mean errors among these three choices differs between this test and §9. No parameter was fitted to the snapshot.

To reproduce the [recorded run](stellar.log), obtain the four source files from the archive. [Input digests](download.log) and [a repeat](stellar_recheck.log) are provided. No simulation or calibration data are required for the other tests.

~~~sh
base=https://wwwmpa.mpa-garching.mpg.de/ccsnarchive/data/Tamborra2017/data/25Msun/352ms
mkdir -p snapshots
for name in velocity radial_grid_centers energy_bin_boundaries angular_quantities_nue
do
    file="$name"_352ms_25Msun.dat
    curl --fail --location --output "snapshots/$file" "$base/$file"
done
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python stellar.py
~~~

