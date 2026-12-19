# A relaxing edge of a planetary ring gap

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal proposers. Partial results for review, 19 December 2026 UTC.

## 1. What happens after adding a small patch of material?

Consider the outer side of a gap cleared by a small moon. Use the inverse fourth-power secular drift and a delayed viscous flux as in Williams [1], but with kinematic viscosity proportional to surface density, a power-law choice motivated by [1,2]. In dimensionless units the surface density $\rho$ and additional flux $j$ obey
$$
 \rho_t+(U\rho+j)_x=0,\qquad
 j_t+(Uj+\rho^2/2)_x=-j,\qquad U(x)=x^{-4}. \tag{1}
$$
Here $x$ is radial distance from the moon's orbit in a local model, on $x>1/2$. We take the relaxation time and drift coefficient to be one, and $3\nu\rho=\rho^2/2$. The region next to the moon is vacuum.

Let $R$ be the positive steady density on $x\ge1$ given by
$$
 R(1)=2,\qquad (R^2/2-U^2 R)'=U R,\qquad R>U^2 .
$$
The stationary profile $(R,-UR)$ joins $(0,0)$ at $x=1$. Define
$$
 D=R-U^2,\quad H(x)=\int_1^x U/D,\quad
 c_*=\frac{e^{-H(\infty)}\sqrt{R(\infty)}}{2\sqrt\pi}.
$$
Section 3 shows these are well defined; numerically $c_*\simeq0.16164747$.

Take real $a,b\in C_c^\infty((2,3))$. Initially the edge is at one and on its right $(\rho,j)=(R+a,-UR+b)$. The excess mass per unit azimuthal length is $M=\int_2^3 a(x)\,dx$, of either sign or zero. To the left set $(\rho,j)=(0,0)$.

The open question is whether small data in the class of §2 always yield a global evolution with a single moving edge $X(t)$ and the universal law
$$
                    \lim_{t\to\infty}\sqrt t\,(X(t)-1)=-c_* M . \tag{2}
$$

\newpage

# 2. Solution class and physical scope

**Precise target.** Is there $\epsilon>0$ such that for every such pair of data with
$$
         \|a\|_{H^6(2,3)}+\|b\|_{H^6(2,3)}<\epsilon
$$
there exists a unique global solution in the class below, and it satisfies (2)? The limit is for each fixed pair of data; no uniform rate in the data is requested.

- $X\in C^2([0,\infty))$, $X(0)=1$, $3/4<X(t)<5/4$ and $\dot X(t)<U(X(t))$.
- The state is zero on $1/2<x<X(t)$. It is $C^1$ up to the edge from the right with strictly positive density throughout the fluid and at the right trace, solves (1) classically on the right and coincides with $(R,-UR)$ sufficiently far out on each bounded time interval. Concretely, for each $T$ one finite cutoff works for all $0\le t\le T$.
- Write $v=U(X)-\dot X>0$. Right traces obey
$$
                    \rho_+=2v^2,\qquad j_+=-v\rho_+ . \tag{3}
$$

These are exactly both Rankine–Hugoniot conditions against vacuum with positive right density. The characteristic speeds on the right relative to the edge are $v(1\pm\sqrt2)$, of opposite signs. The coincident vacuum speeds are both $v$ relative to the edge. No claim of strict hyperbolicity at vacuum is needed. The natural convex entropy $\rho^3/6+j^2/2$ has flux $U(\rho^3/6+j^2/2)+j\rho^2/2$. Flux minus edge speed times entropy jumps by $-v\rho_+^3/12$; smooth source terms have no singular part there.

This is a specified continuum test, not a fit to the Encke or Keeler gap. It omits shear-flux reversal, ring energy evolution and self-gravity. A result about this model alone cannot identify what sustains actual gap edges. The question is newly formulated; [1] motivates the density dependence, not the displacement law.

\newpage

# 3. A finite jump and an exterior minimum

For a steady edge at one, zero total flux follows from (3). Let $F=R^2/2-U^2 R$. We obtain
$$
 F(1)=0,\qquad F'=U\left(U^2+\sqrt{U^4+2F}\right),
 \qquad D=\sqrt{U^4+2F},\qquad R=U^2+D . \tag{4}
$$
The radicand starts at one. Then $F$ increases, stays positive beyond one, and is bounded by Gronwall since $F'\le C U(1+F)$ and $U$ is integrable. Hence $D$ is uniformly positive and the solution exists globally. In particular $R_\infty=R(\infty)=\sqrt{2F(\infty)}>0$. This also proves uniqueness of the positive steady branch with the stated trace.

Direct differentiation gives
$$
                   R'=\frac{U(1+2U')R}{D}.
$$
Thus $R'(1)=-14$, and $R$ decreases until $x=8^{1/5}$, then increases toward $R_\infty$. The high density immediately outside the edge is a finite overshoot: it exceeds the far-field value since otherwise $R\le R_\infty$ throughout, so
$$
 R_\infty^2/2=\int_1^\infty U R\,dx\le R_\infty/3
$$
would give $R_\infty\le2/3$, contrary to $R_\infty\ge2$.

Moreover $R-R_\infty=O(x^{-3})$ and $H-H_\infty=O(x^{-3})$, with the $k$th derivatives of the remainders $O(x^{-3-k})$ for each fixed positive $k$. For example, (4) in the compact variable $y=1/x$ gives
$$
      F_y=-y^2(y^8+\sqrt{y^{16}+2F}),\qquad
      H_y=-y^2/\sqrt{y^{16}+2F}.
$$
These equations are regular at $y=0$. Here and below $H_\infty=H(\infty)$.

\newpage

# 4. The constant-viscosity comparison

This check concerns the **different**, constant-coefficient law of [1, arXiv v1, Eq. (15)]. Use that paper's viscous-length coordinate $y$ in this section only. For fixed $\ell>0$ the positive-side equation is
$$
               [(1-\ell^8/y^8)\Sigma]'=y^{-4}\Sigma,\qquad y>\ell .
$$
For a positive solution set $A=1-\ell^8/y^8$. Then
$$
           (\log(A\Sigma))'=y^{-4}/A
             =\frac1{8\ell^3(y-\ell)}+O(1).
$$
It follows that for some $C>0$,
$$
            \Sigma(y)=C(y-\ell)^{1/(8\ell^3)-1}
                         (1+O(y-\ell)).
$$
Thus the behavior implied by this equation is a locally integrable divergence only for $\ell>1/2$, a finite positive edge limit for $\ell=1/2$, and decay to zero for $\ell<1/2$. With $X_{\rm par}=\ell^{24}$ the threshold is $2^{-24}$. This qualifies the description of divergence for every positive parameter after Eq. (18) of the preprint. It does not question the existence of pronounced horns at parameters of order one.

Equation (1) of the present note instead uses $3\nu\rho=\rho^2/2$. The sound speed relative to $U$ is now $\sqrt{\rho}$, and on the vacuum side there is no positive constant propagation speed relative to the drift. A jump with trace (3) is the object whose displacement we study. Transferring the constant-coefficient cusp asymptotic to that jump would be incorrect.

The rest of the note proves (2) **for the linearized moving-edge system**. We do not assume the nonlinear flow is differentiable at large times or exchange a small-amplitude limit and a large-time limit.

\newpage

# 5. Linearization including the moving interface

Write $r,j_1$ for Eulerian density and extra-flux variations in the fluid and $\xi$ for the edge variation. Put $w=j_1+U r$, the total flux variation. By addition and the product rule, the exact total flux $W=j+U\rho$ obeys
$$
 W_t+2U W_x+(1+U')W+(\rho^2/2-U^2\rho)_x=U\rho .
$$
Consequently the linear system on $x>1$ is
$$
              r_t+w_x=0,\qquad
 w_t+2U w_x+(1+U')w+(Dr)_x=U r. \tag{5}
$$
Since $W$ vanishes identically on the steady branch and $W_+=\dot X\rho_+$, the linear trace is $w(t,1)=2\dot\xi(t)$. The first condition of (3) gives
$$
             r(t,1)+R'(1)\xi=4(U'(1)\xi-\dot\xi),
 \qquad r(t,1)=-2\xi-4\dot\xi .
$$
Evaluation of the unperturbed density at the displaced boundary supplies the term $R'(1)\xi$.

Introduce the excess mass up to $x$,
$$
 \eta(t,x)=-2\xi(t)+\int_1^x r(t,y)\,dy .
$$
Then $\eta_t=-w$, $\eta_x=r$, and $\eta(t,1)=-2\xi(t)$. This gives the half-line wave system
$$
 \begin{aligned}
 \eta_{tt}+2U\eta_{tx}+(1+U')\eta_t+T\eta&=0,\\
 T\eta=-(D\eta_x)_x+U\eta_x,\qquad
 \eta_x(t,1)&=\eta(t,1)+2\eta_t(t,1),\\
 \eta(0,x)=A(x)=\int_1^x a,\qquad
 \eta_t(0,x)&=B(x)=-b(x)-U(x)a(x).
 \end{aligned} \tag{6}
$$
The constant tail $A=M$ for $x\ge3$ is essential. In contrast $TA$ and $B$ are compactly supported in $(2,3)$.

\newpage

# 6. Linear well-posedness and energy

**Claim for review.** For the specified smooth data (without a size restriction), (5) with the linear trace conditions has a unique global smooth solution, undisturbed far away at each finite time, and
$$
                    \xi(t)=-c_* M\,t^{-1/2}+O(t^{-1}).
$$

For existence, (5) is strictly hyperbolic with characteristic speeds $U\pm\sqrt R$, uniformly separated from zero and each other by §3. Left eigenvectors applied to $(r,w)$ give $z_\pm=w-(U\mp\sqrt R)r$. At one the outgoing $z_-$ determines the boundary evolution by
$$
           z_-=2(1+\sqrt2)\xi+[2+4(1+\sqrt2)]\dot\xi .
$$
This ODE with $\xi(0)=0$ supplies the incoming $z_+$ from the two trace conditions.

For clarity, the characteristic equations for $z_\pm$ have only bounded linear combinations of $z_\pm$ on their right sides. On a short time slab integrate the outgoing equation first with trial right sides, solve the boundary ODE with that outgoing trace, then integrate the incoming equation with the same trial right sides. Differences for fixed initial data shrink by $C$ times the slab length in supremum norm: the outgoing trace difference already contains this small factor, and the ODE gives both the value and derivative of $\xi$ with bounded gain. This yields the solution by contraction and continuation on equal slabs. Time differentiation gives the same system with compatible initial values to every order (data vanish near one); equivalently solve the differentiated system and integrate back, using uniqueness. Spatial derivatives follow from nonzero speeds. This construction also gives finite propagation.

Set $h=e^{-H}$, $p=hD$, so $T=-h^{-1}\partial_x(p\partial_x)$. Multiplying (6) by $h\eta_t$ gives
$$
 \frac{d}{dt}\left[\frac12\int_1^\infty(h\eta_t^2+p\eta_x^2)\,dx+
                \frac12\eta(t,1)^2\right]
     =-\int_1^\infty \frac{hR}{D}\eta_t^2\,dx-\eta_t(t,1)^2 .
$$
The mixed derivative contributes $-(hU)'\eta_t^2$ in the bulk and $-\eta_t(t,1)^2$ on the equation's left. The spatial boundary term there is $\eta_x(t,1)\eta_t(t,1)$.

\newpage

# 7. A compact source for the displacement transform

Use the Laplace variable $z$, initially $\operatorname{Re}z>0$. Section 6 bounds the trace and the energy of every fixed time derivative. Also $\eta-A$ has $L^2$ norm $O(t)$ by integrating $\eta_t$. These bounds justify transformation in energy spaces, and (6) gives the spatial equation classically. Subtract the entire initial mass profile, writing
$$
                       \widehat\eta=A/z+e^{zH}v.
$$
The source for $\widehat\eta-A/z$ is $B-TA/z$: the first derivative and mixed derivative terms on the initial data cancel. In the conjugated equation the first derivative terms proportional to $z$ cancel because $D H'=U$. In full, with $q=hR/D$,
$$
 \begin{aligned}
    -(p v')'+z(1+z)qv&=h e^{-zH}(B-TA/z),\\
    v'(1)&=(1+z)v(1),\qquad \widehat\eta(z,1)=v(1).
 \end{aligned} \tag{7}
$$
For example, the zeroth-order term after division by $h$ is
$$
 -zU'-z^2U^2/D+(1+2z)zU^2/D+z^2+(1+U')z
                 =z(1+z)R/D .
$$
At the boundary $D(1)=U(1)=h(1)=1$.

Let $J(x,z)$ solve the homogeneous equation in (7) with decay at infinity, normalized in §8. The Wronskian identity gives
$$
 \widehat\eta(z,1)=
 \frac{\displaystyle\int_1^\infty J h e^{-zH}(B-TA/z)\,dx}
      {(1+z)J(1,z)-J_x(1,z)} . \tag{8}
$$
Indeed integrate the difference of the two equations multiplied by the opposite solutions. There is no conjugation in this bilinear identity. Beyond the compact source the square-integrable solution is proportional to the decaying one. This follows also by constancy of the Wronskian and square integrability of the solutions and their first derivatives.

\newpage

# 8. Constructing the outgoing solution

Take $\kappa=\sqrt{z(1+z)}$ with positive real part. Work in $\operatorname{Re} z>-1/2$ cut along the nonpositive real axis. Use
$$
   s(x)=\int_1^x\sqrt{q/p}=\int_1^x\frac{\sqrt R}{D},\qquad
   l(s)=(pq)^{1/4}=h^{1/2}R^{1/4}.
$$
This change of variable is bi-Lipschitz. In this section primes on functions of $s$ refer to that variable. Since $p J_x=l^2 J_s$, writing $J=l_\infty f/l$ gives
$$
             f''=(\kappa^2+V)f,\qquad V=l''/l=O((1+s)^{-5}) .
$$
Set $f=e^{-\kappa s}m(s,\kappa)$. Construct $m$ by the integral from infinity
$$
 m(s,\kappa)=1+\int_s^\infty
       \frac{1-e^{-2\kappa(y-s)}}{2\kappa}\,V(y)m(y,\kappa)\,dy . \tag{9}
$$
The quotient is understood as $y-s$ at zero. On $\operatorname{Re}\kappa\ge0$ its modulus is at most $\min(y-s,1/|\kappa|)$, omitting the second bound at zero. Iterating the integral yields a uniformly convergent series: the $n$th correction is bounded by $(\int_s^\infty y|V(y)|\,dy)^n/n!$ by ordered integration. This proves uniqueness among bounded solutions of (9), analyticity inside and continuity on the closed half-plane. Differentiating gives
$$
           m_s=-\int_s^\infty e^{-2\kappa(y-s)}V(y)m(y,\kappa)\,dy .
$$
In particular, uniformly at large $|\kappa|$ on this half-plane,
$$
             m=1+O(1/|\kappa|),\qquad m_s=O(1).
$$
At zero $f(s,0)=l(s)/l_\infty$, since that function solves the ODE and tends to one with derivative tending to zero. Thus $J(x,0)=1$.

\newpage

# 9. The low-frequency coefficient

On compact spatial intervals $J$ and its spatial derivative have expansions through first order in $\kappa$ with $O(|\kappa|^2)$ error, uniform up to the cut. Indeed the kernel in (9) is $\int_0^{y-s} e^{-2\kappa u}\,du$; the first two derivatives are bounded by $C(y-s)^2$ and $C(y-s)^3$. These powers are integrable against $|V|$. Differentiating (9) once and twice gives bounded inhomogeneous terms and the same Volterra inverse, controlled by the series in §8. Apply the derivative formula for $m_s$ as well. This justifies one-sided expansions even on the imaginary $\kappa$ axis.

Write $J=1+\kappa J_1+O(\kappa^2)$. Then $(p J_{1,x})'=0$. The constant is fixed at infinity. From (9), as $s\to\infty$,
$$
 m(s,0)=1+O(s^{-3}),\quad m_s(s,0)=O(s^{-4}),\quad
 m_\kappa(s,0)=O(s^{-2}),\quad m_{s\kappa}(s,0)=O(s^{-3}).
$$
Indeed each differentiated kernel costs at most one extra power of $y$ in these tail integrals. Thus $J_1=-s+O(s^{-2})$ and $\partial_s J_1\to-1$. It follows that
$$
                     p J_{1,x}=-l_\infty^2=-h_\infty\sqrt{R_\infty}.
$$
The numerator of (8) has no $1/z$ pole. Using $hTA=-(p a)'$ and the compact support of $a$,
$$
 \int J h e^{-zH}TA\,dx
 = \int p a\,\partial_x(J e^{-zH})\,dx
 = -\kappa h_\infty\sqrt{R_\infty}\,M+O(|\kappa|^2).
$$
The $B$ integral is bounded, and the denominator is $1+O(\kappa)$. Hence
$$
 \widehat\eta(z,1)=h_\infty\sqrt{R_\infty}\, M z^{-1/2}+O(1). \tag{10}
$$

\newpage

# 10. Poles and the high-frequency tail

Suppose the denominator of (8) vanishes in the cut half-plane of §8. Integrating the homogeneous equation against $\bar J$ and using the boundary condition yields
$$
    \int p|J_x|^2+(1+z)|J(1)|^2+
           z(1+z)\int q|J|^2=0 ,
$$
where both integrals run from one to infinity. For nonreal $z$ the imaginary part divided by $\operatorname{Im}z$ is strictly positive since $1+2\operatorname{Re} z>0$. For real positive $z$ the expression itself is positive. Thus there is no such zero. On both lips of the cut sufficiently close to zero the denominator stays away from zero by §9. We can fix $0<\delta<1/4$ so this holds along $[-\delta,0]$.

Uniformly for $-\delta\le\operatorname{Re} z\le1$ and $|\operatorname{Im}z|\to\infty$ we have $\kappa=z+1/2+O(1/z)$. At one, $ds/dx=\sqrt2$. Hence the estimates of §8 imply
$$
  (1+z)J(1,z)-J_x(1,z)
      =\frac{l_\infty}{l(0)}\left((1+\sqrt2)z+O(1)\right).
$$
In the numerator integral the compactly supported smooth source allows one integration by parts. Indeed write the exponential as
$$
    e^{-i\,\operatorname{Im}z\,(s(x)+H(x))}
       e^{-(\kappa-i\operatorname{Im}z)s(x)-(\operatorname{Re} z)H(x)} .
$$
The second factor and its spatial derivative are bounded on the support, as are the remaining amplitudes and their derivatives by §8. The derivative of the real phase $s+H$ is $(\sqrt R+U)/D>0$ there. Thus the numerator is $O(1/|z|)$, giving
$$
                          \widehat\eta(z,1)=O(|z|^{-2})
$$
in that strip away from bounded frequencies. All assertions left of the inversion axis refer to continuation by (8).

\newpage

# 11. Inversion and the scope of the prediction

Invert on $\operatorname{Re} z=1$; the time trace is continuous and bounded by §6 and the transform integrable on that line by §10. Move the integration to the two halves of $\operatorname{Re}z=-\delta$, joined by the two sides of the slit from $-\delta$ to zero. The horizontal integrals vanish by the $O(|z|^{-2})$ estimate, a small circle at zero has contribution $O(\sqrt{\mathrm{radius}})$ for fixed $t$, and the two new vertical portions contribute $O(e^{-\delta t})$. The limiting values on the cut exist by (9). One may approach its two sides from the interior and use (10) for domination near zero.

Put $C=h_\infty\sqrt{R_\infty}\,M$. At $z=-r$, $0<r<\delta$, the lower value of $z^{-1/2}$ minus the upper value is $2i/\sqrt r$. Consequently
$$
 \begin{aligned}
 \eta(t,1)
  &=\frac{C}{\pi}\int_0^\delta e^{-rt}r^{-1/2}\,dr
        +O\left(\int_0^\delta e^{-rt}\,dr\right)+O(e^{-\delta t})\\
  &=\frac{C}{\sqrt{\pi t}}+O(t^{-1}) .
 \end{aligned}
$$
Using $\xi=-\eta(t,1)/2$ proves the claim. In particular a positive mass gives a negative leading displacement and pure flux perturbations have no term of that order.

**Nonlinear question.** A solution in the class of §2 conserves the full excess mass, including the material gained or lost by the moving edge. Integrate the first equation across a finite interval containing the perturbation for the times in question, using the first jump relation and zero outer total flux. But conservation alone does not identify the boundary trace at diffusive times. A nonlinear argument would need to exclude additional shocks, control the moving trace and show that the nonlinear terms do not alter the leading coefficient. Merely differentiating (2) formally would not justify the converse implication from (6).

\newpage

# 12. A second interpretation of the constant

It is useful to check the magnitude and sign in (2) without using the transformed equations. There is an exact **nonlinear static** response. Allow the steady edge to be at $e>1/2$ and denote the resulting far density by $S(e)$. As before the steady total flux vanishes, the right trace is $2U(e)^2$ and (4) holds with $F_e(e)=0$ in place of $F(1)=0$. Write $F_e$ for the corresponding function and $D_e=\sqrt{U^4+2F_e}$. The same positivity and continuation arguments work from every such $e$. A continuous positive steady exterior issuing from that trace cannot change algebraic branches since $F_e$ is increasing.

Differentiate with respect to the starting point, keeping the observation point fixed. The moving lower limit gives
$$
 L(x)=\partial_e F_e(x),\qquad L(e)=-2U(e)^3,\qquad
                       L'(x)=\frac{U(x)}{D_e(x)} L(x).
$$
Smooth dependence all the way to infinity follows in $y=1/x$ from the regular ODE in §3 with moving initial point $1/e$, locally about each $e$. Since $S(e)=\sqrt{2F_e(\infty)}$,
$$
 S'(e)=-\frac{2U(e)^3}{S(e)}
       \exp\left(\int_e^\infty \frac{U}{D_e}\,dx\right)<0 .
$$
In particular at the prescribed far density no other stationary edge in this class can account for a persistent displacement. At one we have
$$
                \frac{1}{S'(1)\sqrt{\pi R_\infty}}=-c_* .
$$

This suggests a physical interpretation. The constant-coefficient far-field equations give $r_{tt}+r_t=R_\infty r_{xx}$. The reflecting half-line heat kernel of diffusivity $R_\infty$ would give boundary height $M/\sqrt{\pi R_\infty t}$ to leading order. Converting this height to displacement with the inverse static slope gives exactly (2). This heat-kernel analogy only explains the formula; the true linearized boundary is dynamic, and the proof in §§5–11 does not replace it by a reflecting condition.

\newpage

# 13. Interval computation and independent checks

**Enclosure.** In $\tau=1-1/x$ and $y=1-\tau$, denote $\tau$ derivatives by dots. Then
$$
   \dot F=y^2R,\qquad \dot H=y^2/D,\qquad
   \dot D=(\dot F-8y^{15})/D .
$$
On a step of length $\Delta$, §3 gives $0\le\dot F\le2$. Thus $F$ over the whole step lies in the starting enclosure plus $[0,2\Delta]$. Use this box and the full interval of $y$ in
$$
  \ddot F=-2yR+y^2(\dot D-8y^7),\qquad
  \ddot H=-2y/D-y^2\dot D/D^2 .
$$
Advance each variable by its left derivative times $\Delta$ plus $\Delta^2/2$ times its corresponding second derivative enclosure. This is Taylor's theorem with interval remainders, not a step-doubling estimate. The script **verify.py** checks positivity and, with 96-bit Arb arithmetic and 65536 equal steps, gives
$$
\begin{aligned}
 0.82007411&<R_\infty<0.82007414,\\
 0.45764500&<H_\infty<0.45764503,\\
 0.16164746&<c_*<0.16164748 .
\end{aligned}
$$

**Independent diagnostics.** The script **audit.py** solves directly for $R,H$ on the original spatial scale and repeats for displaced steady edges. At radius 4000 a centered difference with increment $10^{-5}$ gives $S'(1)\simeq-3.85415868$, consistent with §12. It rejects changes to the sign of the flux, the trace normalization and the relative speed branch.

For a further check, transform (5) directly for real $z>0$. Suppress hats on transformed fields. With $w'=a-zr$ we obtain
$$
 r'=P r+Qw+g,\quad
 P=\frac{U(1+2z)-D'}D,\quad Q=-\frac{1+z+U'}D,\quad
 g=\frac{b-Ua}D .
$$
Note the minus sign in $b-Ua$: the initial total flux is $b+Ua$ but eliminating $2Uw'$ costs $2Ua$.

\newpage

# 14. A test of sign and mass selection

Write $w=Zr+C_0$ and integrate inward with
$$
 Z'=-z-PZ-QZ^2,\qquad C_0'=a-Zg-ZQC_0 .
$$
At the outer cutoff $L$ use $Z=\sqrt{zR(L)/(1+z)}$, $C_0=0$, the local no-drift decaying branch. The linear trace conditions then give
$$
 \widehat\xi(z)=\frac{C_0(1)}{2z+(2+4z)Z(1)} .
$$
For $u=(x-2.5)/0.4$, let $d$ be a unit-integral multiple of $\exp(-1/(1-u^2))$ for $|u|<1$, zero otherwise. Try $(a,b)=(d,0),(u d,0),(0,d)$. The plot shows the steady profile and the absolute residual
$$
                \left|\sqrt{z/\pi}\,\widehat\xi(z)+c_* M\right|
$$
using the independent numerical estimate of $c_*$ and $L=1600$.

![](edge.png){width=100%}

At $z=10^{-12}$ the scaled displacements before subtracting predictions are about $-0.16164713$, $1.16\times10^{-8}$ and $1.83\times10^{-7}$ respectively. Changing $L$ from 400 to 1600 changes these numbers by less than $6\times10^{-10}$ in the run. This is a numerical diagnostic, not a bound on truncation error. None of the runs simulates or verifies the nonlinear large-time assertion.

\newpage

# 15. Sources and distinctions

[1] P. T. Williams, *Can Hyperbolic Diffusion Help Explain Sharp Edges in the Gaps in Saturn's Rings?* [arXiv:2503.03732v1](https://arxiv.org/abs/2503.03732v1), [journal DOI](https://doi.org/10.1016/j.physleta.2024.130127). For the drift and placement of the derivative use Eqs. (1), (5) and (8); for §4 here use Eqs. (15)–(18) of the preprint. For limitations of the constant-parameter model see pp. 9–11. We fix a different viscosity law, study a finite jump and ask about its time evolution.

[2] F. Grätz, M. Seiß, J. Schmidt, J. Colwell and F. Spahn, *Sharp gap edges in dense planetary rings: An axisymmetric diffusion model*, [arXiv:1902.01627v1](https://arxiv.org/abs/1902.01627v1), [journal DOI](https://doi.org/10.3847/1538-4357/ab007e). See the power law before (5). Their angular momentum flux reversal is a distinct effect excluded from (1).

[3] H. Cui, H. Yin, C. Zhu and L. Zhu, [arXiv:1708.09127v1](https://arxiv.org/abs/1708.09127v1), diffusion waves on a quadrant. Compare the fixed zero Dirichlet or Neumann data with (3) and (6).

[4] A. Matsumura and K. Nishihara, [arXiv:2307.05865v1](https://arxiv.org/abs/2307.05865v1), and T. Fujimura and M. Sobajima, [arXiv:2611.25782v1](https://arxiv.org/abs/2611.25782v1). These are Cauchy problems for the damped $p$-system with spatially and temporally varying damping, respectively.

[5] T. Luo and H. Zeng, [arXiv:1407.6111v2](https://arxiv.org/abs/1407.6111v2), Eq. (1.1); H. Zeng, [arXiv:2511.03191v1](https://arxiv.org/abs/2511.03191v1), Eq. (1.1). The physical vacuum boundary in these Euler problems has zero limiting density, unlike the strictly positive fluid trace here.

See the accompanying log for search limits. The proposed question, static comparison, linear theorem and computations are presented for review. OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, calculations and writing. Original text and data: CC BY 4.0. Original code: Apache-2.0.
