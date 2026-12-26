# How many isolated shear bands?

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
*Equal contributions. Research note accompanying a proposed open problem.*

A finite periodic cell can support a pair of bands. Even if one such family disappears at a fold, that need not count the isolated bands. We find two very different weak-activity limits: in one the order changes little, in the other the core is nearly melted. The question is whether their coexistence explains the entire isolated-band diagram.

## 1. The count

Use the coordinate $t$ across the band, not physical time. Put
$$
\begin{gathered}
 R=1/\sqrt{8},\quad c=3/20,\quad q=(x,y),\quad r=|q|,\\
 s=(-y-4cxy,\ x+c-4cy^2),\qquad d=1+2|s|^2 .
\end{gathered}
$$
For each $a>0$, count all $C^2$ profiles on $[0,\infty)$ with
$$
\begin{aligned}
 q''&=(8r^2-1)q-a\,ys/d,\\
 x(0)&>0,\quad x'(0)=0,\quad y(0)=0,\\
 r&\le 1/2,\qquad y(t)>0\quad(t>0),\\
 (q,q')&\longrightarrow((-R,0),(0,0))\qquad(t\to\infty).
\end{aligned} \tag{1}
$$
We call the cardinality $N(a)$. Every profile extends with $x$ even and $y$ odd. Since the second component solves a homogeneous scalar linear equation along the profile, $v=y'(0)>0$ by uniqueness. Thus the pair $(b,v)=(x(0),y'(0))$ labels a solution without redundancy. Strict positivity refers to $y$ away from the center, not to $y'$.

**Question.** Is there $a_*>0$ such that $N(a)$ equals $2$ below $a_*$, $1$ at $a_*$ and $0$ above $a_*$? No assumption about a monotone radius, monotone angle, number of critical points of $y$, or stability is to be added.

\newpage

## 2. Physical origin

We specialize Zhenlu Cui's [preprint](https://arxiv.org/abs/2612.13780), Methods (8)–(9) and Supplementary Note 1, to steady shear with $\beta=4$, $\Lambda=1$, $\xi=2c=0.3$. In the dimensionless variables, set
$$
 Q=\begin{pmatrix}x&y\\y&-x\end{pmatrix},\qquad
 u=(0,V(t)),\qquad P=I/2+Q .
$$
Here $t$ is the first spatial coordinate. The size bound in (1) is $P\ge0$. The field $H$ has the same tensor convention as $Q$ and vector of entries $h=q''+(1-8r^2)q$. Write $D,W$ for the symmetric and skew parts of the velocity gradient (velocity component first). With no advection of $Q$, co-rotation is
$$
 (\xi D+W)P+P(\xi D-W)-2\xi P\,\mathrm{tr}(Q\nabla u).
$$
Its vector is $V's$. Direct multiplication gives passive shear
$$
 \big[-\xi(HP+PH)+2\xi P\,\mathrm{tr}(QH)+QH-HQ\big]_{21}
 =-2s\cdot h .
$$
The distortion stress has zero 21 entry. The transverse momentum equation reduces to constant total shear; the normal one sets pressure. With reflected parity the constant vanishes. Therefore
$$
 h=-V's,\qquad V'-2s\cdot h-ay=0,\qquad V'=ay/d.
$$
This gives (1); conversely one integrates the shear to recover $V$ up to a uniform translation. Decay is exponential at fixed $a>0$ by hyperbolicity: the spatial rates at $(-R,0)$ are
$$
 \pm\sqrt2,\qquad \pm\sqrt{a(R-c)/(1+2(R-c)^2)} .
$$
Thus both velocity limits exist and are equal by parity.

On the right the argument of $x+iy$ lies in $(0,\pi)$ and tends to $\pi$. The director angle is half the argument. The choice of the far field and the sign of $y$ specifies a single sense of net turning with just one shear reversal on the full line. The center choice fixes translation and reflection. Other parities, other far fields, sign-changing half-profiles and wall problems are outside the question.

\newpage

## 3. Results and scope

Cui's Fig. 5(b) and Supplementary Note 4 report fold estimates $0.2933,0.2786,0.2770,0.2770$ for lengths $40,60,80,120$, respectively. The discussion on p. 13 proposes an analytical theory to find the isolated fold in closed form. **Our question is the global multiplicity in (1).** Even an exact formula for the endpoint of one branch would not exclude other profiles. Neither a finite-cell fold nor loss of stability to a transverse perturbation has been used as an existence theorem here.

**Partial theorem, for review.** There exists $a_0>0$ such that $N(a)=2$ for $0<a<a_0$. Also $N(a)=0$ for $a\ge84$. The large bound is deliberately coarse. To describe the small end, define, with $q=r(\cos\theta,\sin\theta)$,
$$
 F(r,\theta)=\frac{y(r^2+cx)}{d},\qquad
 M(\theta)=\left(2R^2\int_\theta^\pi F(R,w)\,dw\right)^{1/2}
 \quad(0\le\theta\le\pi).
$$
The two center data obey, as $a=\epsilon^2\downarrow0$,
$$
\begin{array}{lll}
 \text{high:}& b=R-\epsilon^2 M(0)^2/(2R^3)+o(\epsilon^2),
    &v=\epsilon M(0)/R+o(\epsilon),\\[2pt]
 \text{low:}& b=4\epsilon M(\pi/2)+o(\epsilon),
    &v\to 1/4.
\end{array} \tag{2}
$$
The high profile stays near the circle. The low profile tends on fixed spatial windows to a radial half-kink. At distances of order $1/\epsilon$ its slow rotation still matters.

**Strategy.** First control *every* positive profile as $a\to0$ by scalar comparison, including the possibility that its transverse component becomes arbitrarily small. Near the limiting circle use normal hyperbolicity, with angular momentum divided by $\epsilon$. The high solution lives on the slow surface. For the low solution we match in a fixed section away from zero, using unscaled Cartesian variables in the core. This avoids polar coordinates at a vanishing radius. A separate test-function estimate handles large $a$.

\newpage

## 4. Compactness including thin cores

Let $a_n\downarrow0$ and take any profiles. The size bound and (1) bound $q''$, hence $q'$ by differences over unit intervals. Smoothness of the vector field gives local smooth compactness, also after translation. Every limit solves
$$
 q''=(8r^2-1)q.
$$
For a bounded entire solution of this equation $r\le R$: otherwise translate to a sequence approaching the supremum and extract a solution attaining it, contradicting
$(r^2)''=2|q'|^2+2(8r^2-1)r^2$ there. For limits at the center we use the reflected extension.

**Far from the center.** Along any $t_n\to\infty$, the limit after translation by $t_n$ must have $r\equiv R$, $q'\equiv0$. Indeed
$$
 y_n''+\big(1-8r_n^2+a_n s_{2,n}/d_n\big)y_n=0 .
$$
Divide the translates by the Euclidean length of $(y_n,y_n')$ at $t_n$. Their initial vector now has norm one. The limit is a nonzero nonnegative entire solution of $w''+(1-8r^2)w=0$, hence strictly positive, concave and constant. This gives $r=R$, and boundedness gives a constant vector. Normalization matters even when $y_n(t_n)\to0$.

**At the center.** The limiting angular momentum $xy'-yx'$ is constant and zero. Indeed a nonzero constant prevents zeros of $q$ and forces the angle to sweep at least linearly, impossible with $y\ge0$ on the half-line. The limit therefore lies on a line through zero (or vanishes). Divide $y_n$ by $v_n$ to obtain a limit with $w(0)=0,w'(0)=1$. It stays positive on $(0,\infty)$ by uniqueness and is concave, hence nondecreasing. Integrating $-w''=(1-8r^2)w$ on $[1,\infty)$ shows $1-8r^2$ integrable. Uniform continuity gives $r\to R$.

The conserved quantity $|q'|^2/2+r^2/2-2r^4$ now equals $1/32$ (the scalar limit tends to one endpoint with derivative tending to zero). At the center $bv=0$. The only possibilities are
$$
 q=(R,0)\quad\text{or}\quad
 q=(0,Y(t)),\qquad Y(t)=R\tanh(t/\sqrt2).
$$
Here $Y'(0)=1/4$. These alternatives apply to subsequences without any initial slope bound away from zero.

\newpage

## 5. Outer control independent of shooting data

Write $p=r'$ and $J=(xy'-yx')/\epsilon$. Away from zero (1) becomes
$$
\begin{aligned}
 r'&=p,\\
 p'&=(8r^2-1)r+\epsilon^2\left(\frac{J^2}{r^3}
             -\frac{c(1-4r^2)y^2}{rd}\right),\\
 \theta'&=\epsilon J/r^2,\qquad J'=-\epsilon F(r,\theta).
\end{aligned} \tag{3}
$$
Indeed $q\cdot s=cy(1-4r^2)$ and $x s_2-y s_1=r^2+cx$.

Fix a small tube about $(r,p)=(R,0)$ with $c<r<1/2$. For the high limiting core the entire half-profile is in it for all sufficiently large indices: a violation at bounded times contradicts local convergence, and one at unbounded times contradicts Section 4. The same argument gives tube containment for the low case from the outgoing crossing of
$$
 r=r_s=R-\delta,\qquad 0<\delta\ll1.
$$
Here we take $\delta$ fixed sufficiently small *after* choosing the tube. The limiting $Y$ reaches the section transversely at a finite time $t_s$, and thereafter stays close to $R$ with small derivative. On the sequence the nearby crossing tends to $t_s$.

In either outer region $F>0$ in the open angular interval because $r^2+cx\ge r(r-c)>0$. Since $J\to0$ at infinity, $J>0$ there at every finite interior time, and $\theta$ increases to $\pi$. Hence
$$
 J(\theta)^2=2\int_\theta^\pi r(w)^2 F(r(w),w)\,dw. \tag{4}
$$
This gives an a priori uniform bound on $J$ even though $q'$ was divided by a vanishing parameter. The bound can be fixed using the entire annulus $(R+c)/2\le r\le 1/2$, before choosing any smaller tubes.

At the high center $J\to M(0)$. At the low section $\theta\to\pi/2$, $J\to M(\pi/2)$. In fact for any fixed larger angle below $\pi$, its crossing time must tend to infinity, by local convergence. Section 4 and dominated convergence in (4) apply, extending the integrand by zero below the starting angle. At the low center the torque identity also gives $bv/\epsilon=J_{\rm section}+O(\epsilon)$, since the transit time stays bounded.

\newpage

## 6. A local tail construction

Here are details of the invariant manifold argument, to specify its uniformity and exactly which trajectories it counts. We use the normally hyperbolic manifold persistence and stable foliation theorems (Fenichel; see also Jones, references below). Only a compact part with $J$ bounded is needed.

Pad the bound after (4) with a fixed open margin. For the theorem one can put $J$ on a large circle, multiplying both angular equations and the $\epsilon^2$ perturbation in (3) by a smooth even cutoff equal to one on the padded interval and zero near the seam. Take $\theta$ on its circle as well. At $\epsilon=0$ the compact surface $r=R,p=0$ consists of equilibria; the two normal rates are $\pm\sqrt2$ and the tangent rates are zero. Thus the gap holds to any fixed finite order. We use the following consequences for small $\epsilon$:

* The locally maximal invariant surface is a smooth graph $(r,p)=(\rho_\epsilon,P_\epsilon)(\theta,J)$ near $(R,0)$, with as many fixed finite derivatives as needed here (four suffice). The graph contains every full orbit staying in a sufficiently small tube.
* Orbits staying there for all forward times belong to its local stable manifold. Each tracks a unique base orbit on the graph via a strong stable fiber. In a smaller tube the fibers project smoothly to their base points and distances decay at most as $C e^{-\gamma t}$ times the initial fiber distance, in the variables of (3), with $\gamma>0$ independent of small $\epsilon$.
* The graphs and projections in local coordinates can be taken at least $C^2$ in the parameter too. Equivalently include $\epsilon'=0$ as a center variable on an auxiliary circle, using a smooth small periodic parameter agreeing with $\epsilon$ near zero. The gap persists for the extended system (a small-amplitude extension on a fixed circle, then reparametrization, suffices).

These are local statements for a compact saddle-type slow manifold, with both incoming and outgoing fast directions. Forward containment is needed: it is not enough merely to start in the tube. At zero parameter the fibers are stable radial curves with $\theta,J$ fixed. In particular they are transverse to $r=r_s$ near the graph. Section 5 uses a tube within this local construction, and then fixes $\delta$ small enough also for these fiber charts.

The equations are reversible under $(r,p,\theta,J)\mapsto(r,-p,-\theta,J)$ with time reversed. By local maximality the graph respects this involution. In particular $P_\epsilon(0,J)=0$. The equilibrium at $(R,0,\pi,0)$ is on the graph.

\newpage

## 7. Selecting the right separatrix

In slow space $z=\epsilon t$ the equations on the graph, in the uncut region, are a regular perturbation of
$$
 \dot\theta=J/R^2,\qquad \dot J=-F(R,\theta).
$$
At $(\pi,0)$ this system has eigenvalues
$\pm\sqrt{(R-c)/(1+2(R-c)^2)}$. Its incoming orbit from the left is $J=M(\theta)$ by direct quadrature. It crosses $\theta=\pi/2$ and $\theta=0$ with positive speed. Smooth dependence of the local stable curve at a hyperbolic saddle, followed by continuation for bounded slow time away from the saddle, gives an incoming segment $J=M_\epsilon(\theta)$ up to and slightly past $\theta=0$. This segment converges smoothly on compact subarcs, and its local stable graph near $\pi$ has strictly negative slope uniformly. The entire intervening compact arc has positive speed. In particular no cutoff is used on this orbit.

**Why no extra pass around the slow surface is missed.** Consider any sequence from Section 5 starting at the high center or low section. The high orbit is on the graph by reflection and full containment, and the low orbit tracks its projection. In the latter case the projected initial $(\theta,J)$ differs by $o(1)$ from the actual pair because at $\epsilon=0$ the projection preserves both variables. Throughout the forward orbit these two differences are uniformly $o(1)$: use smooth dependence for bounded fast time and the uniform exponential estimate for the rest. Read angles with continuous nearby lifts. Thus the projected dynamics uses the uncut region.

The projected starting data tend to the point of the limiting incoming orbit specified in Section 5. Pick a small local saddle box in slow coordinates where forward containment and convergence imply membership in the local stable curve. In a fixed sufficiently long slow time the limiting orbit enters a box with, say, one quarter the widths. The projected one does so within half widths, by continuous dependence. From then on the actual $\theta$ increases to $\pi$ and $J$ decreases to zero by (3). The uniformly close projection therefore stays in the original box and converges to the saddle by tracking. It must be on the local stable curve there. Continuing back the fixed slow time puts its starting point on the selected segment.

This argument excludes excursions even on time intervals whose slow length tends to infinity. Convergence on fixed slow windows alone would not do that.

\newpage

## 8. The high branch and the low matching curve

**High.** Start the graph orbit of Section 7 at $\theta=0$ on $J=M_\epsilon(0)$. Then $p=0$ by reversibility and $b=\rho_\epsilon(0,J)>0$. It gives a solution of (1) since $0<\theta<\pi$ thereafter, with $r$ close to $R$. Conversely every high sequence has just this initial point for sufficiently large indices, by Sections 5–7.

For the coefficient in (2) let $B_\epsilon=(J/\rho_\epsilon^2,-F(\rho_\epsilon,\theta))$ denote the slow vector field. Graph invariance gives $P_\epsilon=\epsilon D\rho_\epsilon B_\epsilon$ and $p'=\epsilon^2 D(D\rho_\epsilon B_\epsilon) B_\epsilon=o(\epsilon^2)$ since $\rho_0$ is constant. At the center, (3) gives
$$
 (8b^2-1)b+\epsilon^2 M_\epsilon(0)^2/b^3=o(\epsilon^2).
$$
The radial polynomial has derivative $2$ at $R$ and $bv=\epsilon M_\epsilon(0)$. This proves both high asymptotics.

**Low, from the outside.** Take the strong stable fibers through the incoming graph segment for base angles near $\pi/2$. Intersect them with $r=r_s$. At $\epsilon=0$ the radial orbit on each fiber is the outgoing part of $Y$ in Section 4. Its radial speed there is
$$
 p_s=\frac{1-8r_s^2}{4}>0.
$$
The intersection is transverse, and the section angle is the base angle at zero parameter. Thus for small parameters the section points are a smooth curve parametrized by *actual* angle $\theta$:
$$
 p=P_s(\theta,\epsilon),\qquad J=K_s(\theta,\epsilon),
 \qquad P_s(\theta,0)=p_s,\quad K_s(\theta,0)=M(\theta). \tag{5}
$$
By the projection argument every candidate low sequence eventually meets (5). Conversely these points follow genuine tails to the required equilibrium. The sign of $y$ on those tails needs a check: even small absolute tracking errors could otherwise matter where $y$ tends to zero.

\newpage

## 9. The low branch

Measure fast distance $u$ from the section. The base angle $\theta_b$ on the segment starts in a compact neighborhood of $\pi/2$ inside $(0,\pi)$ and increases to $\pi$. On the segment $\dot\theta_b/(\pi-\theta_b)$ is bounded above by a common constant $C$ in slow space, by the local stable graph. Hence
$$
 \min(\theta_b,\pi-\theta_b)\ge C_0 e^{-C\epsilon u}
$$
for some $C_0>0$. The tracking error is at most $C_1\delta e^{-\gamma u}$, since the section is $O(\delta)$ from the base point for fixed small $\delta$ and sufficiently small $\epsilon$. The constants are uniform using a common local fiber chart. Take $\delta$ small, then $\epsilon$ small. The actual angle stays strictly between $0$ and $\pi$, and the tube guarantees $0<r<1/2$. This proves the sign claim.

**From the inside.** Shoot in Cartesian coordinates from $(x,y,x',y')=(b,0,0,v)$ near $(b,v,\epsilon)=(0,1/4,0)$ to the nearby outgoing crossing of $r=r_s$. This fixed finite flight is smooth including at $b=0$ by transversality. Write $\Theta,p_i,L_i$ for its end angle, radial speed and *unscaled* angular momentum. Solve the regular equations
$$
 p_i-P_s(\Theta,\epsilon)=0,\qquad
 L_i-\epsilon K_s(\Theta,\epsilon)=0 . \tag{6}
$$
At zero parameter these hold at the base shot. We have $L_i=bv$ by conservation there. Along $b=0$ at zero parameter,
$p_i^2=v^2-r_s^2+4r_s^4$, so $\partial_v p_i=v/p_s$. Since $P_s(\theta,0)$ is constant, the Jacobian in $(v,b)$ is triangular with diagonal $v/p_s,v$, both nonzero. The implicit function theorem gives one and only one nearby shot for each small $\epsilon$.

In finite time $L_i=bv+O(\epsilon^2)$ by the torque equation, so $b=4\epsilon M(\pi/2)+o(\epsilon)>0$. The core has $y>0$ after the center by $C^1$ closeness to $Y$ (use $v>0$ near zero), and $r<1/2$. This proves low existence, uniqueness near the limiting data and (2). If extra solutions existed for arbitrarily small activity, a subsequence would be high or low by Section 4, contradicting the corresponding uniqueness.

\newpage

## 10. A uniform cutoff from a short interval

Set $I=[0,\pi/2]$ and $U=1-8r^2$. First $x\ge0$ on $I$. Up to a first zero, $x''+x=8r^2x+a y^2(1+4cx)/d\ge0$, so the sine kernel gives $x\ge b\cos t$ there. An earlier first zero is impossible.

Let $w=\sin(2t)$, $B=\int_I w^2=\pi/4$ and $m=x+c-4cy^2$. Positivity of $y$ implies
$$
 a\int_I \frac{m}{d}w^2
 \le\int_I (w'^2-Uw^2)\le5B .
$$
Indeed subtract $\int_I (U+am/d)w^2$ from $\int_I w'^2$ to obtain $\int_I y^2((w/y)')^2$; the endpoint term vanishes even at $0$ since $v>0$. We used $U\ge-1$.

The possible smallness of $m$ when $y$ is large is controlled by the *other* equation:
$$
\begin{aligned}
 a\int_I \frac{y^2(1+4cx)}{d}w^2
 &=\int_I x\big[(w^2)''+Uw^2\big]\\
 &\le 2+B/2 .
\end{aligned}
$$
Both $w^2$ and its derivative vanish at the endpoints, $0\le x\le1/2$, $U\le1$ and the positive part of $8\cos(4t)$ integrates to $4$.

Now $m+4c y^2(1+4cx)=c+x(1+16c^2y^2)\ge c$. Also $s=(-y,x)+c(e_2-4yq)$, with $|e_2-4yq|^2=1-8y^2+16y^2r^2\le1$. Combining gives
$$
 a\le\frac{1+2(1/2+c)^2}{c}
 \left[5+4c\left(\frac8\pi+\frac12\right)\right]<84.
$$
This completes the partial theorem. The very large gap to the numerical fold illustrates what the short interval misses: it does not enforce matching to the selected far field.

\newpage

## 11. Independent numerical probes

These computations motivate the question, without enlarging the proved activity ranges. We use the full variable-order model. All numbers below are floating-point estimates.

**Turning point.** First solve the Cartesian system by adaptive collocation on $[0,T]$ with $b$ fixed, $a$ free and $q(T)=(-R,0)$. Maximize $a(b)$ locally. Second, on a Chebyshev grid compute co-rotation and stress by matrix multiplication, eliminate velocity there, and solve simultaneously for samples and $a$. Use the asymptotic linear conditions
$$
 x'+\sqrt2(x+R)=0,\qquad y'+\sqrt{a(R-c)/(1+2(R-c)^2)}\,y=0
$$
at $T$. Differentiate the discrete system with respect to $b$ and find a zero of $da/db$; this does not rely on failure of Newton iteration in $a$.

$$
\begin{array}{lrrr}
 \text{end condition}&T& b & a\\ \hline
 \text{fixed}&20&0.241164894&0.27665047286\\
 &30&0.241165306&0.27683615956\\
 &44&0.241165311&0.27683810821\\
 &60&0.241165311&0.27683811150\\
 \text{linear, degree 56}&24&0.241165310&0.27683810799\\
 \text{linear, degree 100}&32&0.241165311&0.27683811147\\
 \text{linear, degree 180}&48&0.241165311&0.27683811147
\end{array}
$$

The second computation estimates $d^2a/db^2$ near $-36.64$. This is consistent with a simple fold on the sampled family. The small difference from the published periodic value is not assigned to any single cause. A finite Fourier cutoff, finite separation, finite endpoint and a continuation tolerance are distinct effects.

**Weak activity.** With $a$ now fixed and $b$ free, the two seeds from Section 3 give the following scaled centers. At $\epsilon=0.00625$ the corresponding $v_{\rm high}/\epsilon$ and $v_{\rm low}$ are about $0.370037$ and $0.249996$.
$$
\begin{array}{lrrrr}
 \epsilon&0.1&0.025&0.00625&\text{limit (2)}\\ \hline
 (R-b_{\rm high})/\epsilon^2&0.195517&0.193759&0.193652&0.193644\\
 b_{\rm low}/\epsilon&0.343063&0.344054&0.344523&0.344699
\end{array}
$$

\newpage

## 12. What would settle the question?

For a disproof, three different positive-shear half-profiles at a common activity suffice. One could enclose disjoint pairs $(b,v)$, propagate to a local stable manifold at $(-R,0)$ with rigorous bounds, certify a zero in each shooting box and check the sign and size conditions also in the infinite tail. The unstable directions make an uncontrolled initial-value integration unreliable.

For a positive result one must control the *whole* admissible shooting set. Even a validated fold and two validated arcs would leave open other components, extra turns or approach to the boundary of the admissible class. The estimates here do not give a numerical $a_0$ at which a validated cover could just start. The small-activity argument is local after taking subsequences, and the high-activity test does not control the intermediate regime.

Our problem concerns spatial multiplicity. We make no inference about temporal stability, attraction basins, or whether the infinite-line threshold equals a limit of periodic thresholds.

## Sources and distinctions

* Zhenlu Cui, [A critical size for heteroclinic switching in active nematics](https://arxiv.org/pdf/2612.13780v1) (2026), pp. 6–8, 13–14, Supplementary Notes 1 and 4. Physical model, periodic fold estimates and motivation. This is a preprint.
* S. A. Edwards and J. M. Yeomans, [Spontaneous flow states in active nematics: A unified picture](https://arxiv.org/abs/0811.3432) (2009). A director of fixed magnitude does not describe the small core of our low branch.
* L. Giomi, L. Mahadevan, B. Chakraborty and M. F. Hagan, [Banding, Excitability and Chaos in Active Nematic Suspensions](https://arxiv.org/abs/1110.4338) (2012). Includes concentration and different geometry/constitutive assumptions.
* N. Fenichel, [Geometric singular perturbation theory for ordinary differential equations](https://doi.org/10.1016/0022-0396%2879%2990152-9) (1979); C. K. R. T. Jones, [Geometric singular perturbation theory](https://doi.org/10.1007/BFb0095239) (1995). Persistence, stable fibers and tracking used in Section 6.

The companion guide identifies the scripts and their checks. The estimates in Sections 4–10 are analytical; none relies on the printed digits.
