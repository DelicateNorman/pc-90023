# A two-contact estimate for bodies of constant width

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
16 December 2026 / [Physics Commons PC-90023](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90023), part (a)

**Theorem.** Let $K\subset\mathbb R^3$ be a convex body of constant
width $w>0$, $V$ its volume and $R_K$ the radius of its smallest
enclosing ball. Then
$$
 \frac{V}{w^3}>\frac{8293}{20000}=0.41465,\qquad
 \frac{V}{w^3}>\frac{21}{50}=0.42\quad\text{if}\quad
 \frac{R_K}{w}\le\frac{241}{400}=0.6025.                       \tag{1}
$$
In particular any body of volume at most the Meissner value
$\pi(2/3-(\sqrt3/4)\arccos(1/3))w^3<0.41987w^3$ must exceed
this radius ratio. The second estimate uses only the radial argument
below. The first also uses a specified intermediate bound of [L].

**Scope and literature.** The [problem statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/561)
dated 11 December 2026 lists $0.4144$ from [L] and asks in part (a)
for at least $0.4145$. A subsequent manuscript by Mingchang Liu
[ML], dated 12 December, claims the sharp inequality and full
equality classification (Theorem 1.1). We have checked the statement,
not verified that proof. We neither rely on nor contest it. This is
a different quantitative argument, not a claim to the best available
bound or a solution of the sharp problem.

## 1. Setup

Scale to width one and take the circumcenter as origin, so
$R=R_K/w$ in the original units. Write $B$ for the unit ball.
Any two points have distance at most one (project onto their joining
line). Conversely, if a point is within distance one of every point
of $K$, it belongs to $K$: a strictly separating plane would give
a projection difference greater than one at the opposite support.
In particular $(1-R)B\subseteq K\subseteq RB$.

There are $k\le4$ contacts $Ru_i$ with $|u_i|=1$ and positive
weights $\lambda_i$ of sum one such that $\sum_i\lambda_i u_i=0$.
Indeed the convex hull of the contact set contains the origin
(otherwise a short motion of the center toward a separating direction
reduces the maximum distance, by compactness); apply Carathéodory.
The weighted average of squared distances gives
$$
  2R^2=\sum_{i,j}\lambda_i\lambda_j|Ru_i-Ru_j|^2
       \le1-\sum_i\lambda_i^2\le1-1/k.
$$
Thus $R\le\sqrt{3/8}$, and $k=4$ whenever $R\ge0.597$.

\newpage

## 2. A radial volume inequality

We recall the radial method used in [J, §6] and [L, §12], who
attribute it to Hyra. Denote radial distance by $\rho(v)$,
$v\in S^2$, spherical area by $d\sigma$, and surface area by $S$.
At a boundary point $x$ with outer unit normal $n$, the opposite
support point is $x-n$: its projection difference is one and the
diameter is one. Hence $|x-n|\le R$. For $0<m\le 1-R^2$,
$$
 \frac{2x}{|x|^2+m}\cdot n\ge1.
$$
By the divergence theorem (convex bodies with interior have Lipschitz
boundary), integrating the divergence in polar coordinates yields
$$
 S\le\int_{S^2}\frac{2\rho^3}{\rho^2+m}\,d\sigma,\qquad
 3V=\int_{S^2}\rho^3\,d\sigma.
$$
Indeed the radial integrand is the derivative of $2r^3/(r^2+m)$.
By Blaschke's identity $S=2V+2\pi/3$ [L, §2]. For $z>0$ define
$$
 a=\frac{2(z^2+3m)}{3(z^2+m)^2},\qquad b=\frac{2z^3}{z^2+m}-az^3,
 \qquad G(t)=at^3+b-\frac{2t^3}{t^2+m}.
$$
The function $2X/(X^{2/3}+m)$ is strictly concave for $X>0$
(its second derivative is $-4(X^{2/3}+5m)/(9X^{1/3}(X^{2/3}+m)^3)$).
Using its tangent at $z^3$, $G$ decreases to zero at $z$ and
increases thereafter. Provided $3a>2$, this gives
$$
 V\ge\frac{2\pi/3-4\pi b+\int_{S^2}G(\rho)\,d\sigma}{3a-2}.
                                                               \tag{2}
$$
For $R\le0.597$, take $m=1-0.597^2$, $z=0.464$ and drop the
integral. The result exceeds $0.4205$.

**Contact separation.** For $R\ge0.597$ set $\eta=1/(2R^2)-1$.
As in [L, §12], for distinct contacts
$$
 -\eta\le u_i\cdot u_j\le T(\eta)=4\eta^2/(1-\eta)-1.          \tag{3}
$$
The lower bound follows from diameter. For the upper one, dot
balance with $u_i+u_j$ and put $p=\lambda_i+\lambda_j$ to get
$p(1+u_i\cdot u_j)\le2\eta(1-p)$. The complementary pair
gives $(1-p)(1-\eta)\le2\eta p$, proving (3).

\newpage

## 3. Splitting a tangent direction between two contacts

For $0.6\le R\le0.608666$ put
$$
 \alpha=R\eta=\frac{1}{2R}-R,\qquad
 \gamma=\sqrt{R^2-\alpha^2}=\sqrt{1-1/(4R^2)}.
$$
Fix $u=u_i$ and a second contact direction $u_j$. Write
$t=u\cdot u_j$, $d=(u_j-tu)/\sqrt{1-t^2}$. In a radial direction
$v=C u+S_0 q$, with $C=\cos\theta$, $S_0=\sin\theta$,
$0\le\theta\le0.60$ radians and $q$ a unit tangent at $u$,
let $\phi$ be the angle from $d$ to $q$ in $[0,\pi]$.

**Lemma.** For $0\le p\le1/2$ and $\phi\le\pi/4$, or for $p=0$
at any azimuth, let
$$
 L=|q-pd|=\sqrt{1+p^2-2p\cos\phi},\qquad
 A=\alpha C+\gamma S_0\left(L+p\frac{\eta}{1-\eta}\right).
$$
Then
$$
           \rho(v)\ge\sqrt{1-R^2+A^2}-A.                     \tag{4}
$$
At $p=0$ this is the one-contact profile of [J]. For $q=d$ and
$p=1/2$ the coefficient of $\gamma S_0$ drops to $1/(2-2\eta)$.

**Proof.** Let $y\in K$, $h=R^2-|y|^2\ge0$. The two distances
to contacts give $-u_l\cdot y\le\alpha+h/(2R)$ for $l=i,j$.
For $y_0=-\alpha u-\gamma(q-pd)/L$, we have $|y_0|=R$, so
$y_0\cdot y\le R^2-h/2$. Decompose
$$
 -v=-a_i u-a_j u_j+c y_0,\qquad
 c=S_0L/\gamma,\quad a_j=S_0p/\sqrt{1-t^2},\quad
 a_i=C-ta_j-\alpha c.
$$
All coefficients are nonnegative: $t<0$ by (3), $1/2\le L\le1$,
$\alpha<1/4$, $\gamma>1/2$, $C>4/5$ and $S_0\le3/5$.
The constant term in the resulting bound for $-v\cdot y$ is
$$
 \alpha(a_i+a_j)+cR^2
 =\alpha C+S_0\left(\alpha p\sqrt{\frac{1-t}{1+t}}+\gamma L\right)
 \le A
$$
by $t\ge-\eta$ and $\alpha\sqrt{(1+\eta)/(1-\eta)}=\gamma\eta/(1-\eta)$.

\newpage

The coefficient of $h/(2R)$ is at most one. Indeed
$$
 a_i+a_j-Rc
 =C+S_0\left(p\sqrt{\frac{1-t}{1+t}}-L\frac{R+\alpha}{\gamma}\right)
 \le C\le1,
$$
since $(R+\alpha)/\gamma=\sqrt{(1+\eta)/(1-\eta)}$ and
$L\ge1-p\ge p$. Hence for $0\le r\le R$,
$$
 |rv-y|^2\le r^2+R^2+2rA-h(1-r/R)\le r^2+R^2+2rA.
$$
The right side in (4) is at most $R$: $A\ge\alpha$, since $A$
starts at $\alpha$ and its derivative in $\theta$ is at least
$\gamma C/2-\alpha S_0>0$. At this choice of $r$, the last
quadratic equals one. Section 1 now gives $rv\in K$. $\square$

## 4. Integrating disjoint sectors

Use a closed interval $l\le R\le b_0$ from the table on the next
page and set $m=1-b_0^2$, $z=0.482$. In negative caps, at angle
$\theta$ from $-u_i$, the unit ball about $Ru_i$ gives
$$
 \rho\le Y(\theta)=\sqrt{1-l^2\sin^2\theta}-l\cos\theta.
$$
Indeed replacing $R$ by $l$ weakens the distance test for angles
below $\pi/2$. This upper bound increases with $\theta$. Use the
negative cap radius $E$ in the table. We check
$\cos(2E)>T(\eta(l))$, ensuring disjointness by (3).

Use positive caps only for $l\ge0.6$. Then $T(\eta(l))<0$, so
caps of radius $0.60$ about $u_i$ are disjoint. Also the three
directions $d$ at each $u_i$ are pairwise more than $\pi/2$ apart:
the numerator of their dot product is
$u_j\cdot u_k-(u_i\cdot u_j)(u_i\cdot u_k)<0$. Thus three sectors
of half-angle $\pi/4$ about these directions do not overlap.

On either side of a sector axis split the azimuth into 24 equal bins.
For the $j$th, set $\phi_j=j\pi/96$, $1\le j\le24$. Combining the
two sides for each of three axes gives azimuth fraction $1/32$
per index. Take $p_j=1/2$ for $j\le17$ and
$(9,9,8,7,7,6,5)/20$ for the last seven bins. Use $p=0$ for the
remaining quarter of the cap.

\newpage

With $p=p_j$, a common lower bound in this bin is
$$
 X_j(\theta)=\sqrt{m+D_j^2}-D_j,\quad
 D_j=\alpha(l)\cos\theta+\gamma(b_0)\sin\theta
 \left(\sqrt{1+p^2-2p\cos\phi_j}+p\frac{\eta(l)}{1-\eta(l)}\right).
$$
For the outside quarter define $X_0$ by taking $p=0$. Here
$\alpha,\eta$ decrease, $\gamma$ increases and $L$ increases in
$\phi$, so $D_j\ge A$ in (4). These $X_j$ decrease with angle
by the same derivative bound as before. Use $G(X_j)$ only when
$X_j>z$, and $G(Y)$ only when $Y<z$, using zero otherwise. Positive
and negative contributions cannot overlap, as they require
$\rho>z$ and $\rho<z$ respectively.

For either cap radius $e$ use 2048 equal angular steps
$\theta_k=ke/2048$. Form the sum $J$ of the retained values at the
**outer** ring angles $\theta_k$ times
$\cos\theta_{k-1}-\cos\theta_k$, $1\le k\le2048$. Each retained
value is a lower bound on its whole ring in that sector, by the
monotonicities of $G,X_j,Y$. Denote these sums by $J_-,J_j$.
The bound inserted for $\int G$ in (2) is
$$
           8\pi\left(J_-+J_0/4+\sum_{j=1}^{24}J_j/32\right),
$$
omitting the positive sums on the first row. The factor counts
four contacts with full azimuth $2\pi$ each.

\begin{center}
\begin{tabular}{cccc}
\hline
$l$ & $b_0$ & $E$ & Strict lower bound on $V$\\
\hline
.597 & .600 & .70 & .420367\\
.600 & .6015 & .78 & .420627\\
.6015 & .6022 & .78 & .420207\\
.6022 & .60242 & .78 & .420141\\
.60242 & .6025 & .78 & .420108\\
.6025 & .605 & .78 & .417182\\
.605 & .607 & .85 & .415527\\
.607 & .608 & .85 & .414939\\
.608 & .6084 & .85 & .414775\\
.6084 & .60855 & .85 & .414724\\
.60855 & .60861 & .85 & .414700\\
.60861 & .60864 & .85 & .414684\\
.60864 & .608656 & .85 & .414674\\
.608656 & .608666 & .85 & .414667\\
\hline
\end{tabular}
\end{center}

The first five rows and the small-radius estimate already prove
the second assertion of (1).

\newpage

## 5. Completing the larger radii with a prior estimate

For clarity, this section invokes the **interval-wise** inequality
of lowrank [L, §11, last display before the numerical minimum;
source label \texttt{eq:bucket}], not just the final theorem.
We do not claim that estimate as new. Its hypotheses are width one
and $0.60849\le R\le\sqrt{3/8}$. Put
$$
 z_j=0.60849^2+(3/8-0.60849^2)j/512,\qquad d_j=3/8-z_j.
$$
With $E_j=16d_j/(1-8d_j)$, $r_j=\sqrt{z_j}$ and $r_j\le R\le r_{j+1}$,
the bound is
$$
 V>H_0(r_j)+16d_{j+1}
 \frac{\mathfrak f(r_{j+1},E_j)-\mathfrak f(r_{j+1},0)}{E_j}
 +\frac8{23}\frac{459+2569\cdot16d_{j+1}}{100000}.             \tag{5}
$$
Here is the evaluation convention, from [L, §§5–6, 11]. At radius
$r$ and squared-edge deficit $e$, write
$$
\begin{gathered}
 s=\sqrt{1-e},\quad a=\sqrt{1-s^2/4},\quad m=\sqrt{r^2-s^2/4},
 \quad k=\sqrt{1-1/(4r^2)},\quad g=\arccos(1/(2r)),\\
 Z=r^2-r-r^3/3,\quad b=1/2-3/(8r)-kg/2-Z,\quad
 F=s/2-s^3/24-a\arcsin(s/2),\\
 \phi=2\arccos\frac{1-s^2/2}{2am},\qquad
 P=\arccos\frac{(1-2r^2)s}{4rkm},\\
 U=\arccos\frac{s}{4rak},\qquad V'=\arccos(1-s^2/(2k^2)),
 \qquad T=s\sqrt{r^2(4-s^2)-1}.
\end{gathered}
$$
Then the functions used in (5) are
$$
\begin{aligned}
 f_D&=4U/3-2ZV'+\phi F-T/6-4bP,\\
 3f_C&=-4U-2r^3V'+(-3s/2+s^3/8)\phi+T/2+(4r^3+3/(2r))P,\\
 \mathfrak f&=(47 f_D-f_C)/46,\\
 H_0(r)&=[47(8\pi/3-3\pi/r-4\pi kg)-(8\pi/3-\pi/r)]/46
 +6\mathfrak f(r,0).
\end{aligned}
$$

We only need $23\le j\le511$: $r_{23}<0.608665<0.608666$.
All 489 right sides exceed $0.4146573$, with the smallest at
$j=23$. This proves (1), including the common endpoints, by (2)
and the table. $\square$

\newpage

## 6. Verification and sources

The main calculation (\texttt{bound.py}) uses Arb ball arithmetic
at 128 bits. Decimal constants enter as strings; comparisons with
the targets and geometric separation tests require strict interval
separation. An uncertain activation test at the tangent level gives
zero, always safe. The program prints enclosures before the downward
truncations in the table. The checks are finite sums and endpoint
comparisons; there is no numerical integration error assumption.

For a second radial calculation (\texttt{layers.py}), one can
instead sum by levels of $\rho$. Use steps of $10^{-4}$ outward
from $z$ in both directions. For successive levels $t',t$ add the
increment $G(t)-G(t')$ times a lower bound on the area already
at or beyond $t$. The increments telescope pointwise to at most
$G(\rho)$. For a lower level the negative cap may use cosines
$$
 c\ge\max\left(c_-,\frac{1-l^2-t^2}{2lt}\right),
$$
by the unit ball test, with $c_-=0.77,0.72,0.66$ in the three
groups of rows ($E=0.70,0.78,0.85$). For upper levels use
$c\ge0.83$ and solve
$$
 \alpha(l)c+B\sqrt{1-c^2}\le(m-t^2)/(2t),
$$
where $B$ bounds the sine coefficient in $D_j$. This is precisely
the squared test for $X_j\ge t$. The left side decreases on this
cosine range. The script verifies the inequality at its proposed
cutoff directly, rounds area contributions down, and uses rational
bounds on square roots, $\cos(j\pi/96)$ (Taylor through degree ten
at $22j/(7\cdot96)$), and $\pi$ (positive series for $6\arcsin(1/2)$).
This check alone gives $>0.42010$ on the first five rows and
$>0.414662$ on the rest.

For (5) we also reran [L]'s numerical verification at 52/192 bits,
including the two-parameter integral cover and the hull derivatives.
The exact dyadic lower endpoints on rows 23–511 confirm the stated
minimum bound. See the repository for commands. We did not rebuild Lean.

**References**

[J] Y. Jiang, [A 0.41275 lower bound for the three-dimensional Blaschke–Lebesgue problem](https://arxiv.org/pdf/2610.13964v1), §6.

[L] lowrank, [A self-contained proof of the 0.4144 constant-width volume bound](https://github.com/lowrank/3d-blaschke-lebesgue/tree/b92803823559576ecf6d487524c36a91d2e06740),
29 November 2026, manuscript and verification directory.

[ML] M. Liu, [The minimum volume of a body of constant width in three dimensions](https://doi.org/10.5281/zenodo.25122121), 12 December 2026, Theorem 1.1 (status only).

Equal contributions (50% each): supervision and computational resources.
OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, derivation,
code, verification and writing.
