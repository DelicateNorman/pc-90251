# The fragmentation center for twisted triangle gluings

**PC-90251: Xinglang Zhang and Zhiqing Cui**

## 1. Answer and exact coefficient prescription

The expansion in [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/2489) **exists**. We use the labelled matching model with both endpoint choices, all components and weight $z^F$, where $F$ is the number of vertex classes and $z=cn^{2/3}$. Here $n$ is even. Set
$$
 w=n^{-1/3},\qquad T=\log n,\qquad
 \log x_*=2(x_*-1),\quad 0<x_*<1/2,\quad c_*^3=9x_*(1-x_*).
$$
For the equal-weight point between $F<n$ and $F\ge n$, we obtain
$$
 \log(c_n/c_*)=\sum_{j=1}^3 w^j P_j(T)+o(n^{-1}).
$$
The following are **rounded** values, in ascending powers of $T$:

| | constant | linear | quadratic | cubic |
|:---|---:|---:|---:|---:|
| $P_1$ | $-0.7154614481$ | $0.1580885059$ | | |
| $P_2$ | $-1.8592684844$ | $0.4962793543$ | $0.0378234922$ | |
| $P_3$ | $-9.4851450711$ | $0.8909865455$ | $0.1365827955$ | $0.0179874291$ |

Here are exact values by finite arithmetic and coefficient extraction. This avoids long expressions for the coefficients of $P_3$. Define
$$
 \begin{aligned}
 K(a,h,q)={}&12a^3 h^2+1728w a^4 h^4
  +435456w^2 a^5 h^6+143327232w^3 a^6 h^8\\
 &+w^2a^2(27h^2-6hq-q^2/2)\\
 &+w^3a^3(6372h^4-864h^3q-72h^2q^2-8hq^3-q^4/2).
 \end{aligned}
$$
Write $c=c_*e^u$, $a=c-w^2$, and put
$$
 \begin{aligned}
 S_0(g)&=K(c,g,0)-\log g-1,\\
 S_1(h,y)&=K(a,h,1/y)+hy^3-\log h-1-y^2/4+aw\log y,\\
 E&=S_1-S_0+\tfrac{cw}{2}(1+T/3-\log c)
  +w^3\left(\tfrac12\log\frac{c_*}{2(1-2x_*)}-T/6\right).
 \end{aligned}
$$

For $V=(u,g,h,y)$ let $Q(V,w)=(E,\partial_g S_0,\partial_h S_1,\partial_y S_1)$, treating $T$ as a parameter. Set
$$
 y_*=\sqrt{6(1-x_*)},\quad
 V_0=(0,1/\sqrt{24c_*^3},1/(6y_*),y_*),\quad J=Q_V(V_0,0).
$$
For $j=1,2,3$ take
$$
 V_j=-J^{-1}[w^j]Q\left(\sum_{i=0}^{j-1}w^i V_i,w\right),
 \qquad P_j(T)=(V_j)_1
 \tag{1}
$$
(first coordinate). Thus $B=P_1(0)$ and all higher coefficients use just the specified root, elementary functions, series through degree three and a fixed four-by-four inverse. We verify invertibility below. A numerical implementation is in center.py.

### Why two different separations are needed

Let $L,U$ be the two sums of weights for $F<n,F\ge n$, **both divided by** $n^{3n/2}$. At integer $d=z$ their sum is the normalized $n$th moment of a cubic GOE trace by Wick contraction [1,2]. We evaluate two different contributions to that integral, one with an isolated eigenvalue and one without. Just knowing their sum would not suffice: a unit change in dimension can reverse the dominant term by an exponential factor. We randomly tag two-triangle components and show that the same tags distinguish the two parts of the integral to exponential precision. We then interpolate the two logarithms **separately** to real weights. The calculation uses no cubic moment generating function on the entire real line.

## 2. Distinguishing the two weights

We use our proposal [1], specifically its connected estimate and phase proof. For $c\to c_*$, the two leading lists there are:

* one large component near $(1-x_*)n$ with the remainder predominantly two-triangle components, contributing to $L$;
* predominantly two-triangle components, contributing to $U$.

We spell out the precision needed. Outside any fixed sufficiently small neighborhoods of those lists there is a fixed exponential loss in $n$ relative to the total. In the first neighborhood Euler's bound gives $F<n$ and in the second the wrong side has an exponential loss. The number $N_2$ of two-triangle components divided by $n$ lies near $x_*/2$ or $1/2$, respectively, with the same type of error.

Indeed, in (2)–(4) of phase.md in [1], choose the small-component cutoff after prescribing the tolerances. The penalty for more than $\epsilon n$ triangles in small components other than pairs is at most $2^{-\epsilon n}\exp(O(n^{2/3}))$ relative to using pairs; a positive fraction of nonspherical pairs has a binomial tail with failure probability $O(n^{-2/3})$. For the finitely bounded number of macroscopic sizes the rate is maximized only at the two lists, by strict loss on splitting a macroscopic mass and the scalar maximization there. The list count is polynomial. The common normalization is immaterial. These arguments apply to all sequences $c\to c_*$.

Independently tag each pair component with a fixed small probability $\alpha>0$. Split the sum according to whether the tag count divided by $n$ is below or above $\alpha(1+x_*)/4$ (put equality above). By binomial concentration the resulting sums differ from $L,U$ by at most $e^{-\eta n}(L+U)$ for some $\eta>0$.

At integer $d$ use the GOE $G$ with independent upper triangle, Gaussian, centered, diagonal variance two and off-diagonal variance one. Write $H=\operatorname{Tr}G^3$. Its second moment $V=24d^3+54d^2+42d$ is the pair polynomial of [1]. Temporarily $V$ denotes this scalar. By the labelled component formula the **unnormalized** tag polynomial in $p$ equals
$$
 \mathbb E\,n![t^n]\exp(tH+(p-1)\alpha Vt^2/2).
 \tag{2}
$$
The extraction is formal: the logarithm of the moment series counts connected diagrams, and the pair term is changed from $V$ to $(1+\alpha(p-1))V$. Each contraction sums both endpoint identifications even when their contributions coincide.

Write $b=|H|/n^{3/2}$, $v=24c^3$, so $V/n^2=v+o(1)$. Fix a small $\beta>0$. On $b\ge\beta$ choose $\alpha$ so small that $H^2> 4\alpha V n$. There (2) before expectation has nonnegative coefficients summing to $H^n$. In fact the remaining Hermite coefficients $R_j=j![t^j]\exp(t|H|-\alpha Vt^2/2)$ satisfy
$R_0=1,\ R_1=|H|,\ R_j=|H|R_{j-1}-(j-1)\alpha V R_{j-2}$,
hence $R_j\ge |H|R_{j-1}/2$ by induction up to $n$. We used that $n$ is even.

The conditional tag law so obtained has mean
$\mu=\alpha V n(n-1)/(2H^2)$
and generating function bounded by $\exp(\mu(p-1))$ for **all** $p\ge0$. To check the latter assertion use $R_j(p)$ with $\alpha V$ in the recurrence replaced by $(1-p)\alpha V$. Its logarithmic derivative for $j=n$ is $\alpha V n(n-1)R_{n-2}(p)/(2 R_n(p))$. For $p\le1$ the consecutive ratios are at most $|H|$, while for $p\ge1$ they are at least $|H|$. Integrate from 1 in the appropriate direction. Chernoff therefore gives exponential concentration of the tag fraction around $\alpha v/(2b^2)$ up to $o(1)$, for fixed tolerances.

On $b<\beta$ bound all absolute coefficients together by using $|H|$ and $2\alpha V$ in place of $H$ and $(p-1)\alpha V$. Test at $t=1/(\beta\sqrt n)$ and divide by $n^{3n/2}$: the log divided by $n$ is at most $\log\beta+\alpha V/(n^2\beta^2)+o(1)$. This can be made arbitrarily negative by taking $\beta$ small and then $\alpha$ small enough. In particular no positivity assertion at small traces is needed.

## 3. A truncated bulk integral

Here and below a bulk GOE $G_D$ has the same entry variances as $G$. We prove a real-tilt estimate, including the order-one terms. For $D\sim c_*n^{2/3}$ set
$$
 a=Dw^2,\quad X=G_D/\sqrt D,\quad l=\sqrt{D/n},\quad
 s=\operatorname{Tr}G_D^3/n^{3/2}.
$$
For bounded real $h,q$ and sufficiently small fixed $\delta>0$ (depending on those bounds), we claim
$$
 \log\mathbb E\left[\mathbf1_{\{\|G_D\|_{\rm op}\le\delta\sqrt n\}}
 e^{nhs}\det(I-qG_D/\sqrt n)\right]
 =n K(a,h,q)+o(1).
 \tag{3}
$$
All errors in this section are uniform on the indicated parameter sets. The determinant is positive within the cutoff.

### Uniform estimates for the recursion

Replace $l$ by a variable $0\le t\le l$ in the tilt
$$
 Dht\operatorname{Tr} X^3+\operatorname{Tr}\log(I-qtX).
$$
Use smooth extensions of $z^3,\log(1-qz)$ matching on $|z|\le\delta$, cut off smoothly by $|z|=2\delta$, in $Dht^{-2}\operatorname{Tr}[(tX)^3]+\operatorname{Tr}\log(I-qtX)$, using the limiting value at zero. Choose the bump even and rescaled from a fixed smooth function. The cubic extension has second derivative $O(\delta)$, the log extension $O_q(1/\delta)$, so the negative log density including $D\operatorname{Tr}X^2/4$ has Hessian at least $D/4$ in the Frobenius metric for small fixed $\delta$ and $n$ sufficiently large. Here the Hessian of a trace function on symmetric matrices has diagonal weights the scalar second derivatives and off-diagonal weights the divided differences of the first derivative, by differentiation at distinct eigenvalues and continuity.

For clarity, the uniform estimates also hold for $1\le D\le 2c_* n^{2/3}$. The tilt has gradient at zero of norm $O(t\sqrt D)$. Integration by parts against the position and strong convexity give $\mathbb E\operatorname{Tr}X^2=O(D)$: the dimension $D(D+1)/2$ dominates $(D/4)\mathbb E\|X\|_F^2-O(t\sqrt D)\mathbb E\|X\|_F$. Thus $\mathbb E X$ is a bounded scalar matrix by invariance. The strongly log-concave Poincaré inequality [4, Prop. 10.1(b)] bounds variance by $4/D$ times expected squared gradient. Applied also under arbitrary linear tilts, this bounds the second derivative of the log mgf of a unit linear form by $4/D$. Thus the centered forms have tails $\le 2e^{-D r^2/8}$ at distance $r$.

A $1/4$-net of the unit sphere of size at most $9^D$ controls the operator norm by twice the maximum absolute quadratic form there (approximate an extreme unit eigenvector). Consequently all fixed operator-norm moments are bounded, and the chance of exceeding $\delta/l$ is $\le e^{-\Omega(n)}$. We may thus compute the log integral with the smooth extension at cost $o(1)$, and use the original formulas inside the cutoff in expectations of derivatives, with exponentially small tail errors. Derivatives of the extensions in $t$ or eigenvalues are polynomially bounded in $D$ and the norm, uniformly as $t\downarrow0$: inverse powers of $t$ on the bump transition are bounded by powers of $\|X\|_{\rm op}/\delta$.

We record also, for any fixed $|h|\le H_0$ and sufficiently small cutoff, the crude upper bound
$$
 \mathbb E[\mathbf1_{\{\|G_D\|_{\rm op}\le\delta\sqrt n\}} e^{nhs}]\le e^{O_{H_0}(n)}
 \tag{4}
$$
for the entire dimension range (including the empty matrix). Indeed for the extension at $t=l$, $q=0$, the log integral is stationary at $h=0$ by symmetry. Its second derivative is a variance, bounded by $O(D^2 l^2)=O(n)$ by Poincaré, since the squared gradient of the extended cubic statistic is at most $C D^3 l^2\|X\|_{\rm op}^4$.

### The loop equations

Write $m_k$ for the tilted mean of $D^{-1}\operatorname{Tr}X^k$, $m_0=1$. The covariances of these normalized traces are $O_k(D^{-2})$ for fixed orders by Poincaré and the moment bounds. Put $e=1/D$. Integration by parts gives for $k\ge1$
$$
 m_k=\sum_{i=0}^{k-2}m_i m_{k-2-i}
   +e(k-1)m_{k-2}
   +6ht m_{k+1}
   -2e\sum_{r=1}^7(qt)^r m_{k+r-2}
   +O(e^2+t^8),
 \tag{5}
$$
omitting terms with zero factor.

Indeed integrate the eigenvalue derivative of $x_i^{k-1}$ times the density and sum over $i$. The log Vandermonde term pairs to
$\tfrac12\sum_{i\ne j}(x_i^{k-1}-x_j^{k-1})/(x_i-x_j)$.
Completing the sum subtracts half the derivative contribution. Collisions give no boundary term because the density vanishes there. Divide by $D^2/2$, expand the rational log derivative by a geometric series on the cutoff, and use the bounds just proved.

Compute (5) modulo $e^2,t^8$ with constant $m_0=1$. This is triangular first by $t$-degree, then by moment order. More explicitly to obtain an approximation through degree $j$ with error $O(e^2+t^{j+1})$, terms carrying $t^r$ need only degree $j-r$ (boundedness suffices if $r>j$), and products without $t$ use lower moment orders. This finite induction justifies the expansion without convergence of any unrestricted matrix series.

The log integral divided by $D^2$ has derivative
$$
 h m_3-e\sum_{r=1}^8 t^{r-1}q^r m_r+O(t^8+e^2)
$$
with respect to $t$. Integrating from zero to $l$ gives the following table, with entries multiplied by $D^2l^j$ and $Dl^j$ respectively for the log integral itself. Odd powers vanish by reflection.

| $j$ | first | second |
|:---:|:---|:---|
| 2 | $12 h^2$ | $27h^2-6hq-q^2/2$ |
| 4 | $1728 h^4$ | $6372h^4-864h^3q-72h^2q^2-8hq^3-q^4/2$ |
| 6 | $435456 h^6$ | negligible |
| 8 | $143327232 h^8$ | negligible |

For example $m_2(0)=1+e$ and $m_4(0)=2+5e+O(e^2)$. In (5) the coefficient of $t$ in $m_1$ is $6h(1+e)-2eq$ to first order in $e$. These give the first row. The short recursion is included as loop.py. The errors $O(l+D^2l^9+Dl^6)$ are $o(1)$. Substituting $l^2=aw$ gives (3).

## 4. Locating the relevant spectra

We now work with integer $d=cn^{2/3}$, along **any** sequence $c\to c_*$. Scale eigenvalues by $\sqrt n$. Separate all $k$ eigenvalues $y_i$ of scaled absolute value greater than fixed $\delta$. Set $D=d-k$, let $s$ be the scaled cubic statistic of the remainder as in §3, and put $A_0=\sum_i y_i^2$. Then $b=|\sum y_i^3+s|$.

In the unscaled eigenvalues the GOE density is the absolute Vandermonde times $\exp(-\sum\lambda_i^2/4)$, with normalizing integral $Z_d$ for unordered coordinates (integrate over all of $\mathbb R^d$), where [3, (2), rescaled by $\sqrt2$]
$$
 Z_j/Z_{j-1}=\sqrt{2\pi}\,2^{j/2}\Gamma(1+j/2)/\Gamma(3/2).
$$
Separating the $k$ variables gives a factor
$\binom dk n^{k/2} Z_D/Z_d$
times the large-variable Gaussian $e^{-n A_0/4}$, all differences involving at least one large variable, and the cutoff GOE law on the remainder. The prefactor and differences together are bounded above by $\exp(o(n) A_0)$ uniformly: there are at most $kd$ such differences, each bounded by $\sqrt n$ times a constant times the product of $1+|y_i|$ on its large indices. Use $k\le A_0/\delta^2$ and $d\log n=o(n)$. For $k=0$ this multiplier is one.

We detail a compactness reduction to ensure that restrictions on the tilts in §3 are harmless. For small $\delta$, (4) at $\pm1$ has an absolute exponential constant independent of further decreases in fixed $\delta$, by the same Hessian and gradient bounds (the extended cubic has derivative bounded by a fixed multiple of the squared argument). Hence the portion with $A_0+|s|>M$ is exponentially negligible for a sufficiently large **fixed** $M$.

Indeed $\log b\le\log(A_0^{3/2}+|s|)\le C+A_0/32+|s|/4$. Extract $e^{-nM/16}$ using the remaining negative quadratic and (4) applied to $e^{n|s|}$, leaving at least $e^{-n A_0/16}$ for integration in $y$. The sum over $k\le d$ is then harmless. We may now decrease $\delta$ so that (3) is valid for the bounded tilts below, including $|h|\le 1+2M/(24c_*^3)$ and the inverse of $y$ near $y_*$. On the compact region $k$ is bounded and (3) with $q=0$ gives an upper rate for the normalized moment:
$$
 \log|\textstyle\sum y_i^3+s|-A_0/4-s^2/(2v_*),\qquad v_*=24c_*^3 .
 \tag{6}
$$
Precisely the limsup of $1/n$ times the log on any closed portion is bounded by the supremum there. Cover by small boxes, using the Chernoff test $h=s_{\rm center}/v_*$ for the remainder, then shrink the mesh. The log at zero is interpreted as minus infinity.

Putting $y=\sqrt{A_0}$ and replacing $s$ by $|s|$, (6) is bounded by
$\phi(y,s)=\log(y^3+s)-y^2/4-s^2/(2v_*)$.
For $y>0$ equality needs one outlier and signs aligned (unless $s=0$). At $y=0$ the maximum is at $s=\sqrt{v_*}$. Interior stationary points satisfy
$$
 y^3+s=6y,\qquad s=6yx,\qquad y^2=6(1-x),\qquad
 v_*=216x(1-x).
$$

Their differences from the boundary maximum are $x-1-\tfrac12\log x$, zero at $x_*$ and negative at $1-x_*$. No maximum has $s=0$ by differentiation. Hence outside fixed small neighborhoods of
$$
 (k=0,\ s=\sqrt{v_*}),\qquad
 (k=1,\ y_1=y_*,\ s=6y_* x_*)
 \tag{7}
$$
and their simultaneous negatives there is a fixed exponential loss from the common maximum. Here a second separated eigenvalue cannot tend to zero, since $\delta$ is fixed. At these points $v_*/b^2$ is respectively $1,x_*$. Thus the conditional tag estimates in §2 distinguish precisely these neighborhoods, choosing them sufficiently small.

## 5. Relative asymptotics at the two points

Take small fixed open intervals in (7). We first calculate the positive-trace neighborhoods. For $k=0$ take $a=c$, $q=0$, $Y=0$; for $k=1$ write $y=y_1$ and take $a=c-w^2$, $q=1/y$, $Y=y^3$. In the latter case the cross differences have product
$(\sqrt n\,y)^{d-1}\det(I-qG_D/\sqrt n)$
exactly, since $y>\delta$. The following calculation is uniform for $y$ sufficiently close to $y_*$.

Choose the positive tilt $h$ near its limiting value so that
$$
 K_h(a,h,q)+Y=1/h .
$$
This is stationary in the $h$ direction of the corresponding $S_i$ (for $k=0$ we call this tilt $g$ in §1). The derivative in the equation is $K_{hh}+1/h^2$ with positive limit. Put $s_0=K_h$. Under the probability law tilted and normalized as in (3), the variable $\sqrt n(s-s_0)$ tends to a centered normal with variance $v_*$. Indeed its log mgf at fixed real $t$ is
$$
 n\{K(a,h+t/\sqrt n,q)-K(a,h,q)-t s_0/\sqrt n\}+o(1)
 \longrightarrow v_*t^2/2 .
$$
This uses the full $o(1)$ remainder in (3), not its derivative. We may take the $y$ interval small enough that $s_0$ lies strictly inside the chosen $s$ interval with a fixed margin.

For the positive neighborhood, multiply the tilted integrand by the moment and undo the tilt. The part depending on $s$ after taking out its value at $s_0$ is
$$
 \exp(n[\log(1+h(s-s_0))-h(s-s_0)]) .
$$
It is bounded by one, and on compact sets of the centered variable converges to the Gaussian test with exponent $-h_{\rm lim}^2 t^2/2$ along subsequences where $h$ converges. Thus the bulk integral of $(Y+s)^n$ times the determinant, restricted to the neighborhood, is
$$
 (1+o(1))\frac{\exp\{n(K(a,h,q)+hY-\log h-1)\}}{\sqrt{1+v_*h^2}} .
 \tag{8}
$$
The argument along every convergent parameter subsequence gives the stated uniformity.

Including both signs in the first case gives
$$
 U_{\rm spec}=(\sqrt2+o(1))\exp(n S_0(g)).
 \tag{9}
$$
For one outlier, the prefactor before integrating $dy$ including both signs is, by Stirling,
$$
 2d\,n^{d/2} Z_{d-1}/Z_d
 =(1+o(1))\sqrt{d/(2\pi)}
 \exp\left\{\tfrac d2(1+\log(n/d))\right\}.
$$
Here $y^{d-1}=\exp(naw\log y)$ stays **inside** the action. Substituting (8) gives the reduced action $S_1(h(y),y)$. At the limiting critical point its second derivative is
$$
 S_{1,yy}-S_{1,yh}^2/S_{1,hh}
 =6hy-1/2-\frac{9y^4}{v_*+1/h^2}
 =-\frac{1-2x_*}{1+x_*}<0 .
$$
Thus there is a unique nearby maximizing stationary point, varying smoothly with $w,c$ by the implicit function theorem. On a small fixed interval the reduced curvature stays strictly negative and the third derivative is bounded, so ordinary Laplace integration is uniform (rescale by $\sqrt n$ about that point and dominate by a Gaussian). Since $v_*h^2\to x_*$ at the maximizer, (8) gives
$$
 L_{\rm spec}=(1+o(1))\sqrt{\frac{d}{n(1-2x_*)}}
 \exp\left\{nS_1(h,y)+\tfrac d2(1+\log(n/d))\right\}
 \tag{10}
$$
evaluated at the perturbed stationary point.

Both (9) and (10) have the common limiting log rate of §4. It now follows that $U=U_{\rm spec}(1+o(1))$ and $L=L_{\rm spec}(1+o(1))$ at integer $d$. In detail, by (6) the two neighborhoods exhaust the total up to exponential loss. By (2) and its bounds the two tag sums differ from these spectral contributions by an exponentially small fraction of the total (choose $\beta$ below both trace neighborhoods and the small-trace rate strictly below the common rate). By §2 the analogous comparison holds for the combinatorial split. Both errors are negligible relative to **either** contribution since the log rates agree. This justifies identification without subtracting two nearly equal estimates.

## 6. Interpolation and the center

Each logarithm of a combinatorial sum is convex in $\log z$, being a log sum of exponentials. The log approximants (9), (10) with $d=z$ and their $o(1)$ removed have second derivatives $O(n)$ in $\log z$ near the crossing. Indeed $w$ is fixed for differentiation, the stationary parameters are smooth near their limiting values and $d\log n=O(n)$. In a unit interval $[j,j+1]$ for $z\sim c_*n^{2/3}$, bound each true log above by the chord at those two integer arguments on the logarithmic axis, and below by the extrapolated chord from $j-1,j$. The extrapolation factors are bounded. Each line agrees with the corresponding smooth expression to $o(1)+O(n/j^2)=o(1)$ by Taylor and the integer estimates. Thus (9), (10) hold for the real sums with the same accuracy.

In particular the log ratio $\log(L/U)$ equals $nE+o(1)$ at the stationary parameters for every $c\to c_*$. Here $\log(n/d)=T/3-\log c$, $\log(d/n)=\log c-T/3$, and replacing $c$ by $c_*$ only in the order-one log prefactor costs $o(1)$. At $w=0$, $Q(V_0,0)=0$. In the first row of $J$ the only nonzero entry is
$$
 36 c_*^3(h_*^2-g_*^2)=-3(1-x_*)/2,
$$
since the two actions are stationary. The other principal block is nonsingular by the positive tilt derivatives and nonzero reduced curvature. This proves that (1) is well-defined. It also gives $[T]P_1=c_*/[9(1-x_*)]$ directly.

Treat $w$ and $wT$ as two small independent variables in $Q$ (write $w^3T=w^2(wT)$). Analytic implicit expansion gives precisely (1), with degrees at most $j$ and remainder $O(w^4(1+T)^4)=o(1/n)$ at the actual $T$. At the proposed value of $u$ the log ratio therefore tends to zero, since the stationary parameters vary smoothly and the reduced derivative in $u$ stays bounded. At $u$ displaced by $\pm\epsilon/n$ that ratio in logs tends to $\mp 3(1-x_*)\epsilon/2$. Strict monotonicity of the weight ratio and arbitrary fixed $\epsilon>0$ give the required $o(n^{-1})$ error through all even sizes.

## References

1. X. Zhang and Z. Cui, [proposal #2489](https://github.com/OpenRSI-Foundation/physics-commons/issues/2489), [connected estimate](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/bec3c23dd6b145346e03acd467f4d2f4b86c0091/foam/connected.md), [phase estimates](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/bec3c23dd6b145346e03acd467f4d2f4b86c0091/foam/phase.md). We use the exponential separation, not the proposed displacement estimate.
2. Y. V. Fyodorov, [The N-channel white-noise Schrödinger operator in all three Dyson classes, I](https://arxiv.org/abs/2611.21067v1), Appendix E, (E4), for the twisted triangle interpretation. For fixed compact arguments see J. Ji, R. Li, G.-L. Zhou and W. Liu, [Vertex counts in random twisted triangle gluings](https://doi.org/10.5281/zenodo.25154526), Theorem 1.1.
3. I. Dumitriu and A. Edelman, [Matrix Models for Beta Ensembles](https://arxiv.org/abs/math-ph/0206043), (1)–(2), Theorem 2.1.
4. A. Saumard and J. A. Wellner, [Log-Concavity and Strong Log-Concavity: a review](https://arxiv.org/abs/1404.5886v1), Proposition 10.1(b).
