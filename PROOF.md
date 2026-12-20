# A fast cooling threshold after a warm overshoot in a three-box Atlantic circulation model

*PC-3870. Mathematical and computational result, 20 December 2026.*

## 1. Result

**Yes, in an established reduced ocean model with a specified joint temperature and freshwater path.** In the Alkhayuon et al. three-box reduction we start at a strong cold equilibrium, raise the forcing for 200 model years, and hold it high for 390. The Atlantic overturning at this time is 7.579 Sv, below both the original 10.381 Sv and the warm equilibrium 8.839 Sv. Holding the warm forcing would produce recovery toward the warm equilibrium. Now reverse exactly the same forcing path over a time $d$ measured in thousands of model years, then hold the cold forcing forever.

There is just one critical duration, enclosed by
$$
 223.8818119 < 1000d_* < 223.8818121
 \qquad\text{model years}.                                      \tag{1}
$$
Every shorter positive duration converges to the off equilibrium, a reversed circulation of about $-8.834$ Sv. Every longer one converges to the strong equilibrium. At equality the final orbit approaches the intervening saddle. For example, 200 years gives loss and 250 years gives recovery. The difference is decided at positive flow and may take a long time to become visible. The strong steady state is stable at every intermediate forcing, including on the rise.

This is a model-level existence result. We specify a forcing scenario using thermal contrasts from two published calibrations. All volumes, exchanges and response coefficients stay at one calibration. The rates in (1) resolve the mathematics of this experiment and have no claimed geophysical precision. This work does not estimate a safety limit for the actual ocean or require the same outcome under a freshwater-only reversal. Sections 5 and 6 give the dependence on the initial salinities and on a class of bounded salinity-flux fluctuations.

![Two drawdown trajectories and the certified threshold band](output/figure.png)

**Figure 1.** The left curves illustrate two rates from the same warm state by ordinary Runge–Kutta integration. The right dots show the certified thresholds at eleven coherent pulse amplitudes with the other perturbations zero. Monotonicity certifies recovery in the upper shaded steps and reversal in the lower ones. The remaining band shows the resolution between sampled amplitudes.

## 2. Model and protocol

We use the three-box reduction of [Alkhayuon et al. (2019)](https://arxiv.org/abs/1901.10111v2), equations (6), (8), (9) and Tables 3–6. For freshwater coefficients, total salt and the time convention we follow [Ritchie et al. (2023)](https://doi.org/10.5194/esd-14-669-2023), Appendix A4 and the accompanying [MATLAB implementation](https://github.com/hassanalkhayuon/rtippingreview/blob/main/BoxModel_2DH_IVP.m). Write
$$
 x=1000(S_N-.035),\qquad y=1000(S_T-.035)
$$
for the North Atlantic and tropical salinity deviations in parts per thousand. The other variable is the Indo-Pacific deviation $I$. Southern and bottom deviations are fixed at $S=-.573$, $B=-.462$. Volumes in $10^{17}$ cubic metres are $V_N=.3683$, $V_T=.5418$, $V_I=1.486$, $V_S=.6097$, $V_B=9.925$. Solving the salt constraint with total $4.4735\times10^{16}$ gives
$$
 I=(-.2932919-V_N x-V_T y)/V_I,\qquad
 Z=.36 S+.64 I-y=z_0+z_x x+z_y y .
$$
One unit of time is $3.15\times10^{10}$ seconds or 1000 model years. One Sverdrup (Sv) is $10^6$ cubic metres per second.

**Path.** Let $s=0$ label the warm endpoint and $s=1$ the cold endpoint. We use the doubled and preindustrial thermal parameters in Tables 6 and 4 respectively and connect them by
$$
 T_S=7.919-3.146s,\quad T_0=3.870-1.220s,\quad
 \Delta=T_S-T_0=4.049-1.926s,\quad H_o=.34-.24s .
$$
Temperatures are in degrees Celsius and $H_o$ is the freshwater hosing control in Sv. Both prescribed temperatures decrease during the return, with larger cooling in the south. This imposes an actual change in the density head. The model has no prognostic atmosphere. One may label the forcing by a concentration multiple $2-s$ with the above prescribed thermal response. Only the two temperatures and freshwater fluxes enter the equations. We chose the linear interpolation, the two hosing endpoints and the overshoot history. The cold end uses the preindustrial temperatures while retaining the doubled-run box volumes, salt inventory and other coefficients, so it is a controlled hybrid experiment.

Write $k=1.762$, $j=1.872$, $c_N=.315/V_N$, $c_T=.315/V_T$. Define
$$
 q=\frac{16.2[.12\Delta+.79(x-S)]}{1+16.2\cdot .12\cdot .22}
   =a(x-x_c),\qquad x_c=S-.12\Delta/.79 ,
$$
where $a=q_x$ is constant. The freshwater terms in the salt equations are
$$
 F=35(.486+.1311H_o+A),\qquad R=35(-.997+.6961H_o).
$$
We use the tropical flux as implemented in the cited code. The companion Indo-Pacific and southern fluxes in Sv are $-.754-.5646H_o-A$ and $1.265-.2626H_o$, so the four fluxes sum to zero. In the main experiment $A=0$. The optional anomaly $A$ in §5 exchanges freshwater between the North Atlantic and Indo-Pacific boxes.

With dots denoting physical model time, the two right sides are
$$
\begin{aligned}
 \dot x=f&=c_N\{k(y-x)-F+
       \begin{cases}q(y-x)&q\ge0,\\-q(B-x)&q<0,\end{cases}\}\,,\\
 \dot y=g&=c_T\{k(x-y)+j(S-y)-R+
       \begin{cases}q Z&q\ge0,\\-q(x-y)&q<0.\end{cases}\}
\end{aligned}                                                     \tag{2}
$$
The field is continuous and locally Lipschitz in the state at flow reversal. It depends on forcing levels. No forcing derivative enters (2).

**History.** Start from the strong equilibrium at $s=1$. Decrease $s$ linearly to zero in time $.2$, hold there for $.39$ and name the resulting state $(x_0,y_0)$. For the return set $s=t/d$ in elapsed time $0\le t\le d$. Then set $s=1$ permanently. The same point and path are used for all $d>0$. The rise ends near $(.149852,1.348819)$ and the warm plateau ends within
$$
 -.342582747<x_0<-.342582746,\qquad 1.649364834<y_0<1.649364835 .
$$
One way to see why the speed matters is to freeze these salinities. The instantaneous northward salt supply $(k+q)(y-x)$ would drop from about 18.61 to 13.38 across the full return. At the same time $F$ would only drop from 18.57 to 17.47. Rapid cooling can therefore leave northern salinity falling despite the freshwater relief. The weakened circulation then transports less salt. During a slower return the tropical and northern salinities can adjust. The basin calculation below proves the lasting effect.

## 3. Frozen equilibria and a slow-return bound

For fixed controls write $f=\alpha(x)(y-N(x))$, $g=b(x)(P(x)-y)$ with positive coefficients. In particular
$$
\begin{array}{c|cc}
 &q\ge0&q<0\\ \hline
 \alpha/c_N & k+q & k\\
 N & x+F/(k+q) & x+[F+q(B-x)]/k\\
 b/c_T & k+j-z_y q & k+j-q\\
 bP/c_T & kx+jS-R+q(z_0+z_x x) &(k-q)x+jS-R
\end{array}                                                       \tag{3}
$$
All claims in this paragraph take $A=0$. To count equilibria, substitute $y=N(x)$ and write $g(x,N(x))/c_T$ times $k+q$ or $k$ as a cubic in $q$ or $r=-q$ respectively. Put $G_0=j(S-x_c)-R$, $G_1=z_0+(z_x+z_y)x_c-j/a$, $G_2=(z_x+z_y)/a$ and $C_0=kG_0-(k+j)F$. In ascending powers the coefficients are
$$
\begin{aligned}
 q\ge0\quad &(C_0,\ G_0+kG_1+z_yF,\ G_1+kG_2,\ G_2),\\
 r\ge0\quad &(C_0,\ kj/a-F+(k+j)(B-x_c),\ B-x_c+(k+j)/a,\ 1/a).
\end{aligned}
$$
Each is affine in $s$. At both ends the sign patterns are $-++-$ and $--++$. The first cubic is positive at 4 and 8 and negative at 11. These rational tests, reproduced in [portrait.py](portrait.py), apply throughout the path. Descartes' rule thus gives two simple positive-flow roots, one in $(0,4)$ and the strong one in $(8,11)$, and a simple reversed-flow root. The derivative of $g(x,N(x))$ is $-\det D(f,g)/\alpha$, so the smaller positive-flow equilibrium is a saddle.

**An invariant family.** Let $e(s)$ be the strong equilibrium and use displacements $(X,Y)$ from it. The following ellipses have constant radius in a varying metric,
$$
 E_s(X,Y)=|(.844X,Y+hX)|,\qquad h=.826-.36s,\qquad E_s\le r_0=.133 .
$$
On their boundaries the certificate in [verify.cpp](verify.cpp) proves that the derivative of $E_s^2/(2r_0^2)$ is less than $-.833$ at frozen controls and less than $-.0968$ for $\dot s=1/5$, even allowing the anomalies of §5. Flow is always above $7.42$ Sv on the ellipses and in their interiors. For a frozen unperturbed system the same first bound holds for the linearized term alone. Since (2) is quadratic there, the normalized radial derivative at radius $r$ is affine in $r$ after division by $2r^2$ in the squared norm derivative. This proves strict contraction toward the strong equilibrium throughout the unperturbed frozen ellipse, in particular stability and convergence. For each frozen perturbed forcing a direct sign bracket and Jacobian test in the same program separately verify a stable equilibrium with $q>8$.

The return starts inside the warm ellipse, at distance below $.120$ without perturbation and below $.122$ with the initial errors allowed below. By affinity in $\dot s$ the boundary points inward whenever $0\le\dot s\le1/5$. Every return with $d\ge5$ therefore ends in the cold ellipse and recovers. The moving estimate only concerns that leg. The preceding rise and hold are enclosed separately.

## 4. A basin test for infinite final time

Here $s=1$, $A=0$. Write $x_-, x_b, x_+$ for the off, saddle and on abscissae respectively. The following rational brackets follow from the cubics, with ordinates from (3).

| State | $x$ interval | $y$ interval | $q$ in Sv |
|---|---|---|---|
| Off | $(-1.880993,-1.880992)$ | $(.91867,.91869)$ | $(-8.83433,-8.83431)$ |
| Saddle | $(-.850320,-.850319)$ | $(7.21157,7.21162)$ | $(.40483,.40485)$ |
| On | $(.262614,.262615)$ | $(1.70116,1.70117)$ | $(10.38138,10.38140)$ |

Put $v=y-N(x)$, rescale time by the positive multiplier $\alpha$ so that $d\tau=\alpha\,dt$, and use primes for $\tau$ derivatives in the next system,
$$
 x'=v,\qquad v'=-G(x)-D(x)v,\qquad
 G=\frac b\alpha(N-P),\qquad D=\frac b\alpha+N_x .                  \tag{4}
$$
On each branch the energy $v^2/2+\int^x G(z)\,dz$ has derivative $-D v^2$. The energy is continuous at $x_c$. The sign facts below follow by substitution in (3) and are also checked in [portrait.py](portrait.py).

* The half-plane $y\le8.5$ is positively invariant. Indeed $P(x_c)<8.21$ and $P$ decreases for $x\ge x_c$ by its quadratic-over-linear formula. On the left $P$ is a weighted average of $x$ and $S-R/j$ with the weight of $x$ increasing as $x$ decreases. Since $N(x_c)>9$, a trajectory in this half-plane entering $x\le x_c$ cannot return. On that side $N_x>0$, $D>0$, and $G$ is negative below $x_-$ and positive above it. Its potential grows without bound as $x\to-\infty$. Thus the orbit is trapped in a compact region and converges to the off state. Indeed any invariant limit set with constant energy must have $v=0$ and $G=0$.
* On the positive branch $G$ has signs $+,-,+$ on the three intervals cut by $x_b,x_+$. The convex function $N$ decreases up to $x_+$, and $b/\alpha$ decreases to $-z_yV_N/V_T$. Hence $D<0$ on $[x_c,x_b]$ and $D>0$ on $[0,\infty)$ by the endpoint estimates in the script. A trajectory crossing $x_b$ to the left with $v<0$ reaches $x_c$ in finite time since then $v'<0$ on the intervening strip.

**Recovery after a turn.** In $x_b<x<x_+$ a trajectory with $v>0$ keeps that sign until it reaches $x_+$ or converges to the on state, since $v'>0$ at $v=0$ there. The same alternatives hold after an interior turn from negative $v$. If initially $y\le7.22$ then $y$ stays below this ceiling in the strip because $P(x)\le P(x_b)<7.22$. Thus any first rightward crossing of $x_+$ has $0<v<6$. Bounded monotone motion in $x$ that stays in the strip must approach an equilibrium. Indeed $y$ remains bounded by (3), and a limit set with constant $x$ must have $v=G=0$.

We justify that all crossings with $0<v\le6$ recover. Follow the reference orbit starting at $(x_+,v=6)$. An enclosure on $0\le t\le .4$ gives $x>.0248$ throughout and at its end $x<.036<x_+$ with $v>0$. Thus it has a right maximum, a leftward crossing and then a left minimum at positive $x$. Within either open half-plane $v>0$ or $v<0$ trajectories are graphs over $x$ and cannot intersect by uniqueness. A smaller launch speed stays below the reference graph on its rightward leg and turns no farther right. On the leftward leg its velocity lies above the descending reference graph and it turns no farther left. At every stage asymptotic convergence to $x_+$ already gives the desired conclusion. The turns on the outer sides are transversal in $v$ because $G\ne0$ there. These comparisons also show a descending graph cannot continue through the abscissa of the reference minimum with negative velocity. After a positive left minimum, the energy is below its potential value at zero, so the trajectory stays in $x>0$. The potential grows without bound to the right and $D>0$ throughout, proving convergence.

This comparison includes starts with $x_+\le x<.4$ and $1.75<y<2.7$. In that interval $N<1.75$, $P>1.5$, $b/\alpha<1$ and $N_x<1$. In particular $0\le G<1$ and $0<D<2$. Along the ascending reference graph, $d(v^2/2)/dx=-G-Dv\ge-13$ until $.4$, so $v>5$ there. The indicated starts have positive velocity below that graph.

**Separator.** The right-hand stable branch of the saddle starts with $v<0$ and $y<y_b=N(x_b)$, by (4) and $N_x<0$. In $x_b<x<x_+$ with $v<0$ we have $g>0$ because $y<N<P$. Follow the branch backward. Its $x$ increases, $y$ decreases, and at $v=0$ the backward vector points into $v<0$. It reaches $y=7$ with
$$
 -.850320 < x < -.8435 .
$$
Indeed $N(-.8435)<7$ and this portion can have no other limiting equilibrium. From this bracket the validated graph integration of §6 continues the decreasing graph $x=\Sigma(y)$ down to $y=1.5$ with $g>0$, $q>0$, $x<.26$. The same direction argument keeps it in the strip.

For $-.8<x<x_+$ and $1.5<y<2.7$ the complete test is
$$
 H=x-\Sigma(y),\qquad
 H<0\Rightarrow\text{off},\quad H=0\Rightarrow\text{saddle},\quad
 H>0\Rightarrow\text{on}.                                      \tag{5}
$$
To the left of the graph $v<0$ since $N$ decreases. Before leaving the strip such a point cannot turn, and it cannot reach $y_b$ there without crossing the graph. A monotone limiting approach to the saddle would put it on the stable manifold. It therefore crosses $x_b$ leftward. To the right, any point with $v<0$ cannot cross $x_b$ while $y<y_b$ without intersecting the graph, and $v<0$ in the strip itself implies $y<y_b$. It must turn or recover. The recovery comparison finishes the test. For starts to the right of $x_+$ in the preceding paragraph the sign in (5) is positive as well. These regions and the cold ellipse suffice for every final state used below.

## 5. Fluctuations, threshold sensitivity and probability

Allow the starting point $(x_0+\delta_x,y_0+\delta_y)$ with $|\delta_x|,|\delta_y|\le.0005$. During the return only, add
$$
 A(s)=4s(1-s)[\xi+\eta(s)],\qquad |\xi|\le.005,\quad
 \|\eta\|_\infty\le.0001                                      \tag{6}
$$
in Sv. Here $\eta$ can be any bounded measurable profile. Each realization is fixed as a function of normalized progress $s$ when comparing durations or differentiating in other parameters. Thus the external path is identical for all durations, as is the perturbation profile in progress coordinates. The perturbation vanishes at both ends. This is a model of a coherent fluctuation of random amplitude plus a smaller time-dependent residual. It does not impose a fixed physical decorrelation time or describe indefinite forcing after the return.

For **every** such realization and initial perturbation there is exactly one separating duration, with the same ordering as in §1. The following enclosures are for zero initial perturbations and $\eta=0$. Rates at the baseline threshold are $.86027533$ degrees Celsius of thermal contrast and $.10719942$ Sv of hosing reduction per century, obtained as $.1926/d_*$ and $.024/d_*$.

| $\xi$ in Sv | $1000d_*$ in years | $\xi$ in Sv | $1000d_*$ in years |
|---|---:|---|---:|
| $-.005$ | $(192.8768,192.8769)$ | $.001$ | $(230.9699,230.9700)$ |
| $-.004$ | $(198.5344,198.5345)$ | $.002$ | $(238.3896,238.3897)$ |
| $-.003$ | $(204.4500,204.4501)$ | $.003$ | $(246.1576,246.1577)$ |
| $-.002$ | $(210.6369,210.6370)$ | $.004$ | $(254.2911,254.2912)$ |
| $-.001$ | $(217.1092,217.1093)$ | $.005$ | $(262.8081,262.8082)$ |

At each crossing the derivative of $H$ at the end of the ramp with respect to its duration, initial $x$, initial $y$ and coherent amplitude satisfies
$$
 H_d>.56788,\quad H_{x_0}>2.45105,\quad H_{y_0}>1.57046,\quad H_\xi<-6.94719 .
$$
Hence each partial derivative of $d_*$ is $-H_i/H_d$. Either increased starting salinity lowers the required duration for recovery, and greater freshwater input raises it. At the unperturbed crossing the respective derivative intervals in thousands of years per part per thousand or per Sv are
$$
 (-2.106891,-2.106890),\qquad(-1.421935,-1.421933),\qquad
 (6.927706,6.927708).
$$
For example a $.001$ Sv additional pulse amplitude shifts the threshold by about 6.93 years to first order. Changes in either starting salinity are balanced through the algebraic Indo-Pacific inventory. The reduction has no independent stratification variable.

These statements also specify the loss probability for any distribution within (6). Conditional on a baseline initial state and zero residual, if $\xi$ is uniform on $[-.005,.005]$, then the threshold quantile at probability $p$ is $1000d_*(-.005+.010p)$ years. The table and (1) therefore give all deciles and the endpoints. At any fixed duration the loss probability is the probability that the random threshold exceeds that duration. Atoms at equality are counted separately. No independence assumption is needed for this last statement. The theorem is pathwise, so one can also couple different experiments through a common normalized profile. If a new profile is chosen separately at every duration, the monotone comparison no longer follows.

## 6. Verification of the finite inequalities

The two companion programs are [portrait.py](portrait.py) and [verify.cpp](verify.cpp). Run the former with Python assertions enabled and the latter using [build.sh](build.sh). The algebraic checks use rational numbers. The flow checks require IEEE binary64, nearest rounding, no fast-math reassociation and no contraction of arithmetic into fused operations. Interval addition, multiplication, reciprocal and square root use outward enlargement by the next representable number. Inputs to certified inequalities are rational enclosures, dyadic numbers, or outward-expanded decimals. The proposed polynomial coefficients, mesh choices and tube sizes may be ordinary floating-point numbers because each proposal is checked independently.

**Frozen and moving checks.** For each of 2048 equal $s$ intervals, bracket $x_+$ by signs of $g(x,N(x))$ and require positive determinant, which identifies the upper root. Sharpen the interval from the midpoint root bracket and the implicit derivative $e'=-J^{-1}(f_s,g_s)^t$ with $J=D_{x,y}(f,g)$. The independent perturbed bracket uses $x_+$ widened by $.035$, the shifted $N$ with (6), and verifies $q>8$, positive determinant and negative trace. In the nominal ellipse let $(u,v)$ traverse the unit circle, put $X=u/.844$, $Y=v-hX$, $l=.844u+hv$, and evaluate at $e+r_0(X,Y)$. The normalized derivative is
$$
\begin{aligned}
 &(l,v)J(X,Y)^t+r_0 a X\{l c_N(Y-X)+v c_T(z_x X+z_yY)\}\\
 &\qquad -\dot s\,[l e_x'+v(e_y'+.36r_0 X)]/r_0 -35 c_N l A/r_0 .
\end{aligned}
$$
The code checks the linear term, then both endpoints $\dot s=0,1/5$ with the full anomaly bound. Four quarter-turn rotations of $((1-t^2),2t)/(1+t^2)$ over $[-27/64,27/64]$, each split into 512 equal intervals, cover the unit circle since $\tan(\pi/8)<27/64$.

**Step lemma.** Rescale a step to $0\le u\le1$. Suppose the norm $R$ of the error about a polynomial obeys $D^+R\le\lambda R+\epsilon$ in a candidate tube, with $\lambda<1$, $\epsilon\ge0$. For a merely measurable input take the inequality almost everywhere. The endpoint bound is
$$
 R(1)\le
 \begin{cases}R(0)/(1-\lambda)+\epsilon,&\lambda<0,\\
 [R(0)+\epsilon]/(1-\lambda),&0\le\lambda<1 .
 \end{cases}
$$
This follows by comparison with the exact scalar exponential solution. That solution is monotone between endpoints, so strict inclusion of the initial error and the endpoint bound inside the tube proves continuation throughout. This is the function called nextR.

**Separating curve.** For $y=y_i-hu$ integrate $dx/du=-hf/g$ at the final controls. The polynomial $p$ of degree 9 begins at the midpoint of the starting enclosure. Bound its residual by summing the absolute coefficient bounds of $p'g+hf$ evaluated polynomially on $(p,y)$ and dividing by a positive lower bound on $g$ in the tube. All terms through degree 26 are included. For the logarithmic derivative use $-h(f_xg-g_x f)/g^2$, bounding its numerator by a centered form with derivative $f_{xx}g-g_{xx}f$. The preceding step lemma on a mesh of spacing $1/2048$ gives a graph atlas. A last partial step handles either endpoint of a requested $y$ interval, with monotonicity determining the order. In particular
$$
 -.459895101<\Sigma(2.375)<-.459895099,\qquad
 -.365622942<\Sigma(2)<-.365622940 .
$$

**Physical trajectories and derivatives.** Use a normalized ramp parameter $s$ on the return and write $L$ for the two-vector in (2). The normalized equation is $z'=dL(z,s)$. In all validated steps $q>0$, so this field is polynomial in state and nominal forcing. The polynomial generator uses midpoint data and degree 9. For the state and the four tangents independently, bound the nominal defect by the sum of norms of all coefficient intervals up to degree 18. These are coefficients of the derivative of the proposed polynomial minus the proposed differential equation over a unit step. The fixed norm is $|T(X,Y)|$ with $T(X,Y)=(7X/8,Y+X/2)$. For a normalized step of length $h$ the scalar coefficient $\lambda$ is bounded by the largest eigenvalue of the symmetric part of $hdTJT^{-1}$ throughout the candidate state tube. This follows by differentiating the squared error norm and averaging the Jacobian on the segment. The positive square-root term in the two-by-two eigenvalue formula only needs an upper bound because $hd\ge0$.

For clarity let $p$ be the proposed state, $E$ its true error, $d_c$ the nominal duration and $L_c$ the field at the central anomaly. Let $b=L-L_c$ be the interval forcing discrepancy. In addition to the nominal state defect, the added forcing to enclose is
$$
 h[(d-d_c)L_c(p)+d b] .
$$
For a proposed tangent $V$ the term multiplying its own error is the same true Jacobian as for the state. For all four tangents the further discrepancy divided by $h$ includes
$$
 d[J(p+E)-J(p)]V+(d-d_c)J(p)V .
$$
For the duration tangent add $L_c(p+E)-L_c(p)+b$. For the amplitude tangent add $(d-d_c)\partial_\xi L$. The two starting-coordinate tangents have no additional term. Since $J$ is affine in the state, the program encloses the exact differences by first and second degree expressions in $E$. The amplitude derivative is computed with the normalized residual fixed. On the rise and hold the same state verification is used with reversed or constant $s$ and zero anomaly.

**Exhaustion of all durations.** Split $[-.005,.005]$ into 20 closed amplitude intervals. Each is enlarged for the residual in the state estimates. For interval midpoint $m$ the program chooses a proposed transition window about $.224+6.93m+158m^2$, extending $.017$ to the left and $.020$ to the right. These proposals serve only to partition the domain. Each window is split into 64 intervals. The tangent check with 128 steps gives the strict derivative signs of §5 throughout, including the window endpoints. All endpoint states in these windows are in the strip of (5). The remaining two duration intervals in $[0,5]$ are bisected until the state tube certifies the required sign in (5), the extra recovery region or membership in the cold ellipse. The code includes $d=0$ by continuity of the normalized return map. There are 479 certified loss intervals and 2459 recovery intervals. The closed covers overlap at both window endpoints, so the strictly increasing test in each window has exactly one zero. The slow bound of §3 completes the duration axis. The eleven tabulated thresholds including the baseline are tightened by individually verified bisection. No finite-time transport cutoff is used in this classification.

## 7. Relation to previous results

Alkhayuon et al., Figure 14, give an instructive opposite ordering under a freshwater-only path in these equations. With their parameters, a fall time of 310 years recovers and 320 years tips. Figure 15 also exhibits sensitivity to the rise. Ritchie et al., Figure 4, study rate effects from changing freshwater forcing. Their [public implementation](https://doi.org/10.5281/zenodo.7920243) fixes the thermal contrast in that experiment. The previous [PC-3870 calculation](https://github.com/OpenRSI-Foundation/physics-commons/issues/3204) studies an idealized two-box switch with a prescribed thermal lag. Our equations retain the established advective salt balance and smoothly varying density head. The computed warm history, moving stable branch and final separatrix together supply a positive example for a specific joint reversal. The ordering relies on a relative cooling of the south and the associated change of thermal contrast, which deserves separate examination in ocean circulation models with prognostic temperatures.
