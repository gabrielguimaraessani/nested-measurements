# Exact numerical enclosures

These are the computational conventions for the 478 local examples in Sections 10 and 11. All norms on vectors are Euclidean. The spectral norm of a real symmetric matrix can be bounded above by its maximum absolute row sum. The code uses this row sum at each indicated operator-norm enclosure. All stored model coefficients are interpreted as exact binary rational numbers.

## Inputs and proposals

For each model let $A$ have columns $a_j$ and let $b_j$ be offsets. These are respectively one half of the original W and b arrays. For $t_j=a_j^\top x+b_j$ the hidden profile is $f_j(t)=P_j(t)/(1+t^2)^4$ with coefficients in ascending order. The outputs are $F=f V+d$. A contrast uses one column difference $v$ of V and the associated bias difference. The old two-label witnesses index 478 cases. No assertion about the remaining original input boxes is needed for these new checks.

The proposal generator pulls the two endpoints into the interior, bisects and estimates an orthonormal frame by QR and symmetric diagonalization. The chosen crossing can differ from the earlier one in the same box. In candidates.npz each array has the name model_denominator_digitindex. The first two entries give the two labels. The rest, divided by $T=2^{50}$, store 64 center coordinates, a row-major 64 by 64 frame proposal $A_0$ with normal in column zero, the first row of the reference half Hessian $M$, the 63 ascending tangent eigenvalues of M, and a gradient length proposal $g_0$. The remaining tangent block of M is diagonal. The verifier checks the labels, grid, spectral ordering and frame errors anew.

A single coordinate Newton correction is made in the verifier to refine the center. The proposed center is lifted to grid $T^2$. Using the tabulated contrast and gradient, choose the first largest absolute gradient coordinate and subtract the floor of $T^2$ times the contrast divided by that component. The realized offset in pixel coordinates is the grid offset divided by $T^2$. Every subsequent computation uses this corrected center. Whether the correction improved the residual is irrelevant to soundness. Containment in the clipped box uses the smallest distance to a face after correction.

## Derivatives

The preactivation at the corrected center has denominator $T^3=2^{150}$. With denominator power $k$ the next derivative numerator is
$$
 (1+t^2)P'(t)-2ktP(t).
$$
Using homogeneous evaluation and integer division, tabulate $f,f',f''/2,f'''$ downward at grid $D=2^{132}$. Each scalar error is at most $1/D$. For the fourth derivative, write its exact numerator as $\sum_j c_j t^j$. The binomial expansion gives $|t|^j/(1+t^2)^8\le1/\sqrt{\binom{16}{j}}$. Sum absolute contributions using integer square roots rounded down, with scalar contributions rounded up. This gives a global $M_{4,i}$ for each profile. Write $n_i$ for the rounded-up norm bound on $a_i$.

The loss is binary on each certified ball. Indeed for each of the two selected labels, compare its central logit to every third label. Deduct the sum of the absolute weight differences times a bound for the coordinatewise change from the tabulated central value. For profile i this bound is
$$
 D^{-1}+(|\tilde f'_i|+D^{-1})r_i+
 (|\widetilde{f''_i/2}|+D^{-1})r_i^2+
 (|\tilde f'''_i|+D^{-1})r_i^3/6+M_{4,i}r_i^4/24,\quad r_i=n_i h.
$$
Each term is rounded up. Both margins must be positive. Smaller balls inherit the result.

## Exact reference frame

Let $G$ be the gradient calculated from the tabulated first derivatives in unscaled real units. The reference linear coefficient is $\gamma_*=\|G\|$. The file stores the lower bound $\underline\gamma=\lfloor DT^2\|G\|\rfloor/(DT^2)$ in the gamma column. It is used only to bound the slab width and the displacement of normals.

Set $\eta_0=\|A_0^\top A_0-I\|_{\infty}$ where the matrix norm is maximum absolute row sum. When $\eta_0<1$ the polar orthogonal factor of $A_0$ is within operator distance $\eta_0$ by bounding the singular values. If $\rho$ bounds $\|G/g_0-A_0 e_0\|$, its first column is within $2(\rho+\eta_0)$ of $G/\|G\|$ by normalization. Rotate that column to the latter unit vector in the plane of the two normals, taking the identity if they agree. The operator distance of this rotation to the identity equals the chord length. The resulting exact orthogonal frame $U$ therefore satisfies
$$
 \|U-A_0\|_{\rm op}\le \eta=3\eta_0+2\rho .
$$
The tabulated half Hessian is $H_0=A\,\mathrm{diag}(v_i\widetilde{f_i''/2}) A^\top$. Compare it to $A_0 M A_0^\top$ by integer row sums, then add $\eta(2+\eta)\|M\|_{\infty}$ and $\sum |v_i|n_i^2/D$. This gives $e_2$ bounding the difference between the true central half Hessian and $UMU^\top$. The errors in the constant and first derivative are bounded by $e_0=\sum|v_i|/D$ and $e_1=\sum |v_i|n_i/D$.

## Remainder and nearby crossing

Use the row sums of the following positive semidefinite matrices, taking absolute values entrywise before summing each row.
$$
 A\,\mathrm{diag}(|v_i|n_i(|\tilde f_i'''|+1/D))A^\top/6,
 \qquad A\,\mathrm{diag}(|v_i|n_i^2 M_{4,i})A^\top/24.
$$
The maximum row sums are $e_3,e_4$. The construction follows from $|a_i^\top z|^j\le (n_i h)^{j-2}(a_i^\top z)^2$ for $\|z\|\le h$. Thus $\Delta(h)=\sum_{j=0}^4 e_j h^j$ before accounting for the normal quadratic terms. Write the first row of M as $(c,w^\top)$ and take $J_0=|c|+2\|w\|$ rounded upward. Then all normal quadratic terms cost at most $J_0h|s|$. The verifier stores this number as J. All loss bounds in the last columns of results/thresholds.csv are in units of $10^{-40}$.

For the spectral check set $r=2^{-80}$ around the corrected center. With $L$ the norm of the reference tangent block, check
$$
 |\beta|+\Delta(r)+(L+J_0)r^2<\underline\gamma r.
$$
This gives opposite labels on the two normal endpoints. The error of the true gradient relative to G within this ball is at most
$$
 V=e_1+2(L+J_0+e_2)r+3e_3r^2+4e_4r^3 .
$$
The half Hessian differs from the reference by at most $e_2+3e_3r+6e_4r^2$. For these derivative bounds apply the same rank-one quadratic estimates to the Taylor expansions of the Hessian along the segment, then integrate for the gradient. These estimates do not follow by differentiating a scalar error inequality. Since $V<\underline\gamma$, the normal crossing is unique on that short segment and regular. Rotation to the true normal costs at most $\delta=2V/\underline\gamma$. Conjugating the reference matrix changes it by at most $2(L+J_0)\delta$. The ordered eigenvalue perturbation inequality on the tangent subspace now gives a common error
$$
 \epsilon=e_2+3e_3r+6e_4r^2+2(L+J_0)\delta .
$$
The robust checker rounds this up in units $2^{-50}$. The nearby regular crossing and the center used for the finite balls are distinct mathematical objects.

## Signed derivative bound

The code takes the smaller of the positive bound above and a second rigorous cubic estimate, stored as U in results/constants.csv. This scalar is unrelated to the nested price denoted by the same letter in the paper. Write $d_i=v_i\widetilde f_i'''/6$. The first unfolding of the third Taylor tensor has Gram matrix

$$G_3=A\,\mathrm{diag}(d_i)(A^\top A)^{\circ 2}\mathrm{diag}(d_i)A^\top.$$

Here the square is entrywise. The fourth root of the sum of squares of all entries of $G_3$ bounds the unfolding operator norm. Add the scalar rounding term $\sum_i |v_i| n_i^3/(6D)$. This bounds all unit contractions of the trilinear form. Use the resulting minimum in place of $e_3$ in the nearby crossing test. This use is valid for gradient and Hessian estimates because derivatives are obtained by contraction of the same symmetric multilinear forms with the remaining inputs.

The number of eigenvalues certified away from zero must equal the maximum possible tangent rank, as explained in Section 10. Project away the structural zeros. The state and edge exclusions in Section 11 apply to the remaining enclosed eigenvalues, recorded on the reference grid. Each split uses one pair of counts, first the number of positive measurements and then the number of negative ones. Positive and negative measurements each remove the largest remaining magnitude from their respective lists.

## Supplemental finite-radius calculations

The table examines sharper bounds on the number of measurements needed at finite radius. It is separated from the proof about the ratio of nested leading coefficients. The corrected center is used here. Let $\beta$ denote the tabulated contrast, $L$ the norm of the reference tangent half Hessian, and $J=J_0$. At radius $h$ use

$$
B=|\beta|+L h^2,\qquad S=2B/\underline\gamma,\qquad
E=e_0+h(e_1+h(e_2+h(U+he_4)))+JhS .
$$

The code tests $S<h$ and $E<B$. Given an independent reference width $d_m$, it encloses the best local loss using $m+1$ observations between

$$
 (h^2-S^2)d_m/2-E\quad\text{and}\quad h^2d_m/2+E.
$$

For the upper estimate measure the normal and the prescribed split of eigenvectors. Replace the omitted quadratic by the midpoint of its range on the tangent ball. In the slab $|s|\le S$ the reference error bound is $E$. Outside that slab the score has the sign of $s$ since $(\underline\gamma-Jh)S>B+E-JhS$.

For the lower estimate use the product cylinder $\|u\|\le r$, $|s|\le t$ with $r^2+t^2=h^2$. For a reference contrast $\gamma_*s+F(u)$ whose even part in $u$ is $\beta+Q(u)$, assume $|F|\le B_*$ and $\underline\gamma t\ge2B_*$. Then the worst loss is at least $r^2 d_m/2$. If the kernel contains the normal, use opposite heights. If a tangent fiber chord requires a height difference above $2t$, shorten the chord to reach that difference and use opposite heights. In both cases the margins are at least $B_*\ge r^2 d_m/2$. Otherwise choose a tangent pair with quadratic difference at least $r^2d_m$ by Lemma 2. Reflect both tangent vectors if necessary so the sum of the odd score difference and the prescribed normal difference is nonnegative. Translate both heights equally to balance the margins, clipping the shift at the slab faces if necessary. The saturated endpoint then has margin at least $B_*$ and the other endpoint only improves. Taking $F=\beta+Q$ and $t=S$ gives the lower estimate after subtracting $E$.

For a tighter lower estimate, let $M$ have first row $(c_0,w^\top)$ in the aligned frame. Write $T_3$ for the true third Taylor tensor. Use $a(u)=2w^\top u/\gamma_*$, $A=\alpha h$, with $\alpha$ an upper bound on $2\|w\|/\underline\gamma$. Set

$$
 F(u)=\beta+Q(u)+T_3[u,u,u]-a(u)(\beta+Q(u)),
 \qquad t=\frac{2((1+A)B+Uh^3)}{\underline\gamma}.
$$

When $A<1$ and $t<h$, the difference between the true contrast and $(1+a(u))(\gamma_*s+F(u))$ on the cylinder is bounded in absolute value by

$$
 E_* = e_0+e_1h+e_2h^2+e_4h^4+|c_0|t^2+3Uh^2t+A(Uh^3+AB).
$$

Expand the product and telescope the three replacements of $(u,s)$ by $(u,0)$ in the third Taylor tensor. The even part of $F$ is unchanged. Thus a second lower bound is $(1-A)(h^2-t^2)d_m/2-E_*$. The implementation also uses zero and any valid lower bound for a larger budget on a contained smaller ball. Upper and lower loss bounds are rounded outward in units $10^{-40}$. For factor $f$, a budget fails when its lower estimate times $f$ exceeds the first upper estimate. It suffices when its upper estimate times $f$ is at most the first lower estimate. The old columns use the positive cubic bound only. These are independent-budget thresholds.

## What the archived verifier checks

The full replay generates the binary proposals, then proves bounds using integer and fractional calculations. It matches all 17 shared columns of the earlier certificate file source/baseline.csv. It regenerates 478 paths and 55,951 records of factor, radius and crossing. There are 37 distinct image indices. A record is a deterministic mathematical query. Rates for populations or other networks do not follow.
