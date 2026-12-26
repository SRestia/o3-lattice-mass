# Appendix H. The finite shift determined by the actual observations

[Back to the main text](main.md) · [B. Finite tori and bulk coefficients](appendix-B.md) · [D. Free kernels](appendix-D.md) · [E. Spherical heat strips](appendix-E.md)

## 1 A common matched solution and a square torus with a fixed number of steps

This appendix proves the deduction of (X) from (IV) in the main text. Take $L,H$ and the matching range as given in the main text. We make the estimates simultaneously over every representation allowed for each $\beta$ and over all solutions satisfying (IV) and
$$
 |b-\beta|+\beta|r-1|+\max_i|c_i-\beta|\le C_L.
$$
Let $M=F,B$ stand for the flat reference and the heat loop, respectively. Below $M$ does not denote a window length. Use the microscopic cell as the horizontal unit. Each segment of a heat strip has time length $r/b$, and the vertical interaction strength is $br$. Let $K_i^M(s)$, $i=x,t$, be the spherical directional stiffnesses after the initial resetting has been included and $s$ further observations have been made. Denote the bare values by
$$
 a_x^F=a_t^F=\beta,\qquad a_x^B=b/r,\quad a_t^B=br.
$$
Fix a positive integer $s$ (different from the temperature offset of the main text) and set
$$
 d=L^s,\quad m=\text{the smallest number not less than }(\log\beta)^6\text{ that is a power of two},\qquad
 n=md,\quad p=2\pi/m,\qquad g=\beta^{-1/2}.
$$
Here $g$ is a common expansion parameter. Constants with subscript $s$ may depend on the fixed $s,L$ and on the common range width. The notation $o_{\beta;s}(1)$ means convergence to zero for fixed $s$, uniformly over all the above representations and all solutions. In the first $s$ steps we always have $H_{N-h}=\beta+O_s(\log\beta)$ and $K_i^M(h)=\beta+O_s(1)$. The latter follows from the bounded change per step and the width of the bare range. The precision of each spherical observation is $\beta+O_s(1)$. We always convert the real variable back to the original $v$, so the observation precision in input units is multiplied by $R_{N-h}^2$. The initial real precision in those units is $R_N^{-2}(\beta+O_s(1))$, and $R_{N-h}^2/R_N^2=1+O_s(1/\beta)$. Hence each real observation precision is also $\beta+O_s(1)$.

Perform the first $s$ steps on a square torus without a seam. The side lengths are successively $mL^{s-h}$. Whole blocks can be laid out at every step. The ownership margins and the windows $O_L(\log^2\beta)$ are smaller than any preassigned fixed fraction of the period at each level, so for sufficiently large $\beta$ the short-lift condition of Appendix B holds at every level. Use exactly the same observation precisions, truncations, corrections and bulk table as in the original matched trajectory. The proof in Appendix B requires only the current and the next period. It does not require that this test torus can be tiled for another $N-s$ levels. Therefore $K_i^M(s)$ **is exactly** the number used in (IV). Winding records still stay on the torus and do not take part in the extraction. Specifically, for $0\le h\le s$ the two computations at step $h$ read the same level index $N-h$ and keep the original $R_{N-h}$ and $H_{N-h}$. The initial level is not reset by $s$. The initial values agree by the bulk extraction of Appendix E §8. If the bulk tables agree up to $h<s$, then the observation precisions at the next step and the per-anchor operations on the covering lattice are the same. By Appendix B (4) and (12), the long records of each of the two tori remain in the actual terms and in bounded counterterms and cannot change the common low-order part. Hence the bulk tables after resetting still agree, and the claim follows by induction.

Label the sites of each level by the center $X$ of their microscopic block, and take the two tests $h(X)=\cos(pX_i/d),\sin(pX_i/d)$. Use the same definition along the continuous horizontal coordinate in a heat strip. Let $R(\phi)$ be the rotation of the $12$ plane. At all sites of the last level take $v=0,\ q=R(g\eta h)e_1$, and set all last-level integers to zero. The interval of real representatives has zero in its interior. Denote by $P_s(h,\eta)$ the actual density relative to the probability area of the last level and Lebesgue measure in the real coordinate. We compute
$$
 Y_s^M=\frac{-1}{g^2m^2p^2}\sum_{h=\cos,\sin}
        \left.\partial_\eta^2\log P_s(h,\eta)\right|_{\eta=0}.           \tag{H1}
$$
Constant density factors are irrelevant. The local logarithmic derivative is defined through ratios, and §3 proves that the denominator is nonzero.

## 2 The retained representation and a common harmonic reference

Let $\mathfrak Q_{M,s}(a_x,a_t;\mathbf c;p)$ be the value at $pe_i$, divided by $p^2$, of the harmonic last-level precision symbol with microscopic precision $a$ and successive spherical observation precisions $\mathbf c=(c^{(0)},\ldots,c^{(s-1)})$. For the heat strip use $a_x(-\partial_x^2)+a_tD_t$ and sample at integer points, or first perform the Schur elimination of Appendix D on the bridges between endpoints. Here $D_j$ denotes the positive difference Laplacian with multiplier $4\sin^2(k_j/2)$. Fourier elimination of the periodized full kernel gives exactly the harmonic response in (H1) on this finite period, because the squares of the two tests sum to one. Denote by $\mathfrak Q_0^M$ the value when all precisions equal $\beta$. It still depends on $s,p$, and each of the two models uses its own reference.

Take $a,\mathbf c$, after division by $\beta$, in a fixed compact positive range near one. Combine the nonprincipal aliases of each step and the observation noise into $R$. After removal of the center phase of the principal frequency, the last-level symbol can be written as
$$
 \frac{D(p)}{|\widehat W(p)|^2+D(p)R(p)},\qquad
 D(p)=d^2K_{\rm mic}(pe_i/d).
$$
$K_{\rm mic}$ contains the microscopic stiffnesses, and $W$ is the product of the samplings over the levels, with $\widehat W(0)=1$ and even after centering. The observation noise enters $R$ only through each $1/c^{(h)}$ times the squared norm of the subsequent sampling rows. For fixed $s$ the nonprincipal terms are analytic in a neighborhood of the origin. For the heat strip one may first use the endpoint Schur kernel. Hence $D(p)=a_i p^2+O_s(\beta p^4)$ and $R=O_s(1/\beta)$, and these estimates hold for derivatives of fixed order in the normalized parameters. Dividing by $p^2$ gives
$$
 \mathfrak Q_{M,s}=a_i+O_s(\beta p^2),\quad
 \partial_{a_j}\mathfrak Q_{M,s}=\mathbf1_{i=j}+O_s(p^2),\quad
 \partial_{c^{(h)}}\mathfrak Q_{M,s}=O_s(p^2).                           \tag{H2}
$$
Specifically, the derivative of the symbol with respect to $R$ is $-D^2/(|\widehat W|^2+DR)^2=O_s(\beta^2 p^4)$, whereas $\partial_{c^{(h)}}R=O_s(\beta^{-2})$. The principal variation of $D$ with the shape is accounted for by $a_i$, and the rest still has a zero of fourth order. Here we use the full kernel of each of the two models separately. One may not replace $\mathfrak Q_0^M$ alone by $\beta$, because $\beta p^2$ diverges.

Near a constant field all masks are open and the covering equals one. The spherical rotation test acts only on spherical terms, and the second derivatives of the higher-degree canonical slots vanish. For two displacements $a,b'$ the test product in a quadratic slot gives
$$
 \cos(p(a_i-b'_i))-\cos(pa_i)-\cos(pb'_i)+1
 =p^2a_i b'_i+O(p^4(|a|+|b'|)^4).
$$
The affine correction cancels the principal term, and the exponential path moments make the quotient $O_s(p^2)$. Folded paths satisfy the same formula. The regular error, including winding terms, contributes at most $C_s H_{N-s}^{-2.05}t_{N-s}^{-2}p^{-2}=o_{\beta;s}(1)$ to the quotient. The error from the truncated stiffness form is at most $C_s\beta p^{-2}e^{-c_L M_{N-s}}=o_{\beta;s}(1)$. The full kernel of the retained stiffness form has its free history recomputed at the **current** shape, that is, $a=K^M(s)$ in the above formula and every $c^{(h)}=\sqrt{K_x^M(s)K_t^M(s)}$. These may differ from the successive precisions of the actual observations. Both are at distance at most $C_s$ from $\beta$, so the mean value formula with (H2) gives
$$
 Y_s^M-\mathfrak Q_0^M=K_i^M(s)-\beta+o_{\beta;s}(1).                   \tag{H3}
$$
For the actual joint harmonic integral use instead $a=a^M$ and the actual $\mathbf c$ at each level. The same mean value formula gives
$$
 \mathfrak Q_{M,s}(a^M;\mathbf c;p)-\mathfrak Q_0^M
       =a_i^M-\beta+O_s(p^2).                                          \tag{H4}
$$
In these two lines only precision changes of size $O_s(1)$ are multiplied by $O_s(p^2)$. The harmonic part of the real field is independent and does not contribute to the spherical test.

## 3 Finite-volume expansion of the actual integral

### 3.1 Tails and a smooth version

Fix the last level directly in the original microscopic torus with its $s$ levels of normalized observations. At first differentiate only the spherical target of the last observation. The median point of the input, the fallback branch and the bad blocks do not change with the target, and the output integers of adjacent flat blocks are determined by the fitted sheets. In the remaining cases, when the last-level targets are close to a constant field and the real lifts are close to zero, the integer of shortest quotient distance is uniquely zero. We thus obtain a smooth density on an open neighborhood of the last level. The first two $\eta$ derivatives cost at most a factor $C_s\beta^C m^C$ times the total variation bound. The retained representation is at least twice continuously differentiable in this neighborhood. Thus, even if the original identity is at first known only almost everywhere, it can be identified pointwise on the required sheet.

First extract the constant given by the maximum of the microscopic action, and write $D_*=(\log\beta)^K$ with a fixed $K>20$. Require the transported distance of every microscopic edge and the actual observation noise at every level to be $\le gD_*$, and the dyadic quantity $N$ of the four-dimensional driver of every heat path to be $\le D_*$. The distances may use $v$ or its equivalent $R_{N-h}v$. The fixed factor changes only the constants below. If any condition fails, the total absolute value of the integral, together with its first two derivatives at zero, is at most
$$
 \exp\{-c_sD_*^2+C_s m^2\log\beta\}.                                   \tag{H5}
$$

For the flat reference use the chord energy and the real Gaussian, drop the flatness restriction where necessary, and carry out geometric Gaussian sums edge by edge. For the horizontal edges of the heat strip use the simultaneous decay in the endpoints and in large drivers given by Appendix E (E.2). For a specified large vertical edge, use the inequality
$1-\Re(e^{i\Delta v}q\cdot q')\ge c(|\Delta v|^2+|q-q'|^2)$ on the principal sheet $|\Delta v|\le\pi/2$, together with the bound $\le CgN$ on the distance of the actual path from its endpoints. After multiplication by $br$ the loss integrated along the path is at least
$$
 c\beta r_e^2-C(N_1^2+N_2^2).
$$
Here $r_e$ is the length of the endpoint edge in that column. Take a small fixed fraction of this inequality, absorb the two copies of $N^2$ by (E.2), and retain the Gaussian sum over the horizontal integers. After removal of the constant, each remaining vertical edge has modulus at most one. Every observation, even in the fallback case, is still a normalized spherical chord Gaussian and a real Gaussian. For the first $s-1$ levels drop the subsequent restrictions on the output integers and integrate with the conditional probabilities given the input. At the last level the target is fixed. First use the density bound $\le C_s g^{-3}$ per site. The real noise summed over a congruence class also has a tail of the same type. If a large noise is specified, it suffices to keep the Gaussian tail at the corresponding position. The total number of sites is $O_s(m^2)$, and the union bound and the above derivative loss are included in (H5).

Under these conditions, the smallness of the microscopic edges excludes curvature. The sum of the absolute real differences around a cycle is $\le C_s mgD_*=o(1)$, so the winding numbers are zero. Each block has diameter $O_s(gD_*)$ and takes its value in the normalized-mean branch, and differences between adjacent blocks are of the same order. Pass upward level by level and then anchor downward from the constant field at the last level. The sites of all levels can then be taken at distance at most $C_s gD_*$ from $(e_1,0)$, with all integers zero on this sheet. The microscopic real linear phase telescopes exactly in time. Choose a smooth cutoff using only the integrated **endpoint and level variables**, equal to one where all integers vanish and the above distance bounds hold, and zero outside twice these bounds. For the rest of the integral use (H5). In choosing the cutoff we do not require derivatives of the driver or of any discontinuous decision.

### 3.2 The corotating transformation and the horizontal heat measure

At all levels and along the horizontal paths put
$$
 q=\big(\sqrt{1-z^2}\cos(u+\epsilon h),
         \sqrt{1-z^2}\sin(u+\epsilon h),z\big),\qquad \epsilon=g\eta .
$$
The spherical area element is $du\,dz$. The variables $u,z,v$ are scaled by $g$, and all three fluctuations vanish at the last level. In this appendix $z$ is the third coordinate of the sphere. The change of variables for paths first uses global rotations, and only at the end are these coordinates used on small paths. In the horizontal direction of the heat strip write $\sigma^2=r/b$ and $Aq=e_3\times q$. After removal of the rotation angle, the heat measure acquires in its negative logarithm the additional term
$$
 \frac1{\sigma^2}
 \left(\epsilon\int h'(x)(Aq)\cdot\circ dq+
       \frac{\epsilon^2}{2}\int h'(x)^2|Aq|^2\,dx\right).
 \tag{H6}
$$
The $q$ on the right-hand side here is the path with the rotation angle removed. In the chart $(Aq)\cdot dq=(1-z^2)\,du$ and $|Aq|^2=1-z^2$.

We give the proof conditionally on the path. Let $dX$ denote the three-dimensional rotational driver. The deterministic rotation change of variables in Appendix E §1.2 gives the additional density
$$
 \exp\{-\epsilon\sigma^{-1}\int h'\,dX_3
            -\epsilon^2(2\sigma^2)^{-1}\int (h')^2\,dx\}.
$$
Let $dU=q\cdot dX$, adjoin an independent scalar Brownian motion $B_0$, and put $dY=dX\times q+q\,dB_0$. This orthogonal stochastic integral makes $(Y,U)$ a standard four-dimensional Brownian motion. The Itô equation $dq=\sigma(I-qq^\mathsf t)dY-\sigma^2 q\,dx$ has strong uniqueness on the sphere, so for a given starting point $U$ is independent of the physical path. From
$$
 dX_3=\sigma^{-1}(Aq)\cdot\circ dq+z\,dU
$$
(the Stratonovich correction vanishes by antisymmetry), conditional integration over $U$ gives (H6). This identity first holds on sets of endpoints and is then disintegrated with respect to the endpoints. All microscopic vertices are integrated, so the almost-everywhere endpoint identity on each segment suffices. Closing up the loop does not require prescribing equal values at the two ends of the same segment. In fact $n>2$. Even in the presence of the real lift and the signs, constant rotations commute with the minus sign.

The first two derivatives can be computed after the change of variables. For fixed endpoints, $\sigma^{-1}\int h'(Aq)\cdot\circ dq$ is the conditional mean of $\int h'\,dX_3$ given the physical path. Integration by parts with a deterministic integrand bounds the modulus of the latter random variable by $\le C_s N$, so Jensen's inequality and (E.2) give arbitrary fixed moments and small exponential moments of the former. By one application of Cauchy–Schwarz, its joint occurrence with $N>D_*$ still has a tail of type (H5). When a derivative falls on an endpoint cutoff, some endpoint must have left the inner plateau, and by §3.1 at least one guard with a smaller fixed multiple fails. The relevant margin can be retained by a second application of Cauchy–Schwarz, or for large vertical edges by using only a smaller fraction of the above loss. The derivatives cost at most a multiplicative fixed polynomial in $\beta,m$. Hence the derivatives of the cutoff can be dropped, and large drivers can be excluded again after differentiating at zero following the change of variables. Repeated use of moments of fixed order does not change the conclusion of (H5).

### 3.3 Small-ball expansion and remainder

For small paths of the heat strip use the endpoint change of variables of Appendix E (E.4), retaining the bridge and endpoint values in the full stabilizer direction. The small parameter there is $b^{-1/2}$, that is, the $g$ of this section times a normalizing ratio. Take the profile radius here to be a sufficiently large fixed multiple of $D_*$. Since $gD_*\to0$, the analytic construction remains valid. On a common sheet each path is, to first order, the endpoint interpolation plus $\sigma$ times a standard bridge, and the stabilizer is independent at order zero. The tangential frame along the sphere can be chosen smoothly in a fixed small chart. All expansions in $g$ treat the ratios of the actual precisions to $\beta$ as fixed constants and allow these to vary with $\beta$ afterwards.

To make explicit that the stochastic integral in (H6) can also be expanded in this way, put $V_j(q)=e_j\times q$ on a unit segment. For any smooth time coefficient times an analytic one-form $F$ in the chart, take for adjacent endpoints $a,b'$
$$
 \sigma(F_a V_j)(q_a)\,X_{ab'}^j+
 \sigma^2 V_i(F_a V_j)(q_a)\,\mathbb X_{ab'}^{ij}
$$
and sum over repeated indices. By the second-level concatenation in Appendix E and the first-order expansion of the path, the error caused by one bisection is
$\le C(\rho^3|b'-a|^{3\nu}+\rho|b'-a|^{1+\nu})$, where
$\rho$ controls the scaled driver and the other small inputs, and $\nu>1/3$. The first term comes from expanding $F V_j$ to first order, after cancellation with the second-level cross term. The second comes from the time variation. The sums over levels converge and are uniformly analytic in a smaller complex ball. The polygonal limit and piecewise Itô summation give the same Stratonovich integral. In particular, $\int h'z^2\circ du$ is of degree at least three, and $h'$ and its one further derivative both carry $O_s(p)$. The bridge plus linear drift in the endpoint change of variables is controlled in the same way by Appendix E §1.1, so there are analytic remainders of fixed order in both external derivatives of (H6).

At zero external angle the joint Gaussian is the microscopic Dirichlet energy plus the weighted sum of all $\|f_{j+1}-Qf_j\|^2$, with $f_s=0$, the weights being the actual positive ratios and the three physical components being independent. The microscopic energy of the heat strip is the sum of the squares of the continuous horizontal derivative and the vertical difference, and observations use only integer horizontal coordinates. For fixed $s$, even if one keeps only the microscopic edges inside each last-level block and the observations of the levels within it, the endpoint matrix already has a positive lower bound. For the discrete model this is a finite matrix. Zero energy makes the whole block constant, and $Q1=1$ then carries this to the last level, giving zero. For the heat strip keep in each block the $d-1$ horizontal unit segments from the leftmost to the rightmost site and the vertical energy inside the block, where $d=L^s\ge2$. After minimization over the bridges the Schur complement likewise has no null vector. Each block yields its own finite endpoint matrix. Compactness of the parameters gives a uniform $c_s$, and piecewise linear interpolation gives the upper bound for the full matrix. For the remaining bridges of the heat strip, the precision blocks of the whitened variables are $I+\ell^2D_t/(\pi l)^2$, $l\ge1$, with $\ell$ near one. The sum of the logarithms of the determinants has the bound $C_s\sum_l l^{-2}$ per row. Let $Z_0$ be the harmonic integral at zero external angle including all constants. The endpoint matrix of dimension $O_s(m^2)$ and the normalization factors of a fixed power per site give
$$
 e^{-C_sm^2\log\beta}\le Z_0\le e^{C_sm^2\log\beta}.
$$
In this Gaussian law the variance of every endpoint is bounded. Given the endpoints, the bridge mean is the endpoint interpolation plus a linear correction with sine coefficients $O_s(l^{-3})$, and the square root in the whitening of the centered bridge differs from the identity by $O_s(l^{-2})$. After multiplication by the bridge coefficient $1/(\pi l)$, the first derivatives are absolutely summable, so the $C^1$ norm of the correction has a uniform sub-Gaussian tail (use the bound on Gaussian moment roots for each mode and then the triangle inequality). The bridge-tail and drift estimates of Appendix E give a sub-Gaussian tail for $N$ on each row. Conversely, if the endpoints, bridges and stabilizers all lie within a small fixed multiple of $D_*$, the inverse map of (E.4) recovers the plateaus of all small-field guards. Hence the relative error made by removing these guards from Gaussian moments of finite order is smaller than any power.

Expand the local negative logarithms beyond the harmonic part, and their two $\eta$ derivatives, to $g^2$. The remainder is at most $g^3\operatorname{poly}_s(D_*)$. In terms with an explicit $g^{-2}$ first take the numerator to fourth degree, and take $\log J_*$ directly to second degree. The external derivatives of the harmonic part are only polynomials of bounded degree. Add all local remainders and exponentiate. Since $g\operatorname{poly}_s(D_*,m)=o(1)$, the error for the integral and its two derivatives relative to $Z_0$ is still $g^3\operatorname{poly}_s(D_*,m)$. Using (H5) and extracting the same constant in the numerator and the denominator, we obtain $P_s(h,0)/Z_0=1+o_{\beta;s}(1)$. Thus for a complex-valued density as well one may divide power series and take logarithmic derivatives. The coefficient of the first power of $g$ is odd under the simultaneous change of sign of all scaled variables and $\eta$, because each noise or relative variable carries one factor $g$, the explicit $g^{-2}$ is unchanged, and the endpoint Jacobian is also expanded homogeneously in the analytic inputs. The integral of its second external derivative vanishes. Since $m^2p^2=4\pi^2$, the remainder in (H1) is $o_{\beta;s}(1)$.

## 4 Second-order coefficients after corotation

To control sums over positions, assign microscopic positions to all microscopic endpoints and to the observation variables of all levels. Appendix D gives exponential row and column moments of the endpoint Schur kernel. The joint precision matrix has the uniform spectral gap of §3.3, and conjugation by the exponential weight $e^{c_s\operatorname{dist}}$ in the distance to a point introduces an operator perturbation $O_s(c_s)$. A fixed contour around the spectrum yields exponential row and column moments of the inverse and of the inverse square root. Generate the endpoints from independent white noise by the inverse square root. In the bridge mean correction and the square root correction, $(I+\ell^2D_t/(\pi l)^2)^{-1}$ and its positive square root minus the identity have exponential row sums in time of size $O_s(l^{-2})$, because $4\ell^2/\pi^2<1$. Hence in any fixed moment, removing the independent sources beyond distance $R$ from a local vertex causes an error $O_s(e^{-c_s R})$ in the endpoints and in the $C^1$ corrections of the bridges. The uncorrected independent bridge itself lies only on its own row. By the concatenation bound of §3.2 and the analytic expansion of Appendix E, the local polynomial vertices themselves have the same errors in fixed moments. Parameter derivatives satisfy the same bounds on the same slightly larger range.

Hence the sum per anchor of connected cumulants of fixed order, and any fixed position moment of it, is bounded by $C_s$. Remove the longest edge of the minimal spanning tree of the vertices. If its length is $r_*$, truncate the sources of each vertex at $r_*/4$. Independence of the two groups makes the connected quantity vanish, and by multilinearity and Hölder's inequality the original value is at most $C_s e^{-c_s r_*}$. The number of vertices is fixed, so locating them in terms of $r_*$ costs only a fixed power. After truncation to a small fraction of the period, the local random variables in the periodic and infinite volumes can use the same sources. The folding remainder of the kernel is also exponentially small. The difference of the cumulants is $O_s(e^{-c_s m})$ per anchor and still vanishes after division by $p^2$.

Let $S$ be the transformed integrand in negative-logarithm form, including the path or bridge densities and the observations. Write
$$
 S|_{\eta=0}=S_2+gS_3+g^2 S_4+\cdots,\quad
 \partial_\eta S|_0=A_0+gA_1+g^2 A_2+\cdots,\quad
 \partial_\eta^2 S|_0=E_0+gE_1+g^2 E_2+\cdots .
$$
Normalizations independent of the fields are omitted. $S_2$ is the joint constrained Gaussian. When computing with relative parameters of constant order, the actual bare and observation precisions may first be regarded as independent fixed ratios, which are then sent to one.

The following four points are the key to the simplification from cumulants of all orders to a determinant computation.

* $A_0$ is a linear term and is $O_s(p^2)$. On the microscopic edges sum $\Delta h\,\Delta u$ by parts over the period to obtain a second difference. For the horizontal heat paths integration by parts in (H6) gives $h''$. On blocks $h_{\rm parent}-Qh_{\rm child}=O_s(p^2)$ because $Q$ preserves centers. Both $A_1,A_2$ are $O_s(p)$, since every angle difference gives at least one difference. If the bridge expansion contains higher-order corrections beyond the leading term of $u/g$, their products with the first derivative of the harmonic part also give only $O_s(p^2)$ after integration by parts.
* $E_0$ is a constant. $E_1$ vanishes for the Wilson terms and for the observations, by the symmetries $u\mapsto-u,\ h\mapsto-h$ and $z\mapsto-z$. The quadratic term in (H6) also has no term linear in $z$. In the vertical direction of the heat strip the only candidate is a constant multiple of $i\sum_t\int (\Delta_t h)^2\Delta_t(v/g)\,dx$. The sum of $(\Delta_t h)^2$ over the two tests is a constant independent of position, so $E_1=0$ after addition. This cancellation is carried out before pairing with $S_3$.
* The second external derivative of the negative logarithm of the integral is $\langle E\rangle-\operatorname{cum}(A,A)$. The second term is bilinear, and no complex conjugate may be taken. After expansion to $g^2$, besides $\langle E_2\rangle_2-\operatorname{cum}_2(A_1,A_1)$ the only possible terms are the connected term of $E_1,S_3$ and the groups of degrees
$(A_0,A_2),(A_0,A_1,S_3),(A_0,A_0,S_4),(A_0,A_0,S_3,S_3)$.
The first term has been cancelled, and the last four are at most $O_s(p^3)$ per anchor. The subscript 2 denotes the joint Gaussian. After division by $m^2p^2$ only the two terms mentioned first survive.
* In these two terms every factor $h$ appears as a relative difference or a derivative. Each relative difference can be replaced by the linear slope at its anchor. For two anchors at separation $r$ the slopes are then made equal, with an error of at most $C_s p^2(1+|r|)$, and the corresponding moments of the connected sum are finite. The squares of the slopes of the two tests sum to $(p/d)^2$. We may therefore use the **microscopic unit slope** directly at each local vertex and divide the total by $(md)^2$ at the end. Here we use only a local linearization. We do not place a global nonperiodic function on the seam-free square torus.

At local unit slope the first-order angular current on a microscopic edge is a constant times a difference and sums to zero. The linear current of a horizontal heat path is an endpoint difference and also cancels. The vertical imaginary linear current in the real variable has only a constant coefficient times $\Delta_t v$ and telescopes in the same way. On this great circle the normalized-mean observation takes exactly the center of the parent block, so the mismatch is zero. Thus $E_2$ and $A_1$ are given only by the quadratic terms in the fluctuations of the physical action. More specifically, if the physical slope is $\delta=g\eta$ and the scaled fluctuation variables are $X$, write the quadratic term as $\tfrac12 X^*(\mathcal K+\delta V+\delta^2 W)X$. This gives $A_1=X^*VX/2$ and $E_2=X^*WX$. Coordinate corrections of second or higher order in the paths, when multiplied by the linear current, have already disappeared by summation by parts. The area and endpoint inversion factors do not contain the external angle, and the drift in (H6) has been counted separately. For the heat strip $X$ includes the first-order paths between endpoints, and the remaining stabilizer direction does not enter these two vertices at this order. By the formula for Gaussian second moments, the quantity sought is exactly the coefficient of the joint Gaussian precision with respect to the microscopic slope
$$
 \frac{1}{n^2}[\delta^2]\log\det\mathcal K(\delta).
 \tag{H7}
$$
The notation $[\delta^2]$ denotes a power series coefficient. The $1/2$ in front of the Gaussian logarithm cancels the $2$ of the second derivative. For the heat strip take only this order's coefficient of the relative determinant. Its trace formula converges absolutely in Section 5, and one may also first work with finitely many modes. Since the harmonic slope has no first-order stationarity error, no low-temperature limit at a fixed nonzero $\delta$ has been taken in any actual integral.

So far the relative parameters at each level have been kept at their actual values. After summation and division by $m^2p^2$, the remainders containing $A_0$ are $O_s(p)$, and the derivatives of the other terms with respect to each precision ratio have the same two factors $p$ in the above moment bounds per anchor. Hence within this second-order coefficient all precision ratios can be replaced by one with error $O_s(\beta^{-1})$. Denote the resulting limit of (H7) by $A_i^M(s)$. Then (H1)–(H4) give
$$
 K_i^M(s)-a_i^M=A_i^M(s)+o_{\beta;s}(1).                             \tag{H8}
$$
Here $O_s(p)$, the error in the precision ratios, the guard tails and $g\operatorname{poly}_s(D_*,m)$ are all controlled uniformly by the range width. In particular, the matched solution need not be continuous in $\beta$ or have any limit of constant order given in advance.

## 5 Traces of the constrained Gaussian and observation noise

Put
$$
 D_i=4\sin^2(k_i/2),\qquad \lambda_F=D_x+D_t,\qquad
 \lambda_B=k_x^2+D_t .
$$
Both momentum integrals $\int_F,\int_B$ are divided by $(2\pi)^2$. The first is over $[-\pi,\pi)^2$ and the second over $\mathbb R\times[-\pi,\pi)$. Let $C_M$ be the covariance of a single microscopic component with $s$ levels of observations and the last level fixed at zero. Below $\mathrm{tr}$ denotes the trace divided by the microscopic area, evaluated in the periodic limit.

**Microscopic precision.** For one Wilson edge in direction $i$, the change of the precision relative to zero slope is $(\cos\delta-1)D_i$ on $u$ and $2(\cos\delta-1)$ on $z$. This is obtained by expanding
$1-\sqrt{1-z_y^2}\sqrt{1-z_x^2}\cos(\delta+\Delta u)-z_yz_x$. In the horizontal direction of the heat strip (H6) gives only $-\delta^2$ on $z$. In the vertical direction of the heat strip, multiplication by $e^{\pm i\Delta v}$ gives the same change on $z$ as in the discrete case, and the change of the $(u,v)$ block is
$$
  D_t\begin{pmatrix}
   \cos\delta-1 & \pm i\sin\delta\\
   \pm i\sin\delta&\cos\delta-1
  \end{pmatrix}.
$$
The sign does not affect the squared term. The observation precision has no first-order change in $\delta$, so from
$[\delta^2]\log\det(K+\delta V+\delta^2 W)
 =\operatorname{Tr}(K^{-1}W)-\tfrac12\operatorname{Tr}(K^{-1}V K^{-1}V)$
we obtain the part of (H7) coming from the microscopic precision
$$
 \begin{array}{ll}
 F,i &-\mathrm{tr}\, C_F-\tfrac12\mathrm{tr}(C_F D_i),\\
 B,x &-\mathrm{tr}\, C_B,\\
 B,t &-\mathrm{tr}\, C_B-\mathrm{tr}(C_B D_t)
                         +\mathrm{tr}(C_B D_t C_B D_t).
 \end{array}
 \tag{H9}
$$
The last positive sign comes from $i^2=-1$. The real lift and the sphere have the same covariance in the zero-slope limit. The computation does not require $C_M$ to be invariant under translations by one microscopic step.

**Elimination of the observations.** At level $h$, $0\le h<s$, use the child lattice spacing as the unit, let $a$ be the displacement within the block and $Q(a)$ the weight. Put
$c_h(\delta)=\sum_a Q(a)\cos(\delta L^h a_i)$.
Projecting the spherical mean onto the two unit tangent directions at the parent site and dividing by the length of the mean, we obtain the exactly linearized observation rows
$$
 Q_h^\parallel(a;\delta)=Q(a)\frac{\cos(\delta L^h a_i)}{c_h(\delta)},\qquad
 Q_h^\perp(a;\delta)=\frac{Q(a)}{c_h(\delta)} .
 \tag{H10}
$$
The row of the real lift does not change. Fix one tangent direction. The observation noises at the different levels are independent Gaussians of variance one. Let $R(\delta)$ be the single row obtained by composing the $s$ corresponding observation rows, and let $\tau(\delta)$ be the variance of the noise propagated to the last level. The supports of different parents are disjoint, so
$$
 \tau(\delta)=\sum_{j=0}^{s-1}\prod_{h=j+1}^{s-1}
                    \|Q_h(\cdot;\delta)\|_2^2 .
$$
Write $R=R(0),\ \tau=\tau(0),\ \alpha=\sum Q(a)^2<1$. We have
$1\le\tau\le(1-\alpha)^{-1},\ \|R\|_2^2=\alpha^s,\ \sum R=1$.
Let a dot denote $d^{-2}[\delta^2]$. From $\sum_{h<s}L^{2h}/d^2\le 1/(L^2-1)$ we get
$$
 |\dot R(x)|\le C_L R(x),\qquad |\dot\tau|\le C_L.
 \tag{H11}
$$
The normalized Gaussian kernel at the sites of each level only shifts the mean, and its normalization factor does not contain $\delta$. Hence, when the first $s-1$ observation variables are integrated out, the entire factor produced by fixing the last level at zero is the density at zero with variance $\tau(\delta)$ and mean $R(\delta) f$. Here $f$ denotes the microscopic field.

**One rank-one correction for each last-level momentum.** Take $\xi\in[-\pi,\pi)^2$ and let $k=(\xi+2\pi j)/d$, where $j\in\mathbb Z^2$ runs through all aliases in the momentum domain of the corresponding model. Write
$$
 f_M(k)=1/\lambda_M(k),\quad
 a_M(k)=d^{-1}\widehat R(k),\quad
 S_M=\tau+\sum_k|a_M(k)|^2 f_M(k),\quad
 T_M=\sum_k|a_M(k)|^2 f_M(k)^2 .
$$
When the horizontal coordinate is continuous, $\widehat R$ repeats with period $2\pi$ in its horizontal coordinate, because observations sample only at integers. The coordinates of the row are measured from the origin at some child site, which does not affect the modulus. The factor $d^{-1}$ of the normalized Fourier basis comes from the square root of the ratio of the microscopic and last-level areas. Below we may omit the null set $\xi=0$, or first add the same positive number to the microscopic precision and then send it to zero. For $\xi\ne0$ we have
$$
 C_M=\operatorname{diag}(f_M)-
                 \frac{f_M a_M^* a_M f_M}{S_M}.
 \tag{H12}
$$
The formula for a continuous horizontal coordinate is obtained by conditioning the independent Gaussian Fourier coefficients on the sampled linear functional, and $\sum f_B$ is finite for every nonzero $\xi$. (H12) is a positive operator. Its trace on each fiber, multiplied by $d^{-2}$ and averaged over $\xi$ with normalized measure, is $\mathrm{tr}$. Once $s$ is fixed, the constrained covariance has the uniform upper bound corresponding to the spectral gap. The trace over high horizontal frequencies of the heat strip can be controlled by $C_B\le\operatorname{diag}(f_B)$. This also shows that in the periodic limit the single fiber $\xi=0$ has no weight.

For $\mathrm{tr}(C_M D_i)$ (for $B$ only $i=t$ is needed), $D_i^{1/2}C_M D_i^{1/2}$ is a positive contraction, and its difference from the free value is a positive operator of rank at most one or the negative of such an operator, so the loss in the trace does not exceed one. The loss in the trace of the square is at most two, as follows from $\operatorname{Tr}(P^2-Q^2)=\operatorname{Tr}((P-Q)(P+Q))$. Hence in all terms of (H9) containing $D_i$ one may insert the unconstrained propagator with error $O(d^{-2})$.

For the propagator terms without derivatives one must **subtract first**. Fold the heat-strip aliases by $k_x\bmod 2\pi$ back into the momentum domain of $F$. On the common representatives
$$
 f_B-f_F=O(1),\qquad
 f_B^2-f_F^2=O(f_B+f_F).
$$
The sums over the other horizontal aliases and of their squares are both $O(1)$. The discrete Parseval identity gives, for every $\xi$,
$d^{-2}\sum_{k\in F}|\widehat R(k)|^2=\alpha^s$, and the same quantity for $\dot R$ has the upper bound $C_L\alpha^s$. Thus
$$
 |S_B-S_F|\le C_L\alpha^s,\qquad |T_B-T_F|\le C_L(S_B+S_F).
$$
Moreover $d^{-2}T_M/S_M^2\le C_L$. Precisely, outside the principal alias closest to the origin we have $f_M\le C d^2$, so these aliases contribute at most $C S_M$ to $d^{-2} T_M$. For the principal alias the same holds when $|\xi|\ge c>0$. In the remaining small ball, since $R$ is nonnegative with sum one and support of diameter $O(d)$, $|\widehat R(\xi/d)|\ge1/2$. The required bound then follows from $S_M\ge |a_M|^2 f_M$. Therefore
$$
 d^{-2}\left|T_B/S_B-T_F/S_F\right|
        \le C_L(d^{-2}+\alpha^s),
\quad
 \mathrm{tr}(C_B-C_F)
   =\left(\int_B f_B-\int_F f_F\right)+O_L(d^{-2}+\alpha^s).
 \tag{H13}
$$
Here $\mathrm{tr}(C_B-C_F)$ means the difference of the two normalized traces. In the two integrals on the right-hand side the same neighborhood of the origin is removed before taking the limit.

**Changes of the observation rows themselves.** This term is computed by fixing the microscopic precision and changing only (H10). For each tangent direction and one last-level momentum the variance of the last-level output density is $S_M(\delta)$, so the contribution per microscopic area to (H7) is the normalized $\xi$ average of $\dot S_M/S_M$. The factor $d^{-2}$ is already in the dot notation. By (H11) and the Parseval identity just used,
$$
 |\dot S_B-\dot S_F|\le C_L\alpha^s,\qquad
 |\dot S_M|\le C_L(1+\log d)S_M .
$$
In the second estimate the principal alias is treated by $|\widehat{\dot R}|\le C_L$ and by $|\widehat R|\ge1/2$ in the small ball at the origin.
For the other aliases in the common momentum domain use
$d^{-2} f_M\le C/(1+|j|^2)$
and
$|\widehat R\,\widehat{\dot R}|\le C_L$. The sum up to $|j|\le C d$ is at most $C_L(1+\log d)$. The heat-strip tail left after folding is bounded. Hence
$$
 |\dot S_B/S_B-\dot S_F/S_F|
      \le C_L (1+\log d)\alpha^s .
 \tag{H14}
$$
(H13)–(H14) show that the corrections from the observation noise and the observation rows cannot be dropped individually, but their difference between the two models tends to zero.

## 6 The two finite shifts

Let $J$ be the difference of the integrals of the two propagators with a common cutoff, and let $U,V$ be two scalar integrals. Here $J$ is separate from the one-step parameter $H_j$, and $U,V$ are separate from the half-line functions of Appendix P. Explicitly,
$$
 J=\int_B\frac1{\lambda_B}-\int_F\frac1{\lambda_F},\qquad
 U=\int_B\frac{D_t}{\lambda_B},\qquad
 V=\int_B\frac{D_t^2}{\lambda_B^2}.
$$
With $s$ fixed and $\beta\to\infty$, (H9)–(H14) and $\int_F D_i/\lambda_F=1/2$ give
$$
 \begin{split}
 K_x^B(s)-K_x^F(s)&=b/r-\beta+\tfrac14-J
    +O_L(d^{-2}+(1+\log d)\alpha^s)+o_{\beta;s}(1),\\
 K_t^B(s)-K_t^F(s)&=br-\beta+\tfrac14-J-U+V
    +O_L(d^{-2}+(1+\log d)\alpha^s)+o_{\beta;s}(1).
 \end{split}
 \tag{H15}
$$
Let $a=2|\sin(k_t/2)|$. The normalized integrals of the propagator with continuous horizontal coordinate and of its square are $1/(2a),1/(4a^3)$, respectively, and the integral of the discrete propagator is $1/(a\sqrt{4+a^2})$. The last formula follows from a half-angle substitution. Since the difference at the origin is bounded, one may first fold and then use Fubini's theorem. Hence $U=2/\pi,\ V=1/\pi$, and
$$
 J=\frac1{2\pi}\int_0^{\pi/2}
       \frac{1-(1+\sin^2 y)^{-1/2}}{\sin y}\,dy
   =\frac{\log2}{4\pi}.
$$
For the last step replace $\sin^2 y$ inside the square root by $z\sin^2 y$. The derivative of the integral with respect to $z$ is $1/(2(1+z))$.

Finally take the supremum over all matched solutions for each $\beta$. For one and the same set of bare parameters $(b,r,c_x,c_t)$ we change only the test depth $s$ in the proof and always read the $s$-th coefficient of this trajectory. By (IV) and (H15), for every fixed $s\ge1$,
$$
\begin{split}
 \limsup_{\beta\to\infty}\ \sup_{\text{matched solutions}}
 \max\!\big\{&|b/r-\beta+\tfrac14-J|,\,
              |br-\beta+\tfrac14-J-U+V|\big\}\\
 &\le C_L\rho^s+C_L\big(L^{-2s}+(1+s\log L)\alpha^s\big).
\end{split}
$$
The $C_L$ in both terms is independent of $s$. The left-hand side does not contain $s$, so letting $s\to\infty$ gives zero. Subtraction gives $b(r-r^{-1})=1/\pi+o(1)$. For the average use $b(r+r^{-1})/2=b+O_L(\beta^{-1})$. Thus
$$
 \boxed{\displaystyle
 \beta(r-1)=\frac1{2\pi}+o(1),\qquad
 \beta-b=\frac14-\frac{1+\tfrac12\log 2}{2\pi}+o(1).}
 \tag{X}
$$
This derivation uses only the local retained representation of the same bulk and (IV). It does not differentiate the approximate identity between the two partition functions on the large rectangle, and it does not assume the spectral constant of the heat loop.
