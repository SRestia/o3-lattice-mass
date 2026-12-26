# Appendix D. Full-history free kernels, the rectangular first step and positive completion

[Back to the main text](main.md) · [A. Canonical slots and contraction](appendix-A.md) · [E. Spherical heat strips](appendix-E.md) · [K. Local integration and prediction](appendix-K.md)

This appendix gives the scalar free transformation common to the two kinds of initial data. Its starting point is [OpenAI, *Exact mass asymptotics for the two-dimensional O(4) lattice model*, 2026-10-05, Lemma 7.2](https://github.com/openai/math/blob/main/preprints/Exact-mass-asymptotics-for-the-two-dimensional-O4-lattice-model-October-5-2026/exact-mass-o4.pdf). We derive directly below the endpoint rows, matrices and estimates used in this paper, without relying on the nonlinear transformation of that paper. The conclusions include the fine difference bound (D4) for the predictor, the four full-kernel identities (D12) for the energy rows, the truncation and parameter-resetting bounds (D13)–(D17), and the bound (D18) on differences of hole-free principal resolvents. In the matrix computations below, $B,T,P,C$ denote, according to their local definitions, the edge matrix, the edge operator, the predictor and the conditional inverse, respectively. They are distinct from the spherical stiffness, the real-unit ratio, the period and the constants in estimates of the main text. The upper bound $\beta$ for matrix norms in §3 is likewise distinct from the inverse temperature.

Let $L$ be the block side, let $j$ denote the number of steps remaining to the final level, and let $h=N-j$ be the number of steps already taken. Put $J=H_j=H+j(\log L)/(2\pi)$, $M_j=\lceil\log^2 J\rceil$ and $t=(\log J)^{P_0}/\sqrt J$. A prime denotes the output of one step, so $J'=H_{j-1}$, and similarly for $t'$. The stiffness coefficients are
$$
 a=(\mathfrak b/\ell_q,\mathfrak b\ell_q,\mathfrak b\chi/\ell_w,\mathfrak b\chi\ell_w)
$$
and $a/J$ lies in a fixed positive compact set. Each spherical component uses the shape $\ell_q$, and the real component uses $\ell_w$. The flat reference and heat-strip initial data are denoted by $F,B$, respectively. In comparisons $\lambda$ denotes the difference of the stiffnesses on the two sides, and we interpolate along the logarithmic line segment in each component.

**Quantifiers.** Take a slightly enlarged positive compact interval $I=[u^{-1},u]$ containing all admissible shapes and their reciprocals. For all sufficiently large powers of two $L$, both bare initial data, every $h=N-j\ge0$, every $\ell\in I$ and the comparison paths below, the constants $C,c$ depend only on $I$, the fixed sampling function and a prescribed finite number of derivative orders. The constants $C_L,c_L$ may depend on the finally chosen $L$. Each color uses its own shape independently. The letter $B$ is reserved for the edge matrix, the stiffness is denoted by $\mathfrak b$, $T$ is the edge operator, and the real-unit ratio is denoted by $\tau=\sqrt{J'/J}$. Below, $\|\cdot\|$ is the Euclidean operator norm, and a star denotes the analytic continuation of the adjoint at real momentum and real shape. Write
$$
 \mathcal D_\eta=\{p:\ |\Re p_i|\le\pi+\eta,\quad |\Im p_i|\le\eta\}.
$$
"Shrinking the strip" includes the complex neighborhood of the shapes $I$. Each time we shrink only by a fixed positive amount, and the total number of times is fixed. Specifically, if on $\mathcal D_\eta$ and $\operatorname{dist}(\ell,I)\le\eta$ there is an upper bound $D$, and if on the real torus the smallest singular value is $\ge m>0$, then we may pass to $\eta'\le\min(\eta/4,m\eta/(24D))$. By the Cauchy derivative bound $2D/\eta$ in each variable and perturbation of the inverse, the norm of the inverse is at most $2/m$. When this is used for matrix spectra, we perturb in the same way the resolvent on a fixed contour. For the divisions at zeros used here see §3.

## 1 Bare initial data and one-shot expansion of the full history

We use positively oriented integer-site coordinates
$$
 d_i=e^{ik_i}-1,\quad D_i=d_i^*d_i,\quad
 d=(d_1,d_2)^t,\quad c=(-d_2,d_1),\quad E_\ell=\operatorname{diag}(\ell^{-1},\ell).
$$
If time is taken positive in the reverse direction, it suffices to reorient the edge space and its inputs and outputs simultaneously. On the real axis this is a signed lattice shift. The two kinds of initial data are
$$
 K_0^F=d^*E_\ell d,\qquad
 K_0^B=\ell^{-1}D_1+D_2 v^*\mathcal B_\ell(D_2)v,\qquad v=(1,e^{ik_1})^t,
$$
$$
 \mathcal B_\ell(z)=\ell\sum_{m\ge1}
 \frac{J_m^*J_m}{1+\ell^2 z/(\pi m)^2},\qquad
 J_m=\sqrt2\int_0^1\sin(\pi ms)(1-s,s)\,ds .
$$
This is the scalar input of the heat strip for a fully flat straight chain. To identify the formula, let $w$ be the column of vertical differences at the two ends and let $y_m$ be the sine coefficients with zero endpoints. Then the sum of the vertical energy of the $m$-th mode and the horizontal energy with zero endpoints is
$\ell |J_m w+\sqrt z\,y_m|^2+(\pi m)^2|y_m|^2/\ell$, with the common factor one half omitted. Eliminating $y_m$ gives exactly the $m$-th term of the formula above, and on the Fourier side of the straight chain $w=v d_2$ times the site mode. The actual cuts, the determinants and the higher-order remainders are accounted for separately in [Appendix E](appendix-E.md).

The sine Parseval identity gives $\sum J_m^*J_m=\left(\begin{smallmatrix}1/3&1/6\\1/6&1/3\end{smallmatrix}\right)$. Hence for real $0\le z\le4$
$$
 m_{\rm strip} I_2\le \mathcal B_\ell(z)\le (u/2) I_2,\qquad
 m_{\rm strip}=\frac{u^{-1}}{6(1+4u^2/\pi^2)} .
$$
In a fixed small complex neighborhood all denominators have modulus at least $1/2$, and a summable majorant gives a common analytic bound. The two diagonal terms are equal, the cross term is multiplied by $2\cos k_1$, and $v(0)^*\mathcal B_\ell(0)v(0)=\ell$. Therefore both kernels are even in each axis, on the real axis $\kappa_0 |d|^2\le K_0\le u |d|^2$ with $\kappa_0=\min(u^{-1},2m_{\rm strip})$, and at the origin both equal $k^tE_\ell k+O(|k|^4)$, where the quartic bound is uniform in a fixed complex neighborhood.

On $\{0,\ldots,L-1\}^2$ take axiswise product samples about the center $\bar x=((L-1)/2,(L-1)/2)$. The smooth nonnegative even profile function is supported in $[-.14,.14]$ and is positive on $[-.1,.1]$, the variable is $(x_i-\bar x_i)/L$, and normalization gives $b_x$. Set $b(k)=\sum_x b_x e^{ikx}$ and $Qu(Y)=\sum b_x u(LY+x)$. Bounding the normalizing denominator below by the minimum of the profile function on the inner interval, we can fix $L_0,A\ge1$ such that all $L\ge L_0$ satisfy $\max b_x\le A/L^2$ and $L^2\sum b_x^2\le A$. After extension by zero, the total variation of the $a$-th difference along each axis is $\le C_a L^{-a}$, which follows from the integral formula for the $a$-th derivative of the profile function and the size of the support. In what follows we first restrict to
$$
 L\ge L_0,\qquad L\ge A,\qquad L^2\ge 2A,\qquad L\ge4 .
$$

We iterate $(K^+)^{-1}=1+QK^{-1}Q^*$ at nonzero real momenta. Write $m=L^h,\ \xi_\nu=p+2\pi\nu,\ W_r(\xi)=\prod_{j=1}^r b(\xi/L^j)$. The blocks are disjoint, so $QQ^*=(\sum b_x^2)I$. Sampling $r$ times in succession amounts to using on $L^r$ blocks the product probability weight $\beta_z$ with independent digits, and the multiplier is $W_r$. The folded Fourier transform gives
$$
 K_h^{-1}=\sum_{r=0}^{h-1}(\sum b_x^2)^r+
 \sum_{\nu\bmod m}\frac{W_h(\xi_\nu)W_h^*(\xi_\nu)}
 {m^2 K_0(\xi_\nu/m)} .
$$
The folding factor $m^{-2}$ comes from the orthogonality of the $m$ residue classes along each axis. For complex $p$ the same orthogonality gives
$$
 \sum_{\nu\bmod L^r}|W_r(\xi_\nu)|^2
 =L^{2r}\sum_z\beta_z^2 e^{-2\Im p\cdot z/L^r}
 \le e^{4\eta}A^r. \tag{D1}
$$
The starred factors have the opposite sign and the same bound, and for products with starred factors we use Cauchy–Schwarz. The product of the remaining factors with $j>r$ is at most $\exp(2\eta\sum_{j>r}L^{1-j})$.

Use centered representatives and $\langle\nu\rangle=1+|\nu|_\infty$. The nonprincipal terms $\nu\ne0$ satisfy on $\mathcal D_\eta$
$$
 |m^2 K_0(\xi_\nu/m)|\ge c_1\langle\nu\rangle^2 .
$$
The distance of the real part from the periodic zeros lies in $[c\langle\nu\rangle/m,C\langle\nu\rangle/m]$. This follows from $2\pi|\nu_i|-\pi-\eta$ for the largest component and the lower bound on the periodic distance at the other end, including ties in the even case. The vanishing at the origin and the common derivative bounds give a momentum derivative $O(\langle\nu\rangle/m)$ and a shape derivative $O(\langle\nu\rangle^2/m^2)$, so after multiplication by $m^2$ the complex perturbation loses only $C\eta\langle\nu\rangle^2$. Decompose into shells $L^{r-1}/2\le|\nu|_\infty<L^r/2$, with equality included in the last shell. Within a shell the multiplicity modulo $L^r$ is at most four. The bound (D1) controls the sum of the numerators in each shell. The total cost of the nonprincipal terms is at most $C\sum_{r=1}^h A^r L^{-2(r-1)}\le 2CA$, and the noise sum is at most two.

Let $D_m=m^2K_0(p/m)$ and let $R_h$ be the noise and the nonprincipal terms. Separating off the principal pole gives
$$
 K_h=\frac{D_m}{W_h(p)W_h^*(p)+D_m R_h}. \tag{D2}
$$
After the principal frequency is centered, each factor along each axis is $\ge\cos(.14(\pi+\eta)L^{1-j})$ on the real square. Taking $\eta<1/4$ and estimating by $-\log\cos a\le a^2$, we obtain a uniform positive lower bound for the product. The real denominator is therefore uniformly positive, and the complex upper bound comes from $|D_m|\le C|p|^2$ and the preceding paragraph. Shrinking the strip once as described at the beginning gives a common analytic bound. When we pass between adjacent fundamental squares, the original folded sum on a real open set merely permutes the residue classes, so the pieces are glued analytically. On the real axis $D_m\asymp|d(p)|^2$, hence $K_h\asymp|d(p)|^2$. Reflections permute the residue classes, the principal term has $W_h W_h^*(0)=1$, and the quadratic part is unchanged. The common analytic bound and evenness give a uniform quartic remainder. For $h=0$ the empty product and the empty sum are taken to be one and zero, respectively.

The difference of the starting points at the same shape satisfies $|\Delta D_m|\le C m^{-2}|p|^4$, and at nonprincipal frequencies
$$
 |\Delta (m^2 K_0(\xi_\nu/m))^{-1}|
 \le \frac{C m^{-2}\langle\nu\rangle^4}{c_1^2\langle\nu\rangle^4}.
$$
Here the quartic estimate away from the origin follows from the upper bound on the compact strip by enlarging the constant. Using (D1) with $r=h$ gives $|\Delta R_h|\le C m^{-2} A^h$. Taking the difference in (D2) over a common denominator, the numerator is $W_h W_h^*\Delta D_m-D_m^B D_m^F\Delta R_h$. Consequently
$$
 |\partial_\ell^k\Delta K_h(p)|\le C_k \rho_h |p|^4,\qquad
 \rho_h=(A/L^2)^h\le L^{-h}. \tag{D3}
$$
For the derivatives we use the Cauchy bound in the complex shape. If either initial datum is already a kernel of arbitrary depth at the same shape, first use the common analyticity strip, the real ellipticity and the quartic remainder given in the preceding paragraph, and then apply the one-shot expansion again. The number of times the strip is shrunk is still independent of the depth.

## 2 A common analyticity strip for the one-step operators

For $h\ge1$ use $K=(1-s)K_h^F(\ell)+sK_h^B(\ell)$, $0\le s\le1$. First form $K^+=\mathcal R_Q K$ at the same shape, and reset only after the whole step is complete. This convex combination and its one-step coarsening both belong to the uniformly elliptic analytic class of the preceding section, the latter by the one-step version of (D2). For $h=0$ take the step directly on each side, and pad the row spaces with zeros in §5. Below, "carries the difference factor" means that $\partial_s$ at fixed shape carries $\rho_h$ and that the total derivative along the logarithmic line of the stiffnesses carries
$$
 E=L^{-h}+|\lambda|/J .
$$
This is because $\ell=(a_2/a_1)^{1/2}$ or $(a_4/a_3)^{1/2}$, $a/J$ lies in a slightly wider positive compact range, and $|\dot\ell|+|\dot\chi|+|\dot{\mathfrak b}|/\mathfrak b\le C|\lambda|/J$. Hence $|\dot K(k)|\le CE|k|^2$, and at fixed shape (D3) gives a zero of order four. To compare only two arbitrary families of positive depth at the same shape, use their convex combination in the same way. At depth zero $E\ge1$, and a bounded difference of the two sides suffices. Here $J=H_j$, and $J^{-1}\le H_j^{-1/2}$ gives the relaxed form in (II) of the main text.

Take $k_\nu=(p+2\pi\nu)/L$ and write $K_\nu=K(k_\nu)$, $b_\nu=b(k_\nu)$. In this section $K_{\nu=0}$ means the value at the principal frequency. In the basis of fine-site waves $e^{ik_\nu x}$ the row of $Q$ is $(b_\nu)_\nu$. By orthogonality of the geometric sums within a block, the inner product on the fine fiber is $L^2\sum_\nu$, so $Q^*_\nu=L^{-2}b_\nu^*$. Set
$$
 D=L^2K(p/L),\quad R=1+L^{-2}\sum_{\nu\ne0} b_\nu b_\nu^*/K_\nu,\quad
 \mathscr J=b_0 b_0^*+DR .
$$
By the preceding section $|\mathscr J|\ge j_0>0,\ |K_\nu|\ge c_2\langle\nu\rangle^2/L^2$ (nonprincipal terms). On a fixed narrow strip we can take $C_d\ge1$ such that $|d_\nu|,|d_\nu^*|\le C_d\langle\nu\rangle/L$. In the direction of the largest label of a nonprincipal term we also have $|d_{\nu,i}|,|d_{\nu,i}^*|\ge c_d\langle\nu\rangle/L$, by the periodic distance bound of the preceding section and $|e^{ia-b}-1|^2=(1-e^{-b})^2+4e^{-b}\sin^2(a/2)$. Summation by parts with finite differences gives
$|b_\nu|,|b_\nu^*|\le b_a\langle\nu\rangle^{-a}$, because after multiplication by $d_{\nu,i}^a$ the absolute value is $\le e^{C_a\eta}C_a L^{-a}$, while for the principal term we use the positive weights directly.

At every nonzero real frequency, the conditional predictor $P=(K+Q^*Q)^{-1}Q^*$ and the coarse kernel are found directly to be
$$
 K^+=D/\mathscr J,\qquad P_0=b_0^*/\mathscr J,\qquad
 P_\nu=L^{-2}K_\nu^{-1} b_\nu^* K^+\quad(\nu\ne0).
$$
Therefore $KP=Q^*K^+$ and $I-QP=K^+$ hold analytically on the whole complex strip. The conditional inverse $C=(K+Q^*Q)^{-1}$, obtained from $K^{-1}-K^{-1}Q^*K^+QK^{-1}$ after combining the principal frequency, is
$$
 C_{00}=L^2R/\mathscr J,\quad C_{\nu0}=-b_\nu^*b_0/(K_\nu\mathscr J),\quad
 C_{\nu\mu}=\delta_{\nu\mu}/K_\nu-
 \frac{b_\nu^* b_\mu K(p/L)}{K_\nu K_\mu\mathscr J}
 \quad(\nu,\mu\ne0), \tag{D5}
$$
with $C_{0\nu}=C_{\nu0}^*$. After continuation the formula still gives the inverse at zero, since the product identities are continuous. Every entry is bounded above by $CL^2$. For any prescribed $a$ we have
$$
 |P_\nu|\le p_a\langle\nu\rangle^{-a},\qquad
 p_a=b_a\max\{j_0^{-1},\ \sup|K^+|/c_2\}.
$$
For the nonprincipal terms $|\dot K_\nu/K_\nu|\le CE$, and for the principal term $|\dot D|\le CE|p|^2$. Differentiating term by term gives for $R,\mathscr J,K^+,P,C$ bounds of the same order carrying the difference factor. At fixed shape the zero of order four of $\partial_s K^+$ follows in the same way from (D2) over a common denominator. Shape derivatives of any prescribed finite order are valid on a narrower strip.

Write $x=L[x]+r,\ 0\le r_i<L$. For fixed $r$ the block multiplier of $P$ is $\sum_\nu e^{ik_\nu r}P_\nu$. When the coarse momentum crosses a face the residue classes are merely permuted, so this expression is periodic and analytic. Any $b$-fold fine difference acting on a single wave gives $b$ factors $d_{\nu,i}$ or their reversed counterparts. Even when it leaves the block we use the original $r$ and the original wave, so the modulus of the total multiplier is
$\le e^{2\eta}p_a C_d^b\sum_{\nu\in\mathbb Z^2}\langle\nu\rangle^{b-a} L^{-b}$, and we may take $a>b+2$. If the available shift width is $\zeta>0$, shift by $\zeta$ along each axis according to the sign of the coefficient. Inversion gives
$$
 \sup_x\sum_Y e^{(\zeta/2)|[x]-Y|_1}|\nabla_f^bP(x,Y)|
 \le C_b L^{-b}. \tag{D4}
$$
For $C_b$ we may take the multiplier constant above times $\sum_{z\in\mathbb Z^2}e^{-\zeta|z|_1/2}$. The nonprincipal terms have a double zero at $p=0$, and the principal term is $P_0=1-i\bar x\cdot p/L+O(|p|^2)$. Hence $P1=1,\ \sum_Y P(x,Y)Y=(x-\bar x)/L$, and when $\nabla_f P$ acts on coarse Lipschitz data we first subtract the block value and obtain $C\operatorname{Lip}/L$. For (D5), the block multiplier for inversion in the two residue classes is
$L^{-2}\sum_{\nu,\mu} e^{ik_\nu r}C_{\nu\mu}e^{-ik_\mu r'}$, which is again periodic and analytic, with modulus $\le CL^4$. Counting further the $L^2$ input residue classes gives
$\sup_x\sum_y e^{c|x-y|_1/L}|C(x,y)|\le CL^6$, with the same bound in the reverse direction. There is no need to optimize the power here, and the exponent $c>0$ is fixed. All the above bounds carry the difference factor. Inverses with holes are estimated separately and are not used to fix this exponent.

## 3 Choosing the edge matrix first, then two curl divisions

### 3.1 Fixing a sufficient value of $b_*$

At depth zero take $B=E_\ell$ or $\operatorname{diag}(\ell^{-1},v^*\mathcal B_\ell(D_2)v)$. At positive depth and at every coarse end, first take
$$
 B_d=\frac12\operatorname{diag}\left(
 \frac{K(k_1,0)+K(k)-K(0,k_2)}{D_1},
 \frac{K(0,k_2)+K(k)-K(k_1,0)}{D_2}
 \right).
$$
At the coarse end replace $K$ by $K^+$. The numerators have double zeros along the corresponding axes. To fix the division constant, if $z=p_i$ lies in the above strip and $0<r<\eta/2$, write
$$
 b_{\rm div}=\inf_{\substack{|\Re z|\le\pi+\eta,\ |\Im z|\le\eta\\0\le t\le1}}
 \left|\frac{e^{itz}-1}{tz}\right|>0,\qquad
 D_{\rm div}=(r b_{\rm div})^{-1}.
$$
Take $\eta<1/4$ and fill in the removable points by continuity. The negative sign has the same bound. If a numerator vanishes identically at $z=0$, then for division by $e^{\pm iz}-1$ it suffices to multiply the upper bound by $D_{\rm div}$. Outside the disk use the lower bound directly. Inside the disk use analytic continuation and the maximum modulus principle, with the other variables fixed. For division by $e^{\pm iz/L}-1$ multiply by $L D_{\rm div}$. A double zero allows two divisions. This constant is fixed according to the common strip available when the division is carried out, and for any later shrinking of the strip it suffices to choose $r$ anew according to the new strip. Hence $\|B_d\|\le D_B$ and $B_d(0)=E_\ell$, $d^*B_dd=K$.

Let $0<\kappa\le \kappa_0$ be a common lower bound for all the real kernels of §1–2 relative to $|d|^2$, decreased so that $\kappa\le u^{-1}$. Use the above analytic bounds to give an upper bound $D_1^B$ for the real gradient of $B_d$, and take
$$
 r_0=\min(1,\kappa/(2+2D_1^B)),\quad
 \delta=4r_0^2/\pi^2,\qquad
 b_*=\frac{D_B+2D_B^2/\kappa+\kappa/2}{\delta}.
$$
This $b_*$ is a fixed value that guarantees uniform positive definiteness and is unrelated to the support weights denoted by the same letter. At positive depth take $B=B_d+b_* c^*c$. For real $|k|\le r_0$ we already have $B_d\ge\kappa I_2/2$, and outside this region $|d|^2\ge\delta$. In the orthonormal basis $d/|d|,c^*/|d|$, for a vector $(x,y)$ we have
$$
 \langle B(x,y),(x,y)\rangle
 \ge \kappa |x|^2-2D_B|x||y|+(b_*\delta-D_B)|y|^2
 \ge(\kappa/2)(|x|^2+|y|^2).
$$
Therefore at both depths and at the coarse end
$$
 m_B I_2\le B,B'\le M_B I_2,\qquad
 B(0)=B'(0)=E_\ell,\qquad d^*Bd=K,\quad d'^*B'd'=K^+,
 \tag{D6}
$$
where $m_B=\kappa/2,\ M_B=\max(u,D_B+8b_*)$ and a prime refers to the coarse lattice. After shrinking the strip we fix $\beta,\iota$ bounding the norms of $B,B'$ and of their inverses, for example $\beta=2M_B,\ \iota=2/m_B$. The difference factor is preserved by the axis divisions and the formula for differences of inverses. The above $b_*$ is only a sufficient choice. Any fixed $b_*$ that is independent of $L$ and makes $B$ uniformly positive definite at all real frequencies of the full strip is allowed, provided $m_B,M_B$, the analyticity strip and the subsequent constants are redefined with the corresponding upper and lower bounds. The explicit choice may make the threshold for $L$ in §4 very high. Whichever choice is made, we also require $L\ge A$ in order to guarantee (D3).

### 3.2 The fine curl

Now prescribe the target difference order $b$ (for the predictor, going up to second order suffices), take an integer $a>b+6$, and first require from §2 frequency decay of order $a+2$. Set $d'=d(p),c'=c(p)$ and
$$
 G_{\nu,i}=\sum_{j=0}^{L-1}e^{ij k_{\nu,i}},\quad
 T_{0,\nu}=L^{-2}b_\nu^*\operatorname{diag}(G_{\nu,1}^*,G_{\nu,2}^*),\quad
 R_\nu=B_\nu d_\nu P_\nu-T_{0,\nu}B'd'.
$$
The geometric series gives $G_{\nu,i}d_{\nu,i}=d'_i$, so $d_\nu^*T_{0,\nu}=L^{-2}b_\nu^*d'^*$ and $T_0^*d=d'Q$. From $K_\nu P_\nu=L^{-2}b_\nu^*K^+$ we get $d_\nu^*R_\nu=0$. Let $D_c$ bound simultaneously the coarse $d',c'$ and their starred versions. By $|G_{\nu,i}|\le Le^\eta$ we may take $t_0=e^\eta b_{a+2},\ R_*^{\,d}=\beta(C_d p_{a+2}+D_c t_0)$, and then
$$
 |T_{0,\nu}|\le t_0 L^{-1}\langle\nu\rangle^{-a-2},\qquad
 |R_\nu|\le R_*^{\,d}L^{-1}\langle\nu\rangle^{-a-1},\qquad
 R_\nu(0)=0,\quad R_0(p)=O(|p|^2/L).
 \tag{D7}
$$
For the nonprincipal terms use $P_\nu(0)=0$. For the principal term the first differentials on both sides are $E_\ell ip/L$, because of $T_{0,0}(0)=I_2/L$ and (D6), and the remainder follows from Cauchy's estimate. **Here the coarse lattice must keep the shape of the fine end**. Otherwise $(E_\ell-E_{\ell^+})ip/L$ is left over, and the orthogonality relation is not guaranteed either.

Write $R_\nu=c_\nu^*\gamma_\nu$. For the nonprincipal terms divide by $d_{\nu,i}^*$ in the direction of the largest label, with a minus sign if necessary. At the principal frequency $d_0^*R_0=0$ forces $R_{0,2}(0,p_2)=0$, first for $p_2\ne0$ and then by continuation at zero. Hence $\gamma_0=R_{0,2}/d_{0,1}^*$, and the other component is continued by the orthogonality relation. The $L$ from the division at the principal frequency is exactly cancelled by (D7), and the double zero also guarantees $\gamma_0(0)=0$. We obtain
$$
 |\gamma_\nu|\le \Gamma_* \langle\nu\rangle^{-a-1},\qquad
 \Gamma_*=R_*^{\,d}\max(c_d^{-1},D_{\rm div}),\qquad
 \gamma_\nu(0)=0 \text{ for all }\nu. \tag{D8}
$$
Where coarse faces overlap, the $R_\nu$ are permuted according to residue classes, and the quotient is unique when $c_\nu^*\ne0$. The quotients therefore fit together to a periodic analytic function $\gamma$ of $k$ with imaginary width $\eta/L$. Here and in the next subsection the constants are taken for the currently available common $\eta$.

### 3.3 The coarse curl and the group average

Coordinatewise division within a single coarse square alone need not extend across its faces. Take a fixed even number $j>a+3$ and use the periodic interpolation on the fine lattice
$$
 \pi_n(k_1)=
 \left(\frac{\sin(L(k_1-2\pi n/L)/2)}
 {L\sin((k_1-2\pi n/L)/2)}\right)^j,\qquad
 \Gamma(k)=\sum_{n\bmod L}\pi_n(k_1)\gamma(2\pi n/L,k_2).
$$
At the nodes $\pi_n$ takes the Kronecker values, the geometric series times the central phase gives an entire continuation, and the even power guarantees periodicity. Let $d_n=\operatorname{dist}_{\rm cyc}(\nu_1,n)$. If $d_n\ge1$, then at $k=k_\nu$ the absolute value of the denominator is $\ge c(1+d_n)$ by the one-dimensional nonprincipal bound of §2, and the numerator is $\le e^{\eta/2}$. If $d_n=0$, the centered geometric series directly gives modulus $\le e^\eta$ for the quotient. Thus $|\pi_n|\le C_j(1+d_n)^{-j}$. The interpolation points correspond to the coarse variable $(0,p_2)$, so (D8) applies. The centered representatives satisfy
$\langle\nu\rangle\le\langle(n,\nu_2)\rangle(1+d_n)$, and there are at most two terms at each distance, so
$$
 |\Gamma(k_\nu)|\le I_j\Gamma_*\langle\nu\rangle^{-a-1},
 \qquad I_j=2 C_j\sum_{d\ge0}(1+d)^{-j+a+1}.
$$
The function $\gamma-\Gamma$ vanishes at $p_1=0$ and $\Gamma$ vanishes at $p_2=0$. The latter uses $\gamma_{(n,\nu_2)}(0)=0$ for every such label. Dividing in the coarse variables by $d_i'=e^{iLk_i}-1$, define
$$
 H_\nu=\left((\gamma-\Gamma)/d'_1,\ \Gamma/d'_2\right)(k_\nu),\qquad
 T_\nu^{\rm raw}=T_{0,\nu}+c_\nu^*H_\nu (B')^{-1}.
$$
We have $H_\nu d'=\gamma_\nu$ and $\|H_\nu\|\le D_{\rm div}(1+2I_j)\Gamma_*\langle\nu\rangle^{-a-1}$, and both quotients are periodic functions on the fine torus. Hence $d_\nu^* T_\nu^{\rm raw}=L^{-2}b_\nu^*d'^*$ and $T_\nu^{\rm raw} B'd'=B_\nu d_\nu P_\nu$ hold exactly. Reality of the kernels is preserved by $k\mapsto-k$ together with complex conjugation and $n\mapsto-n$.

Before computing any quadratic quantity, we average $T^{\rm raw}$ by conjugation over the dihedral group of the square lattice. Specifically, for an input $D$ together with its data take $|G|^{-1}\sum_{g\in G}g^{-1}\cdot T^{\rm raw}(g\cdot D)$. Fine sites are transformed about the block center by $x\mapsto gx+\bar x-g\bar x$ and coarse sites by $Y\mapsto gY$, and a directed edge that becomes reversed carries a minus sign and a shift by one lattice step. The data transform simultaneously the shape tensor, the direction of the heat strip, the order of its two ends and the sampling. A transposed strip must not be mistaken for a heat strip in the original direction. The axis exchange $\ell\leftrightarrow1/\ell$ takes place on the enlarged range. The operator $Q$ is compatible with this action. The covariance of $d$ and $c^*c=|d|^2 I-dd^*$ (on the real axis) show that $B,B'$ are covariant, the axis average is invariant under the axis exchange, and at the bare end the same geometric transformation is used. Hence every operator transformed back to the original coordinates satisfies the same two identities. The labels undergo only centered signed permutations. The additional phases come from fine translations of $\ell^1$ length $\le2L+2$ and coarse translations $\le2$, and are at most $e^{6\eta}$ on the current strip. The averaged $T$ therefore satisfies
$$
 \boxed{\ T^*d=d'Q,\qquad TB'd'=BdP,\qquad
 \|T_\nu\|\le T_a L^{-1}\langle\nu\rangle^{-a}\ }, \tag{D9}
$$
$$
 T_a=e^{6\eta}\{t_0+C_d\iota D_{\rm div}(1+2I_j)\Gamma_*\}.
$$
The adjoint in the identity includes the weight $L^2$ at the fine end. The same holds if only axis reflections are needed. All vanishing conditions hold identically in $s$ and in the whole shape neighborhood, so after differentiation it suffices to perform the same divisions on numerators with the same vanishing. The operator $T_0$ and the interpolation factors are independent of the shape and of $s$, and a single difference of each of (D7)–(D9) has a bound of the same order carrying the difference factor.

## 4 The two constants of positive completion and the choice of parameters

For the uncorrected matrices, define with the already averaged $T$
$$
 U=(B')^{-1}-T^* B^{-1}T-d'd'^*,\qquad Y=B'UB'.
$$
By (D9) and $I-QP=K^+$,
$UB'd'=d'-T^*dP-d'K^+=0$, so $Yd'=0,\ d'^*Y=0$. For any analytic row $r$, $rd'=0$ implies $r_2(0,p_2)=0$ and hence $r=(r_2/d'_1)c'$, including at the point where both coordinates vanish. First perform this division on the rows of $Y$ to write $Y=v c'$. From $d'^*Y=0$ we get $d'^*v=0$, and we then perform the starred version of the same division on the column. This gives $Y=c'^* f c'$ with $f$ periodic and analytic, and real on the real axis. Let $S_\alpha=\sum_{\nu\in\mathbb Z^2}\langle\nu\rangle^{-\alpha}$. Using
$\|T^* B^{-1}T\|\le L^2\iota\sum_\nu \|T_\nu^*\|\|T_\nu\|$, we may take
$$
 |f|\le F:=D_{\rm div}^2\beta^2
 \big(\iota+\iota T_a^2S_{2a}+D_c^2\big).
$$
Here one may also write directly $f=Y_{22}/(d'^*_1d'_1)$, where the row and column derivation just given guarantees that both divisions are possible. The starred multipliers have the same upper bounds on the symmetric complex strip.

For $q_\nu=c_\nu B_\nu^{-1}T_\nu B'$, (D9) gives $q_\nu d'=c_\nu d_\nu P_\nu=0$. The same row division in the coarse variables gives $q_\nu=g_\nu c'$. **First multiplying by the fine curl** and then performing the coarse division, we obtain
$$
 |g_\nu|\le D_{\rm div} C_d\iota\beta T_a\, L^{-2}\langle\nu\rangle^{-a+1},
 \quad G_\perp=L^2\sum_\nu g_\nu^*g_\nu,\quad
 |G_\perp|\le G/L^2,\qquad G=(D_{\rm div} C_d\iota\beta T_a)^2 S_{2a-2}.
 \tag{D10}
$$
The function $G_\perp$ is periodic and analytic, and nonnegative on the real axis. The coarse division has no loss in $L$, the sum uses the inner product with weight $L^2$, and $2a-2>2$ guarantees summability. Both $F,G$ are common constants taken according to the preliminary ranges of §1. They include the dependence on $b_*$ and do not involve the $\Lambda$ below. One differentiation still carries the difference factor, and the derivative of $G_\perp$ still retains $L^{-2}$. These are direct estimates for the quantities **after averaging**. There is no need to treat quadratic quantities before averaging as their values after averaging.

Take $\epsilon_h=1_{h\ge1}$ and use the same constant to correct every positive depth,
$$
 \widetilde B^{-1}=B^{-1}+\epsilon_h\Lambda B^{-1}c^*c B^{-1},
 \qquad
 (\widetilde B')^{-1}=(B')^{-1}+\Lambda(B')^{-1}c'^*c'(B')^{-1}.
$$
From $cd=0$ we get $\widetilde B^{-1}Bd=d$, so $\widetilde B d=Bd$, and similarly at the coarse end. The identities (D9) still hold. Replace the two inverses in $U$ by the new inverses to obtain $\widetilde U$. Multiplying on the left and right by the original $B'$, we have
$$
 B'\widetilde U B'=c'^*\{f+\Lambda(1-\epsilon_h G_\perp)\}c'.
$$
Multiplying the definition of $(\widetilde B')^{-1}$ on the right by $\widetilde B'$ and then on the left by $c'$, we have
$c'(B')^{-1}\widetilde B'=(1+\Lambda c'(B')^{-1}c'^*)^{-1}c'$. Therefore
$$
 \widetilde B'\widetilde U\widetilde B'=c'^*B_2c',\qquad
 B_2=\frac{f+\Lambda(1-\epsilon_h G_\perp)}
 {(1+\Lambda c'(B')^{-1}c'^*)^2}. \tag{D11}
$$
We may choose
$$
 \boxed{\quad \Lambda=2(F+1),\qquad
 L\ \text{a power of two},\quad L\ge\max(L_0,4,A,\sqrt{2A},\sqrt{2G}) .\quad}
$$
This is a sufficient threshold for this appendix, and the other appendices may increase $L$ further. On the real axis the numerator is at least $-F+\Lambda/2=1$, and at the first step at least $-F+\Lambda$. By (D6) we get the uniform bounds on the real axis
$$
 (1+8\Lambda/m_B)^{-2}\le B_2\le F+\Lambda,\qquad
 m_t I_2\le\widetilde B,\widetilde B'\le M_B I_2,\qquad
 m_t=(1/m_B+8\Lambda/m_B^2)^{-1}.
$$
They also hold at zero frequency, because $f,g_\nu$ have already been continued analytically and $|c'|^{-1}$ is not used at the origin. Take
$0<c_0<\frac12\min(m_t,m_{\rm strip},u^{-1})$, which may be decreased further as needed for the heat strip. The above lower bounds use only the selected symbolic constants, and no final value of $L$ need be substituted beforehand. After shrinking the strip again in the complex domain, the inverses, the denominators and the resolvents on a fixed contour around the positive spectrum are uniformly bounded. Define the principal square root by
$(2\pi i)^{-1}\oint \sqrt z\,(z-H)^{-1}\,dz$.
Differentiation in the shape or in the comparison inserts resolvents and $\dot H$ inside the integral and preserves the uniform bounds and the difference factor. The constant $c_0$, the strips, the small downstream exponents and $0<d_0<c_0/16$ can all be fixed before the final choice of $L$.

## 5 The rectangular first step is also completed exactly

For a positive history take as square rows the stack $A=(\sqrt{c_0}I_2,(\widetilde B-c_0 I_2)^{1/2})^t$, where $t$ only indicates vertical stacking of the blocks. The matrix $A'$ is always taken as for a positive history. For the flat reference initial data, split the same nearest-neighbor difference in each direction into two rows, multiplied by $\sqrt{c_0}$ and $\sqrt{(E_\ell)_{ii}-c_0}$, respectively. In other words, replace $\widetilde B$ in the above formula by $E_\ell$. Only for the full kernel can these two rows be combined isometrically into a single row. In the actual action the tail of the direct term is modified, the second row is subject to the activation test, and the missing nearest-neighbor energy is restored in the initial forced covering. For the heat-strip initial data the fully flat row is a $5\times2$ matrix, written in block rows as
$$
 A=\begin{pmatrix}
 \sqrt{c_0} &0\\
 0&\sqrt{c_0}\\
 \sqrt{\ell^{-1}-c_0}&0\\
 0_{2\times1}&(\mathcal B_\ell(D_2)-c_0 I_2/2)^{1/2}v
 \end{pmatrix}.
$$
The vertical second row has two components, its row center is the midpoint of the strip, and the two ends use the same activation test. The vertical direct term assigns $c_0/2$ to each of the two adjacent strips, and these combine into the second direct row. Since $v^*v=2$, the vertical Gram matrix is $c_0+v^*(\mathcal B_\ell-c_0 I_2/2)v=v^*\mathcal B_\ell v$. The horizontal direction is similar. If the direct rows are separated by strip ends, one $\sqrt{c_0}$ is merely split isometrically into two copies of $\sqrt{c_0/2}$. For the two initial data, form the union of the rows recorded by row type, position and endpoint, and set missing rows to zero. The total number of rows has a fixed upper bound. Hence in all cases $A^*A=\widetilde B,\ A'^*A'=\widetilde B'$.

Let $X=Ad,\ X'=A'd',\ S'=A'(\widetilde B')^{-1}A'^*$. Define
$$
 M=\binom{M_f}{M_o}=\binom{A\widetilde B^{-1}TA'^*}{d'^*A'^*},
 \qquad N=\binom{I-S'}{B_2^{1/2}c'(\widetilde B')^{-1}A'^*}.
$$
Since $S'^*=S'=S'^2$, (D11) gives
$N^*N=I-S'+A'\widetilde U A'^*$.
Moreover
$M^*M=A'(T^*\widetilde B^{-1}T+d'd'^*)A'^*=S'-A'\widetilde U A'^*$.
In this product we only cancel $A^*A$ and never invert the rectangular $A$. The other three identities follow from (D9) and $K^+=I-QP$,
$$
 \begin{aligned}
 M^*M+N^*N&=I,\\
 M^*(Xu,V-Qu)&=A'(T^*du+d'(V-Qu))=X'V,\\
 MX'&=(A\widetilde B^{-1}T\widetilde B'd',\,d'^*\widetilde B'd')=(XP,I-QP),\\
 NX'&=(0,B_2^{1/2}c'd')=0 .
 \end{aligned}\tag{D12}
$$
All four identities hold exactly for the full kernels, including the first coarsening of each of the two kinds of initial rows, and at positive depth they hold pointwise along the comparison path. After the shape at the coarse end is updated, the entire history of $h+1$ steps is recomputed at that shape, and the energy difference is reset separately. The two sides at the next step agree with those of this step after resetting, and there is no need to maintain the same intermediate interpolation trajectory.

For the real coordinate we always use the physical column $w_x=\tau w'_{[x]}+v_x$. In the second identity take $u=w,V=\tau w'$ and multiply the fine gradient and the observation residual together by $\sqrt\chi$, with the same multiplication on the right-hand side. After the third identity acts on $\sqrt\chi\,\tau w'$, the prediction of the real column is still $\tau Pw'$, because the precision and the source of the physical real column are both multiplied by $\chi$, and the conditional covariance is $\chi^{-1}C$. There is no need to change the integration coordinate or the test for actual marks. In the output stiffness vector the last two entries are multiplied by $\tau^2$, that is, $D_\tau=\operatorname{diag}(1,1,\tau^2,\tau^2)$. We reset in input units and then convert all entries together.

**Compatibility with reflections of rows.** Take as three spaces the functions of sites, of positively oriented edges and of positively oriented faces. Then $d,c$ are, respectively, the endpoint difference and the sum over the four edges around a positively oriented face. A reflection or exchange of axes therefore acts by relabeling on sites, with an additional reorientation sign on edges and with an additional determinant sign on faces, and all these actions intertwine $d,c$. By the averaging in §3.3, $\widetilde B,\widetilde B'$ and $\widetilde U$ satisfy the corresponding conjugation identities. By uniqueness of the scalar in (D11), $B_2$ transforms as a function of faces, and at zero momentum this follows by continuity. The principal square root preserves this conjugation via the fixed contour, so the rows of $M,N$ also intertwine the corresponding actions. For the heat-strip initial data, spatial reflection exchanges the two ends, $\mathcal B_\ell$ and its corrected square root commute with the exchange matrix, and time reflection reorients the two vertical edges.

In the actual stencils, the two components of the rectangular vertical second row both use the strip midpoint for the geometry, and they use the endpoints of the corresponding left and right vertical edges as chart references. When the direction is reversed, pass to the other end and transport with the sign of that edge. If a face row of the auxiliary $N$ has tied choices of a reference corner, one may use four copies of the row, each multiplied by $1/2$. The paths are transformed together with the references, and the sum of squares is unchanged on a common lift. Path symmetrization in a stencil is first performed on the same row chart, and the geometric relabeling transforms the reference, the connecting segments and the reorientation together. After truncation, the transpose is the actual transpose. At nonflat places we do not require transport along different paths to give the same result.

## 6 The actual rows and the contraction constants

### 6.1 Row and column moments, differences and truncation

Let $\zeta>0$ be smaller than all the shift widths available above. Give each kernel the weight $e^{c_*d}$ with $0<c_*<\zeta/2$, where the distance $d$ is measured in the units listed in the table below. For kernels between levels take $|[x]-Y|_1$, which differs from the block distance of the exact row centers by a fixed bound.

| Kernel | Row-sum bound | Column-sum bound | Unit of distance |
|---|---:|---:|---|
| $A,A',M_o,N$ | $C$ | $C$ | own lattice spacing |
| $T,M_f$ | $C/L$ | $CL$ | coarse lattice spacing |
| $P$ | $C$ | $CL^2$ | coarse lattice spacing |
| $C$ (conditional inverse) | $C_L$ | $C_L$ | coarse lattice spacing |

For kernels within a single level use their own fixed complex strips. The formula $M_{f,\nu}=A_\nu\widetilde B_\nu^{-1}T_\nu A'^*$ multiplies the $T_a$ of (D9) by at most $\sup\|A\|\sup\|\widetilde B^{-1}\|\sup\|A'^*\|$, all of which have been fixed. By the inversion of (D4), the row sums of $b$-fold fine differences of $T,M_f$ gain $L^{-b}$, and the fixed factor in the upper bound is multiplied further by at most
$e^{2\zeta} C_d^b S_{a-b}\sum_z e^{-\zeta |z|_1/2}$.
In the reverse direction the column sums have the additional $L^2$ fine residue classes. The entries of the table have the same order for shape derivatives, and differentiation in the comparison carries the difference factor. The fixed full-kernel path exponent may be taken with $4C_*\sigma<c_*$, where $C_*$ is a bound on the fixed path multiplicity for graphs of normalized order four. The exponent $c_L$ for inverses with holes does not enter this choice. After the exponent is lowered by a fixed proportion, arbitrary fixed polynomial moments are allowed.

At this level truncate the energy rows at
$R=\lfloor M_j/(K_{\rm win} L^2)\rfloor$,
with a fixed sufficiently large $K_{\rm win}$. The window for the inverse has fine distance $\lfloor M_j/K_{\rm win}\rfloor$. The matrices between levels are rounded to a fixed subradius within the same composition budget, and coarse stencils are multiplied by $L$ when converted back to fine distance. Finally take $H$ large enough that whole-block diameters, a fixed number of compositions and transport stay within $M_j/100$. The rows of a positive history are first truncated. The lost row sum for each input direction is then restored on an edge of that direction at distance $O(1)$ from the row center, and finally this operation is averaged over the same group. The original full kernel is equivariant, and after the zero-frequency correction every term transformed back still has the zero frequency of the full kernel. The restored value is at most an exponential tail, and by translation each input edge receives only a fixed number of local compensations, so after lowering the exponent the row and column errors are $\le Ce^{-cR}$. For the reference initial data use its local rows directly.

For the heat strip use a Chebyshev truncation of $Q_\ell(z)=(\mathcal B_\ell(z)-c_0 I_2/2)^{1/2}$, corrected by a constant matrix to the full value at $z=0$, and then let it act on the two ends. By §1 and §4, $Q_\ell(2+w+w^{-1})$ is analytic in a common annulus $\rho^{-1}<|w|<\rho$. Taking $1<\rho_1<\rho$, the Laurent coefficients are $\le C\rho_1^{-n}$ ($n\ge0$), and the negative powers follow by the symmetry $w\mapsto w^{-1}$. Hence, when the $n$-th term is evaluated at any self-adjoint vertical chain operator of bandwidth one with spectrum in $[0,4]$, its norm is $\le2C\rho_1^{-n}$ and its bandwidth is $\le n$. Each row and column has at most $C(n+1)$ blocks, and folding of paths only reduces the number of distinct positions. Using $0<c_*<(\log\rho_1)/2$ and lowering the exponent further gives an exponential tail, and likewise for the correction. The degree is taken to be the allowed radius minus the fixed endpoint displacement. This proof also applies to the self-adjoint chains after actual cuts. The constant-slope normalization is used only for flat complete chains, and the actual energy difference after cuts is treated in [Appendix E](appendix-E.md). The resulting bound
$$
 \sup_i\sum_e (1+d(i,e))^a|\partial_\ell^k A^{\rm num}_{ie}|
 +\sup_e\sum_i (1+d(i,e))^a|\partial_\ell^k A^{\rm num}_{ie}|
 \le C_{a,k} \tag{D17}
$$
holds for every fixed $a,k$. Differences of the endpoint shapes and of the two histories are handled with the same stencil. At positive depth they carry the factor of (D3), and for the first step we use the bounds on the two sides.

In the row and column moments with a correspondingly smaller exponent, each truncation error is $\le C_Le^{-c_LM_j}$, and errors containing a single difference are further multiplied by $E$. For products of finitely many factors, telescope along the information path, so that each difference term contains one truncation tail. When the comparison derivative falls on a tail it still carries $E$, and when it falls on another factor it also gives $E$. Hence the computational residual of (D12) and the difference of residuals have the same cost. The truncation stencils, correction positions, paths and activation tests are kept common, and a row is recorded even if its coefficient vanishes on one side. On a flat local rectangle one may first subtract a real constant, extend the data boundedly from the rectangle, verify the full-kernel identities, and then estimate the truncation difference. Flat twisted periods are folded back according to the lift, and the signs do not increase the absolute row and column sums. When the real column has an additive winding number, it is affine plus periodic on the covering lattice. The exponential moments allow one linear growth, and the input and output must be fitted with the same physical increment. Where there is curvature we estimate only by the table of absolute values.

For example, if in the core the coarse input satisfies $|\zeta_E|\le Ct$, then $|(M_f\zeta)_i|\le Ct/L,\ |(M_o\zeta)_Y|\le Ct$, and the loss of a fixed fine input $f$ in the reverse total sum is
$$
 t\sum_i |A_{if}|\sum_E |(M_f)_{iE}|\le Ct/L .
$$
Taking $R_*^{-1}$ (the activation exponent) smaller than a fixed small fraction of the exponent of the energy rows, we retain the same bound under $|r_f|\le t e^{d(i,f)/R_*}$. The ends of the rectangular second row are at distance $O(1)$ from the center, and no factor of $L$ is introduced. These constants are fixed before the final $L$, and the core inequality may further include $C/L\ll d_0$.

### 6.2 Anchors and resetting

By (D4), if $y$ is extended from a coarse local rectangle by copying the coordinatewise nearest point, the Lipschitz constant does not increase, so $|\nabla_f P y|\le C t/L$. On the $4t'$ extension we use $4t'\le8t$ and then account for the fixed coefficients of the physical units and the chord coordinates. We first enlarge the constant accordingly, and then choose $L$ and the observation guards. This section estimates only the full-kernel prediction without holes. For $O=[o]$ and displacement $m=|r|_1$, the row sum with weight $e^{2\sigma|Y-O|_1}$ and telescoping along a shortest path give
$$
 \|P(o+r)-P(o)\|_O\le C(m/L)e^{2\sigma m/L},\qquad
 \|P(o+r)-P(o)-r_i\nabla_iP(o)\|_O
 \le C(m/L)^2e^{2\sigma m/L}.
$$
Comparing the first difference at each step once more with the first difference at the anchor gives at most $m^2$ second differences, and a reversed step has one additional lattice shift. The block distance along the path is at most $m/L+2$, and no count of window sites occurs. This gives only the two kernel moments. To obtain $L^{-3}$ from the second one, we must first carry out the cancellation over the complete reflection orbit centered at the same fine anchor.

Let $a=(\mathfrak b/\ell_q,\mathfrak b\ell_q,\mathfrak b\chi/\ell_w,\mathfrak b\chi\ell_w)$, and let $\mathcal E_h^{\rm num}(a)$ denote the computational half-energy per anchor, including the stiffness. Each class of translated rows is divided equally among its endpoints or nearest vertices, and this apportionment is invariant under reflections and has sum one. The shares of each row family involving a given anchor also sum to one, because each relative displacement corresponds to exactly one row center. For the rectangular two-ended rows it suffices to apportion among the four corners about the strip center. All centers are at distance $O(1)$ from the anchor, and on a common full computational ball we take the all-good extension. Every row vanishes on a constant field, and the first differences of an affine tangent or real variation are constant. By (D6) and the correction $A^{\rm num}(0)=A(0)$, the Gram matrix of all rows at zero frequency is $E_\ell$, and the first differences at the two vertical ends of the heat strip are equal. Consequently
$$
 \operatorname{Hess}_{\rm aff}\mathcal E_h^{\rm num}(a)=a . \tag{D13}
$$
This is read as the diagonal coefficients for the two axes of each of the two colors, with zero mixed components. The affine Hessian of the first parameter derivative in the direction $d$ is $d$, and higher parameter derivatives are zero. The same identity holds for the full kernel.

Take the ball norm in normalized directions through order eight, where the direction at a single site is $\le t'(1+d(x,o))^8$. The chord and the real difference of order zero are $\le4t'$. Directional derivatives of order $r\ge1$ acting on the spherical endpoints give $\le C_r(t')^r(1+d(x,o))^{8r}$, and the real difference has only a first derivative. By (D17), first taking the row sums and then squaring, the row value before squaring for a shape derivative of each order is at most $Ct'$. The energy is homogeneous of degree one in $a$ and $a/J$ lies in a positive compact range, so
$$
 \|D_a^k\mathcal E_h^{\rm num}\|_{\rm ball}\le C_k J^{1-k} t'^2,\qquad
 \|D_a^k(\mathcal E_h^{B,\rm num}-\mathcal E_h^{F,\rm num})(a)\|_{\rm ball}
 \le C_k\rho_h J^{1-k} t'^2 . \tag{D14}
$$
The second estimate compares at the same parameters, and for the first step we take $\rho_0=1$. The remaining actual activated region needs only bounds on values, estimated with $R_*$ as in the preceding subsection. Deactivated rows with the same field and the same mask are zero on both sides, and the direct tail is accounted for separately by $C_kJ^{1-k}t'r'_e$. If $\delta_i=\mathcal E^i(a_i+d_i)-\mathcal E^i(a_i)$, integrate the first parameter derivative along the line segment and take the difference using (D14) with $k=1,2$ to get
$$
 \|\delta_1-\delta_2\|_{\rm ball}
 \le C t'^2\left[|d_1-d_2|+|d_2|\left(\rho_h+
 \frac{|a_1-a_2|+|d_1-d_2|}{J}\right)\right]. \tag{D15}
$$
For the final regular reset, $|d_i|\le C t'^{-2}R,\ |d_1-d_2|\le C t'^{-2}R_\Delta$ and $R=O_L(J^{-2.05})$. The directional nearest-neighbor half-square $Q_{\rm dir}$ has the same affine normalization and a ball bound $Ct'^2$, so the affine Hessian of $d_i\cdot Q_{\rm dir}-\delta_i$ is zero. In the bound for the difference
$$
 (C+o_H(1)) R_\Delta + C R(\rho_h+|a_1-a_2|/J) \tag{D16}
$$
the leading constant is independent of $L$, of the windows and of the slot caps. The cost of the ball supports only multiplies this by a further fixed factor.

Resets of normalized order at most four can be expanded directly on the same energy. Let $\mathcal E_{[k]}$ denote the homogeneous term of degree $k$ in the great-circle normal angles and the real differences at the aligned point, and take $\delta=\alpha+\kappa/\mathfrak b$ with $|\alpha|+|\kappa|\le C_L$. The energy contains only terms of even degree. This is the invariance under spherical reflection of all tangent directions and under independent inversion of the real difference. Hence
$$
 \mathcal E(a+\delta)-\mathcal E(a)=
 D_a\mathcal E_{[2]}[\delta]
 +D_a\mathcal E_{[4]}[\alpha]
 +\tfrac12D_a^2\mathcal E_{[2]}[\alpha,\alpha]
 +O_L(J^{-2}t'^2+J^{-1}t'^4+t'^6).
$$
First expand in the parameters to second order using (D14), and then in the field degree keep the fourth and second degrees for the parameter derivatives of the first two orders, respectively. The bounds on the tail terms follow from the fixed polynomial moments of (D17) and the derivative bounds for the exponential map of the sphere. The same bounds hold for directional derivatives through order eight, because each direction itself carries $t'$, and for field derivatives of order below six we apply the Taylor remainder. In the comparison one may differentiate the integral remainder, with a further factor $C_L(\rho_h+|\Delta a|/J+|\Delta\alpha|+|\Delta\kappa|)$. Here $a$ belongs to the same compact range, and $\alpha,\kappa$ are increments expressed in input units. Although the last two terms have zero affine Hessian, they are still retained as complete coefficients.

### 6.3 Resolvents, predictors and determinants when hole-free windows replace the full kernel

In this section we compare coefficients only on hole-free flat graphs on the covering lattice, and the actual supports of the computational stencils are always retained. Write
$$
 \mathcal A=X^*X+Q^*Q,\qquad
 \mathcal A_s=X_s^*X_s+Q^*Q,\qquad X_s=A^{\rm num}d .
$$
In this section the subscript $s$ refers exclusively to the truncation, as distinct from the comparison path. For the real column both expressions are multiplied by $\chi$, and the unsigned normal uses the same formulas as a single spherical color. From the direct edges and the observation within each block, for arbitrary $x$ write
$u_x=Qu([x])+\sum_{z\in[x]}b_{z-L[x]}(u_x-u_z)$. Applying Cauchy–Schwarz along paths within the block of length $\le2L$ and summing over the $L^2$ sites, we get
$\sum_{x\in Y}|u_x|^2\le2L^2|Qu(Y)|^2+4L^3\sum_{e\subset Y}|d_eu|^2$.
Since $c_0$ is fixed and positive, $\mathcal A,\mathcal A_s$ and all their principal submatrices lie in $[c_L,C_L]$, where for principal submatrices we extend by zero outside. Both precisions have row and column moments with some positive exponent, and by §6.1 their difference in the same moments with a smaller exponent is $\le C_L e^{-c_L M}$, further multiplied by $E$ when it contains a single difference. Below $M=M_j$. Write
$\|D\|_\alpha$ for the maximum of the absolute row sums and column sums with weight $e^{\alpha|x-y|_1}$. For compositions the triangle inequality gives a multiplicative bound.

Let $\mathcal R_u=(\mathcal A+uI)^{-1},\ \mathcal R_{s,u}=(\mathcal A_s+uI)^{-1}$ for $u\ge0$. For any family of principal submatrices, conjugation by the weight $e^{b\min(D,|x-o|_1)}$ changes the precision by an operator of norm at most $C_L b$, because $|e^v-1|\le |v|e^{|v|}$ and the exponential row and column moments give a Schur bound. Take $b$ with $C_L b<c_L/2$. Then the conjugated norm of the inverse is $\le C_L/(1+u)$. Letting $D\to\infty$ and taking $o$ to be the column center gives the entrywise upper bound
$C_L e^{-b|x-y|_1}/(1+u)$, uniformly over all windows. The derivative is given by $-\mathcal R_u\dot{\mathcal A}\mathcal R_u$ and, after lowering the exponent, satisfies the same bound and carries $E$. Hence the difference of the resolvents on the full lattice and on the computational full lattice satisfies
$$
 \|\mathcal R_{s,u}-\mathcal R_u\|_\alpha
 =\|\mathcal R_{s,u}(\mathcal A-\mathcal A_s)\mathcal R_u\|_\alpha
 \le C_L e^{-c_LM}(1+u)^{-2}.
$$
Here $\alpha>0$ need depend only on $L$. Next, for each column with center $x$, take that column of the inverse of the principal submatrix of radius $\lfloor M/K_{\rm win}\rfloor$ about this center, extended by zero outside, and call the result $\Pi_u$. In each column the residual $E_u=(\mathcal A_s+uI)\Pi_u-I$ is zero inside the window, and outside the window it contains only $\mathcal A_s\Pi_u$. Hence after lowering the exponent
$$
 \|E_u\|_\alpha\le C_L e^{-c_L M}(1+u)^{-1},\qquad
 \|\Pi_u-\mathcal R_u\|_\alpha
 \le \|\mathcal R_{s,u}E_u\|_\alpha+
      \|\mathcal R_{s,u}-\mathcal R_u\|_\alpha
 \le C_L e^{-c_LM}(1+u)^{-2}. \tag{D18}
$$
The row sums of $\Pi_u$ are likewise obtained by summing the entrywise exponential bound, and the column windows are not required to coincide. Differentiation does not move the window. The derivative of the residual is still zero inside the window, and outside the window we differentiate the product, so the comparison derivatives of both estimates in (D18) are further multiplied by $E$. For the first step take the absolute cost on each side separately. When holes are present, the object of comparison is the computational inverse on the whole domain with the same holes and the same rows, and this formula cannot be used directly to replace it by the hole-free inverse.

The determinant scalars of the three physical colors are obtained by taking the block diagonal trace of
$\log \mathcal A=\int_0^\infty[(1+u)^{-1}I-\mathcal R_u]\,du$.
This integral converges absolutely on the real spectral range. The error per block in replacing $\mathcal R_u$ by $\Pi_u$ is obtained by integrating the last estimate of (D18) and is $C_L e^{-c_L M}$, and the comparison derivative carries a further $E$. The operator $\mathcal A$ is periodic under whole blocks, and the block diagonal trace equals the normalized integral of $\log\det\mathcal A(p)$ over the coarse momentum. This is the block Fourier decomposition on the covering lattice, and no average over finite-period frequencies is taken. The spectral bounds on the real axis and the derivative
$\operatorname{Tr}(\mathcal R_0(p)\,\partial_\ell\mathcal A(p))$
give a uniform Lipschitz bound $C_L$, and the difference of the histories at fixed shape is $\le C_L\rho_h$. The auxiliary normal rows locally cancel one spherical color, and this subtraction is made only in the hole-free bulk. The error in this diagonal replacement can be compensated with supports by a purely numerical term per anchor, while the actual trace chains across windows are still listed separately.

For the predictor and finite-order Wick expansions, the difference of $C_s=(\Pi_0+\Pi_0^*)/2$ and $\mathcal R_0$ has by (D18) the same exponential moments. The actual mean of a single color is given by $-\Pi_0^*D_s^*F_s$, where $\mathcal J$ is block copying, $V$ is the coarse spherical field or the real field in input units, $M_s$ is the truncated matrix of (D12), and
$$
 D_s=\binom{X_s}{-Q},\qquad
 F_s=\mathcal R\left(\binom{X_s\mathcal J V}{0}-M_s X'_s V\right).
$$
For spherical rows $\mathcal R$ is the orthogonal projection onto the tangent plane at the nearest output reference point, and in case of ties the projections are averaged. For the real column $\mathcal R=I$, and the right-hand sides of both formulas are further multiplied by $\sqrt\chi$. When the subscript is dropped we use the full kernels and the same reference rule. The reference reads only points at a fixed number of blocks from the nominal center, and the two factors $\sqrt\chi$ of the physical real column pair with $\chi^{-1}$. Replace $\Pi_0^*,D_s^*,F_s$ one at a time. Each time at least one factor contains an exponential tail from (D18) or §6.1. On hole-free all-good graphs $F_s$ contains only combinations of copying, differences, reference projections and $M_s X_s'$. The variation of the reference projection of each fixed order near the aligned point involves only a fixed number of positions, and if references are tied we take their average. Therefore the expansion coefficients of any prescribed finite order all have the same cost for a difference, and fixed powers of positions along paths are absorbed by the smaller exponent. For an evaluation on a short local ball, first extend as in §6.1, and copying and the direction weights cost at most a further $C_L M^D$. For the first-order full-kernel prediction (D12) gives $\mu=(P-\mathcal J)y$, while at higher orders we retain the actual expansion of the projections described above and of the normalized mean.

The exponent $\alpha$ in these replacement errors may depend on $L$ and is used only for actual remainders. The path exponent for the formal coefficients is still chosen from the full kernels of §6.1. When a difference term needs both localization and numerical smallness, we may retain from the above estimates $e^{-c_L M/2}$ as the numerical cost and $e^{-\alpha d/2}$ as the summation cost, leaving the remaining exponent for fixed powers of positions and the load of the read graphs. When a derivative falls on the difference kernel, (D18) still gives $E$, without spending the numerical cost a second time. This proof does not use the cost of the chains across windows themselves to pay for errors in the principal diagonal or in the prediction.

**Order of the parameters.** First determine the positive compensation, $\Lambda$, $c_0,d_0$, the common exponents and the geometry from the sufficient conditions of §1, §3.1 and §4. Then increase $L$ to meet the requirements of the other appendices. Only after that fix the upper bounds on the various coefficients, the difference weights and $P_0,H$. The full-kernel identities are used only for computing coefficients on hole-free flat graphs. The computational windows retain all residuals, and the actual deletion of rows and the nonlinear integration are estimated separately.
