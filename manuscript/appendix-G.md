# Appendix G. The ordinary spherical trajectory and the exponential mass of the lattice spin

[Back to the main text](main.md) · [D. Free kernels](appendix-D.md) · [T. The final level and two time lengths](appendix-T.md)

This appendix concerns the square-lattice model with periodic boundary conditions, no field and no pinning. Each undirected edge is counted once, and we use the spherical probability area $d\omega$ and the weight $\exp(\beta\sum_{xy} q_x\cdot q_y)$. The plane state is the periodic limit at fixed $\beta$. We need only the exhaustion by dyadic square tori of §1 of the main text and sufficiently large real $\beta$.

For the labels and versions of the preprints see §7.2 of the [main text](main.md). The fixed-volume identification below follows the idea of [Sharp] §6.3, and the comparison of rectangular spectra follows [O4] §3. We give the derivations needed on $S^2$.

The spins, measure, edges and coupling of [O3] (1.1) are exactly the choices made here. Its Proposition 2.1(i) gives the periodic plane limit, and its Lemma 13.1 gives the invariance and the positivity of the component moments. We do not use the limiting field mass which that paper defines through the second-moment length. The quantity to be computed is the axial decay rate on the original lattice.

## G.1 The ordinary observation and two finite-volume coefficients

Write
$$
 \gamma=\frac{\log L}{2\pi},\quad H_j=H+\gamma j,\quad
 M_j=\lceil\log^2 H_j\rceil,\quad p_j=(\log H_j)^{P_0},\quad
 t_j=p_j/\sqrt{H_j}.
$$
Take a sufficiently large power of two $L$, and then choose $P_0,H$. The ordinary observation of [O3] §3.1 (3.1)–(3.3) is as follows. In an $L\times L$ block $Y$ take the normalized product samples $Q_x$ of one smooth nonnegative even function, symmetric about the center of the block, with support within axial radius $.14L$ and positive within $.1L$. If $m_Y=\sum Q_x q_x$ satisfies $|m_Y|\ge1/2$, let the target be $\widehat m_Y=m_Y/|m_Y|$. Otherwise choose one spin of the block as the target, independently according to $Q$. Given the target, the density of the output spin with respect to $d\omega(V_Y)$ is
$$
 \frac{2b}{1-e^{-2b}}\exp(-b|V_Y-\widehat m_Y|^2/2).
 \tag{G1}
$$
The sampling weights, the fallback rule and the observation precision are chosen in the same way in the flat reference of this paper. The auxiliary real variable does not enter (G1).

**Input for the ordinary trajectory.** Theorem 5.1, §6.1 and Proposition 12.1 of [O3], in particular (5.1)–(5.2), (6.1) and (12.4)–(12.6), give an exact representation starting from the bare nearest-neighbor action with zero initial canonical coefficients. When the input satisfies $b_j\in[H_j/2,2H_j]$,
$$
 b_{j-1}=b_j+\alpha_h+\kappa_h/b_j+\Delta_j,\qquad
 |\Delta_j|\le C_L H_j^{-1.05},\quad h=N-j .
 \tag{G2}
$$
At each level, square tori are allowed whose shortest period is at least a fixed multiple of $M_j$ and is divisible into the blocks used. The $\alpha_h,\kappa_h$ are obtained by iterating from zero the full-kernel formal coefficient map of §§5.5 and 6.1. In the expansion at the aligned saddle they are independent of $b_j$, $H$ and the period, and
$$
 |\alpha_h+\gamma|+|\kappa_h-\kappa_\infty|\le C_L \sigma_1^h,\qquad 0<\sigma_1<1 .
$$
In the ordinary comparison, when two histories share the last $r$ ordinary observations, the history error may be taken to be $(A_0/L^2)^r$, and the shape-difference coefficient is $q<L^{-2+\upsilon}$, where $\upsilon>0$ can be taken sufficiently small in advance. Here we use the comparison theorem for the purely spherical representation of the original paper. The comparison that includes the real coordinate needs only a weaker contraction rate.

Lemma 6.1 of [O3] computes $\alpha_\infty$, and its (12.12) retains $\kappa_\infty$. We prove below that
$$
 \kappa_\infty=-\frac{\gamma}{2\pi}. \tag{G3}
$$
This step determines the power of $\beta$ in $a=L^{-N}$. One cannot treat the accumulated actual remainders in (G2) as a second-order Laplace coefficient in fixed volume.

Let $Z_b(n,n)$ denote the partition function of the microscopic square torus of order $n$. Let $A(n),Z_2(n)$ be the coefficients of $b^{-1},b^{-2}$ in $\log Z_b(n,n)$ at fixed $n$, and put $F_d(n)=4F(n)-F(2n)$. The finite-volume calculation of [Sharp] §§6.1–6.2 starts from general $S^D$. The notation in (6.18) and (6.19) is $D_0=3D/2$, and only in §6.3 does that paper specialize to $D=3$. Here we take $D=2$, and the two formulas give directly
$$
 A_d(n)=-\frac3{2\pi}\log n+O(1),\qquad
 Z_{2,d}(n)+\frac{A_d(n)^2}{6}
                =-\frac3{4\pi^2}\log n+O(1).
 \tag{G4}
$$
The quadratic form of the nearest-neighbor Laplacian there is the sum of squared differences over undirected edges. Writing the action as half squared chords only adds or subtracts $2bn^2$ and does not affect these two coefficients. We now give the calculation on the blocking side that applies to the present spherical observation.

Let $B_h=\sum_{i<h}\alpha_i,\ C_h=\sum_{i<h}\kappa_i,\ \widehat b_h=b+B_h+C_h/b$. Fix a sufficiently large power of two $m$ and put $n=mL^s$. The fixed-period calculation in this passage uses only the normalized observations, the recursion of full-kernel formal coefficients and finite-dimensional integration. There is no need to run, as $b\to\infty$ with $m$ fixed, the transformation with its small-field thresholds and computational windows. At both side lengths $n,2n$ insert in succession $s$ levels of (G1) with parameters $\widehat b_0,\ldots,\widehat b_{s-1}$. First fix $s$ and let $b\to\infty$, so that all parameters are positive. The insertions do not change the partition function. Fixing one spin at the last level does not change it either, since the marginal of that spin relative to the probability area is identically one. If the microscopic edge energies and the sum of the observation energies at every level tend to zero, all microscopic spins tend to a common direction, the mean at every level necessarily takes the normalization branch, and the observations also tend to this direction. Hence, once the last point is fixed, there is a positive energy excess outside a neighborhood of alignment. A null vector of the quadratic form must be constant at the microscopic level, the observations copy this constant level by level, and finally the fixed point makes it zero. Thus the ordinary finite-dimensional Laplace expansion at the aligned saddle applies, and the level-by-level Gaussian integrals give the same expansion coefficients.

Specifically, we use the full-kernel calculation of [O3] §5.5 and explain why it still gives the required coefficients at second order. For the aligned fields take tangent projections at the anchor. Assign order one to each angle and to $gZ$, where $g=\widehat b_h^{-1/2}$, and order minus two to each explicit $\widehat b_h$. The harmonic part is integrated first, using the block predictor and the conditional covariance. All other vertices have positive normalized order, so there are at most four vertices through fourth order. In taking the logarithm we use connected Wick pairings, and the bulk constant is extracted separately. The stabilizer eliminates all odd tangential tensors. Let $F_{r,d}$ be the coefficient, after removal of the power, of the field polynomial of normalized order $r$ carrying $\widehat b_h^d$. Let $S'$ be half the square of the full-kernel kinetic term at the next level, and let a bracketed superscript indicate the field degree. The quadratic field parts at second and fourth order, from $F_{2,0},F_{4,-1}$ respectively, yield the affine coefficients $\alpha_h,\kappa_h$. In rewriting the part of the quartic field terms without a prefactor one must retain
$$
 P'_4=F_{2,1},\quad P'_6=F_{4,1},\quad I'_4=F_{4,0}-\alpha_h P'_4-\alpha_h (S')^{[4]} .
$$
This is exactly the correction for replacing the $\widehat b_h$ in front of the new kinetic term and the new quartic term by $\widehat b_h+\alpha_h+\kappa_h/\widehat b_h$. After the corresponding $(S')^{[2]}$ is subtracted from the quadratic field terms, the short compensations within a packet sum to zero in the full bulk sum. The change of prefactor of the sextic field terms, the quartic field terms multiplied by $\kappa_h/\widehat b_h$, and the change of the inverse prefactor all start at normalized order six. The error in using $\widehat b_{h+1}$ instead for the new kinetic term is $O_s(b^{-2})$, and multiplication by two fields makes this of sixth order as well. Here the constant term is always retained through $b^{-2}$. The auxiliary normal Gaussian that is introduced carries its own normalizing determinant, so the net dimension of integration is still two tangential components per site. Hence the step-by-step procedure yields exactly the two formal increments in (G2), and the actual masks and actual remainders take no part in the computation of the coefficients.

We must also control the finite-period error as $s$ varies. The exponential row and column moments of the full kernels needed below, and the exponential moment per anchor of each canonical term, are given in [O3] Proposition 4.3 and §§5.5 and 6.1. The purely spherical scalar predictor can also be obtained from the nearest-neighbor case of [Appendix D](appendix-D.md). Write the formal finite-order polynomials in one tangent plane at the aligned point. The error norm is the sum of the absolute values of all monomial coefficients at each order, where the sum over positions includes the whole torus. For the output period $\bar m=mL^r$ we have the following bounds.

1. Harmonic Schur elimination commutes with folding to finite periods, and the conditional precision has a uniform spectral gap at fixed $L$. The log determinant in the block Fourier variables is analytic in a fixed small strip. The discrete sum minus the bulk integral leaves only the nonzero periodic images, with error $C_L(1+\bar m)^C e^{-c_L\bar m}$. The scale factors are given exactly by the actual number of points. For the higher coefficients, first unfold the periodic sum in terms of the original displacements of each kernel. With the root fixed, all vertices and legs of a connected Wick graph are joined through kernel lines, paths of old packets and displacements within fixed blocks. If the total path length is less than $c\bar m$, there is a unique lift along the tree and every non-tree identification is unchanged. Otherwise the reserved exponential weight in the path length gives the same whole-torus error. Sum leaf by leaf along a spanning tree, using the row and column sums of the kernels and the coefficient moments per anchor. For the non-tree lines entrywise upper bounds suffice. There are at most four vertices, and the path powers in the old quadratic compensations are also paid by the old packet exponential weights. Passing from one anchor to the whole torus costs only a further fixed power of the period.
2. For the propagation of errors already produced, consider for example a connected graph containing one error, and sum outward from that vertex. The sum over the positions of all legs of the error vertex is already included in its norm. A new vertex is located by the row sum of one incoming covariance line. After one leg has been designated, the anchor is recovered from its relative displacement, at cost $\le C_L$. For the other error vertices the whole-torus norm can be used, and for the unpaired legs the row sum of the predictor. Hence, when the existing error satisfies $\delta\le1$, one step propagates it to at most $C_L\delta$, and no affine cancellation for the error is needed. Field-independent constants are retained directly. Rewriting between adjacent $\widehat b_h$ uses only bounded increments. Expressing the old scalars in terms of $\widehat b_s$ costs at most an extra $C_L(1+r)^C$, because $|B_s-B_{s-r}|+|C_s-C_{s-r}|\le C_Lr$.
3. The total upper bound
$$
 \sum_{r\ge0} C_L^{r+1}(1+r+mL^r)^C e^{-c_LmL^r}
$$
is less than one for fixed sufficiently large $m$, and the remaining period of every earlier level is larger, so the induction in the second step is self-consistent. The last level has fixed periods $m,2m$. After one pinned point is removed, uniform ellipticity bounds the Gaussian covariance, and the coefficients of the last finite-order integrals are $O_{L,m}(1)$.

The volume scalars of the two square tori cancel level by level. After pinning at the last level the powers of the scale are $-(m^2-1),-(4m^2-1)$ respectively, and the doubling difference gives $3\log\widehat b_s$. Denote the remaining coefficients of $\widehat b_s^{-1},\widehat b_s^{-2}$ by $X_s,Y_s$. The preceding paragraph gives $|X_s|+|Y_s|\le C_{L,m}$. Expanding back in $b$ gives
$$
 A_d=3B_s+X_s,\qquad
 Z_{2,d}=3(C_s-B_s^2/2)-B_s X_s+Y_s .
$$
Hence $Z_{2,d}+A_d^2/6=3C_s+Y_s+X_s^2/6$. Using (G4), dividing by $s$, letting $s\to\infty$ and then using the exponential convergence of $\kappa_h$, we obtain (G3). The uniformity here is used only for the finite-order coefficients and is not applied to the remainder of the Laplace expansion.

## G.2 Uniform admissibility, the square-torus test and alignment at the final level

By (G3), the reference sequence of [O3] (12.12) is exactly
$$
 \vartheta_j=H_j+\frac1{2\pi}\log(H_j/H).
$$
In [O3] (12.3) take $0<\upsilon/2<\min(1,\eta/(2\pi))$, where $\eta>0$ comes from its Proposition 2.1. Following the last part of the proof of its Theorem 5.1, first take a sufficiently large power of two $L$, then the caps and weights and a sufficiently large $P_0$. This can satisfy simultaneously the corresponding lower bounds required in the other appendices of this paper. Fix $R,R'$ according to its (12.13). Specifically, let $A_P=\sum_{h\ge0}(\alpha_h^P+\gamma)$, where $P$ runs over the ordinary type and the two tilted types of that paper. Put $d=A_+-A_{\rm ord}$ and $A_{\rm abs}=\max_P\sum_h|\alpha_h^P+\gamma|$, and take $R>4(|d|+\gamma+1)$ and $R'>R+2A_{\rm abs}+2$. By its Proposition 12.1 these numbers are finite and independent of $H$. Here we follow only the ordinary trajectory. Finally take $H$ sufficiently large. Since $\vartheta_{j+1}-\vartheta_j=\gamma+O_L(H_j^{-1})$, every sufficiently large real $\beta$ can be written as
$$
 \beta=\vartheta_N+s,\qquad |s|\le R,\qquad a=L^{-N}.
$$
For $|s|\le R'$, Proposition 12.3 of [O3] gives at all depths
$$
 b_N=\beta,\qquad b_j=\vartheta_j+O_{L,R'}(1),\qquad 0\le j\le N .
 \tag{G5}
$$
This remainder stays bounded as $H$ increases. Since $\sup_{x\ge1}x^{-1}\log x<\infty$, we have $b_j/H_j=1+O_{L,R'}(H^{-1})$, which leaves a margin of a fixed proportion from both ends of the admissible range. Moreover,
$$
 a=e^{2\pi(H+s)}(H_N/H)e^{-2\pi\beta}\asymp_{H,L,R}\beta e^{-2\pi\beta}.
 \tag{G6}
$$

**The square-torus seed.** Let $Z(t,w)=Z_\beta(t/a,w/a)$. The real arguments $t,w$ are lengths in the chosen physical units, and the right-hand side is in terms of the number of microscopic lattice sites. Taking $(u_1,u_2)=(1,1)$ in (13.6) of [O3] Lemma 13.4 gives a fixed $M_*>0$ and $K_0$ such that for all $N\ge K_0,\ |s|\le R$ we have
$$
 0\le \Delta(M_*):=4\log Z(M_*,M_*)-\log Z(2M_*,2M_*)\le 2^{-10}. \tag{G7}
$$
Here we take $M_*$ to be a power of two, which comes from modifying the rounding and the choice of fixed multiple in the proof of [O3] Lemma 13.4. The statement of that lemma requires only an integer and the specified divisibility. To explain this and to check the applicable volumes, we list the choices in the proof of that lemma for square tori. Choose $\upsilon/2<z<\min(1,\eta/(2\pi))$, and let $m_K$ be $L^{(1-z)K}$ rounded up to a power of two and then multiplied by a fixed large power of two. The fixed factor makes $m_K$ exceed the minimum admissible period and be a multiple of the $2B_T$ of [O3] §7, where $B_T$ is the dyadic brick width chosen in its Lemma 7.3. Since $M_j/M_{j-1}\le2<L$, the earlier levels also satisfy the admissible length. For $N\ge K$, Lemma 12.4 of that paper gives an ordinary trajectory of depth $K$ with offset $|\widetilde s|\le R'$ whose final-level coupling is exactly the same as that of depth $N$. Its $\widetilde\beta=\vartheta_K+\widetilde s$ satisfies
$$
 \frac{m_K L^K}{\exp((4\pi-\eta)\widetilde\beta)}
 \ge c_H (1+K)^{-C}L^{(\eta/(2\pi)-z)K}.
$$
Hence the rectangular test (2.3) of Proposition 2.1(ii) of that paper shows that the square-torus doubling difference at depth $K$ tends to zero.

On the same final-level square tori $m_K,2m_K$, align the last $K$ steps of the two ordinary trajectories. Proposition 13.3 of [O3] requires common reference thresholds, common caps and exactly equal final-level couplings, and the construction above satisfies these conditions. The upper bound in its (13.3)–(13.4) for the difference of the logarithms of the partition functions with scalars removed is $C_H v L^{-(2-\upsilon)K}$. For the two volumes $v\le4m_K^2$ this number is $O_H(L^{(\upsilon-2z)K})=o(1)$. In that result, the comparison of Proposition 7.1 takes as base an ordinary endpoint that is positive and reflection positive across seams. It estimates the integral of another set of weights with the same list rules and covering incidence and with caps at most a fixed multiple of the original ones. Lemma 13.2 extends this base condition from the final value $H$ to $[H/2,2H]$. Both trajectories are obtained from a positive microscopic law and (G1). The integrals on the two sides of a block seam are independent and are reflections of each other, and the covering caps are maintained step by step by Theorem 5.1. Here we always use this result on axial periods of bounded aspect ratio that satisfy the brick divisibility condition. The volume scalar of each trajectory cancels separately in the doubling difference. Hence sufficiently large $K_0$ and $M_*=m_{K_0}$ give (G7). The nonnegativity also follows directly from the transfer identities in the next section.

**Alignment.** Combine [O3] Corollary 7.5 with Lemma 13.2, taking its $C_0=1$. For every sufficiently large power of two $w$, on the final-level square torus obtained from the microscopic square torus $w/a$ by the $N$ observations (G1), we have
$$
 \Pr(|V_Y-V_{Y'}|>t_0)\le \epsilon_H=e^{-cHt_0^2}\qquad(Y\sim Y').
 \tag{G8}
$$
The $t_0$ used is given by $H$. We may first take $H$ so large that $4t_0^2+8\epsilon_H<1$, and then fix the size of the square torus in (G7). Here too only periodic square tori are used. Rectangles of growing aspect ratio are handled below by the transfer operator.

**Agreement of the couplings with the flat reference.** On the output sheet with no seam, zero winding numbers and flat edge integers, choose a common lift of the output points. According to the observation rule for flat inputs, first fix a tree in each block and accumulate the input integers outward from the root. Flatness fixes the non-tree integers. Translate each block output from its observation lift to the chosen common lift, translate all input values in the block by the same amount, and negate the spins whose sheet shift is odd. The fitted output integers force the difference between adjacent blocks to be exactly the difference of the common lifts after translation, and this is also consistent around the torus. Conversely, start from arbitrary input values on the real line at each point and reduce them separately. The differences of the sheet numbers recover the tree integers, and the sheet number of the root recovers the observation translation of that block. Hence the correspondence is one to one except at the endpoints of the fundamental interval. Lebesgue measure and probability area are unchanged. The real component is therefore integrated over the whole real line, and the spherical component on the same lift is exactly (G1). If the input spherical coefficients in the two directions are $b_j$, the spherical and real observations and their integrals consequently factorize. The harmonic symbol of the original real gradient is $c_x D_1+c_t D_2$, which is divided by $R_j^2$ in the units $w=R_jv$. The free recursion of the block observation preserves the leading quadratic part, see Appendix D (D2). Changing to output coordinates multiplies it further by $R_j^2/R_{j-1}^2$. The total real phase equals one in the chosen zero-winding sheet.

To make this induction independent of the choice of representation, fix the actual depth, the level and the parameters of the calculation in question, and let the side length $n$ of the seamless square torus at that level tend to infinity through sufficiently large powers of two. Choose the zero sheet of output edge integers and vary the real component near the midpoint of the fundamental interval. Take the sine and the cosine of wave number $p=2\pi/n$ along one axis, each separately as the variation of a great-circle angle or of the real coordinate. Divide the sum of the two second variations of the negative log density by the sum $n^2|e^{ip}-1|^2$ of the squared differences in that direction for the two waves. At small amplitude all edges are good and the covering sum is one. At each anchor first subtract a common constant or a common rotation. In the direction norm weighted by the eighth power of distance, the first variation of the waveform is then an affine term $O_j(p)$ plus $O_j(p^2)$. This is a direct consequence of the Taylor remainder $\le C|p|^2|x-o|^2$. With the angle as coordinate the spin is exactly the great-circle exponential map. By [O3] (3.24)–(3.25) and the same affine normalization in this paper, the contribution per anchor of the compensated quadratic packets and of the nonwinding regular terms is $O_j(|p|^3)$, and the contribution of the higher-order packets is zero. The linear term in the real time increments that may be extracted separately is a sum of gradients around the whole torus and vanishes identically on this sheet. The load lower bound $c n/M_j$ gives $o_j(p^2)$ for the winding regular terms, and the exponential moment of the long canonical paths gives the same conclusion for them. In the ordinary representation the kinetic slot multiplied by $b_j$ has unit affine Hessian at unit slope, and the affine Hessians of the quadratic packets after compensation and of the nonwinding remainders after extraction are both zero. The finite-stencil energy rows of this paper also have the exact zero-frequency response. Hence the limits of these quotients are the stiffnesses of the two representations in the corresponding directions. The actual density in the small neighborhood of alignment is continuous. For the spherical component this follows from the continuous output of the final observation kernel and bounded domination, and the real component is Gaussian. The all-good representation is also continuous, so the almost-everywhere equality of densities suffices. Therefore, if the input spherical stiffness already agrees with that of the ordinary trajectory, the spherical precision used in this step is $b_j$, and the spherical output on the right-hand side of the equality is the next level of the ordinary trajectory. Comparing the long-wave ratios above gives the output spherical stiffness $b_{j-1}$. For the real component make the same comparison using the symbol after linear Gaussian elimination. This argument also requires only that the input of this step be admissible. By induction over levels from the bare starting point, the four coefficients of the flat reference are exactly
$$
 (b_j,b_j,c_x/R_j^2,c_t/R_j^2),\qquad R_j^2=\beta/H_j .
 \tag{G9}
$$
When $c_x,c_t=\beta+O_L(1)$, these four quantities are all uniformly close to one relative to $H_j$, and the shapes and the ratio for the real color also tend to one. Agreement of the observations requires only that (G1) and the extracted stiffnesses be the same. It does not require the two representations to agree label by label.

## G.3 From square tori to any rectangular tori needed

On the row space $L^2((S^2)^W,d\omega^{\otimes W})$ of microscopic width $W=w/a$, write $V(q)=\sum_{i\bmod W}q_i\cdot q_{i+1}$. The time transfer kernel is
$$
 K_w(q,q')=\exp\{\beta V(q)/2+\beta\sum_i q_i\cdot q'_i+\beta V(q')/2\}.
$$
Expanding the middle exponential gives a sum of positive rank-one operators, and the integral over the diagonal is finite, so the kernel is positive semidefinite and trace class. A strictly positive continuous kernel has a simple largest eigenvalue $\Lambda(w)$ and a strictly positive normalized eigenfunction $\Omega$. The rest of the spectrum is not all zero. For example, the odd vector given by a first-degree single-site component has nonzero quadratic form. Let $U=K_w/\Lambda(w)$ and let $\tau(w)$ be its second largest eigenvalue, $0<\tau(w)<1$. Put
$$
 E(w)=-a^{-1}\log\tau(w),\quad s(t,w)=\operatorname{Tr} U^{t/a}-1,
 \qquad p(t,w)=2\log Z(t,w)-\log Z(2t,w).
$$
We use only $t/a,w/a$ for which the number of microscopic steps is an integer. All physical side lengths below are taken to be sufficiently large powers of two. To avoid confusion, in this section $p(t,w)$ and $s(t,w)$ denote specifically the two functions above. In particular $p$ and $s$ are distinct from the threshold parameter $p_j$ and the temperature offset $s$, respectively, and the time length $t$ is distinct from the one-step threshold $t_j$.

By nonnegativity of the spectrum and $Z(t,w)=\operatorname{Tr} K_w^{t/a}$,
$$
 \begin{gathered}
 s(2t,w)\le \min\{s(t,w),s(t,w)^2\},\qquad
 \log(1+s(t,w))\le p(t,w)\le2s(t,w),\\
 e^{-tE(w)}\le s(t,w)\le s(u,w)e^{-(t-u)E(w)}\qquad(t\ge u).
 \end{gathered} \tag{G10}
$$
When $p(t,w)\le1/4$ we have $p(2t,w)\le 2p(t,w)^2e^{2p(t,w)}\le4p(t,w)^2$. Interchanging the two axes and direct substitution give
$$
 \Delta(w)=2p(w,w)+p(w,2w),\qquad
 p(t,2w)=2p(t,w)-2p(w,t)+p(w,2t).
 \tag{G11}
$$
If $\Delta(r)\le2^{-10}$, then $p(2r,2r)\le4\Delta(r)^2$ and
$p(r,4r)\le2p(r,2r)+p(2r,2r)\le3\Delta(r)$, so $p(2r,4r)\le36\Delta(r)^2$. Hence $\Delta(2r)\le44\Delta(r)^2$. Every sufficiently large power of two is a dyadic multiple of $M_*$. Repeated application starting from (G7) therefore gives
$\Delta(w)+s(w/2,w)\le Ce^{-cw}$, and (G10) gives $E(w)\ge c>0$. Take $w\ge2t$ and propagate the trace tail from half the time for the widths $t,2t$ to obtain $p(w,t)+p(w,2t)\le Ce^{-cw}$. By (G11), doubling the width starting from $w=2t$,
$$
 p(t,w)\le C(w/t)e^{-ct},\qquad
 p(t,2w)=2p(t,w)+O(e^{-cw}).
 \tag{G12}
$$
The constants are uniform over the $N\ge K_0$ and offsets considered.

A local insertion of modulus at most one spanning $r$ microscopic time steps has a normalized kernel controlled pointwise by $U^r$, so its operator norm is $\le1$. For $r=0$ use a multiplication operator. Decompose the propagation over the remaining time into the vacuum projection and the positive trace tail. If $ar\le w/2$, the expectations on the square torus and on the infinite-time cylinder of the same width differ by at most $2s(w/2,w)$. If the spatial span also does not exceed $w/2$, compare successively $(w,w),(2w,w),(2w,2w)$. The first step passes through the cylinder of the same width, and the remaining propagation lengths of the two tori are at least $w/2$ and $w$. The second step interchanges the two axes and makes the same comparison through the cylinder of width $2w$. The total error is at most $2[s(w/2,w)+s(w,w)+s(w/2,2w)+s(w,2w)]$. By (G10), (G12) and the monotonicity of the trace tail in time, this sum is $O(e^{-cw})$. Doubling repeatedly and taking the plane limit gives
$$
 \big|\langle F\rangle_{\rm cyl,w}-\langle F\rangle_\beta\big|
 \le C e^{-cw}\|F\|_\infty
 \tag{G13}
$$
for continuous insertions whose support can be lifted into a rectangle with both spans $\le w/2$. We first fix each $w$ and $F$ to be compared and then let the large torus tend to infinity, so the constants in the estimate are not affected by the number of sites in the original support.

**Upper bound on the excitation energy.** On a square torus choose two final-level points $Y,Y'$ in the same spatial column whose time coordinates differ by two. By (G8), $\mathbb E|V_Y-V_{Y'}|^2\le4t_0^2+8\epsilon_H<1$. Rotation invariance gives $\mathbb E[V_Y^3V_{Y'}^3]\ge1/6$, where the superscripts denote components. Given the microscopic spins, the two corresponding observation trees are independent. Replacing each of the two components by its conditional mean gives two functions of modulus at most one, odd under inversion, each supported in a microscopic block of side $a^{-1}$. The time span of the product is at most $3/a$, so it can be transferred directly from the square torus to the cylinder. The trace-tail estimate used applies to bounded measurable functions. For sufficiently large $w$ the cylinder expectation is at least $1/12$. The two insertions acting on the adjacent vacua give odd vectors, separated by at least $a^{-1}$ microscopic steps. Therefore
$$
 1/12\le e^{-E(w)},\qquad c\le E(w)\le \log 12. \tag{G14}
$$

Take powers of two $t\asymp\sqrt w,\ u\asymp w^{1/4}$. By (G10) and (G12), $s(u,W')\le1$ for both $W'=w,2w$, and hence
$$
 \tfrac12 e^{-tE(W')}\le p(t,W')\le2 e^{-(t-u)E(W')}.
$$
By (G14), in (G12) we have $O(e^{-cw})=o(p(t,w))$. Taking logarithms and dividing by $t$ gives $|E(2w)-E(w)|\le Cw^{-1/4}$. Summing over powers of two,
$$
 |E(w)-E_\infty|\le C w^{-1/4},\qquad c\le E_\infty\le\log12 .
 \tag{G15}
$$

## G.4 Identification with the mass of the original spin, and parity traces for the time seam

We first determine the symmetry type of the second largest eigenvalue. We use the finite-graph inequality of [Pole] Proposition 4.1. For arbitrary nonnegative ferromagnetic edge strengths, spherical probability measure and a finite graph with no field, two component monomials $P,Q$ of even total degree satisfy
$$
 |\operatorname{Cov}(P,Q)|\le C_{\deg P,\deg Q}
 \left(\max_{x\in\operatorname{supp}P,\ y\in\operatorname{supp}Q}
                      \langle q_x^3 q_y^3\rangle\right)^2 .
$$
Repeated points are allowed, and in the constant case the covariance is simply taken to be zero. We first apply this to long tubes of fixed width with periodic boundary conditions and then take the limit of infinite time, which meets all the hypotheses of that proposition. To make its meaning explicit for arbitrary real $\beta$ and the widths used, follow the proof of Proposition 4.3 of that paper. The single-site component correlation on the cylinder at time separation $j$ steps is at most $\tau^j$, because $q_x^3\Omega$ is orthogonal to the vacuum. Hence for any inversion-even row polynomial $P$ the centered vector $v_P=(P-\langle\Omega,P\Omega\rangle)\Omega$ satisfies
$$
 0\le\langle v_P,U^j v_P\rangle\le C_P\tau^{2j}.
$$
Row polynomials are dense in the continuous functions, and $\Omega$ has a positive lower bound. The positive spectral measure therefore excludes spectrum above $\tau^2$ on the entire orthogonal complement of the vacuum in the even sector. In particular, the eigenspace of $\tau$ is odd. The flips of the three components commute, so we may take a real unit eigenfunction $\psi$ for $\tau$ which, after renumbering the components, is odd under the flip of the third component. $|\psi|$ is inversion even, and nonnegativity of the kernel gives
$$
 \tau\le\langle|\psi|,U|\psi|\rangle\le h+(1-h)\tau^2,
 \qquad h=\langle\Omega,|\psi|\rangle^2\ge \tau/(1+\tau).
$$
Hence the correlation on the cylinder of the row function $F=\operatorname{sgn}\psi$ at separation $j$ is at least $\tau^{j+1}/(1+\tau)$.

**From an odd function to a single site.** On a finite long tube, given all $A_x=|q_x^3|$ and the equatorial azimuths, the signs of the third component follow the zero-field Ising model with couplings $\beta A_xA_y$. Independently open each edge with equal signs with probability $1-e^{-2\beta A_xA_y}$, and close all other edges. Expanding the joint weight edge by edge shows that, given the open edges and the continuous variables, the signs of the open clusters are independent and fair. If no open cluster meets both of the two designated rows, flipping all clusters that meet the first row changes the sign of the product of $F$ on the two rows. The expectation of this product is therefore at most the probability of an open connection. On the other hand,
$$
 \langle q_x^3q_y^3\rangle
 =\mathbb E[A_x A_y\mathbf1_{x\leftrightarrow y}]
 \ge c_\beta\Pr(x\leftrightarrow y),\qquad c_\beta=e^{-32\beta}/16
 \quad (x\ne y).
$$
Indeed, with the discrete data, the angles and the other amplitudes fixed, the reference measure of $A_x,A_y$ is two uniform measures on $[0,1]$. Shift each amplitude below $1/2$ by $1/2$. Each image has at most four preimages. No open-edge factor decreases, each closed-edge probability loses at most a factor $e^{-2\beta}$, each original Gibbs factor loses at most a factor $e^{-2\beta}$, and at most eight edges are involved. Hence the conditional probability that both amplitudes lie in the upper half is at least $e^{-32\beta}/4$. Multiplying by the lower bound for the product of the amplitudes gives the claim. Apply the union bound to the $(w/a)^2$ pairs of points in the two rows and let the length of the tube tend to infinity. By convergence of the transfer traces, at least one pair of spatial positions satisfies
$$
 \langle q_x^3q_y^3\rangle_{\rm cyl,w}
 \ge c_\beta(w/a)^{-2}\tau^{j+1}/(1+\tau).
 \tag{G16}
$$

Fix $\beta$ and one of its scale representations. The plane correlation in the same column $C(j)=\langle q_0^3q_{je_t}^3\rangle_\beta$ is a moment of a positive measure on $[0,1]$. This follows by taking a weakly convergent subsequence of the spectral measures of the vector $q_0^3\Omega$ on the cylinder and using (G13). The total mass is $1/3$. If the supremum of the support is $r$, then $C(j)^{1/j}\to r$, where the lower bound follows from the positive mass of $[r-\delta,r]$. The scalar product correlation is $3C(j)$, and axial symmetry gives the same exponential mass $m(\beta)=-\log r$ in time and in space. Taking the limit in the width in (G10) and (G15) for each fixed $j$ gives $m(\beta)/a\ge E_\infty$. The correlation of the same component at an arbitrary spatial displacement has absolute value at most $C(j)$. To see this, first distribute $U^{j/2}$ over the two vectors on the cylinder and apply Cauchy–Schwarz, and then take the limit.

For the converse take powers of two $t\asymp\sqrt w,\ j=t/a$. With the shortest spatial arc the span of the two points in (G16) is at most $w/2$, so (G13) applies. Since $\beta$ is fixed first, $a,c_\beta$ are both fixed, and (G14) ensures that $O(e^{-cw})$ tends to zero relative to the right-hand side of (G16). Hence
$$
 \tfrac13 e^{-tm(\beta)/a}\ge C(t/a)
 \ge c'_\beta (w/a)^{-2}e^{-t E(w)}
$$
holds for sufficiently large $w$. This also excludes $r=0$. Taking logarithms and dividing by $t$ gives $m(\beta)/a\le E_\infty$. Therefore
$$
 0<c\le m(\beta)/a\le \log12,\qquad
 |E(w)-m(\beta)/a|\le Cw^{-1/4}.
 \tag{G17}
$$
The uniform constant in the last formula comes from (G15), and $c_\beta$ need not be uniform in $\beta$.

At a time seam on one row multiply the scalar products between the adjacent rows by $\eta=\pm1$, and denote the corresponding partition function by $Z_\eta^Q$. The case $\eta=-1$ amounts to inserting the inversion of all spins in a row into the transfer trace, since the weight within a row is unchanged. Hence $Z_0^Q=(Z_+^Q+Z_-^Q)/2,\ Z_1^Q=(Z_+^Q-Z_-^Q)/2$ are the even trace and the odd trace, respectively. After both are divided by $\Lambda(w)^{t/a}$, the even trace lies in $[1,1+s(t,w)]$ and the odd trace is at least $e^{-t E(w)}$. If $2t\le w\le t^K$ with $K$ fixed, take a power of two $u\asymp t^{1/3}$. Then (G12) gives $s(u,w)=o(1)$, so the odd trace is at most $e^{-(t-u)E(w)}$. By (G17),
$$
 \begin{aligned}
 \log\frac{Z_1^Q(t,w)}{Z_0^Q(t,w)}
 &=-t\,m(\beta)/a+O(tw^{-1/4}+t^{1/3}+1),\\
 2\log Z_0^Q(t,w)-\log Z_0^Q(2t,w)&=o(1).
 \end{aligned} \tag{G18}
$$
In the second formula the contribution of the largest eigenvalue cancels exactly. The main text takes $t\asymp\sqrt\beta(\log\beta)^4,\ w\asymp\beta(\log\beta)^2$, both powers of two, so $w\ge4t$ and $w\le t^K$ eventually hold. The first formula of (G18) can be used simultaneously for both time lengths, with error $o(t)$ in each case.
