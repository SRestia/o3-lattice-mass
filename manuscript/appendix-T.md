# Appendix T. The final-level integral with a real lift and two time lengths

[Back to the main text](main.md) · [A. Canonical slots and contraction](appendix-A.md) · [B. Finite tori and bulk coefficients](appendix-B.md) · [G. The ordinary trajectory and the spin spectrum](appendix-G.md) · [P. The polar heat loop and the scalar equation](appendix-P.md)

Here we prove the passage from the matching of the four stiffnesses to the operator norms in the even and odd particle-number sectors. The argument follows the methods of OpenAI, *Exact mass asymptotics for the two-dimensional O(4) lattice model* (preprint of October 5, 2026), §§9.3–9.6 and 11. Below we prove on $S^2$ the required replacements, the reflection positivity for the real lift and the covering comparison. Proposition 7.1, Corollary 7.5 and Lemma 13.2 of OpenAI, *The canonical massive continuum limit of the two-dimensional O(3) model* (preprint of October 4, 2026) treat the standard final-level torus of the ordinary spherical model. Their bounded aspect ratio hypothesis is not used for the long rectangles here.

## T.1 Inputs and conclusion

Fix a sufficiently large power of two $L$ and an $H$ chosen afterwards. As $\beta\to\infty$ we have $N\asymp\beta,\ a=L^{-N}\asymp_{H,L}\beta e^{-2\pi\beta}$. Take powers of two $w\asymp\beta(\log\beta)^2$ and $t\asymp\sqrt\beta(\log\beta)^4$, and use $u=t,2t$ and $X=w/a,\ n_u=u/a$. The final-level rectangle $\Lambda$ has periods $w,u$, and $V=wu$. The initial rectangle has periods $X,n_u$. In the time direction there is a sign seam $\eta=\pm1$. The superscripts $Q,F,B$ denote the Wilson spherical model, the flat reference with a real lift and the heat-loop model, respectively. The index $\ell=0,1$ denotes the half-sum and half-difference over the two time seams, that is,
$$
 Z_\ell(u)=\tfrac12\sum_{\eta=\pm1}\eta^\ell Z_\eta(u).
$$

Use the same values $b=\beta+O_L(1)$, $r=1+O_L(\beta^{-1})$ and $c_x,c_t=\beta+O_L(1)$ from the main text in the local transformations for both time lengths and both seams. We have $H_j=H+j(\log L)/(2\pi)$ and $R_j=\sqrt{\beta/H_j}$. The real variable is $z=R_j v$, the single-site measure is the spherical probability times $dz$, and the fundamental interval has length $\pi R_j$. The spherical part of the initial reference is the Wilson weight with coupling $\beta$, and the real weight is
$\exp[-\tfrac12\sum_e c_{\mathrm{dir}(e)}(d_ev+\pi k_e)^2]$, where the integer one-cochain $k$ is required to be flat. The positive time direction agrees with that of $G_j\cdot\overline{G_{j+1}}$ in the heat loop and points from row $j+1$ to row $j$. In the reference one may also multiply by $\exp(i\varphi\sum_{e_t}(d_ev+\pi k_e))$, and we denote its partition function by $Z^F_\eta(\varphi;u)$. Below we first carry out the observations with $\varphi=0$. If the initial representation moves a constant per site out of the above definition, it suffices to include it in the corresponding volume scalar.

We assume the local representation and the matching conclusion of the main text. Thus the four stiffnesses at the final level agree, and the weighted differences of the canonical coefficients, regular terms and coverings are $O_H(\rho^N)$ for some fixed $\rho<1$. The difference of the free kernels with positive history is $O_L(L^{-N})$, and this holds within the exponential moments needed for the activated rows. We also use the curvature-restricted caps and the exactness, locality and reflection covariance of the observations at each step. We first derive that some common real scalar $\mathfrak s$ and, for each time length, a corresponding real phase parameter $\varphi$ satisfy
$$
 Z^B_\eta(u)=e^{\mathfrak s X n_u}
       \left[ Z^F_\eta(\varphi;u)+O(e^{-c\beta})Z^F_+(0;u)\right] .       \tag{T.1}
$$
We then use the spectral consequences for the ordinary spherical model in Appendix G (G17)–(G18) and the positive trace formula for the heat loop in Appendix P §P.1.1, namely
$$
 \begin{split}
 &m(\beta)/a=O(1),\quad
 \log(Z^Q_1(u)/Z^Q_0(u))=-u\,m(\beta)/a+o(t),\quad
 2\log Z^Q_0(t)-\log Z^Q_0(2t)=o(1),\\
 & Z^B_\ell(u)=\operatorname{Tr}\mathcal T_\ell^{\,n_u},\qquad
 \mathcal T_\ell\ge0,\quad 0<\operatorname{Tr}\mathcal T_\ell^{\,n_t}<\infty .
 \end{split}                                                            \tag{T.2}
$$
Here $\mathcal T_\ell$ is the direct sum over particle numbers of the same parity as $\ell$ at the same spatial circumference $W=Xr/b$, and it is the same for both time lengths. With $\tau_\ell=\|\mathcal T_\ell\|$ we obtain
$$
                    m(\beta)=\log\tau_0-\log\tau_1+o(a).                \tag{T.3}
$$

## T.2 Supports and integral bounds at the final level

In this appendix write $P=\pi R_0,\ M=\lceil\log^2 H\rceil,\ p_0=(\log H)^{P_0},\ t_0=p_0/\sqrt H$. We need only a positive lower bound for $P$, which may diverge with $\beta$. Let $\zeta=(q,z,k)$, and let $\nu$ be the product of the spherical probability at each site, Lebesgue measure on $[0,P)$ and counting measure on the integers with one chosen orientation of each unoriented edge. The reverse orientation takes the negative. Write
$$
 u_e=d_e z+Pk_e,\quad r_e^2=u_e^2+|q_y-(-1)^{k_e}\eta_e q_x|^2,\quad
 D(\zeta)=\{e:r_e>t_0\},\qquad \mathcal F=\{dk=0\}.
$$
Here $\eta_e$ is $\eta$ on one time section and one elsewhere. The increment $u_e$ is different from the time length $u$.

After removal of the volume scalar and the global time phase, denote the two final-level densities by $e^{X_B}\Xi_B$ and $e^{X_F}\Xi_F$, suppressing the seam index. The observations of $F$ send flat inputs to flat outputs and preserve the two winding numbers. Indeed, on the covering lattice sum the flat integers to obtain a lift and evaluate the observation output of each block in the same lift. When the outputs are reduced to the fundamental domain, the difference of the sheets of adjacent blocks is exactly the fitted integer. Summing along a period cancels the sheet shifts inside the blocks and leaves the original winding number. Without the phase, $F$ can be kept real throughout, using real integrals, real power series and a real symmetric resetting at each step. Then $X_F$ is real and the full density is nonnegative and supported on $\mathcal F$. The scalar of $B$ is real, and the propagated phase coefficient $\theta$ is also real. Indeed $(v,k)\mapsto(-v,-k)$ takes $G=e^{iv}q$ to its complex conjugate, and the heat kernel, the observations and the integer rules are compatible with this involution. The bulk logarithmic series therefore retains the conjugation symmetry, and the coefficients linear in the real variable are purely imaginary. For $F$ the independent symmetry of negating the real variable also eliminates the linear terms.

Group the nonnegative direct terms and the second square rows by unoriented edges and write
$$
 X_F=-\sum_e Y_e+\mathcal R,\qquad Y_e\ge D_e^{\rm dir}\ge
              c_L H\min(r_e^2,t_0r_e).
$$
Here $D_e^{\rm dir}$ is the actual direct term. Each row and all tests deciding its activation lie within distance $D_1=C_L M$ of the edge. They test only a finite numerical stencil, the prescribed transport paths in the stencil and a fixed neighborhood, so this radius is independent of the size of the real variables. Directional reflection relabels the $Y_e$ as whole rows. An activated second row uses $r_f\le t_0 e^{\operatorname{dist}(e,f)/R_*}$ for the increments on the true graph, so by the exponential moments of the free kernel its squared energy is at most $C_L Ht_0^2$. If $\zeta,\zeta'$ differ only at $k_0$ sites and in the integers incident to them, then
$$
 |\mathcal R|\le C_L V,\qquad
 |\mathcal R(\zeta)-\mathcal R(\zeta')|\le C_L k_0 .                      \tag{T.4}
$$
Indeed, within the mask each leg has modulus at most $C t_0$ times the path length. The terms of degree at least three with a stiffness factor and the terms of degree at least two without this factor have absolute sums per anchor at most $C_L(Ht_0^3+t_0^2)$. The original packets with short corrections are also controlled by the path exponential. For a change at one site one need only enumerate the supports hitting it. The canonical packets cost a further fixed power of the path length, and the anchors of the regular terms can lie only within radius $C_L M s$. Summing the latter by load gives $C_L M^2 H^{-2.05}$. These bounds remain bounded as $H$ grows, and jumps of the masks are treated directly by the absolute costs at the two ends.

The support $P_\lambda$ of a covering label $\lambda$ contains both endpoints of every integer read and all positive and negative decisions, with $|P_\lambda|\le C_L M^2s_\lambda$. The list $J_\lambda$ is nonempty and fixed. The full sum requires the lists to have disjoint union $D$ and the supports to be pairwise disjoint. Using a common table with zero weights for absent terms, write
$$
 b_\lambda=\|\kappa_{\lambda,B}\|_\infty+\|\kappa_{\lambda,F}\|_\infty,\qquad
 d_\lambda=\|\kappa_{\lambda,B}-\kappa_{\lambda,F}\|_\infty .
$$
By the matching, the common activation stencils and the caps on full supports,
$$
 \begin{split}
 \sup_x\sum_{P_\lambda\ni x}e^{64s_\lambda} b_\lambda&\le C e^{-p_0^{1/4}},\\
 \|X_B-X_F\|_\infty&\le C_H V e^{-c_H\beta},\qquad
 \sup_x\sum_{P_\lambda\ni x}e^{2s_\lambda} d_\lambda
       \le C_H e^{-c_H\beta}.                                           \tag{T.5}
 \end{split}
$$
The unbounded direct terms agree one by one because the stiffnesses match exactly. The history differences of the other rows are bounded using the common activation conditions and exponential row sums, and the regular and canonical differences using the above estimates within the masks. The factor $\sqrt H$ in the final-level difference norm enters only $C_H$. The suprema in (T.5) include nonflat configurations and are computed for the exponents apart from the covering sum. One may also apply the absolute bounds per anchor in (T.4) directly on the $B$ side. Since the second square rows are nonnegative, $\operatorname{Re}X_B\le-\sum_e D_e^{\rm dir}+C_LV$. Hence the integral upper bound in (T.6) also controls the modulus of the nonflat part on the $B$ side with the covering removed, at the cost of a further factor $e^{C_LV}$.

Write $Z_*=\int_{\mathcal F} e^{X_F}\Xi_F\,d\nu$ without a seam. The integral bounds to be used repeatedly below are
$$
 Z_*\ge P e^{-C_L V\log H},\qquad
 \int e^{-\delta\sum_e D_e^{\rm dir}}\,d\nu\le P e^{C_L V\log H},
     \qquad \delta\in[(\log H)^{-12},1].                                 \tag{T.6}
$$
For the lower bound use the sheet of zero winding numbers. The real coordinate of the root is free in the fundamental interval, the other sites lie within $cH^{-1/2}$ of the root in the same lift, and the spheres use the same radius. Reduction to the fundamental domain induces the integers without repetition. The local volume is at least $cH^{-3/2}$, there are no marks, the covering is the empty product, and the row cost is at most $C_L$. For the upper bound first drop the dependence on the spheres. Put $h(y)=\exp[-c_L H\delta\min(y^2,t_0|y|)]$. Then
$\int h\le C(1+(H\delta t_0)^{-1})$ and $\sup_s\sum_{m\in\mathbb Z} h(s+Pm)\le 2+2P^{-1}\int h$, by monotonicity. First sum the integers on the nontree edges one by one. On the tree, starting from the leaves, combine the real integral at each child with the integer on the edge to its parent into one integral over the real line. The root leaves $P$. When part of the exterior is fixed, one may likewise use a forest rooted in the exterior.

On $\mathcal F^c$ there is at least one nonflat plaquette with $|u_e|\ge P/4>t_0$, and by the restricted covering cap its owner gains
$$
 e^{-F_N},\qquad
 F_N=c_{\rm cur}\sqrt\beta\sum_{j=1}^N p_j
       \ge c_L\beta^{3/2}(\log\beta)^{P_0}
$$
(the terms $j\ge N/2$ suffice). Mark one such owner and drop the compatibility restrictions for the others. The absolute sum is at most $C V e^{-F_N}\exp(C V)$. Combined with (T.4)–(T.6), this bounds the absolute integral over the nonflat region on the heat-loop side, divided by $Z_*$, by
$\exp[-F_N+C_H V]$. Since $V=O(\beta^{3/2}\log^6\beta)$, this ratio is less than $e^{-c\beta}$. The flat region requires a separate relative estimate.

## T.3 Exponential moments of a specified set of rows for the two time seams

For either time seam and every set $I$ of unoriented rows, let $B_T$ be a power of two of order $\asymp(\log H)^{16}$. Both periods are multiples of $2B_T$. With $\delta=(\log H)^{-12}$ we have
$$
 \frac1{Z_*}\int_{\mathcal F} e^{X_F}\Xi_F
        \exp\Big(\vartheta\sum_{e\in I}Y_e\Big)\,d\nu
 \le e^{C_L |I| B_T^2\log H},\qquad
 \vartheta=(1-\delta)(1-C_LD_1/B_T).                                    \tag{T.7}
$$
The normalization here is always the partition function without a seam.

**From microscopic reflection to tests inside blocks.** Divide the seam-free initial reference into two half-cylinders along two opposite block interfaces. Under reflection the integers on normal edges are reversed and the tangential orientation is kept. Fix the flat integers and the sites inside each half. The tangential winding numbers of the half-cylinders must agree, and we take the direct sum over different winding numbers. Along one separating interface, sum the tangential integers from the same tangential origin on both sides to obtain sheet labels $l_y,r_y$ at the boundary sites. If the crossing edges are oriented from left to right, flatness on every plaquette is equivalent to $k_y=r_y-l_y+h$ with $h\in\mathbb Z$ constant along one interface. Equality of the tangential winding numbers is exactly what makes this hold after going around. The same applies to the other separating interface. The two $h$ are summed independently, because no total normal winding number has been fixed. The edge weights in the interior on the two sides stay in their respective halves.

Use the sheet labels to lift the real boundary values and at the same time to change the signs of the spherical variables according to parity. Let $g$ be the operation that adds one sheet along the whole interface and simultaneously inverts the spheres. The pairing kernel of a single interface is $\sum_h K(z,g^h z')$, where $K$ is the product over edges of the real Gaussian kernels and $e^{\beta q\cdot q'}$. The Fourier representation of the Gaussian and the tensor-power representation of the powers of the scalar product show that $K$ is positive semidefinite. For finitely many boundary states $z_i$,
$$
 \frac1{2m+1}\sum_{p,q=-m}^m K(g^p z_i,g^q z_{i'})
$$
is a positive semidefinite matrix. By invariance under simultaneous sheet shifts, the coefficient of each difference $h=q-p$ on the right-hand side tends to one and is at most one. The Gaussian tail is summable, so the limit is the required kernel. For the two interfaces take the tensor product, and then the direct sum over equal tangential winding numbers. The integral form of Cauchy–Schwarz is first applied to simple functions with finitely many interior integers and a bounded real domain, and the limit is then taken by the direct Gaussian tails or by the diagonal bound for a positive kernel. The diagonal interface kernel is uniformly bounded, because the common sheet shift $h$ gives the same real difference $\pi h$ on all edges. This is reflection positivity without a seam. A negative time seam can be moved to one of the time interfaces, which inserts the simultaneous map $q\mapsto -q$ into this kernel. This map commutes with $g$, preserves $K$ and is an involution, so it is an isometry of the inner product space generated by the kernel. Hence the modulus of the pairing with a twisted seam is at most the geometric mean of the two **seam-free** pairings obtained by doubling the halves.

A test on one half at the final level may use only the interior sites and those integer edges with both endpoints in this half. By the target selection of Appendix K §1, the tree change of variables and the fitting rule between blocks preceding (K1), when we pull back by one step an output site is determined by the interior integers of its block, its sites, the reserve label and the noise of that block. The output integer between two blocks is determined by the interiors of the two blocks, the edges crossing between them and the reduction sheets of these two observations. On flat inputs there are no other branches. An output integer crossing a separating interface appears only in its own normalized conditional law and is not read by either half. Given the input and the site observations, its sum is one. The consistent flatness condition across the interface is already guaranteed by the fitting, so this sum need not be restricted further by a common output winding number. The other outputs inside each half that are not read by the test are integrated with their conditional probabilities. Therefore the product of tests on the two halves pulls back to a product of two half functions, each of which reads only the fine data of its own half, including the integers between interior blocks. Reflection exchanges the two functions, because the block average and the probabilities of the reserve labels are even about the block center, and the noise and the sheet-shift rule are covariant. Iterate level by level down to the above initial pairing. The volume constants are the same, and after removing them the same inequality holds. To move a time seam one need only invert the spheres in the whole strip between the two sections, leaving $z,k$ unchanged. Inversion at a block interface can be pulled down level by level, so the $Y_e$ and the tests before and after the move correspond under the same transformation.

**Chessboard estimate.** In a translated grid of $B_T\times B_T$ square bricks keep only those rows of $I$ whose complete row window lies in the interior of a brick with a margin of a fixed multiple of $D_1$. For each brick take the test $\exp((1-\delta)\sum Y_e)$, where the sum is over the rows retained in this brick and an empty sum gives one. First truncate all tests at one common finite constant $\ge1$. Prescribe the mirror orientation of each brick by the parities of its horizontal and vertical indices, and pull the tests back to a standard brick. Without a seam, let $J(f_1,\ldots,f_m)$, $m=V/B_T^2$, be the normalized integral with all tests placed simultaneously at their prescribed brick positions. Reflection positivity gives
$$
                  J(f_1,\ldots,f_m)\le
                  \prod_{j=1}^m J(f_j,\ldots,f_j)^{1/m}.                \tag{T.8}
$$
For the proof divide each test by the corresponding factor on the right-hand side, and take the maximum over all brick arrays formed from this finite table of tests. Arrays with all entries equal have value one. Among all maximizing arrays choose one with the longest cyclically consecutive run of equal columns. If the columns are not all equal, cut in half at one end of this run and double the half torus containing as much of the run as possible. Cauchy–Schwarz and maximality make both doubled arrays maximizing as well. Doubling produces a consecutive run of equal columns whose length is at least the smaller of twice the original length and the full length, a contradiction. Hence there is a maximizing array with all columns equal. Among such arrays apply the same argument to the rows. The even number of bricks ensures that reflection in the cuts interchanges the mirror prescriptions correctly. Therefore the maximum is one. For the negative seam first move the seam to a time interface between bricks and cut in half along this interface and the opposite one. Insertion of the isometry gives two seam-free doubled pairings. Now apply (T.8) to each. Every original brick appears twice in its doubled array, and the outer square root restores the original exponent $1/m$.

When one test is disseminated, its row windows lie inside every brick. Reflection gives relabelings of whole rows, with the same sums of squares and the same activation decisions. Different bricks have no edges in common. Hence every direct row still retains at least a fraction $\delta$. After the covering compatibility is dropped, its absolute sum is at most $e^{CV}$. By (T.4) and (T.6), the untruncated normalized integral of each array with all entries equal is at most $e^{C_L V\log H}$, where $P$ cancels. The array with all bricks empty has value one, and there are at most $|I|$ nonempty bricks. Remove the truncation by monotone convergence with the nonnegative density. The exponential moment of the retained rows is then at most $e^{C_L |I| B_T^2\log H}$. For all $B_T^2$ translations, first move the seam back to the same original coordinates. Each row is selected in at least a fraction $1-C_LD_1/B_T$ of the grids. Since $Y_e\ge0$, taking the geometric mean by the generalized Hölder inequality gives (T.7). In particular, for the empty set the partition function with the twisted seam is also at most $Z_*$.

## T.4 Marking at all scales and filling on $S^2$

On $\mathcal F$ lift to $\mathbb Z^2$ and take an integer potential $l$ and a seam potential $\epsilon_x=\pm1$ such that $d_e l=k_e$ and $\epsilon_x\epsilon_y=\eta_e$. Write
$$
 \widehat z_x=z_{[x]}+Pl_x,\qquad
 \widehat q_x=\epsilon_x(-1)^{l_x}q_{[x]} .
$$
Here $[x]$ is the projection to $\Lambda$. Over one period the real value increases by $P$ times the winding number in that direction, and the sphere is multiplied by the parity sign of the corresponding winding number and by the seam sign. The difference between neighbors has length $r_e$ in $\mathbb R\times\mathbb R^3$.

Let $f(x)=\max_{e\ni x}r_e$ and take $\alpha=\epsilon t_0$ with $\epsilon>0$ sufficiently small and fixed. Mark all sites of every lattice square on which the average of $f$ exceeds $\alpha$. Single sites and arbitrarily large squares are allowed. Project the union and denote it by $U$. Let $d$ be the integer obtained by rounding up a fixed large multiple of $D_1$. Take the connected components, with respect to eight-neighbor adjacency, of the $d$ neighborhood of $U$ in the maximum distance, and keep only the components containing an edge of $D$. Denote them by $E_i$. Both endpoints of each marked edge lie in $U$. Its list $D_i$ consists of all marked edges in $E_i$, so $D=\bigsqcup_i D_i$. Marking is done only once. The following construction samples all regions simultaneously, so that any subfamily can be replaced separately and exactly the corresponding lists are deleted.

### T.4.1 Extension and sampling

At any lift of a site in $U^c$, the average over every lattice square containing it satisfies $f\le\alpha$. For a lattice square $Q$ of side $m$ and the four-dimensional data $F=(\widehat z,\widehat q)$ we have
$$
 \frac1{|Q|}\sum_{x\in Q}|F(x)-F_Q|
 \le C m\,\frac1{|Q|}\sum_{x\in Q} f(x).
$$
To obtain this, bound the left-hand side by the mean of the differences over all pairs of sites and join each pair by a path along the two axes in succession. Each edge is used at most $m^3$ times. Starting from a prescribed site, double the scale of the square successively, and compare consecutive means using the bounded ratio of consecutive areas. For two prescribed sites $x,y$, continue until the scale is comparable to $\|x-y\|_\infty$, and then compare the means using one large square covering both final squares. The geometric sum gives
$$
               |F(x)-F(y)|\le C\alpha\|x-y\|_\infty .
$$
The upper bounds on the averages used here always hold on the covering lattice, and the scale may exceed the shortest period.

Let $A$ be the set of lifts of all prescribed sites, and first suppose that it is nonempty. Extend the real coordinate to $\mathbb R^2$ by
$\inf_{y\in A}(\widehat z_y+C\alpha\|x-y\|_\infty)$.
The triangle inequality at any fixed prescribed site shows that the infimum is finite. Translation by one period also relabels $A$ and gives the original additive periods. For each of the three spherical coordinates take the average of this infimum and the corresponding supremum, and clip it to $[-1,1]$, so that the extension commutes with a global change of sign. Within distance $c/\alpha$ of $A$ the length of the vector is at least $1/2$, and normalization gives a spherical extension with Lipschitz constant $\le C\alpha$.

Take a dyadic grid spacing $m_0\asymp c'/\alpha$ with $c'\ll c$ that divides both periods, each period being at least four times as large. This is possible because $\beta$ is increased only after $H$ is fixed. In every closed grid cell containing a prescribed site keep the above normalized extension. At the remaining undetermined vertices choose an arbitrary fixed point of the sphere for each orbit. On the undetermined edges take, for each orbit, the uniform-speed short arc between the two ends. In the antipodal case choose as tangent direction the coordinate axis with the longest projection, breaking ties in a fixed order. Under periodic translation transport the determined vertices and edges with their signs. For a cell not yet filled, scale it to the unit square. The boundary map $\Gamma$ then has a uniformly bounded Lipschitz constant, because this holds on each edge and the boundary distance is comparable to the chord distance. The $\delta_*$ tube around its antipodal curve can be covered by $C/\delta_*$ balls of radius $2\delta_*$ and has area $O(\delta_*)$ on $S^2$. Fix a small $\delta_*$ and choose from a fixed ordered $\delta_*/4$ net the first point $q_*$ at distance at least $\delta_*/2$ from $-\Gamma$. Starting from the center of the square, describe an interior point by its radial fraction $s\in[0,1]$ and the endpoint $y$ of its ray, and take
$$
            \frac{(1-s)q_*+s\Gamma(y)}
                 {|(1-s)q_*+s\Gamma(y)|}.
$$
The denominator has a fixed positive lower bound because $q_*$ is separated from the antipodes of the boundary. For the difference between two points, $|s-s'|+\min(s,s')|y-y'|$ is at most a fixed multiple of their distance, so after scaling back this filling still has Lipschitz constant $\le C\alpha$. The common edges were fixed beforehand, and splitting segments cell by cell gives the same bound globally. All choices are made once per orbit. If $A$ is empty, then in the presence of marks the only component is the whole torus, and one may take the same grid filling with zero integer winding numbers and a constant real field, retaining the time sign. If there are no marks, no change is needed.

Near the extended value at each selected site sample independently, with respect to the spherical probability and Lebesgue measure on the line, from the normalized measure on the product of small balls of radius $c''t_0$. Extend the samples by the above periodicity rules and keep the original lift at the unselected sites. Reduce the real values to the fundamental domain to obtain a new integer potential $l'$ and $k'=dl'$, and reduce the spheres by $\epsilon_x(-1)^{l'_x}$. Then flatness is preserved, and the integers on edges with both ends unchanged do not change. Every exterior neighbor of a selected region lies in $U^c$, because the $d$ layers around an interior marked site already belong to the same component. Hence the new interior edges and the edges crossing the boundary have length at most $C\alpha+C c''t_0<t_0$. There are no nearest-neighbor edges between different selected regions. All samples can be made once in advance, and afterwards only the samples of an arbitrary chosen subfamily are used. If the whole torus is one selected region, add in addition a common real translation, uniform modulo $P$, and then reduce. This does not change the increments. The construction contains only countably many decisions on squares, countable distance cones, choices from finite nets, explicit orbit representatives and measurable sampling, so it gives a measurable kernel.

Let $E$ be the union of the selected regions and $k_0=|E|>0$. Given the original configuration, the conditional density of all new sites and incident integers, relative to the corresponding product measure and counting measure, is at most
$$
                   e^{C_L k_0\log H}\,
                   P^{-1_{\{E=\Lambda\}}}.                               \tag{T.9}
$$
The volume of the small ball at each site is at least $c t_0^3$, and the real interval is shorter than $P$. Given the translation and the reduced value there is at most one preimage, and the induced integers cause no additional density loss. For the whole torus choose any root site. Given its reduced real value, the allowed translations on the circle of length $P$ have length at most $2c''t_0$. Integration over the translation gives an additional $C t_0/P$, that is, (T.9). The whole torus can only be a single connected component, so this step is compatible with first sampling and then replacing by subfamilies.

### T.4.2 Energy

Let $I_E$ be the set of rows whose centers are at distance at most $C'D_1$ from $E$. It contains all rows that change and the direct rows incident to $E$. First fix $C'$ and then take $d$ so large that all sites read by $I_E$ are at distance less than $d/2$ from $E$. We have
$$
 |I_E|\le C_L d^2 k_0,\qquad
 \sum_{e\in I_E}Y_e(\zeta)\ge c_L p_0^2 k_0/d^2,\qquad
 \sum_{e\in I_E}Y_e(\zeta')\le C_L d^2 p_0^2 k_0 .                        \tag{T.10}
$$
To prove the middle bound it suffices, for each selected region, to take finitely many images of generating marked squares covering all its marked sites. The image of a square is, in each of the two directions, a segment or the whole period. The multiplicities of the positions covered differ by at most a factor of two in each direction, so the average without multiplicity satisfies $f>\alpha/4$. Select disjoint images greedily in decreasing order of side length. Every image discarded because it meets a larger one lies in a fixed enlargement of the larger one, since in each coordinate the projections are intersecting periodic intervals. An image of side $m$ has area $\min(m,w)\min(m,u)$. Enlargement by a fixed factor followed by a thickening by $d$ multiplies the area by at most $C d^2$, so the total area of the selected disjoint images is at least $c k_0/d^2$.

In each such image choose at each site an edge attaining $f$. If the sites with $f>t_0$ provide at least half of the total sum, the linear branch gives an energy of at least $c_L Ht_0\alpha$ per unit area. Otherwise the sum of the squares of the small increments gives, by Cauchy–Schwarz, $c_L H\alpha^2$ per unit area. Each edge is used at most by its two endpoints and lies in $I_E$. The middle bound follows from $H\alpha^2=\epsilon^2p_0^2$. For the last bound, after the filling $I_E$ does not read any marked site of an unselected component, because the $d$ neighborhoods of those sites also belong to the corresponding unselected component. None of the remaining edges read exceeds the threshold, and the direct terms and the second rows are each at most $C_Lp_0^2$.

## T.5 Integral gain from one specified replacement

Specify the **exact sets of sites** of the original selected regions. The restriction $\mathcal Q$ may include any further measurable restriction depending only on the original configuration. Fill all these regions to obtain $\zeta'$. We have
$$
 \frac1{Z_*}\int_{\mathcal Q\subset\mathcal F}
       e^{X_F(\zeta)}{\bf E}_{\rm fill\mid\zeta}\Xi_F(\zeta')\,d\nu(\zeta)
             \le \exp(-c_L p_0^2 k_0/d^2).                              \tag{T.11}
$$
For $k_0=0$ use the empty-set case of (T.7). For $k_0>0$ let $D_E(\zeta)$ be the sum of the original direct energies over the edges incident to $E$, counting each edge once. By (T.4) and (T.10), first retain half of the original energy for the integration, and then lower the coefficient of the new energy from one to $\vartheta$. This gives
$$
 X_F(\zeta)-X_F(\zeta')\le C_L k_0-c'_L p_0^2 k_0/d^2
      +\vartheta\sum_{e\in I_E}Y_e(\zeta')-\tfrac12 D_E(\zeta).
$$
Since $(1-\vartheta)d^4=o(1)$, the part of the new energy given up is at most one quarter of the original gain.

The full $e^{X_F}\Xi_F$ is nonnegative. If this is known only for an almost-everywhere version, then (T.9) and the product measure at the unchanged sites show that it also holds almost everywhere in the filling integral. On a fixed torus there are only finitely many choices of site sets, and at most countably many integers and labels are involved. Replace the conditional density by the upper bound (T.9). Fix the exterior sites and the integers on exterior edges, integrate separately over the original and new copies of the interior real variables and incident integers, and keep the new configuration flat. Drop the original geometric and integer restrictions. When $E\ne\Lambda$, attach each interior connected block to an unchanged exterior site and integrate the original variables by the forest algorithm of (T.6) with this site as root. The cost is at most $e^{C_L k_0\log H}$. If there are several interior blocks, they need not be connected to one another. If $E=\Lambda$, the original integral has one additional root factor $P$, which exactly cancels the $1/P$ in (T.9). The remaining upper bound is thus
$$
 e^{C_L k_0\log H-c'_L p_0^2 k_0/d^2}
  \frac1{Z_*}\int_{\mathcal F}e^{X_F}\Xi_F
                 \exp\Big(\vartheta\sum_{e\in I_E}Y_e\Big)\,d\nu .
$$
Here $I_E$ is already determined by the fixed site set. By (T.7) the logarithm of the entire additional cost is at most $C_L k_0 d^2 B_T^2\log H$. We have $d\asymp_L\log^2 H$ and $B_T\asymp(\log H)^{16}$, and for $P_0\ge22$ we have $2P_0-4>37$. Absorbing the cost gives (T.11). The whole argument uses only conditional densities and does not require the replacement map to be injective.

## T.6 Integral comparison of signed forced coverings

We now prove
$$
 \frac1{Z_*}\int_{\mathcal F}e^{X_F}|\Xi_B-\Xi_F|\,d\nu
              \le \exp\Big(\sum_\lambda d_\lambda e^{2s_\lambda}\Big)-1 . \tag{T.12}
$$
The key is to keep the remaining **full** reference sum until the end, since partial sums subject to exclusion restrictions may have signs.

Fix the original marking and all filling samples. Let $I$ be the index set of the regions not yet filled and $\zeta(I)$ the corresponding configuration. By construction $D(\zeta(I))=\bigsqcup_{i\in I}D_i$, with no new marking. Write $\Xi(I),\widetilde\Xi(I)$ for the covering sums of the two models at this configuration, the former being the reference. For a full covering form the bipartite graph with the selected labels on one side and all active regions $E_i,\ i\in I$, on the other, joining a label and a region when they intersect. Every label and every region has at least one edge, because the specified lists are nonempty and cover exactly. A connected group $U$ consumes the entire lists of the regions it meets. Denote the set of indices of these regions by $B_U$. The enlarged support $S_U$ is the union of all label supports and region site sets in the group, and the weights $w_U,\widetilde w_U$ are the products of the corresponding label weights. The enlarged supports of different groups are disjoint. In the converse enumeration of a group, require that the supports of its members be compatible in the original sense, that the lists of its members partition exactly, without overlap, the lists of the regions touched, that all active regions touched be listed, and that the group be connected. Options whose actual weight is zero may still be listed. These rules look only at the original geometry and the fixed lists.

Take $S$ disjoint from all active regions, and let $\Xi(I;S)$ be the full reference sum over coverings all of whose enlarged supports avoid $S$. Given a family $\mathcal A$ of mutually compatible groups, write $B_{\mathcal A},S_{\mathcal A}$ for the respective unions. If these groups are prescribed to be selected, the remaining labels give exactly $\Xi(I\setminus B_{\mathcal A};S_{\mathcal A})$. The proof is as follows.

* The remaining groups avoid $S_{\mathcal A}$, in particular all newly filled sites. A label reading an incident integer must contain the changed site, because it contains both endpoints. None of the changes is visible to the variables, masks or negative answers of the remaining labels, whose weights equal their original values. What is left is exactly the set of unconsumed lists.
* Conversely, a remaining group avoiding $S_{\mathcal A}$ does not touch a restored region when the original active set is restored. Otherwise one of its labels or region site sets would already have met $S_{\mathcal A}$. This group is not joined to the selected groups, and its original connectedness and weight are both preserved. Hence there is no repetition and no omission.

Apply inclusion–exclusion to the groupwise indicators of avoiding $S$, and then expand full coverings in the differences of the group weights. This gives the two identities
$$
 \begin{split}
 \Xi(I;S)
 &=\sum_{\mathcal A:\ S_U\cap S\ne\varnothing\ (\forall U\in\mathcal A)}
       (-1)^{|\mathcal A|}\prod_{U\in\mathcal A} w_U(\zeta(I))\;
          \Xi(I\setminus B_{\mathcal A};S_{\mathcal A}),\\
 \widetilde\Xi(I)-\Xi(I)
 &=\sum_{\mathcal A\ne\varnothing}
       \prod_{U\in\mathcal A}(\widetilde w_U-w_U)(\zeta(I))\;
          \Xi(I\setminus B_{\mathcal A};S_{\mathcal A}).
 \end{split}                                                            \tag{T.13}
$$
All families of groups are compatible in the above sense. The empty family in the first formula gives the full sum $\Xi(I)$, because in the inclusion–exclusion the remaining unspecified groups have been released from the restriction on $S$ and are restricted only by $S_{\mathcal A}$. Apply the first formula to each background in the second. Every nonempty generation consumes at least one original region. When the recursion terminates, what remains is a full reference sum.

Now take absolute values. For each group of the first generation telescope the product difference once, marking one label in a fixed order of labels and assigning it $d_\lambda$. The other labels and all descendant labels receive $b_\lambda$. Encode the selected groups successively as a forest.

1. Within each group take the labels and the exact region site sets as vertices, and take a fixed spanning tree of the bipartite intersection graph. The marked labels of the first generation are the roots. By the first formula every later group meets the enlarged support of some group in the preceding generation. In the two trees of these two groups choose a pair of intersecting vertices and add an edge of a second type pointing to the preceding generation. The choice can be made in a fixed order, and the intersection point is used only for the estimate. Each later group has exactly one parent group, so we obtain a forest.
2. Regions are not repeated, because they are consumed as soon as they are touched. Labels are not repeated either, because their fixed nonempty lists have been consumed at their first use. Deleting the edges of the second type recovers the groups, and these edges give the generation and the root to which each group belongs. For a given original configuration, starting from the root generation one can check the original inventory, intersections, internal connectedness and compatibility conditions at each step, determine the telescoping term from the mark, and obtain the regions filled at each stage. No additional subsets are taken for the unconsumed regions. All decisions depending on the values after filling are kept in the label weights and are removed by their suprema. Hence, for a given forest, the restrictions imposed on the original configuration form a $\mathcal Q$ determined before the filling. The determined generations use the same samples repeatedly, and the final full sum is exactly the one obtained by filling all consumed site sets at once. Averaging and integrating by (T.11) gives each consumed region $E$ the price $e^{-c_Lp_0^2|E|/d^2}$.
3. Put $R=C_LM^2\ge1$, and let the size be the number of sites of a region or the load of a label. There are at most $C^j$ eight-connected sets of $j$ sites through a given site, because a spanning tree has a traversal of length at most $2j$ starting from this site, with at most eight choices at each step. By (T.5) and (T.11), for sufficiently large $H$,
$$
 \sup_x\sum_{E\ni x}e^{2|E|-c_Lp_0^2 |E|/d^2}<\frac1{16R},\qquad
 \sup_x\sum_{\lambda:P_\lambda\ni x}e^{2s_\lambda} b_\lambda<\frac1{16R}.
$$
A parent vertex of size $s$ has at most $Rs$ intersection points, and there are two types of edges, so the sum over a single child, including the reserve $e^{s_{\rm child}}$, is at most $s/4$. The children are unordered and distinct. Count ordered lists, divide by the factorials and then drop the exclusions. Induction on the height bounds the sum over all descendants by $e^s$. A root is therefore charged at most $e^{2s_\lambda}d_\lambda$. Treating the nonempty families of roots in the same way as unordered sums gives (T.12).

In a countable table every original covering has length at most the number of edges, and by (T.5) the sum of the moduli of all weights is bounded on a fixed torus. The depth of (T.13) is at most the number of regions, and each level is an absolutely summable list of finite multiplicity, so these operations can be carried out directly on the full countable table. After integration the positive forest sum provides the control. We need not assume that sums over a truncated covering table are also nonnegative.

## T.7 Return to the microscopic seams and winding numbers

By (T.5), $\sum_\lambda d_\lambda e^{2s_\lambda}\le C_H V e^{-c_H\beta}$. On $\mathcal F$ the empty-set case of (T.7) and (T.12) give $\int e^{X_F}|\Xi_B|\,d\nu\le Z_*(1+O(e^{-c\beta}))$. Here and below $c>0$ is decreased as appropriate. Use $|e^v-1|\le |v|e^{|v|}$ to replace the exponent and then (T.12) to replace the forced sum. The sum of the two errors is at most $O(e^{-c\beta})Z_*$, and this remains true after insertion of a common multiplier of modulus one. Take this multiplier to be the actual final-level phase on the heat-loop side. The nonflat part is counted separately by T.2.

In the flat case the sum of the time increments at the final level is $P w k_t$, where $k_t$ is the temporal winding number with the positive direction as in T.1. The sum of the initial unscaled real increments is $\pi X k_t$. Since the winding numbers are preserved, the final-level phase $e^{i\theta P w k_t}$ corresponds for the reference exactly to the initial $\varphi=\theta Pw/(\pi X)$. For each time length only $\varphi\in\mathbb R$ is used, which makes the phase have modulus one. For each model $M'=B,F$ write the scalar per microscopic site as
$$
 s_{M'}=s_{M'}^{\rm init}+\sum_{h=0}^{N-1} L^{-2(h+1)}s_{M',h}^{\rm step},
$$
where the scalar of step $h$ is counted per output site of that step. The two time lengths and the two seams have exactly the same bulk tables, and all periodic corrections are kept in terms with supports. The normalized observations preserve the total integral, so $Z_*=e^{-s_F Xn_u}Z^F_+(0;u)$, and the above comparison gives (T.1) with $\mathfrak s=s_B-s_F$.

Denote by $Z^Q_{\eta,\xi}$ the partition function of the Wilson model with time sign $\eta$ and space sign $\xi$. Let $Z_G$ be the real Gaussian integral at zero winding numbers in the flat reference. Then
$$
 Z^F_\eta(\varphi;u)=Z_G(u)\sum_{k_x,k_t\in\mathbb Z}
 e^{i\varphi\pi X k_t}
 \exp\left[-\frac{\pi^2}2\left(c_x\frac{u}{w}k_x^2+
                                       c_t\frac{w}{u}k_t^2\right)\right]
 Z^Q_{\eta(-1)^{k_t},(-1)^{k_x}}(u).                                    \tag{T.14}
$$
Indeed, fix the winding numbers and use an integer site potential to move all integers to two cuts. Two such potentials differ by a constant, so the potential is unique once it is set to zero at one root. The accompanying changes of sign of the spheres preserve the probability area, and the two remaining cuts change exactly the two seams. Take $v$ as the real variable. The root is free in an interval of length $\pi$, and summation over the potential turns the integration at every other site into the whole real line. The measure contains $R_N^{Xn_u}$. Finally separate the uniform slopes $\pi k_x/X,\pi k_t/n_u$ in the two directions. They are orthogonal to the gradients of the periodic fluctuations, which gives (T.14).

The winding errors must be estimated within the **same parity sector**. Expand the exponential of each edge as a power series in the three components. This converges absolutely in a fixed volume. The integral of a monomial on the sphere at a single site vanishes if some degree is odd and is nonnegative otherwise. Hence there are $A_\nu\ge0$ with
$$
 Z^Q_{\eta,\xi}=\sum_\nu A_\nu\eta^{N_t(\nu)}\xi^{N_x(\nu)},
$$
where $N_t,N_x$ are the total degrees crossing the corresponding cuts. For each pair of winding numbers,
$$
 \left|\tfrac12\sum_\eta\eta^\ell Z^Q_{\eta(-1)^{k_t},(-1)^{k_x}}\right|
 =
 \left|(-1)^{\ell k_t}\sum_{N_t\equiv\ell\ (2)}
              A_\nu(-1)^{k_x N_x(\nu)}\right|\le Z^Q_\ell.
$$
The term with zero winding numbers is exactly $Z^Q_\ell$. That $Z^Q_1>0$ can also be seen directly by taking first powers of a single component on the edges of one cycle winding around time. Therefore
$$
 \left|\frac{Z^F_\ell(\varphi;u)}{Z_G(u)Z^Q_\ell(u)}-1\right|
 \le \sum_{(k_x,k_t)\ne(0,0)}
         e^{-\pi^2(c_x u k_x^2/w+c_t w k_t^2/u)/2}
 \le C e^{-c\beta\min(u/w,w/u)}=o(1).
$$
Here $\beta t/w\asymp\sqrt\beta\log^2\beta$ may be smaller than $t$, so one may not first estimate the spatial winding error by the full trace and then divide by the trace of the odd sector. For the full trace without a seam we likewise have $Z^F_+(0;u)=Z_G(u)Z^Q_{+,+}(u)(1+o(1))$. By (T.2), $Z^Q_{+,+}=Z^Q_0+Z^Q_1\le e^{Ct} Z^Q_\ell$, so the other error in (T.1) is relatively at most $C e^{-c\beta+Ct}=o(1)$. By the bound $m/a\le\log 12$ in (G17) and $u\le2t$, one may take $C=2\log12+1$ here. The exponential decay constant $c>0$ may depend on the fixed $H$. It comes from $\rho^N$, $L^{-N}$ and the smaller curvature remainder after absorption of the volume polynomials, and $t=o(\beta)$. The sector traces of the heat loop are positive and so is the leading term. Taking logarithms gives
$$
 \log Z^B_\ell(u)=\mathfrak s Xn_u+\log Z_G(u)+\log Z^Q_\ell(u)+o(1).
                                                                         \tag{T.15}
$$

## T.8 The zero mode and trace doubling

Let $D_x,D_t$ denote the positive nearest-neighbor Laplacians in the two directions of the initial rectangle, and put $n=n_u$. In the unit-normalized coordinate of the constant vector, the fundamental interval of the root corresponds to the length $\pi\sqrt{nX}$, which does not depend on the other orthogonal coordinates. Hence
$$
 Z_G(u)=R_N^{nX}
 \frac{\pi\sqrt{nX}(2\pi/c_t)^{(nX-1)/2}}
            {\sqrt{\det'(D_t+(c_x/c_t)D_x)}} .
$$
Take the transverse momentum $k=2\pi j/X$ in one centered period, with $2\cosh\gamma(k)=2+4(c_x/c_t)\sin^2(k/2)$. For $k\ne0$ take the product over the time frequencies using
$2\cosh\gamma-2\cos p=e^\gamma(1-e^{-\gamma+ip})(1-e^{-\gamma-ip})$.
For $k=0$ the product with zero omitted uses $\prod_{j=1}^{n-1}(1-e^{2\pi i j/n})=n$. Together these give
$$
 \sqrt{\det'}=n\prod_{k\ne0}2\sinh(n\gamma(k)/2).
$$
The two factors in $n$ combine to give $\pi\sqrt{X/n}$, so the logarithm contains no separate $\log n$. The doubling difference eliminates all terms linear in $n$. What remains is the prefactor
$\log(\pi\sqrt{X/n}\sqrt{c_t/(2\pi)})+\tfrac12\log 2$
(here $n=n_t$), and the sum of $\log(1-e^{-n\gamma})$ and the corresponding terms at the doubled time length. Since $\gamma(k)\ge c|k|$ and $-\log(1-e^{-x})$ is monotone and integrable on the positive half-line, the absolute sum is $\le CX/n$. Therefore
$$
 |2\log Z_G(t)-\log Z_G(2t)|\le C(1+\log\beta+w/t)=o(t),
$$
where the last equality uses $w/t^2\asymp(\log\beta)^{-6}$.

From (T.15) form the ratio and the doubling difference separately. The area terms cancel exactly, and in the parity ratio the Gaussian terms also cancel exactly. For the even sector use (T.2). For the odd sector add twice the logarithm of the ratio at time length $t$ minus the logarithm of the ratio at time length $2t$. The terms linear in the mass cancel. Hence
$$
 \log(Z^B_1(t)/Z^B_0(t))=-t\,m(\beta)/a+o(t),\qquad
 2\log Z^B_\ell(t)-\log Z^B_\ell(2t)=o(t).
$$
The trace of the $n_t$-th power of the positive operator $\mathcal T_\ell$ is finite and nonzero, so the operator is compact and its norm is an eigenvalue. Divide the eigenvalues by $\tau_\ell$ to obtain $x_i\in[0,1]$, at least one of which equals one. Then $1\le\sum x_i^{2n_t}\le\sum x_i^{n_t}$, that is,
$$
 0\le\log Z^B_\ell(t)-n_t\log\tau_\ell
         \le 2\log Z^B_\ell(t)-\log Z^B_\ell(2t)=o(t).
$$
Subtracting and dividing by $n_t=t/a$ gives (T.3), with precision $o(a)$ in lattice units.
