# Low-temperature asymptotics of the exponential mass in the square-lattice O(3) model

**Abstract** We consider the zero-field classical Heisenberg model on the square lattice, with each bond counted once, in the unpinned thermodynamic limit with periodic boundary conditions. We prove that for all sufficiently large real $\beta$ the logarithmic decay rate $m(\beta)$ of the axial spin correlation exists and satisfies $m(\beta)\sim (8/e)\sqrt{32}\,e^{\pi/2}(2\pi\beta)e^{-2\pi\beta}$. We first match the four stiffnesses of the spherical field and the real lift simultaneously. Parity-projected partition functions at two time lengths then relate the lattice exponential mass to a spectral difference for a polar heat loop. We compute the parity cost from the paired spectrum of a three-color contact operator. A low-frequency test determines the finite coupling shift that survives in the exponent. The arguments for the ordinary spherical trajectory and the spin spectrum use theorems from the OpenAI preprints listed at the end of the paper.

## 1 Model, result and normalization

On $\Lambda_D=(\mathbb Z/D\mathbb Z)^2$ take $q_x\in S^2\subset\mathbb R^3$. Relative to the product of the uniform probability measures $d\mu$ on the sphere, the density is proportional to
$$
 \exp\left(\beta\sum_{\{x,y\}\in E(\Lambda_D)}q_x\cdot q_y\right).
$$
$E$ consists of the unordered nearest-neighbor bonds, each counted once. For each fixed continuous local function, take the limit of its periodic expectations as $D$ tends to infinity through powers of two and denote the resulting expectation by $\langle\,\cdot\,\rangle_\beta$. There is no pinning. We use the periodic thermodynamic limit state, equivalently the limit in square boxes with free boundary conditions. The proof needs only an exhaustion by dyadic square tori. We make no assertion of uniqueness among all DLR states.

**Theorem 1** For all sufficiently large real $\beta$ the above limit exists, the axial exponential mass exists and is strictly positive, and
$$
 m(\beta)=-\lim_{r\to\infty}\frac1r\log \langle q_0\cdot q_{r e_1}\rangle_\beta,\qquad
 \lim_{\beta\to\infty}\frac{m(\beta)}{2\pi\beta e^{-2\pi\beta}}
 =\frac8e\sqrt{32}\,e^{\pi/2}.                                              \tag{I}
$$
The distance $r$ runs through the positive integers. We take $r\to\infty$ at fixed temperature. One lattice time step has length one.

The constant for the exponential correlation length comes from the mass prediction of [HMN] and the lattice normalization in [CEPS], Eqs. (1) and (3). Setting $N$ equal to 3 in the latter and taking the reciprocal of the exponential length gives the right-hand side of (I). We use the blocking, spectral comparison and heat-loop methods of [Sharp], [O3], [Pole] and [O4]. All four are cited as **preprints that have not undergone peer review**. Section 7 specifies the versions. The exact mass result in [O4] concerns the four-component spherical model. For three components we give local estimates with a real lift, a finite-circle spectral calculation and a calibration of the lattice stiffnesses. For the physical background of the spin-one gas see [CJW] and [EST]. These attributions imply no claim of priority. The proof takes as inputs the plane limit, ordinary trajectory and square-torus comparisons of [O3], the general-dimensional formulas of [Sharp] and the covariance bound for even observables of [Pole]. We do not reprove those results. We use the methods of [O4] without invoking its mass theorem.

### 1.1 Strategy of the proof

The ordinary spherical model first sets the unit of length $a^{-1}$. At this stage we need only positive upper and lower bounds on the mass in these units. Separately, we match four stiffnesses between the heat loop and a flat reference model with a real variable. Using the same parameters for both seams and both time lengths gives
$$
 m(\beta)=\log\tau_0-\log\tau_1+o(a).
$$
Here $\tau_\ell$ is the largest heat-loop eigenvalue in the sector of particle-number parity $\ell$. An independent calculation of the spectral difference on the right gives $128\pi b e^{-2\pi b}(1+o(1))$. The heat-loop parameter $b$ differs from $\beta$ by a bounded amount. Since this difference enters the exponent, we must determine its constant term by short-scale observations. We combine the three error estimates only at the end.

The proof has two independent calculations. Sections 2–4 derive the spectral difference formula above and the matching parameters from the lattice model. Section 5 evaluates the difference at given heat-loop parameters. Section 6 uses only the matching conclusion of the first calculation to determine $b-\beta$ and then combines the two calculations. Section 7 lists the appendices and references.

The proof of the local transformation is lengthy. To check §2, one may start with the free quadratic form in Appendix D and the one-step integral in Appendix K. Appendix C then gives the exact regrouping, Appendix A bounds the coefficients and remainders at each regrouping, and Appendix B proves that the same bulk coefficients are extracted on finite tori. Appendix E uses only the finite-order calculations and regrouping rules to establish the initial heat-strip data. The detailed derivations for the remaining sections appear, in order, in Appendices G, T, P and S, and H.

### 1.2 Common scales

Fix a sufficiently large power of two $L$ and choose a sufficiently large constant $H$ later. Set
$$
 \gamma=\frac{\log L}{2\pi},\quad H_j=H+\gamma j,\quad
 \beta=H_N+\frac{1}{2\pi}\log(H_N/H)+s,\quad |s|\le R,\qquad a=L^{-N}.
$$
We fix $R$ large enough to cover every sufficiently large real $\beta$. Adjacent representations may overlap, in which case we take either one. In particular,
$$
 a=e^{2\pi(H+s)}\frac{H_N}{H}e^{-2\pi\beta}\asymp_{H,L}\beta e^{-2\pi\beta}.
$$
Here $N$ is the number of transformations, $j$ the number of steps remaining and $h=N-j$ the number already taken.

Let $t,w$ be the powers of two obtained by rounding the following two scales upward, respectively. Denote the microscopic time length and width by $n,X$, with
$$
 t\asymp\sqrt\beta\,(\log\beta)^4,\quad w\asymp\beta(\log\beta)^2,\quad
 n=t/a,\quad X=w/a .
$$
We also use time length $2n$ at the same spatial length $X$. In $Z_\eta(t)$ we suppress $X$. Replacing $t$ by $2t$ also doubles $n$. For time seam $\eta=\pm1$ define
$$
 Z_\ell=\tfrac12\{Z_++(-1)^\ell Z_-\},\qquad \ell=0,1 .
$$
Subscripts $+$ and $-$ indicate seams, and $0,1$ indicate projections. Write $x$ for space and $t$ for time. A positive time edge points from row $j+1$ to row $j$. Square-lattice symmetry interchanges the two directions. From now on $r$ denotes a heat-loop parameter.

### 1.3 Three partition functions

**Spherical model $Q$.** Use the local weights of Theorem 1. Multiply the scalar product across a specified time cut by $\eta$. Denote the corresponding bond factor by $\eta_e$, setting it to one elsewhere.

**Flat reference $F$.** The single-site space is $(S^2\times\mathbb R)/((q,v)\sim(-q,v+\pi))$. At each site choose a fundamental interval and integrate against $d\mu(q)\,dz$, where $z=R_N v,\ R_j=\sqrt{\beta/H_j}$. Assign an integer $k_e$ to each positive edge and its negative to the reverse edge, requiring $dk=0$ on every plaquette. Put $u_e^v=d_ev+\pi k_e$, where $d_e$ means the terminal value minus the initial value. Sum over all admissible integers with integrand
$$
 \exp\left\{\beta\sum_e(-1)^{k_e}\eta_e\,q_{e^-}\cdot q_{e^+}
 -\frac12\sum_{i=x,t}c_i\sum_{e\parallel i}(u_e^v)^2
 +i\varphi\sum_{e\parallel t}u_e^v\right\}.
$$
Changing representatives shifts the integers accordingly. The oriented sums of $k$ along the spatial and temporal periods are the winding numbers. At zero winding one can choose a single lift on the torus, and the spherical and real Gaussian factors separate. In the local representation the spherical constant $2\beta$ per site enters the area term.

**Polar heat loop $B$.** On the same quotient space take loops of circumference $W=Xr/b$. Each row carries the heat-trace measure with generator $(\Delta_{S^2}+\partial_v^2)/2$. We retain its total mass, the trace of the heat semigroup. Put $G=e^{iv}q$ and multiply the weight of each pair of adjacent rows by
$$
 \exp\left\{b^2\eta_e\int_0^W G_j(y)\cdot\overline{G_{j+1}(y)}\,dy\right\}.
$$
Divide the circle into steps of length $r/b$ to obtain $X$ strips, each with vertical interaction strength $br$. Expanding the exponential gives weight $b^2$ per particle. Phase conservation between rows forces the same particle number on every row, so a negative seam detects precisely its parity.

Throughout we work in any fixed bounded range of the deviations specified by $b=\beta+O(1)$, $r=1+O(\beta^{-1})$ and $c_i=\beta+O(1)$. The real phase coefficient $\varphi$ is arbitrary. In the flat sector the phase depends only on the winding numbers.

## 2 The local transformation with a real lift

### 2.1 Representation of the density

We specify a common representation for the two microscopic starting points and prove the required one-step comparison. The row decomposition, smooth cutoffs and local supports follow the method of [O4] §7. We calculate the spherical components in the tangent plane to $S^2$. Below $B$ denotes the local spherical stiffness, while the superscript $B$ on a partition function still denotes the heat loop. Set
$$
 J=H_j,\quad M=M_j=\lceil(\log J)^2\rceil,\quad
 p=p_j=(\log J)^{P_0},\quad t_j=p/\sqrt J,\quad g=B^{-1/2}.
$$
In one-step calculations Appendices A–E and K also write $t=t_j$ and $w=z=R_jv$. Put $\mathcal P_j=\pi R_j$, $u_e=d_e z+\mathcal P_j k_e$ and $\sigma_e=(-1)^{k_e}\eta_e$, and define
$$
 \nabla_e q=q_{e^+}-\sigma_e q_{e^-},\qquad r_e^2=|\nabla_e q|^2+u_e^2,\qquad
 D_{\rm bad}=\{e:r_e>t_j\}.
$$
Call the edges in $D_{\rm bad}$ marked edges. A prime denotes the output level $j-1$. We have $T=R_j/R_{j-1}$ and $T^2=J'/J$. The coarse real increment in input units is $Tu'_E$, whereas marking always uses the physical real increment at the given level. Write the local stiffness vector as
$$
 {\bf a}=(B/l_q,B l_q,B\chi/l_z,B\chi l_z).
$$
We require $B/J,\chi\in[1/2,2]$ and take the shape parameters $l_q,l_z$ in a fixed narrow positive interval containing 1. The operations are defined on a slightly larger compact interval. The shortest period must be $\ge C_{\rm adm}M_j$. For a further step we partition into whole blocks and impose the same minimum-period condition on the output.

For each color at its current shape, start from the corresponding bare scalar kernel and iterate the free map $h$ times,
$$
 K^+=I-Q(K+Q^*Q)^{-1}Q^* .
$$
Here $Q$ denotes the centered nonnegative block average of [Appendix D](附录D-自由核.md) §1, as in [O3] (3.2). When the shape changes, recompute the entire free recursion at the new shape. Split each color's quadratic form into a direct difference $\sqrt{c_0}\,d$ and the remaining square rows $X_{2,e}$. The latter may have several components. Truncate them to a finite stencil and correct their response to constant slopes. The spherical input uses signed transport, and the real input is $\sqrt\chi\,u$. Take $0<d_0<c_0/16$ and set
$$
 h_e=|\nabla_e q|^2+\chi u_e^2,\qquad
 S_j(e)=
 \begin{cases}
 c_0h_e/2 & r_e\le t_j,\\
 d_0 t_j h_e/r_e & r_e>t_j .
 \end{cases}
$$
If every $f$ in the second row's finite stencil and its transport paths satisfies $r_f\le t_j e^{d(e,f)/R_*}$ and there is no marked edge within a fixed distance $D_0$ of the center, set $m_e=1$. Otherwise set it to zero. Take $1/R_*$ smaller than a small fraction of the common exponential decay rate of the square rows. Query only the indicated finite set, including positions with zero coefficients. Write
$$
 E^{\rm num}_{\bf a}=B\sum_e\{S_j(e)+m_e|X_{2,e}|^2/2\}.
$$
For a heat-strip row involving both endpoints, apply the same activation condition at the strip center. For the row decompositions, paths and cutoff radii see Appendix D §§3–6, [Appendix E](附录E-球面热条.md) §§2 and 6, and [Appendix K](附录K-局部积分与预测.md) §1.

Each local term below has an anchor, a full support and a positive integer $s_X$. Record the support by balls of radius $O(M)$ and connecting paths, including all data read, edge integers, transport paths, positive and negative queries for marks, covariance windows and masks. We call $s_X$ the load. The record has at most $CM^2s_X$ sites and total length at most $CMs_X$ for the connections between centers. Write $n_*$ for the shortest period. We call all terms of load $\ge c_{\rm w}n_*/M$ winding terms, using the record before folding. All other terms lift uniquely to the covering lattice once anchored. The indicator $1_X$ of a graph requires all its designated edges to be unmarked. Extend the local function smoothly in the fixed chart $r_e<4t_j$ and set the whole product to zero off the graph. Continue the real coordinate within the chart.

Relative to $\prod d\mu(q)\,dz$ and counting measure on the edge integers, the density is
$$
 \begin{split}
 {\cal D}={}&\exp\!\left\{V|\Lambda|+i\theta\sum_{e\parallel t}u_e
  -E^{\rm num}_{\bf a}-\sum_\alpha1_{X_\alpha}P_\alpha-\sum_X1_X f_X\right\}\Xi,\\
 \Xi={}&\sum_{\Gamma:\,\bigsqcup_{\ell\in\Gamma}J_\ell=D_{\rm bad}}
              \prod_{\ell\in\Gamma}k_\ell .                            \tag{2.1}
 \end{split}
$$
$\theta$ is real with no upper bound. The full supports of the terms in $\Gamma$, denoted by $P_\ell$, are pairwise disjoint on the current lattice. When generated from the previous level they are grouped by intersections of projected supports as in Appendix C §C.1. Each term has a fixed nonempty edge set $J_\ell$ called its list, and a bounded measurable weight $k_\ell$ that vanishes if the list contains an unmarked edge. Each mark must have exactly one owner. In the absence of marks $\Xi=1$. The notation $P_\alpha$ denotes the canonical polynomials below with their prefactors included, whereas $P_\ell$ denotes only a covering support. We extract polynomials and remainders from the negative logarithm. Thus the constants and phases extracted from the local logarithm have the opposite sign to the terms retained in the negative logarithm.

At anchor $o$ use as relative fields the orthogonal projection onto $q_o^\perp$ of the spherical value transported back along the prescribed path, and the sum of the real increments along that path. Write ordered monomials in a fixed basis of $O(2)$-invariant tensors. For $B^a$ times a field monomial of degree $n$, assign order $n-2a$. In order we retain
$$
 BP_3,\quad BP_4,\ I_2,\quad BP_5,\ I_3,\quad BP_6,\ I_4,\ B^{-1}J_2 .       \tag{2.2}
$$
Each subscript denotes the field degree. We call these eight classes slots. After removing the indicated power of $B$, multiply the absolute value of each coefficient by $(1+u)^2e^{\sigma u}$, where $u$ is one plus the sum of the leg path lengths counted with multiplicity. The norm is the supremum of the sums per anchor. Fix $\sigma>0$ sufficiently small. For each quadratic term first combine the reflected images at the same anchor, then subtract directional nearest-neighbor corrections so that its Hessian vanishes on any two affine fields. The correction shares the full mask of the original term and its coefficient is normed using its own short path. Counts of supports containing a given site, the support itself and the load still use the entire group including the original long path.

$f_X$ is a remainder with eight continuous derivatives. Use independent rotation generators and real translations as directions, of length at most $t_j(1+d(x,o))^8$ at each site. Let $[f_X]_{m,o}$ denote the sum of the suprema of derivatives of orders zero through $m$. At a constant field a nonwinding remainder vanishes, as do its full first differential and its second differential on any two affine directions. For the remainder and the forced covering, respectively, we require
$$
 \begin{split}
 \sup_o\sum_{X:\,o(X)=o} e^{64s_X}[f_X]_{8,o}
 &\le \delta_j=J^{-2.05},\\
 \sup_x\sum_{\ell:\,x\in P_\ell}e^{64s_\ell}\|k_\ell\|_\infty
 &\le\omega_j=e^{-p^{1/4}}.                                         \tag{2.3}
 \end{split}
$$
On the $F$ side a list has zero weight if it contains an edge bordering a plaquette with $dk\ne0$. On the $B$ side, under this restriction, the right-hand side of the second bound gains a factor $e^{-F_h}$, where $F_0=0$ and
$$
 F_{h+1}=F_h+c_{\rm cur}\sqrt\beta\,p_j,\quad c_{\rm cur}>0 .
$$
Bulk coefficients are translation-invariant coefficients extracted on the infinite covering lattice. Effects of finite periods, time seams and folding remain in terms with specified supports.

### 2.2 Comparison proposition

Take differences on identical records on the two sides, inserting zero for absent terms. Put $\lambda_j={\bf a}^B_j-{\bf a}^F_j$. Let $u_i$ be the coefficient difference norms in the classes of (2.2) with prefactors removed, and $f,k$ the seventh-order difference and covering difference in (2.3), respectively. Write
$$
 U_j=\sum_{i=1}^8\nu_i u_i+\frac f{\sqrt J\,\delta_j}
                              +\frac k{\sqrt J\,\omega_j}.
$$
Fix the positive weights $\nu_i$ and the bounds on the classes once and for all. Compute the norms separately in the bulk and at each admissible period, and then take the supremum.

**Proposition 2** Both starting points admit representation (2.1). The initial stiffnesses and comparison quantity satisfy
$$
 \begin{split}
 {\bf a}^B_N&=b(r^{-1},r,R_N^{-2}r^{-1},R_N^{-2}r)+O_L(1),\\
 {\bf a}^F_N&=(\beta,\beta,R_N^{-2}c_x,R_N^{-2}c_t),\qquad U_N\le C_L .
 \end{split}
$$
The initial heat-loop phase coefficient is $\theta=br/R_N+O_L(1)$. Both terms linear in the real lift in the table in Appendix E §6.3 enter the phase and lie outside the eight slots.

At every step whose input lies in the ranges of §2.1, insert the normalized observation below and integrate over the fine fields. The resulting density still has form (2.1). In input units for the real variable each of the four stiffnesses changes by $O_L(1)$ per step. Including the output of the first trial step, we have
$$
 \begin{aligned}
 U_{j-1}&\le \tfrac12U_j+C_L(L^{-h}+H_j^{-1/2}|\lambda_j|),\\
 |\lambda_{j-1}-\lambda_j|&\le C_L(U_j+L^{-h}+H_j^{-1/2}|\lambda_j|).
 \end{aligned}                                                        \tag{II}
$$
The four stiffnesses, canonical coefficients, new phase coefficient and volume constant per site are independent of the periods and seam. The initial heat-loop constant per site is $br-3\log(b^{-1/2})+V_{\rm init}+O_L(1/b)$. Each subsequent output site contributes $3(L^2-1)\log g+V_{L,h}+O_L(J^{-1})$ in addition to the propagated constant. Both zeroth-order functions satisfy uniform Lipschitz bounds in the shapes, the conversion of real units and the normalization ratios.

**Observation.** Use the weights of [Appendix G](附录G-普通轨道与自旋谱.md) (G1), denoted by $Q$. In a flat block take the real mean and normalized spherical mean in a common lift. If the latter mean before normalization has norm below $1/2$, choose a constituent spin according to $Q$. In a nonflat block choose a constituent point minimizing the $Q$-weighted sum of quotient distances to all points, splitting ties equally. At the chosen target apply the spherical chord kernel (G1) and an independent real Gaussian of variance $(B\chi)^{-1}$ in the lift, then convert units by $T$ and reduce to the fundamental domain. When the union of two blocks is flat, fit the coarse edge integer using the common lift. Otherwise minimize the output quotient distance, splitting ties equally. Appendix K §1 details the tree-coordinate bijection, seam and output Jacobian. Each step simply inserts a probability kernel, so integration preserves the partition function.

### 2.3 Proof of Proposition 2

**Starting points and free kernels.** Appendix D (D1)–(D12) treats the nearest-neighbor and heat-strip scalar starting points together. Write $(X,Y)$ for the fine gradient and observation rows, $X'$ for the coarse gradient rows and $\mathcal P$ for the conditional predictor. Linearization with the full kernels gives
$$
 \begin{aligned}
 M^*M+N^*N&=I,& M^*(Xu,V-Qu)&=X'V,\\
 MX'&=(X\mathcal P,I-Q\mathcal P),& NX'&=0 .
 \end{aligned}
$$
The matrices $M,N$ in these two lines are those of Appendix D §5. They map the coarse square rows to the fine and observation rows and to the auxiliary residual rows, respectively. Their notation is separate from the window length and the total number of transformations. The residual square in the first identity comes from a positive lower bound in the discrete curl direction. For $h\ge1$ interpolate linearly in the logarithm of each stiffness between the two sets of values. At the same shape interpolate linearly between the kernels $K_h$ of the two histories, then carry out one exact free recursion and positive completion. All four identities hold along the entire path. By (D3), (D17) and the corresponding parameter estimates, kernel derivatives gain a factor $C_L E$, where $E=L^{-h}+|\lambda_j|/J$. The truncation errors of the actual rows and the corresponding derivatives gain a further factor $e^{-c_L M}$. At $h=0$ the two row spaces may differ. Use separate bounds on the two sides for the first step, since $E\ge1$.

In Appendix E §§1–4, the endpoints first determine which heat-strip rows to retain or delete. A three-dimensional rotational driver and one real driver give a change of variables to the actual endpoints. The integral in the stabilizer direction remains, so the spherical endpoint contributes only a two-dimensional area element. The array is transposed before the rows are split. Equations (E.4)–(E.11) bound the vertical quadratic form of the bridges, the deleted rows and the actual tails at both ends. Sections 5–8 give the initial fourth-order extraction and resetting. We also split the nearest-neighbor rows of $F$ into a direct difference with coefficient $\sqrt{c_0}$ and a second row. Group each marked edge using the reverse lookup windows and adjacent plaquette tests. Restore each missing direct-tail difference and deactivated square exactly once in the covering. Each mark retains at least $c\beta r_e^2$, and every nonflat plaquette has an edge with $r_e\ge\mathcal P_N/4$, so the flatness restriction is exact. Appendix E §8 gives the stated initial data on both sides. This step uses only the fixed-order extraction and algebraic resetting below, independently of the iterated contraction.

**One-step integration.** For fixed coarse integers and fields, Appendix K (K1) first extracts the temporal term $iLT\theta\sum u'_E$. A residual phase occurs only on branches with specified fine curvature. Fix the complementary choices of the smooth cutoffs, the actual output marks and the old lists, and isolate the frozen regions around them. Appendix K (K4) gives a row-by-row identity of squares for the full array, and (K7) gives a lower bound on the actual energy after grouping. We use a common lift for the full-kernel identities only on short curvature-free rectangles. The global signed and unsigned determinants are evaluated separately. Adding an unsigned normal Gaussian to the tangent vector of the sphere gives three ambient coordinates. For the real variable we use the physical relative coordinate without multiplication by $\sqrt\chi$. Finite column windows define the reference covariance. We expand the precision ratios and the remaining determinant chains separately. The predictions away from the frozen regions in (K13) and (K18)–(K22) use only the free kernels and local lifts. They give a lower bound on the size of the Gaussian deviation whenever a default condition fails.

Tree differences and one observation displacement per block control the frozen integral. Sum the remaining edge integers using (K8). Within one component, simultaneously fix the physical values at all sites read by hard tests, leaving the hard weights themselves undifferentiated. Equation (K10) gives the density derivative for this single change of variables. A single Gaussian tilt for the normal square residuals, the ratio chains and the original set of failures gives (K11). For a list adjacent to output curvature, there is at least one actual fine-curvature witness with a corresponding old owner. Retaining that owner's restricted bound and the new factor in (K9) gives (K12). In the separate difference estimate we can set the reference value of this branch to zero and use $e^{-F_h}\le L^{-h}$ without multiplying by another old difference. Thus arbitrarily large old phases never enter the difference estimate.

**Connected decomposition and extraction of low orders.** [Appendix C](附录C-积分与重组.md) §§C.1–C.4 first justifies interchanging the sum over choices with integration in finite volume. Marginals are factored only when their full supports are disjoint. We take the connected logarithm only of the background with empty lists and expand with a minus sign the background terms forbidden by forced components. Sections C.5–C.7 treat the enlargement of masks, corrections and restoration of clipped terms. Each regrouping retains all original lists, avoiding division by the signed sum $\Xi$.

[Appendix A](附录A-规范槽与收缩.md) §§1–3 shows that reflections permute the original table with its probabilities. Grouping uses the same integer anchor on the current lattice. First transfer the images to a common good graph and use Appendix C to reattach the differences at the marks encountered. Only then take derivative norms. Symmetry and the four stiffness corrections ensure that each new remainder satisfies (A7). At the next step, approximate the conditional prediction for an isolated old remainder at its own fine anchor by a constant plus a linear function. The constant, linear and affine quadratic contributions vanish. The nonaffine cross terms of the second variation gain at least $L^{-3}$, and the odd moments of centered noise at low orders vanish. By (A11)–(A16), including the exponential tail at large loads, one counts only $L^2$ fine anchors per coarse anchor, leaving $C_{\rm iso}/L+o_H(1)$. Here $C_{\rm iso}$ is fixed before $L$.

Appendix A §§5–6 treats the remaining graphs. A connected Wick graph with $v$ positive-order vertices has at least $v-1$ pairings between vertices. Thus the residual prefactor has degree at most one in $B$, and through fourth order we obtain exactly (2.2) and the lower-order extractions. The linear response of each leg gives $C/L$. The affine cancellation at a common anchor gains a further order for quadratic terms. Combining the finite-order terms with the tree remainder gives (A24)–(A27). [Appendix B](附录B-有限环与体相.md) §B.2 proves termwise equality of the local and bulk expressions on short records. Equation (9) controls the total weight of long records. Equation (12) applies to every bulk term of load $s\ge w$, including terms with counterparts on the torus. Here $w$ is the load threshold of Appendix B. First add the low-order part to the common coefficients and then fold back a bounded term with a minus sign along the original path. Both this counterterm and the actual long term retain their provenance and lower bound on the load. Equations (16)–(18) separately control the coefficient errors in replacing the computational windows by the full kernels. Hence the low-order extractions coincide for both time lengths and both seams.

**Closing the estimates.** Write $D_T=\operatorname{diag}(1,1,T^2,T^2)$. The preliminary and final stiffnesses are
$$
 {\bf a}_-=D_T({\bf a}+\alpha+\kappa/B),\qquad
 {\bf a}'={\bf a}_-+\Delta.
$$
The first two corrections use input units and $\Delta$ uses output units. Here $\alpha,\kappa$ are the formal extractions at this step, separate from the coefficients of the ordinary spherical trajectory. Write $\mathcal L$ for a fixed polynomial in logarithms and set $\tau=\sum_i u_i+f/\delta_j+k/\omega_j+E$. Before the low orders are extracted, the remainders on each side and for a single difference satisfy
$$
 R_{\rm reg}\le q_1\delta_j+C_LJ^{-2.30},\quad
 R_\Delta\le q_1 f+C_L\mathcal L\delta_j E+C_LJ^{-2.25}\tau,\qquad
 q_1=C_{\rm iso}/L+o_H(1).
$$
Equations (A28)–(A29) reset the four stiffnesses on the full computational ball at a cost bounded by a fixed multiple of the leading terms above, with an additional cost $C_L\delta_j(E+\sum u_i)$ for the difference. Thus $|\Delta|\le C_LJ^{-1.05}$, and the difference of $\Delta$ between the two sides is at most $C(t')^{-2}R_\Delta$. After restoring the actual direct tail and the pure phase, a nonempty list still carries $e^{-p^{3/10}}$, with an extra factor $C_L\tau$ for a single difference. Here we have weakened the factor $e^{-2p^{3/10}}$ in (C.13).

Since $\tau\le C_L\sqrt J\,U_j+E$, after division by the new remainder weight the last $J^{-2.25}$ term contributes to $U_j$ with coefficient $O_L(J^{-.20})$. First make the leading diagonal coefficients and the enlarged leading coefficient of the isolated terms $\le1/16$. Then fix the eight bounds successively by (A24). If the coefficient transmitting difference $k$ into difference $i$ is $K_{ik,L}$ with $k<i$, take $\nu_1=1$ and $\nu_i=\min(1,\min_{k<i}\nu_k/[128(1+K_{ik,L})])$. Each column costs at most an additional $7/128$. Finally increase $H$ to absorb the small cross terms, obtaining the first inequality in (II). For the stiffnesses use (A25), $|T^2-1|=\gamma/J$ and the preceding difference bound for $\Delta$ to get the second inequality, as detailed in Appendix A §8. The factor $J^{-1/2}$ weakens a bound with $J^{-1}$. For input in the compact range the first output changes by only a bounded amount, so it can be computed in a slightly wider range.

**Scalar factor.** For the Gaussian integral with no selections at an output site, let $a_0=L^2$, let $A_q,A_w$ denote the two conditional precision matrices $K+Q^*Q$ in block Fourier coordinates before the stiffness scales are included, and let $\int_p$ denote normalized integration over coarse momenta. After removing the propagated volume factor, the leading factor is
$$
 (4\pi)^{-a_0}(2\pi g^2)^{a_0}
 (2\pi g^2/\chi)^{a_0/2}
 \frac{2}{g^2(1-e^{-2/g^2})}
 T\sqrt{\frac{\chi}{2\pi g^2}}\,
 e^{-\int_p(\log\det A_q+\tfrac12\log\det A_w)}.
$$
The normalization of the observation on $S^2$ follows from the uniform distribution of the polar scalar product on $[-1,1]$. The auxiliary normal determinant removes one color. Thus the coefficient of $\log g$ in the logarithm is $3(L^2-1)$. The difference between the diagonal terms of the actual column windows and the full kernels is computed using Appendix D (D18) and the residual-chain formulas in Appendix K §4. Both $A_q,A_w$ are bounded below by $c_L I$. The derivative of a log determinant is the trace of the inverse times the matrix derivative, giving a uniform Lipschitz bound. The first-order constant term is an odd moment of a centered Gaussian. The remaining terms start at $O_L(J^{-1})$. For the heat-strip constants and derivatives see Appendix E §8.

These identities hold for the pushforward density at fixed output integers and fixed periods. One may stop at any admissible level. Since $M_j/M_{j-1}\le2<L$, all levels are admissible if the shortest period at the last level is sufficiently large. All choices are independent of the number of steps taken. This proves Proposition 2.

## 3 The ordinary spherical trajectory and the lattice spin

**Proposition 3** Both fixed-temperature limits in Theorem 1 exist, and $0<c\le m(\beta)/a\le C$. For the width and time lengths in §1.2,
$$
 \begin{aligned}
 \log\!\frac{Z^Q_1(u)}{Z^Q_0(u)}
 &=-u\,m(\beta)/a+O(tw^{-1/4}+t^{1/3}+1),\qquad u=t,2t,\\
 2\log Z^Q_0(t)-\log Z^Q_0(2t)&=o(1).
 \end{aligned}                                                        \tag{III}
$$
If $b_j$ denotes the stiffness obtained from $\beta$ by the ordinary spherical observations, then
$$
 b_j=H_j+(2\pi)^{-1}\log(H_j/H)+O_L(1),\qquad
 {\bf a}^F_j=(b_j,b_j,c_x/R_j^2,c_t/R_j^2).
$$

**Proof.** Appendix G gives the details. We explain here the role of each limit. The unpinned periodic thermodynamic limit of [O3], Proposition 2.1(i) and Lemma 13.1, applies with the normalization of §1. At fixed $\beta$ the proposition gives the same periodic limit for rectangular tori whose two sides tend to infinity. Embed a square box of side $D$ in a torus of side at least $3D$ and simultaneously reduce the strengths of the bonds leaving the box from $\beta$ to zero. For a fixed local function near the center of the box, the derivative of its expectation with respect to the common strength is the sum of its covariances with the scalar products across the cut bonds. The decay bound in the proposition is uniform for inhomogeneous strengths in $[0,\beta]$, so the total change is $O_{\beta,f}(D e^{-c_\beta D})$. At zero strength the inner box has exactly free boundary conditions, giving the equivalence asserted in §1.

Theorem 5.1 and Proposition 12.1 of that paper give the formal increment $\alpha_h+\kappa_h/b_j$ of the ordinary spherical trajectory and an actual remainder of order $O_L(H_j^{-1.05})$. Both coefficient sequences converge exponentially, with $\alpha_\infty=-\gamma$. To determine $\kappa_\infty$, insert a fixed number $s$ of normalized observations on a fixed square torus, extract two orders of the Laplace expansion, and then increase $s$. Equations (6.18)–(6.19) of [Sharp] hold in general tangent dimension $D$. Take $D=2$. Computing the same square-torus doubling difference in Appendix G (G3)–(G4) gives $\kappa_\infty=-\gamma/(2\pi)$. The reference sequence of [O3] (12.12) is therefore precisely the first two terms above. Choose $R$ of §1 as in [O3] (12.13). Proposition 12.3 gives admissibility at every depth. The tree change of variables in the flat zero sector separates the observations exactly. Uniqueness of the seam-free long-wave extraction then gives the four exact stiffnesses in Appendix G (G9). The ratio $b_j/H_j$ can be made uniformly close to one by increasing $H$.

Only on ordinary periodic square tori do we use the rectangular test of [O3] Proposition 2.1(ii), Lemmas 12.4, 13.2 and 13.4, Propositions 7.1 and 13.3, and Corollary 7.5. Appendix G §G.2 checks divisibility by the brick width, common thresholds, exact equality of the final stiffnesses and reflection positivity on these tori. This gives a small doubling difference at one fixed dyadic width and a bound on the alignment of adjacent spins at the final level on every sufficiently large dyadic square torus.

Divide the time transfer operator by its largest eigenvalue and write its second eigenvalue as $e^{-aE(w)}$. By Appendix G (G10)–(G15), the square-torus doubling difference controls the trace tail. Two odd observations separated by a full block at the final level bound the excitation energy from above. Hence $E(w)$ has uniform positive lower and upper bounds and converges at rate $O(w^{-1/4})$ to $E_\infty$ along dyadic widths. This argument extends the estimates to rectangles of growing aspect ratio.

It remains to identify $aE_\infty$ with the exponential mass of a single spin. Proposition 4.1 of [Pole] gives a quadratic covariance bound for even monomials on every finite zero-field ferromagnetic graph. The spectral measure then excludes even vectors from the second eigenspace. The sign of an odd eigenfunction, via the Ising cluster representation of the third component, yields the lower bound (G16) for at least one pair of sites on the two rows. Its constant may deteriorate with $\beta$. Fix $\beta$ and let the width tend to infinity with a time separation $\asymp\sqrt w$. The error $O(e^{-cw})$ in passing from the cylinder to the plane is then smaller than this lower bound. Conversely, the same-column plane spin correlations are moments of a positive measure, so the logarithmic rate exists. Cauchy–Schwarz controls every transverse displacement. Combining the two bounds gives $m(\beta)=a E_\infty$, with the uniform error from (G15). The half-sum and half-difference of the partition functions without a seam and with a negative time seam project onto the even and odd sectors of whole-row inversion, respectively. Equation (G18) gives (III). Here $w\ge4t$ and $w\le t^K$ for some fixed $K$.

## 4 Four-parameter matching and spectral comparison

### 4.1 Continuity of the stiffnesses

The long-wave test preceding (G9) in Appendix G also applies to the heat loop. Fix the level, depth and a small compact set of parameters. Use square tori with no seam, all edge integers zero and side $n_0$ tending to infinity. At alignment the density in (2.1) is a nonzero exponential. All nearby edges are good and $\Xi=1$. Vary the field along the two waves of lowest frequency. Put $k=2\pi/n_0$. After a common rotation or translation removes the value of the wave at the anchor, the error in the affine approximation in the norm weighted by the eighth power of distance is $O(k^2/t_j)$. The second variation of a nonwinding remainder contributes at most $Ck^3[f_X]_{2,o}/t_j^2$ per anchor. The quadratic canonical terms have the same cancellation. Winding remainders contribute at most $C_j e^{-64c_{\rm w}n_0/M_j}$ per anchor, and long canonical paths have an exponential moment. After division by $n_0^2|e^{ik}-1|^2$, the sum of the two second variations of the negative log density therefore converges uniformly to the stiffness in the corresponding direction. By §2.1 the kinetic rows in the four tests have unit-slope normalization and terms of degree at least three have zero second variation at a constant field. Thus the four limiting quotients together give exactly $\mathbf a$, independently of the representation of the density.

Fix a finite torus and a number of levels. The physical coordinates in a fundamental domain and the edge integers form a common configuration space. We prove inductively that at every fixed configuration in this entire space the actual density is continuous in the parameters and that its modulus has a common integrable majorant on a compact parameter neighborhood. The density on the $B$ side may be complex. Expand the initial heat strips in ordered times. On each strip the term of order $m$ is bounded by the free heat density times $(nbr)^m/m!$, where $n$ is the number of rows in the strip. After scaling time to the unit interval use continuity of the heat kernel at distinct interior times. The semigroup law gives the bound after integration in the spatial variables. The Gaussian tails of the real lifts of the endpoints are uniformly summable. The vertical integers are assigned by the principal-value rule. On the $F$ side Gaussian bounds apply directly.

Suppose that the stiffnesses at the current level are continuous. For fixed fine fields, integers, output representatives and integer shifts of the observation lifts, the discrete choices, including fallback, tie probabilities and fitting, are independent of the four parameters. The spherical kernel is uniformly bounded. The real Gaussian is dominated by a constant times a Gaussian of larger fixed variance. Keeping the original discrete conditional probabilities, integrating and summing this bound over the output costs only a finite constant depending on the torus. At fixed output the sum of the shifted Gaussians is uniformly bounded in its center. Multiply by the integrable input majorant. Tonelli's theorem gives an integrable output majorant, and dominated convergence gives continuity at each configuration.

We restrict to a neighborhood of alignment only to extract the stiffnesses. On the sheet of zero edge integers $\sum_{e\parallel t}u_e=0$, and the all-good representation gives a nonzero density admitting a local logarithm. The true pushforward is also continuous in the output fields here, since the minimizing integer is unique, the lift indices determine the fit and the observation kernel has the majorant just given. Thus the almost-everywhere density identity holds pointwise here. On a fixed torus the uniform third-order bound gives uniform approximation of the second derivatives by second difference quotients of the logarithm. Uniform convergence of the long-wave quotients then gives continuity of the next stiffnesses. The same argument applies at the initial level and completes the induction. Hard decisions on marks and forced covering weights enter only the representation and require no parameter derivatives.

### 4.2 Simultaneous matching

Take
$$
 x=(b/r-\beta,\ br-\beta,\ R_N^{-2}(b/r-c_x),\ R_N^{-2}(br-c_t))
$$
as the starting point. On any ball of fixed radius, after adding $\beta$ to the first two coordinates, their geometric mean and the square root of their ratio give $b,r$. The last two coordinates determine $c_x,c_t$ linearly. For sufficiently large $\beta$ all parameters lie in the admissible initial ranges. Choose $\max(1/2,L^{-1})<\rho<1$ and put $z_h=\rho^{-h}\lambda_{N-h}$. If $\max_{i\le h}|z_i|\le D$, Proposition 3 puts the reference stiffnesses at distance at least $cH_j$ from the boundary of the admissible range. For fixed $D$ and sufficiently large $H$ the heat-loop trajectory is also in range. Summing the geometric bounds in (II) gives
$$
 U_{N-h}\le C_L(1+H^{-1/2}D)\rho^h,\qquad
 |z_{h+1}-\rho^{-1}z_h|\le C_L(1+H^{-1/2}D).
$$
The latter estimate applies for $h<N$, including the step starting at $|z_h|=D$. Choose $D$ and then increase $H$ so that the last error is smaller than $(\rho^{-1}-1)D/2$. Initially $|z_0-x|\le C_L$, where the constant uses only the fixed compact shape range. At each point of $\max_{i\le h}|z_i|\le D$, since $cH_j>2D$, the first $h+1$ inputs lie strictly inside the range. Applying §4.1 at each step and intersecting finitely many neighborhoods shows that $z_{h+1}$ is defined and continuous on an open neighborhood of this set.

Suppose no starting point stays in the ball throughout and satisfies $z_N=0$. Take $|x|\le D+C_L+1$ and join consecutive $z_h$ by line segments. Use the initial direction if the path starts outside the ball. Otherwise use the direction at the first contact with the sphere of radius $D$, or the final direction if there is no contact. This gives a continuous map of the closed ball into the unit sphere. Indeed, the first crossing by a segment starting in the interior is transverse. If the first contact occurs at a vertex with another segment to follow, the preceding estimate gives a strictly positive outward normal component, and §4.1 makes the next step continuous in a neighborhood. At a final vertex the two definitions agree. By $|z_0-x|\le C_L$ the boundary map is homotopic to the identity. This contradicts the impossibility of extending a degree-one sphere map to the ball. Thus a single choice of $b=\beta+O_L(1)$, $r=1+O_L(\beta^{-1})$ and $c_i=\beta+O_L(1)$ satisfies
$$
 \lambda_0=0,\qquad |\lambda_j|+U_j\le C_L\rho^{N-j}.                    \tag{IV}
$$
Here $C_L$ absorbs the fixed $\rho$ and $D=D(L,\rho)$. No continuous choice of solution in $\beta$ is required.

### 4.3 Two seams and two time lengths

At the final level (IV) makes the unbounded direct tails identical. The remaining difference of exponents and the difference of covering sums at a given site are $O_H(wt e^{-c_H\beta})$ and $O_H(e^{-c_H\beta})$, respectively. This uses $N\asymp\beta$ and the exponential moments of the active rows. [Appendix T](附录T-终层与两种时长.md) §§T.2–T.6 gives the following integral comparisons.

* A nonflat plaquette forces at least one restricted list. The product of the restriction factors over the first half of the steps is less than $e^{-c_L\beta^{3/2}(\log\beta)^{P_0}}$, enough to absorb $e^{C_Hwt}$ since $wt=O(\beta^{3/2}(\log\beta)^6)$. The one period of translation left by tree integration also occurs in the reference lower bound.
* In the flat region the reference law is positive. For both seams we control exponential moments of specified sets of rows by averaging lift shifts at interfaces and reflecting bricks. Fill the connected components of the region above threshold. The spherical extension avoids the antipodes of the boundary curve, and the real lift controls the slope. For covering weights touching these components, first expand the product difference and apply inclusion–exclusion for compatibility. The untreated part remains a complete nonnegative reference sum, so the gain from filling can now be used to bound absolute values. The tree sum costs only $\exp(C_H wt e^{-c_H\beta})-1$. We never divide by $\Xi$.

Each step preserves the temporal winding number $k_t$ of a flat integer edge field. If the final heat-loop phase coefficient is $\theta$, the phase is $\exp(i\theta\mathcal P_0 w k_t)$. Take
$$
 \varphi=\frac{\theta\mathcal P_0 w}{\pi X}.
$$
This matches the original reference time phase $\exp(i\varphi\pi X k_t)$ separately at each winding number. The winding estimates below require only that $\varphi$ be real. On the reference side first take a real representation at $\varphi=0$. Inversion of the real coordinate eliminates any new linear term. Thus for a common real number $\mathfrak s$, both seams and both time lengths satisfy
$$
 Z^B_\eta=e^{\mathfrak s Xn}\big\{Z^F_\eta(\varphi)+O(e^{-c\beta})Z^F_+(0)\big\}. \tag{V}
$$
Here $+$ denotes the absence of a seam, and at $2t$ we also double $n$. This scalar is the difference between the two extracted volume constants per initial site. At each step multiply the constant per output site by $L^{-2(h+1)}$.

For winding numbers $(k_x,k_t)$, multiply the spherical seams by the respective factors $(-1)^{k_x},(-1)^{k_t}$. In the original spherical power series every integrated coefficient without a seam is nonnegative. The temporal half-sum or half-difference retains only crossing counts of the corresponding parity. Thus the modulus of the projection at any winding is bounded by the same projection at zero winding. The affine slope of the real field is orthogonal to the periodic fluctuations. After division by the zero-winding Gaussian integral $Z_G$ and the spherical factor $Z^Q_\ell$, the remainder is therefore at most
$$
 \sum_{k\ne0}\exp[-\pi^2(c_x t k_x^2/w+c_t w k_t^2/t)/2]=o(1).
$$
By (III) the other error in (V) divided by this leading term is at most $O(e^{-c\beta+Ct})=o(1)$. Hence
$\log Z^B_\ell=\mathfrak s Xn+\log Z_G+\log Z^Q_\ell+o(1)$.
In the explicit determinant of Appendix T §T.8 the length of the zero mode is $\pi\sqrt{nX}$. At zero transverse momentum the square root of the product over nonzero temporal modes is $n$. The two factors combine to give $\pi\sqrt{X/n}$, whence
$$
 |2\log Z_G(t)-\log Z_G(2t)|\le C(1+\log\beta+w/t)=o(t).
$$

Let $\tau_\ell$ be the norm of the heat-loop operator of [Appendix P](附录P-极性热环与标量方程.md) §P.1.1 on the direct sum over particle numbers of the indicated parity. Expand the exponential for adjacent rows. Phase conservation on each row fixes the same particle number on all rows, and integration over ordered positions exactly cancels the factorials. Thus $Z_\ell^B$ is the trace of the $n$-th power of this positive trace-class operator. Consequently
$$
 0\le\log Z_\ell^B(t)-n\log\tau_\ell
 \le 2\log Z_\ell^B(t)-\log Z_\ell^B(2t)=o(t).
$$
The first inequality follows from the largest eigenvalue. The second uses $\sum\lambda^{2n}\le\tau_\ell^n\sum\lambda^n$. The last equality follows from (III), (V) at the two time lengths and the Gaussian doubling bound, since the terms linear in area and in time times the mass cancel separately. Subtracting the two parity formulas and dividing by $n=t/a$ gives
$$
 m(\beta)=\log\tau_0-\log\tau_1+o(a).                                  \tag{VI}
$$

## 5 The finite-circle spectrum of the polar heat loop

This section is independent of the lattice comparison. Let $b\to\infty$, fix any $D_*>0$ and take
$W\asymp b^{-1}e^{2\pi b}(\log b)^{D_*}$. The following estimates are uniform for any fixed choice of the two comparison constants.

### 5.1 The scalar problem

Set $P_a(x)=a/[\pi(x^2+a^2)]$, $K=P_3+P_2-P_1$, $S(x)=1/(2\cosh\pi x)$, $D=I-K$ and $\mathcal H=DS=P_{1/2}-P_{5/2}$. The subscripts $i,o$ refer to a symmetric interval and its exterior, respectively. With
$$
 p(x)=4\log b-\log((x^2+1)(x^2+4)),\qquad f(x)=\log(b^2/(x^2+9/4))=S*p
$$
define $\epsilon=p+K\epsilon_i,\ \epsilon(\pm B_*)=0$. Write $\rho_A=1/\pi+K(\rho_A)_i$ with endpoint $A$, and set $\mathcal N(A)=\int(\rho_A)_i$.

Appendix P §§P.2.1–P.2.6 gives the required conclusions. Since $\widehat D=(1+e^{-|k|})(1-e^{-2|k|})$, we first remove the first factor by applying $I-S*P_{1/2}$, turning both the interior and exterior kernels into positive kernels. Thus $\epsilon$ is positive inside and negative outside, and $\mathcal N'=2\pi\rho_A(A)^2\asymp 1+A$. Use the same endpoint matching for the density and for $-\epsilon'$, with $\delta=4/B_*$ and half-line factor $C(s)=C_4(s/2)^2/C_4(s/4)$. The change of scale contributes $\frac12\log 2$, which must be retained. The physical-coordinate residuals in Appendix P (9)–(10) and a single logarithmic loss at zero frequency control the errors. We obtain
$$
 b=\frac{B_*}{2}+\frac{\frac34(\log(4\pi B_*)+1)+\frac12\log 2}{\pi}+o(1),
 \quad 2\mathcal N(B_*)=b^2+O(b),
$$
$$
 m_*=(\mathcal H*\epsilon_i)(0)-f(0)=-(S*\epsilon_o)(0)
 \sim\frac{4 e^{-3/2}}{\sqrt{\pi B_*}}e^{-\pi B_*}
 \sim128\pi b e^{-2\pi b}.                                            \tag{VII}
$$
Moreover $\rho_A\ge c$ and $\rho_A\le C(1+A)$, with $\rho_A\ge c\sqrt{1+A}$ within distance one of either endpoint. For fixed $x$ we have $\rho_A(x)/A\to1/(4\pi)$, and $\|\epsilon'\|_\infty\le C$. In particular $Wm_*\to\infty$.

### 5.2 From the contact spectrum to the heat trace

Write $d=2M+\ell$ for the particle number, denoted in [Appendix S](附录S-配对谱与热迹.md) by $n$. The target circumference $W_*$ in that appendix is $W$ here. Appendix P §P.1 proves that the heat-loop Gram kernel $T_d$ commutes, in the sense of quadratic forms, at $c=1$ with the contact operator
$$
 H_c=-\sum_{j=1}^d\partial_j^2+2c\sum_{i<j}\delta(X_i-X_j)(2I-3|s\rangle\langle s|)_{ij},
 \qquad s=3^{-1/2}\sum_{a=1}^3 e_a\otimes e_a .
$$
The full norm of $T_d$ is attained on the contact ground-state line in the sector of magnetization $\ell$. The proof uses the positive cone, simplicity of the ground state in that sector and the total-spin raising and lowering operators.

Appendix S §S.1 derives an isometric decomposition from a high-contour integral for the heat equation on the line. Lowering the contours can produce a pair of momenta $u\mp ic/2$ with weight $2c$ when two unpaired particles meet. Separate checks of the full wave and of the adjoint with the lower member fixed in the first slot show that the extra three- and four-body residues cancel at the crossings. The isometry expresses the shifted energy as the sum of the kinetic energies of the centers and the cost of incomplete pairing. This gives a ground-state criterion on large circles at fixed particle number.

We first restrict attention to the particle band
$$
 b^2/2\le d/W\le b^2+C b                                                \tag{VIII}
$$
Along the ray of circumferences $W'\ge W$ keep $d$ fixed. Choose $\Theta'=K,\Phi'=\mathcal H$ with both primitives zero at the origin. The centers $u_a$ solve
$$
 Z(x)=x/\pi+(W')^{-1}\big[\textstyle\sum_a\Theta(x-u_a)-\ell\Phi(x)\big],
 \qquad Z(u_a)=(a-(M+1)/2)/W'.
$$
Set the unpaired momentum to zero. Appendix S §S.2 obtains a real solution by midpoint quadrature in mass coordinates and bounds the inverse Jacobian using the spectral gap of the compression $D_i$ to the interval. The endpoint defined by $Z(B_c)=M/(2W')$ satisfies $B_c\le B_*+O(1)$, with the additional bound $B_c\ge c b$ at the original circumference and throughout the unit interval to its right.
The required control of the Schur complement for the unpaired particle and the exponential margin for root separation within a pair both follow from
$$
 W'\sqrt{1+B_c}\,e^{-\pi B_c}/\log W'\longrightarrow\infty
$$
Indeed, (VII) gives $e^{-\pi B_*}\asymp b^{3/2}e^{-2\pi b}$. Near $B_*$ the numerator is at least $c(W'/W)b(\log b)^{D_*}$, and the bound improves for smaller endpoints. More precisely, Appendix S §S.2.2 expresses the exponent controlling the shifts of paired roots as
$$
 \kappa=R_0*(\rho_{B_c})_o,\qquad
 \widehat R_0(k)=\pi\tanh(|k|/2)/|k| .
$$
The kernel $R_0$ is positive, and the density lower bound just outside the endpoints gives the required margin. After eliminating the singular factors within each group, we solve the equations of §S.2.3 for the actual roots. Their deviations are smaller than any fixed inverse power of $W'$ uniformly along the ray.

Appendix S §S.3 constructs a periodic eigenbranch by recursion in the auxiliary spin. First fix $d$ and rescale $W'$ to a fixed circumference $W_0$, so that $c=W'/W_0$. By localization away from the seams and the isometry on the line, states of bounded shifted energy concentrate on adjacent pairs in the strong-coupling limit. Terms with reversed pairs are exponentially small. The limiting center wave for the ordered terms contains the factor
$\prod_{i<j}2\sin(\pi(q_j-q_i)/W_0)$,
which is strictly positive for ordered distinct centers. Positive overlap with the nonnegative true ground state rules out orthogonality. Simplicity and analytic continuation then carry the identification back to $W$. The threshold for this identification at large circumference may depend on $d$.

To compute the heat-loop eigenvalue on this line, introduce a spatial twist $\zeta$, shifting all momenta by $\zeta/W$. Appendix S §S.4 separates the output plane waves at nonresonant points and extracts the constant Laurent coefficient to obtain a product of endpoint matrices for the heat trace. On $|\zeta|=W^{-C_4}$ the actual roots approximate the formal pairs. For nonvacuum heat labels with zero-width factors, §S.4.3 offsets the singularity using a nonpositive logarithmic kernel and a positive convolution. Thermal decay still dominates the remaining growth. The maximum modulus principle and approximation by generic circumferences recover zero twist. Thus
$$
 \log\|T_d\|=\sum_a p(u_a)+\ell f(0)+O_J(W^{-J})
$$
for each fixed $J$ uniformly throughout (VIII).

### 5.3 Optimization in the two sectors

Put $\mathcal P(b)=\pi^{-1}\int_{-B_*}^{B_*}\epsilon$. At the original circumference, the center equation and $D\epsilon_i=p-\epsilon_o$ show that subtracting $W\mathcal P(b)-\ell m_*$ from the preceding leading term gives
$$
 \sum_a\epsilon(u_a)-W\int_{-B_*}^{B_*}\epsilon(x)Z'(x)\,dx .
$$
Appendix S §S.5.0 uses the positive part for an upper bound. At most two cells cut by the endpoints require separate treatment. On the remaining cells the leading composite midpoint error is the left endpoint derivative minus the right endpoint derivative in mass coordinates, divided by $24W$. This gives the total upper bound $C/W$.
Taking $M$ to be the nearest integer to $W\mathcal N(B_*)$ gives $|B_c-B_*|\le C/[W(1+B_*)]$ and, by the same argument, the lower bound $-C/W$.

It remains to exclude maximizers outside (VIII). By an isometric compression on path space, Appendix S §S.5.1 shows that with $x=b^2$ and $\tau=\max_\ell\tau_\ell$, for every $y>0$ we have
$$
 (1+y/x)^d\|T_d(x)\|\le e^{yW}\tau .
$$
First let $y\downarrow0$ to see that every unrestricted maximizer satisfies $d/W\le x$. Comparing the block trace with the central candidate's lower bound also excludes maximizers with $d/W\le x/2$ in either parity sector. We may now apply the upper bound within the band to the unrestricted maximum, giving $\log(\tau/\tau_\ell)\le m_*+O(1/W)=o(1)$. Taking $y=b$ next shows that all parity maximizers satisfy $d/W\le b^2+b/2+O(1)$ and hence lie in (VIII). Subtracting the bounds for the two sectors gives
$$
 \log\tau_0-\log\tau_1=m_*+O(W^{-1}).                                  \tag{IX}
$$

## 6 The finite shift of the lattice stiffnesses and proof of the main theorem

We still need the constant term in $b-\beta$. [Appendix H](附录H-有限位移.md) applies the same bulk extraction to a short sequence of observations. Fix the number of steps $s$, separately from the temperature offset of §1. Let $d=L^s$ and take $m$ to be the smallest power of two at least $(\log\beta)^6$. Use a square torus without a seam and with microscopic side $md$, performing only the first $s$ steps. The windows at each level fit within the corresponding period, so the four stiffnesses obtained are exactly those after step $s$ in (IV). At the last level set the real field and integers to zero and perturb the spherical field along a common great circle by $g\eta h$, where $g=\beta^{-1/2}$, $h=\sin(px_i),\cos(px_i)$ and $p=2\pi/m$. Add the two second derivatives of the negative logarithm of the actual density and divide by $g^2m^2p^2$.

For each model subtract its own bare harmonic response at full momentum in both the retained representation and the microscopic integral. Replacing that response directly by $\beta$ could introduce an error of order $\beta p^2$. Appendix H (H2)–(H4) cancels this term exactly. Changes of observation precision have zero affine contribution. Sections 3–4 of that appendix expand the integral directly in a volume growing as a power of the logarithm, controlling the tails outside the good chart and the third-order remainder inside it. After a common rotation at each level, change variables in the horizontal heat integral by a rotational drift. Summation by parts bounds the linear part of the first-order source by $O_s(p^2)$. The remaining Gaussian terms give the quadratic response to a microscopic unit slope.

Let $D_i=4\sin^2(k_i/2)$, $\lambda_F=D_x+D_t$ and $\lambda_B=k_x^2+D_t$. Here $C_F,C_B$ are the constrained microscopic single-color covariances, and $\operatorname{tr}$ is normalized by microscopic area. In direction $i$ the square lattice gives $-\operatorname{tr}C_F-\operatorname{tr}(C_FD_i)/2$. The heat strip gives $-\operatorname{tr}C_B$ in the horizontal direction and
$-\operatorname{tr}C_B-\operatorname{tr}(C_BD_t)+\operatorname{tr}(C_BD_tC_BD_t)$ in the vertical direction. The positive sign of the last term comes from squaring the imaginary off-diagonal first-order coefficient. By Appendix H (H9)–(H14), the difference of the observation contributions and the difference of the rank-one corrections after subtraction of the common infrared divergence are $O_L(d^{-2}+(1+\log d)\alpha^s)$, with $\alpha<1$. Let $\int_F$ and $\int_B$ denote integration over $[-\pi,\pi)^2$ and $\mathbb R\times[-\pi,\pi)$, respectively, with measure $dk_x\,dk_t/(2\pi)^2$. Folding the continuous horizontal momentum back into the lattice zone gives
$$
 J=\int_B\lambda_B^{-1}-\int_F\lambda_F^{-1}=\frac{\log2}{4\pi},\quad
 U=\int_B D_t/\lambda_B=2/\pi,\quad V=\int_B D_t^2/\lambda_B^2=1/\pi .
$$
Both terms of $J$ require a common cutoff. On the square lattice $\int_F D_i/\lambda_F=1/2$. Fix $s$ and first take $\beta\to\infty$. Equation (IV) bounds the stiffness differences in both directions by $C_L\rho^s$. Then take $s\to\infty$. By (H15),
$$
 b/r-\beta+\tfrac14-J=o(1),\qquad
 br-\beta+\tfrac14-J-U+V=o(1).
$$
More precisely, for every $s$ the two decay bounds above control the limit superior of the absolute value of each left-hand side. No prior knowledge of the limit of the selected solutions is required. Taking the difference and the average gives
$$
 \beta(r-1)=\frac1{2\pi}+o(1),\qquad
 \beta-b=\frac14-\frac{1+\frac12\log2}{2\pi}+o(1).                         \tag{X}
$$

Now $W=Xr/b\asymp b^{-1}e^{2\pi b}\log^2 b$, precisely the regime of §5 with $D_*=2$. We have $1/W=o(a)$, and (VII) and (X) give $m_*\asymp a$. Thus (VI) and (IX) yield a relative error tending to zero, and we obtain
$$
 \begin{aligned}
 m(\beta)&\sim128\pi b e^{-2\pi b}\\
 &\sim128\pi\,\frac{e^{\pi/2-1}}{\sqrt2}\,\beta e^{-2\pi\beta}
 =\frac8e\sqrt{32}\,e^{\pi/2}\,(2\pi\beta)e^{-2\pi\beta}.
 \end{aligned}
$$
This proves (I). We first obtain the logarithmic spin decay rate at fixed temperature. The comparison of the two rectangles then serves only to estimate this already defined quantity. The relation $Wa=wr/b\asymp(\log\beta)^2$ gives the margin needed for the finite-circumference error, while (X) retains the full effect of the finite shift in the exponent on the prefactor.

## 7 Choice of parameters, appendices and references

First fix the contraction margin according to [O3] (12.3) and (13.7). Next fix the sampling function, support operations, path exponent, local threshold constants (including the observation multiplier $W$ of Appendix K) and parameters of the energy row decomposition. Choose a power of two $L$ satisfying simultaneously the positive completion conditions of Appendix D, the margins in Appendix K, the contraction in Appendix A and the ordinary trajectory requirements of Appendix G. Next take $\max(1/2,L^{-1})<\rho<1$, fix the canonical bounds and comparison weights, and choose $P_0$ greater than twice the largest required fixed window exponent plus 20. Then fix the temperature offset range and the ball radius in §4. Finally increase $H$ to meet all requirements for logarithmic losses, admissibility and comparison at the last level. After fixing $M_*,K_0$ for the square-torus test, take $\beta$ sufficiently large. All constants are chosen in this order.

### 7.1 Index of the eleven appendices (in Chinese)

* [Appendix A. Canonical slots and contraction](附录A-规范槽与收缩.md)
* [Appendix B. Finite tori and bulk coefficients](附录B-有限环与体相.md)
* [Appendix C. Integration and regrouping](附录C-积分与重组.md)
* [Appendix D. Free kernels](附录D-自由核.md)
* [Appendix E. Spherical heat strips](附录E-球面热条.md)
* [Appendix G. The ordinary trajectory and the spin spectrum](附录G-普通轨道与自旋谱.md)
* [Appendix H. The finite shift](附录H-有限位移.md)
* [Appendix K. Local integration and prediction](附录K-局部积分与预测.md)
* [Appendix P. The polar heat loop and the scalar equation](附录P-极性热环与标量方程.md)
* [Appendix S. The paired spectrum and the heat trace](附录S-配对谱与热迹.md)
* [Appendix T. The final level and two time lengths](附录T-终层与两种时长.md)

### 7.2 References and results used

* [HMN] P. Hasenfratz, M. Maggiore, F. Niedermayer, [The exact mass gap of the O(3) and O(4) non-linear σ-models in d = 2](https://doi.org/10.1016/0370-2693(90)90685-Y), *Physics Letters B* **245** (1990), 522–528. Prediction of the continuum mass constant.
* [CEPS] S. Caracciolo, R. G. Edwards, A. Pelissetto, A. D. Sokal, [Asymptotic Scaling in the Two-Dimensional O(3) σ-Model at Correlation Length 10⁵](https://arxiv.org/pdf/hep-lat/9411009v2), version of November 19, 1994, Eqs. (1) and (3). Prediction and normalization of the exponential correlation length on the lattice.
* [CJW] J. Cao, Y. Jiang, Y. Wang, [Paired state in an integrable spin-1 boson model](https://doi.org/10.1209/0295-5075/79/30005), *EPL* **79** (2007), 30005. Singlet pairing in the spin-one Bose gas.
* [EST] F. H. L. Essler, G. V. Shlyapnikov, A. M. Tsvelik, [On the spin-liquid phase of one dimensional spin-1 bosons](https://arxiv.org/pdf/0811.0844v1), version of November 5, 2008, §3. Physical origin of the pairing equations. Appendix S treats the root deviations, heat trace and optimization errors required here for growing particle number.
* [Sharp] OpenAI, [Sharp mass bounds for the two-dimensional O(4) model](https://raw.githubusercontent.com/openai/math/main/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/paper.pdf), preprint of September 23, 2026. We use the general-dimensional finite-volume formulas (6.18) and (6.19) in §§6.1–6.2. Section 6.3 provides the method for identifying the coefficients.
* [O3] OpenAI, [The canonical massive continuum limit of the two-dimensional O(3) model](https://raw.githubusercontent.com/openai/math/main/preprints/The-canonical-massive-continuum-limit-of-the-two-dimensional-O3-model-October-4-2026/massive-continuum-o3.pdf), preprint of October 4, 2026. We use the periodic limit and covariance bound of Proposition 2.1(i), the rectangular test in part (ii), the ordinary transformation of §§3–6 (including Proposition 4.3, Theorem 5.1 and Lemma 6.1), Proposition 7.1, the brick width of Lemma 7.3, Corollary 7.5, Propositions 12.1 and 12.3, Lemma 12.4, Lemmas 13.1–13.2, Proposition 13.3 and Lemma 13.4. See Appendix G for the periods and coupling strengths used.
* [Pole] OpenAI, [An Isolated Particle Pole for the Two-Dimensional O(3) Spin Field](https://raw.githubusercontent.com/openai/math/main/preprints/An-Isolated-Particle-Pole-for-the-Two-Dimensional-O3-Spin-Field-October-4-2026/o3-particle-pole.pdf), preprint of October 4, 2026. We use Proposition 4.1 and the spectral comparison method of Proposition 4.3.
* [O4] OpenAI, [Exact mass asymptotics for the two-dimensional O(4) lattice model](https://raw.githubusercontent.com/openai/math/main/preprints/Exact-mass-asymptotics-for-the-two-dimensional-O4-lattice-model-October-5-2026/exact-mass-o4.pdf), preprint of October 5, 2026. Section 3 provides the rectangular transfer method. Sections 4–6 provide methods for heat-loop transfer, half-line matching, pairing contours and extraction of heat-trace labels. Sections 7–11 provide methods for local comparison with a lift, integration at the final level, stiffness calibration and recovery of the mass from traces. Our appendices develop the extensions needed for the three-component model.
