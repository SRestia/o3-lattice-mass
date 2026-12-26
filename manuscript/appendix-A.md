# Appendix A. Canonical slots, same-anchor reflections and uniform contraction

[Back to the main text](main.md) · [B. Finite tori and bulk coefficients](appendix-B.md) · [C. Integration and regrouping](appendix-C.md) · [D. Free kernels](appendix-D.md) · [K. Local integration and prediction](appendix-K.md)

This appendix proves the one-step estimate used in (II) of the main text. For the free kernels we use the prediction (D4), the row and column moments (D17) and the comparison along a common history from Appendix D. The actual integration, the finite tori and the regrouping follow Appendices K, B and C, respectively. The initial data in Appendix E use only the finite-order allocation and the low-order resetting of the present appendix and do not presuppose the later contraction. In the formulas of this appendix $B$ denotes the spherical stiffness, and the models are referred to as the heat strip or the flat reference. In §2 the symbols $D,C$ are time reflection combined with real inversion and real negation combined with complex conjugation. The exponent $D$, the estimate constant $C$ and the covariance $C_s$ are to be read separately from the respective formulas. $T$ is the ratio of real units, and $\mathcal T_X$ is the single-anchor operator of §4.1. The error $\eta$ in (A13) is confined to the local prediction, and the $\eta$ of §5 is a weighted hit sum. Stiffness increments and single differences between trajectories are distinguished by the convention of §7.

## 1 Geometry and the order of cost accounting

Let $J=H_j,\ J'=J-\gamma,\ M=\lceil\log^2J\rceil,\ p=(\log J)^{P_0},\ t=p/\sqrt J$. A prime is used for the output, and $T^2=J'/J$. For real quantities we always take the physical $w=R_jv$. The real relative quantity of the input is $w_x-Tw'_{[x]}$, and the precision contains $\chi$. Write $g=B^{-1/2}\asymp J^{-1/2}$, $\delta=J^{-2.05}$, $\omega=e^{-p^{1/4}}$. We use the final exponent 64 in (2.3) of the main text, the eighth-order regular norm, the seventh-order regular difference norm and the canonical coefficient norm with $W_\sigma(u)=(1+u)^2 e^{\sigma u}$. Each regular **label is one function and one mask after the merging described below**. In the rotation and real directions
$$
 |v_x^q|,\ |v_x^w|\le \mathfrak w_{o,x}=t(1+d(x,o))^8
$$
we write $[f]_{k,o}$ for the sum of the suprema of orders 0 through $k$. The sums per anchor are computed separately for the bulk and for each admissible finite geometry, and then the supremum is taken. $C$ can be fixed before $L$. $C_L$ may depend on the already chosen $L$ and on the caps and weights chosen afterwards. $\mathcal P$ denotes a fixed polynomial, and $D$ may be enlarged in finitely many estimates. Below, $o_H(1)$ is uniform over all admissible inputs, depths, geometries and attempted one-step outputs.

### 1.1 Fix the loads before pairing

Scale the walk connecting the old centers continuously by $1/L$, sample it after every $M'/4$ of length, and round only at the end. The points of the original graph within distance $O(M)$ of this path, the $20M,50M$ local queries, the computational windows and the whole blocks all lie in balls of a fixed multiple of $M'$ around the new sample points, because $M/M'\le2$ and we may require $L<M/100$. When several records are connected simultaneously, join intersecting records at their original intersection points, choose a tree and traverse each segment twice. Each merging of arbitrarily many records costs only one fixed factor. For a single old load $s$ first fix the projected load $\widehat s$, leaving unused allowance if necessary, so that
$$
 4s/L\le\widehat s\le D_*(1+s/L).
 \tag{A1}
$$
$D_*$ contains the fixed overhead of a whole ball, one short window and the rounding. If $s\le L^{1/4}$, the entire projection and all windows read fit into a full square box centered at $O=[o]$ with radius a fixed multiple of $M'$, and it suffices to assign this box a fixed load. Otherwise we use the graph with holes along the walk. The radii used are determined by the reading scales and must not be enlarged according to the kernel tail rate $c_L^{-1}$.

Work backwards round by round from the final exponent 64. If the current enlargement, merging of intersections after projection, orbits, shortcuts or restoration of winding terms require $s_{\rm out}\le d\sum s_i$, and the next exponent is $b$, give the input an exponent of at least $bd+4$. Reserve two further units per round for the tree enumeration, and use $C_D e^{\sum s_i}$ for powers of the total load of fixed degree. The backward recursion passes through only a fixed number of rounds, and all descendants of a tree are costed together in one round. Call the largest reserved exponent $b_*$. It is unrelated to the parameter used for positive completion in the free kernels. At each stage one can choose a common integer budget from the sizes and upper bounds, including the later enlargements, and use it to determine whether the winding threshold is crossed. The cost only increases by a fixed factor. Choose $L$ with $b_*D_*/L\le16$. Then
$$
 e^{b_*\widehat s-64s}\le e^{b_*D_*-48s}.
 \tag{A2}
$$
The required $d,D_*,b_*$ all precede $L$. Threshold decisions are made per complete old label or complete new orbit. Both sides and all group images always use the same budget, and zero coefficients are retained. When the shortest period of the finite lattice is $n_*$, old winding terms satisfy $s\ge c_{\rm w} n_*/M\ge c_{\rm w} L C_{\rm adm}/2>L^{1/4}$ and $\widehat s\ge 2 c_{\rm w}(n_*/L)/M'$. The part near the threshold is also treated as large records. For the precise pairing see Appendix B. Hence the reflected images in a short label are either all paired as short terms or all retained as long terms.

### 1.2 Which reflection center

Fix the current **output lattice site** $O$. On the lifted lattice put $\rho_\epsilon(O+r)=O+(\epsilon_1 r_1,\epsilon_2 r_2)$, $\epsilon_i=\pm1$, where axis $1$ is space and axis $2$ is time. The following three commuting involutions generate a group $\mathcal G$ of at most eight elements.

* $S$ reflects space, with field values pulled back.
* $D$ reflects time and negates $w,k$.
* $C$ keeps the lattice fixed, negates $w,k$ and takes the complex conjugate of the function value.

Under every spatial or temporal reflection, oriented edges are pushed forward along paths, the real difference and integer of a reversed edge are negated, and the spherical transport is inverted. A time seam can first be moved to another lift, then reflected, and finally moved back to the original seam. The real minus sign of $D$ is taken once more, separately from the sign of reversed edges. $S$ itself preserves the positive time orientation and the time seam. For $C$ we have $(-1)^{-k}=(-1)^k$. Hence all three involutions preserve marks, distances, thresholds, vanishing of curvature and the extension in the fixed chart. The bulk is translated by whole lattice sites, and on a finite lattice the same operation is used on short lifts. The elimination of mixed-axis terms below uses only $S$, and $C$ gives reality.

When a reflection acts at the origin of the present step, its action on the fine lattice is
$$
 x\longmapsto LO+c+\epsilon(x-LO-c),\qquad
 c=((L-1)/2,(L-1)/2).
 \tag{A3}
$$
This is an integer lattice map also for even $L$, and it permutes the $L^2$ residue classes with $[o]=O$. In the **present step** we first contract using the existing normalization at each fine anchor. We then relabel the original output table under (A3), group by $O$ and remove the low orders. In the **next step** the previous $O$ is a single fine anchor $o$, and the old normalization already holds at that lattice site. At no step are prediction slopes at different fine anchors used to cancel one another.

## 2 A complete orbit can indeed serve as one label

### 2.1 Equivariant choices in the original table

Here we need a relabeling of the actual table. Reflection symmetry of the final partition function alone is not enough. We now specify one set of choices. All internal ambient colors and matrix indices at the same origin are first contracted into inner products or traces. Each currently fixed label then separately satisfies global $O(3)$ invariance and real translation invariance, and the changes of variables in Appendices K and E apply term by term. Under $U\in O(3)$ the spherical angular driver becomes $(\det U)U$ times the original driver, and the normal real variable is unchanged. Changes of lift, moves of the seam and relabeling of the edge integers use the formulas of those sections. The following rules preserve $\mathcal G$.

1. The initial flat side uses whole rows and full query windows. For the heat strip, a spatial reflection exchanges the two horizontal endpoints and inverts the driver, $X_s\mapsto X_{1-s}-X_1$. When compared in the same lift the midpoint is unchanged, the component along the stabilizer axis changes sign, and the two alignments are interchanged. Inversion of the sine bridge multiplies the $m$-th mode by $(-1)^{m+1}$. The cut rows, projections, midpoints, Gram matrices, bridge drifts and ratio chains are exchanged along with it. The endpoint area factors agree because the differential of the reversed endpoint at the preimage of the target is $-V^{-1}(dV)q_0$. A failed row retains its full inversion kernel and uses the joint inversion of Appendix E. The cutoffs are chosen even and invariant under inversion. After time reflection the real minus sign restores the original time phase, and the real minus sign alone gives the conjugate. The initial regular table also goes through the same grouping and removal of low orders below.
2. In blocking, each block independently selects, with equal weights, one of the four axis-reflected images of a fixed rooted tree (including the identity, and counted as four even when there are repetitions). This is a local probability variable. Whenever it is read, record the whole block, all possible tree paths and the queries. We do **not** take a separate sum of absolute labels over the different tree values. For each tree rule the change of integer variables inside the block is the same bijection formula, with $\bar k=0$ on the tree, and the non-tree integers and the root translation supply the remaining degrees of freedom. In the flat case the lifts differ at most by the root lift. The median point in the nonflat case is determined by quotient distances, and a change of the target root lift is relabeled by the root translation. Ties are split equally, and in the fallback $|Qq|<1/2$ a constituent point may be chosen with the $Q$ weights. Thus every branch is a normalized insertion, and permuting the branches by reflection does not change the weights. For a fixed choice first use the uniform upper bound and then average over the joint probability. When the reads are disjoint, so are the probability variables. The tests and supports of the initial selection are always recorded as unions. For an isolated far region all internal integers under the tree rule are zero, and the result is completely independent of the tree.
3. Use the conjugation average of Appendix D. The rows of edges and strips involving both endpoints, the plaquettes, the blocks and the reverse stencils are reflected about their actual centers. Geometric radii are measured by centers, and threshold boundaries include all ties. The two components of the vertical second row of the heat strip share the strip center and the activation test. Their lifts are taken at the endpoints of the corresponding left and right vertical edges, respectively. Spatial reflection exchanges the two rows, and time reflection reverses the orientation of each separately. It is not necessary to assign to the strip center a common lift across the two columns in the presence of odd curvature. To avoid treating the initial point of a positively oriented edge as a fixed point of the reflection, take the edge fiber at one endpoint, multiply by the transport sign of that edge when moving it to the other endpoint, and multiply the reversed chord by a further $-1$. The transport path of each term is reflected together with these short connecting segments at its two ends, and the reflected choices of the same coefficient are averaged with equal weights. Reversing twice then restores the original row because $\sigma_e^2=1$, with no need to assume that the large graph is flat. The computational cutoffs, zero-frequency corrections, activation tests, all path reads, the windows and their transposes follow the same rule. If the reference corner of a plaquette row has no fixed choice, one can use four duplicated rows, each multiplied by $1/2$, with the reference corner transformed together with its path. The measured square is the average of the four copies. This duplication is used only for the auxiliary residual rows, and the direct rows and energy rows still use the original matrix. In a small flat chart the paths give equal values. In a general chart there are only relabelings, row signs or orthogonal transformations, and the actual transpose is still retained. The shapes, stencil choices, spectral gaps, row and column moments and the four affine tests are unchanged. The column window is a square box centered at the corresponding point, and the zero-angle projection takes the average over all nearest blocks in a tie. The center distances of unoriented rows, the frozen region, the failure protections and the core groups are permuted accordingly. The median points in the core and hard reads, the fitted integers, ties, marks and all local tests are equivariant as well. The spherical tangent part and the real relative quantity of $gZ$ transform under the corresponding orthogonal transformations. The compressed reference marginal is therefore the relabeled marginal.
4. The geometric conditions of the various selections depend only on the above read sets, intersections and tests. Hence the connected components, the factorials for repeated origins, the alternating coefficients of the Mayer incompatibility graphs, the forbidden terms, the masks and the bounded insertions are relabeled one by one with the same weights (conjugated under $C$). Minimal spanning trees are used only for estimates. If lexicographic order is used when sources are allocated to anchors, first take the equal-weight average over the four axis reflections of the whole allocation rule together with its anchors and paths. This average is translation covariant. The allocation is made simultaneously for all openings and closings of the same short source. A single old vertex always uses $[o]$. Long records without a short lift retain only their original generation and group images, and no ordering that depends on a cut of the fundamental domain is used. For a connected term one can distribute equally among the projections of its origins according to multiplicity, and after choosing the root traverse the whole support along the intersection tree, again averaging over ties. The allocation coefficients sum to one. When terms with several origins are estimated by hits, no extra summation over arbitrary positions is needed.

The choices of walks, rounding and path finding also need to be specified. Trees chosen purely for cost estimates do not enter the weights. If these choices affect the graph actually added or the insertion of directions, first choose a deterministic translation-covariant procedure for an anchored source. Then record simultaneously the four results of "reflect the whole source, apply the same procedure, reflect back". For the graph read take the union. For path expressions entering the function take the equal-weight average, where each uses only the path recorded for it. The union graph uses only the total length of the four walks, and the factor for the added load is fixed. When preparing the enlargement, retain all intersection and exclusion decisions made on the old graph. The new disjointness requirements are used only in the subsequent regrouping. Thus even a record with a stabilizer does not require a reflection-invariant path.

By induction using the four rules above, the original list anchored at $O$ is the same table with multiplicities under $\mathcal G$. In the initial state and at every later step, the branch probabilities, integers and continuous variables are all contained in the weights of the terms. For the two families of initial rows with different shapes at $h=0$, first relabel each separately and then fill in zeros on the union. Different initial rows must not be forcibly identified as one row.

### 2.2 The algebra of averaging and its cost

At the bulk anchor $O$, index an original table by $i$, with function $F_i$ and old mask graph $X_i$, the weight having been absorbed into the function. Write the group images as $F_{gi}$. The reflected paths and the original read graph belong to $X_{gi}$. For each original index we can open one packet
$$
 \bar F_i=|\mathcal G|^{-1}\sum_{g\in\mathcal G}F_{gi},\qquad
 Y_i\supset\bigcup_g X_{gi},
$$
where $Y_i$ also contains all shortcuts, correction directions, anchors and their reflected images. If there is a stabilizer, no further division by its order is needed. Since $i\mapsto gi$ is a permutation, we have exactly
$$
 \sum_i 1_{X_i}F_i
 =\sum_i1_{Y_i}\bar F_i+
 \sum_i |\mathcal G|^{-1}\sum_g (1_{X_{gi}}-1_{Y_i})F_{gi}.
 \tag{A4}
$$
Equivalently, retain for each distinct orbit only one packet containing the unaveraged orbit sum. In the last term on the right every $F_{gi}$ is used only on its own legitimate branch. Each nonzero difference has an actual mark inside $Y_i$. If the original expression is an already integrated logarithmic term, whether it is forbidden is still decided by the original $X_{gi}$ and the original conflicts. First restore the forbidden term once as a whole, and then apply (A4) to the background. An intersection created by the enlargement is not treated as an original forbidden term. If the original function contains certain formal insertions with a minus sign, each of them likewise carries its old graph, and no old function value is invented on the new graph.

$d$ is invariant under reflections, and $[F_{gi}]_{k,O}$ is an isometric relabeling in the corresponding chart for the same geometry. Hence inside the enlarged graph $[\bar F_i]_{k,O}\le |\mathcal G|^{-1}\sum_g [F_{gi}]_{k,O}$, and the cost of the new support is paid from the reserve in §1. For differences the averaging is real linear, and $F^{(1)}-F^{(2)}$ enters the right-hand side directly. The old input gives only the regular norm **after grouping**. When the term next occurs alone, what is actually read is one function, $\bar F_i$ minus its low orders, with one factor $1_{Y_i}$, one product of smooth cutoffs and one Gaussian marginal. It is never split back into the $F_{gi}$ for estimation. If any part touches the core, so that the old mask must be read as a hard condition, the whole packet is treated as a hard read. If an output mark cuts off the grouping, the last term in (A4) is attached to the forced covering and cannot return to the regular terms. What is used in this way is precisely the original anchored norm.

## 3 The full first differential and all affine Hessians

This section is written on the current output lattice. For the initial heat-strip level replace $t',M'$ by the initial-level values. For a packet $F=\bar F_i$ we compute derivatives in the alignment chart where all relative quantities vanish. The constant field is $(e,w_0)$ and the tangent plane is $V=e^\perp$. The nonwinding condition specifies a lifted **record**. It does not require that transports along different long paths agree for arbitrary fields.

### 3.1 Low-order insertions

**Single-valuedness of the local chart.** For the affine tests here we choose lifts only inside the small flat rectangles that are read. By Appendix K §1, a frozen component contains the neighborhood of radius $3M$ of its seeds and has diameter at least $6M-O(1)$, whereas the filled rectangle of a single column window and the rows touching it has radius less than $M/4$. The rectangle contains no curvature witness, and the product of $\sigma$ along any closed path is given by the product over plaquettes and equals one. Hence the signed ambient fluctuations can change lift within the window, and the unsigned auxiliary normal vector is still computed with its own precision. The $\mathbb Z_2$ transport in the exterior region around a core of odd curvature may be $-1$, and no globally single-valued lift is assumed. The inverse matrices and determinant chains across windows retain their original signs and are costed by $(C_Le^{-c_LM})^\ell$ from K §4 and its polynomial factors. Transport on long masks always follows the prescribed path.

At each site use spherical exponential coordinates and real translations. The action of $-I$ on $V$ is an element of $O(3)$ fixing $e$, so all single tangential legs vanish. Let $a_x=\partial_{w_x}F(0)$. Real translation gives $\sum_xa_x=0$, and complex-conjugation symmetry gives $a_x=-\overline{a_x}$. Take the real direction $\mathfrak w'_{O,x}\operatorname{sgn}(\operatorname{Re}a_x)$ and the corresponding signs of the imaginary parts. Estimating separately gives
$$
 \sum_x |a_x|t'(1+d(x,O))^8\le 2[F]_{k,O}.                         \tag{A5}
$$
For each $x$ choose a declared path $\pi_x:O\to x$, adding shortcuts when needed. Let $c_{t'}$ be a uniform smooth odd clipping function, equal to $u$ for $|u|\le4t'$ and with global modulus $\le C t'$. Put
$$
 P_F=\sum_x a_x\sum_{e'\in\pi_x}\epsilon(e')c_{t'}(u_{e'}),\qquad
 Q_{q,i}=\tfrac14\sum_{\pm}|\operatorname{pr}_{q_O^\perp}q_{O\pm e_i}^{(O)}|^2,\quad
 Q_{w,i}=\tfrac14\sum_{\pm}u_{O\to O\pm e_i}^2 .
 \tag{A6}
$$
$\epsilon(e')$ is the sign of the path orientation relative to the stored edge. Outside the good graph $Q$ is extended using the same real clipping and the corresponding radial spherical clipping, and it is kept verbatim on $r'_e<4t'$. When the path choice has a stabilizer, take the group average. For fixed edge integers the derivative of the linear expression in an arbitrary real direction on the enlarged graph is
$$
 DP_F[v]=\sum_x a_x(v_x-v_O)=\sum_x a_xv_x.
$$
This is an exact path telescoping of the real derivative, so the **full first differential** of $F-F(0)-P_F$ vanishes at a constant field. The spherical paths affect only $Q$, whose value and first differential both vanish at a constant field.

In the coordinates anchored at $O$ write the slope as $A=(G_1,G_2,z_1,z_2)$, $G_i\in V,\ z_i\in\mathbb R$, and assign to $O+r$ the direction $(\sum r_iG_i,\sum r_iz_i)$. Let $H_F(A,A')$ be the second differential. $H_F$ is real bilinear and may at first be complex valued. For each tangent-plane matrix block, the group $O(2)$ fixing $e$ requires $U^\mathsf t H_{ij}U=H_{ij}$. Reflection in a single axis makes the off-diagonal entries zero, and exchange of the basis vectors makes the two diagonal entries equal. This also excludes the area tensor. $-I$ eliminates all $G_i z'_j$. Hence
$$
 H_F(A,A')=\sum_{i,j=1}^2
    (\alpha_{ij}G_i\cdot G'_j+\zeta_{ij}z_i z'_j).
$$
The spatial reflection $S$ at $O$ negates $G_1,z_1$ simultaneously and keeps $G_2,z_2$. Averaging over the complete orbit gives $\alpha_{12}=\alpha_{21}=\zeta_{12}=\zeta_{21}=0$. In addition $C$ makes all remaining terms real. Define $d_F=(\alpha_{11},\alpha_{22},\zeta_{11},\zeta_{22})$. At a constant field $D^2 Q_{q,i}[A,A']=G_i\cdot G'_i,\ D^2 Q_{w,i}[A,A']=z_i z'_i$, because the first orders on the two sides are $\pm G_i,\pm z_i$, respectively, and differentiating each square gives a factor of two. Hence
$$
 L_F=F(0)+P_F+d_F\cdot Q,\qquad f=F-L_F,\qquad
 f(0)=0,\quad Df(0)=0,\quad D^2f(0)[A,A']=0 .                            \tag{A7}
$$
The affine variations may include a constant term. Since $f$ is invariant, differentiating gives the identity $Df(X)[\mathcal V(X)]=0$, where $\mathcal V$ is any global rotation or real translation. Differentiate once more at a constant field. The terms containing $Df(0)$ vanish, so the second-order pairing of a constant direction with an arbitrary direction also vanishes. The additional terms in the second-order formula under a change of coordinates vanish as well. The conclusion holds equally if the exponential coordinates are replaced by the tangent projection or the logarithm.

### 3.2 Costs of paths and of the four directions

Make a round-trip walk from $O$ along the tree of centers of the record, of original length $O(M's_i)$. Let $z$ be the point where a direct path was last added, initially $O$. Suppose the walk has covered a further length $\ell$ on reaching a new center $y$. If $|z-O|+\ell>3|y-O|$, add the shortest path from $O$ to $y$ and start counting again from here. Since $|z-O|\le |y-O|+\ell$, the added length satisfies $|y-O|<\ell$, and the segments pay for these additions without overlap. Hence the total length is still $O(M's_i)$, and every center can be reached by a path of length $\le3|y-O|$. For each site $x$ read near a center attach a short path of length $O(M')$. When $|x-O|\lesssim M'$, take directly the shortest path in the ball centered at $O$ with radius a fixed multiple of $M'$. Then $|\pi_x|\le C(1+|x-O|)$, and the **union** of all paths is carried by a fixed multiple of $s_i$ balls and connecting segments. Here the $\ell^1$ distance on the unfolded lattice is used. The diameter of an enlarged short record is less than half of the shortest period, and in the required power weights this distance is equivalent to the periodic distance.

Let $r=[F]_{k,O}$. In the extension $r'_e<4t'$ on $Y_i$, (A5) gives $|P_F|\le C r$. The derivative sees only the two endpoints, and orders two and above vanish. The globally clipped version satisfies the same bound on values. The direction norm required for a unit slope is at most $1/t'$, because $|x-O|\le (1+|x-O|)^8$ and the spherical slope uses the rotation axis $e\times G_i$. Hence $|d_F|\le C r/(t')^2$. The nearest-neighbor tangent projection has value $\le4t'$ on the good graph of a single edge, and its normalized differentials of orders one through eight are all $O(t')$. The same holds for the real neighboring edge. The product gives $[Q]_k\le C(t')^2$, and the global value is of the same order. Therefore
$$
 [F-L_F]_{k,Y_i}+\sup|L_F|+t'\!\sum_x|a_x|(1+|x-O|)+(t')^2|d_F|
 \le C r .                                                             \tag{A8}
$$
Each term satisfies the same estimate for $F_1-F_2$, with the paths and clippings fixed on the two sides. All constants use only the fixed geometry and $k\le8$. When a bulk insertion missing on the finite torus has its counterterm attached to the original long record, the path values are computed by the length on the unfolded lattice, the real derivative still telescopes inside the graph, and folding can only decrease the distance weights. Hence (A8) still holds with the same bound for the required counterterms.

For comparison consider an ungrouped quadratic expression in $w$, $(w_{o+e_1}-w_o)(w_{o+e_2}-w_o)$. Its four diagonal coefficients all vanish, but its bilinear pairing on the two axis slopes is one. If its leading part is retained term by term, one obtains only $L^{-2}$. This shows that (A7) must be completed before absolute values are taken.

### 3.3 Two identities inside and outside the mask

To the first term of (A4) apply
$$
 1_Y F=1_Y(F-L_F)+L_F-(1-1_Y)L_F .                                    \tag{A9}
$$
The second term on the right is a global **bounded** insertion. In the bulk first take the absolute sum per anchor. On summing over translations, the signed number of occurrences of each directed edge in $\sum_O P_F$ is the sum of the algebraic displacements of the corresponding paths, which converges absolutely by (A5). $S$ eliminates the spatial coefficient, and the temporal coefficient is purely imaginary. After folding, the clipped sum is counted with path multiplicities and is still the same coefficient times the clipped sum over the time edges of the whole torus. The unimodular ratio that restores the actual linear expression in time is given only to the unique owner of an actually marked edge. The sum of the direction labels is $\Delta\cdot Q$, $\Delta=\sum_{i\ {\text{per bulk anchor}}}d_{\bar F_i}$. If some bulk entry is unpaired on the torus, first insert its global low-order terms and the counterterm with a minus sign as in Appendix B, and then split the counterterm into a winding regular term on the graph mask of the original length and a forced term outside the graph. Original expressions on the finite torus that are unmatched are treated directly as winding terms. No further $\Delta$ is ever taken from finite-torus remainders of this class.

The bounded terms outside the graph in (A4) and (A9) use only the uncanceled original costs. Let $b$ be the exponent needed later, $s_{Y_i}\le d s_i,\ b_{\rm raw}\ge bd+4$, $R=\sup_O\sum_i e^{b_{\rm raw}s_i}r_i$. Inside the graph (A8) per anchor directly gives $CR$. When the corrections $h_i$ outside the graph are summed over hits of a site $\xi$, the distance from a possible anchor to $\xi$ is at most $CM's_i$. Hence
$$
 \sup_\xi\sum_{Y_i\ni \xi} e^{b s_{Y_i}}\sup|h_i|
 \le C\sum_{s\ge1}(1+M's)^2e^{-4s}R\le C(M')^2R .                      \tag{A10}
$$
For a single difference use $R_\Delta$ instead. Here $R$ can be taken directly as the sum of the original costs **before grouping**. It is forbidden to assume cancellation first outside the graph. Every nonzero correction touches an actual mark and is paid for together with the nonempty combinations of Appendix C. It must be restored only after the actual seeds have secured the cost $e^{-p^{3/10}}$. By itself $(M')^2R$ cannot be divided by the covering cap. The accounting per anchor inside the graph does not have this factor.

## 4 The leading coefficient of isolated regular terms

### 4.1 The actual operator at a single fine anchor

Isolated means that only the **first power** of the exponential increment of a single old regular label occurs, with no other origin, core, failure, ratio chain or determinant chain. By Appendix K, an old graph that comes within $14M$ of a seed at any position is a hard read as a whole packet. Hence every site read here satisfies the far-region prediction. The linear coefficient of the Mayer logarithm is one, and no further root needs to be chosen for the graph read. Including the original mask, compute inside the enlarged good graph
$$
 \mathcal T_X f_X
 =\mathbb E_{C_s[I,I]}
     \left[\prod_{e\in X} C_{t/2,3t/4}(r_e(\Phi))\, f_X(\Phi)\right].
 \tag{A11}
$$
$\Phi$ is the spherical exponential and real translation of the current actual mean plus $gZ$. $C_s[I,I]$ is the finite-range reference marginal, which within the present fixed chart does not depend on the output direction. $f_X$ is one function already normalized by (A7) in the previous step, or an original winding function. The mask differences from the enlargement are for the moment costed as in (A10), where the uncontracted $C_L\mathcal P(M,p)(1+s)^D[f_X]$ may be used, since only corrections at actual marks are needed. Here we do not require that the reflection $x\mapsto 2o-x$ **commute** with the computational prediction, boxes, marginals or fine residue classes of the present step.

Let $\mathfrak w_x=t(1+d(x,o))^8$. Take $G=\prod_{x\in I} C_{c_Lp/2,c_Lp}(Z_x)$. Under a simultaneous sign change of all components $G$ is even. Before choosing $L,W$, enlarge the leading constants for the fine edges and observations of the actual prediction in Appendix K (K13) so that they cover the $4t'$ extension, for example by premultiplying by 8, and leave a strict margin. Then on the support of $G$, on inserting any $\rho gZ,\ |\rho|\le1$, the old edges satisfy $r_e<t/8$ and the cutoff is identically one. On $1-G$, by a union bound over single-site tails and one application of Cauchy–Schwarz, the total cost for output differentials of orders 0 through $k=8$ or 7 is
$$
 C_L g^{-D}\mathcal P(M,p)(1+s)^D e^{-c_Lp^2}[f_X]_{k,o}.
 \tag{A12}
$$
The reason is that $|I|\le C_LM^D(1+s)^D$, at most eight cutoffs and coordinates are differentiated, the denominators contain only a fixed power of $t^{-1}$, and the spherical exponential on real vectors, through the sine, the cosine and the continuous extension at zero, gives polynomial bounds for derivatives of fixed order. One Gaussian moment loses only a fixed power of the number of reads. (A12) is used only for a **single term**, and no tail cost is claimed simultaneously for arbitrarily many overlapping old graphs.

When $s\le L^{1/4}$ the projected full box has diameter $\le C M'$, and in one chart the integers and seams can be removed. Since $M't'=o_H(1)$ and $Mst=o_H(1)$, the old sites read can also be aligned to the same fixed small ball. Take $e=q'_O$, held fixed under differentiation. Rotate $\Phi_o^q$ to $e$ along the shortest arc, rotate the whole graph with it, and subtract $\Phi_o^w$ from the real part. Denote the resulting logarithmic and real relative coordinates by $A^{\rho Z}$, $A=A^0$. Let $F$ be the expression of $f_X$ in these anchored relative coordinates. Invariance of each label under global rotations and real translations gives equality of the function values. $F$ still satisfies (A7) at the alignment point, and its multilinear derivatives of each order have norms $\le C[f_X]_{k,o}$ when the argument is measured in the maximum norm weighted by $\mathfrak w$. Specifically, the tangential variation $V$ at each site can be represented by the rotation axis $q\times V$. Repeated differentiation is grouped according to set partitions, and the axis of a single group $B$ at site $x$ has modulus at most $C_k\prod_{i\in B}|V_{i,x}|$. After one weight is divided out there remains $\mathfrak w_x^{|B|-1}\le1$, because $C_Lt M^8=o_H(1)$ once $L$ is fixed. Each group is still one complete independent direction field, with no enumeration of positions. All edges of the graph on the segment $[0,A]$ stay within $4t$, because the length distortion of the logarithm and the exponential inside the fixed small ball is $1+o_H(1)$ and $r_e<t/8$ at the endpoint.

### 4.2 Affine approximation and cancellation

We use the kernel moments (D4) of Appendix D and the actual prediction (K19)–(K22) of Appendix K. Take $y_Y=\operatorname{pr}_{e^\perp}q'_Y$ and $T(w'_Y-w'_O)$, respectively, where the real base point is also held fixed under differentiation. Extend $y$ outside the full square box by clipping back to it, and put
$$
 b_x=\sum_i (x-o)_i(\nabla_iP_h y)(o),\quad
 \eta=C_LM^D(t+e^{-c_LM}).
$$
The differential at a constant field of the alignment of the fixed graph is $v_x-v_o$, so the linear leading part of $A_x$ is $(P_h(x)-P_h(o))y$. The remainder of the mean, the nonlinearity of the chart and their normalized derivatives are $O(\eta)$ after division by $\mathfrak w_x$, because input terms of degree at least two retain two factors of $t$ after normalized differentiation, and the computational truncation difference is $O_L(tM^D e^{-c_LM})$. This derivation uses only the prediction in the windows read and the rows meeting them, and the extension is used only to compute bounds. Inside $G$ the additional first-order noise is $g$ times a fixed tangent-plane projection difference and a real difference, independent of the output. The output derivatives of terms such as the moving projection contain $g|Z|t'$ and are therefore also included in $\eta$.

When $|x-o|=m\le L$, $y$ and the first-order directions have modulus $\le Ct'(1+|Y-O|)^8$ at $Y$. Along $m$ steps, the sums of the row sums of first differences and of second differences give $Ct'm/L,\ Ct'm^2/L^2$, respectively, because the coarse anchors on the path are at bounded distance from $O$. For a negative step first shift backwards and then change sign, and the error of the backward shift is again paid for by the second differences. When $m>L$, the zeroth-order row sum gives $Ct'(1+m/L)^8$. After division by the old weight this is at most $CL^{-8}$, and $b_x$ satisfies the same bound. Input directions of order two and higher already carry at least two factors of $t'$. Hence, with $\|v\|_{\mathfrak w}=\sup_x |v_x|/\mathfrak w_x$,
$$
\begin{split}
 \|D^m A\|_{\mathfrak w}+\|D^m b\|_{\mathfrak w}&\le C/L+\eta,\\
 \|D^m(A-b)\|_{\mathfrak w}&\le C/L^2+\eta \qquad(0\le m\le2),\\
 \|DA^Z\|_{\mathfrak w}&\le C/L+\eta,\qquad
 \|D^m A^Z\|_{\mathfrak w}\le\eta\quad(2\le m\le8).
\end{split}                                                            \tag{A13}
$$
Every $D^m b$ is an affine direction centered at **this one old anchor**. Here only this bound on the derivatives is required, and the value of $A^Z$ is treated separately by Gaussian moments.

For $0\le m\le2$ expand $G D^mF(A^{\rho Z})$ to first order at $\rho=0$. The first derivative is odd in $Z$ and integrates to zero. In the remainder each $\rho$ derivative carries $gZ$. When the two fall in different groups we divide by $t$ twice, when in the same group only once, and all other groups without $\rho$ have a factor $t'$. At most fourth-order derivatives of $F$ are used. By $\mathbb E \|Z\|^2\le C_L|I|$, the error from removing the fluctuation and replacing $\mathbb E G$ by one is at most
$$
 C_L M^D(1+s)^D p^{-2}[f_X]_{k,o}+\text{(A12)} .
$$
Here the derivatives of the analytic charts are bounded by their suprema on a fixed small ball, with no additional positive power of $p$. Let $H=D^2F(0)$. The quadratic Taylor leading parts of the actual value, the first order and the second order are, successively,
$$
 \tfrac12 H(A,A),\quad H(A,A_1),\quad H(A_1,A_2)+H(A,A_{12}).
$$
For each pair $(v,w)$ take the corresponding $b$ and its derivatives $v_b,w_b$. **First apply (A7) to the bilinear form**,
$$
 H(v,w)=H(v-v_b,w)+H(v_b,w-w_b).
$$
By (A13) and $(C/L+\eta)(C/L^2+\eta)\le C(L^{-3}+\eta)$ we obtain $(C L^{-3}+C\eta)[f_X]_{k,o}$, where $\eta\le1$ and the cross terms and $\eta^2$ have been absorbed. Here only the upper bound $L^{-3}$ is used. The norms multiplying the cubic Taylor remainder are, respectively, $\|A\|^3,\ \|A\|^2\|A_1\|,\ \|A\|\|A_1\|\|A_2\|+\|A\|^2\|A_{12}\|$, with the same cost. For $3\le m\le k$ differentiate $F(A^Z)$ directly by groups. The partition into singletons contains at least three first-order variations, and every other partition has at least one variation of order two or higher. All give the same cost. No ninth derivative has been borrowed from the old label.

### 4.3 Long labels and a single difference

When $s>L^{1/4}$, including all old winding terms, we do not use a common rotation of the whole graph. Each site is computed in its own local chart, and the kernel moments (D4) give for the first differential
$$
 \sum_Y |P_h(x,Y)|t'(1+d(Y,O))^8
 \le Ct'(1+d(x,o)/L)^8\le C\mathfrak w_x .
$$
Since $d([x],O)\le C+d(x,o)/L$, the local clipping can be done so that the distance to $[x]$ does not increase. Variations of the duplicated anchor have the same cost. The derivative of the real lift translation is zero. Variations of order two and higher, the nonlinear error of the first derivative and multivariable groups from changes of chart all have the additional cost $C_L M^D(1+s)^D(t+e^{-c_LM})$, because after one factor $\mathfrak w_x$ is divided out the remaining weight is at most $C_L t M^8(1+s)^8$, and only fixed powers occur. Inside $G$ the bound $g|Z|\le C_Lt$ suffices. Hence
$$
 [\mathcal T_X f_X]_{k,O}\le
 \left(C_{\rm sh}L^{-3}1_{\{s\le L^{1/4}\}}+
 C_{\rm lg}1_{\{s>L^{1/4}\}}+
 C_L(1+s)^D\varepsilon_H\right)[f_X]_{k,o},
\quad
 \varepsilon_H=M^D(t+e^{-c_LM}+p^{-2})+
               g^{-D}\mathcal P(M,p)e^{-c_Lp^2}.                       \tag{A14}
$$
The leading constants for short and long labels contain only kernel moments, the fixed dimension and chart derivatives, a finite number of groups and $t'/t\le2$. The vanishing of the low orders is linear for the difference of the two sides, and $k=7$ applies directly to $\mathcal T_1(f_1-f_2)$.

For $(\mathcal T_1-\mathcal T_2)f_2$ use the path of Appendix D and a common $I$. Here $E=L^{-h}+|\lambda|/J$. For $h\ge1$ the bounds $\|\dot C\|\le C_L E,\ \|C^{-1}\|\le C_L$ hold for the compressed marginals, and the root of a fixed moment of the score $\tfrac12(Z^*C^{-1}\dot C C^{-1}Z-\operatorname{Tr}C^{-1}\dot C)$ is $\le C_LE(1+|I|)$. The mean varies by $O_L(EtM^D)$ and the fluctuation by $O_L(Eg|Z|)$, while the duplicated real base point does not move. After division by $t$ each differentiated input direction contains only polynomials in the position and $Z$. Moving the old function uses at most seven plus one differentiations, and it is set smoothly to zero outside the mask. Hence
$$
 [(\mathcal T_1-\mathcal T_2) f_2]_{7,O}
 \le C_L E\mathcal P(M,p)(1+s)^D[f_2]_{8,o}.                            \tag{A15}
$$
For $h=0$ use the single-trajectory upper bound twice together with $E\ge1$, and allow zero placeholders in the row spaces of the tree and of the rectangular initial rows. The actual geometry does not change along the path.

### 4.4 From $L^{-3}$ to $L^{-1}$

Fix the output anchor $O$ and enumerate only the $o$ with $[o]=O$. Each old packet has one original (A11), the allocation is still with equal weights after (A4), and the load sums per anchor have already been computed for the old table. Using (A2) in (A14), for a single side or for the difference under the same map we obtain
$$
 q_1\le e^{b_*D_*} L^2
 \left(C_{\rm sh}L^{-3}+ C_{\rm lg}e^{-48L^{1/4}}+
 C_L\varepsilon_H\sup_{s\ge1}(1+s)^D e^{-48s}\right)
 \le C_{\rm iso}/L+o_H(1).                                             \tag{A16}
$$
One can take $C_{\rm iso}=e^{b_*D_*}(C_{\rm sh}+C_{\rm lg}\sup_{\ell\ge1}\ell^3e^{-48\ell^{1/4}})$ times the fixed number of copies for the two tables, finite torus and bulk. The factor $L^2$ comes from the full set of $L$ by $L$ residue classes and is not counted again by sites read. Counting hits by sites read would introduce $M^2$ and destroy this bound. Tree sums of order greater than four and corrections outside the graph have independent small factors when summed over hits, and none of them enters (A16).

There is one more ordering of masks here. If the original isolated graph read does not fill the full box of §4.1, **first** enlarge it to the full box (for long labels add only the reads needed window by window), using $1_X T=1_{X^+}T+(1_X-1_{X^+})T$. The last term is attached to actual marks at the uncontracted cost $C_L\mathcal P(M,p)(1+s)^D[f_X]$ and the corresponding single difference. Here one uses the old norm site by site and the smooth extension in the fixed chart, and the evaluation uses no common rotation. The original isolated terms in $R$ below are all counted starting from $X^+$. At this **first** enlargement the $R$ of (A10) must be replaced by the anchor sum of this uncontracted cost, that is, at most $C_L\mathcal P(M,p)\delta$. The hit sum in (A10) is therefore at most $C_L(M')^2\mathcal P(M,p)\delta$, with a further factor $\tau$ after tagging. Here $(M')^2$ can be absorbed into the fixed polynomial. The subsequent (A4) and (A9) can already use (A16). An uncontracted single difference is never fed back into the interior of the graph.

## 5 The full power for sums over non-isolated trees

Use the common difference quantity of the two sides
$$
 U_{\rm can}=\sum_{i=1}^8 u_i,\qquad
 \tau= U_{\rm can}+f/\delta+k/\omega+E ,
$$
where $f,k$ here are the regular difference and the covering difference not divided by their caps. If $\tau=0$, all single differences vanish. In what follows we write for $\tau>0$. Take $g$ to be the larger of the two sides. The two are equivalent along the allowed path, and the fixed factor is contained in the cap of each vertex. We use (K11) of Appendix K and the integration and component regrouping of Appendix C. Below we state explicitly that only the envelopes they give for **one fixed selection under one common integration** are needed. We do not take independent moments of the individual factors in the same marginal.

### 5.1 Costs of atoms and localization

Only when there is no core, no actual failure and no ratio chain do we treat all participating terms as ordinary terms. For ordinary finite stencils the normalized order is estimated by the table below. To avoid taking suprema over the infinite support of the Gaussian, the increment of the physical square minus the affine square is treated as an ordinary term on $\rho_i=\prod_{x\in I_i} C_{p,2p}(Z_x)$, and the remaining $(1-\rho_i)(e^V-1)$ is treated as a single failure. The graph cutoff of an old label itself bounds the value, and the cost of removing its plateau **must not** be charged repeatedly over arbitrarily overlapping old labels. In the table $a$ is the untagged cost in modulus, and $d$ is the cost after the difference is taken at that vertex and divided by $\tau$. The actual parameter derivative appears only once. All entries in the table may be multiplied by $C_L\mathcal P(M,p)$, the powers of paths and loads are listed separately, and predivision by $g^{.96r}$ means multiplication by $g^{-.96r}$.

| Source | Assigned order $r$ | Upper bound for $a+d$ | Left after predivision |
|---|---:|---|---|
| Protected full difference of local physical rows minus affine rows | 1 | $g$ | $g^{.04}$ |
| Zero-angle stationary square or spherical area Jacobian with constants removed | 2 | $g^2$ | $g^{.08}$ |
| Old canonical packet, degree $n$, displayed $B^a$, coefficient $b_X$, single difference $\dot b_X$ | $n-2a\ge1$ | $g^r(1+u)^D(\lvert b_X\rvert+\lvert\dot b_X\rvert/\tau)$ | same expression with $g^r$ replaced by $g^{.04r}$ |
| Old regular packet | 4 | $(1+s)^D([f_X]_8+[\dot f_X]_7/\tau)$ | $O(g^{.26})$ after summing over old anchors |

In the first row the tangential linear rows agree with the physical rows. The normal component of the spherical zero-angle row is $O_L(M^Dt^2)$, the two pure squares in the orthogonal normal direction cancel exactly, and the moving-projection difference carries one further field difference. Hence before multiplication by $B$ the terms are at least cubic. The linear identity in the last row of (K4) holds for the full kernels, and the correction of the normalized mean starts at second order and is multiplied by one more output row, so it is also at least cubic. The remaining small window defects, which vanish for the full kernels, and any pure truncation terms are listed separately as exceptional. The second row uses the square of the prediction residual $O_L(M^D(t^2+te^{-c_LM}))$ times $B$ and $\log(\sin v/v)=O(v^2)$. Each undifferentiated old relative leg is $\le Ctu$, and the additional displacement from the correction is at most quadratic, so the cost of the original packet is used. An old regular packet uses its original norm, with $\delta\le Cg^{4.1}$. Values and normalized derivatives are of the same order, because one output direction given to a field difference carries $t'$ and fixed position weights, and when it is given to the $t^{-1}$ of a cutoff the two cancel. At most eight hit positions can introduce $(1+\|Z\|)^D$, and there is no need to multiply each undifferentiated old packet by further Gaussian powers. The seventh-order difference of the old label is used under a fixed map, and derivatives of the map use the eighth order on the unchanged old label. Along the common path the variations of the kernels, relative means and $g$ gain a further factor $C_LE$ within the above costs, using $E/\tau\le1$. Without hard reads there is no fixed loss $g^{-D}$. The common Gaussian score contributes another $\tau$ times a polynomial in the total load and is paid for only once. Hard reads allow a fixed negative power only when there are actual seeds, and this expense is listed in §5.3.

For any new hit site the number of old anchors is at most $C_L M^2(1+s)^2$, because $\widehat s\le D_*(1+s/L)$. In a packet of old length $u$ use $C_LM^2(1+u)^2$ instead. For regular packets, split into layers by the load and put $F_X=[f_X]_8+[\dot f_X]_7/\tau$, where the upper bounds of the two sides may be added. Then
$$
\begin{split}
 \sup_\xi\sum_{X:\xi\in P'_X} e^{b_*\widehat s_X}g^{-3.84}(1+s_X)^D F_X
 &\le C_L M^2g^{-3.84}
       \sum_{s\ge1}(1+s)^{D+2}e^{-48s}
       \sup_o\sum_{X:o,s}e^{64s}F_X\\
 &\le C_L M^2g^{.26}.
\end{split}                                                             \tag{A17}
$$
Here we temporarily use $P'_X$ for the full query after projection, and $C_L$ already contains $e^{b_*D_*}$. The projected load of an old canonical packet is $\le C(1+u/(LM'))$. Take $H$ large enough that $b_* C/(LM')<\sigma/2$. The remaining $(1+u)^{D+2}$ is paid from $W_\sigma(u)$, and on summing over integer lengths $e^{-\sigma u/4}$ can still be retained. From the already fixed slot caps and $u_i/\tau\le1$ we obtain $C_L\mathcal P(M,p)g^{.04r}$. The fixed stencil of a local row can hit a given site from $C_L M^D$ positions. Hence all ordinary hit sums after predivision, together with their normalized single differences, are in total
$$
 \eta_{\rm ord}\le C_L\mathcal P(M,p)(g^{.04}+g^{.26}).
 \tag{A18}
$$

### 5.2 Repeated terms, trees and the Mayer logarithm

In the ordinary part expand $e^V-1$ as $V^m/m!$ over $m\ge1$, where the attached protections and $\rho_i$ appear only once, as in the original expression. When the old graph cutoff multiplies the increment, $m=1$ is precisely the smooth function used in (A11). Put $a^*=g^{-.96r}a,\ d^*=g^{-.96r}d$. The predivided bounds for the value and the tagged term are
$$
 \sum_{m\ge1}\frac{(a^*)^m}{m!}=e^{a^*}-1,\qquad
 \sum_{m\ge1}\frac{m d^*(a^*)^{m-1}}{m!}=d^*e^{a^*}.
$$
Normalized differentiation gives at most a permutation loss $(1+m)^8$, which is absorbed by $m!$, because (A18) guarantees that every $a^*+d^*$ is small. When the same origin is hit several times, charge the support cost only once, or repeat the support cost as well, the latter being a larger nonnegative bound. The unbounded increment outside $\rho_i$ uses (K11).

Replace each atomic weight by the nonnegative $A_i(z)=a_i^*+z d_i^*$. The sum of the coefficients $[z^0],[z^1]$ lies within the bound at $z=1$. To localize the total derivative, first allocate the ordered directions among the atoms. The number of positions is $\le C(1+\sum_i s_i)^D$, including the weight ratios after a change of anchor, because the path lengths between anchors are $\le C_LM\sum_i s_i$ and at most eight directions are changed. By (K11) the $Z$ polynomials and the score of the common integration add one more total power of the same type. For any fixed $D$ we have $(1+S)^D\le C_D e^S,\ S=\sum_i s_i$, where $s_i$ is the integer load in the present tree estimate. If the single global score has no designated site, directly multiply the bound for the product of untagged terms by $E/\tau$ and this total power. After each grouping retain the coefficients 0 and 1.

Let the input exponent of this round satisfy $b_{\rm in}\ge db+4$, let the output load be $\le d S$, and suppose
$$
 \eta=\sup_\xi\sum_{i:P_i\ni\xi} e^{b_{\rm in}s_i} A_i(1),\qquad
 |P_i|\le C_L M^2s_i .
$$
Give each vertex the cost $B_i=e^{(db+1)s_i}A_i(1)$, one unit of which pays for the total power. Let $T_m(i)$ be the positive sum over rooted trees of height $\le m$. Then
$$
 T_0(i)=B_i,\qquad
 T_{m+1}(i)\le B_i\exp\!\Big(\sum_{j:P_j\cap P_i\ne\varnothing}T_m(j)\Big)
 \le B_i e^{s_i},
 \tag{A19}
$$
where only $C_L M^2\eta\le1/4$ is needed. By the induction hypothesis the intermediate sum is $\le C_LM^2s_i\eta$. Unordered children that are distinct nonrepeatable letters can be relaxed to children with repetitions, dividing by the factorial of the number of arrangements. For Mayer vertices with repetitions first number the $n$ vertices and divide by $n!$. Designating a root that hits $\xi$ changes the denominator to $(n-1)!$. In the splitting into subtrees, the multinomial coefficients of the partition of labels cancel the factorials outside the blocks, and the unordered children of the root still give $1/d_{\rm root}!$. A connected selection has at least one spanning tree. Group the alternating sum over Mayer incompatibility graphs by minimal spanning trees with respect to a fixed total order of the edges. Given a tree $T$, the optional non-tree edges are exactly those larger than the largest edge on their respective tree paths. The weight of each group is the sign of the tree times $(1-1)^{\#\text{optional edges}}$, with modulus at most one. Hence (A19) controls both rounds simultaneously. Summing over hits by the root, we obtain an output $\le C_L\mathcal P(M,p)\eta$, which still tends to zero after multiplication by $C_LM^2$ for the next round. If there are additional constants multiplied per vertex, incorporate them into $A_i$ in advance. The fixed polynomials from finitely many rounds are also paid for by the positive powers in (A18). The total cost does not depend on the height of the tree.

### 5.3 Restoring the total order, and exceptional terms

In the power series a source repeated $m$ times counts with order $mr$. A term that contains an old regular term and is not (A11) must have at least one further positive order, or $m\ge2$, or be accompanied by an exceptional term, because field-free zeroth-order constants have already been extracted and the actual unbounded phase has been displayed as a whole or confined to the curvature groups. Hence every term containing such an old term has total order $\ge5$ when there is no exceptional term. For ordinary terms first find the predivided sum in (A19), and then restore $g^{.96\sum mr}$ term by term. The positive coefficient bounds allow $g^{4.8}$ to be taken out directly. Using the remaining $g^{.04}$ of (A18) to absorb logarithmic polynomials of fixed degree, we obtain
$$
 \|\text{ordinary sum of total order at least five}\|_{8,b_{\rm raw}}\le C_Lg^{4.8},\qquad
 \|\text{corresponding difference}\|_{7,b_{\rm raw}}\le C_Lg^{4.8}\tau .                   \tag{A20}
$$
The anchor also lies in the full record, so the hit sum can be used. If the support is enlarged further when intersecting terms are grouped, a new hit site can be localized by an old hit site within distance $\le C_LM S$ of the original graph, which costs at most an additional $C_LM^2(1+S)^2$, again covered by the margin already reserved.

When exceptional terms occur, after one fixed original integration is completed the joint bound of Appendix K gives $e^{-c_Lp^2n_0}$ according to the number of seeds $n_0$, $e^{-c_Lp^2 n_1/M^D}$ according to the number of local failures $n_1$, and $(C_L e^{-c_LM})^l$ for each chain of length $l$. These are the shares beyond the actual tail, the curvature cost and the nonempty-list cost already retained. For the core, enumerate the seeds by rooted plane trees (at most $4^{n_0}$ tree shapes, with $C_LM^2$ relative positions per child edge). Together with the fixed states and one localization of a hit there are in total $\le(C_LM^D)^{n_0+1}$ possibilities. Each failure position has $C_LM^D$ possibilities, and for each chain the choice of the hitting step and the enumeration in both directions give at most $(1+l)(C_LM^D)^{l+2}$. Old coverings, old regular terms and canonical packets are each summed by their weighted hit sums. For old coverings, both the untagged hit sum and the tagged hit sum divided by $\tau$ are bounded by $\omega$, and projection as in (A17) gives a further factor $C_L\mathcal P(M,p)$. When curvature is present and a single difference is taken, the one-sided restricted cost $e^{-F_h}\le L^{-h}\le\tau$ is used instead, and a new restricted cap is calculated separately and independently.

The load of each exceptional atom is at most a fixed multiple of $n_0,n_1$ or $l$. Since $p^2/M^D\gg\log J$ and $M/\log J\to\infty$, for each kind of exceptional term the hit sum, after deducting the above entropy, the exponential loads, one fixed $g^{-D}$ and the predivision $g^{-4.8}$, is still an arbitrary fixed inverse power. Terms containing at least one exceptional term are summed by the same (A19), and restoring $g^{4.8}$ once gives the same bound as (A20). Long chains without seeds use only their exponential in $M$, and $e^{-p^{3/10}}$ is not demanded from them. For the reserve and reassembly of nonempty output forced coverings see Appendix C.

## 6 Formal fourth-order graphs and canonical coefficients

On the unfolded bulk lattice assign to each leg a shortest coordinate path from the anchor to its endpoint. Together with all reflected images these paths form the graph of a canonical packet. $u=1+\sum_\nu |r_\nu|_1$ is counted with multiplicity. The quadratic correction uses half squares of the nearest neighbors on both sides, with the same mask as the original long term and the whole orbit. The $W_\sigma$ cost is charged for each original term and each correction according to its own displacements, and a correction retains the provenance of its original term. Coefficients with the same tensor and ordered displacements are combined in a fixed basis and on the same canonical graph. The lifts along arbitrary old paths of the large graph must not be changed at will.

The full-kernel coefficients are computed only on the common graph on the unfolded lattice, and the supports are restored according to §6.2. Give each field difference and each $gZ$ order one, and each explicit $B$ order minus two. For the relative quantities take the spherical tangent projection at the anchor and the path sum of the real lift differences. The stabilizer of the common spherical anchor is the whole $O(2)$, so odd numbers of tangential legs and the area tensor, which is odd under reflection, are excluded. Time reflection simultaneously inverts the real variable, and spatial reflection is independent. Hence there are only two colors with two axes each in the affine quadratic part, and among the one-leg terms only that with the temporal real difference can survive. Real negation together with complex conjugation makes this term purely imaginary and the affine quadratic coefficients real. Even if a nonlocal real part enters through many paths, the linear coefficient after summation over translations is still the algebraic sum of the oriented displacements.

A vertex of positive order has normalized order $r\ge1$, and its field degree $n$ and displayed prefactor $B^a$ satisfy $r=n-2a,\ a\le1$. If a centered Wick graph is connected, its $v$ vertices have at least $v-1$ pairings between vertices, and each pairing lowers the displayed power by one and the degree by two. Hence for total order at most four the remaining degree is at most $r+2$. Apart from the constant and linear terms, ordered by order and within the same order by decreasing degree, these are exactly
$$
 BP_3;\qquad BP_4,I_2;\qquad BP_5,I_3;\qquad BP_6,I_4,B^{-1}J_2.
 \tag{A21}
$$
Choose bases in the spaces of invariant tensors of fixed degree. The complex variables $y_1\pm i y_2$ on the two-dimensional tangent plane have opposite weights under axial rotations, so an invariant term contains equal numbers of positive and negative weights. Multiplying in pairs produces only inner products and oriented areas. Reflection removes odd numbers of areas, and even numbers of areas are reduced pairwise to inner products by second-order determinants. Thus the products of inner products span the space, and we take a fixed subbasis of them. The norms of tensor multiplication, basis change, projection and the finite group average cost only fixed constants. To change the anchor in a common lift use
$$
 y_o(x)\cdot y_o(z)=q_x\cdot q_z-(q_o\cdot q_x)(q_o\cdot q_z).
$$
Expand the right-hand side in the common anchor coordinate $v$. The leading term is $(v_x-v_o)\cdot(v_z-v_o)$, and the rest is of degree at least four, because the parallel part of each $q$ is $\sqrt{1-|v|^2}$. The real differences along paths add exactly inside a common small ball. Thus the higher-order terms produced by each change of anchor are still sums of tensors of fixed degree, retaining the origins, displacements and all kernel lines.

**Off-diagonal terms.** A graph has at most four origins. The positions inside each vertex are connected through old labels and kernel rows, and different vertices are connected by Wick lines. Going back to the common root, the path length of each output leg is bounded by the lengths of all kernel lines (in coarse units), the old paths $u/L$ and errors at a fixed number of block ends. The total length with multiplicity increases only by a fixed factor $C_*$. First choose $\sigma>0$ so that $4C_*\sigma$ is smaller than all full-kernel exponents, and then choose $L>4C_*$. The polynomial in $W$ is bounded by one more share of the exponential. When an old quadratic short correction carries the length of its original packet, use $|a|(1+u)^d e^{2C_*\sigma u/L}\le C_d|a|W(u)$. With the root anchor fixed, use entrywise bounds for the non-tree kernels. Along the tree, starting from the leaves, use the exponential row or column moments of each kernel, and sum old paths by the absolute coefficient sums at fixed anchor. The additional positions of the reference projection are at a block distance from the row center with a fixed upper bound. If a connection falls on some leg of an old label, then in the translation-invariant bulk table the anchor is uniquely recovered from the position of that leg and the relative displacements. Each count of residue classes within a block costs only $C_L$. Hence the $W$ norm and the affine coefficients of each graph are bounded by $C_L$ times the product of the norms of the old slots, and a positive exponential in the total path length is retained as well. When a kernel is tagged, $C_LE$ is retained. When an old slot is tagged, it is replaced by its difference norm. The analytic derivatives in the finite-order expansion use only fixed orders, and these bounds do not depend on $M,p$ or the volume.

**Same-slot response.** This occurs at a single vertex of an old label, with no pairing and with the first differential taken on every leg. Several vertices increase the total order, pairings lower the degree, and coordinate nonlinearities raise the order. Take $O=[o]$ as the coarse anchor. A leg with fine displacement $r$ becomes $D_r=P_h(o+r,\cdot)-P_h(o,\cdot)$, with a further factor $T$ for real legs. Let $m=|r|_1$, and let $\|\cdot\|_O$ be the absolute row sum with weight $e^{2\sigma |Y-O|_1}$ (decreasing $\sigma$ further if necessary). By the path summation of Appendix D §6.2,
$$
 \|D_r\|_O\le C(m/L)e^{2\sigma m/L},\qquad
 \|D_r-r_i\nabla_iP_h(o,\cdot)\|_O
       \le C(m/L)^2e^{2\sigma m/L}.                                      \tag{A22}
$$
By $W(1+v)\le C_\sigma e^{2\sigma v}$ and $|T|\le1$, an old coefficient $a$ with $n\ge3$ has output cost per fine anchor at most
$$
 C_\sigma |a|L^{-n}(1+u)^n e^{2\sigma u/L}
 \le C'_\sigma L^{-n}|a|W(u).
$$
The last constant can be taken as a fixed multiple of $\sup_{u\ge1}(1+u)^{4}e^{-\sigma u/2}$, uniformly for $3\le n\le6,\ L\ge4$. Each coarse anchor has exactly $L^2$ fine anchor residue classes, which gives $C_{\rm can}L^{2-n}$.

For a quadratic packet first take the complete orbit under the two coordinate reflections. The two legs belong to the same field, and the $T$ factors of the real legs are the same. The orbit average of $r_i s_j$ is $\delta_{ij}r_i s_i$ (with $i$ fixed on the right-hand side here). After subtracting $\sum_i r_is_i(|y(e_i)|^2+|y(-e_i)|^2)/2$ and replacing both legs by the affine part in (A22), the resulting kernel tensor vanishes exactly at each fine anchor. This cancellation is completed before absolute values of the kernels are taken. For the rest use $(D_r-A_r)D_s+A_r(D_s-A_s)$, $A_r=r_i\nabla_iP_h(o,\cdot)$. Including the short correction, the output cost is at most
$$
 C_\sigma |a| L^{-3}(1+u)^4 e^{2\sigma u/L}\le C'_\sigma L^{-3}|a| W(u).
$$
The cost of correcting the output again gives a factor of at most $1+W(3)/4$, because $\sum_i|r_i s_i|\le(u-1)^2/4$. The $L^2$ residue classes are first combined and then averaged by reflection about the block center, which permutes these classes. Hence the quadratic diagonal is at most $C_{\rm can}/L$. The full prediction preserves centered affine fields, with displacements multiplied by $1/L$, so the total affine Hessian of this part vanishes exactly. Each short correction shares the mask of its long term, and any mismatch of masks is recorded separately in the difference in §6.2.

**Formal stiffnesses and prefactors.** For the moment use input units. Let $\mathcal E_h(a)$ be the full-kernel kinetic energy. It already contains the displayed stiffness and is homogeneous of degree one in the four coefficients. Let $\mathcal E_{h,[n]}$ denote its part of field degree $n$. In the common anchor coordinates only even degrees occur, because the tangential part of a spherical chord is linear, its parallel part is the difference of two square roots and is orthogonal to the tangential part, and the real part is quadratic. First extract $\alpha$ from the second-order graphs, and then extract $\kappa/B$ from the part of the fourth-order graphs that is quadratic in the fields. When updating with $d=\alpha+\kappa/B$, we must subtract from the graphs the following terms of the kinetic energy at the next depth,
$$
 D_a\mathcal E_{h+1,[2]}[d]+D_a\mathcal E_{h+1,[4]}[\alpha]
 +\tfrac12D^2_a\mathcal E_{h+1,[2]}[\alpha,\alpha].
 \tag{A23}
$$
The last two terms have normalized order four. The affine Hessian of the second differential vanishes, because the total affine response is $a$ itself. Hence $\kappa$ does not depend backwards on later slots through this term. The affine response of the first differential is exactly $d$. The remaining quadratic kernels are grouped into packets with zero total affine sum. When $B(a)$ is replaced by $B(a+d)$, one must also send $-D B(a)[\alpha]P_3$ to $I_3$ and $-D B(a)[\alpha]P_4$ to $I_4$. All other changes of prefactors are of order higher than four. Finally multiply by $T$ for each real leg, with the real components of the stiffness multiplied by $T^2$. This changes only $\chi$ and the displayed real stiffness, and does not change $\ell_z$ or the spherical $B$.

Hence $I_2$ itself does not enter $\alpha$, $J_2$ itself does not enter $\kappa$, and the terms written back to $I_4$ use only $\alpha,P_4$, which precede it. Within the same order, $P_4$ can enter $I_2$ through pairings, $P_5$ can enter $I_3$, and $P_6,I_4$ can enter slots of lower degree. Thus everything moves only forward along (A21). Let $b_i$ be the absolute norm of the $i$-th class with its prefactor removed, and $u_i$ the corresponding difference. Then
$$
 b_i'\le D_i b_i+F_{i,L}(b_{<i}),\qquad
 u_i'\le D_i u_i+\sum_{k<i} K_{ik,L}u_k+K_{i,L}E,\qquad
 D_i\le C_{\rm can}/L+o_H(1) .                                                   \tag{A24}
$$
$F_{i,L}$ can be taken as a polynomial with nonnegative coefficients, and $K$ is finite once the caps are fixed. By the shape bounds of Appendix D, the summation of the off-diagonal graphs and the homogeneity of (A23),
$$
 |\alpha|+|\kappa|\le C_L,\qquad
 |\Delta\alpha|+|\Delta\kappa|\le C_L\left(\sum_i u_i+E\right).              \tag{A25}
$$
Here $\Delta$ denotes the difference between trajectories. We need only that the current input lies in the admissible range. The update $O_L(1)$ is accommodated by a slightly wider neighborhood, and we do not assume that the next step is already admissible.

### 6.1 The remainder of the finite-order extraction

An ordinary source of normalized order at most four (except an isolated $f_X$) has at most four origins. First take a common graph by the mask identities of Appendix C, choosing the same graph for the different openings and closings of the same multiset of sources. If the total length of the actual kernels, old paths or new paths (old paths divided by $L$) exceeds $c'M'$, use the reserve exponential of §6 or the exponential of the old slots to obtain $C_L e^{-c_L M}$, which can be multiplied by any fixed $g^{-D}$. When the actual four origins are connected through intersections of stencils and all old paths are short, the anchors involved are within a fixed multiple of $M'$ of one another. The complete reads and the paths after resetting therefore fit into one short ball. For old paths or full-kernel lines exceeding the limit, the actual and formal terms pay the long cost separately, each retaining its own actual record. When paying $e^{b_*s'}$ for a long source we have $s'\le C(1+\mathrm{length}/M')$, so only a smaller share of the long cost is spent.

In the extension $r'_E<4t'$ on the short ball, remove the lift and the common constant of the real part, and use small tangent-plane coordinates of the spherical part relative to the common anchor. The sum of the actual distances $C M't'=o(1)$ ensures that the whole ball lies in one chart. For all relevant sites read take the even guard $\max |Z|\le c_Lp$, with the plateau given by Appendix K. Its complement is paid for by one joint tail cost $\le C_L M^D e^{-c_Lp^2}$, and for the finite-order Gaussian polynomials one can also take half of this cost by Cauchy–Schwarz. The costs of the position weights, the polynomials in the number of reads and the single difference are kept. For each analytic vertex with $B^a$, expand in the relative fields and $gZ$ up to degree $4+2a$. The bounds on derivatives of fixed order can be obtained term by term from finite row and column sums, local small charts, normalization denominators bounded away from zero and analytic composition, and are at most $C_L M^D$. If the remainder starts at degree $m$, for its $b\le8$ field derivatives first take $(C_LtM^D)^{\max(0,m-b)}$ and then supply $(C_LtM^D)^b$ from the normalized directions. The exponential chart and the chain terms with higher derivatives only add positive powers. Hence the truncation cost for a single vertex is at most $C_L g^5\mathcal P(M,p)$, with a further factor $\tau$ after tagging. The part not taken when finite products of single exponentials are truncated has total order at least five, and the same estimate holds by §5.2 or by finitely many multiplications. Here the smooth old canonical polynomials are used, and no such high-order Taylor expansion is applied to $f_X$, which has only eight orders.

After the cutoffs have been removed, assign a formal variable to each source. First compute on the same graph the finite-order coefficients of
$$
 \log\mathbf E\prod_i(1+(e^{z_i V_i}-1))=\log\mathbf E e^{\sum z_iV_i}
$$
and delete the disconnected Wick graphs by inversion over partitions. The identity is used only for Gaussian polynomial moments, for which the separated regions of the finite-range reference are strictly independent. The difference between the computational windows and the full kernels is replaced term by term in each kernel, with exponential precision at one place at least. New lines crossing between separated stencils have long tails. In comparing kernel differences, $e^{-c_LM}$ must first be retained at the position of the difference and the tag applied afterwards. It comes from the row sums of the tails, the residuals crossing the window and the inverse difference formula, and smallness of each side separately cannot be used in place of the single difference. The localization of finitely many origins and the common ball weight lose at most another $C_L M^D$. The formal graphs are thus exactly those counted in this section, and all of these original regular remainders can be taken to have
$$
 C_Lg^{4.6},\qquad C_L g^{4.5}\tau                                      \tag{A26}
$$
as their one-sided and difference bounds. Corrections for mismatches of the actual masks touch actual marks, and before they are reattached only the positive-order smallness of the individual uncanceled ordinary terms is needed. If direct tails and phases are involved, proceed as in §7.

The remaining terms of (A23) also satisfy (A26). Specifically, the homogeneity factor for parameter differentials of order $m$ is $O_L(J^{1-m})$. The lowest kinetic terms not retained are of the sizes $J^{-2}t'^2,J^{-1}t'^4,t'^6$, all of normalized order six, and tags on the shapes and slots are controlled by (A25). The terms not retained for the displayed prefactors start from $J^{-1}t'^3,t'^5,J^{-2}t'^2$. Here and below, fixed powers of displacements are absorbed by the path exponentials. The difference between computational and full kernels and the changes of masks are accounted for separately as in the preceding paragraphs.

### 6.2 Cancellation of coefficients on different masks

For each multiset of short sources write the terms for its different openings and closings as $1_{X_i}A_i$, and write the original Taylor polynomials they produce, monomial by monomial, as $1_{Z_\nu}B_\nu$. Let $Y$ contain all the graphs. The actual identity is
$$
 \begin{split}
 \sum_i 1_{X_i}A_i-\sum_\nu 1_{Z_\nu}B_\nu
 &=1_Y\left(\sum_i A_i-\sum_\nu B_\nu\right)\\
 &\quad+\sum_i(1_{X_i}-1_Y)A_i-\sum_\nu(1_{Z_\nu}-1_Y)B_\nu .
 \end{split}
$$
Cancellation of coefficients among the sources is used only for the first term. Each $B_\nu$ has already chosen paths from the output anchor to its displacements, and for quadratic terms $Z_\nu$ now includes the directional corrections on both sides and the whole reflection orbit. Sources with the same $Z_\nu$ and the same monomial are added before entering the coefficient norm. The two terms in the second line are evaluated only on their respective legitimate domains, and each nonzero term has an actual mark. The uncanceled old path costs may be used here, and this line is not sent into $R$.

To carry out the formal rewriting of the stiffnesses concretely, first insert at each anchor the **actual change of the computational kinetic energy**, and at the same time insert its negative. The good-ball part of the difference gives (A23) as above and enters the ordinary coefficient table with a minus sign, with the remainder controlled by (A26). At bad places proceed by the direct tail and the second row as in §7, where the parameter change is only required to be $O_L(1)$. The rewriting of the displayed $B$ is completed inside the mask of each given canonical packet. In this way the $\alpha,\kappa$ that involve global sums are numbers obtained beforehand from absolutely summable bulk coefficients, and when the stiffness ball is reset there is no need to connect all their sources to this ball.

For each quadratic orbit let $d_\nu$ be the directional Hessian of the original polynomial $B_\nu$, with the displayed power kept in the corresponding degree. After subtraction of (A23) we have $\sum_\nu d_\nu=0$ for each anchor and each quadratic slot. Using the same bounded extension $Q$ (§3), we have exactly, in every state of the masks,
$$
 \sum_\nu 1_{Z_\nu} B_\nu=
 \sum_\nu 1_{Z_\nu}(B_\nu-d_\nu\cdot Q)
 -\sum_\nu(1-1_{Z_\nu})d_\nu\cdot Q.
$$
The last term needs only $\sum_\nu |d_\nu|$, which is given by the second moments of the paths. For the constant and linear terms, too, first use the global constant and the bounded insertion, and then reattach the negative terms outside the mask. The complete polynomial of a long source is inserted at its exponential source cost and subtracted at the same time, and the negative term is recorded in the original regular or winding terms according to its actual support. All other sites read are evaluated only on the graphs already declared. In particular the diagonal $C/L$ comes from the **sum of coefficients of the same output canonical packet**. The differing old masks of the various openings and closings do not make it necessary to have a diagonal bound source by source without corrections. All expressions can first be truncated to finite lists. If, with zero total Hessian, a finite truncation still leaves a tail sum, retain this tail sum times the common $Q$ and then let it tend to zero using the path moments. The same applies to a single tag.

### 6.3 Norms before removal of the low orders

Add (A15), (A16), (A20) and the above finite-order remainders. Let $R,R_\Delta$ be the eighth-order regular norm and the seventh-order difference before removal of the low orders, with remaining exponent at least $b_{\rm raw}$. Then
$$
 \begin{aligned}
 R &\le q_1\delta+C_L g^{4.6},\\
 R_\Delta &\le q_1 f+C_L\mathcal P(M,p)\delta E+C_L g^{4.5}\tau .
 \end{aligned}                                                           \tag{A27}
$$

## 7 Final resetting of the computational stiffnesses and displayed powers

From here on fix **output units**, $a_-=D_T(a+\alpha+\kappa/B)$, $D_T=\operatorname{diag}(1,1,T^2,T^2)$. In this section $\Delta$ refers exclusively to the last stiffness increment of a single trajectory, and differences between trajectories are indicated by a subscript $\Delta$ or by the difference of the two sides. We have to show that there is a $C_0$ fixed before $L$ such that the new single-trajectory regular norm $r'$ and the new difference $f'$, not divided by its cap, satisfy
$$
 \begin{split}
 r'&\le(C_0+o_H(1))R,\qquad
 |\Delta|\le C(t')^{-2}R,\\
 f'&\le(C_0+o_H(1))R_\Delta+
            C_L\bar R(E+U_{\rm can}),\qquad
 |\Delta_1-\Delta_2|\le C(t')^{-2}R_\Delta ,
 \end{split}                                                             \tag{A28}
$$
where $\bar R$ is an upper bound for $R$ on the two sides. In this section $r'$ does not denote an edge length.

The global insertions and position estimates of (A7)–(A10) give the two stiffness bounds. The cost of the subtraction inside the graph is $C R$, and for the seventh-order difference it is $C R_\Delta$. Here only the sum of path coefficients per anchor is needed for the linear expression, and one never looks for an edge at which to relocate the original term.

Reassigning $\Delta\cdot Q$ to the stiffnesses means introducing the bracket
$$
 G(a_-,\Delta)=\Delta\cdot Q-
 \{\mathcal E^{\rm num}(a_-+\Delta)-\mathcal E^{\rm num}(a_-)\}.
$$
Following the allocation of Appendix D §6.2, take for each anchor one full computational ball and all symmetric directional rows. By (D13) and (A6), on its good graph the whole $G$ has zero affine part, zero value and zero first order. Its individual long and short paths are not separated. The ball load is a fixed number $\le d_0^*$. Inside this ball use (D14) with $k=1,2$ and $\rho_{h+1}\le L^{-h}$, where the constants for the position moments of the rows up to order 64 were fixed before $L$ was chosen. Combined with the bound on $Q$ in (A8) this gives
$$
 [G(a_-,\Delta)]_8\le C(t')^2|\Delta|,\quad
 [G_1-G_2]_7\le C(t')^2|\Delta_1-\Delta_2|+
 C_L(t')^2|\Delta_2|\left(E+U_{\rm can}/J\right).
 \tag{A29}
$$
For the difference estimate, first fix $a_-$ and the history of the first side and only replace $\Delta_1$ by $\Delta_2$. Then, along the common increment $\Delta_2$ on the two sides, take the difference of the first parameter differentials, using $|a_-^1-a_-^2|/J\le C_L(E+U_{\rm can}/J)$ from (A25). Hence there is no need to absorb $C_L$ in the leading constant. $e^{64d_0^*}$ only multiplies by a fixed number.

Finally replace the displayed $B_-=B(a_-)$ of the canonical terms by $B'=B(a_-+\Delta)$, adding back
$$
 (B_--B')\sum_{n=3}^6 P'_n+
 (B_-^{-1}-(B')^{-1})J'_2 .
$$
$P'_n,J'_2$ are the polynomials of §6 with prefactors removed, and packet by packet they still retain their own masks. They themselves have no low-order affine part, so after they are added back no further stiffness extraction is needed. The values and normalized derivatives of each leg are at most $C t'(1+u)^D$. The short corrections of the quadratic terms remain attached to the original packets, and their coefficients gain at most the product of the original displacements. They are paid for jointly by the coefficient norm of the uncorrected long terms, the path exponential of the packet and the new load $O(1+u/M')$. The one-sided cost is
$$
 C_L|\Delta|\big((t')^3+J^{-2}(t')^2\big)
       \le C_L(t'+J^{-2})R .
$$
The difference bound is similarly $C_L(t'+J^{-2})[R_\Delta+\bar R(E+U_{\rm can})]$, which follows from (A24) and first-order parameter differentiation of the displayed powers. The already fixed caps are allowed here because $t'+J^{-2}=o_H(1)$.

Insert the constant, the linear expression and the direction labels of the above identities globally. For the real differences use an odd clipping that is the identity within $4t'$ and globally $\le Ct'$, and do the same for the spherical projections. Composite orbits and different paths use the same clipping function. Enlargements and contractions of masks are undone one after another by the mask identities of Appendix C, and every term outside the domain touches a mark and is attached to a forced group. After summation over all anchor translations the clipped linear expression contains only imaginary time differences. When the actual phase is restored, the unimodular ratio is assigned to the unique owner of the edge. The difference of the new phase coefficients is at most
$$
 C_L(U_{\rm can}+E)+(C/t') R_\Delta.
$$
The first term comes from the one-leg graphs of normalized orders $1,3$, with coefficients $O_L(1),O_L(g^2)$, respectively, tagged as in §6. The second term comes from the path length bound of §3.2. The old $LT\theta$ is never differentiated. The stiffness increment of the actual direct tail is $\le C_L t'r'_e$ for each marked edge and is absorbed from $c_LBt'r'_e$. The finitely many additional factors $r'_e$ in the difference are absorbed by $\sup_{x\ge0}x^a e^{-c_LBt'x}\le C_{L,a}(Bt')^{-a}$. If the second row is active, then because $r'_f\le t'e^{d(e,f)/R_*}$ and by the exponential moments of the kernels its value and shape derivatives of fixed order are $\le Ct'$. If it is inactive, take it to be zero. The seed cost retained by nonempty groups suffices to pay for these corrections. Hence these steps outside the masks produce no new purely regular direct terms.

The constants are combined as follows. Let $c_1$ bound (A8) and the fixed number of copies of missing bulk terms, $c_2$ the two leading terms of (A29), and $c_3$ the quotient $(t')^2|\Delta|/R$ and the corresponding quotient for the difference, using the zero bound directly when the denominator is zero. By the reserve in §1, it suffices to take $C_0=c_1+e^{64d_0^*}c_2c_3$ plus a fixed margin. The first three constants use, respectively, only the fixed geometry, (D17) and the compact range, and unit slopes with a fixed number of tests. Terms with slot caps are multiplied only by $t'+J^{-2}$ or by shape differences. Ordinary corrections outside the graph are attached to actual marks by (A10). For the cost of the displayed powers outside the graph one can also use $e^{bC(1+u/M')}(1+u)^D\le C_{D,\sigma}W_\sigma(u)$, for which it is enough that $M'$ is sufficiently large. Thus the inside and the outside of the graph do not borrow support costs from each other.

## 8 First the block length, then the positive weights

First fix the support exponents, the compact range of the trajectories, the operations and $K$ as in §1, and choose a common path exponent $\sigma$ that is also smaller than the exponents required for the full kernels of the initial level. By (A24), (A16) and (A28) choose a sufficiently large power of two $L$ such that
$$
 C_{\rm can}/L\le1/16,\qquad C_0 C_{\rm iso}/L\le1/16 .
$$
It must also satisfy (A2) and all fixed lower bounds required for the history rate, the plateaus and the core. If the ordinary trajectory requires a larger $L$, all requirements can be met simultaneously. The computational windows may make $c_L$ very small, and at this point $H$ has not yet been chosen.

Let $I_{i,L}$ be the upper bounds for the initial full-kernel coefficients of Appendix E (E.14)–(E.15) for the same range and $\sigma$, and take
$$
 M_i^{\rm cap}=2\big(1+I_{i,L}+F_{i,L}(M_{<i}^{\rm cap})\big),\quad i=1,\ldots,8 .
$$
These are chosen in the order of (A21). The initial level has no old slots, and $I_{i,L}$ does not contain the caps still to be chosen. (A24) leaves a margin within the single-trajectory caps at every step. After fixing $K_{ik,L}$ take $\nu_1=1$ and
$$
 \nu_i=\min\!\left(1,\ \min_{k<i}\frac{\nu_k}{128(1+K_{ik,L})}\right).
$$
Then the total expense of any old column in all later slots is $\le7\nu_k/128$. With
$$
 A_f=f/(\sqrt J\delta),\quad A_k=k/(\sqrt J\omega),\quad
 U_0=\sum_i u_i+A_f+A_k,\qquad U=\sum_i\nu_i u_i+A_f+A_k ,
$$
we have, by $1/16+7/128=15/128<1/8$ and taking $H$ large enough to absorb the remaining same-slot differences, $U_0\le C_L U$ and $\sum\nu_i u'_i\le \frac18\sum\nu_i u_i+C_LE$.

For a single trajectory (A27), (A28) and $g^{4.6}/\delta\le C J^{-.25}$ give $r'\le\delta'$, $\delta'=(J')^{-2.05}$, $|\Delta|\le C_LJ^{-1.05}$. For the covering, $e^{-p^{3/10}}\le\omega'$. For the difference, $\tau\le\sqrt J U_0+E$ and $\sqrt J\delta/(\sqrt{J'}\delta')=(J'/J)^{1.55}\le1$, so
$$
 \begin{aligned}
 R_\Delta/(\sqrt{J'}\delta')&\le q_1 A_f+
 C_L J^{-.2}U_0+C_L\mathcal P(M,p)J^{-1/2}E,\\
 (t')^{-2}R_\Delta&\le C_L J^{-.55}A_f+
 C_L J^{-.75}U_0+C_L\mathcal P(M,p)J^{-1.05}E .
 \end{aligned}
$$
Since $\bar R\le\delta$, the term $C_L\bar R(E+U_{\rm can})$ of (A28) carries only $C_LJ^{-1/2}$ after division by the new weight. For nonempty output a single tag gives $e^{-p^{3/10}}\tau$ by the joint estimates of Appendices K and C and by §§4 and 7 (losses of fixed negative powers and logarithms can first be absorbed in the seed cost). After division by $\sqrt{J'}\omega'$ this is an arbitrary fixed inverse power times $U_0+E$. Hence
$$
 A_f'+A_k'\le \tfrac1{16}A_f+o_H(1) U_0+C_L E .
$$
With the finitely many difference weights already chosen, increase $H$ so that the total contribution of these and the other vanishing terms is $\le U/4$. This gives $U'\le U/2+C_L E$. At the same time
$$
 \lambda'=D_T\{\lambda+\alpha_1-\alpha_2+\kappa_1/B_1-\kappa_2/B_2\}
             +\Delta_1-\Delta_2.
$$
Using (A25), $|B_1^{-1}-B_2^{-1}|\le C|\lambda|/J^2$, $|1-T^2|=\gamma/J$ and (A28) we obtain $|\lambda'-\lambda|\le C_L(U+E)$. Weakening $J^{-1}$ to $J^{-1/2}$, we can take $q=1/2,\ c=1/2$ in (II) of the main text. For $h=0$ the single-trajectory bounds already suffice because $E\ge1$, and it is not required that the two different families of initial rows be connected by a parameter path.

Finally we explain the vanishing terms and the order of choices. Take $D$ to be a power covering all fixed windows, transports, finite orders and load localizations, and $P_0>2D+20$ or larger, so that uniformly $M^D/p^2\to0$, $M^D(1+\log J)=o(p^2)$ and $p^2/M^D\gg p^{3/10}+\log J$. For fixed $L$, $e^{-c_LM}$ dominates every fixed power of $J$, and $J^{-a}\mathcal P(M,p)\to0$ holds for $a>0$. Hence (A14), the small quantities for trees, the computational tails and the normalization remainders can be made small uniformly for all $J\ge H+\gamma$. The radius of the shooting ball at the initial level can be fixed before $H$, because the above shape constants and initial caps come from a fixed compact range and the output uses only a slightly wider neighborhood. $H$ is chosen last and must satisfy all fixed lower bounds as well. No further choice depending on the number of levels $N$ is made.
