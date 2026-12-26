# Appendix B. Local lifts on finite rectangles, full-kernel extraction and the four stiffnesses

[Back to the main text](main.md) · [A. Canonical slots and contraction](appendix-A.md) · [C. Integration and regrouping](appendix-C.md) · [D. Free kernels](appendix-D.md) · [E. Spherical heat strips](appendix-E.md)

**Consistency proposition for finite rectangles.** Assume the kernel moment bounds of Appendix D, the local integral bounds of Appendices K and E, and the regrouping and local norm estimates of Appendices C and A. Then for every admissible geometry and both time seams, after each local transformation the volume scalar, the phase coefficient and the four stiffnesses can be taken to be the same set of numbers. This set is determined by the anchorwise lists on the covering lattice. Short records are paired term by term with the actual terms on the finite torus, and the other records satisfy the same regular and covering estimates. The additional coefficient error from replacing the finite-range reference covariance by the full kernel is smaller than any fixed inverse power. Each of the two models to be compared takes its own set of numbers, and the estimate for a single difference still holds. Throughout we use only finite-dimensional coefficients and absolutely summable lists, and there is no need to construct an infinite-volume interaction measure.

Below we call $\mathbb Z^2$ the covering lattice, and the anchorwise coefficients on it bulk coefficients. Sections B.1–B.3 first prove termwise equality and uniform counting for the local operations before low-order terms are extracted. Section B.4 treats the common coefficients with long sources, §B.5 verifies the cost of substituting the full kernels, and §B.6 completes the induction over levels. In this appendix the window parameter $m$ and the multiplicity $m_b$ in (6) are distinct. The block average $Q$, the direction labels $Q(o)$ and the precision rows in matrix formulas are used as defined in each formula. The periods in the geometry, the supports $P_X$ and the canonical polynomials $P_i$ are distinguished by the object concerned. The intermediate support exponent $b_{\max}$ is the $b_*$ of Appendix A.

## B.1 Units and conventions for records

In §§B.1–B.4, write $m$ for the window parameter of **the level of the labels being generated**, and $n$ for the shorter lattice period of the finite rectangle at that level. Lengths and widths are counted in lattice units, and lattice distance is the $\ell^1$ distance. For blocking,
$$
 (m,n)=(M_{j-1},n_{\min,j}/L),\qquad M=M_j,\quad M/m\le2.
$$
For the heat strips and the reference at the initial level take $(m,n)=(M_N,n_{\min,N})$, with no projection. The input real coordinate has period $P=\pi R_j$, which is different from $n$. We have $\Lambda=\mathbb Z^2/\Gamma$, $\Gamma=n_1\mathbb Ze_1+n_2\mathbb Ze_2$, $n=\min n_i$. For a fixed coarse anchor there are $L^2$ fine residue classes. The partition into whole blocks is compatible with $\Gamma$, and the period group of the fine lattice is $L\Gamma$.

**Labeling.** The working object is an anchored local formula together with all the data that generate it. For each subobject we retain the original reads, the original conflicts, all masks, lists, reverse lookups, default and negative answers, central and reverse transposed windows, the boundary-crossing rows and paths of the windows touched, transports, the positions of zero coefficients of the stencils, and the residue classes within blocks. We mark the original incompatibility edges separately from the intersection edges added later. After each merger we first check the original tests and then form the new intersection groups. Lists and original conflicts are never judged again by the graph added later. The groups of the initial selection use intersection of the $50M$ footprints, and the $20M$ neighborhood of each site read by an ordinary letter and the short composite windows are also counted. All local conditions for direct rows, second rows, energy masks and holes follow the definitions in Appendix K §§1–2, 6 and 8 and Appendix C §§C.1 and C.3–4. The tree on a whole block is averaged locally over the equally weighted reflected images, independently for each block, and reading the tree means reading the whole block. If one block is read in several places within the same selection, only one variable is used. All reads and decisions lie within the label, and we **do not ask whether a global covering that could complete it exists outside**. Intersections of the subsequent original components and enlarged components are always judged by the projected supports on the output lattice, see Appendix C §C.1. When two fine sites that are read coincide only after projection, we keep their respective residue classes within the block. In the lift they are joined through the common block anchor, and the two sites are not identified as the same fine site.

We use ordered occurrences with the corresponding factorials, or else divide the original weight equally among all enumerations of the unordered object. The choice of origin is given by a designated occurrence in the enumeration, and averaging over occurrences is allowed. A single old regular source and a single old canonical source always keep the projected old anchor. For a multiset shared by the different open and closed choices of one connected term, temporary indices may be given to the occurrences, with the root fixed as index one, and after summation we divide by the factorials of the repetitions. Complete reflection and conjugation orbits are divided equally by group elements, keeping the multiplicity of fixed points. Orbit operations are carried out in relative coordinates, including the permutation of residue classes within blocks under reflection. There is no need to choose the root by an absolute lexicographic order on the torus, nor do we divide by the length of a translation orbit. Integers and continuous variables are local integration or summation variables. Discrete index data such as positions, paths, the order of occurrences, the type of operation and the original lists are kept unchanged. Spanning trees or first contact points are chosen only when proving tree bounds, and these choices do not themselves duplicate weights.

**Lengths.** A record is given by squares of size of order $m$ and paths joining their centers. The load $s\ge1$ is an integer, subject to the constraints
$$
 \#\text{sites read}\le Dm^2s,\qquad
 \text{length of the center walk}\le Dms .
 \tag{1}
$$
Every position that is read or tested lies in the $Dm$ neighborhood of the walk. The length from the root along the walk to any point and then to any nearby test position is $\le D_1ms$. When joining two records, one may go from the intersection point to the center of each record and then follow the original walk. Traversing a spanning tree once, the additional length of all connections is $O(m)$ times the number of intersection tree edges. For high-order trees all loads are added only once and are not amplified repeatedly level by level. The walks of designated long transports, canonical paths or closed chains themselves are also recorded. For shortcuts and block filling, what must be bounded is the connection length of the record, without recounting each reused lattice edge. The finite torus keeps the provenance before folding. If the connected union graph is ambiguous, one may unfold the individual local graphs along a tree and also record the nontree contacts and the identifications of the same actual site read and of lifts. For long graphs we do not insist on the existence of a single lift that preserves all identifications.

The walk of an old $s$ is first rescaled continuously, then sampled at arc length $m/4$ and rounded to the coarse lattice. Including short paths and block filling, it needs load $\le D_*(1+s/L)$ in total. One can choose an integer budget $\widehat s$ such that
$$
 4s/L\le \widehat s\le D_*(1+s/L).
 \tag{2}
$$
Every actual descendant containing this source in one blocking step retains this lower bound, except for common coefficients whose extraction has been completed exactly and which have been restored to the canonical mask. At each grouping or finite number of thickenings, the budget is fixed first by the loads of the constituents and the type of operation. We prefer to keep fictitious load and do not exploit savings from folding. The costs of anchor reflections, shortcuts, the necessary direction labels and the final masks are included in advance. A common upper bound may be taken for one orbit and for a group of short terms from the same source that must cancel. For long paths of the full kernels we keep the budget $O(1+\mathcal L/m)$ of their actual path length, where $\mathcal L$ is the number of lattice units at that level. The short correction of an old quadratic packet carries the complete read graph used by the old packet. The geometric constants depend only on these fixed operations and on the scale ratios. Fix $c_{\rm w}$ sufficiently small and then take $C_{\rm adm}$ sufficiently large, so that in
$$
 10D_1c_{\rm w}<1,\qquad n\ge C_{\rm adm}m,\qquad
 w=c_{\rm w} n/m
 \tag{3}
$$
the quantity $w$ exceeds all fixed short-ball budgets. We may first enlarge $D_1$ to cover rounding between levels, intersection tests and all the short walks of the next section. The threshold test uses **the common budget of the final enlarged graph**: $s<w$ is short, and equality counts as long. Long in this sense must be distinguished from long in the sense $\mathcal L>c_Lm$ used when estimating kernel tails.

One can fix a single standard for (1). Count in units of balls of radius $m$ and connecting segments of length $\le m$, and count the center walk separately by $\lceil\mathrm{length}/m\rceil$. The sum is a lower bound for the budget. A ball of a large fixed multiple is covered by a fixed number of such balls. Each atomic projection reindexes these units by the sampling of §B.1, and the number required is at most $C(1+s/L)$, where $C$ is obtained from the radii and step lengths of the same set of old units. Each intersecting pair of constituents in a connected union graph can be joined by two paths of length $O(m)$ from their respective centers to an intersection point. Walk along an intersection tree, and insert the visit to each subtree when the walk of the constituent meets the corresponding ball. On closing up, the walk of each constituent is traversed at most twice. Hence the total length is $\le Cm\sum_i s_i$, and we take the total budget to be $\lceil d\sum_i s_i\rceil$, absorbing the constants of unit conversion and rounding into $d,D_*$. The next step again starts from the same units. The original lower bound on the budget is retained, with no discount for path segments that are not used.

The geometric covering box is only a device for accounting. If the whole box is to be used as an actual read graph or conflict support, this must be decided before the intersection grouping in question. In the last formation of intersection components, the actual support of a candidate is the union of the supports already decided in this round. Reindexing the center walk does not add, beyond this union, another disjointness condition that must be tested. If the mask of a regular term must be filled in along a new path, a correction is paid separately by (7). Choosing a tree by the meeting points within the graph only proves that a controlled walk exists. After the supremum has been taken, the possible walks are not enumerated again as several independent candidates. In this way step $h$ acquires no additional constant $D_*^h$.

## B.2 The local correspondence lemma

Fix the same set of bulk parameters, the same dictionary and the same number of levels. Suppose that at the input fine level all labels below the corresponding threshold already correspond to the covering lattice, and that the remaining actual labels carry their original long records. At the initial level this assumption is not needed. Then the local generation, the integration of selections, the background logarithm and each round of regrouping at the current level are, for budget $s<w$, bijective anchor by anchor, and the weights are equal after a local shift of lifts. The newly inserted common numbers and canonical packets are taken from the same covering lattice table. If in some round a long source must be extracted into a short number, this is done by the rule of bounded counterterms in §B.4. All period-specific terms generated by that rule itself carry the full long budget.

**Conclusion for long records.** After the short records cancel, the difference between the finite torus table and the bulk table folded back anchor by anchor contains only records with $s\ge w$. The two columns are kept separately, even if some of their entries could still be paired. If the current step contains an old long source $s_{\rm old}\ge w_f$, every descendant not absorbed into the common coefficients satisfies $s_{\rm new}\ge2w$. Here $w$ is always the threshold of the output level. For either column, if the sum per anchor of its one-sided envelope or single-difference envelope $a_X$ with weight $e^{(b+4)s}$ is at most $A$, then the sum of the long records with weight $e^{bs}$ is at most $Ae^{-4w}$ per anchor and at most $C_Dm^2 A e^{-2w}$ per site hit. For the difference of the two columns the two bounds are added. The proof below establishes the correspondence and the bound for descendants. Equations (9)–(10) of §B.3 prove the counting, and (12) of §B.4 applies the conclusion to the low-order extraction.

**Proof, geometry.** The old threshold at the input is $w_f=c_{\rm w}Ln/M$. By (2),
$$
 s_{\rm old}\ge w_f\ \Longrightarrow\
 s_{\rm new}\ge 4 c_{\rm w} n/M\ge 2w.
 \tag{4}
$$
Hence a short term has no old long constituent. Short old constituents are first lifted by induction. Fix a representative of the root on the finite torus and walk along the declared paths, or use a common site read by two intersecting local graphs to determine the translation of the latter. If the contact occurs only after projection, fix a representative of the common block and recover the individual fine sites read from the registered residue classes. For the actual fine sites to coincide, the residue classes must also agree. The short stencils of one step and the whole blocks lie within the injectivity radius. Each possible site read has a walk from the root of length $\le D_1ms$. If the choice of path, a second common site or an additional nontree edge led to an inconsistency, the difference of two walks would be a nonzero element of $\Gamma$. Its length is at least $n$, whereas the total is less than $n$. The same argument applies to self-intersections, repeated sites read, ties in short distance comparisons and reverse windows. Every local distance decision can equivalently enumerate the relative displacements within its prescribed radius, and a negative decision also includes this ball. Periodic shortcuts that may occur in old long records need not be decided here. The internal relative displacements of a short record are less than $n/2$, and the shortest distances agree with those on the covering lattice. Shortcuts and reflected path choices are all within the uniform budget.

In the reverse direction, fold from the covering lattice anchor by anchor. If originally distinct sites or occurrences acquired an unexpected identification, or if a new original conflict, support contact, mask hit or list repetition were added, the two walks above would give the same contradiction. Existing contacts are kept directly. Different choices of the connecting tree give the same anchored lift, so the reverse map is indeed the inverse. If two sets that were originally separate and in arbitrary positions touch only after folding, one **cannot** infer that a term is long from the distance between those two chosen representatives alone. What is actually treated is the newly generated connected term, and the remaining representatives must be chosen again from its root along the contacts. Within the short budget this gives exactly another legitimate relative position on the covering lattice, which already occurs in the anchorwise table. Unpaired terms arise only when all identifications cannot be realized simultaneously, or when an originally connected lifted term changes its tests after folding. Two arbitrary places that are originally not connected do not take part in the anchorwise cancellation.

**Proof, lifts and weights.** The time seam is placed at block boundaries of every level. Multiplying the seam signs cumulatively from the root along the short lifted graph gives $\epsilon_x$, and the local time seam is $\eta_{xy}=\epsilon_y\epsilon_x$. Since the seam itself is flat and the integer displacement of every loop is zero, this definition is unambiguous. Changing only $q_x\mapsto\epsilon_x q_x$, with the real coordinates and integers unchanged, removes the seam. This operation is to be separated from a change of lift in the quotient space. The latter is
$$
 q_x\mapsto(-1)^{a_x}q_x,\quad z_x\mapsto z_x+P a_x,\quad
 k_{xy}\mapsto k_{xy}+a_x-a_y.
 \tag{5}
$$
Each of the two operations leaves the real differences unchanged and multiplies a transported chord only by the sign at the point of arrival. The loop products that $(-1)^{k_e}$ may have around local odd curvature are not removed. When designated paths are used, the factors are multiplied in the original order. Only in the complete small rectangles used for the normalized coefficients are the integers on the whole patch eliminated by $4t\ll P/4$ and summation over plaquettes.

* A horizontal bridge of a heat strip has its whole path transformed by the change of lift at its starting point. The angular driver transforms as an axial vector, and the real path is only shifted by the lift. The integers aligning the two ends in the vertical direction change sign and shift lift according to Appendix E (E.3). The lift signs in $e^{iU}$ and in the scalar product cancel, and the fixed seam is removed by $\epsilon$. The vertical principal-value split $1,1/2,0$ depends on $|u|$. The stabilizer and tangent coordinates are changed by orthogonal substitutions. The computational polynomial of the bridge covariance is lifted together with the original decisions on row deletion and transposition. After common versions of the paths are taken, the local bridge integrals are unchanged.
* For blocking take $a_x=a'_{[x]}$. The relation $P=TP'$ preserves $z_x-Tz'_{[x]}$. Tree integers, free integers within blocks, fits across edges and minimizing integers transform one to one. Block means, fallbacks, median points and all tied solutions correspond with their original shares. Within a block $\epsilon_x=\epsilon'_{[x]}$. The tree variables, block root translations, real measures and spherical areas are the same. In a curvature-free pair of blocks the phase residual vanishes at every place, and where there is curvature the original local integer difference of Appendix K (K1) is retained. This difference is unchanged under the block lift transformation. The global phase of $LT\theta$ is extracted first, and the total telescoping sum may not be truncated locally.
* Ambient columns and rows are conjugated by their respective sign matrices, and the normal scalars are unchanged. A record contains all boundary-crossing rows of each column window, so the principal precision submatrices, the column inverses, and the compression of the symmetrized reference covariance to the same read set and the mean correspond completely. Repeated coordinates are integrated only once. For ratio letters, determinant chains and their transposes, all colors and intermediate matrix indices are first contracted within the same path, and the inner products at the endpoints and the traces of closed paths are unchanged. What is used for separation is the **finite-range reference marginal**, and the actual Gaussian cross terms are restored by the retained chains. The change of variables at hard reads, the frozen integral and the discrete sums can be treated directly as bijections of variables. We neither copy the same hard site several times nor enlarge a candidate graph because of the nonlocality of the actual inverse matrix.

**Proof, combinatorics and cancellation.** For each original candidate, the actual list, the original local extension by zero, the seeds and the owners are checked only within the original read graph. Since positions and coincidences are fully preserved, the original forbidden pairs, the edges to be checked and the number of occurrences of each list are exactly the same. For outside sites that are not read, no state other than the default is specified. For a term of the background logarithm let the empty label multiplicities be $m_b$. The original conflict graph $G$ has these occurrences as vertices. Its combinatorial coefficient is
$$
 \frac1{\prod_b m_b!}
 \sum_{\substack{F\subset E(G)\\(V(G),F)\ {\text{ connected}}}}(-1)^{|F|}.
 \tag{6}
$$
Different occurrences of the same label conflict with each other. Keeping track of which occurrences are the same and which are different, (6), including all vanishing alternating sums, is unchanged term by term. Given in addition an originally compatible nonempty family $\mathcal A$, the indicator that forbids this term is exactly
$$
 1-\prod_{b:m_b>0}\mathbf1_{\{P_b\cap P_{\mathcal A}=\varnothing\}}
 =\mathbf1_{\{(\cup_{b:m_b>0}P_b)\cap P_{\mathcal A}\ne\varnothing\}} .
$$
It multiplies $e^{-j_{\boldsymbol m}}-1$ **once**, where $j_{\boldsymbol m}$ is the entire term of the background logarithm. We check only whether there is a contact and do not single out an owner, which would increase the multiplicity. All the original labels touched by a selected counterterm are in the same component after the present enlargement. Hence this rule can be decided locally, and owners newly met after thickening do not change the original indicator. Repeated groupings keep the conditions of every generation, and the inverse decomposition is unique. For a new list, the old compatibility, the union of lists, the disjointness of complete supports and the condition that each option is selected only once are also preserved by the same relations between sites read. Equality of the local actual lists also gives the same curvature witnesses on neighboring plaquettes. Hence the restricted one-sided estimate and the single-difference estimate hold separately, and the two are not multiplied.

When the same source must be opened and closed on different masks, fix in advance a common graph $Y$ containing all graphs, orbits and shortcuts used. The three parts of the identity
$$
 \sum_i1_{X_i}A_i-\sum_\nu1_{Z_\nu}B_\nu
 =1_Y\Big(\sum_i A_i-\sum_\nu B_\nu\Big)
  +\sum_i(1_{X_i}-1_Y)A_i-\sum_\nu(1_{Z_\nu}-1_Y)B_\nu
 \tag{7}
$$
likewise correspond term by term. The last two terms are evaluated only on their respective legitimate domains. The Wick cancellation for a short source is carried out inside the parentheses, while the grouping of reflections and the contraction within the same slot for canonical coefficients are carried out on the **complete bulk**. We never split the same canonical coefficients that must cancel into two norms according to the short and long division on the finite torus. Finally the affine subtraction of the actual remainder uses the same budget for the whole orbit, see §B.4. This completes the proof. In finite lists one may use a truncation symmetric in the number of occurrences of the constituents, the load and the total path length, keeping all open and closed choices and reflections of each group. The absolute bounds for taking the limit are given in the next section and in the local estimates of Appendices A and C.

## B.3 Cost and counting of long records

We fix geometric constants uniformly for every intermediate step. If the load of the next round satisfies $s^+\le d\sum s_i$, take the available exponent of the previous round to be $d(b+4)+4$, where $b$ is the exponent required in the next round, and take $64$ at the end. The reserved cost may be increased by a further fixed amount. Denote the largest intermediate exponent by $b_{\max}$, fixed before $L$ is chosen. For the old input only the weight $64$ is available, and we use
$$
 b_{\max}\widehat s-64s\le b_{\max}D_*-48s
 \quad (b_{\max}D_*/L\le16).
 \tag{8}
$$
Hence the reservation is compatible with the old caps. Over the successive rounds of graph merging, the additional reserved cost is needed only a fixed number of times. For an entire connected tree the reservation is made once, according to the total load. The factor $e^{b_{\max}D(1+\mathcal L/m)}$ of the new fourth-order kernel paths is paid by the path exponent of §B.5, and the weight of the old regular terms is not used to pay for it.

Let $a_X$ be a nonnegative one-sided envelope, or an envelope after taking differences at the same index. When taking a difference, mark only once. The old regular terms, the old covering, the old slots and the kernel change use the local estimates containing $f,k,u_i,E$, respectively, and two one-sided long tails may not be substituted for a single difference. Write $s$ for the final budget at this stage. If at each anchor we already have
$\sup_o\sum_{X:o(X)=o}e^{(b+4)s}a_X\le A$, then
$$
 \begin{split}
 \sup_o\sum_{\substack{X:o(X)=o\\s\ge w}}e^{bs}a_X
     &\le e^{-4w}A,\\
 \sup_\xi\sum_{\substack{X:\xi\in P_X\\s\ge w}}e^{bs}a_X
     &\le C\sum_{s\ge w}(1+D_1ms)^2e^{-4s}A
      \le C_D m^2 e^{-2w} A .
 \end{split}
 \tag{9}
$$
The second line enumerates the integer displacement from $\xi$ to the root, and identical roots on the finite torus can only reduce the number of positions. The same holds when folding back a covering lattice list of all translates, where one simply enumerates the original relative displacements one by one. The individual contacts of a long graph are not independent choices of anchor. If a cap on the hit sum is already available, the first line is directly replaced by the hit sum. Using only the final weight $64$ one also has the unweighted tail $e^{-64w}$ times the original cap. The exponential tail holds only per anchor or per site hit, and a sum over the whole volume carries an additional factor of the volume.

To show that (9) covers the **actual newly formed long connected terms**, we can compute directly from the quantitative input for the constituents. Denote the hit sum of each family of constituents by $\eta$, with the exponent $d(b+4)+2$ already fully included, together with one possible normalization marker. If the root of a tree of intersecting supports has load $s_0$, induction on the height of the tree first gives each child root a descendant cost of at most $e^{s_i}$. The number of contact sites within the root is $\le Dm^2s_0$, so unordered subsets, or labels divided by the factorial, give
$$
 \sum_{r\ge0}\frac{(Dm^2s_0\eta)^r}{r!}\le e^{s_0}
 \quad(Dm^2\eta\le1).
$$
Summing from one root that is hit gives the required new hit sum. For (6), group by the minimal spanning tree with respect to a total order of the edges. The edges that can be added to a fixed tree form an arbitrary subset of the edges larger than all edges on the corresponding tree path, and the alternating sum has modulus at most one. The fixed marking polynomials and angular derivatives are paid by the residual exponent of the total load. Compared with the plane, a periodic adjacency each time only requires a search for child roots within the same finite ball of relative displacements, and there is no need to choose positions again for all nontree edges. If an $r$-hop chain of short windows occurs, each hop has at most $C_L M^D$ displacements and the recorded load is $\le D(r+1)$. Combined with the small quantity of the chain across windows, we may use
$$
 C_L M^D\sum_{\substack{r\ge1\\ D(r+1)\ge w}}
 (1+r)^D e^{(b+4)D(r+1)}
 (C_L M^D e^{-c_L M})^r
 \le C_L e^{-c'_L M\max(1,w/D-1)}
 \tag{10}
$$
as an upper bound. Here $c_L$ has already been taken to be the positive number remaining after the joint estimate and the eighth root. The long paths of full row traces in a heat strip can be counted by starting point and interval, with $C(1+r)^D\delta_0^r$, $\delta_0<1$, and load $D(1+r/m)$ in the same computation. The identification of endpoints under winding and internal repetitions do not increase this count. For the remaining ordinary connected trees, $\eta$ is given by the estimates for ordinary terms and joint integrals in Appendix A §5 and Appendix K §4. Covering corrections use the second line of (9), with $w=0$ for the total without a restriction to long records, and are reattached through the unique owner of each actual mark. The factor $m^2$ enters only hit sums of this kind or tree counts with a positive power to spare.

**Isolated old regular terms** are treated by the first line of (9). If the input is already winding, then
$s_{\rm old}\ge c_{\rm w} L C_{\rm adm}/2>L^{1/4}$, so the bound for large labels can be used. An isolated source that is not winding but has $s_{\rm old}\le L^{1/4}$ lies, together with all enlargements, within the fixed short-ball budget and necessarily has a complete counterpart. The rest are summed using the large-label estimate, (8) and exactly $L^2$ input anchors, with coefficient
$$
 L^2e^{b_{\max}D_*}
 \big(C_{\rm sh}L^{-3}+C_{\rm lg}e^{-48L^{1/4}}\big)+o_H(1).
$$
The additional copies needed for folding multiply only by a fixed factor. For isolated terms we never first enumerate $O(m^2)$ anchors that are hit. The condition $s\ge w$ alone does not permit one to claim decay of an arbitrary order $J^{-D}$, since admissibility allows $n/m$ to be a large constant. Equation (8) and the original cap are exactly the cost needed to treat this batch of sources.

## B.4 Cancellation of short terms and bounded reinsertion of long bulk terms

Below we write background terms in the negative logarithm. First, following §B.5, insert at every period the same formal full-kernel table and the formal change of the stiffnesses, and cancel them by the opposite sign. Packets placed in the canonical slots carry only the final canonical mask. Let the original regular list per anchor at this point be $A_X=1_X F_X$, comprising the actual kernel differences, plateau remainders, chains, long formal counterterms, high-order terms and isolated terms. Denote the bulk list by $\mathcal B$ and the actual torus list by $\mathcal A_\Gamma$. All gains of powers and single differences have been obtained before this step or by this point. The bulk table takes only the original list generated on **the covering lattice itself**, for which the above tree sums and the estimate (9) are carried out directly on the covering lattice. The long formal counterterms mentioned here and in §B.5 are identified by the full-kernel path length $\mathcal L>\epsilon_Lm$. If the final load is still less than $w$, they take part in the short pairing of (12) as usual. It is neither necessary nor appropriate to compute bulk low orders of the actual long terms on the finite torus.

First take for each original bulk source the complete group under reflection and conjugation, and compute the low orders on the common enlarged graph $Y_X$ by the rules of Appendix A §§2–3. For the direction label $Q_i$ take the sum, divided by four, of the squares of the anchor tangent projections or of the real differences on the unit edges on the positive and negative sides, extended so as to be the identity within $4t'$ and bounded by $Ct'^2$ outside the domain. For real linear expressions use the odd clipping $\widetilde u$, which is the identity within $4t'$ and bounded by $Ct'$ outside the domain. At the initial level here $t'=t_N$. Put
$$
 L_X=c_X+\sum_y a_{X,y}\sum_{e\in\pi_{oy}}\widetilde u_e
            +d_X\cdot Q(o).
$$
All first-order coefficients and the affine coefficients are computed at the aligned point. Invariance under real translations gives $\sum_y a_{X,y}=0$. The spherical first-order terms and terms with a single tangent leg are eliminated by the stabilizer, and the mixed terms in the two colors are eliminated likewise. Spatial reflection eliminates the mixed axes. Negation of the real variable combined with conjugation makes the constant and the four direction coefficients real and the first-order coefficients purely imaginary. If $r_X$ is the sum of the normalized norms of the original group, then
$$
 |c_X|+t'\sum_y(1+|y-o|)^8|a_{X,y}|+t'^2|d_X|\le C r_X .
 \tag{11}
$$
This is (A5)–(A8) of Appendix A. For $\pi_{oy}$ take the shortcut in the enlarged graph at that place, of length $\le C(1+|y-o|)$. The union of all paths is carried by a fixed multiple of the original load. In the finite geometry we keep the original step-by-step folding of this path, and there is no need to rewrite two paths into one another on a nonflat long cycle.

At each anchor of a finite torus, fold back $L_X$ for the bulk terms along the original paths, keeping the direction and multiplicity of every passage. Direct addition and subtraction give the following **anchorwise identity**, in which $\mathcal B$ always denotes the list translated to the current anchor.
$$
\begin{split}
 \sum_{\mathcal A_\Gamma} A_X
  ={}&\sum_{\mathcal B} L_X
   +\sum_{\mathcal A_\Gamma,\ s<w}(A_X-L_X)\\
   &+\sum_{\mathcal A_\Gamma,\ s\ge w} A_X
   -\sum_{\mathcal B,\ s\ge w}L_X .
\end{split}
\tag{12}
$$
The second term uses the bijection of §B.2, and all abbreviations are read on complete orbits. To handle different original masks, write it by (7) as $1_Y(\sum_i F_i-L_X)$ and $\sum_i(1_{X_i}-1_Y)F_i-(1-1_Y)L_X$. The former has zero constant, zero entire first-order part and zero affine Hessian, and the latter is reattached to the actual lists. The third term keeps the original long records with their masks. Write the fourth term as $-1_Y L_X-(1-1_Y)L_X$. The first part still carries the original long record even though it is a constant or a short direction label, and the second part is reattached to the actual lists. If the third and fourth terms of $(12)$ have a common source, they may also be kept separately. By (4) the descendants of all unpaired terms continue to carry long records.

By (11), $\sup|L_X|\le Cr_X$. On the enlarged good graph after folding, the values along real paths are counted by the original path length. The real first derivative telescopes and reads only the two ends, which holds even if the two ends coincide. The weight of a periodic direction does not exceed the weight of the original displacement, and spherical short direction labels have the same cost in the fixed chart. Hence $[L_X]_{8,Y}\le Cr_X$, and for differences we use the seventh order and the original difference envelope. For the newly added regular terms above use the first line of (9), and for the covering corrections the second line. The total regular cost before resetting is at most a fixed multiple of $R$, and the difference is at most a fixed multiple of $R_\Delta$. The covering corrections may cost $Cm^2R,Cm^2R_\Delta$, and after regrouping the covering cap is paid by actual output seeds. Specifically, following Appendix C §C.7.1, reserve one half of the seed exponent in (C.11), first add $e^{2p^{3/10}|d|}$ according to the list, and when the list is nonempty in the last round restore this to the small factor of (C.13). Equation (A10) counts only hit sums. The list newly added by each correction is empty, and when several corrections share an edge it is still counted only once by its unique owner. Long records do not themselves supply a seed cost. The largest fixed multiple here comes from the finite orbits, the shortcuts, the four directions and the reservation of load, and can be fixed before $L$ is chosen.

Finally let the first term of (12) run over all anchors. The translates on the torus of any directed unit step sweep each edge of the corresponding direction once, and for the negative direction the odd clipping gives a minus sign. Hence
$$
 \sum_o\sum_{\mathcal B(o)}L_X
 =|\Lambda|\bar c+
 \sum_i\bar a_i\sum_{e\parallel i}^{+}\widetilde u_e+
 \bar d\cdot\sum_o Q(o),
$$
where $\bar c,\bar d$ are the bulk sums per anchor and $\bar a_i=\sum_X\sum_y a_{X,y}(y-o)_i$. Here we use **the original integer displacement**, without reducing it to the shortest periodic representative. The spatial first-order term is zero and the temporal first-order term is purely imaginary. Only when the sum over all actual edges is restored do we assign the phase ratio to the unique list owner. The coefficient $\bar d$ is reset through the same full computational stiffness ball and the zero-frequency correction, and differences on bad direct edges appear only at actual owners. When handling the formal quadratic orbits we likewise use $\sum d_\nu=0$ and the same $Q$ at all anchors, so that
$\sum 1_{Z_\nu}B_\nu=\sum 1_{Z_\nu}(B_\nu-d_\nu Q)-\sum(1-1_{Z_\nu})d_\nu Q$.
The minus sign follows from $1_Z=1-(1-1_Z)$ and $\sum d_\nu=0$. Thus the identity holds period by period, and no winding regular term is added directly to unbounded real edges.

## B.5 The second error: replacing window kernels by full kernels

### B.5.1 Distinguishing the two lists

On a geometry already fixed, first take $C_s$ as the finite-range reference and keep the actual density ratio and determinant chains completely. Then decompose the integrated background logarithm. Let $\mathcal R_{\rm exc}$ denote the actual terms containing exceptional sources such as seeds, failures and chains. Let $\mathcal T_s$ be the reference polynomial obtained from the remaining ordinary terms by removing protections on the common graph of (7) and truncating at normalized order four, and let $\mathcal T_\infty$ be the corresponding formal table of the full kernels. Isolated old regular terms do not enter $\mathcal T_s$. The algebraic order of the operations is
$$
 \mathcal R_{\rm exc}+\mathcal R_{\rm ordinary}
 =\mathcal R_{\rm exc}
  +(\mathcal R_{\rm ordinary}-\mathcal T_s)
  +(\mathcal T_s-\mathcal T_\infty)+\mathcal T_\infty .
 \tag{13}
$$
Terms with different masks are corrected by (7). The chains in $\mathcal R_{\rm exc}$ are costed by the joint integral over selected chains and (10). There are no selected chains in $\mathcal T_s-\mathcal T_\infty$, and here the coefficient differences are estimated separately from the hole-free kernels. There is no need to pick out some pairings from selected chains to cancel this difference. We add the separate upper bounds on the absolute values of the two parts, and the fixed constants are added accordingly.

Write $E=L^{-h}+|\lambda_j|/J$,
$\tau=\sum u_i+f/\delta+k/\omega+E$, $\delta=J^{-2.05}$ and $\omega=e^{-p^{1/4}}$. Here $u_i$ are the slot differences after removal of the displayed powers, $f,k$ are the differences of the old regular terms and the old covering before division by their caps, $J=H_j$, and $h=N-j$ is the number of steps already taken. Below, for positive history, a dot, or a dot placed on a kernel, denotes differentiation along the common shape and history path between the two endpoints. The scale of the differences is taken from the $L^{-h}$ of Appendix D (D3) and §2 and the shape difference $|\lambda_j|/J$. All transformations fix the geometry and the integer lifts, and for the actual old weights only the differences between the two ends are needed. At $h=0$ the rectangular heat strip and the bare reference may be estimated separately at each end, and $E\ge1$. The constants $C_L,c_L>0$ are fixed after $L$ is chosen and may change from formula to formula. Except for the complete formal table, this section does not require the kernel exponents to be independent of $L$.

### B.5.2 Kernel differences on empty stencils

The hole-free operators are taken only for normalized coefficients sufficiently far from seeds. First flatten the lifts within a common small rectangle. All relevant rows in the empty stencil and in the inverse windows are then strictly the same as the hole-free computational rows of the covering lattice at the same positions. The principal precision submatrices keep the rows crossing the windows. Matrix entries omitted in the computational stencil are filled with zeros position by position. Below, $\mathcal A_s=D_s^*D_s,\ \mathcal A_\infty=D_\infty^*D_\infty$ denote the computational precision and the complete precision on the covering lattice. We have $D=(X,-Q)^{\mathsf t}$. The real color is multiplied by $\sqrt\chi$ at the same time, and the normal auxiliary variable uses separately the unsigned spherical precision. The subscript $s$ on a kernel denotes the computational truncation.

Take the absolute exponential row and column moment norm $|K|_a$ to be the larger of $\sup_x\sum_y e^{a|x-y|}\|K_{xy}\|$ and the corresponding supremum of column sums. Positions at different levels are uniformly converted to centers of fine cells, and offsets within whole blocks cost only $C_L$. By the triangle inequality this norm is multiplicative. By the exponential row and column sums of Appendix D §§6.1 and 6.3 and their bounds with differences, for sufficiently small $a=a_L>0$ and for $X,X',\mathcal M,\mathcal N$ and their finite products (including $\mathcal A$) we have
$$
 |K_s|_{2a}+|K_\infty|_{2a}\le C_L,\qquad
 |K_s-K_\infty|_{2a}\le C_L e^{-c_LM}.
 \tag{14}
$$
The corresponding estimates for dotted derivatives each gain a further factor $E$. For fixed $L$, the truncation radius $\lfloor M/(K L^2)\rfloor$, the output back-projection radius, $\rho=\lfloor M/K\rfloor$ and the bandwidth degree of the rectangular first step are all at least $c_L M$. The zero-frequency correction is also a tail sum. None of the truncation positions varies along the path. Differentiating
$K_sH_s-K_\infty H_\infty=(K_s-K_\infty)H_s+K_\infty(H_s-H_\infty)$
gives the assertion for products, and the same holds for transposes.

Denote the resolvent parameter by $v\ge0$ and set $G_i(v)=(\mathcal A_i+vI)^{-1}$, $i=s,\infty$. Following Appendix D §6.3, take the central column of the inverse of the principal submatrix on each window of radius $\rho$ and extend it by zero outside the window, obtaining $\Pi_v$. Let $E_v=(\mathcal A_s+vI)\Pi_v-I$. Using (D18) and its derivative bound directly, after decreasing $a$ we have
$$
 |\Pi_v-G_\infty(v)|_a+
 E^{-1}|\partial(\Pi_v-G_\infty(v))|_a
 \le C_L e^{-c_LM}(1+v)^{-2}.
 \tag{15}
$$
When $E=0$ this is read as saying that the derivative is zero. The inverses actually used are $\Pi_0^*$ and $C_s=(\Pi_0+\Pi_0^*)/2$. Equation (15) holds for both, and $G_\infty(0)$ is self-adjoint. First compute the inverse on each window, then form $C_s$ from the forward and reverse windows, and finally take the compression to the coordinates read. The inverse of the compressed marginal taken in order to compute the score does not enter these kernel rows.

For determinants use $\log \mathcal A=\int_0^\infty((1+v)^{-1}I-(\mathcal A+vI)^{-1})\,dv$. For the actual array with holes use
$(\mathcal A+vI)^{-1}=\Pi_v(I+E_v)^{-1}$.
The residual chains with $\ell\ge1$ contain $\Pi_v$ and at least one $E_v$, hence are integrable. The trace chains of $\log(I+K_1)$ are treated separately by Appendix K §4 and Appendix C §C.2.1. The difference between the distant diagonal windows and the bulk diagonal of the full kernel is computed separately as
$\int_0^\infty(G_\infty(v)-\Pi_v)_{xx}\,dv$.
By (15) each such term costs $C_L e^{-c_LM}$, and a single difference carries a further factor $E$. The window prefixes near holes or with missing rows, together with the bulk constants to be subtracted, are assigned as a whole to the core. One may not invoke (15) to claim that the difference near a hole is small. This also applies to the determinant of the auxiliary normal variable, which has the opposite sign.

### B.5.3 Comparing polynomials after keeping the cancellations

Fix at most four ordinary sources without seeds, where old canonical terms carry the length of their original packets. If the sum of the old path lengths divided by $L$ exceeds $c_Lm$, the actual term already has the old path exponent and is treated as a long term by §B.5.4. For the remaining intersecting sources, all stencils are placed in the same full output ball $Y$ of radius $Cm$, and all open and closed choices use this ball together. The $4t'$ extension is flat on this ball, and the relative fields are $O_L(mt')=o(1)$. On the sphere use tangent coordinates at the common anchor, and subtract the same constant from the real variables. Below we compare only formal coefficients and their row sums position by position, and we do not feed outside real values into the complete infinite rows.

Within the actual computational stencil, denote the fluctuation by $gZ$. With the row reference $\mathcal R_i$ write
$$
 R_i^0(V)=\left[\binom{X\mathcal J V}{0}
                    -\mathcal M X'V\right]_i,\qquad
 F_i=\mathcal R_i R_i^0,\quad
 \mu_s=-\Pi_0^*D_s^* F_s,\quad
 \mu_\infty=-G_\infty(0)D_\infty^* F_\infty .
$$
For the real color, weight simultaneously by $\sqrt\chi$ and take $\mathcal R_i$ to be the identity. For the spherical reference take the tangent projection at a fixed nearest block, averaging over all choices in case of ties. There are no frozen columns. Both $X\mathcal J$ and $X'$ take differences first, so they contain no arbitrary real root. At any fixed order, the Taylor coefficients of $R^0,F,\mu$ and of the stationary row $D\mu+F$ are finite products of the kernels of (14) and (15) and bounded local tensors. For the spherical $\sqrt{1-|y|^2}$, the exponential map and the normalized mean, simply take the derivatives at the origin. A coefficient difference necessarily contains at least one small difference, and the derivative still carries $Ee^{-c_LM}$. For window inverses or small residuals we use only the combined matrix entries above, and we do not split the inside of a matrix entry into absolute values at each intermediate position.

We first treat the terms of normalized order zero and below.

1. Consider the entire difference of the local physical half square plus the auxiliary half square minus the affine half square. In the first linearization in the local angles, real displacements, normal variables and relative fields, the tangential plus real parts of the former are exactly equal to the corresponding affine parts, and the first-order normal terms are orthogonal to the tangential ones. Since $Q\mathcal J=I$, the differential of the normalized mean in the common tangent plane is $Q$, and the first-order variation of the tangent projection multiplies only the zero constant. Hence orders zero through two vanish strictly, and after multiplication by $B$ the normalized order is at least one. This holds for both the computational and the complete kernels. The Jacobian, after its constant is removed, is at least quadratic.
2. The complete linear coefficient of the stationary row is given by $F_\infty^{[1]}=-D_\infty(\mathcal P-\mathcal J)y$, so $(D_\infty\mu_\infty+F_\infty)^{[1]}=0$. By (14)–(15) the computational linear coefficient is only $C_Le^{-c_LM}$, with a further factor $E$ when dotted. Treat the square and cross terms containing this linear row as small residuals. The remaining stationary squares start at field degree four.
3. For the last two rows of Appendix K (K4), split $Y$ into the ambient linear mean $V-Qq$ and the change due to normalization. The difference starts at second degree. For the full kernels $\mathcal M^*(X,Y_{\rm lin})-X'V=0$, $\mathcal N X'V=0$ and $I-\mathcal M^*\mathcal M-\mathcal N^*\mathcal N=0$. The computational residual differences are first combined over entire output rows or matrix entries. By (14) and these identities they are $C_Le^{-c_LM}$, and the derivative has a further factor $E$. When everything is good $\zeta=X'V$, and its product with the change due to normalization has degree at least three. The output bracket for direct edges cancels strictly in the good graph.

The small residuals above are registered by the original rows of the finite stencils, with an allowed cost $C_Lg^{-D}\operatorname{poly}(M,p)e^{-c_LM}$ each. Within the same mutually exclusive increment we can use
$e^{A+D}-1=(e^A-1)+e^A(e^D-1)$,
with the original protections and original hard reads unchanged. For unbounded normal variables we still use the common Gaussian quadratic form. For values outside the graph we use only the costs of the original protection, failures or actual marks, and we do not compute outside the graph the full-kernel expressions that have been moved away.

For the ordinary positive-order part, remove the protection using an even guard at $c_Lp$. By the prediction plateau and the joint Gaussian tail of Appendix K §§4 and 6–8, the complement for a single ball can be paid by $C_L \operatorname{poly}(M,p)g^{-D}e^{-c_Lp^2}$. The scores obtained by differentiating the same finite marginal add only fixed powers. Parameter derivatives are taken along a common path in fixed lifts and carry $E$. A single vertex with explicit $B^a$ is expanded to total degree $4+2a$ in the fields and $gZ$. The Taylor remainder starts at $5+2a$. Inside the guard each input quantity of one degree gives $C_Lt M^D$. If a normalized differentiation removes one such quantity, a factor $C_L t M^D$ is supplied in its place, and the same holds up to eight times. Hence the remainder is $\le C_Lg^5\operatorname{poly}(M,p)$. Here $t=t_j=O_L(gp)$. Only analytic local quantities or old canonical polynomials are used, and no high-order Taylor expansion is made of the old regular terms with eight derivatives.

For the same multiset use (7) and take, within the same graph, the formal coefficients of finite order of $\log\mathbf E\exp(\sum z_iV_i)$, with the factorials of the power series for repeated origins. If a Wick graph has $k$ connected components, its multiplier in the cumulant is
$\sum_{\pi\in\operatorname{Part}([k])}(-1)^{|\pi|-1}(|\pi|-1)!$,
which by $\log(1+(e^z-1))=z$ vanishes for $k>1$. Sources separated by the computational windows give zero directly, because the cross entries of the compressed reference are zero. Cases where the original contact graph is connected but the Wick graph is disconnected also cancel in this sum. Only the connected Wick terms of the finite-range reference remain. The connected terms of the full kernels are generated by the same rules. The mask differences are in the last two terms of (7), and their absolute values use the respective positive-order small quantities and the budget of actual marks.

### B.5.4 Line-by-line replacement, long sources and folding

Fix a formal term rooted at an ordered origin. Register one covariance line for the two positions joined by a fluctuation pairing. Register one line for the two ends of each kernel in the mean, the input and output energy rows, the reference projection, the spatial transport and the completion. Internal matrix entries are combined as in §B.5.3. Let
$$
 \mathcal L=1+\sum_{\rm old\ packages} u/L+
            \sum_{\rm lines}(1+d_\ell).
$$
Here $d_\ell$ is the length of the line. The fine lattice is converted by $1/L$, and coarse distance is used when the endpoints are on the coarse lattice. The choice of reference adds only a fixed number of blocks. This definition counts with **multiplicity**, and an old quadratic correction carries its original packet. The local lines of each vertex and the supports of the old packets are connected, and different vertices are connected by Wick lines. Hence all origins, internal positions, endpoints and newly designated short paths lie within range $C\mathcal L$. There are at most four vertices and at most $4+8=12$ fields and fluctuations, and the number of kernel compositions has a fixed upper bound. The total displacement of the new canonical output legs satisfies $u'\le C(1+\mathcal L)$.

First compute on the covering lattice. Index both the computational and the complete kernels by the same relative positions and formal tensors, filling missing coefficients with zeros. Keep the conditions of the computation under which the positions can coexist. In bounds the nontree equality constraints may be dropped. Let $b_s,b_\infty$ be the coefficients at the various positions after division by the displayed powers. With $L$ fixed, one can take $a_L>0$ such that
$$
\begin{array}{ll}
 \displaystyle\sup_o\sum e^{a_L\mathcal L}(1+\mathcal L)^D|b_i|
       \le C_{L,D},& i=s,\infty,\\[2mm]
 \displaystyle\sup_o\sum e^{a_L\mathcal L}(1+\mathcal L)^D|b_s-b_\infty|
       \le C_{L,D} e^{-c_LM}.&
\end{array}
\tag{16}
$$
A single difference of each of the two lines gains a further factor $\sum u_i^{\rm diff}+E\le\tau$, where $u_i^{\rm diff}$ denotes the slot differences and not path lengths. If coefficients cancel only after the intermediate points of kernels are combined, the comparison is indexed by the positions of the two ends of the combined entry, and the internal window history is kept as actual support.

For the actual summation, first fix the relative displacements of the old packets and the residue class within the block of each origin. Shrink one old packet to a vertex with given displacements. From the position of one designated leg its anchor can be located uniquely. The number of choices of its residue class is at most $L^{2v}$, with $v\le4$. Take a tree connecting the positions and, starting from the leaves, eliminate the relative positions by the row sums or column sums of (14) and (15), using only entrywise bounds for nontree lines. The fixed powers arising from old corrections and similar sources are paid by
$$
 (1+u)^D e^{2a_L u/L}\le C_{D,\sigma}(1+u)^2 e^{\sigma u}
 \qquad(2a_L/L\le \sigma/2).
$$
For fixed powers of the length on kernels, first halve the exponent. The types of trees, tensor contractions, partitions and sums within blocks all give only $C_{L,D}$. This gives the first line. For products of kernels use
$$
 \prod_i k_i^s-\prod_i k_i^\infty
 =\sum_r\Big(\prod_{i<r}k_i^s\Big)(k_r^s-k_r^\infty)
             \Big(\prod_{i>r}k_i^\infty\Big)
$$
and keep at the position of the difference the exponentially small cost from (14) or (15), which gives the second line. If the derivative falls inside the parentheses, use the dotted versions of (14) and (15). If it falls elsewhere, the unchanged difference in parentheses is still present. Hence $C_LE e^{-c_LM}$ is obtained in both cases. For the old slot coefficients, fix one end and change them one at a time to the other end, using their difference norms and the unchanged difference in parentheses. After the displayed powers of $B$ or $\sqrt\chi,T$ are restored, the dotted displayed powers have the same relative factor, and $T$ is common. The $a_L$ used in (16) here serves only the remainders. When costing the genuine canonical slots, use the **uniform exponents of the complete kernels** of Appendix D and the cancellation within the same slot of Appendix A §6. The weight $\exp(\sigma u')(1+u')^2$ of the new displacement is used only after all sources have been combined. We do not use $a_L$ to choose $\sigma$.

In carrying this out, take $\epsilon_L>0$ so small that for a connected complete-kernel term with $\mathcal L\le\epsilon_Lm$ the distances between the origins are less than $M$ fine lattice units, and all origins and new paths lie in the common full ball. Since $L$ is already fixed, it suffices by the geometric bound $C\mathcal L$ to take $\epsilon_L<1/(10CL)$. The original read graph of an ordinary source contains the $20M$ reverse lookup of each site read, so the original stencils of these origins necessarily intersect and are connected. If the computational covariance itself is already zero at some position among them, the corresponding computational kernel term is recorded as zero, and the difference in (16) still holds. If the computational sources are indeed separated according to their original stencils but the full kernel has a connected pairing, then necessarily $\mathcal L>\epsilon_Lm$. On the finite torus we separate the following three matters.

* When the total old path length of the original sources divided by $L$ does not exceed $\epsilon_Lm$ and the original stencils intersect and are connected, all open and closed choices and the computational low-order terms can be placed in the short ball $Y$. By (7), on this ball subtract only the complete-kernel terms with $\mathcal L\le\epsilon_Lm$ of the same source. The sum of the absolute values of the coefficients of the difference is given by the second line of (16) plus the long tail of the complete kernel from the first line. Equivalently, extend the coefficient arrays by zero and then estimate
$\|b_s-\mathbf1_{\{\mathcal L\le\epsilon_Lm\}}b_\infty\|
\le\|b_s-b_\infty\|+\|\mathbf1_{\{\mathcal L>\epsilon_Lm\}}b_\infty\|$.
If the same final tensor has several internal positions, first use the triangle inequality. This involves only array norms, and no field is evaluated outside $Y$.
* When an original source has a long old path, the actual term is kept with its actual original mask, including the case of winding. The old path exponent still gives $e^{-c_LM}$. Anchorwise location can follow the original contact tree. A point hitting one packet gives at most $C_L M^D(1+u)^D$ possible relative positions, at most four times. Each time the fixed powers and the load $\le C(1+u/(Lm))$ are paid from the cost of the original packet. Using directly the bounds for the old canonical polynomials within the smooth protections, the whole group loses at most a fixed power of $g^{-1}$, powers of positions and powers of logarithms. For differences, mark the old slots once and differentiate the maps in the same lift or the Gaussian score. What is kept here are the ordinary sources, not including isolated old regular terms.

* All complete-kernel terms with $\mathcal L>\epsilon_Lm$ are added to the formal table and, at the same time, with the opposite sign, their original long provenance and the declared canonical masks, are entered as original regular terms, whether or not there is an actual corresponding term. If the complete original regular graph $Y$ is strictly larger than the canonical graph $Z$ because the original paths are restored, one must write $-1_ZG=-1_YG-(1_Z-1_Y)G$. The last term is evaluated only on the original legitimate domain and is reattached to actual marks by (7) and (17). Relative quantities on any fixed long path take values $\le Ct'u'$ in the good graph. Spherical transports are added along the designated chords, and real differences are added by the original number of steps. Up to eight normalized derivatives lose only fixed powers of the path, and after winding the bounds use the original path and the original displacement. The actual support contains all new masks and the old path data, with load $\le C(1+\mathcal L/m)$. Repetitions under folding and inconsistent transports require neither opening the square again nor changing the route. If a canonical constituent is a constant, a linear expression or a quadratic direction label, first use the same bounded global version from (7) and (11) and supply the mask difference, and then apply §B.4. The entire term being subtracted uses the original tensor. One may not cancel only the short correction coefficients that appear in a particular period.

The latter long cost is, explicitly,
$$
 \begin{split}
 &\sum_{\mathcal L>\epsilon_Lm}
 |b_\infty| (1+\mathcal L)^D e^{b_{\max}C(1+\mathcal L/m)}\\
 &\qquad\le e^{b_{\max}C} e^{-a_L\epsilon_Lm/2}
 \sum e^{a_L\mathcal L}(1+\mathcal L)^D|b_\infty|
 \le C_L e^{-c'_LM},
 \end{split}
 \tag{17}
$$
requiring only $m\ge2b_{\max}C/a_L$. Terms with long old paths can also be estimated by this formula with the old slot exponent in place. If a long source passes the threshold of §B.2, the length tail can also be taken separately by (9), since (17) already contains $b_{\max}$. Evaluation on the short ball, differentiation and enumeration of anchors cost at most an additional $C_L\operatorname{poly}(M,p)g^{-D}$. Hence for every fixed $a>0$ the regular cost of the second replacement of kernels satisfies
$$
 R_{\rm switch}\le C_{L,a}J^{-a},\qquad
 R_{{\rm switch},\Delta}\le C_{L,a}J^{-a}\tau .
 \tag{18}
$$
Here $M=\lceil\log^2 J\rceil$. Only the errors of coefficient replacement and the long kernel paths are included in (18). The corrections arising because the short terms have different masks on their respective original graphs need only order $C_Lg\,\operatorname{poly}(M,p)$ and are reattached through actual seeds. The derivative terms of their computational and formal stiffnesses are likewise replaced by (14), including the quadratic parameter derivatives and the quartic field terms in Appendix A (A23). The formal changes are first taken as definite numbers from the full-kernel bulk, and every computational resetting ball uses only this total, which avoids generating sources repeatedly. The final zero-frequency correction of the actual stiffnesses uses the full computational ball, and (18) may not be substituted for the exact vanishing on affine fields.

### B.5.5 The corresponding kernel differences for the heat-strip initial data

The heat strips have no old paths. The array with deleted rows actually computed, the transposition and allocation of $H_c$, and all chains use the prescriptions of Appendix E §§2–3. The hole-free coefficients can be computed with one and the same straight-chain kernel. For any short ordinary source, the $C_\nu[I,I]$ and the mean actually needed have no holes within all their forward and reverse query windows, and are equal to the compression to $I$ of the hole-free straight-chain computational kernel. The array polynomial is formed first and then compressed. The square roots below are only a computational tool for the same joint marginal on the **hole-free straight chain**, and the infinite support specified by the square root may not be regarded as actually read. Here $\nu\ge1$ is the bridge sine mode.

Let $B_\nu=(r/\pi\nu)^2d^*d$, $A_\nu=I+B_\nu$, $C_\nu=\sum_{k=0}^S(-B_\nu)^k$, $S\ge c_LM$. On a fixed compact range with $4r^2/\pi^2<1$ take $\xi>0$ small and weight by the actual number of steps. Appendix E (E.13) and the estimate for the mean kernel give

$$
 |C_\nu-A_\nu^{-1}|_\xi+
 |C_\nu^{1/2}-A_\nu^{-1/2}|_\xi\le C e^{-c_LM}\nu^{-2}.
$$
Here we compute on $B_\nu$ as with scalar analytic functions, and $|C_\nu-I|_\xi$ is allowed to exceed one. The losses of path powers from derivatives of the endpoints, frames and connections at fixed order and the $C^1$ summation of the independent bridge corrections have already been treated in that appendix section.

The connecting tree of shared rows in Appendix E §6.2 replaces the Wick lines of §B.5.4, and (E.14) gives the initial-level versions of (16) and (17), with no old packets and no $1/L$ rescaling. Separated windows still first eliminate the entire mixed cumulant on the finite-range marginal. Following §B.5.4, the long sources of the complete kernels and the counterterms of opposite sign are added to the same covering lattice table, and the mask differences between the two are treated by (7). Prefixes on empty stencils, the diagonals near holes and long closed chains of the actual connection are still treated by their respective determinant costs. As for blocking, the replacement of kernels does not use the cost of the ratio chains a second time, and at the initial level only a one-sided estimate is needed. The quantity $U_N$ for the heat strips and the reference is obtained by differencing using their respective one-sided caps.

## B.6 Use at successive levels and the scalar

**Order of induction.** The finite labels of the initial reference are the complete components of bad edges and the reverse lookup windows. Those of the heat strips are the local drivers, arrays and chains of Appendix E. Section B.2 starts from zero old labels. At each blocking step, first carry out the local selection and integration, take the logarithm of the empty background, and reattach the originally forbidden terms by the original intersection conditions. Then by (13) take the formal slots of the full kernels and $\alpha,\kappa$ on the covering lattice, adding and subtracting the same quantity on every torus, with the masks handled by (7) and the differences by (18). Next take the complete low orders of the original regular bulk table, use (12) to realize the same extraction on every torus, and reset the computational energy, the displayed powers and the phase. Finally merge the remaining corrections by Appendix C §§C.6–C.7. The short labels generated in each round keep their original formulas by §B.2. The long labels and all their actual descendants retain their budgets, and (8) is compatible with the next step. Curvature witnesses are kept at their original owners. Folding on the finite torus does not delete them, nor does it multiply an additional restricted cost into a single difference.

The same source may be stored on a larger torus as the short good-graph expression $F_X-L_X$, and on a smaller torus as a long $F_X$ with actual ancestors and a long $-L_X$ with bulk ancestors. The nonlinear expansion at the next step need not agree term by term between these two representations. Equation (4) ensures that on the small torus terms containing the latter two kinds of ancestors cannot mix into the short pairing. Renewed costing by short displacements applies only to common coefficients that have been **added and subtracted in equal amounts on every torus** and combined in the complete bulk. The short correction of an old long quadratic packet always keeps the mask and length of the long packet in the original operations.

**Volume scalar.** For the initial heat loop take $V_B$ of Appendix E §8 per site, and for the bare reference take $2\beta$. At each step use the factor per output site from §2.3 of the main text. Let $a_0=L^2$ and let $A_q,A_w$ be the two single-color block precisions without $B,\chi$. In addition to the propagated $L^2 V$, the new contribution is
$$
 \begin{aligned}
 &3(L^2-1)\log g+V_{L,h}+O_L(J^{-1}),\\
 V_{L,h}={}&-a_0\log(4\pi)+\tfrac{3a_0-1}{2}\log(2\pi)
 +\tfrac{1-a_0}{2}\log\chi+\log(2T)
 -\int_p(\log\det A_q+\tfrac12\log\det A_w).
 \end{aligned}
$$
The difference between the actual diagonal and the bulk diagonal has been treated by (15) and the chains. We have $-\log(1-e^{-2/g^2})=O(e^{-2/g^2})$. The constant of normalized order one is an odd moment of a centered Gaussian, and the first nonzero correction is $\le C_L g^2$. The constant extracted from the actual remainder costs an additional $\le CR$ by (11), where $R$ is the upper bound on the original regular terms before resetting. The spectral gaps of the two precisions and the shape derivative bounds of Appendix D give $|\operatorname{Tr}A_i^{-1}\partial A_i|\le C_L$. Since $\chi,T$ lie in a positive compact range, $V_{L,h}$ is uniformly Lipschitz, including the rectangular first step. Independence of the periods here refers to the two periods of the finite lattice, while $R_N$ and $T$ are conversion factors of the common real coordinate.

**Four geometries.** Let $n_0,X_0$ denote the original sizes $n,X$ of §1.2 of the main text (here the subscript 0 denotes original size). At history depth $h$ use
$$
 \big((d n_0/L^h,\ X_0/L^h),\ \eta\big),
 \qquad d=1,2,\quad\eta=\pm1 .
$$
The admissibility condition at each step is that the shortest period at every level is at least $C_{\rm adm}M_j$. If the last level satisfies it, one can check backward along the earlier levels using $M_j/M_{j-1}\le2<L$. When stopping early in general, use only the admissible levels already reached. Let $\bar d_j$ denote the four bulk low-order increments of (12), in **output units**. Then
$$
 a_{j-1}=D_T(a_j+\alpha_j+\kappa_j/B_j)+\bar d_j,\qquad
 D_T=\operatorname{diag}(1,1,T^2,T^2).
$$
Here $\alpha_j,\kappa_j$ are determined by the common full-kernel table and $\bar d_j$ by the common original regular table, with $|\bar d_j|\le C(t')^{-2}R$. For the difference between the two sides the same bound holds with $R_\Delta$ in its place. At the initial level there is no $D_T$. The initial vectors of four stiffnesses are $b(r^{-1},r,R_N^{-2}r^{-1},R_N^{-2}r)+O_L(1)$ for the heat strips and $(\beta,\beta,R_N^{-2}c_x,R_N^{-2}c_t)$ for the reference. Hence on each side the four stiffnesses, the volume scalar and the newly added phase are **exactly the same** in the four geometries above, and so is $\lambda_j=a_j^B-a_j^F$. Each finite torus still keeps its own long terms, old integers and original mask corrections. In the comparison we subtract within one and the same geometry and then take the supremum, and we never subtract the four geometries from each other to estimate stiffnesses. If the present step is one at which the parameters may leave the given compact range for the first time, this resetting is still carried out in a slightly wider compact range, with no need to presuppose later values. The proof uses only the local representation and its one-step estimates.
