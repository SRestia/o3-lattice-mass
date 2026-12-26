# Appendix K. Local integration and prediction

[Back to the main text](main.md) · [A. Canonical slots and contraction](appendix-A.md) · [C. Integration and regrouping](appendix-C.md) · [D. Free kernels](appendix-D.md) · [E. Spherical heat strips](appendix-E.md)

This appendix proves the energy margin in the nonflat region, the single difference of the signed integral and the prediction in the far region used in §2 of the [main text](main.md). We consider only the two trajectories of the main text, including the output of the first trial step. $B$ is the input spherical stiffness, and $w=R_jv$ is the real coordinate $z$ of the main text, so that $z_x$ can be reserved for the auxiliary normal variable. In this appendix $W$ is a fixed multiple in the observation threshold. The sphere carries probability area. Distances are lattice distances, blocks and edges are measured from their designated centers, and fixed anchor offsets are included in the windows. In §§1–5 we prove the joint estimate (K11) and the curvature propagation (K12). In §§6–8 we give independent proofs of the truncations, predictions and failure supports used there. Their only inputs are Appendix D and the geometry of §1 of this appendix.

## 1 Coordinates, candidates and queries

Take $J=H_j,\ J'=J-\gamma,\ T^2=J'/J,\ P=\pi\sqrt{\beta/J}=TP'$. $M,p,t,g$ are the quantities of the present level, with $t=p/\sqrt J,\ g=B^{-1/2}$. Fix a slightly wider positive range and write $c_\chi\le\min(1,\chi,\chi T^2)$, $\max(1,\chi,\chi T^2)\le C_\chi$. For $H$ sufficiently large we may take $1/2\le t'/t,T\le2,\ P\ge c>0$. $r$ is the combined length of the spherical chord and the physical real increment. All thresholds, activations and integer decisions use these units. The real integration coordinate is $v_x=w_x-Tw'_{[x]}$, not multiplied by $\sqrt\chi$. The real gradients, the real observations and the corresponding affine rows are multiplied as a whole by $\sqrt\chi$, so their real precision contains $\chi$. In the real input columns of $X'$ we use $T u'_E$. The real phase uses $u$, without $\sqrt\chi$.

In each fine block use centered nonnegative weights $Q$, with total sum one and site weights $\le C/L^2$. A flat block takes the lifted real mean and the normalized spherical mean. When the modulus is less than $1/2$, the spherical part selects a constituent point according to $Q$. A curvature block uses the weighted median point (with candidates restricted to points of the block) for the quotient distance
$$
 d_P((q,w),(s,z))=\min_{n\in\mathbb Z}(|q-(-1)^ns|^2+|w-z+Pn|^2)^{1/2}.
$$
The observation displacement $\eta_Y$ consists of the spherical chord and the real displacement from the selected target to $(q'_Y,Tw'_Y)$. The noise density is proportional to $\exp[-B(|\eta_Y^q|^2+\chi|\eta_Y^w|^2)/2]$. All ties are broken with symmetric probabilities. When the union of adjacent blocks is flat, the integer is fitted using the common lift. Other pairs of blocks take the integer minimizing the output quotient distance. The time seam is included in the spherical transport.

In each block we may independently and uniformly take one of the four axis-reflection images of a rooted tree, counted with multiplicity. The tree and tie variables are integrated where they are read, with the whole block recorded, and unread ones have mass one. After fixing the tree write $w_x^{\rm lift}=w_x+Pn_x,\ q_x^{\rm lift}=(-1)^{n_x}q_x$, $\bar k_e=k_e+n_x-n_y$, with $\bar k=0$ on tree edges. The sum over the sheets of the observation output supplies exactly the remaining root translation. Conversely, reducing the values on the real line site by site gives $n_x$, $\bar k$ recovers $k$, and the root sheet restores the observation translation. In a flat block only the one common lift remains. In a curvature block the target candidates are chosen by quotient distance and the sheet containing the target moves together with the root. Hence the choice of tree is only a change of variables. The spherical probability area is unchanged, and the real output gives a Jacobian $T$ per block. For a flat pair of blocks, $\bar k$ on every crossing edge equals $k'_E$. We do not use this equality at nonflat places. Take the time edges with the convention of the main text. Summing with $P=TP'$ and $L$ crossing edges per interface gives
$$
 \sum_{e_t}u_e-LT\sum_{E_t}u'_E
 =P\left(\sum_{e_t\ {\text{inside}}}\bar k_e+
       \sum_{E_t}\sum_{e_t\ {\text{crossing}}\ E_t}(\bar k_e-k'_E)\right).          \tag{K1}
$$
Record the remaining phase term by term in the corresponding block or pair of blocks. Any phase different from one requires fine curvature. In one common lift the four coarse edge integers are potential differences of block sheets. Hence a plaquette with $dk'\ne0$ must see some $dk\ne0$ on the union of the four blocks, where the check includes the fine plaquette at the common corner of the four blocks. The latter plaquette has $|u_e|\ge P/4$. The product of the seam signs around a plaquette is one.

Fix the initial choices in $G+(1-G)$ for edges and observations, where $G$ is the smooth cutoff of §6.1. On the closed supports we still use the original inequalities. The edge complement $I$ gives $r\ge t/4$, the observation complement $J_{\rm n}$ gives $|\eta|\ge Wt$, and we add all actual output marked edges $D'$. Set $s=|I|+|J_{\rm n}|+|D'|$. At this moment the old lists cover, exactly once, only those edges of $I$ with actual $r>t$. The complementary cutoff is not a marked-edge indicator. Later opening of defaults causes no new decision. Every curvature block, unfitted integer, fallback target and nearby whole block is frozen. The reason is that the first two are witnessed by $P/4$. If a fallback had no interior edge seed, the chord diameter would be $\le Lt$ and the modulus of the mean $>3/4$. On the output extension of an empty list we fix the unmarked answers, $r'<4t'$, the direct clipping is the identity and all second rows are activated. The real increments of the other integers are $\ge P'-4t'$, and the shortest-distance decision remains fixed. For a nonempty list we estimate only at the given output.

**Radii and local sheets.** All distances are fine distances. Those with intersecting $50M$ footprints are put in the same group. Whole blocks meeting the $3M$ range are frozen. Fine square rows and observation rows at distance $>2.5M$ from the seeds are selected for affine extraction. Energy rows within $5M$, stationary rows within $8M$ and defaults within $14M$ are grouped. Outside the core each reading position retains its $20M$ queries and reverse lookups. The computational stencil has radius $\lfloor M/(KL^2)\rfloor$ at the present level, the column window has fine radius $\lfloor M/K\rfloor$, and across levels we take a small fixed fraction of this composition budget. Take $K$ large and then $H$ large, so that a fixed number of compositions, corner fillings and whole block diameters add up to $<M/100$. The boundary of a radius is assigned to the inner side, and the $O(L)$ differences of row centers stay within the above margin. The actual row centers include the midpoints of the two ends of heat strips. The cardinality of a seed group, the number of all centers and the number of actual reads are at most $s,C_LM^2s,C_LM^D s$, respectively. The $D$ chosen before $P_0$ is a fixed finite power, which may be increased from formula to formula.

The selected rows, the column windows of exterior sites and the locally filled rectangles of the rows touching these windows can all be shrunk into seed-free boxes of radius $<M/4$. The above witnesses for $dk$ and for coarse curvature exclude nonflat plaquettes in them. A local discrete potential is given by accumulating $k$ along lattice paths from any point, and path differences are cancelled by sums over plaquettes. The time seam is treated in the same way as a potential modulo two. The signs therefore have the row-column factorization $D_\sigma=S_{\rm row}D S_{\rm col}$, and the principal submatrices, once all rows crossing the window have been taken, are also diagonally conjugate. Here the window is allowed to cut into the edge of the frozen region. The filled rectangle is still far from the central seed, and it is enough that the frozen columns retain the actual fitted sheets. Every nonempty frozen component contains a seed neighborhood of radius $3M$. Its diameter, rounded to lattice sites, is $\ge 6M-O(1)$, and the admissible periods are larger than these scales. A single such short window cannot wind around the whole core. More directly, every plaquette in the rectangle has been checked, so the product around any loop is one. A hole of the entire exterior domain may carry odd flux. We neither choose a global $S$ nor cancel the full-torus determinants of the signed and unsigned operators against each other. Products across several windows retain the original signs, and a closed chain around an odd hole may give $-1$. Long old paths and the actual rows in the frozen region also retain the prescribed transport. This includes the case without a time seam.

**Plateaus.** When all interior edge defaults and the observation default of a whole block are retained, the chord and the real relative quantity are each $\le(2L+2W)t$. In the original sector this holds at all exterior sites and at the frozen sites read by grouped and selected rows. We use the principal-angle chart, the attached protections, the clipping of frozen relative quantities and the whole-row residual cutoffs of §§6–8. Ungrouped residuals take the version $A_i+\chi_i(L_i-A_i)$. If the modified unexpanded product is nonzero, the exterior principal chart and the attached defaults still give the same upper bound on relative quantities, so every modified place returns to its original value. After the exterior defaults are opened, the interior edge and observation defaults needed by the grouped energy rows all lie within $14M$, so the estimate remains valid. Every reading position of an isolated old graph is at distance $>14M$ from the seeds. On the $4t'$ extension, first take the constant for adjacent input differences in (K18) to be $8$ times as large and enlarge the two leading coefficients in (K13) accordingly. Then choose $W$ and $L$, in this order, so that the leading observation term is $\le Wt/8$ and the leading fine edge term is $\le t/32$. Finally choose $H$ so that the errors are $\le t/32$. $K_{L,W}$ is enlarged according to the plateau constants already fixed. This is the version of the far-region prediction invoked in this paper.

## 2 Row-by-row lower bound

We sum within one group, and for the moment $s$ is restricted to this group. Let
$$
 A=t^2s,\quad D_{\rm in}=t\sum_{r_e>t}r_e,\quad
 D_{\rm out}=t'\sum_{E\in D'}r'_E,\quad
 N_0=\sum_{Y\in J_{\rm n}}|\eta_Y|^2,\qquad {\cal L}=A+D_{\rm in}+D_{\rm out}+N_0 .
$$
$D_{\rm in}$ counts only actual marked edges of the original initial choice. Below we first divide out the stiffness and multiply it back only in (K7). The constants $C,c$ may depend on the common compact range and the fixed free construction, and are independent of sufficiently large $L$.

### 2.1 Displacements and row and column sums

For a flat block in the lift of that block, and for a curvature block in the quotient, let $a_Y$ be the mean distance between two independent $Q$ points. The mean distance from the median point to a $Q$ point is $\le a_Y$, because the candidates may also be averaged according to $Q$. The real mean of a flat block satisfies the same bound by Jensen. On the sphere let $m=\sum Q_xq_x$. Then $\sum Q_x|q_x-m|\le a_Y$ and $1-|m|\le\sum Q_x|q_x-m|$. If $|m|<1/2$, then $1-|m|^2=\frac12\sum Q_xQ_z|q_x-q_z|^2\le a_Y$, so the distance to any fallback target is at most $2\le(8/3)a_Y$. When the union of two blocks is flat we estimate in the fitted sheet. Otherwise we use the triangle inequality in the quotient, where the internal distance of a flat block bounds its quotient distance from above. Join each pair of random endpoints by a horizontal-vertical bent path. The use of a given horizontal edge requires that the row of one endpoint be specified, and the use of a given vertical edge requires a specified column, so the probability is $\le C/L$. The bent path stays in the block or in the union of adjacent blocks, and across a seam we first change sheets. Since $T^{-1}\le2$, the shortest output quotient distance can be bounded by any candidate in input units multiplied by $\max(1,T^{-1})$. Hence
$$
 r'_E\le (C/L)\sum_{e\subset Y\cup Y'}r_e+C(|\eta_Y|+|\eta_{Y'}|).       \tag{K2}
$$

Let $X,X'$ denote the two stacks of difference rows on the fine and coarse lattices, with real components multiplied by $\sqrt\chi,\sqrt\chi T$, respectively. When used as a vector, $Y$ denotes the weighted observation displacement. $X,X'$ include the second rows **not multiplied by the activation values**. $\zeta_1$ is $X'_1$ multiplied by $\min(1,t'/r')$, and $\zeta_2=m'X'_2$. For the empty-inventory extension see §1. Write $(\nu,\omega)=M_s\zeta$, where $M_s=(M_f,M_o)^t$ is divided into its fine part and its observation part, and a subscript $s$ on a kernel denotes computational truncation. By the kernel moments in [Appendix D](appendix-D.md), the actual $A_2,A'_2$ have uniform exponential row and column sums, the row sums of $M_f$ are $\le C/L$, and the row and column sums of $M_o,N_s$ are $\le C$. The shape kernels are computed separately for the input and output and for the two colors, and for $h=0$ rectangular rows may be used. Let $1/R_*$ be smaller than a small fraction of the common exponent of the square rows. An activated second row satisfies $|X'_{2,E}|\le Ct'$, because $r'_f\le t'e^{d(E,f)/R_*}$ for each input, and the fixed neighborhood radius only strengthens this condition. Consequently
$$
 |\zeta_E|\le Ct,\qquad |\nu_i|\le Ct/L,\qquad |\omega_Y|\le Ct.           \tag{K3}
$$
Here and below, $4t'$ only enlarges fixed constants.

The complete algebraic identity is
$$
\begin{split}
{\cal E}+\tfrac12\|Y\|^2-{\cal E}'={}&
 \sum_e(S_t+\tfrac12 m_e|X_{2,e}|^2-\nu_e\cdot X_e+\tfrac12|\nu_e|^2)
 +\tfrac12\|Y-\omega\|^2\\
 &+\sum_E(\zeta_E\cdot X'_E-\tfrac12|\zeta_E|^2-S'_{t'}-\tfrac12 m'_E|X'_{2,E}|^2)\\
 &+\langle\zeta,M_s^*(X,Y)-X'\rangle+\tfrac12\|N_s\zeta\|^2\\
 &+\tfrac12\langle\zeta,(I-M_s^*M_s-N_s^*N_s)\zeta\rangle .              \tag{K4}
\end{split}
$$
It is verified by expanding term by term with the actual matrix transposes, including transport along the actual paths. The factors are not required to have signs that can be removed on the whole torus. Below we take only the **whole rows** allocated to this group. We denote the first inner product in the last two lines by $U$, and the last inner product, including the $1/2$, by $Z_{\rm d}$. Both are allocated by the coarse anchor on the left. Positive squares are allocated by the centers of the square rows. The local restriction takes place after (K4) has been written as a global identity, and transposes are not moved again after the allocation.

### 2.2 Seed rows and deactivated rows

The edge and noise seeds themselves are never selected for affine extraction. For $r\le t$ an unselected direct row is $\tfrac12|X_1-\nu_1|^2$. For $t/4\le r\le t$, first require $C/L\le\sqrt{c_0c_\chi}/8$. Then the lower bound is $c_0c_\chi t^2/128$. For $r>t$ the lower bound is
$$
 (d_0 c_\chi-C\sqrt{c_0 C_\chi}/L)tr\ge d_0c_\chi tr/2.
$$
With $W\ge2C/\sqrt{c_\chi}$, the observation squares with $|\eta|\ge Wt$ give $\ge c_\chi|\eta|^2/8$. The second output rows cancel by $(m')^2=m'$. A direct output row is zero when good, and when bad it is
$$
 (t'/r')h'_E\{c_0(1-t'/(2r'))-d_0\}\ge c_\chi(c_0/2-d_0)t'r'_E ,
 \qquad h'_E=|\nabla_{\sigma'}q'|^2+\chi T^2(u'_E)^2 .
$$
Unselected activated fine second rows are nonnegative. Take $W\ge1$ and $t'\ge t/2$. From each lower bound that produces a large value keep one half and assign it to the corresponding $t^2$ term. For example, we may take
$$
 a=\tfrac18\min(c_0c_\chi/128,\ d_0c_\chi/2,\ c_\chi/8,\ c_\chi(c_0/2-d_0)).
$$
The above contributions add up to at least $a{\cal L}$. The coefficient is deliberately taken small in order to cover both $t^2$ and the actual tails.

The negative part of a nonactivated fine second row is at most $(Ct/L)\sum_f |(A_2)_{if}| r_f$. The part with $r_f>t$, summed over columns, costs $\le CD_{\rm in}/L$. The rest is $\le Ct^2/L$ per row. A deactivation always has a witness with $r_f>t$, and the center is at distance at most $D_0+R_*\log(r_f/t)+O(1)$ from it, including the case where the test fails on a transport path. Each witness corresponds to at most $C(1+\log(r_f/t))^2\le C'r_f/t$ centers, so the total loss is $\le CD_{\rm in}/L$. This witness lies in the present group, because it lies in the complement of the initial choice and the activation queries beyond the stencil have also been recorded. We have not multiplied any unbounded increment by the area of a window.

### 2.3 The last two lines

First drop the nonnegative square. For each coarse anchor on the left, fill all composite paths, reverse lookups, the unions of whole blocks involved, the four-block corners and the fitting conditions into one short rectangle. Below we distinguish the two classes in which the sheets can and cannot be removed simultaneously in this rectangle. The number of such rectangles in the group is $\le C_LM^2s$, and all the actual fine edges and noises needed lie in unopened defaults or in complementary tests.

**Flat class.** In the common lift first take the linear target $Qq$ as the observation and subtract one common constant from the real part. Then extend the site values outside the rectangle by zero. The size of the real values in the rectangle relative to the subtracted constant is controlled by $C_LM^D\max(r,|\eta|)$. It suffices to connect to the output along fine paths in the rectangle and through one observation mean. $q$ itself is bounded. For the extended fields use the full-kernel identity $M^*(Xu,V-Qu)=X'V$, and use the full-kernel identity $I-M^*M-N^*N=0$ for an arbitrary extended $\zeta$. The row sums of the individual truncated composite differences are $\le C_L e^{-c_LM}$. Consequently the sum of the errors in this class of the linear part of $U$ and of $Z_{\rm d}$ is bounded by
$$
 C_LM^D e^{-c_LM}\left(ts+t\sum_{\rm bad}r_e+
                 t\sum_{J_{\rm n}}|\eta_Y|+t^2s\right)
 \le C_LM^D(e^{-c_LM}/t){\cal L}.
$$
Here we count occurrences. Any actual position occurs at most $C_LM^D$ times, and for the small default quantities we use the upper bound per window. In the real part we never extend values from which the root sheet has not been subtracted.

By the column sums of $M_o$, the difference between the actual normalized target and the linear target costs $Ct\sum_Y|Qq_Y-\widehat m_Y|$. If every chord in the block is $\le T_*=J^{-.49}$, then the diameter is $\le2LT_*$ and the mean does not fall back. The identity $1-|Qq|^2=\frac12\sum Q_xQ_y|q_x-q_y|^2$ then gives a difference $\le C_LT_*^2$. For the remaining blocks the bent paths of §2.1 give a difference $\le (C/L)\sum_{e\subset Y}r_e$, which also applies in the case of fallback. Large edges cost $CD_{\rm in}/L$ and small edges cost $C_Lt^2$ per block. Such a block has an edge with $r>T_*$, so the latter cost is at most $C_L(t/T_*)D_{\rm in}$. The total cost of all blocks with small chords is at most $C_LM^D(T_*^2/t)A$.

**Nonflat class.** This includes every rectangle in which the input and output cannot be fitted simultaneously. Each has fine curvature after the corners are filled, since otherwise the fitting argument preceding (K1) gives a common lift. $Z_{\rm d}$ is $\le C_Lt^2$ per anchor. For $U$ we first sum simultaneously. The total coefficient of a fixed fine edge $f$ is controlled by
$$
 Ct\sum_i |A_{if}|\sum_E|(M_f)_{iE}|\le Ct/L                             \tag{K5}
$$
For the fine part this uses row sums. Replacing them by column sums of the fine part would lose $L^2$. The coefficients of the observation positions and of the coarse input positions are each $\le Ct$. Eliminate the coarse input by (K2). Each fine edge lies in only boundedly many pairs of blocks, so all large edges cost $CD_{\rm in}/L$. Large noises cost $CN_0/W$. Each small quantity is at most $C_Wt^2$. For every window of this kind designate one witness with $r_e\ge P/4$. All centers and positions involving it number $\le C_LM^D$ in total, so the small quantities and $Z_{\rm d}$ cost $C_{L,W}M^D(t/P)D_{\rm in}$. In this term the area multiplicity multiplies only small quantities.

Hence, before the selected rows are counted, all the above losses are at most
$$
 \left[\frac{C}{L}+\frac{C}{W}
 +C_{L,W}M^D\left(\frac{e^{-c_LM}}t+\frac{T_*^2}t+\frac t{T_*}+\frac tP\right)\right]{\cal L}.
                                                                    \tag{K6}
$$
$C$ does not depend on $W,L$. Subject to the conditions for using (K3), choose $W$ and $L$ in this order so that the first two terms are each $\le a/8$. The rest is brought down to $a/8$ when $H$ is chosen at the end. We have $t/T_*=pJ^{-.01}\to0$, where the limit is taken after $P_0$ is fixed.

### 2.4 Extraction of the affine rows

At exterior sites write $\xi_x=u_x+T_x z_x$, $T_x=q'_{[x]}$, where $u_x$ is the principal logarithm tangent vector and $z_x$ carries no sign. Let $D_\sigma$ denote the signed exterior columns of the selected spherical rows, $D$ the corresponding unsigned columns, $D_w$ the real columns including $\sqrt\chi$, and $D_e=(D_\sigma\otimes I_3)\oplus D_w$. Insert the normalized Gaussian $\exp[-B\|Dz\|^2/2]$ at the exterior sites together with its exact normalization factor. The passage from the angular and normal variables to $\xi$ is an orthogonal change of variables. Every computational row touching an exterior site has been selected, because $3M-M/100>2.5M$. For each exterior whole block, the interior direct edges and the $Q$ observation alone already give a positive spectral gap $c_L$. This follows by writing $f_x=Qf+\sum_y Q_y(f_x-f_y)$ along bent paths in the block, squaring and summing. Absolute row and column sums give the upper bound. Principal submatrices, extended by zero outside, inherit both bounds.

Take $F$ as in (K16). In the sheet of the row, project the zero-angle spherical row onto the tangent plane at the nearest coarse reference (averaging the projections in case of ties), and add the clipped relative angles in the frozen columns. The real part is not projected, and the frozen relative values are clipped on the same plateau. Subtract the selected $|D_e(\xi,v)+F|^2/2$ once per row. After the change of variables $(\xi,v)=\mu+gZ$ add back the stationary square $|D_e\mu+F|^2/2$, which is nonnegative. The selected rows near the core are all activated and lie on actual defaults. Denote their spherical affine part (without the normal part) by $a_i$. In the sheet of the row,
$$
 T_i\cdot(T_y-T_x)=\tfrac12(|T_x-T_i|^2-|T_y-T_i|^2),\qquad
 T_i\cdot u_x=(T_i-T_x)\cdot u_x.
$$
Hence $|a_i|\le C_LM^Dt$ and $|T_i\cdot a_i|\le C_LM^Dt^2$. In the principal chart $\mathrm{Exp}_{T_x}u_x=T_x+u_x+O(|u_x|^2)$, and the first differential of the normalization of the mean is the identity on the tangent plane of the same block. Therefore the physical row difference is $\le C_LM^Dt^2$, and the difference of the real parts is zero. From
$$
 D_\sigma(Tz)_i=T_i(Dz)_i+b_i,\qquad
 |b_i|\le C_LM^Dt\sum_{I_i}|z_x|
$$
it follows that after subtraction of the normal squares the negative part is at most $C_LM^D(t^2\sum_{I_i}|z_x|+t\sum_{I_i}|z_x|^2)$. Specifically, this comes from one half of the sum of the absolute values of the four terms $2(T_i\cdot a_i)(Dz)_i,2a_i\cdot b_i,2(Dz)_i T_i\cdot b_i,|b_i|^2$. The purely physical squares lose a further $C_LM^Dt^3$. Frozen sites have no normal columns. All estimates are valid on the closed supports of derivatives.

We have $\mu=-\Pi^*D_e^*F$, where $\Pi$ is the column window of inverses of principal submatrices retaining all rows touching the window. By (K17) below and the boundedness of $F$, $\|\mu\|_\infty\le C_LM^Dt$, independently of the size of the frozen real roots and integers. Substitute $|z_x|\le C_LM^Dt+g|Z_x|$ and multiply back by $B$. The individual terms $Bt^3,Bt^2g,Btg^2$ are each at most $C g(p^3+p^2+p)$. Each coordinate read occurs at most $C_L M^D$ times. Combining this with (K6), the energy $E_c$ allocated to this group (including the normal squares, the subtracted affine squares and the added stationary squares, but not the determinants) satisfies
$$
 B E_c\ \ge\ \tfrac a2 B{\cal L}
         -e_0\left(M^Ds+\sum_{I_c}|Z_x|^2\right),\qquad
 e_0=C_Lg\,\mathrm{poly}(M,p).                                       \tag{K7}
$$
Between $5M$ and $8M$ we only add stationary squares, and we never require them to have the same sign as the ungrouped residuals. When $s=0$ there are no grouped terms. For ungrouped residuals only the **whole difference** is multiplied by a cutoff. Inside the $Z$ guard it is an ordinary vertex, and outside the guard it is assigned to the failures, see §4.

## 3 Freezing and allocation of the margin

In (K7) set $\kappa=a/16$, so that the positive term on the right is $8\kappa B{\cal L}$. We allocate the shares in the following table. For the quantity listed in a given row, "one share" means that quantity multiplied by $\kappa B$. Unused balances in the table may be discarded, but terms already used may not be extracted again.

| Component | Shares and their use |
|---|---|
| $A=t^2s$ | two shares for the frozen normalization, the hole windows and the constants of the real integration, two shares for the normal trace, derivatives and extra powers, four shares kept as the seed cost of the selection |
| $D_{\rm in}$ | two shares for the integration over integers and tree differences, two shares for polynomials in actual increments, two shares for new curvature, two shares reserved |
| $D_{\rm out}$ | two shares for output polynomials, two shares exclusively for the restoration of the actual direct tail and the phase, four shares reserved |
| $N_0$ | two shares for the frozen real roots, two shares for observation polynomials, four shares reserved |

**The frozen integral.** Fix $Z$ and take a fixed $\alpha_0>0$. For each frozen block, the interior tree edge differences, the unfitted real increments on non-tree and crossing edges, and the observation displacement of the block are extracted according to
$$
 \exp\left[-\alpha_0\left(\sum_{\rm tree}|\Delta w|
          +\sum_{\rm res}|\Delta w+P\bar k|
          +\sum_{\rm fr}|\eta_Y^w|\right)\right]                      \tag{K8}
$$
Each edge is used at most once, and tree differences use $\bar k=0$. For $r>t$ use $\kappa Bt\to\infty$, while $r\le t$ costs $\alpha_0t$. Noise seeds use $\kappa B|\eta|^2\ge\alpha_0|\eta|$, and the others cost $2\alpha_0 Wt$. To extend beyond the constraints, first fix the branch of each block. All unfitted integers on crossing edges then occur only in the residual edge terms, and **for the upper bound** we drop the decisions and mutual restrictions. If the integer term closest to zero is counted as 1, the geometric sum of the remaining terms gives
$$
 \sup_y\sum_m e^{-\alpha_0|y+Pm|}
 \le1+2/(1-e^{-\alpha_0\inf P}).
$$
For a flat block the real target is the $Q$ mean. For a curvature block with a fixed candidate the real target is the tree lift of that point. Both equal the root translation plus a function of the tree differences. The candidates and branches together number at most $C_L$ per block. In the coordinates of tree roots and tree differences the Jacobian is one. Integrating first over the root gives $2/\alpha_0$, and the same holds for each tree difference. Each frozen sphere has mass one. All these costs are at most $e^{C_LM^Ds}$, without any positive power of $P$. Even when a mixed edge contains an exterior site variable, both blocks of an unfitted edge are entirely frozen, and a fitted edge requires no further sum over integers.

Each missing fine site and each missing normalization factor costs at most $e^{C_L(1+|\log g|)}$. Each diagonal $\log$ term of a window affected by a hole is bounded by the spectral range $[c_L,C_L]$ of the principal submatrices, and there are $O_L(M^Ds)$ positions. Derivatives are estimated as in the next section. Since $C_LM^D(1+|\log g|)=o(p^2)$, the two shares of the first row suffice. Polynomials are estimated by $x^m e^{-b x}\le(m/(eb))^m$ and its squared version, where $m$ has a fixed upper bound and $Bt,Bt',B$ all have positive lower bounds. The number of sums over actual increments loses only a fixed power of the total load. We never take moments of a bare $P k$ or of a real value from which the root has not been subtracted.

**Two reserved costs.** First, we reserve $2\kappa Bt'\sum_{D'}r'_E$ for [Appendix C](appendix-C.md), which uses it at the unique owner of each edge to combine the two rewritings of the stiffnesses and the restoration of the clipped phase. When the two changes of stiffness are $O_L(1)$, their real part increases by at most $C_Lt'r'_E$. For $H$ large this uses only one share. A pure phase has modulus one, and its difference uses at most one factor $C_Lr'_E$ and the difference of its coefficients. When there is no rewriting both shares are kept intact. Second, when there is local fine curvature we may set aside
$$
 2\kappa B D_{\rm in}\ge \kappa BtP/2
      \ge (\kappa\pi/4)\sqrt\beta\,p,\qquad B/J\ge1/2 .              \tag{K9}
$$
This takes only one witness, once. Since $A$ has been allocated from its own independent eight shares, reserving these two costs does not reduce the seed cost. If there is no curvature, (K9) is not taken. The direct values of other marks are not paid for by some large value nearby.

## 4 Ratio chains, scores and joint tails

Form column windows separately for the precision $\mathcal A=D_e^*D_e$ of all exterior columns and for the precision of the auxiliary scalar. Let $\Pi_u$ consist of the central columns of the principal submatrix inverses $(\mathcal A[\Omega_x]+uI)^{-1}$, extended by zero, and let $E_u=(\mathcal A+uI)\Pi_u-I$. Conjugation by $e^{b\,d(\cdot,x)}$ changes the matrix operator norm only by $O_L(b)$. First take $b$ smaller than the value allowed by the uniform spectral gap. Then the inverse matrices are entrywise $\le C_L(1+u)^{-1} e^{-b d(x,y)}$. The residual is zero inside the window, and outside the window $uI$ does not contribute. Hence in row and column sums with a slightly smaller exponent $\|E_u\|\le C_L e^{-c_LM}/(1+u)$. For derivatives at the same geometry we use $\partial G=-G(\partial{\cal A})G$, and the residual still lies outside the window. Here and below we use the continuous path for positive histories constructed in §§2–5 and estimated in §6 of Appendix D. At the current shape it interpolates the kernels of the two histories and then performs one complete free construction on the interpolated kernel. By the uniform bounds of D, the parameter derivative gives $C_L E$, $E=L^{-h}+|\lambda|/J$. For $h=0$ we only make two one-sided estimates.

Take $\Pi=\Pi_0,\ C_s=(\Pi+\Pi^*)/2,\ R_1={\cal A}C_s-I$. The identity $\Pi-{\cal A}^{-1}={\cal A}^{-1}E_0$ and its transpose give $C_s$ a uniform positive spectral range, and the exponential norms of $R_1$ and $I-{\cal A}\Pi^*$ are $\le C_Le^{-c_LM}$. We first contract to entries of the entire finite matrix and only then take absolute values. The reference measure is $N(0,C_s)$. After the change of variables in the extracted affine squares, besides the stationary term we must also keep
$$
 \tfrac12 Z^*(C_s^{-1}-\mathcal A)Z-g^{-1}[(I-\mathcal A\Pi^*)D_e^*F]^*Z,\qquad
 C_s^{-1}-\mathcal A=\sum_{\ell\ge1}(-R_1)^\ell\mathcal A .
$$
If the number of exterior sites is $n_e$, combining the normal normalization, the ambient Gaussian and the area constants gives exactly
$$
 (2\pi g^2)^{3n_e/2}(4\pi)^{-n_e}
 \det(D^*D)^{1/2}\det(C_s)^{1/2}.
$$
Each block of the observation gives in addition $T\, Z_2(B)^{-1}\sqrt{B\chi/(2\pi)}$, where $Z_2(B)=(1-e^{-2B})/(2B)$. The stationary square is counted only once. The logarithm of the above volume factors contains $\frac12\operatorname{Tr}\log(I+R_1)$ and $-\frac12\log\det\mathcal A$, and the auxiliary scalar contributes in addition plus one half of a log determinant. For the latter two kinds of $\log$ we use the trace integral of $(1+u)^{-1}I-(\mathcal A+uI)^{-1}$. After the window diagonal is taken out, each chain has $\Pi_u$ and at least one $E_u$, and hence a factor $(1+u)^{-2}$. The long chains of the unsigned normal part are computed with their own precision. The difference between the actual window diagonal and the hole-free full-kernel bulk splits into the correction of §3 near holes and, where there are no holes, a local computational error of $C_Le^{-c_LM}$ per position. This is estimated separately from the replacement of kernels in the formal Wick expansion, for which see [Appendix B](appendix-B.md).

For each chain of $\ell\ge1$ hops take one letter $e^{Q_\alpha}-1$. Its original exponent satisfies
$$
 |Q_\alpha|\le e_\alpha(1+\|\Pi_{J_\alpha}Z\|^2),\qquad
 e_\alpha=C_Lg^{-D}\mathrm{poly}(M,p,1+\ell)(C_Le^{-c_LM})^\ell .
$$
Derivatives of fixed total order add at most polynomials and the corresponding parameter factors to the same upper bound. Here $J_\alpha$ is the set of directly read random variables, which may be empty for a determinant, and the complete record contains in addition all forward and reverse windows. The enumeration for each hit is at most $(1+\ell)(C_L M^D)^{\ell+2}$, and the number of reading sites is $\le C_LM^D(1+\ell)$. Since $M/\log(1/g)\to\infty$, $e_\alpha^{1/8}$ still has a small hit sum when it carries any prescribed $e^{C\ell}$. Any phase on a chain is transported along the original path. The vanishing of the cross-covariance of separated components refers only to the marginals read under the finite-range reference. The true integral is obtained after these chains are restored.

**A single common transport.** In a given connected selection take the union of all hard physical sites. Only at these sites do we change to the variables $(q_x,w_x,z_x)$. The frozen quantities are also fixed, and $Z$ is kept at the remaining sites. The inverse coordinates are
$$
 g^{-1}(\log_{T_x}q_x+T_xz_x-\mu_x^q,\ w_x-Tw'_{[x]}-\mu_x^w).
$$
The inverse Jacobian (relative to unnormalized spherical area) is $g^{-4}|u_x|/\sin |u_x|$, to be multiplied by another $4\pi$ for probability area. The closed protection has positive distance from the boundary of the chart, so the velocity can be extended to a slightly larger neighborhood. Here $I$ is the union of all random reading sites of this connected selection, including the sites whose variables are not changed. Take the joint marginal $C=C_s[I,I]$ and invert it in this space. Denote the velocity field by $\mathcal V_x=\partial Z_x$. The velocity is zero at sites whose variables are not changed. Differentiating the density and the Jacobian gives
$$
 \operatorname{div}\mathcal V-Z^*C^{-1}\mathcal V+
 \tfrac12\{Z^*C^{-1}\dot C C^{-1}Z-\operatorname{Tr}(C^{-1}\dot C)\}.    \tag{K10}
$$
The first term comes from $\partial(DZ)=(D_Z\mathcal V)DZ$. The hard weights are not differentiated. The explicit differences of the old weights at fixed physical variables are telescoped separately. All dependence on the hard boundaries is already on the input physical sites, the adjacent frozen variables and the fixed integers, and the shortest output rule is constant on the empty-inventory extension. The derivative produces no old phase coefficient. For the rule see §5.

$C^{-1}$ is uniformly bounded and the dimension of the reading space is $\le C_LM^D(1+S)^D$, where $S$ is the load of the whole selection. Within the protection the principal-angle logarithm is bounded to every fixed order, $z_x$ is linear and $|z_x|\le C_LM^Dt+g|Z_x|$. Using $-C^{-1}(\partial C)C^{-1}$ and the product rule, for at most eight output derivatives, or seven together with one comparison, the additional cost after the actual increment moments of §3 have been taken out is at most $C_Lg^{-D}\mathrm{poly}(M,p,1+S)(1+\|Z\|)^D$. This total polynomial occurs only once. When the map is changed we use the eighth order of the unchanged old regular terms, while the explicit difference uses only the seventh order. Ordinary terms without hard reads keep $Z$. The factor $t^{-1}$ of a smooth cutoff is cancelled by the directions $O_L(M^Dt)$ of the relative quantities and the position weight. Unconditional extraction of $g^{-D}$ is not allowed. For a fixed connected selection first make a finite truncation. At fixed physical sites, $|Z_x|^2=g^{-2}(|\log_{T_x}q_x-\mu_x^\perp|^2+|z_x-T_x\cdot\mu_x^q|^2+|w_x-Tw'_{[x]}-\mu_x^w|^2)$. The angular chart term is bounded within the closed protection, the frozen mean is uniformly bounded, and the last linear term is also bounded within this protection. In a small neighborhood the negative quadratic form after the change of parameters can therefore dominate the normal squares and $|Z|^2$ at the sites whose variables are not changed. Here the constants may depend on the fixed level, selection and base point. Outside the closed protection the whole term is extended by zero. Every smooth factor that also reads a hard site must be differentiated simultaneously along this velocity. In a small parameter neighborhood the derivatives are dominated by a slightly weakened negative Gaussian square and one half of (K8), and at the end we return to the estimate under the current law. For the independent domination that justifies interchanges in the full sum over selections see C. We do not exponentiate the following selection-by-selection envelopes again.

**A single tilt.** Let $n$ be the number of original local failures. The trial solution $b=(\mathcal P-\mathcal J)y$ of §§6–8 satisfies $F^{\rm lin}=-D_\infty b$, and substituting $\mu-b=-\Pi^*D_e^*(F+D_e b)+E_0^*b$ gives the plateaus. With the enlarged constants of §1, on the closed support of each failure and its mixed derivatives $\|\Pi_{I_\ell}Z\|^2\ge c_f^2p^2$, where $c_f>0$ may depend on $L$. For fine edges and observations we use the two endpoints of the edge or the whole block. For the angular chart we use the site itself (near holes we also have $g|Z_x|\ge3\pi/16$), and for the normal tail its $p$ guard. The removal of guards of old long labels is not counted as arbitrarily many local failures. $b_0=C_LM^2$ bounds both the size of the reading sets and the multiplicity per coordinate, because each original row occurs at most once and a fixed position meets only $O_L(M^2)$ local row centers.

For ungrouped rows use $\prod_{I_i} C_{p,2p}(Z_x)$ to separate the ordinary part from the tail. The ordinary part collects no normal trace. In the tail part we bound $|e^V-1|$ by $2e^{|V|}$ and estimate the complete difference row by row by the normal computation of (K7). Thus the core and the tails together give $\exp(d+Z^*D_0Z)2^n$, with $d,D_0\ge0$, $\|D_0\|\le e_0=o(1)$ and $d+\operatorname{Tr}D_0\le C_L e_0 M^D(s+n)$. Write $C\le c_* I,\ \eta_0=(16c_*)^{-1},\ v_\alpha=\sqrt{e_\alpha}$. Each selected ratio minus one is bounded by $v_\alpha\exp(2v_\alpha(1+\|\Pi_{J_\alpha}Z\|^2))$, and the polynomials after differentiation are as above. We use
$$
 A_0=D_0+2\sum_\alpha v_\alpha\Pi_{J_\alpha}
               +\frac{\eta_0}{b_0}\sum_{\ell=1}^n\Pi_{I_\ell}.
$$
Choose $H$ so that $\sup_x\sum_{\alpha:x\in J_\alpha}v_\alpha\le 1/(64c_*)$. Then $\|A_0\|\le1/(4c_*)$. Replacing the failures by the tilt leaves $-\eta_0 c_f^2 p^2 n/b_0$. Completing the square once gives a covariance $\le 2c_*I$ and the cost $\exp(2c_*\operatorname{Tr}A_0)$. The trace of the failures is at most $\eta_0 n$. Together with $2^n$ and the $n$ part of the normal term it can be kept below one quarter of the failure cost. For the core part we use the second allotment of $A$ in §3. Each chain together with its trace has $v_\alpha\exp((2+4c_*|J_\alpha|)v_\alpha)\le e_\alpha^{1/4}$. Fixed negative powers and logarithms may be used only when a core, a failure or an exponentially small cost is already present. They can be paid for, respectively, from the second allotment of $A$, from one quarter of the failure cost, or from the difference between the fourth root and the eighth root for one chain. After taking $P_0>2D+20$, all these requirements hold simultaneously once $H$ is sufficiently large.

Hence, dropping the surplus positive terms, the integral of a selection has the following conservative upper bound, where $\kappa_1>0$ may be taken $\le\kappa$ and $\kappa_2=\eta_0 c_f^2/4$:
$$
 C_L(1+S)^D\prod_i a_i\prod_\alpha e_\alpha^{1/8}
 e^{-\kappa_1 p^2s-\kappa_2 p^2 n/b_0}
 e^{-2\kappa Bt'\sum_{D'}r'_E}\,{\cal C}.                              \tag{K11}
$$
Here $a_i$ are the respective deterministic costs of the ordinary and old labels, and $\mathcal C$ denotes the curvature factor available in the next section, equal to one when it is not needed. Indeed $4\kappa BA\ge2\kappa p^2s$. A single comparison carries in addition the parameter $E$ or one old difference, and no tree sum has been performed at this point. When the selection contains no exceptional term, we use the ordinary estimate or the special proof for isolated terms. Half of the $s$ cost serves for counting and power losses. The other half allows the weights to be multiplied by $e^{2p^{3/10}|D'|}$ from the start, because $|D'|\le s$. This factor is restored only once, at the final nonempty label. All covering corrections in hit sums follow this rule, and (K9) is not invoked again.

## 5 Two additional caps and the single difference

Let $F_0=0,\ F_{h+1}=F_h+c_{\rm cur}\sqrt\beta\,p_j$ with $0<c_{\rm cur}<\kappa\pi/4$ fixed. For any covering label $\ell$ let $\mathcal K_\ell$ be the event "some edge of its inventory borders a plaquette with $dk\ne0$". This reading includes all adjacent lattice edges. We prove that one step preserves
$$
 k^F_\ell{\bf1}_{\mathcal K_\ell}=0,\qquad
 \sup_x\sum_{\ell:x\in P_\ell}e^{64s_\ell}
       \|k^B_\ell{\bf1}_{\mathcal K_\ell}\|_\infty
       \le\omega_j e^{-F_h}.                                         \tag{K12}
$$
At the initial level the reference side is checked directly, and for the heat loop this is the ordinary covering cap.

Consider a given forced output edge bordering a nonflat plaquette. This edge is an actual output seed, and the four blocks, the four-block corner and the relevant defaults lie in the same $50M$ core. By §1 there is at least one local nonflat fine plaquette. Take a fine witness with $|u|\ge P/4$. It necessarily lies in $I$, and its unique old owner has indeed been selected. If some configuration has no such owner, the actual inventory test already gives zero. The old owner intersects this core. On the reference side this component is zero term by term. On the heat-loop side use the restricted hit sum of (K12) for the old owner, and from the current (K11) take separately $\mathcal C=e^{-c_{\rm cur}\sqrt\beta p_j}$, which is guaranteed by (K9). If different integration points, or the fields in the supremum, need different witnesses, we may first bound by the sum of the indicators of all possible witness owners, or choose the first one in a fixed order. For each old label we use only the supremum for "some edge borders". The number of tagged choices is at most a fixed power of the total load times $C_LM^D$, or it is paid for by a tree sum with one formal variable. After regrouping every nonempty inventory is a union of original nonempty inventories, and the forbidden background, the corrections and the bounded resetting do not delete original owners. Hence this term leaves $e^{-F_{h+1}}$ on any new component producing this restriction, and the rest still carries the ordinary covering cost. These are the two one-sided induction chains of (K12).

The comparison difference is estimated separately. If there is actual local fine curvature, we first make the one-sided heat-loop estimate on this branch of the original integral, where the reference value is zero. The old restricted tag gives $e^{-F_h}\le L^{-h}$, because $c_{\rm cur}\sqrt\beta\inf_j p_j\ge\log L$. For $h=0$ take one. There is no need to claim an old difference cap at the same time or to claim $e^{-F_h}$ a second time. This applies equally to components with fine curvature and without an output list. The derivatives needed for an empty inventory are paid for by the one-sided eighth order of the heat loop. If the difference arises only because some other component has curvature, this cost is not borrowed here. Without local fine curvature the residual phase of (K1) is one term by term, and in a fixed sheet we can tag only once, along the free path or in the telescoping of explicit old differences. The classification by curvature takes place before the background logarithm is taken, the coefficients are collected and the low orders are cancelled. It is not applied retroactively at the end to two numbers already combined. Each regrouping propagates the ordinary, restricted and explicit-difference estimates separately. An old tag in the restricted computation is never multiplied by a tag in the difference computation. Consequently $\theta$ may be arbitrarily large, and after changing $LT\theta$ we still pay the cost of the difference from restoring the clipping only for the **newly extracted** real linear coefficients.

## 6 Local charts, the prediction statement and the actual affine rows

With the fixed initial choices and the common lift of §1, let $[x]$ be the block containing the exterior site $x$ and $T_x=q'_{[x]}$. Using the three-dimensional ambient coordinate $\xi_x$ and the physical relative real coordinate $v_x$, write
$$
 u_x=\operatorname{pr}_{T_x^\perp}\xi_x,\quad
 z_x=T_x\cdot\xi_x,\quad q_x=\operatorname{Exp}_{T_x}u_x,\quad
 w_x=Tw'_{[x]}+v_x,\qquad
 (\xi,v)=\mu+gZ .
$$
Here $Z_x$ has four real components in total. The real observation rows and real gradient rows are both multiplied by $\sqrt\chi$, so the precision of their real coordinates contains $\chi$. For a prediction with superscript $0$ take $Z=0$. $r_e$ is the combined Euclidean norm of the transported chord and the real increment. $\eta_Y$ consists of the chord and the real difference between the observation target and the input mean, where the real difference is taken in input units before reduction. Let $D_e$ be the matrix of exterior columns of the selected affine rows, $F$ its constant part and $r_s=D_e\mu+F$.

**Local lemma.** Let $b_M=C_L M^D(t^2+t e^{-c_L M})$. The mean is computed with the actual column windows with holes. For every exterior site, uniformly in all frozen variables, $|\mu_x|\le C_L M^Dt$. For a single fine edge, a single block or a single selected row with anchor at distance $>5M$ from the seeds, together with its short reads,
$$
 |\mu_x|\le Ct+b_M,\quad |T_x\cdot\mu_x^q|\le b_M,\quad
 r_e^0\le Ct/L+b_M,\quad |\eta_Y^0|\le Ct+b_M,\quad |r_{s,i}|\le b_M . \tag{K13}
$$
Here $r_{s,i}$ is the entire affine residual and contains no Gaussian sample. The unassigned stationary rows actually used are at distance $>8M$ from the seeds, and the unassigned default factors at distance $>14M$. Global angular chart failures are allowed also next to holes. When for a single difference we take
$\epsilon=L^{-h}+|\lambda|/J$,
the smooth vectors of the prediction and the residuals satisfy corresponding difference estimates, see §7.3. For any $n$ **original** failures, including closed supports of derivatives, the joint Gaussian probability satisfies
$$
 {\mathbb P}(\mathcal E)\le
 \exp(-c_Lp^2n/M^d) \tag{K14}
$$
where $d$ is fixed. §4 explains how this estimate is used when normal terms, ratios and transport scores occur simultaneously.

**Scalar input.** For the prediction only, we use the following scalar conclusions of Appendix D §§1–5. On the infinite covering lattice write $X=A d,\ X'=A'd'$, let $\mathcal M$ denote the $M$ of the positive completion, and let $\mathcal P=P_h$ denote the conditional prediction, not to be confused with the period $P$. For each of the two shapes,
$$
 \mathcal M X'=(X\mathcal P,\,I-Q\mathcal P),\quad
 \mathcal P 1=1,\quad
 \sup_x\sum_Y e^{c|Y-[x]|}|\nabla_f^k\mathcal P(x,Y)|
       \le C_k L^{-k},\qquad 0\le k\le2 . \tag{K15}
$$
The first identity follows from Appendix D (D12), using the edge intertwining identity for the first component and $K'=I-Q\mathcal P$ for the second. Multiplying all rows of the real coordinate by $\sqrt\chi$ does not change the conditional prediction. $A,A',\mathcal M$ have exponential row and column moments. The actual truncated operators carry a subscript $s$, and their difference from the full operators is $C_Le^{-c_L M}$ in row and column moments with a slightly smaller exponent. For the same stencil, the single differences of the kernels and of the truncation errors each carry a further factor $C_L\epsilon$. This follows from Appendix D, analyticity in the shape and the shape difference $O(|\lambda|/J)$, taking $L\ge A$ in (D3). For history zero the two initial data can be extended by zero in the space of the union of the rows, and then $\epsilon\ge1$. We have not used any free identity on a nonflat full torus.

### 6.1 Cutoffs and hard protections

Let $C_{a,b}(x)=\psi((|x|^2-a^2)/(b^2-a^2))$, where $\psi$ is smooth with values in $[0,1]$, equal to one on $(-\infty,0]$ and to zero on $[1,\infty)$. In the first round open $G+(1-G)$ on each edge and each block, with
$$
 G_e=C_{t/4,t/2}(r_e),\qquad G_Y=C_{Wt,2Wt}(\eta_Y).
$$
All cutoffs use physical lengths, not multiplied by $\sqrt\chi$.

Suppose that the interior edge defaults and the observation default of a whole block are all retained. Two sites of the block are joined by at most $2L$ steps with $r_e\le t/2$ at each step, so the spherical chord and the real difference are each $\le Lt$ and $|Qq|\ge1-Lt>3/4$. By the observation default and since $Q$ is nonnegative and normalized,
$$
 |q_x-T_x|\le(2L+2W)t,\qquad |v_x|\le(L+2W)t .
$$
In the principal-angle chart use $|u|=2\arcsin(|q-T_x|/2)$. Take $a=K_{L,W} t$. First require $K_{L,W}\ge100(1+L+W)$. In §8 it is further enlarged according to the prediction constants, and at the end $H$ is chosen so that $8a<\pi/4$. The above relative quantities $|u|,|v|$ are both smaller than $a/4$. These conclusions still hold on the closed supports of the derivatives of the smooth cutoffs, because the supports of the defaults and of their derivatives lie in $r_e\le t/2$ and $|\eta_Y|\le2Wt$, respectively. In the initial full product every exterior block has these defaults. So do the whole blocks read by selected and grouped rows, since all the defaults they need lie within $14M$. The grouped defaults next to the outermost ring may themselves lack other associated defaults, and for them we use the following attached protections.

* Multiply each exterior site by an additional global chart factor $G_x^{\rm ch}=C_{\pi/4,\pi/3}(u_x)$, extended by zero outside the original principal-angle domain, which extends the tangent plane to the whole plane. Apart from constants, for the spherical Jacobian use $\operatorname{sinc}(|C_{2a,4a}(u_x)u_x|)$. The former can be opened as one plus a failure, while the latter opens only ordinary increments.
* At exterior sites of the core, of grouped defaults, of old coverings and of other hard reads attach
$H_x=C_{\pi/2,3\pi/4}(u_x)C_{a,2a}(u_x)C_{a,2a}(v_x)$. For optional hard exponentials use $1+(\prod H_x)(e^V-1)$. Each forced hard term is used as a whole together with its protection, and the whole term is extended by zero where the protection is zero. $H_x$ is not opened separately. In the affine constants of the selected rows use $C_{a,2a}(u)u$ and $C_{a,2a}(v)v$ at frozen sites, and extend the frozen principal logarithm by zero beyond this chart. The actual energy in the true frozen integral still uses the true physical quantities.
* For an ungrouped edge or observation default first attach $C_{a,2a}(u_x)C_{a,2a}(v_x)$ for all exterior sites actually read. In this support compute $\widetilde G$ from the true $q,w$ and the normalized mean, and extend it by zero outside the support. Then open it as $1+(\widetilde G-1)$. The normalization has no singularity, because all $T_x$ in one block are equal in the same sheet, so $|Qq|\ge1-2a$.
* For an ungrouped selected row let $L_i$ be the physical half square in the small chart plus the auxiliary normal half square, and let $A_i$ be the extracted affine half square. Use $A_i+\chi_i(L_i-A_i)$, where $\chi_i$ is $\prod C_{a,2a}(u_x)C_{a,2a}(v_x)$ over the reading sites and the normal variable is not clipped. When other local defect rows need an extension, we likewise clip only the complete difference. For a distant old graph use $C_{t/2,3t/4}(r_e)$ on each edge read and retain the original path. An old graph that reaches into the $14M$ range is still treated as a hard term.

The above modifications are exact before the second round of opening. Where the original full sector is nonzero, all plateaus are one or keep the original value. Conversely, if the modified unexpanded product is nonzero, then every exterior site is in the global principal-angle chart, and every interior edge and every observation of an exterior block satisfies its actual default constraint. The nonvanishing of the new defaults itself guarantees that we are in the true sheet in which these constraints are computed. Applying the path bound within a block again gives $|u|,|v|<a/4$, so all attached protections and clippings return to their original values. The places where frozen angles are used are treated in the same way. This converse step excludes extra preimages under the exponential map and additional samples created by the truncation.

### 6.2 Affine rows and local inverses

In the common lift of each selected row, denote the block replication operator by $\mathcal J y(x)=y_{[x]}$, with $Q\mathcal J=I$. Locally take $V=q'$ or $V=Tw'$. In a fitted sheet one common constant may first be subtracted from the real data. By (K4) the physical row is $R=(X_{\rm phys}-\nu,Y_{\rm phys}-\omega)$, where $(\nu,\omega)=\mathcal M_s \zeta$. On all the reads of a selected row the output is unmarked, so $\zeta=X'_sV$, $X_s=A_s d$, $X_s'=A_s'd'$. When the input relative angles and relative real quantities are all zero, the observation row is $Y_{\rm phys}=0$. Hence
$$
 R_s^0(V)=\binom{X_s\mathcal J V}{0}-\mathcal M_s X_s'V,\qquad
 D_s=\binom{X_s}{-Q}. \tag{K16}
$$
For real coordinate rows the right-hand side and $D_s$ are both multiplied in addition by $\sqrt\chi$. Spherical rows act on each of the three ambient components. For each row with index $i$ take an output reference $T_i$ in its reading region. In a symmetric tie average the corresponding projections and retain all references. Let $\mathcal R_i$ be this orthogonal projection onto the tangent plane or its average, and the identity on real coordinate rows. The constant $F_i$ is $\mathcal R_i R^0_{s,i}(V)$ plus the value of $D_s$ acting in the frozen columns on the clipped angles or real differences. When we write this back in the original sheets, the spherical columns are transported by the sign from the sheet of the site to the sheet of the row, and all constant terms are also written in the sheet of the row. Only for an extension to the full domain, if needed, may each coarse edge increment read in (K16) be multiplied by $C_{5t',6t'}(r'_E)$, which is one on the original support and on the $4t'$ extension. Since the replicated field has zero difference inside a block and only one coarse edge difference across blocks, both terms of (K16) need only increments, with no bare real root and no $P k$.

The row projection here and its normal error have already been estimated in §2.4. Put $\rho=\lfloor M/K\rfloor$. The column windows and estimates of §4 read
$$
 (\Pi_u)_{yx}=\mathbf1_{y\in\Omega_x}
       [(\mathcal A[\Omega_x]+uI)^{-1}]_{yx},\quad
 E_u=(\mathcal A+uI)\Pi_u-I,\qquad u\ge0 .
$$
In the next formula the exponent is a sufficiently small fixed $c_L>0$, and the norm is the larger of the absolute exponential row and column sums.
$$
 \|\Pi_u\|_{\exp}\le C_L/(1+u),\qquad
 \|E_u\|_{\exp}\le C_Le^{-c_LM}/(1+u). \tag{K17}
$$
At the same geometry, for the difference of inverses of principal submatrices use $G_1-G_2=G_1(\mathcal A_2-\mathcal A_1)G_2$. Inside the window the difference of the residuals is still zero, and outside the window we split the difference of the product. Hence the differences of both expressions carry a further factor $C_L\epsilon$. This step does not require the holes to have regular shape.

Set $\Pi=\Pi_0$, $C_s=(\Pi+\Pi^*)/2$, $\mu=-\Pi^*D_e^*F$. The identity $\Pi-\mathcal A^{-1}=\mathcal A^{-1}E_0$ shows that $C_s$ and all its principal marginals are uniformly positive definite and bounded. On the full domain $F$ reads only clipped frozen relative quantities, increments and bounded projections, so $\|F\|_\infty\le C_L M^Dt$. By (K17) we obtain on the full domain $|\mu_x|\le C_L M^Dt$ and the difference bound $C_L M^Dt\epsilon$. In particular, the estimate near holes does not need the three far-region bounds in (K13).

## 7 Derivation of the prediction from the actual column windows

### 7.1 A trial solution in one local chart

Fix one object to be estimated in (K13). Take a rectangle $\mathcal B$ of whole blocks containing the sites it reads, the $\Omega_x$ of these sites, all rows touching the windows, and all inputs, outputs and transport paths of these rows. Uniformly, we may add to the reads the smallest rectangle of the whole blocks met by the fine-lattice square box of radius $M/20$ around the anchor, including all coarse edges and unmarked answers in the rectangle. By the short composition budget and for $H$ sufficiently large, this rectangle together with the filled corners has radius $<M/4$. It contains no frozen site and no seed. If we are only defining the local smooth extension for an empty inventory, we take $r'_E<4t'$ on this rectangle, and these additional reads are still within the support of §8.

In the common lift choose a central block $O$, put $e=q'_O$, and represent the data by
$$
 y_Y^q=\operatorname{pr}_{e^\perp}q'_Y,\qquad
 y_Y^w=T(w'_Y-w'_O),
$$
with the lifted values on the right. Adjacent differences are $\le Ct$ and $|q'_Y-e|+|y_Y^w|\le Ct|Y-O|_1$. Extend $y$ to the infinite coarse lattice by clipping each coordinate to the nearest position in the rectangle, that is, $y(Y)=y(\operatorname{clip}_{\mathcal B}Y)$. This map is $1$-Lipschitz for the lattice distance, so after the extension adjacent differences are still $\le Ct$ and $\sup|y|\le C_L Mt$. This is an extension for estimating the trial solution, and no distant real value or integer is fed into any infinite row. On the sphere,
$q'_Y=e+y_Y^q-\frac12|q'_Y-e|^2e$.

For the two scalar kernels separately set $b=(\mathcal P-\mathcal J)y$. The spherical $b$ lies in the fixed $e^\perp$. By the preservation of constants and the weighted row sums in (K15),
$$
 |b_x|\le \sum_Y|\mathcal P(x,Y)|\,Ct|Y-[x]|_1\le Ct,\qquad
 |d_f\mathcal P y(x)|
 \le \sum_Y|d_f\mathcal P(x,Y)|\,Ct|Y-[x]|_1\le Ct/L . \tag{K18}
$$
The second bound holds for all fine edges, including edges crossing between blocks. This fine-difference gain cannot be claimed for the replicated field $\mathcal J y$ alone. The same $C$ here works for all $L$, and we have not estimated the leading term by an unweighted maximum over a radius $O(M)$.

Let $D_\infty=(X,-Q)^{\mathsf t}$ denote vertical stacking. In real coordinate rows the next formula is multiplied as a whole by $\sqrt\chi$. Substituting (K15) gives directly
$$
 \begin{aligned}
 F^{\rm lin}(y)
 &=\binom{X\mathcal J y}{0}-\mathcal M X'y\\
 &=\binom{X(\mathcal J-\mathcal P)y}{-(I-Q\mathcal P)y}
   =-D_\infty b .
 \end{aligned} \tag{K19}
$$
Hence the normal component of the full-kernel linearized solution is exactly zero, and the real coordinate also solves the **observation and gradient** equations simultaneously. This is where the two terms $\nu,\omega$ are used. If the square were completed only for $X,Y$, the last equality in (K19) would not hold.

A row $i$ touching any $\Omega_x$ has no frozen columns, and the finite reads of all these rows lie in the rectangle. Replacing the spherical $V$ in (K16) by $e+y^q$ makes a difference of only $C_L M^D t^2$, and the constant vector is cancelled exactly by the two differences. By §2.4 the discrepancy due to the projection $\mathcal R_i$ is also at most this quantity. Real coordinate rows have neither of these two errors. The remaining explicit truncation difference is
$$
 \binom{(X_s-X)\mathcal J y}{0}
 -(\mathcal M_s-\mathcal M)X_s'y
 -\mathcal M(X_s'-X')y+(D_s-D_\infty)b .
$$
By Appendix D and (K18) each term is at most $C_L M^Dt e^{-c_LM}$. Combined with (K19), on these rows
$$
 |F_i+(D_e b)_i|\le b_M . \tag{K20}
$$
The normalized real weights are inserted according to the above convention. All spherical identities are first computed in the same sheet, and the return to the original sheets, site by site and row by row, only multiplies by signs.

### 7.2 From the trial solution to the mean with holes

Return the trial solution $b$ to the original sheets inside the rectangle and set it to zero at all exterior sites outside the rectangle. We still have $\|b\|_\infty\le Ct$, and (K20) is no longer assumed for rows outside the rectangle. For the reading site $x$ to be estimated we have the exact identity
$$
 \mu_x-b_x
 =-\big[\Pi^*D_e^*(F+D_e b)\big]_x
    +\big[E_0^* b\big]_x . \tag{K21}
$$
Indeed, $\Pi^*\mathcal A-I=(\mathcal A\Pi-I)^*$. The first term sees only rows touching $\Omega_x$ and by (K20), (K17) is bounded by $C_L b_M$. The second term is bounded by $C_L t e^{-c_LM}$ by (K17). Increasing the constant in $b_M$ gives $\mu_x=b_x+O(b_M)$. Here we need neither replace the computational mean with holes by the true inverse on the full torus nor compare two sets of frozen variables. Every row and site needed uses the same $\mathcal B$ and the same trial solution, so applying (K20) once more on the original row to be estimated gives $|r_{s,i}|\le b_M$.

Since $b_x^q\perp e$, $|T_x\cdot b_x^q|\le |T_x-e|\,|b_x^q|\le C_L M t^2$. Substituting back on the sphere and in the real variable gives, respectively,
$$
 q_x^0=e+(\mathcal P_q y^q)(x)+O(b_M),\qquad
 w_x^0=Tw'_O+(\mathcal P_w y^w)(x)+O(b_M). \tag{K22}
$$
This gives the normal and fine edge conclusions of (K13). The chord and the real difference from the prediction at any site of a block to the block reference are controlled by $|\mu_x|$. Since $Q$ is nonnegative and normalized, the modulus of the spherical mean is $\ge1-Ct-b_M$, and the normalization map has a uniformly bounded Lipschitz constant there. Hence $|\eta_Y^0|\le Ct+b_M$. Equivalently, the leading term of the observation is $(I-Q\mathcal P)y=-Qb$. This completes the proof of (K13).

### 7.3 Differentiation and comparison

Fix the sheets, the inventory and the open or closed states. For an empty output inventory take independent rotation fields and real translation directions with coarse direction bound $t'(1+\operatorname{dist}(Y,o))^8$. For a nonempty inventory we do not differentiate in the output fields. For the smooth part of a single parameter difference use seven output derivatives, and otherwise eight. Below, $\Lambda_0$ may be taken as the maximum of $(1+\operatorname{dist}(Y,o))^8$ over all coarse sites read. Passing to the original output record loses at most a fixed multiple of $(1+M(1+S))^8$, where $S$ is the total load of the record.

1. At a given field, $e$ and the real reference constant of §7.1 can be fixed at their values at the base point before local differentiation. The spherical identity $e\cdot(V-e)=-|V-e|^2/2$ still holds in this neighborhood. One derivative of positive order falling on $V$ gives $O(t'\Lambda_0)$, and $k$ successive ones give $O_k((t'\Lambda_0)^k)$. The value of $V-e$ is $O_L(Mt)$, so after $k$ derivatives the quadratic difference in (K20) is still $\le C_L M^D t^2\Lambda_0^k$. The projection loss can be handled directly by differentiating as a product the difference of the squares of the two chords in §2.4. The position clipping to $\mathcal B$ is a linear replication, so the derivatives of the kernel truncation error are $\le C_L M^D t e^{-c_L M}\Lambda_0^k$. In (K21), $\Pi,D_e,E_0$ are fixed for these directions, so the remainder is still $\le b_M\Lambda_0^k$, and (K22) follows in the same way. If the reference is allowed to vary with the field, one also only has to differentiate the same quadratic product term by term. When in §2.4 the principal logarithm and the clipping are taken at fixed physical sites, the $k$-th derivative of $C_{a,2a}(x)x$ is at most $C_k a^{1-k}$, and the $t$ factors of the derivatives in exterior directions cancel the corresponding negative powers. At exterior sites with fixed $Z$, smallness of the angle itself does not constrain the normal variable, and a separate polynomial must be recorded in §4. Throughout, we differentiate identities and the product expressions of the remainders. We do not differentiate upper bounds on moduli.
2. The values and the main derivatives in (K18) need not cost $M^D$. For example, for $k=1$, since the position clipping does not increase distances,
$$
 \sum_Y|\nabla_f^r\mathcal P(x,Y)|\,|\dot y_Y|
 \le C t' L^{-r}(1+\operatorname{dist}([x],o))^8,\qquad 0\le r\le 2 .
$$
Here the reference at the base point is fixed and $\dot y_Y$ is the coarse directional derivative. Since $|\dot y_Y|\le C t'(1+\operatorname{dist}([x],o))^8(1+|Y-[x]|)^8$, (K15) applies directly. In the case of the zeroth-order fine difference, $b$ has in addition the derivative of the replicated field, whose cost is of the same order. For a complete polynomial packet with two sites or small load take one flat good graph containing all the windows needed, fill the rectangle uniformly and clip positions only once, provided only that the graph has a common lift and its filling still lies in the prescribed output domain. For long paths we do not assume that such a filling is possible, and use the actual lifts window by window and the original transport paths. For $k\ge2$ each main field term itself also already has at least two factors $t'$.
3. For $h\ge1$ take the continuous free kernel path of Appendix D §§2–5. At every point of the path (K15) and (K19) hold exactly. The first path derivative of the kernels carries a further factor $C_L\epsilon$ in the same row and column moments, truncation differences and (K17), we have $|\dot g|\le Cg\epsilon$, and the geometry, $T$, the real units and the current sheets do not change. Differentiate in the zero identity of (K19), and then apply the product rule separately to the four truncation differences of (K20) and to the quadratic terms. This gives the corresponding bounds with a factor $C_L\epsilon$. In (K21), $\dot\Pi^*$ multiplies a residual that is already small and $\dot E_0$ is still exponentially small, so the remainder is still $C_L\epsilon\,b_M$, and normalized derivatives are multiplied in addition by the above position weight. On the full domain $|\dot\mu_x|\le C_L M^Dt\epsilon$ and $\|\dot C_s\|\le C_L\epsilon$. For $h=0$ the two endpoints can be estimated separately, each as a single trajectory. For any history, if $\mu,g,C_s$ are interpolated linearly only in the failure estimates, one can also take the convex combination of the leading terms of (K22) at the two endpoints, and substitution into the exponential chart adds only $O_L(M^Dt^2)$. One cannot assert (K20) by multiplying the three quantities $D_e,F,\mu$ after arbitrary linear interpolation.
4. In deriving the difference estimates we use the smooth vector form of (K22) for chords, real differences and observations, and take moduli only for the final decision. Signs, curvature and integers remain fixed, and the mask thresholds do not involve the shapes or $g$. Hence there is no differentiation at jumps of the actual output marks, and the reduction function of the real lift is not treated as a differentiable function.

## 8 Failure positions and complete reading sets

### 8.1 Physical reading sites and geometric queries are recorded separately

For each letter we record separately the random coordinates that must enter the Gaussian marginal and the complete support used to compute coefficients, geometry and states. In the following table $I$ lists only the former. Recording by sites means taking all four real components at the site. Redundancy is allowed.

| Original factor | Random reading sites $I$ | Other direct reads |
|---|---|---|
| Ungrouped $\widetilde G_e-1$ | the two endpoints $x,y$ of the fine edge | the one or two blocks containing it, the fitted integer and the seam, the attached alignment cutoffs |
| Ungrouped $\widetilde G_Y-1$ | the $L^2$ sites of the whole block $Y$ | the block tree, the target, $Q$, the normalization branch, the real noise, the alignment cutoffs |
| $G_x^{\rm ch}-1$ | the single site $x$ | the target and the angular chart, allowed next to holes |
| Normal tail of an ungrouped residual | $I_i$, containing all endpoints of the actual stencil of the row and the protection sites, and the whole block for an observation | all references, transport paths, clipping and row selection tests, the computational stacking of the row |
| Single-site Jacobian, if its tail is split off separately | the single site $x$ | as for the global chart factor |

For all these sites $x$ and for general factors we make the following further completions.

* Record $T_x,Tw'_{[x]}$ and the full column window $\Omega_x$ generating $\mu_x$. The construction of $\mathcal A[\Omega_x]$ and $(D_e^*F)[\Omega_x]$ requires all rows touching the window, including the coefficients of rows crossing the window, frozen columns, clipping references, transport paths, fitted sheets and row selection answers. To form $C_s[I,I]$ also record the forward and reverse column windows of every reading site, that is, the windows of both ends of every possible pairing. The absence and the presence of sites in a window each require seed queries out to $3M+O(L)$. Record the coarse edges of the local rectangle of §7.1 and the positive and negative answers needed for the $5M,8M,14M$ assignment decisions. All these short queries lie in the $20M$ thickening of the actual reading positions, since the widest requires $14M+3M+M/4+O(L)<20M$.
* For a core, record all seeds, the frozen blocks and trees, the actual integers and labels, the actual rows allocated to it, the subtracted affine rows, the stationary rows, the defaults and complementary cutoffs, the hole determinant corrections, the verification of old inventories and the hard protections. Its local reads all lie in the $50M$ footprint of the group. The maximality of a group is determined only by the compatibility of different footprints. For ratio and determinant chains record at each hop both ends and the corresponding windows. For an old graph record the original paths, the actual support, the masks and whether it meets the $14M$ region. It is not allowed to thicken only the anchor of a long record.
* The separation of Gaussian marginals uses the finite-range $N(0,C_s)$. When two complete supports are separated, all distances of pairs across the groups exceed the column window radius, so the cross-covariance is exactly zero. Deleting the data of the other group does not change any positive or negative answer or any matrix entry in the windows of the group retained. In a definition using only local data, the remaining blocks, sheet signs and exterior tests can be completed arbitrarily outside the windows read in order to verify the positive spectral bound. The tree rule is kept within blocks, and the proof with the interior direct edges and $Q$ remains valid verbatim. This completion is not allowed to change recorded rows crossing the windows, and no globally legitimate covering has to be constructed. The true inverse $\mathcal A^{-1}$ does not in general have this separation property, and it does not serve as the reference law for the integrals over components.

### 8.2 Failure certificates by type

By (K13), first choose $W$ larger than eight times the constant of the leading observation term and satisfying the absorption requirement for the core, and $L$ so large that the leading fine edge term is $\le t/32$. Also take $K_{L,W}$ larger than sixteen times the constant of the leading term of the mean. Choose $H$ last, so that $b_M\le t/32$ and the upper bound on the mean over the full domain is $\le\pi/16$. Since the constants of the leading terms are independent of $W$ and of sufficiently large $L$, this order is consistent. In the far region
$$
 r_e^0\le t/16,\qquad |\eta_Y^0|\le Wt/4,\qquad
 |\mu_x^q|+|\mu_x^w|<a/4
$$
(for which $K_{L,W}$ may be increased by a fixed amount). In what follows, for any $|s|\le1$, substitute $s g Z_x$ at all reading sites simultaneously. If $\max_I|Z_x|\le c_Lp$, the tangent angle and the relative real coordinate at each site each change by at most $C c_Lt$. The angular derivative of the spherical exponential map in this small chart has norm $\le1$, as seen from the radial derivative $1$ and the transverse derivative $\sin |u|/|u|$. Decreasing $0<c_L<1/2$ uniformly gives the following strict plateaus.

1. **Fine edges.** Both endpoints stay in $|u|,|v|<a/2$. By the triangle inequality and since transport is an isometry, the combined norm changes by $\le 2\sqrt2\,C c_Lt$. Hence $r_e<t/8<t/4$, and all attached protections and $G_e$ are one. In the common lift the real increment is exactly $T u'_E+v_y-v_x$ (across blocks) or $v_y-v_x$ (within a block). Because $P=TP'$, this formula also holds across the seam.
2. **Observations.** If all reading sites of the whole block satisfy the upper bound, the alignment holds at every site, the modulus of $Qq$ is always $>3/4$, and the differences between the two $Q$ means are each $\le C c_Lt$. After normalization the difference is at most $4C c_Lt$, and including the real coordinate we still have $|\eta_Y|<Wt/2<Wt$. Hence the normalization branch, $G_Y$ and its attached protections all lie on a fixed plateau.
3. **The global chart.** At any exterior site, even immediately adjacent to a frozen block, $|u_x|\le|\mu_x|+g|Z_x|$. A global chart failure requires $|u_x|\ge\pi/4$, so $g|Z_x|\ge3\pi/16$. This is stronger than $|Z_x|\ge c_Lp$ and does not use the far-region conclusions. Near holes $H_x$ is not opened separately into a failure. The smooth small-angle extension of the Jacobian opens only ordinary increments. If its tail is split off separately according to $Z$, use the next item.
4. **Normal tails.** Use $\rho_i(Z)=\prod_{x\in I_i}C_{p,2p}(Z_x)$ to divide $e^V-1$ for an ungrouped residual into $\rho_i(e^V-1)$ and $(1-\rho_i)(e^V-1)$. The latter requires some $|Z_x|\ge p$. This item tests $Z$ and does not require deducing an angular chart failure from the unbounded normal variable $z_x$.
5. **Removal of plateaus for old graphs and short terms.** Apply item 1 to each edge read by a distant old graph. Even if the label is winding, the test is made only in the small chart containing the single edge. On the entire contraction segment $|s|\le1$ we have $r_e<t/8$, so $C_{t/2,3t/4}$ and the alignment plateaus at the sites are identically one and their derivatives of positive order are zero. For isolated terms with the guards removed, or for short graphs of finite order, one may use separately $\prod_{x\in I} C_{c_Lp/2,c_Lp}(Z_x)$. Its complement has probability $\le C_L |I|e^{-c'_L p^2}$, by the single-site Gaussian tail and the union bound. This cost is used only for that term, and arbitrarily many overlapping old labels may not be counted repeatedly as the $n$ failures below.

The strict plateaus persist in a common neighborhood of the parameters, the angles and the reading sites. All smooth derivatives of a function vanishing on an open set also vanish there, so the **closed supports** of the failures and their mixed derivatives are all contained in $\{\max_I|Z_x|\ge c_Lp\}$, taking the smallest of all the margins. After the transport for hard reads, what is tested in the new integration variables is the original $Z$ corresponding to that point. On the preimage of the above open set the composite function is still identically zero, and the transport scores do not extend the failure support into the open set either. Along the comparison path this certificate is used parameter by parameter, and the same witness site need not be fixed for different parameters.

Within one expansion each of the first four types in the table occurs at most once per anchor and row index. For the computation of the coordinate multiplicities and the joint exponential moment see §4. Taking only the failure projections in the common tilt before (K11) proves (K14), where we may take $d=2$.
