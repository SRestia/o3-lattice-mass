# Appendix E. Initial data, the full array and the eight slots for spherical heat strips

[Back to the main text](main.md) · [A. Canonical slots and contraction](appendix-A.md) · [B. Finite tori and bulk coefficients](appendix-B.md) · [C. Integration and regrouping](appendix-C.md) · [D. Free kernels](appendix-D.md)

This appendix establishes the local representation of the initial heat-loop data and its initial distance from the flat reference. The method follows the finite-range decomposition of [O4] §8. For the sphere we take a three-dimensional rotational driver together with a one-dimensional real driver. The stabilizer and its bridge must be retained, and we derive the endpoint density and the tangent covariance directly here. The regrouping of coverings, the finite-torus correspondence and the free-kernel recursion are treated in Appendices C, B and D, respectively. The proof for the initial data does not use the subsequent contraction.

## 1 Parameters, drivers and endpoints

Take $J=H_N,\ M=\lceil\log^2 J\rceil,\ p=(\log J)^{P_0},\ t=p/\sqrt J,\ R=R_N=\sqrt{\beta/J},\ z=Rv,\ P=\pi R$. In this appendix $g=b^{-1/2}$ and $\sigma=\sqrt r\,g$, and $\sigma_*$ denotes the slot path exponent. The initial values $b/J,c_i/J$ need only lie in a fixed positive compact range covering the admissible interval, and $\beta/J$ is close to one by the choice of scales. We take $r$ in a compact range near one and in a slightly wider neighborhood, where the slightly wider neighborhood is also chosen with $\sup r<\pi/2$, and choose $\delta$ uniformly so that $4r^2/\pi^2<\delta<1$. Once the shooting radius is fixed, taking $H$ large places the parameters in this range. The constant $C$ depends only on these ranges and on the prescribed geometry, the finite order of differentiation and the like. The constant $C_L$ may also depend on the fixed $L$. Neither grows with the shooting radius. $D$ denotes a fixed power produced by finitely many operations, and $\mathcal P$ denotes a fixed polynomial in $M,p,1+s$, where $s$ is the recorded load. Take a common large number $K$ and $N_e=\lfloor M/(KL^2)\rfloor,\ S=\lfloor M/(8K)\rfloor$. These degrees leave a fixed number of lattice cells in reserve for endpoints, adjacency and transport. The combined range of one short operation is $<M/100$.

### 1.1 Dyadic tails and the joint lift

Take $\nu=3/8,\ \nu'=7/16,\ m_0=8$, or any $1/3<\nu<\nu'<1/2,\ 4m_0(\nu'-\nu)>1$. For a four-dimensional Brownian motion $X$ and a dyadic interval $I=[a,b']$ of length $h$, write $x_I=X_{b'}-X_a,\ \mathbb X_I^{ij}=\int_I (X^i-X_a^i)\circ dX^j$, with the Hilbert–Schmidt norm at the second level. Define
$$
 N(X)^{4m_0}=\sum_{n\ge0}2^{4m_0\nu n}\sum_{I\in\mathcal D_n}
              (|x_I|^{4m_0}+|\mathbb X_I|^{2m_0}).
$$
At the first level $\Pr(|x_I|\ge u\sqrt h)\le C e^{-cu^2}$. At the second level the diagonal entries are $(x_I^i)^2/2$, and the off-diagonal Itô sum is a centered Gaussian quadratic form. By isometry its variance is at most $h^2/2$. Orthogonal diagonalization of finite approximations gives $\sum \lambda_a(Z_a^2-1)$ with $2\sum\lambda_a^2\le h^2$. When $2|v\lambda_a|\le 1/2$, the logarithmic moment generating function satisfies
$$
 \tfrac12\sum_a[-2v\lambda_a-\log(1-2v\lambda_a)]
       \le 2v^2\sum\lambda_a^2 .
$$
Taking $|v|=1/(4h)$ with both signs and applying Fatou's lemma along an almost surely convergent subsequence of the mean-square convergent sequence, we obtain $\Pr(|\mathbb X_I|\ge u^2h)\le C e^{-cu^2}$. Let $A$ be the supremum of $2^{\nu'n}(|x_I|+|\mathbb X_I|^{1/2})$ over all the intervals. For $u\ge1$,
$$
 \Pr(A>u)\le C\sum_{n\ge0}2^n e^{-cu^2 2^{(1-2\nu')n}}
             \le C' e^{-c u^2/2},\qquad
 N\le A(1-2^{1-4m_0(\nu'-\nu)})^{-1/(4m_0)}.
 \tag{E.1}
$$
In the last tail sum we split the exponent equally, using one half to keep $u^2$ and summing the other half at $u=1$. Hence there is a fixed $\epsilon_0>0$ with $\mathbb E e^{\epsilon_0 N^2}\le C$. Cover an arbitrary interval using at most two dyadic intervals at each level. The first-level sum is $\le C N|I|^\nu$, and the cross terms from concatenation at the second level do not exceed the square of this absolute sum. Both levels extend uniquely by continuity.

On intervals with $n\le k$, the area omitted by the polygonal path on the grid $2^{-k}$ is a sum of independent centered antisymmetric areas with variance $\le C2^{-n-k}$, and the first level is unchanged. When $n>k$, the interval lies inside a line segment, the first-level standard deviation is $\le\sqrt h$, and the second level is one half of the tensor square of the first-order increment. Thus (E.1) also holds for polygonal paths, and the contribution of the tail levels $n>a$ to $N^{4m_0}$ is $O(2^{-a(4m_0(\nu'-\nu)-1)})$ in every fixed finite moment. On finitely many levels the variance above and uniform high moments show that the increments at both levels converge in every fixed finite moment in their respective weighted sequence spaces. For the bridge $Z=X-sX_1$ the drift bound below gives $\mathcal N(Z)=N(Z)\le C(N(X)+|X_1|)$. The lift is given by the polygonal limit of the bridge itself and is independent of $X_1$. We may choose one common almost surely convergent subsequence of polygonal paths as a measurable realization. Below it is used only on absolutely continuous marginals on finitely many rows.

Specifically, if $dY=O\,dX+dh$, set $A_1=1+\|O\|_{C^1},\,A_2=\|h'\|_\infty,\ \epsilon_I=N(X)|I|^\nu$. At the first level the error after subtracting $O_a x_I$ is $\le C A_1|I|\epsilon_I+A_2|I|$. Substitute $y_{au}=O_u x_{au}-\int_a^u O'_v x_{av}dv+h_{au}$ into the second-level integral. Integrate the first term by parts against $(O\otimes O)d\mathbb X$, integrate the last two terms by parts once more against $O\,dX$, and integrate the rest directly against $dh$. After subtracting the frozen term,
$$
 |\mathbb Y_I-O_a^{\otimes2}\mathbb X_I|
 \le C\big[A_1^2|I|\epsilon_I^2+
 A_1 A_2 |I|\epsilon_I+A_2^2|I|^2\big].
$$
After weighting, the slowest first-level error is $O(|I|^{1-\nu})$ and the slowest second-level error is $O(|I|^{1-\nu})$. Their powers $4m_0,2m_0$, respectively, are summable level by level. In particular $N(X+h)\le C(N(X)+A_2)$. The formula is multilinear in the deterministic coefficients and contains all mixed areas. For finitely many parameter derivatives, use the original sequence norm for the frozen terms and the same summable powers for the errors. Hölder's inequality then gives fixed polynomial bounds for the derivatives of $N^{4m_0}$. Smooth random insertions are also covered as long as they have $C^1$ paths for each sample. Independence is not needed.

### 1.2 Path development and endpoint kernels

The spherical path is given by $dq=\sigma\,\circ dX^a\times q$ and the real path by $dv=\sigma\,dX^4$. To specify the radius of analyticity used, let the matrices $A_i$ act on the left and take on one interval
$S_I=1+\sum A_i x_I^i+\sum A_jA_i\mathbb X_I^{ij}$. Multiply the bridge with its multiplicative parameter, the deterministic linear term and finitely many $C^1$ insertions each by its own complex parameter. Let $\rho$ denote the sum of the absolute values of the parameters times the corresponding $N$ or derivative norms, multiplied by a dimensional constant. If $\rho |I|^\nu\le\eta$, concatenation of the left and right intervals gives $\|S_rS_l-S_I\|\le C\rho^3|I|^{3\nu}$. The difference between the iterated product and $S_I$ is at most $C_0\rho^3|I|^{3\nu}$, and the norm of the product is $\le1+C_1\rho|I|^\nu$. Take $C_1$ larger than the linear bound and $\eta$ small enough that $a=2^{1-3\nu}(1+C_1\eta)<1$. Then take $C_0>C/(1-a)$ and decrease $\eta$ as needed, so that the induction runs from the leaves to the root. The difference between adjacent depths is multiplied by $a$ at each level, so the convergence is uniform and analytic in a small ball. For real antisymmetric matrices, large paths are concatenated from a finite subdivision, and the polygonal limits remain isometries. By the first-order bound in the small ball and the diameter of the sphere, the displacement at any time is $\le CgN(X)$. In the small ball, Cauchy estimates give the finite-order coefficients and their polarizations in the insertions, with bounds equal to the product of the insertion norms times a fixed polynomial in the bridge quantity. By the uniform convergence above and (E.1), the polygonal limits converge in every fixed moment. Brownian scaling on intervals gives a remainder $O_{L^q}((\sigma\sqrt h)^3)$ in the second-order expansion, and on the complementary set of large paths we use isometry and (E.1). The conditional second-level mean is $hI/2$, and the variance of the centered second-level sum is $O(\sum h^2)$. Hence the Itô drift in the limit of the subdivision is $-\sigma^2 q$. Combined with $\sum_i (e_i\times q)(e_i\times q)^*=I-qq^*$, this gives the required spherical heat generator $\sigma^2\Delta/2$.

Here $d\omega_2=d\mu$ is the spherical probability measure of the main text, so the unnormalized area element is $4\pi d\omega_2$. For a given starting point take $\lambda=d\omega_2\,dz$ as reference, and let $K$ be the unnormalized kernel of the full driver conditioned on the endpoint. The spherical density over half the time is bounded by $\sum_{\ell\ge0}(2\ell+1)e^{-c g^2\ell(\ell+1)}\le Cg^{-2}$, to be multiplied by the real density $\le C/g$. If $N>D$ on the whole interval, split the levels $n\ge1$ in the definition into the two halves and control $n=0$ by concatenation. At least one half then has rescaled quantity $>cD$. For the first half use (E.1), and for the last half use the same estimate after joint reversal with the endpoint. Indeed, for a given driver the map from the starting point to the endpoint is a rotation and a translation and preserves $\lambda$. The reversed driver $X(1-s)-X(1)$ has transposed second level, has the same law and preserves $N$. This argument does not integrate out the stabilizer. Moreover the physical endpoint difference satisfies $r_x\le CgN$. Using $\max(D,r_x/(Cg))^2\ge(D^2+r_x^2/(Cg)^2)/2$ in the half-interval bounds, we obtain
$$
 \frac{K(1_{N\ge D})}{C_g}\le C e^{-aD^2-a b r_x^2},
 \qquad C_g=\frac{4\pi}{R}(2\pi r g^2)^{-3/2}.
$$
By integrating the tail, for $0\le\epsilon\le a/4$ and every fixed $d$,
$$
 \frac{K(1_{N\ge D}(1+N)^d e^{\epsilon N^2})}{C_g}
 \le C_d e^{-aD^2/2-a b r_x^2/2}.
 \tag{E.2}
$$
Here we first take all rational thresholds simultaneously, almost everywhere. To give all adjacent rows the same version, we take the following measure-valued version. Interpolate local changes of the endpoints by a deterministic rotation $A(s)$ and a $z$ translation $d(s)$. The driver becomes $d(GX)=O\,dX+\beta_*ds$ with $O=\operatorname{diag}(A,1)$ and $\beta_*=(\sigma^{-1}(A'A^{-1})^\vee,d'/(R\sigma))$. At the changed endpoints use as kernel
$$
 G_\#\left[\exp\{-\int O^*\beta_*\cdot dX-\|\beta_*\|_2^2/2\}\,K\right]
$$
The change of law under a deterministic drift, the simultaneous rotation of the physical path and the measure preservation at the endpoints give the kernel identity almost everywhere. Using a countable determining class, the six endpoint parameters and Fubini's theorem, choose a base point that satisfies the tail bounds and for which the identity holds at almost every parameter. The map from parameters to endpoints has full rank locally and provides versions on neighborhoods. Integration by parts and (E.2) give weak continuity. On overlaps the versions agree everywhere because they agree almost everywhere. For open thresholds use weak lower semicontinuity, and then approximate from below to obtain the bounds for all closed thresholds. Consequently the kernel identity also holds everywhere for fixed $G$. In the unmarked extension, endpoint derivatives are taken at the base point $G=1$, and each order loses only $(1+g^{-1}+N)^d$. The physical path is only multiplied by a deterministic rotation and shifted by a real translation. The cutoffs are differentiated according to §1.1, and no analytic continuation is made for large paths.

## 2 Cutoffs, endpoint area, precision and the order of row deletion

Given the edge integers, take the above $K$ horizontally according to the unique continuous lift, and on vertical edges insert $1_{\{|u|<P/2\}}+\tfrac12 1_{\{|u|=P/2\}}$, whose sum over the integers is one. A nonprincipal value or a tie necessarily belongs to an owner of an actual mark and is applied only once. Let the two horizontal rows of a strip be directed from $y$ to $z'$ in positive time, with horizontal integers $k_y,k_{z'}$ and vertical integers $k^0,k^1$ on the two columns. The real differences for the two alignments are
$U_0=v_{z'}(s)-v_y(s)+\pi k^0,\ U_1=v_{z'}(s)-v_y(s)+\pi(k^1-k_{z'}+k_y)$. The scalar product is multiplied by the sign of the corresponding lift and by the seam, so $W=e^{iU_i}q\cdot q'$ (including this sign) is the same for $i=0,1$. After extracting $br$ per plaquette and the global term $i(br/R)\sum_{e_t}u_e$, the exponent is
$$
 br\int_0^1\big(W-1-i(U_0+U_1)/2\big)\,ds.
 \tag{E.3}
$$
Lift each horizontal path continuously starting from the representative in the left column. For a fixed strip and fixed $s$, along the time period $\sum_y(v_{z^\prime}(s)-v_y(s))=0$ and $\sum_y(k_y-k_{z^\prime})=0$, because $y\mapsto z^\prime$ is a cyclic permutation. Therefore $\sum_y (U_0+U_1)/2=\pi\sum_y(k^0+k^1)/2$. Combining the half shares at the two ends along the horizontal direction gives $R^{-1}\sum_{e_t}u_e$, including at nonflat plaquettes.

A horizontal mark deletes its own row. A vertical mark deletes the two rows in contact with it in each of the strips to its left and right. On the remaining rows insert $1=\zeta+(1-\zeta)$, where $\zeta$ is a smooth cutoff in $N^{4m_0}/(D_s p)^{4m_0}$, equal to one for $N\le D_s p$ and to zero for $N\ge2D_s p$. Rows on which $1-\zeta$ is taken are randomly deleted. The actual marks and random deletions are the seeds. Deleted rows retain $K$ and every (E.3) touching a deletion. Gaussian squares are completed only among the remaining regular rows. After the initial selection is fixed, opening the default factor $\zeta=1+(\zeta-1)$ deletes no further rows, even when $-1$ is selected.

On a regular horizontal edge let $T_y=(q_0+q_1)/|q_0+q_1|$ and $D_y=(\log_{T_y}q_1-\log_{T_y}q_0,v_1-v_0)$. Split $X=Z+s a$ into an independent bridge and a standard endpoint. First fix orthogonal coordinates using an independent $T$,
$h=T\cdot a^a,\ A^q=\sigma(a^a\times T),\ A^v=\sigma a^4$. With $T,h,Z$ and the starting point fixed, let $J_*$ be the two-dimensional area Jacobian of $A^q\mapsto q(1)$. First obtain a continuous density near the target and then substitute the actual $T_y$. This can be done for bounded continuous test functions of the driver, and the version in §1 then gives the identity of measures. Here $J_*$ involves only partial derivatives at fixed $T$. From then on, external derivatives in the endpoints act on the entire formula after the substitution.

In the chart at the midpoint the logarithms of the two endpoints are $\mp D_y^q/2$, and the bridge vanishes at its end. Thus the leading term of the target equation is $A^q-D_y^q$. The condition $N\le2D_s p$ implies $|a|+N(Z)\le C D_s p$. In a ball enlarged by a fixed factor, §1.2 bounds the error in the equation beyond the leading term by $\le C(|A|+|D_y|+gN(Z)+g|h|)^2$, and its derivative in $A^q$ is $O_{D_s}(gp)$. First fix the enlargement factor and then take $H$ large. The iteration that moves the remainder to the right-hand side maps the ball into itself and is a contraction, and the ball contains all preimages within the cutoff. Hence
$$
 A=D_y+O((|D_y|+gN(Z)+g|h|)^2),\quad A^v=D_y^v,\quad J_*(0)=1.
$$
The real analytic area uses the locally oriented positive branch. The analytic solution, $\log J_*$ and the path can be found in a larger ball. Outside the actual closed cutoff we add a larger smooth plateau, which may depend on $N(Z)^{4m_0}$ and $h^2$. The two-dimensional area element is $4\pi d\omega_2$, the real endpoint contributes $dz/R$, and the three-dimensional scaling contributes $\sigma^{-3}$. Relative to the standard four-dimensional bridge and the standard $h$, the density of a regular row is
$$
 C_g e^{-|D_y|^2/(2rg^2)}\zeta\,
          e^{-(|A|^2-|D_y|^2)/(2rg^2)}J_*^{-1}.
 \tag{E.4}
$$
The full axial bridge $Y=T_y\cdot Z^a$ is still present. A global $U\in O(3)$ acts on the angular driver by $(\det U)U$ and preserves the cutoff. A change of lift on a single row leaves the angular driver unchanged. Horizontal inversion takes $Z\mapsto Z(1-s),a\mapsto-a$ and inverts the total rotation $V$. At the preimage $d(V^{-1})q_1=-V^{-1}(dV)q_0$, so the two areas are equal. Time reflection combined with negation of the real coordinate preserves the action, whereas negation of the real coordinate alone gives the complex conjugate. Take full orbits under these transformations together with the stencil paths.

### 2.1 The tangent matrices

The four edges of a plaquette between two regular rows are all good. In the $4t$ extension $16t<P$, so the plaquette is flat. Let $O_{yz'}$ first transport with the lift and seam sign $\varepsilon$ and then translate in parallel along the short arc from $\varepsilon T_{z'}$ to $T_y$, acting as the identity on the real component. In the formula below, $Z_y$ as an input of $d$ denotes $(Z_y^{\rm tan},Z_y^4)$. Set
$$
 dZ=O_{yz'}Z_{z'}-Z_y,\quad Z_y^{\rm tan}=Z_y^a\times T_y,\qquad
 D_\ell^q=\log_{T_y}(\varepsilon T_{z'})
     +O_{yz'}\log_{T_{z'}}q_{\ell,z'}-\log_{T_y}q_{\ell,y}
 \quad(\ell=0,1)
$$
where $d$ acts only on the two tangent colors and the real color, and $D_\ell^v$ is the actual $v$ difference at the corresponding column end. We have $D_1-D_0=dD_y$. Within one lift, the first-order tangent coordinate of the rotating path is the linear interpolation between the two endpoints plus $\sigma Z_y^{\rm tan}$. By $1-\Re W=1-\cos U+\frac12\cos U\,|q-q'|^2$ and the subtraction of the linear term from the imaginary part, the negative exponent in (E.3) agrees through second order with
$$
 \frac{r}{2g^2}\int |(1-s)D_0+sD_1+\sigma dZ|^2 ds .
$$
Complete the square using this full expression and record the differences as local vertices. The difference multiplied by $g^{-2}$ starts at degree three, and so does the difference of squares from the inversion in (E.4). The term $\log J_*$ starts at degree one.

In the sine basis $\sqrt2\sin(\pi m s)$ the bridge coefficients are $\xi_m/(\pi m)$. Let
$$
 J_m=\frac{\sqrt2}{\pi m}(1,(-1)^{m+1}),\quad
 B_m=\alpha_m d^*d,\ \alpha_m=(r/\pi m)^2,\ A_m=1+B_m,\quad
 L_m=\frac{r^{3/2}}{g\pi m}d^*J_m(D_0,D_1).
$$
The standard whitened precision plus the vertical term is exactly $A_m$, and the linear term is $L_m$. After taking block norms, the absolute row and column sums satisfy $\|d^*d\|,\|dd^*\|\le4$, $\|B_m\|\le\delta/m^2$ and $\|L_m\|_\infty\le Cp/m^2$. On **all actual regular rows** set
$$
 C_m=\sum_{k=0}^S(-B_m)^k,\quad E_m=A_m C_m-I=(-1)^S B_m^{S+1},
 \qquad\mu_m=-C_mL_m,\qquad \xi_m=\eta_m+\mu_m .
$$
Here $1-\delta\le C_m\le1$ in the spectral order. Let the centered law of $\eta$ be the product of the laws $N(0,C_m)$. The constant factor in the exact change of law is
$\prod_m\sqrt{\det C_m}\exp[-\mu_m^*A_m\mu_m/2-L_m^*\mu_m]$, and the remaining exponent is
$$
 \sum_m \big(\tfrac12\eta_m^*(C_m^{-1}-A_m)\eta_m-(A_m\mu_m+L_m)^*\eta_m\big).
 \tag{E.5}
$$
For every finite array $\sum_m\|I-C_m\|_1$ is finite (trace norm), and the density of finitely many modes relative to the standard centered law is $\le e^{C n}$, where $n$ is the number of rows. The logarithm converges absolutely almost everywhere, and dominated convergence gives the same infinite-product density. Since $\sum_m|\mu_m|^2<\infty$, the shift is justified by the Gaussian shift formula or by uniform second moments of the finite densities. Thus (E.5) can be applied directly to nonnegative measurable test functions and then to integrable complex weights. The $C^1$ norm of the path corresponding to $\mu$ is $\le Cp\sum m^{-2}$ on each row, and the lift is shifted according to §1.1. There is no need here to infer convergence of the areas from $L^2$ convergence of the sine series.

**Unread regular rows** are integrated out only after the selection. The marginal on the union $I$ of rows read is $C_m[I,I]$. It is not obtained by rebuilding $d$ on $I$ or by compressing the precision and then inverting. For each row record the full window of $S$ steps and the adjacency on one side, and for the mean also record $d^*J_mD$. The positions of deleted rows are determined only at the initial selection of seeds. In the example of two rows and one color, the variance of a single retained row is $(1+\sum_{k\le S}(-2\alpha_m)^k)/2$, whereas it is one if the other row is deleted first. The square roots below are used only to compute the hole-free short coefficients.

### 2.2 The stationary matrix and allocation over the full array

Write $D=(D_0,D_1)$. The shift leaves $(2g^2)^{-1}\langle D,\mathcal B^{\rm num}D\rangle$, where
$$
 \mathcal B^{\rm num}=r\sum_m J_m^*[I-\alpha_m d(2C_m-C_m A_m C_m)d^*]J_m,
 \qquad B_r(\lambda)=r\sum_m J_m^*J_m/(1+\alpha_m\lambda).
$$
Since $2C-CAC=A^{-1}(1-E^2)$, the difference from $B_r(dd^*)$ is $r\sum_m\alpha_m J_m^*d A_m^{-1} E_m^2d^*J_m$. Its absolute row and column sums are $\le Ce^{-cS}$, and a fixed number of derivatives loses only a fixed polynomial. The matrix $\sum J_m^*J_m$ has diagonal entries $1/3$ and off-diagonal entries $1/6$, so the spectral lower bound is $r/[6(1+4r^2/\pi^2)]$. On the two-column frequency vector $(1,e^{ik_x})^t$ of a straight chain this is exactly the initial kernel of the free-kernel appendix, with $\lambda=4\sin^2(k_t/2)$. A constant vertical slope, with equal values at both ends, gives $r$. The horizontal slope comes from (E.4) and gives $r^{-1}$. In $z$ units the real color has an extra factor $R^{-2}$.

Take a common small $c_0$ and $Q_r(\lambda)=(B_r(\lambda)-c_0 I/2)^{1/2}$. This is analytic in a fixed complex neighborhood of $[0,4]$ and for shapes in a slightly larger range. Take its Chebyshev truncation of degree $\le N_e$, and correct the constant term to make the value at zero exact. Denote the truncation by $Q_{r,N_e}$ and set $Q=Q_{r,N_e}(dd^*)$. The analytic Laurent expansion shows that the differences of consecutive corrected polynomials are $\le Ce^{-cn}$ on a smaller ellipse. For any actual cut array, contour integration gives the same operator bound after substitution of the matrix, because the spectrum lies in $[0,4]$, and a fixed number of external derivatives inserts only finitely many resolvents and derivative matrices. Each difference acts within radius $\le n$, with $\le C(1+n)$ blocks in each row and in each column. Hence the absolute row and column sums and any prescribed finite distance moments still have exponential tails. Set $H_c=\mathcal B^{\rm num}-c_0 I/2-Q^*Q$. On the full array we first write
$$
 \langle D,\mathcal B^{\rm num}D\rangle
 =\sum_a(c_0 |D_a|^2/2+|(QD)_a|^2)
  +\sum_a\langle D_a,(H_cD)_a\rangle .
 \tag{E.6}
$$
Record the last sum by input anchor over **the full window of $H_c$**, including both radii $2S+2$ and $2N_e$ and the adjacency. Its error is $C_L e^{-c_L M}$ times a fixed polynomial. Record the main sum by output center. After the division into $8M$ cores no transpose is moved.

On the hole-free stencil the retained energy takes as input the ambient chords, with lift and seam signs, and $u/R$. The column ends each carry half of the direct term, and the second row involving both ends uses a common center and activation test. The horizontal second row is $\sqrt{r^{-1}-c_0}$. The direct tails, the deactivation radius $D_0$ near marks and the permitted growth $e^{d/R_*}$ are as in the main text. Compare the rectangular rows in the same ambient lift. Fix the transport paths and average over reflections of the directions. All positions with zero coefficients are also in the stencil. The actual cut squares, in contrast, read $D$, with missing plaquettes set to zero. When the shapes are adjusted later, the real color uses $\sqrt\chi\,u$ instead, and each of the two color groups uses its own $l$ to recompute rows of the same family. The actual driver and (E.5) keep the initial $r,b$.

## 3 Joint marginals, cutoff failures, ratios and determinants

The directions are bounded by $t(1+\operatorname{dist}(x,o))^8$, and a combined load $s$ gives distance $\le CM(1+s)$. Choose a local orthogonal tangent frame on each regular row. When the frame changes, the whole four-dimensional bridge undergoes an orthogonal transformation constant along the path, and the second-level lift undergoes the same tensor transformation. Keep the centered variables in tangent coordinates fixed, differentiate the mean in the integrand, and compute the scores of the centered law on the union. On a path of $\ell$ steps the insertion positions for up to eight derivatives number at most $C(1+\ell)^8$. The isometric factors have norm one when undifferentiated, and the insertion positions cost a fixed polynomial. From $\|B_m\|_{\rm abs}\le\delta/m^2$ and $g^{-1}D=O(p)$ we have
$$
 \|\partial^a(C_m-I)\|_{\rm abs}+p^{-1}\|\partial^a\mu_m\|_\infty
 \le C\mathcal P m^{-2},\qquad
 \|\partial^a E_m\|_{\rm abs}\le C\mathcal P m^{-2} e^{-cS},
 \quad 0\le a\le8 .
$$
The marginal $C=C_m[I,I]$ on any union satisfies $C\ge(1-\delta)I$, and the first logarithmic derivative is $(\eta^*C^{-1}\dot C C^{-1}\eta-\operatorname{Tr}C^{-1}\dot C)/2$. Every term of higher order still contains at least one matrix derivative of positive order. Each fixed $L^q$ moment is at most $C_q(1+|I|)\mathcal P/m^2$. First sum over $m$ and then differentiate the product up to order eight. We do not charge $e^{C|I|}$ to each ordinary letter. Within the closed support, the inverse solution and $J_*$ are bounded by the small-ball estimates of §2, the $C^1$ norms of the mean and its derivatives have fixed polynomial bounds, and the cutoff is differentiated according to §1.1. For any choice of local frame, $N$ is invariant under a constant rotation of the whole row, so there is no random Cameron–Martin external derivative.

### 3.1 Specified failed rows

Let $N_c$ denote the quantity for the four-dimensional bridge formed by the two centered tangent colors, the centered real color and $Y$ of the row, and let $h$ be independent and standard. If $N_c,|h|\le c_1D_s p$, the bridge quantity after adding the mean is $\le C(c_1D_s+C_\mu)p$, where $C_\mu$ is independent of $D_s$. Taking the solution within the enlarged plateau, we have
$$
 |A|/\sigma\le C p+C g(1+D_s)^2p^2,\qquad
 N(X)\le C_1 c_1D_s p+C_2 p+C_3 g(1+D_s)^2p^2 .
$$
First make $C_1 c_1<1/8$, then $C_2<D_s/8$, and finally take $H$ large enough that the last term is $\le D_s p/8$. In the same way first leave room for the inverse solution to lie within the plateau. Thus the supports of $\zeta-1$ and of its closed derivatives and the transition region of the enlarged plateau all force $N_c$ or $|h|$ to be at least $c_1D_s p$. Compress the centered law to the $n$ distinct specified failed rows. Its density relative to independent standard bridges is bounded above by
$$
 \prod_m \det(C_m[I,I])^{-1/2}
 \le\exp\!\left(\frac{3n}{2}
     \sum_m\frac{\delta/m^2}{1-\delta/m^2}\right).
$$
Here each mode has at most $3n$ eigenvalues, all in $[1-\delta/m^2,1]$, and we used $-\log(1-y)\le y/(1-y)$. This cost is charged only on this $I$. The tails of the independent bridges (E.1) and of $h$ therefore give
$$
 \Pr(\text{$n$ specified rows all fail})\le e^{C n-a_1D_s^2p^2 n}.
 \tag{E.7}
$$
The failures specified here are regular failures outside the initially selected deletions. The latter are counted separately in §4.

### 3.2 Chains and absolute interchange

Expand (E.5) using $C_m^{-1}-A_m=\sum_{\ell\ge1}(-E_m)^\ell A_m,\ A_m\mu_m+L_m=-E_m L_m$, and use
$\tfrac12\operatorname{Tr}\log C_m=-\tfrac12\operatorname{Tr}\log A_m+\tfrac12\operatorname{Tr}\log(1+E_m)$. For each specified string of jump points, first contract all colors and take the inner product or trace, and then sum over the modes. The open-chain exponents and their derivatives (the polynomial in the total load from the directions can be extracted separately) satisfy
$$
 |\partial^i Q_\gamma|\le C(1+s)^D e_\gamma
 \left(1+\sum_{y\in I_\gamma}\sum_{m\ge1}m^{-2}|\eta_m(y)|^2\right),
 \quad e_\gamma\le \operatorname{poly}(M,p)(C e^{-cS})^\ell .
 \tag{E.8}
$$
Here $I_\gamma$ consists of the jump points including the first and last, and its size is $\le C(1+\ell)$. The bound follows from differentiation position by position followed by geometric decay, with $2|x|\le1+x^2$ for the linear term. A chain of $\ell$ jumps has support load $\le C(1+\ell)$, and the number of choices hitting a fixed point is $\le\operatorname{poly}(M,\ell)(CM^D)^\ell$. Hence for any prescribed $A_*,d$ we have $\sup_x\sum_{\gamma:x\in P_\gamma}e^{A_* s_\gamma} e_\gamma^{1/8}=o(J^{-d})$. We do not open exponentials and take eighth roots separately for each mode.

Fix a finite array and first prove the absolute interchange. Denote the parenthesis in (E.8) by $U_\gamma$. For the absolute sum over the whole set of selections use
$1+|e^{Q_\gamma}-1|\le e^{|Q_\gamma|}$, so that the total exponent is $\le\sum e_\gamma U_\gamma$. The quadratic part is a nonnegative diagonal matrix with operator norm $o(1)$ and finite trace $\le C\sum |I_\gamma| e_\gamma$. Derivatives up to order eight only add $\operatorname{poly}(1+\sum e_\gamma U_\gamma)$ and score polynomials for the fixed array. Indeed, each chain with a derivative of positive order supplies at least one $e_\gamma U_\gamma$, and the remaining powers from the same chain can be controlled by this total sum. In the standard realization of the center $C\le I$, so all moments are dominated by a small quadratic tilt. Ordinary vertices have plateaus and the cores are controlled in §4. We may therefore first integrate for finite lists and then pass to the limit. When taking the absolute sum we do not exponentiate again the envelopes enlarged for single chains.

For a product already selected once, to retain the small factors we may instead use
$|e^{Q_\gamma}-1|\le \sqrt{e_\gamma}\exp(2\sqrt{e_\gamma}U_\gamma)$. For a fixed number of derivatives, $x^a\le C_a e^x$ leaves $e_\gamma^{1/4}$ and an envelope of the same type. For the quadratic form $D_1$ equal to four times this envelope we still have $4\|D_1\|\le1$, and
$$
 \mathbf E_C e^{\eta^*D_1\eta}
  =\det(1-2C^{1/2}D_1 C^{1/2})^{-1/2}\le e^{2\operatorname{Tr}D_1}.
$$
It suffices to pass to the monotone limit after a finite truncation. The constant and trace loss $O((1+|I_\gamma|)\sqrt{e_\gamma})$ per chain is absorbed in the reserved small power. Applying Hölder's inequality jointly, with exponent four each, to the failure indicators, the ratio envelopes, the scores on the union and the other fixed moments gives a fixed fraction of the exponent in (E.7) and $e_\gamma^{1/8}$ per chain. Within one selection the same chain or failure appears only once. Mayer repetitions arise only after the integration is complete.

Expand the remaining $\log A_m$ in $B_m$. On a straight chain the connection cancels segment by segment in hole-free, nonwinding diagonal closed paths in the first $S$ steps, and the three colors give the corresponding part of the scalar for the infinite straight chain. Prefix differences near holes and missing rows occur only within distance $S+O(1)$ of the seeds, with cost per row $\le C\sum_m\sum_{a\ge1}(\delta/m^2)^a/a<\infty$. Record each remaining actual term with $a>S$ and each missing bulk tail by anchor, length and full interval, retaining the entire connection and the actual folding. The absolute cost is $\le C(1+a)^D\delta^a$ and the load is $\le C(1+a/M)$. This pays for any prescribed support exponent, the position count and a fixed inverse power, leaving $C e^{-cS}$. The absolute sum over paths here already includes the numbers of all step sequences. The constants from closed chains are summed in §8.

## 4 Quantitative reserves for actual marks and random deletions

Group the seeds by intersections of their footprints of radius $50M$. Every $K/C_g$ of a deleted row, every factor $1-\zeta$ of a random deletion, every (E.3) touching a deletion and every vertical principal-value weight enters its group exactly once. By output center, collect the paired squares, ordinary vertices, short numerical differences and local determinant corrections within $8M$. Collect the last sum in (E.6) by input anchor. The regular cutoffs within $14M$ are each collected once unchanged, including those of all neighboring rows touching deletions. At this point fix the regular Gaussian variables and first integrate over the deleted rows. Let $n_f,n_s$ be the numbers of actual marks and random deletions in the group, and $n=n_f+n_s$. Each actual mark causes at most four forced deletions. The two deleted rows of each plaquette touching deletions necessarily belong to the same group. When no regular rows remain, (E.5) is an empty product. The bounds below hold for every legal candidate. A candidate is first tested for $D_{\rm bad}\cap R_a=J_a$ on the set $R_a$ of edges actually read, and otherwise has weight zero.

### 4.1 The cost from the actual heat measure

For horizontal marks use the endpoint cost in (E.2), and for randomly deleted rows take $D=D_sp$. If the same row is deleted because of several actual marks, its horizontal mark is collected only once. For a vertical mark choose an adjacent strip. Both rows at that end have been deleted. In the effective principal lift $|U|\le\pi/2$, and with $G=e^{iv}q$ including the corresponding alignment,
$$
 \tfrac12|G-G'|^2=1-\cos U+\tfrac12\cos U|q-q'|^2
 \ \ge\ c r_e^2 .
$$
For $|U|\le\pi/4$ use the lower bounds on both terms. Otherwise use the first term and $r_e^2\le4+R^2\pi^2/4$. Along the path $|G(s)-G(\ell)|\le C g N$, which applies at both ends $\ell=0,1$. By $|a+b|^2\ge |a|^2/2-|b|^2$,
$$
 1-\Re W(s)\ge c_v r_e^2-C_vg^2(N_y^2+N_{z'}^2).
$$
Each vertical mark collects a share $\epsilon/2$ of the corresponding actual plaquette loss from each of the strips to its left and right. At most a share $\epsilon$ is collected from the same plaquette, and each row borders at most two plaquettes. Take $0<\epsilon<1/2$ with $2C_v(\sup r)\epsilon<a/4$. Since $brg^2=r$, all the positive $N^2$ terms can be absorbed in one application of (E.2). The remaining actual plaquette action factors have modulus at most one. Hence for some $\kappa>0$ independent of $c_0,d_0,D_0,D_s,L$, the contribution of the deleted rows is bounded by
$$
 C^{4n}\exp[-\kappa b\sum_{e\in D_{\rm bad}(c)} r_e^2
                   -\kappa D_s^2p^2 n_s].
 \tag{E.9}
$$
In the unmarked extension there are only random deletions. When (E.3) is differentiated up to order eight, its real loss is still evaluated at the original point, and the derivatives of the path and density use §1.2. When $1-\zeta$ is differentiated we still require $N\ge D_s p$. Regular solutions touching deletions remain within the retained closed cutoffs. Each derivative may lose in addition a fixed power of $1+g^{-1}+N$, the window and the total load, and (E.2) leaves a sufficient tail. Thus after decreasing $\kappa$ we may use the same bound, with a fixed polynomial accounted for separately.

### 4.2 Differences of the direct terms and second rows

Write $b/J\in[\underline b,\bar b]$. The direct tails on actual marks are $\le C d_0 b t r_e\le C d_0 b r_e^2$. The number of unmarked edges that lose their regular direct term (for vertical edges, in half shares by adjacent strip) is at most $Cn$, at cost $\le C c_0 bt^2$ each. These $C$ depend only on the compact ranges and fixed adjacency numbers. First decrease $c_0,d_0$, respecting both the spectral condition on the free kernels and $d_0<c_0/16$, so that the total of the two costs is
$$
 \le (\kappa/8)b\sum_{\rm flags}r_e^2+
      (\kappa/8)p^2 n_s .
$$
Here we use $r_e>t$ and $bt^2\le\bar b p^2$, and in the unmarked extension the constant for $4t$ is also included in advance. The complete regular direct term differs from half the ambient chord energy by $O(bt^3)$, and the real components agree.

When the second row is deactivated, the retained square is zero and the cut square, which carries a negative sign, may be dropped. When it is active, denote the retained row by $a$ and the cut row by $\tilde a$, neither including $\sqrt b$. The activation rule and the kernel exponent $\xi_0$ give $|a|\le Ct$, because the source edges are at most $t e^{d/R_*}$ and we take $R_*^{-1}<\xi_0/8$, where $d$ is the distance from the center to the source. The cut row reads only regular plaquettes, and $\|\tilde a\|\le Ct$. Within the extension use $4t$ and the all-good test, and for missing rows $\tilde a=0$.

Let $d_*$ be the distance from the center to the nearest seed. If $d_*\le C_*$, the separate bounds on the two rows suffice. Otherwise split the corrected polynomial into differences of consecutive degrees. For degree $l<d_*/4$ each step queries only hole-free good plaquettes (the reserves for endpoints and transport at fixed distance are included in $C_*$). Choose a common lift containing both required columns and the transport rectangle, which is flat because $16t<P$. In the tangent plane take parallel frames along the vertical interval, so that each kernel block is the same scalar matrix times the unique isometric transport. Place the two kinds of rows in the same three-dimensional ambient lift. The source chord of any vertical plaquette differs from $D_\ell^q$ by $\le Ct^2$, because the two have the same value and first differential at a constant field, and the local logarithm and parallel translation have bounded second derivatives on short arcs. The parallel translation between adjacent midpoints differs from the ambient identity by $\le Ct$, as one sees from
$v\mapsto v-(v\cdot b')(a'+b')/(1+a'\cdot b')$.
Along a transport of length $l$, the difference times the source is $\le C(1+l)t^2$, and the real color has no such term. The same applies to the horizontal endpoint logarithms and chords. Summing with the row sums of consecutive degree differences from §2.2, the error of the short terms is $\le Ct^2$. For the remaining $l\ge d_*/4$ estimate the entire difference in each degree together with $t e^{(l+C)/R_*}$, giving a sum $\le Ct e^{-c d_*}$. If no degrees remain, this is zero. We do not take absolute values separately for each Chebyshev monomial. This gives the slightly relaxed uniform estimate
$$
 |a-\tilde a|\le C(1+M)^D t^2+C t e^{-c d_*}
                       +C_L t e^{-c_L M}.
 \tag{E.10}
$$
Only the $d_*$ term requires a summation constant independent of $L$, which is guaranteed by the fixed ellipse for the initial range of shapes. In the unmarked extension, differentiate the difference on the common good window. Since the values and first differentials of the short terms agree, two small factors still remain, and each normalized direction gives $t$ times a fixed power of position. For derivatives of the tails at large distance use the contour bounds for the matrices. For the eight derivatives of a core whose exponential has already been taken, use only the bound for the undifferentiated exponential, multiplied by a polynomial of fixed degree.

Bound the cost by $b(|a|+|\tilde a|)|a-\tilde a|$. Assign $e^{-c d_*}$ to the nearest seed. If the distance to the nearest actual mark is less than $D_0-O(1)$, the row is necessarily deactivated. On two-dimensional shells each seed has at most $C(1+d)$ centers, including the sharing between two columns and reflections. The total increase is
$$
 C bt^2 e^{-c' D_0} n_f+C bt^2 n_s+
 C_L b(1+M)^D (t^3+t^2 e^{-c_LM}) n .
$$
First take $D_0$ such that $C e^{-c'D_0}<\kappa/8$, and then take $D_s\ge1$ satisfying both §3.1 and $C\bar b<\kappa D_s^2/8$. After division by $p^2n$ the last term is $\le C_L(1+M)^D(t+e^{-c_LM})=o_H(1)$. The ordinary vertices in the core total $C_L g\operatorname{poly}(M,p)$ per seed. The determinant prefixes, short numerical differences and geometric losses together contribute at most $C_L M^D(1+\log g^{-1})$ per seed. With $P_0>2D+20$ all of these are $o(p^2)$. Each $D$ is fixed before $P_0$ is chosen.

In summary, first complete the integration over deleted rows in each group of seeds. At fixed regular variables we then have
$$
 |\mathcal K_c|\le
 \exp[-\kappa_1 p^2(n_f+n_s)-\kappa_1 b\sum_{\rm flags}r_e^2],
 \qquad\kappa_1>0 .
 \tag{E.11}
$$
One may take a sufficiently small $\kappa_1\le\kappa\min(1,\underline b)/8$ and then increase $H$. The bound for the eight derivatives in the unmarked extension can reserve in addition a fixed power of the load of the combined graph. No cost (E.7) for regular failures is used here. Reserve half of the first term for tree counting and the exceptional order, and half for strengthening the covering of actual marks, which is enough to divide out $e^{2p^{3/10}n_f}$ in advance. The second term is reserved separately for the direct tails in the actual change of stiffness shapes. The restored phase has modulus one. We never use the same $p^2$ first for deleted rows and then again in full for marks.

## 5 Common graphs and formal coefficients

### 5.1 Local expansion of the actual integral

After the list of actual marks has been verified, treat the cores as in §4. In the far region open $1+(\zeta-1)$ once per row and $1+(e^V-1)$ once per ordinary exponential. The ordinary negative logarithm consists of the inversion difference and $\log J_*$ in (E.4), the negative exponent in (E.3) minus the term completed at second order, and, in the complete hole-free case, the horizontal energy and the main sum in (E.6) minus the energy actually retained. If $V$ is taken as the exponent, all signs are reversed. Every ordinary expression touching a regular bridge is unchanged on the closed support of the actual cutoff and is set to zero outside a larger smooth plateau. This operation is valid before the cutoffs are opened, and neighboring rows touching deletions always retain the actual cutoffs. In the far region the short differences in (E.6) and the chains and traces in §3 are opened separately. The full support includes the paths, transports, reverse lookups, all edge integers and tests for the kernels, means and covariances. Outside the cores each reading position is thickened by $20M$, and long chains are thickened jump by jump. Finding the $14M$ retained band requires only $14M+M/100+O(1)$, which lies within this support. When the full supports of two components are disjoint, the cross blocks of the numerical centered marginal are exactly zero and no deleted row is shared. Set a nonempty component to zero outside its domain, and retain a component with empty list only when its entire reading graph is good. Conversely, combine a family with disjoint supports whose lists cover exactly. The selections of actual marks and of the individual random deletions are recovered, the original decisions and all actual data read are the same, no random deletion is selected on the other legal rows, and the remaining factors take their defaults. This verifies the two-way correspondence condition of Appendix C §C.4.1. Independence here is used only for the numerical marginal. The long-range correlations of the inverse of the actual precision are already in (E.5).

On the plateau expand the ordinary expressions in the small quantities through fourth order, with a remainder of fifth order. Multiply both $g$ and the external fields at the anchor by $\tau$, replace the explicit $g^{-2}$ by $(\tau g)^{-2}$ as well, and take all external derivatives in normalized directions. The quantity $\sigma\mu$ contains only external small quantities, and $\mu$ is removable at $\tau=0$. We may first regard the actual bridge including its mean as a fixed bridge variable, expand on its cutoff and then substitute the varying mean and covariance. Since the inversion and the path are analytic in a fixed radius, expand the numerators containing $g^{-2}$ through sixth order and the rest through fourth order. The parts of orders zero through two in the terms with $g^{-2}$ have been subtracted completely. Keep the plateau outside the polynomial, and do not Taylor expand it. The remainder is $\le C_L g^5\mathcal P$ in the eighth-order norm. Specifically, the field and the rescaled noise in a fixed window have norm $\le Cg\operatorname{poly}(M,p)$, and the field direction of one external derivative is $\le Ct(1+CM)^8$. Attach a complex parameter to each of the eight directions. On a circle of fixed small parameters the preceding small bound still holds. For the seventh-order remainder of the numerators and the fifth-order remainder of the nonnegative powers use geometric series and Cauchy estimates in the parameters, and then divide by the original $g^2$. The derivatives of the mean path and frame are given in §3, and derivatives of the plateau lose only a polynomial. The expectation of the resulting finite-order polynomial is taken in the next subsection. Expand the exponential $e^V-1$ on the same plateau. The cost of an ordinary letter of order $j$ is $C_L g^j\operatorname{poly}(M,p)$ for $1\le j\le5$, where class 5 includes the remainder. When a fixed number of directions are taken relative to the anchor of the whole graph rather than their own origin, at most eight derivatives lose only one further factor $(1+s)^D$ for the whole graph.

For any prescribed fixed support cost $A_*$, first divide ordinary order $j$ by $g^{.96j}$ and the exceptional objects (including the nonordinary objects of §§3–4) by $g^{4.8}$. The number of ordinary types per center has a fixed upper bound. A group of $n$ seeds is encoded by a tree of intersecting footprints. At most $(CM^D)^n$ such groups hit a given point, and their load is $\le Cn$. Use (E.7) for failed rows and (E.8) for chains. The actual edge integers are given data. After retaining the share for marks in (E.11), the basic hitting sum $\epsilon$ weighted by $e^{(A_*+2)s}$ satisfies $CM^2\epsilon=o_H(1)$. When the root of the tree has load $s$, induction on height bounds the remaining sum over subtrees by $\exp(CM^2\epsilon s)\le e^s$, and the reserved exponential pays for a fixed power for the whole graph. The Mayer logarithm obeys the same estimate by the ordered spanning-tree interval bound and the factorials. Hence graphs of total order at least five or containing any exceptional object have cost $C_L g^{4.8}$, which after finitely many powers of logarithms is still $\le C_Lg^{4.6}$. Take the background logarithm only for empty lists. For the forbidden terms, subtract each whole term whose original support hits the nonempty family exactly once, and then regroup by the new supports. The interchange in §3.2 and the tree estimate here handle the multiplicities before and after integration, respectively. For the rest of the exact regrouping see Appendix C §§C.4–C.7.

### 5.2 Finite-order common graphs

We need only ordinary terms of total order $j\le4$. There are at most four origins. For the opening and recombination of the same multiset, first take a common good box $Y$ containing all original windows, transports, the union of the reflections and the relative coordinate paths used. The intersecting chain has diameter $O(M)$. When $r_e<4t$ in the box every plaquette is flat, and the relative differences lifted along paths in the box are $\le CMt=o(1)$. Fix an anchor $o$ and use
$$
 y_x=\operatorname{proj}_{q_o^\perp}q_x^{(o)},\qquad
 w_x=\sum_{e\in[o,x]}u_e,\qquad
 q_x^{(o)}=\sqrt{1-|y_x|^2}\,q_o+y_x .
$$
Outside the common box we treat
$$
 1_X F=1_Z G+1_Y(F-G)+(1_X-1_Y)F-(1_Z-1_Y)G
 \tag{E.12}
$$
term by term. The last two terms are evaluated on their own old domains and can be nonzero only if they touch an actual mark. Each ordinary change of positive order and the uncancelled part of $G$ cost $C_Lg\operatorname{poly}(M,p)$ or less. For the stiffness energy only differences are altered, and the whole bare energy is never moved. The load of the common box has a fixed upper bound.

Give each origin an independent marker $a_i$. For the same ordinary sources, with the exceptional markers set to zero, the finite-order opening and recombination on the common graph equals
$$
 \log\mathbf E\prod_i[1+(e^{a_iV_i}-1)]
 =\log\mathbf E\exp(\sum_i a_i V_i).
$$
The coefficients are cumulants divided by the multiplicity factorials of the origins, with a minus sign taken afterwards for the negative logarithm. Numerical mixed cumulants for disjoint original windows are zero. This is a formal identity at finite order. Changes outside the plateau are estimated by (E.7) and fixed high moments only for polynomials of finite degree. Their cost is $C_L\operatorname{poly}(M,p)e^{-cp^2}$, including eight derivatives, because derivatives of the plateau live on the same large-bridge event. After removing the plateau we do not integrate exponentials of the polynomials.

## 6 The hole-free straight-chain calculation and completeness of the eight slots

### 6.1 Frames and square roots

In a short nonwinding rectangle, choose in each band one participating row $o'$ and a local orthogonal tangent frame $E_{o'}$, and recurse along the vertical chain by $E_z=O_{zy}E_y$. Then $E_y^*O_{yz}E_z=I$. Closed paths in this interval can only backtrack. All the required computational windows of at most $S$ steps and their adjacency lie in the good box. In this frame the actual compression $C_m[I,I]$ is **exactly equal to that of the infinite hole-free straight chain**
$$
 C_m^{(S)}[I,I],\qquad
 C_m^{(S)}=\sum_{k=0}^S[-\alpha_m\Delta_{\mathbb Z}]^k
$$
in three copies. The mean follows the same finite paths, and the same applies to the edge array $dd^*$. Below $C_m^{1/2}$ always means $(C_m^{(S)})^{1/2}$ for this infinite hole-free straight chain, used only to realize expectations of polynomials for the same marginal. It is not taken on the actual cut array, nor is it used to partition supports. We retain the reconstruction of the angular bridge
$$
 Z_y^a=T_y\times(E_y Z_y^{\rm tan})+T_yY_y .
$$
Thus the external derivatives act on $T_y,E_y,E_y^*D_\ell$ and the mean. The variation of the tangent covariance expressed through the scalar kernel $c_m(y,z)$ is $c_m(y,z)(\dot E_y E_z^*+E_y\dot E_z^*)$ and has already been included.

For the straight chain let $z$ temporarily denote a complex variable and set
$$
 F_S(z)=\left(\frac{1-(-z)^{S+1}}{1+z}\right)^{1/2},\qquad
 F_\infty(z)=(1+z)^{-1/2}.
$$
In $|z|<1$ take the branch equal to one at the origin. Choose $\xi>0,\delta'<1$ such that $\rho=\delta e^\xi<\delta'$. On $|z|\le\delta'$ the functions $F_S,F_\infty$ are uniformly bounded and $|F_S-F_\infty|\le C(\delta')^{S+1}$. Cauchy's estimate for the $k$-th coefficient gives this bound times $(\delta')^{-k}$, and the difference of the constant terms is zero. Charging $e^\xi$ per step, $\|\alpha_m\Delta_{\mathbb Z}\|_\xi\le\rho/m^2$, and hence
$$
 \|F_S(\alpha_m\Delta)-I\|_\xi+\|F_\infty(\alpha_m\Delta)-I\|_\xi
 \le C m^{-2},\qquad
 \|F_S(\alpha_m\Delta)-F_\infty(\alpha_m\Delta)\|_\xi
 \le C e^{-cS}m^{-2}.
 \tag{E.13}
$$
The norm is the absolute row and column sum weighted exponentially in distance, and this proof also applies to the actual number of steps. The full-kernel mean uses $(1+z)^{-1}$ and is bounded in the same way. The frame paths do not affect the scalar bounds above.

For each row take an independent standard three-color bridge $B_y^0$ with whitened modes $\xi_m^0(y)$. The centered bridge is realized as
$$
 B_y^0(s)+\sum_{z'\in\mathbb Z} H_{yz'}(s),\qquad
 H_{yz'}=\sum_{m\ge1}\frac{\sqrt2\sin\pi m s}{\pi m}
   [F_S(\alpha_m\Delta)-I]_{yz'}\xi_m^0(z').
$$
For fixed $q<\infty$ we have $\sum_{z'}e^{\xi|y-z'|}\|H_{yz'}\|_{L^q(C^1)}\le C_q\sum m^{-2}$, and the difference from the full kernels has a further factor $e^{-cS}$. The term $H_{yy}$ may be correlated with the bridge of its own row. The law of the first-order paths on finitely many rows read is absolutely continuous by §2.1. The lift is the limit along the same subsequence of polygonal paths, and it also equals the lift of the independent bridge plus these $C^1$ corrections defined by integration by parts. The quantity $\sigma\mu$ is linear in $D$ with finite or full scalar kernels and contains no $g^{-1}$. By the multilinear insertion bounds of §1.2 and Hölder's inequality, the coefficients at each finite order can be summed absolutely source by source. Only the smooth corrections are expanded in this way, and the rough integrals of the independent bridges are kept whole. After substitution into a fixed polynomial, the external derivatives of the connection, mean and frame in a short box up to any fixed order have moment bounds $C\operatorname{poly}(M,p)$. Hence the remaining terms of order five and above still satisfy the remainder bound of §5.1. More specifically, the $k$-th derivative of a constant-field frame extended outward by $l$ steps is at most $C_k(1+l)^k$, because there are insertions at no more than $k$ positions and every other step is isometric. The same bounds on real derivatives can be used for the remainder in a short box along the actual line segment of small fields. In differentiation along $\tau$, each external field or effective Gaussian leg gives $g$ times a power of logarithms, and each normalized external derivative that removes a field leg carries its own $t$. This also proves that the estimates for substitution and truncation of the order hold in the eighth-order norm.

### 6.2 Connections, coefficients and differences from the full kernels

For each vertex specify the independent row sources that occur. Each smooth correction, mean and square kernel carries its actual displacement line. If the intersection graph of sources is disconnected, the cumulant is zero. If it is nonzero, take a connecting tree. Once one origin is fixed, each shared source determines the position of the next origin through two displacement lines and fixed local offsets, including when both lines have length zero. A deterministic vertex with no random legs can occur only by itself. The number of vertices is $\le4$, and the number of legs has a fixed upper bound. We may drop the equality constraints not on the tree and sum using the absolute row and column sums in (E.13), §2.2 and for the mean. As base row for the parallel frame take the row in that strip near the first participating origin. The path length from each origin to it is controlled by the total length of the connecting tree plus a fixed constant. External derivatives and changes of coordinates only add fixed powers of the paths. Let $\mathcal L$ be the sum of the lengths of all these displacement lines plus the number of vertices. For the displacements of the source legs, $u=1+\sum|r_i|_1\le C(1+\mathcal L)$. Hence, per anchor and after removal of the displayed powers of $b$,
$$
 \sum_{\rm sources}|a|e^{c\mathcal L}(1+\mathcal L)^D\le C_D,
 \qquad \sum_{\rm slots}|a|e^{\sigma_*u}(1+u)^2\le C
 \tag{E.14}
$$
for some fixed $\sigma_*>0$, which can be chosen before $L$. The additional products of displacements in the quadratic corrections are paid for by the first bound. In the estimates the sources may be separated. When returning to scalar labels, first perform the complete tensor contractions so that global orthogonal invariance is maintained.

In a common box first compute the numerical cumulant for the same set of origins. Even though the square-root realization has infinitely many sources, the numerical covariance between disjoint windows is zero, so for disjoint terms first set the whole coefficient to zero. For intersecting short windows, use finitely many telescoping steps, line by line, to replace $F_S$, the mean kernels and the second rows by the corresponding full kernels. By (E.13) or the consecutive polynomial differences of §2.2, each difference gives $C_L e^{-c_L M}$ times a fixed polynomial. On a straight chain the tangent kernels require only the frames at the two ends. Distant independent sources do not themselves read the external fields. In the complete expression, the real-field lines leaving the box and the connections between disjoint windows with no numerical counterpart have length at least $c_L M$ and are accounted for separately by (E.14). Specifically, one may compare the two expressions only for $\mathcal L\le c_LM$, paying for all the remaining whole terms by their respective tails. Square-root sources used only for virtual whitening also cancel according to the original marginal. A long term requires load $\le C(1+\mathcal L/M)$. Reserve $e^{c\mathcal L/3}$ for positions and fixed powers, $e^{c\mathcal L/3}$ for any preselected support cost (with $H$ sufficiently large), and the last share for $e^{-c_LM}$. Put the full coefficient in the same term of the canonical graph and restore it with a minus sign in the actual expression. No small-field expansion is performed on long field graphs. The bounds $|y_x|,|w_x|\le Ctu$ hold along the selected good paths, and derivatives add only fixed powers of displacement. These costs can be paid whether or not the paths wind.

### 6.3 Degrees and the slot-by-slot list

For a given term let $v$ be the number of vertices, $d$ the number of explicit factors $g^{-2}$, $k$ the number of Gaussian legs and $n$ the degree in the external fields. Each independent bridge, stabilizer variable, $h$ or smooth random insertion multiplied by $\sigma$ gives one Gaussian leg, whereas $\sigma\mu$ gives only external field legs. Each vertex has at most one $g^{-2}$, and the normalized order is $j=n+k-2d\ge v$. First apply Wick's formula to finite polygonal paths and finitely many correction terms. If a pairing graph in a cumulant has $c$ connected components, its weight coefficient is $\sum_{\pi\vdash[c]}(-1)^{|\pi|-1}(|\pi|-1)!$, which equals $1_{\{c=1\}}$ by $\log(\exp x)=x$. Hence $k$ is even and $k/2\ge v-1$. The convergence of fixed moments and the absolute sums over sources above preserve these zeros. We do not perform absolute Wick sums over the modes of the bare bridge. Set $a=d-k/2\le1$. The net power is $b^a$, and $n=j+2a$. The following covers all possibilities $0\le n\le j+2$. Here $T_{j,n}$ denotes the corresponding term in the negative logarithm, including the net power.

| $j$ | $a=1$ | $a=0$ | $a=-1$ | $a=-2$ |
|---|---|---|---|---|
| 1 | $bP_3$ | linear in the real lift | none | none |
| 2 | $bP_4$ | quadratic, $I_2$ after extraction of the stiffness | $b^{-1}$ constant | none |
| 3 | $bP_5$ | $I_3$ | $b^{-1}$ linear in the real lift | none |
| 4 | $bP_6$ | $I_4$ | quadratic, $b^{-1}J_2$ after extraction of the stiffness | $b^{-2}$ constant |

Contract the spherical tangent legs with $O(2)$-invariant tensors at the anchor. Odd degrees vanish. Centered at the same anchor, take the complete average over spatial reflection, time reflection combined with negation of the real coordinate, and negation of the real coordinate combined with complex conjugation, transforming the paths, all original windows and the masks together. If an origin is not at a lattice site (for example, the midpoint of a strip), first distribute the origin equally among adjacent candidate lattice anchors and then average, reflecting the candidates as well. By translation invariance write the terms linear in the real field as path sums of real differences. After summation over anchors only purely imaginary time differences remain. The constants and the four diagonal affine quadratic coefficients are real. Mixed tangential and real terms are eliminated by $O(2)$, and cross terms between the two axes are eliminated by spatial reflection. All this is done before taking coefficient norms and returning to the canonical masks. Outside the full graph we do not continue to use the cancellations, but retain the original formulas according to (E.12).

## 7 Shapes and the final resetting

Write $a=(a_1,\ldots,a_4)$ and $B(a)=\sqrt{a_1a_2},\ l_q=\sqrt{a_2/a_1},\ l_z=\sqrt{a_4/a_3},\ \chi=\sqrt{a_3a_4}/B(a)$. Initially $\bar a=b(r^{-1},r,R^{-2}r^{-1},R^{-2}r)$. Let $E_{a,n}$ be the degree $n$ good-field term of the full kinetic energy including $B$, with the colors acting on the ambient chords and $\sqrt\chi\,u$. The distance moments of the coefficients of the $k$-th parameter derivatives are $O(b^{1-k})$, by §2.2 and homogeneity of degree one. In tangent coordinates at the same anchor the chord inner product contains only even degrees. Let $\mathfrak h$ denote the four diagonal affine Hessians per anchor, normalized to give one for half the square of a unit slope. The zero-momentum correction gives $\mathfrak h E_{a,2}=a$, with the same value for the numerical energy. Set
$$
 \alpha=\mathfrak h T_{2,2},\qquad
 \kappa=b\mathfrak h\big(T_{4,2}-\tfrac12D_a^2E_{\bar a,2}[\alpha,\alpha]\big)
       = b\mathfrak h T_{4,2},\qquad
 a_-=\bar a+\alpha+\kappa/b .
$$
The second equality holds only because $\mathfrak h E_{a,2}$ is linear. Both $\alpha,\kappa$ are bounded. Let $dB=D_a B(\bar a)[\alpha]$. The operations on the coefficients of the actual eight slots are as follows, where $P_n=b^{-1}T_{n-2,n}$.
$$
\begin{array}{ll}
 P_3=b^{-1}T_{1,3},& P_4=b^{-1}T_{2,4},\\
 P_5=b^{-1}T_{3,5},& P_6=b^{-1}T_{4,6},\\
 I_2=T_{2,2}-D_a E_{\bar a,2}[\alpha],&
 J_2=bT_{4,2}-D_a E_{\bar a,2}[\kappa]
             -\tfrac b2D_a^2E_{\bar a,2}[\alpha,\alpha],\\
 I_3=T_{3,3}-dB\,P_3,&
 I_4=T_{4,4}-D_a E_{\bar a,4}[\alpha]-dB\,P_4 .
\end{array}
\tag{E.15}
$$
Indeed $B(a_-)=b+dB+O(b^{-1})$. When this replaces $b$ as the factor multiplying $P_5,P_6$, or its inverse replaces the factor multiplying $J_2$, the differences start at orders five, six and six, respectively. The further $O(b^{-1})$ remainders for $P_3,P_4$ also start at order five. For the remaining terms in the parameters, the field degree and net power give order at least five term by term. The change of shape in the stiffness energy is made only on retained rows, and $l_q,l_z$ are not forced to be equal. The difference between the numerical rows and the full kernels is treated as in §6.2. In the marked region the actual change is only $O_L(t^2)$ per active row, and zero when deactivated. The direct-tail difference $O_L(t r_e)$ is assigned to the unique owner and paid for by $b r_e^2$ in (E.11).

For each reflection orbit in $I_2,J_2$, subtract its four affine Hessians times symmetric nearest-neighbor half squares. On the sphere take the tangential projection at the anchor, and in the real coordinate take the lifted difference, averaging over the positive and negative directions in both cases. The coefficient of each term is the original coefficient times the product of oriented displacements (normalized for half squares). The short corrections sum to zero, because the two quadratic slots in (E.15) each satisfy $\mathfrak h=0$. To justify this cancellation, first add over each anchor, without masks, short squares that are bounded everywhere and unchanged on the all-good extension. Then return to the mask shared by each original term with all its reflections and corrections, and assign the difference to the covering according to (E.12). The canonical graphs uniformly use the prescribed shortest coordinate paths from the anchor to the displacements and their reflections, including all edges of the corrections. The costs are the original path weight $W(u)=(1+u)^2 e^{\sigma_*u}$ and $W(3)$ for each short correction, and (E.14) pays for the products of displacements. Thus the initial slot bounds include all adjustments in (E.15).

### 7.1 Regular remainders and low orders

Let $f_X$ collectively denote the plateau terms, the orders five and above, the exceptional terms, the full-kernel differences, the parameter rewriting and the remainders of the long-term corrections within the common good graph. At the prescribed support cost $R_f=\sup_o\sum_{X:o_X=o}e^{A_*s_X}[f_X]_8\le C_Lg^{4.6}$. Here and below the reserved exponent may be decreased successively in finitely many changes until it reaches $64$. Along the recorded connected walk of length $O(Ms_X)$ take centers at intervals of $M$, including the initial and final ends, and assign each point read to the $O(M)$ box of a nearby center. For nonwinding terms use (A4)–(A10) of Appendix A §§2–3 with $t'=t,\ M'=M$. Group the reflection orbits by the same anchor center and common mask, and subtract the constant and the entire first differential. Differences from added paths and masks are treated according to (E.12). Shortcuts need only reproduce the first differential at alignment. They are not required to give the same values as paths around holes. The sum of the clipped linear expressions leaves only purely imaginary time coefficients, and the factors of modulus one from restoring the actual phase are assigned to the owners of actual marks.

After the linear subtraction, let $\Delta_X$ be the four affine Hessians on each orbit and $\Delta$ the bulk sum per anchor. By (A8), $\sum e^{A_*s_X}|\Delta_X|\le Ct^{-2} R_f$. Using the bounded short squares $Q$ of (A6), subtract $\Delta_X\cdot Q$ term by term and then use the exact identity for the actual kinetic energy
$$
 E_{a_-}^{\rm num}+\Delta\cdot Q
 =E_{a_-+\Delta}^{\rm num}+
 \left[\Delta\cdot Q-(E_{a_-+\Delta}^{\rm num}-E_{a_-}^{\rm num})\right].
$$
At each anchor put all directions and reflected rows in the same numerical ball. The affine Hessian of the all-good branch in the brackets is zero, since both kernels are exactly normalized on constant slopes. By the fixed distance moments its eighth-order norm is $\le Ct^2|\Delta|$. Outside the graph use only the actual budget for row differences and (E.11). Differentiate the common rotation and translation invariance once more in constant directions. Since the first differential is already zero, the second differential also vanishes on any pair of affine directions containing a constant term. Finally change the displayed prefactor to $B(a_-+\Delta)$, retaining the remaining difference on the mask of the original packet. Its affine Hessian is still zero, and its cost is
$C_L|\Delta|(t^3+J^{-2}t^2)\le C_L(t+J^{-2})R_f$. No further extraction is needed.

### 7.2 Finite rectangles

The support records of this appendix satisfy the finite-torus correspondence lemma. Every finite stencil, kernel path, reverse lookup and mask thickening can be covered by a walk of length $CMs$ and its neighborhood of radius $CM$, and the support load $s$ includes all original paths. Lifting of short records, change of lift and the reverse projection preserve multiplicities term by term. In particular, under a change of lift the whole horizontal bridge changes with its initial lift, $h,Y$ change sign together, the real path is translated, and the two alignments in (E.3) cancel the integer differences. The tangent matrices undergo orthogonal conjugation row by row. In a liftable window the seam is eliminated by signs on whole rows. Finite-range marginals with disjoint numerical supports have no additional identifications, and long closed paths are always retained. When folding produces extra contacts or missing terms, $s\ge c n_{\min}/M$, and the cost is charged to the tree margin of §5 or, for long paths, to the exponential margin of §6.2. The low-order parts of the actual long terms and of all long bulk terms inserted with opposite sign are recorded at their original lengths with a winding label, and no further low orders are taken from them. The constant, linear and quadratic counterterms still use the bounded clipped reinsertion rule. The actual tail differences of the latter two are restored by the actual marks. Hence changing the periods or the seam changes no bulk sum, and in particular does not change $\alpha,\kappa,\Delta$.

## 8 Conclusion for the initial data

All the preceding identities are carried out with respect to $\prod d\omega_2\,dz$ and counting measure on the edge integers. Let $D_{\rm bad}$ be the set of actual marks. The resulting density is
$$
 \exp\!\left(V|\Lambda|+i\theta\sum_{e_t}u_e-E_a^{\rm num}
       -\sum_\gamma1_{X_\gamma} V_\gamma-\sum_X1_X f_X\right)
 \sum_{\Gamma:\,\bigsqcup_{\lambda\in\Gamma}J_\lambda=D_{\rm bad}}
       \prod_{\lambda\in\Gamma}k_\lambda .
$$
Here $V_\gamma$ is (E.15) including the new prefactors, and $\Gamma$ is restricted to families with pairwise disjoint full supports. We have $a_B=\bar a+\alpha+\kappa/b+\Delta$ and
$$
 |\Delta|\le C_LJ^{-1.3}/p^2,\qquad
 \|f_B\|_{8,64}\le C_LJ^{-2.3}.
$$
The phase on the $B$ side is $br/R$ plus the real coefficient corresponding to the purely imaginary linear term, and at the initial level there is no $T^2$ conversion. The constant is given by (E.3), (E.4) and the log determinant of the three-color infinite straight chain. The table of orders preceding (E.15) shows that purely constant corrections start at $g^2$. Therefore
$$
 \begin{aligned}
 V_B&=br-3\log g+V_{\rm init}(r,R)+O_L(b^{-1}),\\
 V_{\rm init}(r,R)&=\log(4\pi/R)-\tfrac32\log(2\pi r)
 -\tfrac32\sum_{m\ge1}\int_{-\pi}^{\pi}
 \log(1+4r^2\sin^2(k/2)/(\pi m)^2)\frac{dk}{2\pi}.
 \end{aligned}
$$
Since $\partial_r$ is dominated by $C m^{-2}$ and $R$ lies in a positive compact range, $V_{\rm init}$ is uniformly Lipschitz. Replacing $g$ by $B(a_B)^{-1/2}$ changes the logarithm by $O_L(b^{-1})$. The normalized standard laws of $Y,h$ contribute no powers of $g$.

On the reference side $a_F=(\beta,\beta,R^{-2}c_x,R^{-2}c_t)$ with phase $\varphi/R$. The nearest-neighbor second row is $\sqrt{\operatorname{diag}(l^{-1},l)-c_0 I}$, and zeros are inserted on the union with the rectangular rows of the heat strip. Split the original positive half energy into the direct term and the second row. On actually marked edges subtract the direct tail and leave the rest of the actual energy to the owner, at least $c\beta r_e^2$ per edge. The second rows of good edges deactivated by marks likewise enter the covering with their original positive half energy. Each row is subtracted only once. Group by intersections of the reverse lookup windows of actual marks and the windows of adjacent plaquettes, and test $dk=0$ on all adjacent plaquettes, taking weight zero otherwise. Every nonflat plaquette has an edge with $|u_e|\ge P/4>t$, so this rule is exact. The grouping is unique, the support radius is $CM$ and the tree cost is as in §5. We have $f_F=0$, and the eight reference slots are zero.

By the independent reserve for actual marks in (E.11) and the regrouping of coverings, $\|k_B\|_{64}+\|k_F\|_{64}\le e^{-c_Lp^2}$. At the initial level the restricted bound is $e^{-F_0}=1$, and curvature on the reference side has weight zero. No later cost is used in advance. The two sets of initial rows, at their respective shapes, satisfy the rectangular and nearest-neighbor input conditions of the free-kernel appendix. For any triangular weights fixed later, use the coefficient bounds for (E.15) after adjustment and control of the seventh-order difference by the regular eighth-order norm to obtain
$$
 U_N\le C_L\left(1+
 \frac{J^{-2.3}}{\sqrt J\,J^{-2.05}}+
 \frac{e^{-c_Lp^2}}{\sqrt J\,e^{-p^{1/4}}}\right)=O_L(1),
 \qquad |\lambda_N-x|\le C_L .
$$
Here $x=\bar a-a_F$. We only bound the distance between the initial value and the bare difference, without requiring that the shooting has already succeeded. In the first step the difference between the histories of the two sets of initial rows is absorbed by the separate bounds with $L^{-h}=1$.
