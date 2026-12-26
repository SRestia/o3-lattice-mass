# Appendix S. Paired spectrum, heat trace and the finite-circumference parity cost

[Back to the main text](main.md) · [P. The polar heat loop and the scalar equation](appendix-P.md)

This appendix computes the norms of the polar heat-loop transfer operator of Appendix P §P.1 on the two sectors of particle-number parity. The particle number is denoted by $n$ and the number of discrete rows by $h$. We first construct an actual eigenbranch of the contact form in a range of particle numbers that grows with the circumference. It is identified through the large-circle limit at fixed particle number. We then extract the eigenvalue of the heat loop on this branch, and finally use the Gram representation of the heat loop to prove that the maximizers lie in the range already computed. The particle number $n$ of this appendix corresponds to $d$ in the main text, and the row number $h$ corresponds to $n$ in the main text. Below, $d(x)=Z^\prime(x)$ in (5) is a density, the local $d=1/2-j$ in §S.4.2 is an energy-level difference parameter, and the positive increment in §S.5.1 is always written $y$. The letter $c$ denotes the contact strength, while the subscripted constants $c_0,c_1$ are defined separately.

## S.0 Statement and inputs

Fix $D_0>0$ and the two positive constants in the comparison for the circumference, and let $b\to\infty$. The constant $C_{\rm band}>0$ of the particle band below is arbitrary but fixed. Let
$$
 W_*\asymp b^{-1}e^{2\pi b}(\log b)^{D_0},\qquad
  \tfrac12 b^2\le n/W_*\le b^2+C_{\rm band} b,\qquad n=2M+\ell,\quad \ell=0,1 .
$$
On the ordered chamber $0<X_1<\cdots<X_n<W$ we use Lebesgue measure, and the one-particle color space is $V=\mathbb C^3$. Put
$$
 s=3^{-1/2}\sum_{a=1}^3 e_a\otimes e_a,\quad K_0=3ss^\dagger,\qquad
 H_c=-\sum_t\partial_t^2+2c\sum_{r<t}\delta(X_t-X_r)(2I-K_0)_{rt}.
$$
We take periodic bosonic boundary conditions. $T_n$ is the heat-loop Gram kernel on $\mathcal M=(U(1)\times S^2)/\mathbb Z_2$ defined in §P.1.1, with weight $b^{2n}$ and row energy $E_{qj}=(q^2+j(j+1))/2$, where $j\in\mathbb Z_{\ge0}$, $q\in\mathbb Z$ and $j\equiv q\bmod 2$. We use the following conclusions of §P.1.2–3.

* The ground state of $H_c$ in the sector of magnetization $\ell$ is simple and can be taken nonnegative in the static spherical basis $((e_x+i e_y)/\sqrt2,e_z,(e_x-i e_y)/\sqrt2)$. In this basis the three nonzero components of $s$ are positive.
* $T_n$ commutes with $H_1$ and attains $\|T_n\|$ on the above ground-state line. With a common phase twist $\zeta$ the operators still commute, the heat-label weight of the kernel is multiplied by $e^{i\zeta q}$, the boundary condition is multiplied by $e^{i\zeta}$, and the twisted kernel conjugated to the periodic domain is analytic.

This appendix keeps the convolution notation of §P.2,
$$
 P_a(x)=\frac a{\pi(x^2+a^2)},\quad K=P_3+P_2-P_1,\quad D=I-K,\quad
 S=(2\cosh\pi x)^{-1},\quad H=P_{1/2}-P_{5/2}=DS .
$$
For an endpoint $A\ge0$, the subscripts $i,o$ denote restriction to $(-A,A)$ and to its complement, respectively. Let $\rho_A=1/\pi+K(\rho_A)_i$ and $N(A)=\int(\rho_A)_i$. By §P.2.1 and §P.2.4 we have the following bounds with uniform constants.
$$
 \begin{gathered}
 D_i\ge c_0/(1+A),\qquad c_0\le\rho_A\le C(1+A),\qquad
 \rho_A(x)\ge c_0\sqrt{1+A}\quad (||x|-A|\le1),\\
 N'(A)=2\pi\rho_A(A)^2,\qquad
 N'(A)\asymp 1+A .
 \end{gathered}
$$
Take $p(x)=4\log b-\log((x^2+1)(x^2+4))$ and $f(x)=\log(b^2/(x^2+9/4))$. Following §P.2.1 and §P.2.4–5, choose the endpoint $B_*$ through $\epsilon=p+K\epsilon_i,\ \epsilon(B_*)=0$. The function $\epsilon$ is positive inside and negative outside, $\|\epsilon'\|_\infty\le C$, and
$$
 B_*\sim 2b,\quad e^{-\pi B_*}\asymp b^{3/2}e^{-2\pi b},\quad
 2N(B_*)=b^2+O(b),\quad m_*=(H*\epsilon_i)(0)-f(0)\sim128\pi b e^{-2\pi b}.
$$

**Finite-circumference theorem.** Write $\tau_\ell=\max_{n\equiv\ell\,({\rm mod}\,2)}\|T_n\|$, where $n$ runs over all nonnegative integers and the circumference is $W_*$. For every $n$ in the above band there are, at $W=W_*$, real centers $u_a$ solving (4) below, and
$$
 \log\|T_n\|=\sum_{a=1}^M p(u_a)+\ell f(0)+O_L(W^{-L})
 \qquad\text{for every fixed }L>0. \tag{1}
$$
If $C_{\rm band}$ is taken sufficiently large, then all maximizers of both parity sectors lie in this band. Put $\mathcal P(b)=\pi^{-1}\int_{-B_*}^{B_*}\epsilon$. Then
$$
 \log\tau_\ell=W_*\mathcal P(b)-\ell m_*+O(W_*^{-1}),\qquad
 \log\tau_0-\log\tau_1\sim128\pi b e^{-2\pi b}.
$$
Except for the large-circle limit at fixed $n$ used to identify the ground state, all errors are uniform over the particle band. Below, $P(b)$ denotes a fixed polynomial bound that may be enlarged from one occurrence to the next. $c_0,C$ denote positive constants, and $c$ is reserved for the contact strength. By the positive trace decomposition of §P.1.1, $\tau_\ell$ is also the base given by the largest eigenvalue in $\sum_{n\equiv\ell\ {\rm mod}\,2}\operatorname{Tr}T_n^h$. Indeed, this sum lies between $\tau_\ell^h$ and $\tau_\ell^{h-1}Z_{\rm row} e^{b^2 W_*}$.

## S.1 The spectrum on the line and the strong-coupling ground-state criterion

### S.1.1 Exchange and removable hyperplanes

We first work in the ordered chamber $X_1<\cdots<X_n$ on the line. The closed quadratic form is taken from the fully labeled definition in §P.1.2, with the circle replaced by the line. Along a contact face the antisymmetric trace vanishes, and the symmetric projection of the normal derivative satisfies
$$
 \tfrac{I+P}{2}(\partial_{a+1}-\partial_a)\psi
 =c(2I-K_0)\psi .
$$
Here $P$ exchanges the adjacent colors. Indeed, the antisymmetric component is odd under reflection into the neighboring chamber, so only the normal derivative of the symmetric component has a jump. In the difference coordinate $X_{a+1}-X_a$ the normal kinetic energy is $-2\partial_{\rm diff}^2$, and the difference derivative jumps by $c(2I-K_0)\psi$ across the face. Hence a wave that is smooth in each chamber and can be integrated by parts at these faces and at infinity satisfies the weak equation as soon as it satisfies the above condition and the equation in the interior. If the current adjacent momenta, left minus right, differ by $x$, put $t=x/(ic)$. Substituting $e^{i\sum k_aX_a}$ and its adjacent exchange term shows that the coefficient after the exchange equals the following expression times the original coefficient
$$
 \check R(t)=\frac{tP-2I}{t+2}+\frac{2tK_0}{(t-1)(t+2)} .
$$
$P$ is the exchange of the two colors. On total spin $2,1,0$ the coefficients are, in order, $(t-2)/(t+2),-1,(t+1)/(t-1)$. Hence $\check R(t)\check R(-t)=I$.

**Proof of the braid relation.** We establish at the same time the site exchange relation needed below. Let $(S_a)_{bc}=-i\varepsilon_{abc}$ be the spin-one matrices and $\boldsymbol\sigma$ the Pauli matrices. Using $c$ as the unit of momentum, set $N_r(w)=wI-i\boldsymbol\sigma\cdot S^{(r)}$. With $X=x/c$ we have
$$
 \check R(X/i)N_2(w+X)N_1(w)
 =N_2(w)N_1(w+X)\check R(X/i).
$$
To prove this identity, let $Y=S^{(1)}\cdot S^{(2)}$ and $D_s=S^{(1)}-S^{(2)}$. In both products of the two middle matrices the Pauli scalar part is $w(w+X)-Y$, and the vector part is
$$
 -i(w+X/2)(S^{(1)}+S^{(2)})+
 \tfrac12(\mp iX D_s+[Y,D_s]),
$$
with the upper sign for the left-hand side, since $[Y,D_s]=2i S^{(1)}\times S^{(2)}$. Both the total spin and $Y$ commute with $\check R$. The operator $D_s$ connects only two blocks of opposite exchange parity. From the values $y_J=1,-1,-2$ of $Y$ on $J=2,1,0$, the remaining identities are exactly
$$
 \check R_{J'}(t)(t+y_{J'}-y_J)
 =\check R_J(t)(-t+y_{J'}-y_J),\quad
 (J',J)=(2,1),(0,1)
$$
and their reverses, which hold by direct substitution.

This also proves that the two adjacent exchange words $121,212$ on three sites are equal. Both intertwine $\prod_{r=3}^1N_r(z-k_r/c)$ with the product in which the site momenta are in reversed order, and they act on the all-up state as the same scalar, because each pair is exchanged exactly once. Let $B(z)$ be the upper right entry of this product. Take $k_a/c=R d_a$ with $d_a$ real and distinct. As $R\to\infty$,
$$
 B(k_a/c)\big/\prod_{r\ne a}((k_a-k_r)/c)\ \longrightarrow\ -iS_a^- .
$$
Take the zeroth, first or second power of each normalized element in a fixed order and apply the product to the all-up state. The limits give the whole spin-one tensor basis up to nonzero constants. Hence for generic parameters these vectors span the entire space. The intertwining and the equality on the all-up state imply that the two words agree on this family, and rationality then extends the equality. Together with the commutation of disjoint exchanges and $\check R(t)\check R(-t)=I$, this shows that the coefficient of any ordering is independent of the chosen exchange word.

A pair block $AB$ has initial momenta $u-ic/2,u+ic/2$ and color $s$. We call its members lower and higher. The exchange that reverses the order within the pair can be placed at the first step, and that term vanishes because $\check R(-1)s=0$. Now $t$ denotes the difference of the centers of the left and right blocks divided by $ic$. In the three-body case $ABC$, $C$ is an unpaired particle. In the four-body case $ABCD$, $CD$ is another pair. We denote vectors by $e=s_{12}s_{34},g=s_{14}s_{23},h=s_{13}s_{24}$, and in the three-body case we delete position 4 and replace its partner by the color of the unpaired particle. The block exchange scalars are
$$
 S_{21}=\frac{(2t-5)(2t+1)}{(2t-1)(2t+5)},\qquad
 S_{22}=\frac{(t-3)(t-2)(t+1)}{(t-1)(t+2)(t+3)}.
$$
Multiplying the local matrices gives the full table
$$
 \begin{array}{c|l}
 ABC &e\\
 ACB &-4e/(2t+5)+4(2t+1)g/((2t-1)(2t+5))+(2t+1)h/(2t+5)\\
 CAB & S_{21}g\\ \hline
 ABCD & e\\
 ACBD &-2e/(t+3)+2(t+1)g/(t(t+3))+(t+1)h/(t+3)\\
 ACDB,\ CABD &(t-2)(t+1)g/(t(t+3))\\
 CADB & (t-2)(t+1)(2e/(t-1)-2g/t+h)/((t+2)(t+3))\\
 CDAB &S_{22}e
 \end{array}
$$
The table can be recomputed directly with three column vectors. $P_{12}$ exchanges $g,h$, $P_{23}$ exchanges $e,h$, $K_{0,12}$ sends the three columns to $3e,e,e$, respectively, and $K_{0,23}$ sends them to $g,3g,g$. In the four-body case the last two slots are treated like the first two. Starting from the initial row, first exchange $B,C$, with parameter $t+1/2$ in the three-body case or $t+1$ in the four-body case. Then exchange $A,C$, with parameters $t-1/2,t$, respectively. In the four-body case one can also exchange $B,D$ with parameter $t$, and after both of these exchanges exchange $A,D$ with parameter $t-1$. When the unpaired particle is on the left, reflect the slots and negate all momenta, with $t$ still computed as initial left minus right. Between real centers the block exchanges are all unitary.

In the three-body case the last two terms have residues $\pm 2g/3$ at $t=1/2$, where $C,A$ have the same momentum and the plane-wave phases agree. In the mirror image with the unpaired particle on the left, the unpaired particle and the higher member have the same momentum. In the four-body case the residues of the four middle terms at $t=0$ are, in order, $(+,-,-,+)2g/3$. Here $B,D$ have the same momentum, and the terms still cancel separately according to whether the first position is $A$ or $C$. At $t=1$ the residues of $CADB,CDAB$ are $-e/3,e/3$, $A,D$ have the same momentum, and they also cancel in the full wave. In what follows, lowering a new center uses only $0\le\Re t\le1/2$. The analytic adjoint in which the first position of the new pair is prescribed to be the lower member retains only $ABC,ACB$ in the three-body case and only $ABCD,ACBD,ACDB$ in the four-body case. We first take the conjugate transpose at real centers and then continue holomorphically, so $t$ in the coefficients is replaced by $-t$, and the four-body cancellation at zero still takes place within the three retained terms. Hence the restricted adjoint is also regular in the same closed strip.

**Adding arbitrarily many other carriers.** A carrier means an unpaired particle or a pair. When the initial order of the carriers is changed, the sum preserving the lower-higher order is only multiplied on the right by the corresponding block exchange or its inverse. Indeed, one first completes the block exchanges and then sorts from the new order to each final arrangement, and the claim follows from independence of the exchange word. When a prescribed new pair occupies the first slot, we always keep the new pair in the initial first position and rearrange only the other carriers.

Consider a generic point of any candidate polar hyperplane. By moving blocks, bring the two carriers involved to the front while preserving their relative order. The moves do not exchange these two carriers with each other, so the block matrices that occur are regular and invertible at a generic point. In the restricted case, if the carriers involved include the new pair, it still stays first. If only other carriers are involved, perform the same moves behind the fixed first pair, taking these two carriers as one contiguous interval and the rest as the two contiguous intervals to its left and right. Apply the following parabolic decomposition to these initial intervals. Given a final order, first arrange the labels within each interval in the order in which they finally appear, and then interleave the intervals while preserving the internal order of each. The decomposition is unique, because deleting the other labels from the final order reads off each internal order. The inversion number is the sum of the internal inversion numbers and the number of inversions between intervals, so this procedure can be realized by a shortest exchange word. When the first slot is constrained, both the internal order of the corresponding interval and the final interleaving fix the first slot, and this enumerates exactly all allowed terms.

Fix the other internal orders and the slot sets of the interleaving. The two terms that cancel in the local table involved have the same list of momenta in each slot at the pole. The subsequent matrix of the interleaving is therefore the same regular matrix, and the plane-wave phases also agree. For the restricted adjoint the same argument applies with transposition and reversed order. This removes the entire polar part along the hyperplane at a generic point, including any multiple factors that may occur in the original expansion. After the finite sum is put over a common denominator the numerator is entire. Perform local power-series division by the corresponding linear factor. The low-order coefficients vanish on a dense open subset of the hyperplane and hence also at its intersections with others. Dividing out the distinct factors one at a time gives the required regularity in the closed strip.

### S.1.2 From high contours to the real line

Let $l+2m=n$. Take $l$ real unpaired particles $k$ and $m$ real pair centers $u$. Keep the original color of each unpaired particle, insert the color $s$ for each pair, and form the tensor product in the prescribed carrier order. At $X$ take the sum of plane waves over all permutations preserving the lower-higher order, with coefficients generated as above, and denote it by $E_X^{lm}:V^{\otimes l}\to V^{\otimes n}$. In the ordered chamber on the line the heat kernel equals
$$
 \sum_{l+2m=n}\frac{(2c)^m}{l!m!}
 \int E_X^{lm}(E_Y^{lm})^\dagger\,
 e^{-s_0(\sum k^2+2\sum u^2-mc^2/2)}
 \prod\frac{dk}{2\pi}\prod\frac{du}{2\pi},\qquad s_0>0 . \tag{2}
$$

We start from the integral over $n$ unpaired particles, using $E_X^{n0}$ at $X$ and only $e^{-i\sum k_jY_j}I$ at $Y$, with Gaussian $e^{-s_0\sum k_j^2}$. The integration lines are $\Im k_j=\alpha_j$, where $\alpha_n=0,\ \alpha_j-\alpha_{j+1}>2c$. The heat equation and the interface conditions hold by construction. For $\Im x>c$ we have
$$
 \check R(x/(ic))=P+\int_0^\infty e^{ixu}
 (2ce^{cu}\Pi_0-4ce^{-2cu}\Pi_2)\,du ,
$$
where $\Pi_J$ is the projection onto spin $J$. Each inversion of $i<j$ introduces a variable $u_{ij}\ge0$, including an atom at zero. Let $p(i)$ be the slot of label $i$, $d=\sum u_{ij}(e_i-e_j)$ and $z_i=X_{p(i)}+d_i$. Integrating over the momenta gives a real Gaussian convolution at $z$. If the first slot not fixed by a nonidentity permutation is $r$ and its label is $j>r$, then $z_r\ge X_{p(r)}> X_r\ge z_j$. For initial data supported in a compact subset of the chamber, $z$ is at a uniform positive distance from the support. Moreover,
$$
 \sum u_{ij}\le-\sum i d_i\le C_n|d|,\qquad
 \sum_i X_{p(i)}d_i=\sum u_{ij}(X_{p(i)}-X_{p(j)})\ge0 .
$$
Hence $|z|^2\ge |X|^2+|d|^2$. Where $|z|$ is bounded use the positive distance above, and where $|z|$ is sufficiently large use in addition $|z-Y|\ge |z|/2$. The nonidentity terms are thereby bounded by $C s_0^{-n/2}e^{-\delta/s_0}$ times an integrable Gaussian in $X,u$, with constants depending on the initial data and on $c,n$. The identity term gives the standard initial value. On compact time intervals in $s_0>0$, the integrations by parts and the space and time derivatives are likewise controlled by Gaussians.

Specifically, for smooth initial data with compact support in the ordered chamber, the high-contour formula gives on every compact positive time interval a continuously differentiable $L^2$ vector whose second spatial derivatives inside each chamber are in $L^2$. By absolute convergence we may first interchange the high-contour Gaussian and the half-line integrals, since $\alpha_i-\alpha_j>2c$ for every inversion. After the real Gaussian transform is carried out, derivatives of finite order produce only additional polynomials that the Gaussian absorbs. The above bounds therefore extend to the closed faces. Vanishing of the antisymmetric trace gives $H^1$ regularity of the extension by simultaneous permutation. In the chamber-by-chamber integration by parts, the derivative jumps at the contact faces are canceled by the projection equation of §S.1.1, and the intersections of faces have surface measure zero. At infinity, use a cutoff and then remove it by the Gaussian bounds. Hence the weak equation of the closed form holds for all symmetric $H^1$ test functions, and since the time derivative is in $L^2$, the solution lies in the operator domain at every positive time. The trace estimate in the difference coordinates gives the lower bound $-C_{n,c}$ for the closed form. The difference $v$ of two heat solutions with the same initial value satisfies $\partial_{s_0}\|v\|_2^2\le 2C_{n,c}\|v\|_2^2$. Integrating from a positive time and then using the limit at the initial time gives uniqueness. The high-contour formula therefore equals the heat semigroup.

Now lower $\xi_n,\ldots,\xi_1$ in succession. When $h$ unpaired particles remain on high contours, the suffix with $l+2m=n-h$ has weight $(2c)^m/(l!m!)$, and the spatial factor in the integral is
$$
 E_X^{h+l,m}(\xi,k,u)\,
 (I_{V^{\otimes h}}\otimes (E_{Y_{h+1:n}}^{lm}(k,u))^\dagger)
 \,e^{-i\sum_{a=1}^h \xi_aY_a}.
$$
The Gaussian is taken with the sum of the squares of the actual momenta. The initial order consists of the unpaired particles on high contours followed by the blocks of the suffix. The continuation of the adjoint means $E(\bar z)^\dagger$. At real parameters, changing the initial block order of the suffix gives the same unitary exchange on both sides and leaves the product unchanged. By continuation this equality also holds for the later complex parameters.

* The part in which $\xi_h$ is lowered to the real axis is the adjoint for which the first slot of the new suffix is a prescribed unpaired particle. This is seen by placing the new unpaired particle first. For the new suffix $l',m'$ the old weight is $l'$ times the new weight, and after symmetrizing over the $l'$ choices each unpaired particle in the first slot gets the new weight.
* When an old pair is crossed, the mirror image of the three-body table has already excluded extra residues. When an old unpaired particle $p$ is crossed, the only pole is at $\xi_h=p+ic$. Put $p$ at the front of the old suffix and let $x=p+ic$. The words that exchange these two adjacent unpaired particles can begin with that exchange, and words without this exchange do not contain this denominator. Lowering the contour gives $-i$ times the residue $2ic\,ss^\dagger$. We thus obtain $2c$ and, on the $X$ side, a singlet arranged in the order $p,x$ with center $u=p+ic/2$. The words remaining after the exchange enumerate exactly all permutations preserving the lower-higher order of this pair, as is seen from the decomposition of §S.1.1. More explicitly, at a generic point, exchanging the two initially adjacent labels first reduces the remaining inversion number by exactly one. The subsequent exchanges after the residue act on $s$ and produce precisely the new $E_X$, while $s^\dagger$ remains at the input color end.

  We check the $Y$ side term by term. Omit the first $h-1$ identity unpaired particles. Let $R_\pi$ denote the exchange matrix, including the color insertions of the other pairs, that reaches the permutation $\pi$ when the old suffix is initially $p,\text{the other carriers}$. After the residue on the $X$ side is taken, the color contraction of this term of the old adjoint becomes
  $$
   (s^\dagger\otimes I)(I_V\otimes R_\pi^\dagger).
  $$
  Before the adjoint is taken, the new restricted wave has the new pair as its first pair, with the lower member fixed at $Y_h$. All exchanges take place only behind it, and the suffix initially consists of the higher member and the original other carriers. To form the analytic adjoint one must first construct this wave with $\bar u$ and then take the conjugate transpose. At $u=p+ic/2$ we have $\bar u+ic/2=p$, so the suffix exchanges and insertions are exactly $R_\pi$. Moreover $\overline{\bar u-ic/2}=x$, so the phase of the first slot is $e^{-ixY_h}$. This gives the same contraction as displayed and all the old phases. Conversely, deleting the fixed first slot from the new restricted order and regarding the remaining higher member as an unpaired particle uniquely recovers $\pi$. This proves the identity at the adjoint end without invoking completeness of the other permutations or colors.

  In the Gaussian, $x^2+p^2=2u^2-c^2/2$ and $dp=du$. When $u$ is lowered to the real axis, the strips crossed by both the full wave and the restricted adjoint have been checked in §S.1.1. The old suffix is $l'+1,m'-1$. Multiplying by the number $l'+1$ of choices of an old unpaired particle and then by $2c$ gives $m'$ times the new weight, and after symmetrizing the new and old centers each first pair gets the new weight.

The cases for the first slot are mutually exclusive and exhaustive. The unpaired particles on high contours that have not been moved always stay at a positive distance from the candidate poles, because they lie only to the left in the initial order, the imaginary parts of the differences exceed $2c$, and the poles of the local forward exchanges are only $ic,-2ic$. In moving the contours we first take the other momenta pairwise distinct and compute each residue separately as above. There are no nonremovable crossing poles on the initial and final lines, and the expression obtained from the residue at a crossed pole of an unpaired particle is again the full wave of the new pair times the restricted adjoint. The method of product circles in §S.1.3 gives uniform bounds for bounded $X,Y$ and hence Gaussian domination, so there is no need to estimate individual waves before cancellation. This yields (2). For the vertical edges of the rectangular contours, first fix the other momenta and then let the real part tend to plus or minus infinity. Since the distance by which the line is moved is fixed and the rational factors involving this variable are bounded for large real part, the vertical edges are suppressed by the Gaussian. Finally, Fubini's theorem is applied step by step, using absolute integrability of the two horizontal edges and of the combined residue expressions. Specifically, in one lowering step, temporarily remove the coincidence set of the other real parameters. For each denominator hyperplane to be canceled, use its defining linear form as a local transverse coordinate. By §S.1.1, the transverse Taylor coefficients of the numerator over the common denominator vanish identically up to the multiplicity of the denominator minus one. After one factor is divided out, the original order of vanishing persists at generic points of the remaining hyperplanes, so no additional polar part is left at intersections. On the two horizontal lines and on the new center line after the residue has been taken, the denominators that are not canceled are at a fixed separation from these lines. For those that are canceled, the product-circle bound of the next subsection gives control by a polynomial times a real Gaussian, uniformly on compact sets of positions. The removed parameter set of measure zero can therefore be restored after the residues are combined.

Let the $(l,m)$ component of $\mathcal F_c$ be the integral over positions against the adjoint in (2) multiplied by $[(2c)^m/(l!m!)]^{1/2}$. The spectral space is the direct sum with the product measures $dk/(2\pi),du/(2\pi)$. For the shifted operator $H_c+Mc^2/2$ the spectral variable on the right-hand side is
$$
 \Lambda=\sum k^2+2\sum u^2+(M-m)c^2/2\ge0.
$$
First let $s_0\downarrow0$ on compactly supported initial data. Strong continuity and monotone convergence give an isometry, which then extends by density. The shifted semigroup has norm at most 1, so the shifted form is nonnegative, and the limit of $(1-e^{-s_0\Lambda})/s_0$ shows that the form energy equals $\int\Lambda|\mathcal F_c\psi|^2$. We need only $\mathcal F_c^*\mathcal F_c=I$.

### S.1.3 The strong-coupling limit and the quantifiers needed for positive overlap

Fix $n,W_0$ and let $c\to\infty$ on the circle of circumference $W_0$. We first prove decay for real spectral variables of arbitrary size. Take the connected components of the union of the closed intervals between the slots occupied by each pair. An unpaired particle enclosed in a component is assigned to that component, and each outer unpaired particle forms a component of its own. Group together the permutations for which the slot set and the carrier set of every component are the same. The wave matrix of each group is bounded by
$$
 C_n\exp\!\left(-c\,\sum_I\operatorname{span}(X_I)/4\right). \tag{3}
$$
The plane-wave factor of each term contributes $-c/2$ times the sum of the pair separations, and this sum is at least the sum of the spans of the components. Near the real axis the only apparent poles are those where two centers coincide. The four-body cancellation of §S.1.1 takes place within a group, because exchanging the two equal higher members preserves the union of the two overlapping intervals and also the carriers of the component. First divide all momenta by $c$. Among $\binom n2+1$ successively smaller, mutually disjoint closed annuli $[r,100n^2r]$, at least one contains none of the distances between two points. Form clusters by joining points at distance $<r$. The cluster diameters are $\le nr$ and the distances between clusters are $>100n^2r$. For the variables take integration circles centered at the original values with distinct radii $3nr,6nr,\ldots,3n^2r$, where the largest candidate radius is taken in advance to be $<1/(16n)$. On the product of the circles all denominators are bounded away from zero by a constant depending only on $n$, and a single rational exchange is bounded also for large parameters. For each component first extract the common phase at its left endpoint, which has modulus one at real parameters. The perturbation of the remaining phases costs at most $c\sum_I\operatorname{span}(X_I)/4$. The group sum is regular, so Cauchy's formula gives (3). For the contour endpoint estimates of §S.1.2 one can likewise choose the annulus according to the distances to the denominator hyperplanes. When there are nonzero imaginary offsets, only finitely many differences with fixed offsets need to be considered simultaneously. If the modulus of such a difference is less than $r$, use the difference of the two radii as a lower bound. If it is greater than $100n^2r$, use the distance minus the sum of the two radii. The number of candidate annuli is taken larger than the number of these differences.

Use a nonnegative, smooth, permutation-symmetric quadratic partition of unity $\sum_\alpha\vartheta_\alpha^2=1$ such that on each support all points are at a fixed positive distance from the assigned seam. One can take $n+1$ seams with mutually disjoint small neighborhoods, first form product cutoffs and then normalize the squares. Cut the local state open along its seam, unfold it to the line and extend it by zero. If $\|\psi\|=1$ and the shifted form energy has a fixed upper bound, the IMS formula shows that the sum of the local shifted form energies is at most this upper bound plus $\sum_\alpha\|\,|\nabla\vartheta_\alpha|\psi\|^2=O(1)$. All terms are nonnegative. Here, on the interval avoiding the seam, the points are reordered along the circle from the starting point, the colors are cycled in the same order, and the chamber measure is unchanged. The sum of the contact terms is preserved by the quadratic decomposition, and extension by zero adds no contact or boundary terms. Apply $\mathcal F_c$ to each local state and discard the spectral coefficients with $m<M$ and those for which any momentum or center has modulus $>R$. The loss in squared norm is $O(c^{-2}+R^{-2})$. Reconstruct with $\mathcal F_c^*$ and restrict to the bounded support box, which does not increase the loss. Specifically, the kinetic cross terms of the localization contain $\sum_\alpha\vartheta_\alpha\nabla\vartheta_\alpha=0$. On the spectral side the two discarded parts satisfy $\Lambda\ge c^2/2$ or $\Lambda\ge R^2$, respectively, so the bounds on the squared loss can be summed over the finitely many local states.

Fix $R$. A group with overlaps or enclosed unpaired particles has at least $M+1$ gaps subject to the decay, because a component containing $p$ pairs and $s'$ enclosed unpaired particles has $2p+s'-1$ internal gaps. By (3), the square of the Hilbert–Schmidt norm of the corresponding reconstruction kernel is $O_R(c^M c^{-M-1})$. Everything that remains consists of adjacent blocks. Each slot assignment has the coordinate chart
$$
 q_a=(X_r+X_{r+1})/2,\quad z_a=c(X_{r+1}-X_r),
$$
together with the positions $v$ and colors of any unpaired particle, and the function is multiplied by $c^{-M/2}$. On the chart where the distances between centers and unpaired particles are all $>\delta$ and $0<z_a<Z$, different assignments are suppressed by the fixed positive separation, and the normal factor of the kernel for the same assignment is exactly $e^{-\sum z_a/2}$. Since $S_{22}(0)=-1,\ S_{21}(0)=1$, the reconstruction kernels for the same assignment converge in Hilbert–Schmidt norm on each chart. Indeed, the Jacobian of the $M$ gaps is $c^{-M}$, and the factor $(2c)^{M/2}$ in the kernel cancels the factor $c^{-M/2}$ on the chart up to a fixed factor. On a fixed spectral box and position chart, (3) gives control by a constant times $e^{-\sum z_a/4}$, which is square integrable. If the chart kernels satisfy $A_c\to A$ and the spectral coefficients satisfy $v_c\rightharpoonup v$, then $\|(A_c-A)v_c\|\le\|A_c-A\|_{\rm HS}\sup_c\|v_c\|\to0$, and compactness gives $Av_c\to Av$, so we obtain strong convergence in the chart. For fixed $R$, the kernels for the same assignment are uniformly bounded in the center coordinates and have the above exponential decay in the normal direction. The squared loss from the excluded collision neighborhoods and from long normal coordinates is therefore $O_R(\delta+e^{-Z})$. For fixed $\delta,Z$ the charts are eventually mutually exclusive. First take a common diagonal subsequence over integers $R,Z$ and positive rational $\delta$ tending to zero, and then let $R$ increase. By the uniform bound on the discarded spectral coefficients, the limit on each chart exists and has the form
$$
 f_{\alpha,p}(q,v)\exp(-\sum z_a/2)\bigotimes_{a=1}^M s_a .
$$
To explain the conclusions on total mass and inner products, let $J_{\alpha,p,\delta,Z}$ be the restriction to the above position chart, the change of variables and multiplication by $c^{-M/2}$, where the chart index $p$ specifies the slots occupied by the adjacent pairs. The centers are ordered, and we require their distances to the endpoints of the interval also to be greater than $\delta$. The square of the reconstruction kernel additionally discarded for this purpose is at most $O_R(\delta)$. Each bounded spectral kernel on a chart converges pointwise on a fixed box and is bounded in absolute value independently of $c$, so weakly convergent spectral vectors become strongly convergent after application of these kernels. The separation conditions between the charts make the charts for the same $\alpha$ eventually mutually exclusive, so the combined chart operator is a contraction. Apply these operators to the original local states and to the reconstructed states with spectral cutoff. The combined results differ in norm by at most $C(c^{-1}+R^{-1})$. Hence on any fixed chart all the cutoff limits form a Cauchy sequence as $R\to\infty$, and the states without cutoff also converge strongly. The restrictions to nested charts are compatible, and the limits still have the normal factor and the fixed singlet colors of the above formula. The limit superior of the norm outside the charts is at most
$$
 C/R+C_R(\delta+e^{-Z})^{1/2},
$$
by the tails of the cutoff, the estimate for overlapping groups and the bounds on the squared kernels of the adjacent assignments outside their own charts. First choose $R$ large and then $\delta$ small and $Z$ large. The sum of the squared norms of the limits over all $\alpha,p$ is then $1$, because $\sum_\alpha\vartheta_\alpha^2=1$. In the same way, the Cauchy–Schwarz inequality shows that the inner product of two sequences is also preserved. There is no local limiting mass where $\vartheta_\alpha(q,0,v)=0$, because for fixed $Z$ the original cutoff differs from its value at the centers by $O_Z(1/c)$ and the state without cutoff has norm 1.

Suppose that the normalized eigenbranch of magnetization $\ell$ has shifted energy bounded above and that, after one common phase adjustment, the center coefficient of **every subsequential limit on every chart** is strictly positive almost everywhere where $\vartheta_\alpha(q,0,v)>0$, with the unpaired particle in state $+$. Then for large $c$ this branch must be the ground state. By the variational principle and §P.1.2, the true ground state has the same upper energy bound and can be chosen nonnegative. If along an unbounded sequence the branch is not the ground state, the two sequences are orthogonal, and we take a common convergent subsequence. The limit of the true ground states has total norm 1, and its singlets and the possible $+$ are fixed. Hence the sum of the inner products of its nonnegative center coefficients with those of the given branch is strictly positive, a contradiction. It is not enough to require positivity only on those charts where the limit does not vanish identically.

## S.2 Real centers and actual roots

### S.2.1 The real center equations continued in the circumference

Let $e_a(x)=(x+ia)/(x-ia),\ r=1/e_1$, let $W\ge W_*$ with $n$ kept fixed, and set the contact constant to 1. We introduce the following equations. In §S.3 we verify from scratch the wave they give and its boundary conditions.
$$
 e^{ik_j W}=\prod_{t\ne j}e_2(k_j-k_t)\prod_s r(k_j-\lambda_s),\qquad
 \prod_t r(\lambda_s-k_t)=\prod_{d\ne s}r(\lambda_s-\lambda_d).
$$
There are $n$ variables $k$ and $2M$ variables $\lambda$. First take for each group the formal values $k_\pm=\lambda_\pm=u\pm i/2$, and in the odd case also $k=v$. Multiply the two momentum equations of the same group, and use the two auxiliary equations to remove the internal collisions before substituting. The two auxiliary ratios with an outer group are 1, because the two formal lists of the outer group coincide. The product of the two momentum ratios with an outer group is $e_3 e_2/e_1$, obtained from $e_a(x+i)e_a(x-i)=e_{a+1}(x)e_{a-1}(x)$ and $e_0=1$. The unpaired particle contributes in total $e_{5/2}e_{3/2}/(e_{1/2}e_{3/2})=e_{5/2}/e_{1/2}$. The momentum equation of the unpaired particle itself also gives this ratio for each outer group. Using $e_a(x)=-\exp(-2i\arctan(x/a))$, the minus signs of the $M-1$ outer groups give the shift of the quantum numbers. With $\Theta(0)=\Phi(0)=0,\ \Theta'=K,\ \Phi'=H$, we obtain
$$
 Z(x)=x/\pi+W^{-1}\sum_t\Theta(x-u_t)-\ell W^{-1}\Phi(x-v),\quad
 Z(u_a)=(a-(M+1)/2)/W,\quad Wv=2\pi\sum_t\Phi(v-u_t). \tag{4}
$$
The last equation is used only when $\ell=1$. We choose the reflection-symmetric branch, for which $v=0$.

Define $h_A=H+K(h_A)_i$ on the whole line. From $H=DS$ we get
$(h_A)_i=S_i-D_i^{-1}(KS_o)_i$, hence $\|h_A\|_1+\|h_A\|_\infty\le C$. Here the interior inverse and the interval length cost at most a polynomial, $S_o$ is exponentially small, and on the whole line we then use the convolution. Put $d_A=\rho_A-\ell h_A/W$. Choose $A\ge0$ so that $\int_{-A}^A d_A=M/W$. On $[0,C'(1+b)]$ the derivatives in space and in the endpoint of any fixed order are at most $P(b)$. Spatial derivatives act directly on the rational convolution kernels, while an endpoint derivative produces the two boundary values times translated kernels, after which one applies $D_i^{-1}$. At the zero endpoint one can also reparametrize to a fixed interval. Take $C'$ sufficiently large. Then $N'\asymp1+A$ ensures that the total mass at the upper end of this interval is greater than $M/W$, while the mass at the initial end is zero. The derivative of the mass is $N'+O(P(b)/W)$, so there is a unique such $A$ in the interval, and $d_A\ge c_0/2$. By $2N(B_*)=b^2+O(b)$ we have $A\le B_*+O(1)$ everywhere on the ray. For $W_*\le W\le W_*+1$, the bound $N(A)\le CA(1+A)$ and the lower bound of the particle band also give $A\ge c_1 b$.

In the variable $s=\int_0^x d_A(y)\,dy$ take cells of width $1/W$, and let $\bar u_a$ correspond to their midpoints. The composite midpoint formula gives residuals $O(P(b)/W^2)$ in (4), because the length of the mass interval and the derivatives of the inverse function are at most $P(b)$, and the integral version of $Z$ vanishes at zero and has derivative exactly $d_A$. In the same way, $Z'_{\bar u}=d_A+O(P(b)/W^2)$ holds on the whole line, and so does the analogue for spatial derivatives of any fixed order. With $v$ fixed at zero, differentiating simultaneously in all centers gives the center Jacobian
$$
 J_{at}=Z'_{\bar u}(\bar u_a)\delta_{at}-K(\bar u_a-\bar u_t)/W .
$$
Regard a vector $z$ as a function constant on the cells. Then $W^{-1}z^*Jz$ differs from $\langle d_Az,D_i(d_Az)\rangle_{dx}$ by at most $(P(b)/W)\|z\|_2^2/W$, where $\|z\|_2$ is the Euclidean norm of the vector. For the first term the integral uses $d_A\,ds$, and for the second it uses $K(x(s)-x(s'))\,ds\,ds'$. The oscillation of the kernel and of the density within each cell is $O(P(b)/W)$, and the error follows from $(\sum |z_a|)^2\le M\sum |z_a|^2$ and $M/W\le P(b)$. Moreover $\int |d_Az|^2 dx\ge c_0\|z\|_2^2/(2W)$, so $J\ge c_0'/(1+A)$. The componentwise equation and the Cauchy–Schwarz inequality also give
$$
 \|J^{-1}g\|_\infty\le C(\|g\|_\infty+\sqrt M\,\|J^{-1}g\|_2/W)
 \le P(b)\|g\|_\infty .
$$
For each component, the sum of the absolute values of the entries of the second-derivative matrix is at most $P(b)$. Freeze the Jacobian and apply a Newton contraction, for which the radius can be taken to be a fixed inverse polynomial. The displacement of the actual centers is $O(P(b)/W^2)$. Local uniqueness gives reflection symmetry, so the equation for the unpaired particle also holds. Since the approximate centers are continuous and the error is much smaller than the uniqueness radius, the local analytic solutions join together. Let $d=Z'$ and define $B_c$ by $Z(B_c)=M/(2W)$. Then
$$
 c_0'\le d\le P(b),\qquad |A-B_c|\le P(b)/W^2,\qquad
 d=\rho_{B_c}-\ell h_{B_c}/W+O(P(b)/W^2). \tag{5}
$$
The bound on $J$ holds likewise at the actual centers. The minimal spacing is $\ge 1/(WP(b))$. For fixed $n$ and $W\to\infty$, (4) first gives $u_a=O_n(W^{-1})$, and substituting this back gives $u_a=\pi(a-(M+1)/2)/W+O_n(W^{-2})$.

If the unknown of the unpaired particle is retained, the diagonal entry of the last equation in (4) is
$$
 W-2\pi\sum_t H(-u_t)
 =2\pi W(S*(\rho_{B_c})_o)(0)+O(1)
 \ge c_0'W\sqrt{1+B_c}\,e^{-\pi B_c}-O(1).
$$
This uses (5) and the midpoint formula, $D(\rho_{B_c})_i=1/\pi-(\rho_{B_c})_o$ and $\int S=1/2$. The $O(1)$ comes from the uniform integrability of $h_{B_c}$. The leading term on the right is at least $c_1(W/W_*)b(\log b)^{D_0}$, and its ratio to $\log W$ tends to infinity uniformly on the entire ray. Here we use $B_c\le B_*+O(1)$ and the value of $e^{-\pi B_*}$ in §S.0, and the statement remains true along the ray when $B_c$ is small. Eliminating the center block gives a correction of at most $O(1)$. Specifically, let $g_a=H(u_a)$. Inserting $(h_{B_c}(u_a)/d(u_a))_a$ into $J$, the midpoint formula and (5) give the residual $O(P(b)/W)$, so $J^{-1}g$ equals this vector plus an error of the same kind. The two off-diagonal blocks are $g/W$ and $2\pi g^{\mathsf T}$, so pairing $J^{-1}g$ with $g/W$ and multiplying by $2\pi$ gives the elimination correction. By the midpoint formula the leading term of this pairing becomes $\int H(h_{B_c})_i$, which is bounded by a constant. This gives a bound by a fixed power of $W$ for the inverse of the total Jacobian including the unpaired particle.

### S.2.2 The exponential margin for the separation

The contribution of one outer group to the upper momentum is
$$
 F_+(x)=e_2(x)e_2(x+i)r(x)r(x+i)=\frac{x(x+3i)}{(x-2i)(x+i)},\qquad A_0(x)=\log |F_+(x)|.
$$
For the lower momentum it is $1/\overline{F_+(x)}$. Let $t=e^{-|k|}$. Differentiating $\log|x+ia|$ in $a$ and then integrating gives
$\widehat A_0=-\pi(1-t)(1-t^2)/|k|$. Hence
$$
 \kappa=\tfrac12+A_0*(\rho_{B_c})_i=R_0*(\rho_{B_c})_o,\qquad
 \widehat R_0=\pi\tanh(|k|/2)/|k|,\qquad
 R_0(x)=2\sum_{m\ge0}\frac{e^{-(2m+1)\pi|x|}}{2m+1}.
$$
To check the identity, note that $\widehat A_0=-\widehat R_0\widehat D$ and $D(\rho_{B_c})_i=1/\pi-(\rho_{B_c})_o$. Taking the logarithmic derivative of $\cosh(k/2)=\prod_{m\ge0}(1+k^2/((2m+1)^2\pi^2))$ and inverting the transform gives the last formula. This product is also obtained by dividing sine products. $R_0$ is positive with mass $\pi/2$. The lower bound on the segment of width 1 just outside the nearest endpoint of $B_c$ shows that $\inf_{|x|\le B_c} W\kappa(x)/\log W\to\infty$, where the scale used is exactly the one in the Jacobian for the unpaired particle.
$$
 W/2+\sum_{t\ne a}A_0(u_a-u_t)=W\kappa(u_a)+O(\log W). \tag{6}
$$
Indeed, in the mass coordinate $Z$, integrate the logarithm directly over the three cells closest to the singularity, using $1/P(b)\le dx/dZ\le C$. For the remaining cells sum the oscillations, controlled by the total variation at distance $\ge 1/(2WP(b))$ from the singularity. The total variation is $O(\log W+\log P(b)+1)=O(\log W)$, because the derivative is $1/x+O(x)$ at zero and integrable far away. Changing the density by means of (5) costs only $O(1)$, since $A_0\in L^1$ and $\|h_{B_c}\|_\infty\le C$.

### S.2.3 Eliminating the singular equations within a group

Below, $\widetilde u_a$ are the actual centers, while $u_a$ always denotes the real solution of (4). For each group set
$$
 k_\pm=\widetilde u\pm(i+\delta)/2,\quad
 \lambda_+=k_-+i-Y,\quad\lambda_-=k_+-i-X,\quad
 \Delta=\lambda_+-\lambda_--i=X-Y-\delta .
$$
Let $\mathcal F_\pm$ denote the right-hand side of the momentum equations with all factors internal to the group removed, and let $\mathcal A_\pm$ denote the left-hand side of the auxiliary equations divided by the right-hand side, again with the internal factors removed. At the formal values $\mathcal A_\pm=G_\pm=r(u\pm i/2-v)^\ell$. We use instead
$$
 X=\frac{e^{ik_+W}(2i+X)}{\mathcal F_+e_2(i+\delta)r(\delta+Y)},\qquad
 Y=e^{-ik_-W}\mathcal F_-e_2(-i-\delta)r(-\delta+X)(Y-2i),
$$
$$
 \Delta=-\mathcal A_+r(-\delta-Y)Y\,\frac{2i+\Delta}{2i-Y},
 \qquad e^{2i\widetilde u W}=\mathcal F_+\mathcal F_-\mathcal A_+\mathcal A_- . \tag{7}
$$
Here $k_+-\lambda_-=i+X,\ k_--\lambda_+=-i+Y$. The last equation is obtained by multiplying the two auxiliary equations and replacing all internal ratios. The $r$ factors in the upper momentum equation are $r(\delta+Y)$ and $X/(2i+X)$, those in the lower momentum equation are $r(-\delta+X)$ and $(Y-2i)/Y$, and the upper auxiliary equation is $\mathcal A_+r(-\delta-Y)(-Y)/(2i-Y)=\Delta/(2i+\Delta)$. In the last equation, the same-group factors on the left of the auxiliary equations are exactly the reciprocal of the product of the $r$ factors in the two momentum equations, and the same-group factors on the right of the two auxiliary equations cancel each other. The equation for the unpaired particle is retained as well. Take logarithms of the last equation and of the equation for the unpaired particle near the formal values, with the branches and normalization fixed by (4).

The numerators and denominators from outer groups have lower bounds by a fixed inverse power of $W$ at the formal values, because of the spacing of the real centers and the half-integer offsets between the unpaired particle and the groups. Hence in some ball of radius $W^{-C}$ the absolute row sums of the first and second derivatives of the logarithms of the external factors are at most a fixed power of $W$, since $n\le WP(b)$. Shrink the ball so that the logarithmic increments are $o(1)$. The moduli of $\mathcal A_\pm$ have fixed positive upper and lower bounds. By (6), the moduli of the right-hand sides of the first two equations are at most $\exp(-W\kappa(u)+O(\log W))$. Here the contributions of the groups at the formal values are given by $F_+$ and $1/\overline{F_+}$ of §S.2.2, the contribution of the unpaired particle is bounded by a constant, and the logarithmic increment of the exponential term can likewise be made $o(1)$. These two right-hand sides, including their first two derivatives, are still smaller than every fixed $W^{-L}$. The derivatives of the third equation and of the logarithmic equations cost only fixed powers.

First replace the right-hand sides of the first two equations by zero. The Jacobian is block lower triangular in the blocks $(X,Y),\delta,(\widetilde u,v)$. The first two diagonal blocks are $I,-I$, and the last block is the total Jacobian already estimated. Hence the absolute row sums of its inverse are $\le W^{C_1}$. The residual and the derivative difference of the true system at the formal point are smaller than every fixed inverse power, and for each component the sum of the absolute values of the second derivatives is $\le W^{C_2}$. Take an exponent $C_3>\max(C,C_1+C_2+2)$, and in the ball of radius $W^{-C_3}$ apply a Newton contraction with the frozen Jacobian of the former system. The deviation of the solution is $O_L(W^{-L})$ for every fixed $L$. The solution is unique in the ball, and the solutions join analytically along the ray. At the large-circle end with $n$ fixed, $F_+(u_a-u_t)$ and its reciprocal lose only a polynomial depending on the fixed $n$, so the same contraction gives the stronger deviation $e^{-W/2}\operatorname{poly}_n(W)$.

$X,Y$ are nonzero by the first two equations, and therefore $\Delta$ is nonzero. Hence we can substitute back from (7) into the original equations, including the lower auxiliary equation, which is recovered from the product. That equation gives
$$
 \Delta=\frac{X}{\mathcal A_-r(\delta-X)}\frac{2i+\Delta}{2i+X}.
$$
As $W\to\infty$ with $n$ fixed, the limits of $G_+,G_-$ are $1,1$ in the even case and $-1/3,-3$ in the odd case. Hence $\Delta/Y\to\lim G_+$, $X/Y\to-1$ and $\delta/Y\to-2-\lim G_+$, the last limit being $-3$ or $-5/3$. In particular $\delta$ is nonzero at the large-circle end. Reflection, that is, negating the values, reversing the group index and exchanging the upper and lower members, preserves the original equations and stays in the uniqueness neighborhood of (7), with the logarithmic branches unchanged by continuity and the smallness of the deviations. Hence the actual roots are also reflection symmetric, and the unpaired particle and the center of the group paired with itself are exactly zero. The momenta are pairwise distinct, and the auxiliary roots are pairwise distinct. At the large-circle end the real parts of different groups are separated, the momentum differences between the self-paired group and the unpaired particle are $\pm(i+\delta)/2$, and the momentum differences within a group are $\pm(i+\delta)$. Hence for generic $W$, $i(k_a-k_t)$ does not belong to $\frac12\mathbb Z$ when $a\ne t$. This uses real analyticity at fixed $n$, and exceptional points can be approximated by nearby generic circumferences. A common shift $\zeta/W$ of the roots introduces $e^{i\zeta}$ on the right-hand side of the momentum equations and does not change the auxiliary equations or the root differences.

## S.3 From matrix identities to the ground-state line

### S.3.1 Recursion in the auxiliary spin

We keep the spin-one matrices $S_a$ of §S.1.1. For auxiliary spin $j$ write $J$, let $Y=J\cdot S$, and define
$$
 L_{j,1/2}(x)=x-iJ\cdot\boldsymbol\sigma,\qquad
 L_{j,1}(x)=x^2+1/4-2ixY-2Y^2-Y+j(j+1),
$$
where $\boldsymbol\sigma$ are the Pauli matrices. The physical spin 1 is identified with the symmetric subspace of two binary indices. $L_{j,1/2}^{(2)}(x+i/2)L_{j,1/2}^{(1)}(x-i/2)$ preserves this subspace, and its restriction is $L_{j,1}(x)$. In the expansion, the antisymmetric term is $J\cdot(\boldsymbol\sigma_1-\boldsymbol\sigma_2+i\boldsymbol\sigma_1\times\boldsymbol\sigma_2)/2$, which vanishes on symmetric input. Under symmetric compression $(J\cdot\boldsymbol\sigma_2)(J\cdot\boldsymbol\sigma_1)$ equals $2Y^2+Y-j(j+1)$, as follows from $(J\cdot\boldsymbol\sigma_a)^2=j(j+1)-J\cdot\boldsymbol\sigma_a$. In particular $L_{1/2,1}(x)=x(x-i\boldsymbol\sigma\cdot S)$.

For the physical sites, in the order that places each new site on the left, set
$$
 T(z)=\prod_{t=n}^1[(z-k_t)I-i\boldsymbol\sigma\cdot S_t]
 =\begin{pmatrix}A(z)&B(z)\\C(z)&D(z)\end{pmatrix},\quad
 F(z)=\prod_t(z-k_t),\quad Q(z)=\prod_a(z-\lambda_a),\quad
 \widetilde F(z)=F(z-i/2)F(z+i/2).
$$
Here the letter $T$ without a subscript refers specifically to the finite-dimensional matrix. $R_{\rm aux}(z-w)=(z-w)-iP$ satisfies
$R_{\rm aux}T_1(z)T_2(w)=T_2(w)T_1(z)R_{\rm aux}$. To prove this, write the single-site matrix as $L_{ab}(z)=(z-k)\delta_{ab}-iU_{ab}$, where $U_{11}=-U_{22}=S_3,\ U_{12}=S^-,\ U_{21}=S^+$. The spin commutation relations are $[U_{ab},U_{cd}]=\delta_{ad}U_{cb}-\delta_{bc}U_{ad}$, and substitution gives
$$
 (z-w)[L_{ab}(z),L_{cd}(w)]
 =i\{L_{cb}(z)L_{ad}(w)-L_{cb}(w)L_{ad}(z)\}.
$$
This is exactly the componentwise identity needed for a single site. Matrices at different sites and in different auxiliary spaces commute, so the product version follows. Reading off components shows that the $B$ commute pairwise. For $U=A,D$, with $\sigma=1,-1$, respectively, we have
$$
 U(z)B(a)=\left(1+\frac{\sigma i}{z-a}\right)B(a)U(z)
 -\frac{\sigma i}{z-a}B(z)U(a).
$$
For several $B$, the coefficient without exchange of parameters is the product of the retention factors, and the coefficient in which $B(a)$ is replaced is $-\sigma i/(z-a)$ times the product of the other retention factors at $a$. This can be verified by partial fractions and does not require linear independence of the operators. Write $g(z,a)=1+\sigma i/(z-a), h(z,a)=1-g(z,a)$. Adjoin $B(b)$ at the right end of the product over the old root set $U_0$. Each old exchange coefficient is multiplied by $g(a,b)$, and the new coefficient for replacing $b$ is
$$
 h(z,b)\prod_{a\in U_0}g(z,a)+
 \sum_{a\in U_0} h(z,a)h(a,b)\prod_{d\in U_0\setminus\{a\}}g(a,d)
 =h(z,b)\prod_{a\in U_0}g(b,a).
$$
On the left the residues at $z=a$ vanish one by one, the residue at $z=b$ equals that on the right, and both sides vanish at infinity. Hence the coefficients are correct and the induction is complete. On the all-up state $A,D$ are $F(z-i),F(z+i)$. Therefore, for
$\mathcal B=\prod_a B(\lambda_a)|+\cdots+\rangle$,
the auxiliary equations are exactly what makes the two kinds of parameter-exchange terms in the trace cancel. For the replacement of $a$ one needs
$$
 F(a-i)\prod_{d\ne a}\frac{a-d+i}{a-d}=
 F(a+i)\prod_{d\ne a}\frac{a-d-i}{a-d},
$$
which is exactly the second equation of §S.2.1. In the retained terms the two products are $Q(z+i)/Q(z)$ and $Q(z-i)/Q(z)$, respectively.

Let $\mathcal T_j(z)=\operatorname{Tr}_j\prod_{t=n}^1L_{j,1}(z-k_t)$. Its eigenvalue on $\mathcal B$ is
$$
 t_j(z)=\sum_{m=-j}^j\widetilde F(z-im)
 \frac{Q(z-i(j+1/2))Q(z+i(j+1/2))}
 {Q(z-i(m+1/2))Q(z-i(m-1/2))}. \tag{8}
$$
For $j=0$ this holds directly. For $j=1/2$ it follows from $\mathcal T_{1/2}(z)=F(z)(A(z)+D(z))$ and the preceding paragraph, without dividing by any $F(\lambda_a)$.

To verify it for arbitrary $j$, first multiply on a physical binary index
$L_{1/2,1/2}(x+ij)L_{j,1/2}(x-i/2)$. Denote the two auxiliary angular momenta by $A_0,B_0$, and let $C_0=A_0+B_0,D_0'=A_0\cdot B_0$. Decompose into the physical Pauli scalar and vector parts. The scalar is $(x+ij)(x-i/2)-D_0'$, and the vector is
$$
 (-ix+j)C_0-(j+1/2)A_0-[D_0',A_0].
$$
$D_0'$ takes the values $j/2,-(j+1)/2$ on total spin $j\pm1/2$, so the matrix elements from the plus block to the minus block vanish. The projection of $A_0$ to the two blocks is $\pm C_0/(2j+1)$. Indeed, the space of linear operators on an irreducible spin $l>0$ decomposes under rotations into spins $0$ to $2l$, each occurring once, so there is only one copy of the vector part. Taking the inner product with $C_0$ to find the coefficient gives $(3/4+D_0')/(l(l+1))$. On a spin-zero block both sides vanish. The two diagonal blocks are therefore, respectively,
$$
 (x+i(j-1/2))L_{j+1/2,1/2}(x),\qquad
 (x+i(j+1/2))L_{j-1/2,1/2}(x-i).
$$
Take the product along the physical binary chain and the auxiliary trace, and then restrict each pair of physical sites to the symmetric subspace. This gives
$$
 \mathcal T_{1/2}(z+ij)\mathcal T_j(z-i/2)
 =\widetilde F(z+i(j-1/2))\mathcal T_{j+1/2}(z)
 +\widetilde F(z+i(j+1/2))\mathcal T_{j-1/2}(z-i).
$$
Substitute (8). After multiplying out the sum, the first term on the left corresponds to the first sum on the right through $m+1/2$, with the lowest term missing. After multiplying out the sum, the second term on the left corresponds to the second sum through $m-1/2$, and its extra term $m=-j$ supplies exactly that lowest term. The recursion therefore holds at generic $z$, and the remaining points follow by polynomial continuation.

### S.3.2 The boundary conditions around the circle

We have $\check R(x/i)=P L_{1,1}(x-i/2)/((x+2i)(x-i))$, by substituting the three values $1,-1,-2$ of $Y$. Multiplying the local product of two sites in $T$ on the left by $\check R$ equals the same product with the two site momenta exchanged, multiplied on the right by $\check R$. This is the exchange relation of §S.1.1 with $c=1,w=z-k_1,x=k_1-k_2$. To see it, extract the upper right entry and move past each $B(\lambda_a)$ in turn. Hence the plane-wave coefficient after a permutation of the momenta is $\mathcal B$ with permuted sites times the product of the exchange scalars $(x-2i)/(x+2i)$ on the all-up state.

Move the first momentum $k_a$ to the end, and then cycle the output colors back to the original slot order. Since $L_{1,1}(-i/2)=-2P$, this transport is $\mathcal T_1(k_a-i/2)$ divided by $-2\prod_{t\ne a}(k_a-k_t+2i)(k_a-k_t-i)$. Specifically, after the color positions are moved back, the factors $P$ in the successive exchanges are all removed, and there remain the physical matrices $L_{1,1}(k_a-k_t-i/2)$ acting on sites $1,t$, arranged in the order $t=n,\ldots,2$. Here $k_2,\ldots,k_n$ are temporarily relabeled according to the order of the remaining sites once the first momentum is $k_a$, and $L_{0,t}$ denotes the same physical matrix acting on the auxiliary site $0$ and site $t$. After an auxiliary space $0$ is adjoined, this ordered product equals $\operatorname{Tr}_0 L_{0,n}\dotsm L_{0,2}P_{0,1}$, because $P_{0,1}$ sends the first physical index into the auxiliary space and the final auxiliary trace sends it back. Replacing $P_{0,1}$ by $L_{1,1}(-i/2)/(-2)$ gives the stated formula. By (8), at a generic point only $m=1$ survives, and its value is
$F(k_a-2i)F(k_a-i)Q(k_a+i)/Q(k_a-i)$. If (8) is substituted term by term, $Q(k_a)$ is nonzero at the large-circle end, because the same-group difference is $\delta+Y$ or $-\delta+X$, whose limits after division by $Y$ are $-1-\lim G_+$ and $1+\lim G_+$, respectively. The other factors $Q(k_a\pm i)$ have already been shown to be nonzero by (7). Hence the substitution is legitimate at generic circumferences. The resulting transport scalar times $e^{ik_aW}$ is 1, or $e^{i\zeta}$ in the twisted case. Any momentum can be placed first, so all the boundary conditions around the circle and the matching of their normal derivatives hold. By the weak-equation argument of §S.1.1, in the chamber-by-chamber integration by parts the collision faces cancel against the contact form, the terms at the seam cancel by the matching of phase and derivative, and there are no additional lower-dimensional boundary terms. Hence this wave belongs to the domain of the operator of §P.1.2–3. If it is nonzero, it is an eigenstate with energy $\sum k_t^2$ and magnetization $n-2M=\ell$.

### S.3.3 Off-shell nonvanishing and decay of reversed orders

Expand $\mathcal B$ directly as a sum over the sets $I_s$ that assign the auxiliary roots to the sites. Each term is
$$
 \bigotimes_s(-iS_s^-)^{|I_s|}|+\rangle\
 \prod_{s,\lambda\in I_s}\Big[\prod_{t>s}(\lambda-k_t-i)\prod_{t<s}(\lambda-k_t+i)\Big]
 \prod_{s<t}\prod_{a\in I_s,b\in I_t}\frac{a-b+i}{a-b}. \tag{9}
$$
To prove this use the splitting into two subchains, $B=A_2B_1+B_2D_1$. In the induction, multiply on the left by a new $B(z)$. The retained terms of §S.3.1 supply the cross factors between $z$ and the other group. Consider the terms in which $A_2(z)$ replaces $b$ in the old group 2, or in which the original $b$ is assigned to group 1 and is replaced by $D_1(z)$. In both results groups 1 and 2 each gain one $z$ and lose $b$, and the vacuum factors both contain $A_2(b)D_1(b)$. If the remaining groups of old roots are $U,V$ and $g(a,b)=(a-b+i)/(a-b)$, then after common factors are removed the coefficients of the two terms are
$\mp i/(z-b)\prod_{a\in U}g(a,b)\prod_{d\in V}g(b,d)$, which cancel. Hence the decomposition into two chains holds. Recursion down to single sites gives (9). This formula requires only that the auxiliary roots be distinct.

Initially arrange each group with its lower and higher members adjacent in this order, and the unpaired particle at the end. Substitute the formal values. If $\lambda_+$ of a pair is placed before the lower member, a factor from the sites to its right vanishes. If $\lambda_-$ is placed after the higher member, a factor from the sites to its left vanishes. If $\lambda_-$ precedes $\lambda_+$, a cross factor vanishes. Hence the two roots of each pair can be assigned only to that pair itself, and the three assignments combine to
$4(|-+\rangle-|00\rangle+|+-\rangle)$, while the unpaired particle stays $+$. With the sites ordered as lower, higher, the factor is $(-i)(-2i)$ when both roots go to the lower site and $(i)(2i)$ when both go to the higher site, each multiplied by $(-iS^-)^2|+\rangle=-2|-\rangle$. When the roots occupy the two sites separately, $\lambda_+$ must come first, and the factor is $(-i)(i)\cdot2$, multiplied in addition by $(-i\sqrt2)^2$. Here we use the standard raising and lowering basis $|+\rangle=-(e_x+i e_y)/\sqrt2,\ |0\rangle=e_z,\ |-\rangle=(e_x-i e_y)/\sqrt2$, so the above vector is $-4\sqrt3\,s$. The external factors of each group do not depend on the assignment within the group, and they are all nonzero by the separation of the real centers and the offset of the unpaired particle. At the large-circle end with $n$ fixed, they and their reciprocals are at most $\operatorname{poly}_n(W)$. Inserting the actual roots changes the result only by $e^{-W/2}\operatorname{poly}_n(W)$, so the initial coefficient is nonzero. Since the momenta are distinct, the plane waves are linearly independent.

If the two sites of a pair are in reversed order, even when they are not adjacent, restore only the variables of that group to their formal values. The three order requirements above are then already contradictory, so $\mathcal B$ is zero. For each of $r$ reversed pairs take the identity operator minus the restoration operator. The restorations commute, and the product acting on $\mathcal B$ leaves it unchanged. Taking differences group by group with the integral form of Taylor's formula gives the upper bound $e^{-rW/2}\operatorname{poly}_n(W)$, since $\mathcal B$ is also a polynomial in the $B$. The denominators of the vacuum exchange factors stay away from zero at the large-circle end, so the same estimate applies to every plane-wave coefficient with reversed pairs.

### S.3.4 Identification at the large-circle end and analytic continuation

Fix $n$ and shrink the circumference $W$ to a fixed $W_0$. The contact strength becomes $c=W/W_0$, and the momenta are multiplied by $c$. By §S.2.1 and §S.2.3 the energy is $-Mc^2/2+O_n(1)$. Normalize by the scalar multiplying the formal singlets in the initial coefficient. On the seam-avoiding charts of §S.1.3, the plane-wave factor of each reversed pair grows at most by $e^{(1-\gamma)W/2}$ times a bounded factor, where $\gamma>0$ comes from avoiding the seam, so terms containing reversed pairs vanish in the limit. Correctly ordered pairs that straddle separated centers are also exponentially small. For block permutations, by §S.3.2 we can exchange the actual coefficients directly with $\check R$. The denominators of $\check R$ between blocks and their reciprocals lose at most $\operatorname{poly}_n(W)$, so we may first return to the formal values and then use the block table, with an error tending to zero. The limiting factor is $-1$ between pairs and $1$ between a pair and the unpaired particle. Hence, after the normal factors, colors, cutoffs and the common scalar are removed, the center wave is
$$
 \det[e^{2\pi i(a-(M+1)/2)q_j/W_0}]_{a,j=1}^M
   =i^{M(M-1)/2}\prod_{r<t}2\sin(\pi(q_t-q_r)/W_0).
$$
The wave of the unpaired particle is constant. The vector $|+\rangle$ of the standard raising and lowering basis differs from $e_+$ of §P.1.2 by a fixed minus sign, which is also included in the common phase when the unpaired particle is present. Since the total momentum is zero by reflection symmetry, translation when the seam is changed and the periodic cycling of slots do not change the wave, so all charts share this phase. After this phase is removed, the determinant is strictly positive at ordered distinct centers.

The above convergence is uniform on fixed retained charts for the wave before its final $L^2$ normalization. The normalization and the coordinate Jacobian only multiply it by one and the same positive number, whose upper bound comes from the positive limiting norm on some chart. If it tended to zero along a subsequence, no retained chart would have any limiting mass, contradicting the preservation of the total norm in §S.1.3. Hence the strict criterion of §S.1.3 applies, and at the large-circle end the branch is already the ground state.

Fix the particle number $n$. On the unscaled circumference $W$ write $E_B(W)=\sum_t k_t(W)^2$, and let $E_0(W)$ be the lowest energy in the same sector of magnetization $\ell$. The analytic branch of roots makes $E_B$ continuous, even if a particular normalization of the Bethe wave fails at exceptional points. The circumferences that are not exceptional and at which the wave is nonzero are dense, because the statement holds at the large-circle end and the nonvanishing conditions involved are given by analytic or meromorphic quantities. After scaling to a fixed circle the closed forms have a common domain, and the kinetic and contact terms scale as $(W_0/W)^2$ and $W_0/W$, respectively. By the arbitrarily small relative bound for the contact trace, on any compact neighborhood of circumferences there is a common lower bound by a positive multiple of the fixed free kinetic energy minus a constant. Compact embedding and the min-max principle show that the eigenvalues, listed with multiplicity, are continuous and that a bounded energy range involves only finitely many indices. Take a sequence of nonexceptional points tending to an exceptional point and extract a subsequence along which the index is constant. This shows that $E_B$ at the exceptional point still belongs to the closed spectrum at that point.

Let $\mathcal A=\{W\ge W_*:E_B(W)=E_0(W)\}$. By continuity it is relatively closed, and by the large-circle criterion it is nonempty. Take any $W_1\in\mathcal A$. By the simplicity in §P.1.2 there is a positive gap between the second eigenvalue and $E_0(W_1)$. In a sufficiently small relative neighborhood the second eigenvalue is still strictly higher than $E_B(W)$. Since the latter belongs to the spectrum everywhere, it can only equal $E_0(W)$. Hence $\mathcal A$ is relatively open, and connectedness of the ray gives $\mathcal A=[W_*,\infty)$. Only a large-circle threshold for fixed $n$ is needed here. §P.1.3 turns this ground-state line into the norm line of $T_n$.

## S.4 Heat-loop eigenvalues with explicit control of the rotation labels

### S.4.1 The coefficient of a fixed plane wave

First take a nonexceptional circumference $W$ from §S.2.3 and §S.3, and choose the normalized ground state $\psi$ of magnetization $\ell$. A common translation of the roots corresponds to $U_\zeta\psi=\exp(i\zeta\sum X_t/W)\psi$. On the fixed periodic domain the conjugated Hamiltonian is $H_1+2\zeta P_{\rm tot}/W+n\zeta^2/W^2$. The simple ground-state line in the space of zero total momentum is unchanged. By the commutation of forms in §P.1.3, the spectral gap in a fixed sector and analyticity, for small real twist this line gives the eigenvalue
$$
 \Lambda_n(\zeta)=\langle\psi,U_\zeta^{-1}T_n(\zeta)U_\zeta\psi\rangle .
$$
For fixed $n,W$ the right-hand side is analytic in complex twist, and the quadratic decay of the heat loop ensures that it extends to any bounded disk of twists. From now on $k,\lambda$ denote the roots after the common shift by $\zeta/W$.

In the ordered output chamber choose a momentum permutation with nonzero coefficient. First assume that none of the $ik_a$, nor of the $i(k_a-k_t)$ for different slots, belongs to $\tfrac12\mathbb Z$, and that the total integration rate of every nonempty contiguous block of inputs is nonzero. Resonances of the differences are excluded by §S.2.3, and the other conditions hold for generic small $\zeta$, because the total rate of each nonempty block has nonzero slope in the common shift. Separate all orderings of inputs and outputs, and insert the angular-momentum eigenbasis in the heat trace. Let $x_1<\cdots<x_r$ be the inputs in an output interval $(a,b)$. The corresponding input changes the heat label from $E_{\rm in}$ to $E_{\rm out}$, so the exponential rate is $\alpha_j=ik_{\pi(j)}+E_{\rm out}-E_{\rm in}$. After successive integration the phase of every term is
$\exp(a\sum_{j\le h}\alpha_j+b\sum_{j>h}\alpha_j)$, including for the intervals at the two ends next to the seam. This can be seen by putting $A_l=\sum_{j>l}\alpha_j$, $l=0,\ldots,r$, and using that the gaps $x_1-a,\ldots,b-x_r$ add up to $b-a$. After $e^{a\sum_j\alpha_j}$ is removed, the integral is the value at $b-a$ of the convolution of the functions $e^{A_l y}$ on the positive half-line. The partial fractions of the Laplace transform give each $h$ the coefficient $\prod_{l\ne h}(A_h-A_l)^{-1}$, and the $A_l$ are distinct precisely because the contiguous blocks are nonresonant. Hence the inputs can only be assigned to outputs or to the seam in their original order. If some output has no input, its exponential rate is a pure difference of heat energies, which belongs to the half-integer lattice and cannot equal $i$ times the prescribed momentum. Equality of the numbers forces exactly one input for each output and no input for the seam. Nonresonance of the differences then forces the input momentum to equal the prescribed momentum and the remaining difference of heat energies to be zero. An input-output pair restores the charge, so $q$ is the same on its two outer sides, and equality of the energies then forces $j$ to be the same. Hence all pairs share the outer label $(q,j)$. If one interval contains two inputs assigned to its left and right endpoints, respectively, that is, $r=2,h=1$, then the coefficient of this term is $-1/(\alpha_1\alpha_2)$, which is still the product of the left and right endpoint coefficients $-1/\alpha_1,1/\alpha_2$.

Extraction of coefficients from the infinite sum is also legitimate. For fixed $n,W$, the energies produced differ from the energies of the initial and final labels only by $O_n(1+|q|+j)$, and the nonzero denominators are controlled by the nonzero distances from finitely many block sums of momenta to the half-integer lattice. Hence, on every compact subset of $0<\Re Y_1<\cdots<\Re Y_n<W$, the terms indexed by the heat labels converge normally with bounds by a fixed polynomial times $\exp(-WE_{qj}+C(1+|q|+j))$. Modulo half-integer shifts in each coordinate, there are only finitely many classes of exponent vectors. The translation $Y_t\mapsto Y_t+4\pi i$ gives each class a corresponding multiplier, and finite interpolation in each coordinate selects a prescribed class. Dividing by the prescribed plane wave gives a Laurent expansion in $e^{Y_t/2}$, whose constant term is unique. In this way the plane-wave coefficient can be extracted from the equation for the action of the kernel. The operator equality on the real output chamber first holds pointwise by continuity and is then continued analytically to this complex domain. The finite interpolation is applied to functions after integration. It requires neither a probabilistic interpretation of complex spatial positions nor a uniform spectral gap between infinitely many frequencies.

### S.4.2 The local endpoint matrices

For a single momentum $k$ let $z=ik-q,\ a=j+3/2,\ d=1/2-j$. When the input comes before the output, $\bar G$ first lowers the charge by 1. Multiplication by the spherical coordinates takes $j$ only to $j\pm1$, by the harmonic decomposition of a linear function times a spherical harmonic polynomial. The two intermediate energies minus the external energy are $a-q,d-q$, respectively. On spin $j\otimes1$ the intermediate projections are
$$
 P_+=\frac{(Y+j+1)(Y+1)}{(2j+1)(j+1)},\qquad
 P_-=\frac{(Y-j)(Y+1)}{(2j+1)j},\qquad Y=J\cdot S .
$$
By rotational equivariance and freedom from multiplicity, the matrices of multiplication by coordinates out and back are $c_\pm P_\pm$. Take the partial trace over the three coordinates on the original spin space. The two resulting coefficients have sum 1, and their sum weighted by the two intermediate Laplace eigenvalues is $j(j+1)+2$, by $\sum n_i(-\Delta)n_i=-\Delta+2$. Hence the partial traces are $(j+1)/(2j+1)$ and $j/(2j+1)$ times the identity matrix. Dividing by the partial traces of the projections gives $c_+=(j+1)/(2j+3),\ c_-=j/(2j-1)$.

When the input comes after the output, the real physical indices are transposed, so $Y^T=-Y,\ (Y^2)^T=Y^2+Y$. Here $T$ transposes only the real physical color indices, and the second formula follows from $\sum J_aJ_b\otimes [S_b,S_a]=Y$. In this case the intermediate charge is $q+1$, and the exponential rate of the input is $z-a$ or $z-d$. Combine the terms such as $1/(a+z)$ from the upper endpoint and $1/(a-z)$ from the lower endpoint, and put them over a common denominator to obtain
$$
 c_+\left(\frac{P_+}{a+z}+\frac{P_+^T}{a-z}\right)+
 c_-\left(\frac{P_-}{d+z}+\frac{P_-^T}{d-z}\right)
 =\frac{L_{j,1}(iz)}{(a^2-z^2)(d^2-z^2)}.
$$
For a direct check let $r=a,d$. Then $c_\pm P_\pm=\pm (Y+1)(Y+r-1/2)/(2r(2j+1))$. Combining each with its transposed term gives
$$
 \pm\frac{Y^2+(1/2-z)Y+r-1/2}{(2j+1)(r^2-z^2)} .
$$
Subtracting with $a+d=2,a-d=2j+1$ and putting the result over a common denominator gives the formula. For $j=0$ the minus block is omitted, and the result is $1/(9/4-z^2)$. Since $iz=-iq-k$, multiplying in order around the circle and taking the auxiliary trace gives exactly the matrix of (8). By §S.3.2 the coefficients of the prescribed plane wave form a nonzero multiple of the $\mathcal B$ obtained by listing the sites in this order, so (8) gives its scalar. Multiplying by the seam trace of the heat loop and canceling the nonzero plane-wave coefficient, we obtain
$$
 \Lambda_n(\zeta)=b^{2n}\sum_{j\ge0,\ q\in\mathbb Z,\ j\equiv q\bmod2}
 e^{-WE_{qj}+i\zeta q}\,
 \frac{t_j(-iq)}{\prod_t[(j+3/2)^2-(ik_t-q)^2][(j-1/2)^2-(ik_t-q)^2]} . \tag{10}
$$
Equation (10) is obtained initially at generic real parameters. The right-hand side is continued by using the polynomial trace or (8) term by term. For fixed $n$ there are only finitely many different denominator zeros on a compact disk of twists, and away from them the convergence is normal, so the identity can be continued analytically. In this continuation the left-hand side is the inner product of §S.4.1, and the individual terms on the right-hand side need not be analytic in the disk.

### S.4.3 Replacing actual roots by formal pairs, and the zero-width factors

At $W=W_*$ we need only estimate the ratio of (10) to its zero-label term $Z_n(\zeta)=\prod_t b^2/(k_t^2+9/4)$. Take $|\zeta|=W^{-C_4}$ with $C_4\ge3$ fixed. By $n\le WP(b)$ and $b=O(\log W)$ we have $n|\zeta|P(b)=o(1)$. Moreover, by (7), $|\zeta|/W$ is much larger than the difference between an actual root and the corresponding formal root. Expand by (8) into one term for each $m$. All linear factors are bounded below by a fixed inverse power of $W$ at the shifted formal roots. When the real center is nonzero, reflection and the spacing give $1/(2WP(b))$. A nonzero imaginary offset is at distance at least $1/2$ from zero. When both are zero, one uses $|\zeta|/W$. Hence each actual root in each term can be replaced by the formal root with a multiplicative relative error $O_L(W^{-L})$ for every $L$. This already accounts for the $O(n)$ factors and is uniform in all $j,m,q$. There is no need to control the relative error of a sum with cancellations.

For each formal pair, $F_{\rm pair}=Q_{\rm pair}$, and the factor $\widetilde F$ in (8) cancels two denominator factors, leaving the product of $Q_{\rm pair}(-iq\pm i(j+1/2))$. This in turn cancels the widths $q\pm j,q\pm(j+1)$ in (10), and the four remaining absolute widths are
$$
 |q\pm(j+2)|,\qquad |q\pm(j-1)|.
$$
For the zero label they are $2,2,1,1$. By parity the first two are even and the last two are odd. If both even widths are nonzero, the modulus ratio of each pair to the zero label is $\le1$, where the slight shift by the twist is neglected. The cost in the product is $1+o(1)$, because all widths are at least 1 and $n|\zeta|/W=o(1)$. If $|q|=j+2$, the four widths are $0,2j+4,3,2j+1$. At most one zero center costs a fixed power of $W$, and the total logarithm of the remaining ratios is bounded above by
$$
 \sum_{u_a\ne0}g(u_a)+o(1),\qquad
 g(x)=\log\frac{(x^2+1)(x^2+4)}
 {|x|\sqrt{x^2+16}\sqrt{x^2+9}\sqrt{x^2+1}} .
$$
The slight shift can still be neglected, because the total loss is at most $Cn|\zeta|P(b)=o(1)$. The function $g$ has only a logarithmic singularity at zero and is $O(x^{-2})$ at infinity. Estimate the midpoint error as in (6). When the smallest absolute value is attained at two adjacent centers, it suffices to treat the two cells directly. This gives
$$
 \sum_{u_a\ne0}g(u_a)=W\int g(\rho_{B_c})_i+O(\log W)
 \le W/2+O(\log W).
$$
The last step follows directly from
$$
 g(x)+A_0(x)=\tfrac12\log\frac{x^2+4}{x^2+16}\le0,\qquad
 \int g(\rho_{B_c})_i\le 1/2-\kappa(0)
$$
and the positive convolution of §S.2.2. The exceptional width satisfies $|q|=j+2$, so $E_{qj}\ge2$, and the heat-trace weight suffices to absorb this loss. In the odd case the single unpaired particle costs at most an additional factor $(1+W+j+|q|)^{C'}$, and there are $2j+1$ values of $m$. All nontrivial labels are suppressed by $e^{-WE_{qj}+|\zeta||q|}$ to a total of $O(e^{-c_0W})$. These estimates also hold in a right neighborhood of $W_*$ such as $[W_*,W_*+1]$, because the bounds of §S.2 on the centers, roots and spacings hold along the ray.

On the disk $\Lambda_n/Z_n-1$ is analytic, because the reciprocal of $Z_n$ is a polynomial. Here $\Lambda_n$ is always defined by the inner product of §S.4.1. Denominators of individual terms in (10) may vanish inside the disk, and the lower bounds on the circle are used only to estimate the boundary values. Applying the maximum modulus principle to the analytic function $\Lambda_n/Z_n-1$ gives the same exponential estimate at zero twist. At exceptional circumferences take the limit from nearby generic points, where the kernel and the norm are continuous. The latter also follows from Hilbert–Schmidt convergence of continuous kernels on bounded chambers. The formal value of each pair in $Z_n(0)$ is exactly $e^{p(u_a)}$, and that of the unpaired particle is $e^{f(0)}$. Multiplying the bound of the root deviations by an arbitrary negative power by $O(n)$ gives (1).

## S.5 Parity optimization and the order of the errors

### S.5.0 The upper bound within the band and the central candidates

Now fix $W=W_*$ and let the restriction subscript $i$ refer to $B_*$. By $p=\epsilon-K\epsilon_i$ and (4),
$$
 \sum_a p(u_a)+\ell f(0)=
 \frac W\pi\int\epsilon_i-\ell m_*+
 \left[\sum_a\epsilon(u_a)-W\!\int\epsilon_i(x)d(x)dx\right].
$$
This is an exact identity for all $M,\ell$ in the band. It follows by substituting the derivative of (4) into the integral and using that $K$ is even. Regardless of the relative size of $B_c$ and $B_*$, the bracket has the upper bound $C/W$. Change the real variable to $s=Z(x)$. The first derivative of $\epsilon(x(s))$ is uniformly bounded, and the derivatives of other fixed orders are $P(b)$. The latter follows from differentiation of the convolution, (5) and $d\ge c_0'$. Replacing the terms of the sum by their positive parts only increases it, and the positive part of the integral outside the mass cells only decreases the upper bound. At most two cut cells cost $O(W^{-1})$ by the first-order bound. On the complete smooth cells, the composite midpoint sum minus $W$ times the integral equals the difference of the endpoint derivatives times $-1/(24W)$ plus $O(P(b)/W^2)$. This is obtained by a second-order Taylor expansion on each cell, followed by one more application of the first-order quadrature error to the second derivative. Hence this constant does not grow with $b$.

For the lower bound, for both $\ell=0,1$ take the integer $M$ closest to $WN(B_*)$. By the estimate for $2N(B_*)$ in §S.0, this candidate lies in a sufficiently large fixed band. Integrating (5) and using the uniform integrability of $h$, we get $|N(B_c)-N(B_*)|=O(1/W)$, and hence $|B_c-B_*|=O(1/(W(1+B_*)))$. Truncating the integral in the bracket at $B_c$ produces an error of at most $CW(1+B_*)|B_c-B_*|^2$, because $\epsilon(B_*)=0$, $\epsilon'$ is bounded and $d\le C(1+B_*)$. On the complete mass interval the same midpoint formula gives the lower bound $-C/W$.

### S.5.1 The maximizers of both sectors lie in the band

Let $\mu$ be the original unnormalized heat-loop path measure and $x=b^2$. In the direct sum over all color Hilbert spaces on ordered chambers take
$$
 v_x(\omega)_n(X,A)=x^{n/2}\prod_{i=1}^n G_{A_i}(\omega(X_i)),
 \qquad \|v_x(\omega)\|^2=e^{xW}.
$$
Let $L_x f=\int v_x(\omega) f(\omega)d\mu(\omega)$, which is a Hilbert–Schmidt operator. Invariance under a global phase gives $L_xL_x^*=\bigoplus_n T_n(x)$, with the off-diagonal particle-number blocks exactly zero. Write $\tau(x)=\max_n\|T_n(x)\|$. Then $\Gamma_x=L_x^*L_x$ has norm $\tau(x)$ on path space, and its kernel is
$$
 \langle v_x(\omega),v_x(\omega')\rangle
 =\exp\!\left(x\int_0^W\overline{G(\omega(y))}\cdot G(\omega'(y))\,dy\right).
$$
For every $y>0$, $Vf(\omega)=f(\omega)e^{-yW/2}v_y(\omega)$ is an isometric embedding, so
$$
 e^{-yW}\Gamma_{x+y}=V^*(\Gamma_x\otimes I)V,\qquad
 (1+y/x)^n\|T_n(x)\|\le e^{yW}\tau(x). \tag{11}
$$
The first formula follows by direct computation of the kernels, and the second uses the scaling of each particle block by $x^n$. Letting $y\downarrow0$ for an unrestricted maximizer gives $n/W\le x$. This step uses only the Gram kernel given by the heat loop and its constant diagonal. It does not require pointwise nonnegativity of the real kernel, and it does not change the geometric parameters or the heat loop.

By §P.2.6 the boundary value is zero and $\partial_b\epsilon=(4\pi/b)\rho_{B_*}$, so $\mathcal P'(b)=4N(B_*)/b=2b+O(1)$ and hence $\mathcal P(b)=b^2+O(b)$. For the two parity central candidates take $M$ to be the nearest integer to $WN(B_*)$. The lower bound of the preceding subsection has already given
$$
 \log\tau_\ell\ge W\mathcal P(b)-\ell m_*-C/W. \tag{12}
$$
On the other hand, $\operatorname{Tr}T_n=Z_{\rm row}(xW)^n/n!$ and $Z_{\rm row}=O(1)$. If $n\le xW/2$, then $n!\ge(n/e)^n$ gives
$\log\|T_n\|\le O(1)+ xW(1+\log2)/2$, also for $n=0$. This contradicts (12), so the maximizers of both parities satisfy the lower end of the particle band of §S.0.

By (11) an unrestricted maximizer satisfies the upper end of the particle band of §S.0. The upper bound within the band already proved in this section therefore gives $\log\tau(x)\le W\mathcal P(b)+C/W$. Comparison with (12) gives $\log(\tau(x)/\tau_\ell)\le m_*+2C/W=o(1)$. Taking $y=b$ in (11), for a maximizer of either parity we have
$$
 n\log(1+1/b)\le bW+o(1),\qquad n/W\le b^2+b/2+O(1).
$$
Hence the maximizers of both parities all lie in the particle band of §S.0. Applying the upper and lower bounds of this section to each, we obtain
$$
 \log\tau_\ell=W\mathcal P(b)-\ell m_*+O(W^{-1}),\qquad
 \log\tau_0-\log\tau_1=m_*+O(W^{-1}).
$$
The constants are independent of $b$. Since $Wm_*\asymp(\log b)^{D_0}\to\infty$, this proves the theorem of §S.0.

### S.5.2 Sources of the methods

Reference [EST] (arXiv:0811.0844v1, November 5, 2008), §3 (35)–(38), gives the corresponding spin-one contact Bethe equations and the formal pairing. That paper neglects the string deviations before (40). Here we recompute the quantum numbers and the actual roots from the equations with the self-terms removed, without assuming completeness of the root strings. The half-integer shift of the centers agrees with its (45).

The idea of combining the heat loop with an integrable contact spectrum, and the framework of the line heat kernel and the strong-coupling criterion, follow [O4] §§6.1–6.7. For the three-color system we give here the corresponding exchange table, the admissible contour moves, the removal of the singularities from the two auxiliary roots on a finite circle, the ground-state identification and the term-by-term estimates over the heat labels.
