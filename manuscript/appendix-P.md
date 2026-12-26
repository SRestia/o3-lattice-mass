# Appendix P. The polar heat loop, the three-color contact operator and an integral equation with a sign-changing kernel

[Back to the main text](main.md) · [S. The paired spectrum and the heat trace](appendix-S.md)

This appendix gives two inputs for the computation of the paired spectrum. The first part writes the parity partition functions in the time direction as traces of powers of positive trace-class operators, and shows that the line of the largest eigenvalue in each particle-number sector can be given by a simple ground state of a spin-one Bose contact operator. The second part solves the scalar problem for the pair centers and determines its effective parity cost $m_*\sim128\pi b e^{-2\pi b}$. For the finite-circumference derivation between the two see Appendix S. Below $n$ denotes the particle number and $h$ the number of discrete rows, and in the second part $B$ denotes the half-length of the root interval.

The construction and the half-line matching draw on [O4] §§4.2 and 5. Below we compute directly the transfer operator on $S^2$, the contact condition, the inverse of the compression of the sign-changing kernel and the endpoint constants. The conclusions needed do not rely on any presupposed arrangement of complex roots.

## P.1 The heat loop and the contact operator

### P.1.1 Hilbert space, expansion and norm

Let the spatial circumference $W>0$ and the fugacity parameter $b>0$ be given. Take
$$
 {\cal M}=(\mathbb R/(2\pi\mathbb Z)\times S^2)/((v,\sigma)\sim(v+\pi,-\sigma)),
 \quad E=-\tfrac12(\partial_v^2+\Delta_{S^2}),\quad G=e^{iv}\sigma .
$$
The volume is normalized to a probability. In the heat semigroup the multiplier with the larger spatial coordinate is placed on the left, and the unnormalized heat-loop integral is defined by
$$
 {\cal I}_W\!\left[\prod_{\nu=1}^r u_\nu(x_\nu)\right]
 =\operatorname{Tr}\!\left[e^{-(W-x_r)E}M_{u_r}
 e^{-(x_r-x_{r-1})E}\dotsm M_{u_1}e^{-x_1 E}\right],
 \quad 0\le x_1\le\cdots\le x_r\le W .
$$
$M$ denotes multiplication. Equivalently, positive heat kernels between adjacent points are joined into a loop, whose total mass is $Z_{\rm row}=\operatorname{Tr}(e^{-WE})<\infty$. The row path integral can be obtained from the right-hand side or from continuous Brownian bridges. If one uses instead the heat density relative to the spherical probability times $dz$, the constant from the new measure at each division point cancels the constant in the density of the segment that ends at that point. Hence the trace here agrees exactly with the division into heat strips.

The $n$ position labels lie in $(\mathbb R/W\mathbb Z)^n$ and the colors in $(\mathbb C^3)^{\otimes n}$. The Hilbert space is the part invariant under simultaneous permutations of positions and colors, with measure $d^n X/n!$, that is, Lebesgue measure on the ordered chamber. Let
$$
 T_n(Y,B;X,A)=b^{2n}{\cal I}_W\!\left[\prod_{\nu=1}^n
 G_{B_\nu}(Y_\nu)\overline{G_{A_\nu}(X_\nu)}\right].
$$
$T_0=Z_{\rm row}$. As an integral of positive rank-one operators, $T_n\ge0$. Its trace is $Z_{\rm row}(b^2 W)^n/n!$, since $\sum_a |G_a|^2=1$ at each position. Hence the full direct sum is trace class. Every parity subsequence has a maximizer with positive norm.

For a loop of $h$ rows, put on each edge
$\exp(b^2\int_0^W G_j(x)\cdot\overline{G_{j+1}(x)}\,dx)$.
After expansion the sum of the integrals of absolute values is at most $e^{h b^2 W} Z_{\rm row}^h$. Translating the phase on each row shows that a term contributes only if the particle numbers of the preceding and following edges are equal. Sorting on each edge cancels exactly one $n!$, so the partition function is $\sum_{n\ge0}\operatorname{Tr}T_n^h$. If $G\mapsto-G$ is applied at one time seam, each term gains $(-1)^n$. Taking the half-sum and half-difference of the two partition functions extracts the traces of the positive operators on the even and odd direct sums, respectively. Here $h$ is the discrete time and is unrelated to the $n$ particles.

### P.1.2 A positive cone common to the two operators

In the real Cartesian basis put
$$
 s=3^{-1/2}\sum_a e_a\otimes e_a,\qquad K_0=3|s\rangle\langle s|,\qquad
 H_c=-\sum_{\nu=1}^n\partial_\nu^2+
 2c\sum_{\nu<\mu}\delta(X_\nu-X_\mu)(2I-K_0)_{\nu\mu},\quad c>0 .
$$
The measure for each contact trace is interpreted as $\int dX_\nu dX_\mu\,\delta(X_\nu-X_\mu)$. The form domain is the symmetric $H^1$. The one-dimensional trace bound along the difference coordinate gives a form bound with arbitrarily small relative constant, so the form is closed and bounded below, and the compact embedding gives a compact resolvent. For $n=0$ take $H_c=0$.

Take $e_\pm=(e_1\pm i e_2)/\sqrt 2, e_0=e_3$ as an orthonormal basis. The column vector components are $G_\pm=e^{iv}(\sigma_1\mp i\sigma_2)/\sqrt2$. Interchanging the plus and minus labels does not affect the conclusions below. $s=(|+-\rangle+|-+\rangle+|00\rangle)/\sqrt3$. The cone in the sector of each total magnetization $m=\#(+)-\#(-)$ consists of the vectors all of whose color components are real and nonnegative almost everywhere.

**Strict positivity of the heat loop.** Let $z=\sigma_3$ and let $\theta$ be the azimuth. Decompose in Fourier modes in $v,\theta$, with labels $q,k\in\mathbb Z$. Split by the parity $r=0,1$ under $z\leftrightarrow-z$ and reduce to the positive half-interval. The quotient condition is $q+k+r\equiv0\bmod 2$. The generator of the heat semigroup on each interval is
$$
 \tfrac12\{\partial_z(1-z^2)\partial_z-k^2/(1-z^2)-q^2\}
$$
(here $\partial_z(1-z^2)\partial_z$ denotes the operator in divergence form). At 0 the even part has the Neumann condition and the odd part the Dirichlet condition, and at 1 we take the extension given by the spherical form. Each reduced form does not increase under taking absolute values, so the heat kernels are nonnegative. For any two interior points, the heat kernel killed at the boundary of a compact interior interval containing both points is a strictly positive lower bound. This can be obtained from restriction of the form domain and comparison of positive parts, or from killing the diffusion. Each insertion shifts $q,k$ by fixed steps, and color 0 also switches $r$. The radial factor is $z$ or $\sqrt{(1-z^2)/2}$, and both are strictly positive. The input and output color strings have the same total magnetization, so the total displacement of $q,k$ is zero, and the parity of the number of colors 0 is determined by $n,m$. Hence starting from any admissible label the loop closes, every term is nonnegative, and the term with initial $q=k=r=0$ is already strictly positive. For this statement it suffices to take distinct insertion points, since the collision set has measure zero. The convergence of the heat-trace expansion is also ensured by the heat spectral shell estimate of the next subsection.

**Strict positivity and simplicity of the contact ground state.** First write the same form on the torus of all labels, and then restrict to the symmetric part. The full form commutes with the symmetric projection, so the weak equation for a symmetric eigenvector may be used against test functions with arbitrary labels, including test functions that are nonzero only on a single color string. This avoids the counting problem of treating $|+-\rangle$ and $|-+\rangle$ redundantly as independent species. All off-diagonal contact matrix elements are nonpositive, so taking the modulus of the components does not increase the form value, and the ground state of given magnetization may be taken to be a nonnegative real vector $u$.

Let $A_\alpha$ be the scalar diagonal operator for a color string $\alpha$, retaining the contact terms with coefficients $2c(2-\mathbf 1_{\alpha_\nu+\alpha_\mu=0})$, where the colors are counted as $+1,0,-1$. Let the ground-state energy be $E_0$ and take $a>0$ with $a+E_0>0$. Then
$$
 (A_\alpha+a)u_\alpha=(a+E_0)u_\alpha+
 2c\sum_{\nu<\mu}\ \sum_{\alpha'\ne\alpha}
 (K_{0,\nu\mu})_{\alpha\alpha'}\,\delta(X_\nu-X_\mu)u_{\alpha'} .
$$
The right-hand side consists of nonnegative volume sources and trace sources. The scalar resolvent preserves this cone, as one proves by testing with the negative part of the solution. For a nonzero nonnegative volume source $g$ we also have the volume and trace lower bounds $(A_\alpha+a)^{-1}g\ge C_{n,c,W,a}\int g>0$. The proof is as follows.

Replace the periodic delta in each difference coordinate by a nonnegative mollifier of mass 1, and integrate over free Brownian bridges of duration $s\in[1,2]$. The denominator given by the full free kernel has a positive constant lower bound. For $0<t\le s/2$ the kernel of the other segment has a constant upper bound, while the density of the difference coordinate is at most $C(1+t^{-1/2})$. The other half is the same in reverse. After mollification the bridge expectation of the time integral of the potential is uniformly bounded, and Jensen's inequality gives a uniform strictly positive lower bound for the heat kernel. Integrating $e^{-as}$ over $[1,2]$ gives the required lower bound for the resolvent. The traces at translation distance $\epsilon$ satisfy
$\|\gamma_\epsilon v-\gamma_0 v\|_2\le C\sqrt{|\epsilon|}\|v\|_{H^1}$, by integration along the normal direction and Cauchy's inequality. The mollified forms therefore converge in $H^1\to H^{-1}$ at rate $O(\sqrt\epsilon)$. Uniform coercivity and the formula for differences of resolvents give convergence of the solutions in $H^1$, and also the $L^2$ convergence of all traces. The nonnegative lower bounds for the volume values and the traces are therefore both preserved.

If one component is nonzero, it has a strictly positive lower bound on all contact traces. The displayed equation then forces every component reachable through $(+,-)\leftrightarrow(0,0)$ to be nonzero. For fixed $n,m$ the number of minus colors ranges over the consecutive integers in $[\max(0,-m),\lfloor(n-m)/2\rfloor]$. The edges connect exactly the adjacent counts, and permutations of the positions fill in the color strings with the same count. Hence all components are strictly positive. If a real ground state had parts of opposite sign, its modulus would also be a ground state, and the positive and negative parts would be nonzero nonnegative ground states with disjoint supports, contradicting strict positivity. A second, orthogonal real ground state cannot exist. The operator is real, so the complex ground-state space is also one-dimensional.

### P.1.3 Commutation of the forms, rotations and the seam

The spherical harmonic decomposition has $q\in\mathbb Z,\ j\ge0,\ q\equiv j\bmod2$ and $E_{qj}=(q^2+j(j+1))/2$. Take
$$
 x=(q+j+1/2)/2,\quad y=(q-j-1/2)/2,\quad
 E=x^2+y^2-\tfrac18,\quad J=P(x)+P(y),\quad P(z)=(4z^3-z)/3.
$$
Multiplying a harmonic polynomial of degree $j$ by a spherical coordinate gives only spherical harmonics of degree $j\pm1$. This is a single computation, by the harmonic decomposition or by taking traces. Hence $G_a$ increases one of $x,y$ by 1 and leaves the other unchanged. $P(z+1)-P(z)=(2z+1)^2$ gives
$$
 [E,[E,G_a]]=[J,G_a],\qquad
 [E,[E,\overline G_a]]=-[J,\overline G_a].
$$

We first explain the convergence in the commutator computation and the cyclic permutation below. On the real axis each insertion changes $q$ by one and $j$ by one. Given the starting $(q,j)$ and enumerating step by step by magnetization, the number of paths is at most $C_n(1+j)^{2n+1}$, and each matrix element of the multiplication has modulus at most one. Let $R=\max(1,|q|,j)$. The energies along the way satisfy $|E_{q'j'}-E_{qj}|\le C_nR$. In the ordered chamber all heat intervals add up to $W$. Hence in a given compact complex neighborhood, including the twist $|\zeta|\le D$ below, $a$ one-sided spatial derivatives and $d$ twist derivatives, the absolute sum of the shell $R$ is at most
$$
 C R^{2n+2+2a+d}\exp(-W R^2/2+C'R).
$$
For fixed $n$ this is uniform for $W$ in positive compact intervals. Inserting finitely many further factors of $J$ or of the energy adds only a fixed polynomial. Hence the cyclic permutation may be carried out for each closed label path separately and the sum taken afterwards. The radial heat kernels of the preceding subsection may also first be decomposed in the spherical harmonics with $j\ge|k|,\ j-|k|\equiv r\bmod2$. The radial multipliers still connect only $j\pm1$, so the same tail bound applies.
Differentiating at an insertion point inserts $[E,M_u]$. When all points are separated, take the second derivatives in the outputs and in the inputs and subtract. The result is the sum of all the commutators with $J$ in the heat trace, which is zero by cyclicity. When an output point $x$ passes an output point $y$ from left to right, the jump of the first derivative is
$$
 [[E,G_a],G_b]=-\nabla G_a\cdot\nabla G_b
 =2G_aG_b-\delta_{ab}\sum_d G_d^2 .
$$
Each of the two points gives the same jump, so the singular term of the negative Laplacian is $-2\delta(2I-K_0)$, which is exactly canceled by the contact term of $H_1$. For the inputs take complex conjugates. Mixed collisions cancel in the subtraction of input from output because $[[E,G_a],\overline G_b]=[[E,\overline G_b],G_a]$. The contact coefficient is thereby fixed as $c=1$.

The heat spectral shell estimate above bounds the one-sided derivatives of every ordered chamber up to the closed boundary, and the mutual commutation of the multiplication operators gives common continuous traces. Computing the first distributional derivatives piecewise, the jump of the function across interior interfaces is zero, so the kernel belongs to $H^1$ on the torus of all labels. In the second differentiation, integration by parts in each chamber produces only the first-derivative jumps on the individual faces. Multiple collisions have codimension at least two and face measure zero. For example, remove from each chamber the tube at distance $\le\varepsilon$ from these intersections. The area of the added faces is $O_{n,W}(\varepsilon)$, and the function and its first derivatives inside the chamber are bounded, so the limit has no additional term. Each face is counted with the $\delta$ in the difference variable, which already contains one contribution from each of the two coordinates. Hence $T_n:L^2\to H^1$ is bounded, and by density the distributional identity on symmetric smooth test functions gives
$$
 h_1(T_n u,v)=h_1(u,T_n v)\quad(u,v\in H^1),
$$
where $h_1$ is the closed form of $H_1$. Self-adjointness gives $T_n D(H_1)\subset D(H_1)$ and $H_1 T_n u=T_n H_1 u$, and hence commutation with the resolvent.

At fixed magnetization the simple ground state is now an eigenvector of $T_n$. The compact, nonnegative, nonzero $T_n$ has in this sector a top eigenvector that may be taken nonnegative, because its kernel is nonnegative. It overlaps with the strictly positive ground state, so the two eigenvalues are equal. Every irreducible SO(3) component has integer spin and contains magnetization 0, and the top eigenspace is invariant under rotations, so the norm on the whole space is attained at magnetization 0. For $n=2M+\ell,\ \ell=0,1$, the full symmetrization of a function constant in position times $s^{\otimes M}\otimes e_0^{\otimes\ell}$ is a nonzero nonnegative vector of pure spin $\ell$, which necessarily overlaps with the ground state at magnetization 0. By simplicity this ground state is an eigenvector of the square of the total spin, so its spin is $\ell$. When $\ell=1$ the raising operator sends it to magnetization 1 and does not annihilate it. Any lower state of magnetization 1 could be lowered to magnetization 0 from one of its irreducible components, a contradiction. Hence the ground state at magnetization $\ell$ attains $\|T_n\|$. The simplicity here refers to the sector of given magnetization, and does not require the whole multiplet of spin one to be one-dimensional.

Finally, insert $R_\zeta f(v,\sigma)=f(v+\zeta,\sigma)$ at the far left of the heat trace. $R_\zeta G_a=e^{i\zeta}G_aR_\zeta$, so taking an output once around in the positive direction multiplies by $e^{i\zeta}$, the inputs have the conjugate, inverse covariance, and the seam charge factor is $e^{i\zeta q}$. Precisely, if $P$ is the heat product before the seam is closed and $h_\zeta(v,\sigma)=(v+\zeta,\sigma)$, then $\operatorname{Tr}(R_\zeta P)=\int P(h_\zeta u,u)\,du$. For real $\zeta$ this is a positive bridge weight from the starting point $u$ to the end point $h_\zeta u$, and the Gram argument still applies. In the commutator argument $E,J$ commute with $R_\zeta$, and the boundary terms of the integration by parts cancel under the same twist, so the commutation of forms also holds. When only a common phase is used, return to the periodic gauge by $U_\zeta=\exp(i\zeta\sum X_\nu/W)$,
$$
 U_\zeta^{-1}H_1(\zeta)U_\zeta=H_1+2\zeta P_{\rm tot}/W+n\zeta^2/W^2 .
$$
$P_{\rm tot}=-i\sum_\nu \partial_\nu$. At zero twist the simple ground state has total momentum 0, because translations preserve positivity. At small real twist it remains an eigenvector in the fixed gauge, and the simple spectral gap is preserved by continuity of the form at fixed $n,W$. In the fixed periodic gauge the heat-kernel multipliers and $e^{i\zeta q}$ are all analytic, and the Gaussian decay of the heat spectral shells above gives uniform convergence on compact complex sets. Hence the matrix element with the fixed ground state $\psi$
$$
 \langle\psi,U_\zeta^{-1}T_n(\zeta)U_\zeta\psi\rangle
$$
can be continued analytically. If the eigenvalue formula has been found at small real twist, it can then be continued analytically along regular points. No uniformity of the simple spectral gap in $n,W$ is required here, and positivity is not used at complex twist.

## P.2 The scalar equation and the endpoint cost

Below $H$ is a scalar convolution kernel, separate from the contact operator $H_c$. $\eta$ is a real odd function, separate from the sign of the time seam. The $U(X),V(Y)$ of §P.2.2 are half-line functions, whereas the $U,V$ of §6 of the main text and Appendix H are integration constants. The $r(z),L(z)$ of §P.2.3 are complex functions, and $h$ is an auxiliary function of the interval problem. All of these are confined to this section and are distinct from the heat-loop parameter $r$, the block side $L$ and the test functions of other sections.

### P.2.1 The interval problem and positivity

Write $P_a(x)=a/[\pi(x^2+a^2)]$, acting by convolution on the whole line. The subscripts $i,o$ denote multiplication by $1_{(-B,B)}$ and $1_{\mathbb R\setminus(-B,B)}$, respectively, and $D_i$ denotes extension by zero followed by compression to the interval. Set
$$
 K=P_3+P_2-P_1,\quad D=I-K,\quad S(x)=1/(2\cosh\pi x),\quad H=P_{1/2}-P_{5/2},
$$
$$
 p(x)=4\log b-\log((x^2+1)(x^2+4)),\qquad f(x)=\log(b^2/(x^2+9/4)).
$$
Take the Fourier transform with $e^{-ikx}$ and set $t=e^{-|k|}$. We have
$$
 \widehat P_a=t^a,\quad \widehat D=(1+t)(1-t^2),\quad \widehat S=\sqrt t/(1+t).
$$
Hence $H=DS$ and $f=S*p$. The latter follows from $\widehat {p'}=2\pi i\,\mathrm{sgn}(k)(t+t^2)$ and the constants at infinity.

Given $B>0$, solve
$$
 \rho=1/\pi+K\rho_i,\quad \eta=-p'+K\eta_i,\quad
 \epsilon=p+K\epsilon_i,\qquad \epsilon(\pm B)=0.
$$
Solve the first two equations first. The third then determines $b=b(B)$ simultaneously. By $\widehat D\ge1-t^2$ we have $D_i\ge c(1+B)^{-1}I$, because the maximal row sum of $P_2$ on the interval is $2\arctan(B/2)/\pi$. Hence each of the first two equations has a unique $L^2$ solution on the interval. After extension outside by the convolution formula both solutions are smooth and bounded, with $\rho$ even and $\eta$ odd. Smoothness and real analyticity in $B$ follow by first changing to a fixed interval and then using the local Neumann series of the bounded inverse.

$K(0)<0$, so positivity cannot be obtained by iterating this kernel directly. Set $R=S*P_{1/2}$. Then $\widehat R=t/(1+t)$, with mass $1/2$. $R$ is even and strictly decreasing on the positive half-axis. This is seen by expanding $S$ as a positive superposition of interval indicators and differentiating the convolutions one by one. Applying $I-R=(I+P_1)^{-1}$ to $D u_i=g-u_o$ gives
$$
 u=(I-R)g+Lu,\qquad Lu=P_2u_i+Ru_o .
$$
On bounded functions we also have $(I+P_1)(I-R)=I$, because $R+P_1*R=P_1$ is an identity between $L^1$ kernels. The leading terms in the two equations are $1/(2\pi)$ and $2x/(1+x^2)$, respectively. The column sums of $L$ are at most 1. If the starting point lies in the interval, then after the first step a mass of at least $c/(1+B)$ reaches the outside, and the second step loses half of it. If the starting point lies outside, half is lost already in the first step. Hence $\|L^2\|_{1\to1}\le1-c'/(1+B)=:\gamma_B<1$. On bounded functions let $Q=R1_o,\ P=P_21_i$. Then
$$
 L^n=Q^n+\sum_{j=0}^{n-1} L^{n-j-1}P Q^j.
$$
The supremum norm of $Q$ is at most $1/2$. The last term of the sum is at most $2^{1-n}$, and the sum of the supremum norms of the preceding terms is at most
$CB\sum_{j=0}^{n-2}2^{-j}\gamma_B^{\lfloor(n-j-2)/2\rfloor}$, where $P$ is used from $L^\infty$ to $L^1$ and in the last step $L$ is used from $L^1$ to $L^\infty$. For fixed $B$ these bounds are summable in $n$, because the double sum is controlled by $\sum_{j\ge0}2^{-j}\sum_{m\ge0}\gamma_B^{\lfloor m/2\rfloor}$. Hence $I-L$ is invertible on the space of bounded functions, with inverse the series $\sum_{n\ge0}L^n$, convergent in operator norm. The unique $L^2$ solution of the original compressed equation is bounded after extension by convolution, and after transformation by $I-R$ it satisfies the new equation. It is therefore exactly the unique bounded solution of the new equation and equals this series applied to the corresponding leading term. We do not require $\|L\|_{\infty\to\infty}<1$ here. When odd functions are restricted to the positive half-axis, the two difference kernels $P_2(x-y)-P_2(x+y)$ and $R(x-y)-R(x+y)$ are both positive for $x,y>0$. Hence
$$
 \rho\ge1/(2\pi),\qquad \eta(x)\ge 2x/(1+x^2)>0\quad(x>0).
$$

Take $\epsilon(x)=\int_x^B\eta(y)\,dy$. Differentiation without boundary terms shows that $\epsilon-K\epsilon_i-p$ is constant. Exchanging the order of integration at 0 and setting this constant to zero gives
$$
 4\log b=\log4+\int_0^B a(y)\eta(y)\,dy,\qquad
 a(y)=1-2\int_0^y K(z)\,dz
 =\frac2\pi\{\arctan(3/y)+\arctan(2/y)-\arctan(1/y)\}.
 \tag{1}
$$
Hence $\epsilon$ is positive inside and negative outside. Differentiating with respect to the endpoint gives $\partial_B\epsilon=4\pi(\log b)'\rho$, so
$$
 4(\log b)'=\frac{\eta(B)}{\pi\rho(B)}>0,\qquad
 N(B)=\int_{-B}^B\rho,\qquad N'(B)=2\pi\rho(B)^2 .
$$
The last formula comes from the interior equation for $\partial_B\rho_i$ on the interval, whose right-hand side is $\rho(B)(K(x-B)+K(x+B))$. The inverse applied to the constant $1$ gives $\pi\rho_i$. Adding the boundary derivative $2\rho(B)$ gives the result. By $D\epsilon_i=p-\epsilon_o$,
$$
 m_*=-f(0)+(H*\epsilon_i)(0)=-(S*\epsilon_o)(0)>0 .
 \tag{2}
$$

### P.2.2 Normalization and the half-line equation

The odd function $\eta_\infty(x)=(\pi/2)\tanh(\pi x/2)$ on the whole line satisfies $D\eta_\infty=-p'$. One may first differentiate both sides, use $\widehat{\eta_\infty'}=\pi k/\sinh k$ and then determine the constant of integration by oddness, which avoids multiplying general distributions at frequency zero. Set
$$
 \delta=4/B,\quad \alpha=3/4,\quad K^\delta=P_{3\delta/4}+P_{\delta/2}-P_{\delta/4},
 \quad w(x)=\pi\delta\,\rho_i(Bx),\quad h(x)=\eta_\infty(Bx)-\eta_i(Bx).
$$
For $|x|<1$, $(I-K^\delta)(h,w)=(0,\delta)$. Outside, $(h,w)$ differs from $((\pi/2)\operatorname{sgn}x,0)$ by only $O(e^{-\pi B})$. The ratios of the kernel widths to $\delta$ are $3/4,1/2,1/4$, with corresponding signs $+,+,-$. The signed zeroth, first and second moments are, in order, $1,1,\alpha$.

On $\mathbb C\setminus(-\infty,0]$ take the principal branch and let
$$
 C_4(s)=\frac{\sqrt{s}\exp[\frac{s}{2\pi}(\log(s/(2\pi))-1)]}{\Gamma(1+s/(2\pi))},
 \qquad C(s)=\frac{C_4(s/2)^2}{C_4(s/4)} .
$$
Using $|\Gamma(1+iu)|^2=\pi u/\sinh(\pi u)$ we get
$$
 C(ik)C(-ik)=\frac{(1-e^{-|k|/2})^2}{1-e^{-|k|/4}}=1-\widehat K^1(k).
$$
Stirling's expansion gives $C(s)=1+O(1/|s|)$ uniformly for large arguments in $|\arg s|\le3\pi/4$, while near zero
$$
 C(s)=\sqrt s\,\left[1+\frac{s}{2\pi}
 \left(\alpha(\log s-\log(2\pi)-1+\gamma_E)-\tfrac12\log2\right)
 +O(|s|^2(1+|\log s|^2))\right].
 \tag{3}
$$
In particular $-\tfrac12\log2$ comes from the different values at the scalings $s/2,s/4$.

Define $U,V$, supported on the positive half-line, as the inverse Laplace transforms of
$$
 {\cal L}U=\frac{\sqrt\pi}{2s C(s)},\qquad {\cal L}V=\frac{\sqrt\pi C(s)}{2s}.
$$
After subtraction of $\sqrt\pi/(2(s+1))$ from each, the remainder on vertical lines is $O(|s|^{-2})$. The inverse transform is continuous, and closing to the right shows that this remainder is zero on the negative half-axis and at zero. Hence $U(0+)=V(0+)=\sqrt\pi/2$. To find the asymptotics for large $X$, move the Bromwich path to the rays $\arg s=\pm3\pi/4$ and the connecting arc of radius $1/X$. The original function and its reciprocal are analytic in between, and the Stirling bound and $e^{sX}$ justify moving the contour at the far ends. Expand by (3). In the variable $sX$ the remainder integrates to $O(X^{-3/2}(1+\log^2 X))$. From the derivative of $\mathcal L^{-1}(s^{-u})=X^{u-1}/\Gamma(u)$ at $u=1/2$ and $\psi(1/2)=-\gamma_E-2\log2$ we obtain
$$
 U(X)=\sqrt X+\frac{\alpha\log X+C'}{4\pi\sqrt X}
 +O(X^{-3/2}(1+\log^2X)),\quad C'=\alpha(\log(8\pi)+1)+\tfrac12\log2,\qquad
 V(Y)=O((1+Y)^{-1/2}).
 \tag{4}
$$
On the whole line we have
$$
 U-K^1*U=-V(-\cdot)\quad\text{almost everywhere}.
 \tag{5}
$$
Indeed, for smooth compactly supported test functions away from zero frequency, the boundary values of the Laplace transform give the Fourier transform, and the convolution may be interchanged by $U(X)=O(\sqrt{1+|X|})$ and the quadratic decay of the kernel. For $k\ne0$ the factorization gives $(1-\widehat K^1)\widehat U=\sqrt\pi C(-ik)/(2ik)=-\widehat V(-k)$. Hence the difference of the two sides is a polynomial. $U-\sqrt{X_+}$ is bounded and tends to zero, and for every width $a$ we have $P_a*\sqrt{X_+}=\Re\sqrt{X+ia}$, by uniqueness of the Poisson extension of sublinear growth. Hence the difference polynomial tends to zero at both ends and must vanish identically. Continuity also gives $(K^1*U)(-Y)=V(Y)$ at $Y=0$. We have not assumed that this sign-changing kernel preserves positivity on the half-line.

### P.2.3 Error uniform up to the endpoints

Take $r(z)=\sqrt{1-z^2}, L(z)=\log(1+z)-\log(1-z)$, continued from the interior of the interval to the upper half-plane. Define
$$
 F_{0,h}=\arcsin z,\quad F_{0,w}=r+iz,\quad
 F_{1,h}=\frac{\alpha(L-i\pi)/(2\pi)+C_0z}{r},\quad
 F_{1,w}=\frac{-\alpha z(L-i\pi)/(2\pi)-C_0}{r},
$$
$$
 C_0=\frac{\alpha\log(\delta/2)-C'}{2\pi}
 =-\frac{\alpha(\log(4\pi B)+1)+\tfrac12\log2}{2\pi}.
 \tag{6}
$$
Outside, the imaginary part of $L$ is $\pi$, and the real parts of both $F_1$ are zero. Inside we have
$$
 \Im F_0'=q,\quad \Im F_1'=-(\alpha/2)\Re F_0'',\qquad q_h=0,\ q_w=1 .
 \tag{7}
$$
Let $X_\pm=(1\mp x)/\delta$ and
$$
 D_0(X)=\mathbf1_{X>0}\left[U(X)-\sqrt X-(\alpha\log X+C')/(4\pi\sqrt X)\right].
$$
$D_0\in L^1$, and it is taken to be zero on the negative half-axis. Let $(\sigma_+,\sigma_-)=(-1,+1)$ correspond to $h$ and $(+1,+1)$ to $w$. The two approximations are written uniformly as
$$
 u_a(x)=\Re(F_0(x)+\delta F_1(x))+
 \sqrt{2\delta}\sum_{\nu=\pm}\sigma_\nu D_0(X_\nu).
$$
We now prove
$$
 \|u-u_a\|_{L^\infty(-1,1)}
 \le C\delta^{3/2}(1+\log^2 B),\qquad u=h,w .
 \tag{8}
$$

At the right endpoint $d_+=1-z$, and at the left endpoint $d_-=1+z$. Let
$$
 A_{0,\nu}=\sqrt{2d_\nu},\qquad
 A_{1,\pm}=\frac{\alpha(\log(d_\pm/\delta)\pm i\pi)+C'}{2\pi\sqrt{2d_\pm}},
 \qquad G_j=F_j-\sum_{\nu=\pm}\sigma_\nu A_{j,\nu}.
$$
On the real axis the real part of $A_{0,\nu}+\delta A_{1,\nu}$ is exactly the value obtained from $\sqrt{2\delta}\,U(X_\nu)$ by subtracting $\sqrt{2\delta}\,D_0(X_\nu)$. In particular, for $X_\nu<0$ the imaginary part of the logarithm is canceled by $\pm i\pi$, and the real part is zero. Direct differentiation of $A$ shows that $G$ still satisfies (7). At the right endpoint
$$
 \arcsin z=\pi/2-\sqrt{2d_+}+O(d_+^{3/2}),
 \quad F_{1,h}=-A_{1,+}+O(|d_+|^{1/2}(1+\log B+|\log |d_+||)).
$$
In the $w$ row the corresponding two terms have a positive sign, and there is in addition the analytic term $iz$. At the left endpoint reflection and conjugation give the same signs as $\sigma_-$. Hence, apart from analytic terms, the endpoint orders of $G_0,G_1$ are $d^{3/2}$ and $d^{1/2}(1+\log B+|\log d|)$, respectively. Each derivative loses at most one factor $d^{-1}$. The derivatives of fixed order of the analytic terms are $O(1+\log B)$, and $G_0$ is independent of $B$. Both are bounded at the endpoints and grow sublinearly at infinity. To verify that the Poisson extension is the real part of the analytic function, note that $r(z)=-iz+O(|z|^{-1})$ at infinity in the upper half-plane and $L(z)-i\pi=O(|z|^{-1})$. Hence the two real parts grow at most like $C_B(1+|z|^{3/4})$, and their Poisson integrals are controlled by the same exponent. The singularities at the endpoints have been removed, so the difference function takes the boundary value zero continuously and can be reflected oddly across the whole real axis. An entire harmonic function of sublinear growth is constant, so the difference function vanishes identically.

By (5), reflection and scaling, $I-K^\delta$ applied to each $U(X_\nu)$ is zero inside the interval. Hence the residual consists only of
$(I-K^\delta)\Re(G_0+\delta G_1)-q\delta$.
Let $d=1-|x|$. When $d\ge 2\delta$, use the Poisson extension at the three heights and Taylor expand $G_0,G_1$ to third and first order, respectively. By (7) and the width moments the second-order terms cancel, and at third order $\Im G_0'''=0$. The absolute value of the residual is at most
$$
 C\{\delta^4d^{-5/2}+\delta^3(1+\log B)d^{-3/2}\}.
 \tag{9}
$$
When $d<2\delta$, use directly the endpoint orders just obtained. The derivative of the nonanalytic part of $G_0$ tends to zero, the imaginary part of the derivative of the analytic linear term is exactly $q$, and the remaining analytic part contributes $O(\delta^2(1+\log B))$. Hence the residual is at most $C\delta^{3/2}(1+\log B)$. Outside, the real part of $F_0$ is exactly the required constant boundary value (in the $h$ row there is in addition an $O(e^{-\pi B})$ thermal tail), and the real part of $F_1$ is zero. In the outer $u-u_a$ the $D_0$ of the nearest endpoint is zero, and on the opposite side $X_\nu\ge 2/\delta$, so by (4) the outer difference is $O(\delta^2(1+\log^2 B))$. When convolved from outside into the interior it is further multiplied by at most $C\delta/(d+\delta)$.

Restrict the error to the interior and return to $y=Bx$, writing $e(y)=(u-u_a)(y/B)\mathbf1_{|y|<B}$. Then $D_i e=g$, and the estimates above give
$$
 \|g\|_\infty+\|g\|_1\le C\delta^{3/2}(1+\log B).
 \tag{10}
$$
In the physical $L^1(dy)$ the integral arising from (9) is at most
$CB(\delta^4\delta^{-3/2}+\delta^3(1+\log B)\delta^{-1/2})$. The near-endpoint region has length $O(1)$, and the contribution convolved in from outside is at most $C\delta^2(1+\log^3 B)$. All of these are within (10).

Here one must avoid a comparison that uses $K$ as a positive kernel. By Plancherel and Cauchy's inequality,
$$
 \|K*e\|_\infty^2\le C
 \int_{\mathbb R}\frac{|\widehat K(k)|^2}{\widehat D(k)+(1+B)^{-1}}\,dk
 \left(\langle e,De\rangle+(1+B)^{-1}\|e\|_2^2\right)
 \le C(1+\log B)\langle e,De\rangle.
$$
Near frequency zero $\widehat D(k)\asymp |k|$, at high frequency $\widehat K$ decays exponentially, and the last step also uses the spectral bound of §P.2.1. Next,
$\langle e,De\rangle\le\|e\|_\infty\|g\|_1,\ e=g+Ke$
give $\|e\|_\infty\le2\|g\|_\infty+C(1+\log B)\|g\|_1$. This proves (8). On the open interval use the continuous representatives. From
$u_a=\Re(G_0+\delta G_1)+\sqrt{2\delta}\sum_\nu\sigma_\nu U(X_\nu)$
we see that $u_a$ has continuous limits from the inside, so (8) also applies to the inner limits. In particular $w(1-)=\pi\delta\rho(B)$ and $h(1-)=\eta_\infty(B)-\eta(B)$.

### P.2.4 Consequences for the density and the endpoints

The composite approximation is $O(1)$ in both rows. For $d\ge\delta$ one can use (4) and $\delta(1+\log B)/\sqrt d$ directly, and for $d<\delta$ one uses the cancellation above. Hence on the whole line $\rho\le C(1+B)$ and $|\eta|\le C$, where the convolution formula suffices for the outer part. For fixed $x$, $\rho(x)/B\to1/(4\pi)$. At the right endpoint $x=1-\delta X$, for $X$ ranging over any fixed bounded positive interval (including $0+$), we have
$$
 w(x)=\sqrt{2\delta}\,U(X)+O(\delta^{3/2}(1+\log^2 B)),\qquad
 \pi/2-h(x)=\sqrt{2\delta}\,U(X)+O(\delta^{3/2}(1+\log^2 B)).
$$
This is the local expansion at the right endpoint plus the tail bound for the $D_0$ of the opposite side. Hence
$$
 \rho(B)=\sqrt{B/(8\pi)}(1+O(B^{-1}(1+\log^2 B))),\qquad
 \eta(B)=\sqrt{2\pi/B}(1+O(B^{-1}(1+\log^2 B))).
 \tag{11}
$$
By $U(0+)>0$ and continuity, $\rho\ge c\sqrt B$ on a small segment of fixed physical length inside the endpoint. The term $P_2\rho_i$ in the positive-kernel formula gives a lower bound of the same order at distance at most 1 inside and outside both endpoints. For small $B$ one can use $\rho\ge1/(2\pi)$ to unify this as $c\sqrt{1+B}$.

For the integral of the density, besides $\int_{-1}^1r=\pi/2,\ \int_{-1}^1r^{-1}=\pi$ we also have
$\int_{-1}^1xL/r=2\pi$, by integration by parts using $r'=-x/r,\ L'=2/r^2$. The total integral of the two compensating terms is $O(\delta^{3/2})$. From (8) we obtain the more precise
$$
 2N(B)=B^2/4-2BC_0-2\alpha B/\pi+O(\sqrt B(1+\log^2 B)).
 \tag{12}
$$

### P.2.5 Recovering $b$ and the mass

In (1) first take $\eta_\infty$. For $y>0$ we have $a(y)=(D\operatorname{sgn})(y)$. When $D$ is transferred on the symmetric interval from the sign function to $\eta_\infty$, only the cross terms between inside and outside remain. Let $r_\infty=\eta_\infty-(\pi/2)\operatorname{sgn}$. Then the constant multiple of the sign function cancels completely in the cross difference. The outer $r_\infty$ is exponentially small. For the terms in which the inner part multiplies the outer sign, use $|K(z-y)-K(z+y)|\le Cy z^{-3}$ for $0<y\le B/2,\ z\ge B$, and exponential decay for $B/2<y<B$. Hence
$$
 \int_0^B a(y)\eta_\infty(y)dy=
 \int_0^B(-p'(y))\,dy+O(B^{-2})=4\log B-\log4+O(B^{-2}).
$$

Next subtract the integral of $h(y/B)$. Let $A(y)=a(y)-8/(\pi y)$. Then
$A(y)=O(1/y)$ for small $y$ and $O(y^{-3})$ for large $y$. We have
$$
 \int_0^\infty yA(y)\,dy=-(9+4-1)/2=-6 .
$$
For a single width $a>0$, differentiate $(2/\pi)\int_0^\infty [y\arctan(a/y)-a]dy$ with respect to $a$ to get first $-a$, and then integrate from the value at zero. Moreover
$\int_0^1 (\arcsin x)/x\,dx=(\pi/2)\log 2$, by integration by parts with $x=\sin\theta$. Using $|\arcsin x-x|\le Cx^3$, which holds on $[0,1]$, and $\int_B^\infty |yA(y)|=O(B^{-1})$, we get
$$
 \int_0^B a(y)\arcsin(y/B)dy=4\log2-6/B+O(B^{-2}).
$$
In the next term we use
$$
 \int_0^1 \frac{L(x)}{xr(x)}dx=\pi^2/2 .
$$
Replace the argument of $L$ by $s x$ and differentiate with respect to $s$. The integral of the derivative is
$2\int_0^{\pi/2}(1-s^2\sin^2\theta)^{-1}d\theta=\pi/\sqrt{1-s^2}$, and integrating from 0 to 1 gives the claim. Hence
$$
 \int_0^B a(y)\delta\Re F_{1,h}(y/B)dy
 =\frac{8\alpha+16C_0}{B}+O(B^{-2}(1+\log B)).
$$
Here the error in replacing $a(y)$ by $8/(\pi y)$ is controlled in the first half of the range by $|\Re F_{1,h}|\le C(1+\log B)y/B$ and $\int_0^\infty y|A(y)|dy<\infty$, and in the second half by $A=O(B^{-3})$ and integrability at the endpoint. In the second half the right-endpoint compensating term gives $O(B^{-3/2})$, by $D_0\in L^1$ and $a=O(B^{-1})$. In the first half, and for the left-endpoint compensating term, decay at the far end gives $O(B^{-2}(1+\log^3 B))$. Finally, the integral of the error in (8) is $O(B^{-3/2}(1+\log^3 B))$.

Exactly $8\alpha=6$. Combining the terms gives
$$
 4\log b=4\log(B/2)-16C_0/B+O(B^{-3/2}(1+\log^3 B)),\qquad
 b=B/2-2C_0+O(B^{-1/2}(1+\log^3 B)).
 \tag{13}
$$
Together with (12) this gives
$$
 2N(B)=b^2-3b/\pi+O(\sqrt b(1+\log^3 b)).
$$
In particular, every sufficiently large $b$ selects a unique $B=B_*(b)$, and $N'(B)\asymp1+B$ holds for $B\ge0$.

By $\eta=\eta_\infty-K^\delta*h$ (with the convolution evaluated at $y/B$),
$$
 \frac{\eta(B+4Y)}{\sqrt{2\delta}}\longrightarrow V(Y)\quad(Y\ge0)
 \tag{14}
$$
with an upper bound independent of $B,Y$. Specifically, let $A_B(X)=(\pi/2-h(1-\delta X))/\sqrt{2\delta}$. For $X<0$ it is uniformly exponentially small, and for fixed $X>0$ it tends to $U(X)$. For $0<X\le1$ use the near-endpoint expansion of §P.2.4. For $1<X\le1/(2\delta)$ use $\pi/2-\arcsin(1-\delta X)=O(\sqrt{\delta X})$. In $A_B$ the leading right-endpoint term of $F_{1,h}$ contributes $O((1+\log X)/\sqrt X)$, and $F_{1,h}$ after subtraction of this term contributes at most $C\delta\sqrt X(1+\log B)$. The arguments of $D_0$ at both endpoints are greater than one, so their contributions are bounded by (4), and the error in (8) contributes $O(\delta(1+\log^2 B))$. For larger $X$ use $h=O(1)$. Hence $|A_B(X)|\le C\sqrt{1+X}$ for $X>0$. By $\int K^1=1$, the left-hand side of (14) equals $\int K^1(X+Y)A_B(X)dX$ plus a uniformly exponentially small term. For negative $X$ use the absolute mass of the kernel, and for positive $X$ dominate by $C\sqrt{1+X}/(1+X^2)$. Then (5) gives (14).

Exchange the order of integration in (2). $S(y)=e^{-\pi y}(1+O(e^{-2\pi B}))$ holds uniformly for $y>B$, and $\eta>0$. Substituting $z=B+4Y$, the domination for (14) and the Laplace formula give
$$
 \begin{split}
 m_*&=2\int_B^\infty S(y)\int_B^y\eta(z)\,dz\,dy\\
 &\sim \frac8\pi e^{-\pi B}\sqrt{8/B}
           \int_0^\infty e^{-4\pi Y}V(Y)\,dY
 =\frac8\pi e^{-\pi B}\sqrt{8/B}\,\frac{\sqrt\pi C(4\pi)}{8\pi}.
 \end{split}
$$
Here $C_4(2\pi)=\sqrt{2\pi}/e$ and $C_4(\pi)=\sqrt{2/e}$, so $C(4\pi)=\pi\sqrt2 e^{-3/2}$. By (6) and (13),
$e^{-\pi B}\sim2(4\pi B e)^{3/2}e^{-2\pi b}$. Finally,
$$
 \boxed{m_*\sim\frac{4e^{-3/2}}{\sqrt{\pi B}}e^{-\pi B}
 \sim128\pi b e^{-2\pi b}.}
$$

### P.2.6 The derivative of the integrated quantity

Write $\mathcal P(b)=\pi^{-1}\int_{-B_*(b)}^{B_*(b)}\epsilon(x)\,dx$. At the moving endpoints $\epsilon=0$. The endpoint derivative of §P.2.1 and $b'(B)>0$ give $\partial_b\epsilon=4\pi\rho/b$. Hence
$$
 \mathcal P'(b)=4N(B_*(b))/b=2b+O(1),\qquad \mathcal P(b)=b^2+O(b).
$$
What is differentiated here is the solution of the integral equation. The root density bounds used for the paired spectrum also include the lower bound of §P.2.1 for inverting the compression, the lower bound of §P.2.4 in the unit neighborhoods inside and outside the endpoints, the limit $\rho_B(x)/B\to1/(4\pi)$ for fixed $x$, and $\|\epsilon'\|_\infty=\|\eta\|_\infty\le C$. At the parameter value $B=0$, extension by the empty interval gives $\rho_0=1/\pi$, $N(0)=0$ and $N'(0+)=2/\pi$.
