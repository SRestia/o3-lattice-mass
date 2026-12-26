# 附录 P　极性热环、三色接触算子与变号积分方程

[返回正文](论文.md)　·　[S　配对谱与热迹](附录S-配对谱与热迹.md)

本附录给出配对谱计算的两个输入。第一部分将时间方向的奇偶分配函数写成正迹类算子幂的迹，确定其各粒子数扇区的最大本征线可由自旋一玻色接触算子的简单基态给出。第二部分解配对中心的标量问题，确定其有效奇偶代价 $m_*\sim128\pi b e^{-2\pi b}$。两者之间的有限周长推导见附录 S。以下 $n$ 表示粒子数，$h$ 表示离散行数，第二部分的 $B$ 表示根区间的半长。

构造和半线匹配借鉴文献 [O4] §§4.2、5。以下直接计算 $S^2$ 的转移算子、接触条件及变号核的压缩逆与端点常数，所需结论不依赖预设的复根排列。

## P.1　热环与接触算子

### P.1.1 Hilbert 空间、展开与范数

给定空间周长 $W>0$、逸度参数 $b>0$。取
$$
 {\cal M}=(\mathbb R/(2\pi\mathbb Z)\times S^2)/((v,\sigma)\sim(v+\pi,-\sigma)),
 \quad E=-\tfrac12(\partial_v^2+\Delta_{S^2}),\quad G=e^{iv}\sigma .
$$
体积取概率归一化。在热半群中把较大空间坐标的乘子放在左边，定义未归一化热环积分
$$
 {\cal I}_W\!\left[\prod_{\nu=1}^r u_\nu(x_\nu)\right]
 =\operatorname{Tr}\!\left[e^{-(W-x_r)E}M_{u_r}
 e^{-(x_r-x_{r-1})E}\dotsm M_{u_1}e^{-x_1 E}\right],
 \quad 0\le x_1\le\cdots\le x_r\le W .
$$
$M$ 表示乘法。等价地在相邻点间用正热核接成环，其总质量为 $Z_{\rm row}=\operatorname{Tr}(e^{-WE})<\infty$。由右式或连续 Brownian 桥可取行路径积分。改用相对球面概率乘 $dz$ 的热密度时，每个分割点新测度的常数与该点作为前段终点时的密度常数相消，故此处的迹与热条分割完全一致。

$n$ 个位置标号在 $(\mathbb R/W\mathbb Z)^n$，颜色在 $(\mathbb C^3)^{\otimes n}$。Hilbert 空间取位置、颜色同时置换的不变部分，测度为 $d^n X/n!$，即有序室的 Lebesgue 测度。令
$$
 T_n(Y,B;X,A)=b^{2n}{\cal I}_W\!\left[\prod_{\nu=1}^n
 G_{B_\nu}(Y_\nu)\overline{G_{A_\nu}(X_\nu)}\right].
$$
$T_0=Z_{\rm row}$。作为正秩一算子的积分，$T_n\ge0$，迹为 $Z_{\rm row}(b^2 W)^n/n!$，因为每个位置 $\sum_a |G_a|^2=1$。因此全直和是迹类。任一奇偶子列均有正范数的最大点。

对 $h$ 行环，每条边放
$\exp(b^2\int_0^W G_j(x)\cdot\overline{G_{j+1}(x)}\,dx)$。
展开后绝对值积分和至多 $e^{h b^2 W} Z_{\rm row}^h$。每行平移相位，只有前后边粒子数相等才有贡献。每边排序后恰好抵消一个 $n!$，故配分函数为 $\sum_{n\ge0}\operatorname{Tr}T_n^h$。若一条时间缝取 $G\mapsto-G$，各项多出 $(-1)^n$。由两配分函数取半和、半差可分别提取偶、奇直和的正算子迹。这里的 $h$ 指离散时间，和 $n$ 个粒子无关。

### P.1.2 两个算子共用的正锥

实 Cartesian 基上设
$$
 s=3^{-1/2}\sum_a e_a\otimes e_a,\qquad K_0=3|s\rangle\langle s|,\qquad
 H_c=-\sum_{\nu=1}^n\partial_\nu^2+
 2c\sum_{\nu<\mu}\delta(X_\nu-X_\mu)(2I-K_0)_{\nu\mu},\quad c>0 .
$$
每个接触迹的测度按 $\int dX_\nu dX_\mu\,\delta(X_\nu-X_\mu)$ 解释。型域为对称 $H^1$。沿差坐标的一维迹界给出任意相对小的型界，因而型闭、下有界，紧嵌入给出紧预解式。$n=0$ 取 $H_c=0$。

以 $e_\pm=(e_1\pm i e_2)/\sqrt 2, e_0=e_3$ 为正交归一基。列向量分量 $G_\pm=e^{iv}(\sigma_1\mp i\sigma_2)/\sqrt2$。互换正负记号不影响以下结论。$s=(|+-\rangle+|-+\rangle+|00\rangle)/\sqrt3$。每个总磁量 $m=\#(+)-\#(-)$ 扇区的锥就是各颜色分量几乎处处实非负。

**热环严格正。** 令 $z=\sigma_3$，方位为 $\theta$。对 $v,\theta$ 作傅里叶分解，标签 $q,k\in\mathbb Z$。把 $z\leftrightarrow-z$ 按奇偶 $r=0,1$ 分为正半区，商条件为 $q+k+r\equiv0\bmod 2$。各区间上的热半群生成元为
$$
 \tfrac12\{\partial_z(1-z^2)\partial_z-k^2/(1-z^2)-q^2\}
$$
（此处 $\partial_z(1-z^2)\partial_z$ 表示散度型算子）。0 处偶部取 Neumann，奇部取 Dirichlet，1 处取球面形式延拓。各缩减型取绝对值不增，故热核非负。对任意两个内部点，在含这两点的内紧区间杀死边界的热核是严格正的下界，可由型域限制和正部比较或扩散杀死得到。每次插入按照固定步长移 $q,k$，0 色还切换 $r$，径向因子为 $z$ 或 $\sqrt{(1-z^2)/2}$，都严格正。输入与输出颜色串的总磁量相同，故总 $q,k$ 位移为零，而 0 色数的奇偶由 $n,m$ 确定。于是从任一合法标签出发都能闭合，每项非负，取初始 $q=k=r=0$ 的项已严格正。这个表述用不同插入点即可，碰撞集为零测。热迹展开的收敛也可由下节的热谱壳估计保证。

**接触基态严格正且简单。** 在全标号环面先写出同一个型，再限制到对称部分。全型与对称投影可交换，因此一个对称本征向量的弱等式可对任意标号测试函数使用，包含仅在单个颜色串非零的测试函数。这避免了把 $|+-\rangle$ 与 $|-+\rangle$ 重复当作独立物种的计数问题。各非对角接触矩阵元非正，故分量取模不增型值，给定磁量的基态可取非负实向量 $u$。

令 $A_\alpha$ 是一个颜色串 $\alpha$ 的标量对角算子，保留系数 $2c(2-\mathbf 1_{\alpha_\nu+\alpha_\mu=0})$ 的接触项，颜色按 $+1,0,-1$ 计。基态能量为 $E_0$，取 $a>0$ 使 $a+E_0>0$，则
$$
 (A_\alpha+a)u_\alpha=(a+E_0)u_\alpha+
 2c\sum_{\nu<\mu}\ \sum_{\alpha'\ne\alpha}
 (K_{0,\nu\mu})_{\alpha\alpha'}\,\delta(X_\nu-X_\mu)u_{\alpha'} .
$$
右边是非负体源与迹源。标量预解式保持这种锥，测试解的负部即证。对非零非负体源 $g$，还具有 $(A_\alpha+a)^{-1}g\ge C_{n,c,W,a}\int g>0$ 的体及迹下界。证明如下。

将各差坐标的周期 delta 换成质量 1 的非负磨光，在时长 $s\in[1,2]$ 的自由 Brownian 桥上积分。完整自由核的分母有正常数下界。在 $0<t\le s/2$ 另一段核有常数上界，而差坐标密度至多 $C(1+t^{-1/2})$。另一半反向相同。磨光后势能时间积分的桥期望一致有界，Jensen 不等式给出热核的统一严格正下界。在 $[1,2]$ 上积分 $e^{-as}$ 即得所需预解式下界。平移距离 $\epsilon$ 的迹满足
$\|\gamma_\epsilon v-\gamma_0 v\|_2\le C\sqrt{|\epsilon|}\|v\|_{H^1}$，由沿法向积分和 Cauchy 不等式得到。磨光型因而以 $O(\sqrt\epsilon)$ 在 $H^1\to H^{-1}$ 收敛。统一强制性及预解式差公式给出解在 $H^1$ 中收敛，也给出各迹的 $L^2$ 收敛。体和迹的非负下界因此都保留。

若一个分量非零，它对所有接触迹有严格正下界。上式再迫使所有经 $(+,-)\leftrightarrow(0,0)$ 可达的分量非零。固定 $n,m$，负色数在 $[\max(0,-m),\lfloor(n-m)/2\rfloor]$ 的连续整数间取值，边正好连接相邻计数，位置置换补齐同计数颜色串。故所有分量严格正。若实基态有异号部分，取模也是基态，正负部分便是支撑不交的非零非负基态，与严格正矛盾。第二个实正交基态不可能存在。算子为实，故复基态空间也是一维。

### P.1.3 型交换、旋转和缝

球谐分解有 $q\in\mathbb Z,\ j\ge0,\ q\equiv j\bmod2$ 及 $E_{qj}=(q^2+j(j+1))/2$。取
$$
 x=(q+j+1/2)/2,\quad y=(q-j-1/2)/2,\quad
 E=x^2+y^2-\tfrac18,\quad J=P(x)+P(y),\quad P(z)=(4z^3-z)/3.
$$
球面坐标乘以 $j$ 次调和多项式只能得到 $j\pm1$ 次球谐，这是调和分解或取迹的一次计算。因此 $G_a$ 使 $x,y$ 之一加 1，另一不变。$P(z+1)-P(z)=(2z+1)^2$ 给出
$$
 [E,[E,G_a]]=[J,G_a],\qquad
 [E,[E,\overline G_a]]=-[J,\overline G_a].
$$

先说明以下对易子计算和循环换位的收敛性。实轴上每个插入使 $q$ 变动一，$j$ 变动一，起始给定 $(q,j)$ 后，按磁量逐步枚举，路径数至多 $C_n(1+j)^{2n+1}$，每个乘法矩阵元模至多一。令 $R=\max(1,|q|,j)$。途中各能量满足 $|E_{q'j'}-E_{qj}|\le C_nR$。有序室的全部热间隔和为 $W$，故在给定复紧邻域内，含下文扭角 $|\zeta|\le D$、$a$ 次单侧空间导数及 $d$ 次扭角导数后，壳 $R$ 的绝对和至多
$$
 C R^{2n+2+2a+d}\exp(-W R^2/2+C'R).
$$
固定 $n$，对 $W$ 在正紧区间一致。插入有限个 $J$ 或能量还只增加固定多项式，故循环换位可逐条闭合标签路完成再求和。上节径向热核也可先按 $j\ge|k|,\ j-|k|\equiv r\bmod2$ 的球谐分解，径向乘子仍只连 $j\pm1$，同样适用此尾界。
对一个插入点求导插入 $[E,M_u]$。于所有点分离时，对输出和输入分别求二阶导数并相减，所得是热迹中全部 $J$ 对易子之和，由循环性为零。对输出点 $x$ 从左到右越过输出点 $y$，一阶导数跳跃为
$$
 [[E,G_a],G_b]=-\nabla G_a\cdot\nabla G_b
 =2G_aG_b-\delta_{ab}\sum_d G_d^2 .
$$
两点各给同一跳跃，故负 Laplacian 的奇异项为 $-2\delta(2I-K_0)$，恰由 $H_1$ 的接触项抵消。输入取共轭，混合碰撞由 $[[E,G_a],\overline G_b]=[[E,\overline G_b],G_a]$ 在输入输出相减时抵消。接触系数由此固定为 $c=1$。

上述热谱壳估计给各有序室直到闭边界的单侧导数界，乘法算子互相交换给出公共连续迹。分片求分布一阶导数，内界面的函数跳跃为零，故核在全标号环面属于 $H^1$。再求一次时，分室分部积分只产生各个面上的一阶跳跃。多重碰撞的余维至少二，面测度为零。例如从每室剔除到这些交集距离 $\le\varepsilon$ 的管，新增面的面积 $O_{n,W}(\varepsilon)$，函数及室内一阶导数有界，故极限无额外项。每个面按差变量的 $\delta$ 计，已含两坐标各一次的贡献。于是 $T_n:L^2\to H^1$ 有界，对称光滑测试函数上的分布等式由稠密性给出
$$
 h_1(T_n u,v)=h_1(u,T_n v)\quad(u,v\in H^1),
$$
其中 $h_1$ 为 $H_1$ 的闭型。自伴性给 $T_n D(H_1)\subset D(H_1)$ 且 $H_1 T_n u=T_n H_1 u$，从而预解式对易。

在固定磁量内，简单基态现在是 $T_n$ 的本征向量。紧、非负、非零的 $T_n$ 在该扇区的最高本征向量可取非负，因为其核非负。它与严格正的基态重叠，故两本征值相等。每个 SO(3) 不可约成分有整数自旋并含磁量 0，最高本征空间对旋转不变，所以磁量 0 取得全空间范数。对 $n=2M+\ell,\ \ell=0,1$，常位置函数乘 $s^{\otimes M}\otimes e_0^{\otimes\ell}$ 的完全对称化是非零非负的纯自旋 $\ell$ 向量，必与磁量 0 的基态重叠。该基态因简单性是总自旋平方本征向量，故自旋为 $\ell$。当 $\ell=1$ 时升算子把它送到磁量 1 且不消灭它，任何更低磁量 1 态都能从其某个不可约分量降到磁量 0，矛盾。于是磁量 $\ell$ 的基态取得 $\|T_n\|$。其中的简单性指给定磁量扇区，不要求自旋一的整个多重态一维。

最后在热迹最左端插入 $R_\zeta f(v,\sigma)=f(v+\zeta,\sigma)$。$R_\zeta G_a=e^{i\zeta}G_aR_\zeta$，故输出绕正向一周乘 $e^{i\zeta}$，输入为共轭逆协变，缝荷因子为 $e^{i\zeta q}$。确切地，若 $P$ 为未合缝的热乘积，$h_\zeta(v,\sigma)=(v+\zeta,\sigma)$，则 $\operatorname{Tr}(R_\zeta P)=\int P(h_\zeta u,u)\,du$。实 $\zeta$ 下为起点 $u$ 到终点 $h_\zeta u$ 的正桥权，Gram 证明仍适用。对易子证明中 $E,J$ 与 $R_\zeta$ 交换，分部积分边界按同一扭角抵消，故型交换也成立。只用共同相位时，以 $U_\zeta=\exp(i\zeta\sum X_\nu/W)$ 回到周期规，
$$
 U_\zeta^{-1}H_1(\zeta)U_\zeta=H_1+2\zeta P_{\rm tot}/W+n\zeta^2/W^2 .
$$
$P_{\rm tot}=-i\sum_\nu \partial_\nu$。零扭角简单基态因平移保持正性而具有总动量 0。实小扭角时它在固定规下仍为本征向量，简单谱隙由固定 $n,W$ 的型连续性保留。固定周期规下的热核乘子与 $e^{i\zeta q}$ 均解析，上述热谱壳的高斯衰减给出复紧集上的一致收敛。因此用固定基态 $\psi$ 的矩阵元
$$
 \langle\psi,U_\zeta^{-1}T_n(\zeta)U_\zeta\psi\rangle
$$
可解析延拓，实小扭角上的本征公式若已求出，即可沿正则点解析延拓。这里不要求简单谱隙对 $n,W$ 一致，也没有在复扭角使用正性。

## P.2　标量方程及端点代价

以下 $H$ 为标量卷积核，与接触算子 $H_c$ 分开。$\eta$ 为实奇函数，与时间缝符号分开。§P.2.2 的 $U(X),V(Y)$ 是半线函数，正文 §6 与附录 H 的 $U,V$ 是积分常数。§P.2.3 的 $r(z),L(z)$ 为复函数，$h$ 为区间问题的辅助函数，均限于本节，与热环参数 $r$、块边 $L$ 和其他章节的测试函数区分。

### P.2.1 区间问题和正性

记 $P_a(x)=a/[\pi(x^2+a^2)]$，在全线上卷积。下标 $i,o$ 表示分别乘 $1_{(-B,B)}$ 和 $1_{\mathbb R\setminus(-B,B)}$，$D_i$ 为先延零再压缩到区间。置
$$
 K=P_3+P_2-P_1,\quad D=I-K,\quad S(x)=1/(2\cosh\pi x),\quad H=P_{1/2}-P_{5/2},
$$
$$
 p(x)=4\log b-\log((x^2+1)(x^2+4)),\qquad f(x)=\log(b^2/(x^2+9/4)).
$$
傅里叶变换取 $e^{-ikx}$，置 $t=e^{-|k|}$。有
$$
 \widehat P_a=t^a,\quad \widehat D=(1+t)(1-t^2),\quad \widehat S=\sqrt t/(1+t).
$$
故 $H=DS$，且 $f=S*p$。后式从 $\widehat {p'}=2\pi i\,\mathrm{sgn}(k)(t+t^2)$ 和无穷远常数得出。

给定 $B>0$ 解
$$
 \rho=1/\pi+K\rho_i,\quad \eta=-p'+K\eta_i,\quad
 \epsilon=p+K\epsilon_i,\qquad \epsilon(\pm B)=0.
$$
先解头两个，第三式同时确定 $b=b(B)$。由 $\widehat D\ge1-t^2$，$D_i\ge c(1+B)^{-1}I$，因为 $P_2$ 区间行和最大为 $2\arctan(B/2)/\pi$。故头两个方程各有唯一的区间 $L^2$ 解，向外用卷积式延拓后两解都光滑有界，$\rho$ 偶、$\eta$ 奇。对 $B$ 的光滑和实解析性可先换到固定区间，由有界逆的局部 Neumann 级数得到。

$K(0)<0$，不能用该核直接迭代正性。置 $R=S*P_{1/2}$，则 $\widehat R=t/(1+t)$，质量 $1/2$。$R$ 偶且正半轴严格递减，可将 $S$ 展成区间指标之正叠加，逐个卷积求导看出。对 $D u_i=g-u_o$ 作用 $I-R=(I+P_1)^{-1}$，得
$$
 u=(I-R)g+Lu,\qquad Lu=P_2u_i+Ru_o .
$$
有界函数上也有 $(I+P_1)(I-R)=I$，因为 $R+P_1*R=P_1$ 是 $L^1$ 核之间的恒等式。首项在两方程分别为 $1/(2\pi)$ 和 $2x/(1+x^2)$。$L$ 的列和至多 1。若起点在区间，则经第一步至少 $c/(1+B)$ 的质量到外侧，第二步损失其一半。若起点在外侧，第一步即损失一半。因此 $\|L^2\|_{1\to1}\le1-c'/(1+B)=:\gamma_B<1$。对有界函数令 $Q=R1_o,\ P=P_21_i$，则
$$
 L^n=Q^n+\sum_{j=0}^{n-1} L^{n-j-1}P Q^j.
$$
$Q$ 的无穷范数至多 $1/2$。和式最后一项至多 $2^{1-n}$，前面诸项的无穷范数之和至多
$CB\sum_{j=0}^{n-2}2^{-j}\gamma_B^{\lfloor(n-j-2)/2\rfloor}$，这里用 $P$ 从 $L^\infty$ 到 $L^1$，最后一步用 $L$ 从 $L^1$ 到 $L^\infty$。固定 $B$ 时这些界对 $n$ 可和，因为双和由 $\sum_{j\ge0}2^{-j}\sum_{m\ge0}\gamma_B^{\lfloor m/2\rfloor}$ 控制。因而 $I-L$ 在有界函数空间可逆，逆为算子范数收敛的 $\sum_{n\ge0}L^n$。原压缩方程的唯一 $L^2$ 解由卷积延拓后有界，而且经 $I-R$ 变换满足新方程，故它正是新方程的唯一有界解，等于此级数作用于相应的首项。这里不要求 $\|L\|_{\infty\to\infty}<1$。限制奇函数至正半轴，两个差核 $P_2(x-y)-P_2(x+y)$ 和 $R(x-y)-R(x+y)$ 对 $x,y>0$ 均为正。因此
$$
 \rho\ge1/(2\pi),\qquad \eta(x)\ge 2x/(1+x^2)>0\quad(x>0).
$$

取 $\epsilon(x)=\int_x^B\eta(y)\,dy$。无边界项的微分说明 $\epsilon-K\epsilon_i-p$ 为常数。于 0 换序积分令它为零，得
$$
 4\log b=\log4+\int_0^B a(y)\eta(y)\,dy,\qquad
 a(y)=1-2\int_0^y K(z)\,dz
 =\frac2\pi\{\arctan(3/y)+\arctan(2/y)-\arctan(1/y)\}.
 \tag{1}
$$
故 $\epsilon$ 内正外负。对边界微分得 $\partial_B\epsilon=4\pi(\log b)'\rho$，所以
$$
 4(\log b)'=\frac{\eta(B)}{\pi\rho(B)}>0,\qquad
 N(B)=\int_{-B}^B\rho,\qquad N'(B)=2\pi\rho(B)^2 .
$$
最后一式来自 $\partial_B\rho_i$ 的区间内部方程，右边为 $\rho(B)(K(x-B)+K(x+B))$。把逆作用到常数 $1$ 得 $\pi\rho_i$，再加边界导数 $2\rho(B)$ 即得。由 $D\epsilon_i=p-\epsilon_o$，
$$
 m_*=-f(0)+(H*\epsilon_i)(0)=-(S*\epsilon_o)(0)>0 .
 \tag{2}
$$

### P.2.2 归一化与半线方程

全线奇函数 $\eta_\infty(x)=(\pi/2)\tanh(\pi x/2)$ 满足 $D\eta_\infty=-p'$。可先对两边求导，用 $\widehat{\eta_\infty'}=\pi k/\sinh k$，再由奇性确定积分常数，从而不用在频率零处相乘一般分布。置
$$
 \delta=4/B,\quad \alpha=3/4,\quad K^\delta=P_{3\delta/4}+P_{\delta/2}-P_{\delta/4},
 \quad w(x)=\pi\delta\,\rho_i(Bx),\quad h(x)=\eta_\infty(Bx)-\eta_i(Bx).
$$
在 $|x|<1$，$(I-K^\delta)(h,w)=(0,\delta)$。在外部 $(h,w)$ 与 $((\pi/2)\operatorname{sgn}x,0)$ 仅差 $O(e^{-\pi B})$。核的宽度对 $\delta$ 的比为 $3/4,1/2,1/4$，相应符号为 $+,+,-$。带符号的零、一、二次矩依次是 $1,1,\alpha$。

在 $\mathbb C\setminus(-\infty,0]$ 取主支，令
$$
 C_4(s)=\frac{\sqrt{s}\exp[\frac{s}{2\pi}(\log(s/(2\pi))-1)]}{\Gamma(1+s/(2\pi))},
 \qquad C(s)=\frac{C_4(s/2)^2}{C_4(s/4)} .
$$
用 $|\Gamma(1+iu)|^2=\pi u/\sinh(\pi u)$ 得
$$
 C(ik)C(-ik)=\frac{(1-e^{-|k|/2})^2}{1-e^{-|k|/4}}=1-\widehat K^1(k).
$$
Stirling 展开给 $C(s)=1+O(1/|s|)$ 在 $|\arg s|\le3\pi/4$ 的大参数上一致，而在零附近
$$
 C(s)=\sqrt s\,\left[1+\frac{s}{2\pi}
 \left(\alpha(\log s-\log(2\pi)-1+\gamma_E)-\tfrac12\log2\right)
 +O(|s|^2(1+|\log s|^2))\right].
 \tag{3}
$$
特别 $-\tfrac12\log2$ 源自对缩放 $s/2,s/4$ 的不同取值。

定义支撑于正半线的 $U,V$ 为下式的 Laplace 逆变换，
$$
 {\cal L}U=\frac{\sqrt\pi}{2s C(s)},\qquad {\cal L}V=\frac{\sqrt\pi C(s)}{2s}.
$$
各自减去 $\sqrt\pi/(2(s+1))$ 后，竖线上的余项为 $O(|s|^{-2})$。逆变换连续，向右闭合知负半轴及零处该余项为零。故 $U(0+)=V(0+)=\sqrt\pi/2$。求大 $X$ 渐近时把 Bromwich 路径移到 $\arg s=\pm3\pi/4$ 的射线和半径 $1/X$ 的连弧，原函数和倒数在其间解析，Stirling 界及 $e^{sX}$ 保证远端移线成立。用 (3) 展开，余项在变元 $sX$ 下积分为 $O(X^{-3/2}(1+\log^2 X))$。由 $\mathcal L^{-1}(s^{-u})=X^{u-1}/\Gamma(u)$ 在 $u=1/2$ 的导数和 $\psi(1/2)=-\gamma_E-2\log2$，得到
$$
 U(X)=\sqrt X+\frac{\alpha\log X+C'}{4\pi\sqrt X}
 +O(X^{-3/2}(1+\log^2X)),\quad C'=\alpha(\log(8\pi)+1)+\tfrac12\log2,\qquad
 V(Y)=O((1+Y)^{-1/2}).
 \tag{4}
$$
全线上有
$$
 U-K^1*U=-V(-\cdot)\quad\text{几乎处处}.
 \tag{5}
$$
确实对远离零频率的光滑紧支撑测试函数，Laplace 变换取边界值得傅里叶变换，卷积可由 $U(X)=O(\sqrt{1+|X|})$ 和核的二次衰减换序。在 $k\ne0$，因子分解给 $(1-\widehat K^1)\widehat U=\sqrt\pi C(-ik)/(2ik)=-\widehat V(-k)$。故两边之差为多项式。$U-\sqrt{X_+}$ 有界且趋零，每个宽度 $a$ 都有 $P_a*\sqrt{X_+}=\Re\sqrt{X+ia}$，由次线性增长的 Poisson 延拓唯一性得出。于是差多项式在两端趋零，只能恒为零。连续性还给出 $(K^1*U)(-Y)=V(Y)$ 对 $Y=0$ 成立。这里没有假定这个变号核保持半线上的正性。

### P.2.3 端点一致误差

取 $r(z)=\sqrt{1-z^2}, L(z)=\log(1+z)-\log(1-z)$ 从区间内部向上半平面延续。定义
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
外部 $L$ 的虚部为 $\pi$，两 $F_1$ 的实部为零。内部有
$$
 \Im F_0'=q,\quad \Im F_1'=-(\alpha/2)\Re F_0'',\qquad q_h=0,\ q_w=1 .
 \tag{7}
$$
令 $X_\pm=(1\mp x)/\delta$，
$$
 D_0(X)=\mathbf1_{X>0}\left[U(X)-\sqrt X-(\alpha\log X+C')/(4\pi\sqrt X)\right].
$$
$D_0\in L^1$，负半轴取零。以 $(\sigma_+,\sigma_-)=(-1,+1)$ 对应 $h$，$(+1,+1)$ 对应 $w$。两种近似统一写成
$$
 u_a(x)=\Re(F_0(x)+\delta F_1(x))+
 \sqrt{2\delta}\sum_{\nu=\pm}\sigma_\nu D_0(X_\nu).
$$
下面证明
$$
 \|u-u_a\|_{L^\infty(-1,1)}
 \le C\delta^{3/2}(1+\log^2 B),\qquad u=h,w .
 \tag{8}
$$

右端 $d_+=1-z$，左端 $d_-=1+z$。令
$$
 A_{0,\nu}=\sqrt{2d_\nu},\qquad
 A_{1,\pm}=\frac{\alpha(\log(d_\pm/\delta)\pm i\pi)+C'}{2\pi\sqrt{2d_\pm}},
 \qquad G_j=F_j-\sum_{\nu=\pm}\sigma_\nu A_{j,\nu}.
$$
在实轴上 $A_{0,\nu}+\delta A_{1,\nu}$ 的实部正好是从 $\sqrt{2\delta}\,U(X_\nu)$ 扣去 $\sqrt{2\delta}\,D_0(X_\nu)$ 后的值。特别对 $X_\nu<0$，对数虚部被 $\pm i\pi$ 抵消，其实部为零。直接微分 $A$ 可见 $G$ 仍满足 (7)。在右端
$$
 \arcsin z=\pi/2-\sqrt{2d_+}+O(d_+^{3/2}),
 \quad F_{1,h}=-A_{1,+}+O(|d_+|^{1/2}(1+\log B+|\log |d_+||)).
$$
$w$ 行相应两项取正号，另含解析项 $iz$。左端反射共轭所得符号与 $\sigma_-$ 相同。故各 $G_0,G_1$ 除解析项外的端点阶数分别为 $d^{3/2}$ 和 $d^{1/2}(1+\log B+|\log d|)$，每次导数至多损失一个 $d^{-1}$，解析项固定阶导数为 $O(1+\log B)$，其中 $G_0$ 独立于 $B$。两者端点有界、无穷远次线性增长。为验证 Poisson 延拓就是解析函数实部，注意 $r(z)=-iz+O(|z|^{-1})$ 于上半平面无穷远，$L(z)-i\pi=O(|z|^{-1})$，故两实部增长至多 $C_B(1+|z|^{3/4})$，其 Poisson 积分也由同一指数控制。端点已去奇性，差函数连续取零边界值，可在全部实轴奇反射。由次线性增长的整调和函数为常数，差函数恒为零。

由 (5) 和反射缩放，各 $U(X_\nu)$ 在区间内的 $I-K^\delta$ 作用为零。因此残差只剩
$(I-K^\delta)\Re(G_0+\delta G_1)-q\delta$。
设 $d=1-|x|$。当 $d\ge 2\delta$，用三个高度的 Poisson 延拓，对 $G_0,G_1$ 分别 Taylor 展开到三、一次。由 (7) 及宽度矩，二阶项消去，三阶的 $\Im G_0'''=0$。残差的绝对值至多
$$
 C\{\delta^4d^{-5/2}+\delta^3(1+\log B)d^{-3/2}\}.
 \tag{9}
$$
当 $d<2\delta$，直接用刚才的端点阶数。$G_0$ 非解析部分的导数趋零，解析线性项的导数虚部即 $q$，其余解析部分贡献 $O(\delta^2(1+\log B))$。因此残差至多 $C\delta^{3/2}(1+\log B)$。外侧的 $F_0$ 实部恰为所需的常数边界值（$h$ 行另有 $O(e^{-\pi B})$ 热尾），$F_1$ 实部为零。外侧 $u-u_a$ 的最近端 $D_0$ 为零，对侧 $X_\nu\ge 2/\delta$，由 (4) 外侧差为 $O(\delta^2(1+\log^2 B))$。外侧卷入内部还乘至多 $C\delta/(d+\delta)$。

把误差限制在内部并回到 $y=Bx$，记 $e(y)=(u-u_a)(y/B)\mathbf1_{|y|<B}$。于是 $D_i e=g$，以上各估计给
$$
 \|g\|_\infty+\|g\|_1\le C\delta^{3/2}(1+\log B).
 \tag{10}
$$
在物理 $L^1(dy)$ 下，(9) 产生的积分至多为
$CB(\delta^4\delta^{-3/2}+\delta^3(1+\log B)\delta^{-1/2})$，近端区长 $O(1)$，外侧卷入贡献至多 $C\delta^2(1+\log^3 B)$。这些均在 (10) 内。

此处须避开以 $K$ 作正核比较。由 Plancherel 与 Cauchy 不等式，
$$
 \|K*e\|_\infty^2\le C
 \int_{\mathbb R}\frac{|\widehat K(k)|^2}{\widehat D(k)+(1+B)^{-1}}\,dk
 \left(\langle e,De\rangle+(1+B)^{-1}\|e\|_2^2\right)
 \le C(1+\log B)\langle e,De\rangle.
$$
频率零附近 $\widehat D(k)\asymp |k|$，高频 $\widehat K$ 指数衰减，末步另用 §P.2.1 的谱界。再以
$\langle e,De\rangle\le\|e\|_\infty\|g\|_1,\ e=g+Ke$
得 $\|e\|_\infty\le2\|g\|_\infty+C(1+\log B)\|g\|_1$。这就证明 (8)。在开区间用连续代表。由
$u_a=\Re(G_0+\delta G_1)+\sqrt{2\delta}\sum_\nu\sigma_\nu U(X_\nu)$
可知 $u_a$ 有内侧连续极限，故 (8) 也适用于内侧极限。特别 $w(1-)=\pi\delta\rho(B)$，$h(1-)=\eta_\infty(B)-\eta(B)$。

### P.2.4 密度及端点推论

合成近似对两行均为 $O(1)$，在 $d\ge\delta$ 可直接使用 (4) 及 $\delta(1+\log B)/\sqrt d$，在 $d<\delta$ 使用上述消去。于是全线 $\rho\le C(1+B)$，$|\eta|\le C$，外段用卷积式即可。固定 $x$ 时 $\rho(x)/B\to1/(4\pi)$。在右端 $x=1-\delta X$ 对 $X$ 遍历任意固定有界正区间（含 $0+$），有
$$
 w(x)=\sqrt{2\delta}\,U(X)+O(\delta^{3/2}(1+\log^2 B)),\qquad
 \pi/2-h(x)=\sqrt{2\delta}\,U(X)+O(\delta^{3/2}(1+\log^2 B)).
$$
这是右端局部展开加对侧 $D_0$ 的尾界。于是
$$
 \rho(B)=\sqrt{B/(8\pi)}(1+O(B^{-1}(1+\log^2 B))),\qquad
 \eta(B)=\sqrt{2\pi/B}(1+O(B^{-1}(1+\log^2 B))).
 \tag{11}
$$
由 $U(0+)>0$ 及连续性，端内一小段固定物理长度有 $\rho\ge c\sqrt B$。正核式中的 $P_2\rho_i$ 给两端内外距离至多 1 的同阶下界。小 $B$ 可用 $\rho\ge1/(2\pi)$ 统一成 $c\sqrt{1+B}$。

对密度积分，除 $\int_{-1}^1r=\pi/2,\ \int_{-1}^1r^{-1}=\pi$ 外还有
$\int_{-1}^1xL/r=2\pi$，由 $r'=-x/r,\ L'=2/r^2$ 分部积分。两补偿项总积分 $O(\delta^{3/2})$。由 (8) 得到更精确的
$$
 2N(B)=B^2/4-2BC_0-2\alpha B/\pi+O(\sqrt B(1+\log^2 B)).
 \tag{12}
$$

### P.2.5 恢复 $b$ 和质量

在 (1) 中先取 $\eta_\infty$。对 $y>0$ 有 $a(y)=(D\operatorname{sgn})(y)$。在对称区间上把 $D$ 从符号函数转移到 $\eta_\infty$ 时，仅有内外相交项。令 $r_\infty=\eta_\infty-(\pi/2)\operatorname{sgn}$，则常数倍符号函数在交叉差中完全抵消。外部的 $r_\infty$ 指数小，内部与外部符号相乘的项在 $0<y\le B/2,\ z\ge B$ 用 $|K(z-y)-K(z+y)|\le Cy z^{-3}$，在 $B/2<y<B$ 用指数衰减。于是
$$
 \int_0^B a(y)\eta_\infty(y)dy=
 \int_0^B(-p'(y))\,dy+O(B^{-2})=4\log B-\log4+O(B^{-2}).
$$

再减去 $h(y/B)$ 的积分。令 $A(y)=a(y)-8/(\pi y)$，则
$A(y)=O(1/y)$ 于小 $y$，$O(y^{-3})$ 于大 $y$。有
$$
 \int_0^\infty yA(y)\,dy=-(9+4-1)/2=-6 .
$$
对单个宽度 $a>0$，将 $(2/\pi)\int_0^\infty [y\arctan(a/y)-a]dy$ 对 $a$ 求导先得 $-a$，再由零值积分。又
$\int_0^1 (\arcsin x)/x\,dx=(\pi/2)\log 2$，由 $x=\sin\theta$ 分部积分。用 $|\arcsin x-x|\le Cx^3$ 在 $[0,1]$ 上成立，及 $\int_B^\infty |yA(y)|=O(B^{-1})$，可得
$$
 \int_0^B a(y)\arcsin(y/B)dy=4\log2-6/B+O(B^{-2}).
$$
下一项中使用
$$
 \int_0^1 \frac{L(x)}{xr(x)}dx=\pi^2/2 .
$$
把 $L$ 的变元换成 $s x$ 后对 $s$ 求导，导数积分为
$2\int_0^{\pi/2}(1-s^2\sin^2\theta)^{-1}d\theta=\pi/\sqrt{1-s^2}$，再从 0 积至 1 即得。因此
$$
 \int_0^B a(y)\delta\Re F_{1,h}(y/B)dy
 =\frac{8\alpha+16C_0}{B}+O(B^{-2}(1+\log B)).
$$
这里将 $a(y)$ 替为 $8/(\pi y)$ 的误差，在前半区用 $|\Re F_{1,h}|\le C(1+\log B)y/B$ 及 $\int_0^\infty y|A(y)|dy<\infty$，后半区用 $A=O(B^{-3})$ 和端点可积性。右端补偿项在后半区由 $D_0\in L^1$ 及 $a=O(B^{-1})$ 得 $O(B^{-3/2})$，在前半区及左端补偿项用远端衰减得 $O(B^{-2}(1+\log^3 B))$。最后 (8) 的误差积分为 $O(B^{-3/2}(1+\log^3 B))$。

正好 $8\alpha=6$。合并后
$$
 4\log b=4\log(B/2)-16C_0/B+O(B^{-3/2}(1+\log^3 B)),\qquad
 b=B/2-2C_0+O(B^{-1/2}(1+\log^3 B)).
 \tag{13}
$$
结合 (12)，得到
$$
 2N(B)=b^2-3b/\pi+O(\sqrt b(1+\log^3 b)).
$$
特别，所有充分大 $b$ 唯一选出 $B=B_*(b)$，且 $N'(B)\asymp1+B$ 在 $B\ge0$ 成立。

由 $\eta=\eta_\infty-K^\delta*h$（卷积项在 $y/B$ 取值），
$$
 \frac{\eta(B+4Y)}{\sqrt{2\delta}}\longrightarrow V(Y)\quad(Y\ge0)
 \tag{14}
$$
并有独立于 $B,Y$ 的上界。具体令 $A_B(X)=(\pi/2-h(1-\delta X))/\sqrt{2\delta}$。在 $X<0$ 一致指数小，固定 $X>0$ 趋于 $U(X)$。当 $0<X\le1$ 用 §P.2.4 的近端展开。当 $1<X\le1/(2\delta)$ 用 $\pi/2-\arcsin(1-\delta X)=O(\sqrt{\delta X})$。在 $A_B$ 中，$F_{1,h}$ 的右端主项贡献 $O((1+\log X)/\sqrt X)$，扣去此项后的 $F_{1,h}$ 贡献至多 $C\delta\sqrt X(1+\log B)$。两端的 $D_0$ 自变量均大于一，故由 (4) 贡献有界，(8) 的误差贡献 $O(\delta(1+\log^2 B))$。更大的 $X$ 用 $h=O(1)$。故 $X>0$ 时 $|A_B(X)|\le C\sqrt{1+X}$。由 $\int K^1=1$，(14) 左边等于 $\int K^1(X+Y)A_B(X)dX$ 加上一致指数小项。负 $X$ 用核的绝对质量，正 $X$ 用 $C\sqrt{1+X}/(1+X^2)$ 支配。于是由 (5) 得 (14)。

在 (2) 内换序，$S(y)=e^{-\pi y}(1+O(e^{-2\pi B}))$ 于 $y>B$ 一致成立，$\eta>0$。代 $z=B+4Y$，由 (14) 的支配与 Laplace 公式得
$$
 \begin{split}
 m_*&=2\int_B^\infty S(y)\int_B^y\eta(z)\,dz\,dy\\
 &\sim \frac8\pi e^{-\pi B}\sqrt{8/B}
           \int_0^\infty e^{-4\pi Y}V(Y)\,dY
 =\frac8\pi e^{-\pi B}\sqrt{8/B}\,\frac{\sqrt\pi C(4\pi)}{8\pi}.
 \end{split}
$$
这里 $C_4(2\pi)=\sqrt{2\pi}/e$，$C_4(\pi)=\sqrt{2/e}$，故 $C(4\pi)=\pi\sqrt2 e^{-3/2}$。因 (6)、(13)，
$e^{-\pi B}\sim2(4\pi B e)^{3/2}e^{-2\pi b}$。最后
$$
 \boxed{m_*\sim\frac{4e^{-3/2}}{\sqrt{\pi B}}e^{-\pi B}
 \sim128\pi b e^{-2\pi b}.}
$$

### P.2.6　积分量的导数

记 $\mathcal P(b)=\pi^{-1}\int_{-B_*(b)}^{B_*(b)}\epsilon(x)\,dx$。移动端点上 $\epsilon=0$，由 §P.2.1 的端点导数和 $b'(B)>0$ 得 $\partial_b\epsilon=4\pi\rho/b$。故
$$
 \mathcal P'(b)=4N(B_*(b))/b=2b+O(1),\qquad \mathcal P(b)=b^2+O(b).
$$
这里微分的是积分方程的解。用于配对谱的根密度界还包括 §P.2.1 的压缩逆下界、§P.2.4 的端点内外单位邻域下界与固定 $x$ 时 $\rho_B(x)/B\to1/(4\pi)$、以及 $\|\epsilon'\|_\infty=\|\eta\|_\infty\le C$。参数 $B=0$ 处按空区间延拓有 $\rho_0=1/\pi$、$N(0)=0$、$N'(0+)=2/\pi$。
