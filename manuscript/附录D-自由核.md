# 附录 D　全历史自由核、矩形首步与正完成

[返回正文](论文.md)　·　[A　规范槽与收缩](附录A-规范槽与收缩.md)　·　[E　球面热条](附录E-球面热条.md)　·　[K　局部积分与预测](附录K-局部积分与预测.md)

本附录给出两种初值共用的标量自由变换。其出发点是 [OpenAI, *Exact mass asymptotics for the two-dimensional O(4) lattice model*, 2026-10-05, Lemma 7.2](https://github.com/openai/math/blob/main/preprints/Exact-mass-asymptotics-for-the-two-dimensional-O4-lattice-model-October-5-2026/exact-mass-o4.pdf)。以下直接推导本文所用的端点行、矩阵与估计，不依赖该文的非线性变换。结论包括预测的细差分界 (D4)、能量行的四个全核恒等式 (D12)、截断与参数重置界 (D13)–(D17)、无孔主预解式差界 (D18)。 下文矩阵计算中的 $B,T,P,C$ 分别按局部定义表示边矩阵、边算子、预测和条件逆，区别于正文的球面刚度、实单位比、周期及估计常数。§3 的矩阵范数上界 $\beta$ 也与逆温区分。

记 $L$ 为块边，$j$ 表示距终层还有的步数，$h=N-j$ 为已经过的步数。$J=H_j=H+j(\log L)/(2\pi)$，$M_j=\lceil\log^2 J\rceil$，$t=(\log J)^{P_0}/\sqrt J$。撇号用于一步输出，故 $J'=H_{j-1}$，$t'$ 同理。动能系数为
$$
 a=(\mathfrak b/\ell_q,\mathfrak b\ell_q,\mathfrak b\chi/\ell_w,\mathfrak b\chi\ell_w)
$$
且 $a/J$ 在固定正紧集。各球面分量用形状 $\ell_q$，实分量用 $\ell_w$。平坦参考和热条初值分别记为 $F,B$。比较时以 $\lambda$ 表示两端动能差，沿各分量对数线段插值。

**量词。** 取含全部准入形状及其倒数且略放宽的正紧区间 $I=[u^{-1},u]$。对所有足够大的二幂 $L$、两裸初值、任意 $h=N-j\ge0$、$\ell\in I$ 及下述比较路径，常数 $C,c$ 仅依赖 $I$、固定采样函数和预定有限个导数阶。常数 $C_L,c_L$ 可依赖最后选定的 $L$。每色独立使用其形状，$B$ 专指边矩阵，刚度记 $\mathfrak b$，$T$ 为边算子，实单位比记 $\tau=\sqrt{J'/J}$。以下 $\|\cdot\|$ 用欧氏算子范数，星号指实动量、实形状上的伴随作解析延拓。写
$$
 \mathcal D_\eta=\{p:\ |\Re p_i|\le\pi+\eta,\quad |\Im p_i|\le\eta\}.
$$
“缩带”包括形状 $I$ 的复邻域。各次只缩固定正量，合计固定次数。具体若在 $\mathcal D_\eta$ 及 $\operatorname{dist}(\ell,I)\le\eta$ 上界为 $D$，在实环面上最小奇异值 $\ge m>0$，则可改取 $\eta'\le\min(\eta/4,m\eta/(24D))$，由每个变量的 Cauchy 导数界 $2D/\eta$ 及逆扰动，逆的范数至多 $2/m$。用于矩阵谱时同样对固定围道上的预解式作扰动。所用零点除法见 §3。

## 1　裸初值及全历史的一次展开

用正向整点坐标
$$
 d_i=e^{ik_i}-1,\quad D_i=d_i^*d_i,\quad
 d=(d_1,d_2)^t,\quad c=(-d_2,d_1),\quad E_\ell=\operatorname{diag}(\ell^{-1},\ell).
$$
时间若以反向为正，只须同步重定向边空间及其输入、输出，实轴为带符号的格移。两种初值为
$$
 K_0^F=d^*E_\ell d,\qquad
 K_0^B=\ell^{-1}D_1+D_2 v^*\mathcal B_\ell(D_2)v,\qquad v=(1,e^{ik_1})^t,
$$
$$
 \mathcal B_\ell(z)=\ell\sum_{m\ge1}
 \frac{J_m^*J_m}{1+\ell^2 z/(\pi m)^2},\qquad
 J_m=\sqrt2\int_0^1\sin(\pi ms)(1-s,s)\,ds .
$$
这是热条全平坦直链的标量输入。为辨认该式，若两端的竖差列为 $w$，零端正弦系数为 $y_m$，则第 $m$ 模的竖向能与零端水平能之和为
$\ell |J_m w+\sqrt z\,y_m|^2+(\pi m)^2|y_m|^2/\ell$，略去共同半因子。消去 $y_m$ 恰得上式第 $m$ 项，直链 Fourier 上 $w=v d_2$ 乘点模。真实切断、行列式及更高阶余项由[附录 E](附录E-球面热条.md)另计。

正弦 Parseval 给 $\sum J_m^*J_m=\left(\begin{smallmatrix}1/3&1/6\\1/6&1/3\end{smallmatrix}\right)$。故实 $0\le z\le4$ 时
$$
 m_{\rm strip} I_2\le \mathcal B_\ell(z)\le (u/2) I_2,\qquad
 m_{\rm strip}=\frac{u^{-1}}{6(1+4u^2/\pi^2)} .
$$
固定小复邻域内所有分母模长至少 $1/2$，由可和优函数得共同解析界。两对角项相等，交叉项乘 $2\cos k_1$，且 $v(0)^*\mathcal B_\ell(0)v(0)=\ell$。因此两核逐轴偶，实轴 $\kappa_0 |d|^2\le K_0\le u |d|^2$，$\kappa_0=\min(u^{-1},2m_{\rm strip})$，原点同为 $k^tE_\ell k+O(|k|^4)$，四次界在固定复邻域一致。

在 $\{0,\ldots,L-1\}^2$ 以中心 $\bar x=((L-1)/2,(L-1)/2)$ 作逐轴乘积采样，光滑非负偶母函数支撑在 $[-.14,.14]$，在 $[-.1,.1]$ 正，变量为 $(x_i-\bar x_i)/L$，归一得 $b_x$。置 $b(k)=\sum_x b_x e^{ikx}$，$Qu(Y)=\sum b_x u(LY+x)$。以母函数在内区的最小值给归一分母下界，可固定 $L_0,A\ge1$ 使所有 $L\ge L_0$ 满足 $\max b_x\le A/L^2$、$L^2\sum b_x^2\le A$。零延拓后逐轴 $a$ 次差分总变差 $\le C_a L^{-a}$，由母函数的 $a$ 阶导数积分式和支撑大小得到。以下先限
$$
 L\ge L_0,\qquad L\ge A,\qquad L^2\ge 2A,\qquad L\ge4 .
$$

按 $(K^+)^{-1}=1+QK^{-1}Q^*$ 在非零实动量递推。记 $m=L^h,\ \xi_\nu=p+2\pi\nu,\ W_r(\xi)=\prod_{j=1}^r b(\xi/L^j)$。各块不交，故 $QQ^*=(\sum b_x^2)I$。连续 $r$ 次采样等于在 $L^r$ 块上用独立各位的概率积权 $\beta_z$，乘子为 $W_r$。折叠 Fourier 变换给
$$
 K_h^{-1}=\sum_{r=0}^{h-1}(\sum b_x^2)^r+
 \sum_{\nu\bmod m}\frac{W_h(\xi_\nu)W_h^*(\xi_\nu)}
 {m^2 K_0(\xi_\nu/m)} .
$$
折叠因子 $m^{-2}$ 来自每轴 $m$ 个余类的正交性。对复 $p$，同一正交性给
$$
 \sum_{\nu\bmod L^r}|W_r(\xi_\nu)|^2
 =L^{2r}\sum_z\beta_z^2 e^{-2\Im p\cdot z/L^r}
 \le e^{4\eta}A^r. \tag{D1}
$$
星因子反号同界，星乘积用 Cauchy–Schwarz。其余 $j>r$ 因子之积至多 $\exp(2\eta\sum_{j>r}L^{1-j})$。

用居中代表，$\langle\nu\rangle=1+|\nu|_\infty$。非主项 $\nu\ne0$ 在 $\mathcal D_\eta$ 上满足
$$
 |m^2 K_0(\xi_\nu/m)|\ge c_1\langle\nu\rangle^2 .
$$
实部距周期零点在 $[c\langle\nu\rangle/m,C\langle\nu\rangle/m]$，由最大分量的 $2\pi|\nu_i|-\pi-\eta$ 与另一端的周期距离下界得出，含偶数平局。原点的消零和公共导数界给动量导数 $O(\langle\nu\rangle/m)$，形状导数 $O(\langle\nu\rangle^2/m^2)$，故复扰动乘 $m^2$ 后只损 $C\eta\langle\nu\rangle^2$。按 $L^{r-1}/2\le|\nu|_\infty<L^r/2$ 分壳，末壳含等号，壳内模 $L^r$ 重数至多四。(D1) 界住每壳的分子和。非主项总价至多 $C\sum_{r=1}^h A^r L^{-2(r-1)}\le 2CA$，噪声和至多二。

令 $D_m=m^2K_0(p/m)$，$R_h$ 为噪声与非主项。剔除主极点得
$$
 K_h=\frac{D_m}{W_h(p)W_h^*(p)+D_m R_h}. \tag{D2}
$$
主频居中后在实方块每轴每因子 $\ge\cos(.14(\pi+\eta)L^{1-j})$，取 $\eta<1/4$，以 $-\log\cos a\le a^2$ 估算得乘积有统一正下界。实分母因此一致正，复上界来自 $|D_m|\le C|p|^2$ 和上段。按开头办法缩带一次，得公共解析界。跨相邻基本方块时实开集上的原折叠和只重排余类，所以解析地粘合。实轴 $D_m\asymp|d(p)|^2$，故 $K_h\asymp|d(p)|^2$。反射重排余类，主项 $W_h W_h^*(0)=1$，二次部不变。共同解析界和偶性给一致四次余项。$h=0$ 时空积及空和分别取一及零。

同形状起点差满足 $|\Delta D_m|\le C m^{-2}|p|^4$，且非主频处
$$
 |\Delta (m^2 K_0(\xi_\nu/m))^{-1}|
 \le \frac{C m^{-2}\langle\nu\rangle^4}{c_1^2\langle\nu\rangle^4}.
$$
这里远离原点的四次估计由紧带上界放大常数即可。用 (D1) 的 $r=h$，$|\Delta R_h|\le C m^{-2} A^h$。(D2) 作差通分，分子为 $W_h W_h^*\Delta D_m-D_m^B D_m^F\Delta R_h$。从而
$$
 |\partial_\ell^k\Delta K_h(p)|\le C_k \rho_h |p|^4,\qquad
 \rho_h=(A/L^2)^h\le L^{-h}. \tag{D3}
$$
导数用复形状 Cauchy 界。若任一初值已是同形状任意深度的核，先用上段给出的公共解析带、实椭圆和四次余项，再一次展开即可，缩带次数仍与深度无关。

## 2　一次算子的共同解析带

$h\ge1$ 时用 $K=(1-s)K_h^F(\ell)+sK_h^B(\ell)$，$0\le s\le1$。先在同一形状作 $K^+=\mathcal R_Q K$，全步骤完成后才重置。该凸组合与其一次粗化均属上节统一椭圆解析类，后者由 (D2) 的一步版本得出。$h=0$ 各端直接作一步，行空间在 §5 补零。以下“带差因子”指固定形状的 $\partial_s$ 带 $\rho_h$，沿动能对数直线的总导数带
$$
 E=L^{-h}+|\lambda|/J .
$$
这是因为 $\ell=(a_2/a_1)^{1/2}$ 或 $(a_4/a_3)^{1/2}$，$a/J$ 在稍宽正紧带，$|\dot\ell|+|\dot\chi|+|\dot{\mathfrak b}|/\mathfrak b\le C|\lambda|/J$。故 $|\dot K(k)|\le CE|k|^2$，固定形状时由 (D3) 有四次零。若只比较同一形状下任意两个正深度族，同样用其凸组合。零深度 $E\ge1$，有界的两端差足够。此处 $J=H_j$，用 $J^{-1}\le H_j^{-1/2}$ 即得正文 (II) 的放宽形式。

取 $k_\nu=(p+2\pi\nu)/L$，写 $K_\nu=K(k_\nu)$，$b_\nu=b(k_\nu)$，本节 $K_{\nu=0}$ 指主频的值。以细点波 $e^{ik_\nu x}$ 作基，$Q$ 的行是 $(b_\nu)_\nu$，因块内几何和正交，细纤维内积为 $L^2\sum_\nu$，故 $Q^*_\nu=L^{-2}b_\nu^*$。置
$$
 D=L^2K(p/L),\quad R=1+L^{-2}\sum_{\nu\ne0} b_\nu b_\nu^*/K_\nu,\quad
 \mathscr J=b_0 b_0^*+DR .
$$
由上节 $|\mathscr J|\ge j_0>0,\ |K_\nu|\ge c_2\langle\nu\rangle^2/L^2$（非主项）。在固定窄带可取 $C_d\ge1$ 使 $|d_\nu|,|d_\nu^*|\le C_d\langle\nu\rangle/L$。非主项最大编号方向还有 $|d_{\nu,i}|,|d_{\nu,i}^*|\ge c_d\langle\nu\rangle/L$，由上节周期距离界及 $|e^{ia-b}-1|^2=(1-e^{-b})^2+4e^{-b}\sin^2(a/2)$。有限差分分部求和给
$|b_\nu|,|b_\nu^*|\le b_a\langle\nu\rangle^{-a}$，因为乘 $d_{\nu,i}^a$ 后绝对值 $\le e^{C_a\eta}C_a L^{-a}$，主项直接用正权。

条件预测 $P=(K+Q^*Q)^{-1}Q^*$ 及粗核在每个非零实频率直接解得
$$
 K^+=D/\mathscr J,\qquad P_0=b_0^*/\mathscr J,\qquad
 P_\nu=L^{-2}K_\nu^{-1} b_\nu^* K^+\quad(\nu\ne0).
$$
因此 $KP=Q^*K^+$、$I-QP=K^+$ 在整个复带解析成立。条件逆 $C=(K+Q^*Q)^{-1}$ 由 $K^{-1}-K^{-1}Q^*K^+QK^{-1}$ 合并主频后为
$$
 C_{00}=L^2R/\mathscr J,\quad C_{\nu0}=-b_\nu^*b_0/(K_\nu\mathscr J),\quad
 C_{\nu\mu}=\delta_{\nu\mu}/K_\nu-
 \frac{b_\nu^* b_\mu K(p/L)}{K_\nu K_\mu\mathscr J}
 \quad(\nu,\mu\ne0), \tag{D5}
$$
$C_{0\nu}=C_{\nu0}^*$。公式延拓后在零点仍为逆，因相乘恒等式连续。各项上界 $CL^2$。任意预定 $a$ 有
$$
 |P_\nu|\le p_a\langle\nu\rangle^{-a},\qquad
 p_a=b_a\max\{j_0^{-1},\ \sup|K^+|/c_2\}.
$$
非主项 $|\dot K_\nu/K_\nu|\le CE$，主项 $|\dot D|\le CE|p|^2$。逐项微分给 $R,\mathscr J,K^+,P,C$ 同阶带差因子界。固定形状下 $\partial_s K^+$ 的四次零由 (D2) 通分同理得出。任意预定有限阶形状导数在较窄带成立。

$x=L[x]+r,\ 0\le r_i<L$。固定 $r$ 后 $P$ 的块乘子是 $\sum_\nu e^{ik_\nu r}P_\nu$。粗动量跨面时只置换余类，该式周期解析。任意 $b$ 次细差分在单波上给 $b$ 个 $d_{\nu,i}$ 或其反向因子，穿出块也用原来的 $r$ 和原波，故总乘子模长
$\le e^{2\eta}p_a C_d^b\sum_{\nu\in\mathbb Z^2}\langle\nu\rangle^{b-a} L^{-b}$，可取 $a>b+2$。若可用移动宽度 $\zeta>0$，沿各轴按系数符号移动 $\zeta$，反演得
$$
 \sup_x\sum_Y e^{(\zeta/2)|[x]-Y|_1}|\nabla_f^bP(x,Y)|
 \le C_b L^{-b}. \tag{D4}
$$
$C_b$ 可取上式乘子常数再乘 $\sum_{z\in\mathbb Z^2}e^{-\zeta|z|_1/2}$。非主项在 $p=0$ 具有二次零，主项 $P_0=1-i\bar x\cdot p/L+O(|p|^2)$。故 $P1=1,\ \sum_Y P(x,Y)Y=(x-\bar x)/L$，而 $\nabla_f P$ 作用于粗 Lipschitz 数据时先减块值，得 $C\operatorname{Lip}/L$。对 (D5)，两余类反演的块乘子为
$L^{-2}\sum_{\nu,\mu} e^{ik_\nu r}C_{\nu\mu}e^{-ik_\mu r'}$，亦周期解析，模长 $\le CL^4$。再数 $L^2$ 个输入余类得
$\sup_x\sum_y e^{c|x-y|_1/L}|C(x,y)|\le CL^6$，反向同界。这里无需优化幂次，指数 $c>0$ 固定。以上均带差因子。带孔逆另估，不用于固定此指数。

## 3　先选边矩阵，再作两次旋度除法

### 3.1　固定 $b_*$ 的充分值

零深度取 $B=E_\ell$ 或 $\operatorname{diag}(\ell^{-1},v^*\mathcal B_\ell(D_2)v)$。正深度及每个粗端，先取
$$
 B_d=\frac12\operatorname{diag}\left(
 \frac{K(k_1,0)+K(k)-K(0,k_2)}{D_1},
 \frac{K(0,k_2)+K(k)-K(k_1,0)}{D_2}
 \right).
$$
粗端将 $K$ 换成 $K^+$。分子按相应轴有二次零。为固定除法常数，若 $z=p_i$ 在上述带内，$0<r<\eta/2$，记
$$
 b_{\rm div}=\inf_{\substack{|\Re z|\le\pi+\eta,\ |\Im z|\le\eta\\0\le t\le1}}
 \left|\frac{e^{itz}-1}{tz}\right|>0,\qquad
 D_{\rm div}=(r b_{\rm div})^{-1}.
$$
取 $\eta<1/4$，连续填入可去点，负号同界。若分子在 $z=0$ 恒为零，除以 $e^{\pm iz}-1$ 的上界乘 $D_{\rm div}$ 即可。圆盘外直接用下界，圆内用解析延拓及最大模原理，其他变量固定。除以 $e^{\pm iz/L}-1$ 则乘 $L D_{\rm div}$。二次零可作两次。此常数按实施除法时可用的公共带固定，后续进一步缩带只须把 $r$ 按新带重取。由此 $\|B_d\|\le D_B$ 且 $B_d(0)=E_\ell$，$d^*B_dd=K$。

令 $0<\kappa\le \kappa_0$ 为 §1–2 全部实核相对于 $|d|^2$ 的公共下界，减小到 $\kappa\le u^{-1}$。用上述解析界给 $B_d$ 实梯度上界 $D_1^B$，取
$$
 r_0=\min(1,\kappa/(2+2D_1^B)),\quad
 \delta=4r_0^2/\pi^2,\qquad
 b_*=\frac{D_B+2D_B^2/\kappa+\kappa/2}{\delta}.
$$
此 $b_*$ 是保证一致正定的一个固定值，与支撑权的同名字母无关。正深度取 $B=B_d+b_* c^*c$。实 $|k|\le r_0$ 时已有 $B_d\ge\kappa I_2/2$，外部 $|d|^2\ge\delta$。在正交基 $d/|d|,c^*/|d|$ 中，对向量 $(x,y)$ 有
$$
 \langle B(x,y),(x,y)\rangle
 \ge \kappa |x|^2-2D_B|x||y|+(b_*\delta-D_B)|y|^2
 \ge(\kappa/2)(|x|^2+|y|^2).
$$
因此两深度及粗端
$$
 m_B I_2\le B,B'\le M_B I_2,\qquad
 B(0)=B'(0)=E_\ell,\qquad d^*Bd=K,\quad d'^*B'd'=K^+,
 \tag{D6}
$$
其中 $m_B=\kappa/2,\ M_B=\max(u,D_B+8b_*)$，撇号指粗格。缩带后固定 $\beta,\iota$ 界住 $B,B'$ 及其逆的范数，如 $\beta=2M_B,\ \iota=2/m_B$。差因子通过轴除法与逆差公式保留。上述 $b_*$ 只是充分选择。任何独立于 $L$、使 $B$ 在全带实频率上一致正定的固定 $b_*$ 均可，须用相应的上下界重定 $m_B,M_B$、解析带及后续常数。显式选择可能使 §4 的 $L$ 门槛很高。无论哪种选择，都同时要求 $L\ge A$，以保证 (D3)。

### 3.2　细旋度

现在预定目标差分阶 $b$（预测取到二阶即可），取整数 $a>b+6$，先向 §2 要 $a+2$ 阶频率衰减。置 $d'=d(p),c'=c(p)$，
$$
 G_{\nu,i}=\sum_{j=0}^{L-1}e^{ij k_{\nu,i}},\quad
 T_{0,\nu}=L^{-2}b_\nu^*\operatorname{diag}(G_{\nu,1}^*,G_{\nu,2}^*),\quad
 R_\nu=B_\nu d_\nu P_\nu-T_{0,\nu}B'd'.
$$
几何级数给 $G_{\nu,i}d_{\nu,i}=d'_i$，故 $d_\nu^*T_{0,\nu}=L^{-2}b_\nu^*d'^*$，$T_0^*d=d'Q$。由 $K_\nu P_\nu=L^{-2}b_\nu^*K^+$ 得 $d_\nu^*R_\nu=0$。取 $D_c$ 同时界住粗格 $d',c'$ 及其星号。由 $|G_{\nu,i}|\le Le^\eta$ 可取 $t_0=e^\eta b_{a+2},\ R_*^{\,d}=\beta(C_d p_{a+2}+D_c t_0)$，于是
$$
 |T_{0,\nu}|\le t_0 L^{-1}\langle\nu\rangle^{-a-2},\qquad
 |R_\nu|\le R_*^{\,d}L^{-1}\langle\nu\rangle^{-a-1},\qquad
 R_\nu(0)=0,\quad R_0(p)=O(|p|^2/L).
 \tag{D7}
$$
非主项用 $P_\nu(0)=0$。主项两边首微分都是 $E_\ell ip/L$，因 $T_{0,0}(0)=I_2/L$ 及 (D6)，余项用 Cauchy 即得。**此处粗格必须保持细端形状**，否则留下 $(E_\ell-E_{\ell^+})ip/L$，正交关系也不能保证。

写 $R_\nu=c_\nu^*\gamma_\nu$。非主项除以最大编号方向的 $d_{\nu,i}^*$，必要时取负号。主频 $d_0^*R_0=0$ 强制 $R_{0,2}(0,p_2)=0$，先对 $p_2\ne0$ 成立，再延拓至零。故 $\gamma_0=R_{0,2}/d_{0,1}^*$，另一分量由正交关系延拓。主频除法的 $L$ 正好由 (D7) 抵消，二次零还保证 $\gamma_0(0)=0$。得
$$
 |\gamma_\nu|\le \Gamma_* \langle\nu\rangle^{-a-1},\qquad
 \Gamma_*=R_*^{\,d}\max(c_d^{-1},D_{\rm div}),\qquad
 \gamma_\nu(0)=0 \text{ 对全部 }\nu. \tag{D8}
$$
$R_\nu$ 在粗面交叠处按余类重排，商在 $c_\nu^*\ne0$ 时唯一，故拼成 $k$ 的周期解析函数 $\gamma$，虚宽 $\eta/L$。这里与下节按当前可用的公共 $\eta$ 取常数。

### 3.3　粗旋度与群平均

只在单个粗方块逐坐标除法未必能跨面。取固定偶数 $j>a+3$，用细格周期插值
$$
 \pi_n(k_1)=
 \left(\frac{\sin(L(k_1-2\pi n/L)/2)}
 {L\sin((k_1-2\pi n/L)/2)}\right)^j,\qquad
 \Gamma(k)=\sum_{n\bmod L}\pi_n(k_1)\gamma(2\pi n/L,k_2).
$$
$\pi_n$ 在节点取 Kronecker 值，几何级数乘中心相位给整延拓，偶次幂保证周期。设 $d_n=\operatorname{dist}_{\rm cyc}(\nu_1,n)$。若 $d_n\ge1$，在 $k=k_\nu$ 时，分母绝对值由 §2 的一维非主项界 $\ge c(1+d_n)$，分子 $\le e^{\eta/2}$。若 $d_n=0$，中心几何级数直接给商模 $\le e^\eta$。于是 $|\pi_n|\le C_j(1+d_n)^{-j}$。插值点对应粗变量 $(0,p_2)$，故 (D8) 可用。居中代表满足
$\langle\nu\rangle\le\langle(n,\nu_2)\rangle(1+d_n)$，每距离至多两项，得
$$
 |\Gamma(k_\nu)|\le I_j\Gamma_*\langle\nu\rangle^{-a-1},
 \qquad I_j=2 C_j\sum_{d\ge0}(1+d)^{-j+a+1}.
$$
$\gamma-\Gamma$ 在 $p_1=0$ 消失，$\Gamma$ 在 $p_2=0$ 消失，后者使用每个 $\gamma_{(n,\nu_2)}(0)=0$。以 $d_i'=e^{iLk_i}-1$ 作粗变量除法，定义
$$
 H_\nu=\left((\gamma-\Gamma)/d'_1,\ \Gamma/d'_2\right)(k_\nu),\qquad
 T_\nu^{\rm raw}=T_{0,\nu}+c_\nu^*H_\nu (B')^{-1}.
$$
有 $H_\nu d'=\gamma_\nu$，$\|H_\nu\|\le D_{\rm div}(1+2I_j)\Gamma_*\langle\nu\rangle^{-a-1}$，且两个商均为细环面周期函数。故 $d_\nu^* T_\nu^{\rm raw}=L^{-2}b_\nu^*d'^*$ 及 $T_\nu^{\rm raw} B'd'=B_\nu d_\nu P_\nu$ 精确成立。实核性由 $k\mapsto-k$ 配共轭和 $n\mapsto-n$ 保持。

在求任何二次量之前，将 $T^{\rm raw}$ 按方格二面体群共轭平均。具体对带数据的输入 $D$ 取 $|G|^{-1}\sum_{g\in G}g^{-1}\cdot T^{\rm raw}(g\cdot D)$。细点绕块心变换 $x\mapsto gx+\bar x-g\bar x$，粗点 $Y\mapsto gY$，有向边转成反向时带负号及一格位移。数据同时变换形状张量、热条方向、两端次序及采样，不能将转置条误认作原方向热条。$\ell\leftrightarrow1/\ell$ 的轴交换在扩大的带上。$Q$ 与该作用相容，由 $d$ 的协变及 $c^*c=|d|^2 I-dd^*$（实轴）可见 $B,B'$ 协变，轴平均在轴交换下不变，裸端用同一几何变换。由此每个变回原坐标的算子满足同两式。编号只发生居中符号置换，额外相位来自细平移 $\ell^1$ 长 $\le2L+2$、粗平移 $\le2$，在当前带上至多 $e^{6\eta}$。平均的 $T$ 因而满足
$$
 \boxed{\ T^*d=d'Q,\qquad TB'd'=BdP,\qquad
 \|T_\nu\|\le T_a L^{-1}\langle\nu\rangle^{-a}\ }, \tag{D9}
$$
$$
 T_a=e^{6\eta}\{t_0+C_d\iota D_{\rm div}(1+2I_j)\Gamma_*\}.
$$
等式中的伴随含细端权 $L^2$。若只需轴反射则同样成立。所有消零条件对整个 $s$ 和形状邻域恒成立，故求导后对相同消零分子作相同除法即可。$T_0$ 和插值因子与形状、$s$ 无关，(D7)–(D9) 的一次差各有同阶带差因子界。

## 4　正完成的两个常数与选参

在未修正矩阵上用已经平均的 $T$ 定义
$$
 U=(B')^{-1}-T^* B^{-1}T-d'd'^*,\qquad Y=B'UB'.
$$
由 (D9) 及 $I-QP=K^+$，
$UB'd'=d'-T^*dP-d'K^+=0$，故 $Yd'=0,\ d'^*Y=0$。对任一解析行 $r$，$rd'=0$ 蕴含 $r_2(0,p_2)=0$，从而 $r=(r_2/d'_1)c'$，包括双零点。先对 $Y$ 的行作此除法写成 $Y=v c'$，由 $d'^*Y=0$ 得 $d'^*v=0$，再对列作星号版本的同一除法。得 $Y=c'^* f c'$，$f$ 周期解析、实轴为实。取 $S_\alpha=\sum_{\nu\in\mathbb Z^2}\langle\nu\rangle^{-\alpha}$。用
$\|T^* B^{-1}T\|\le L^2\iota\sum_\nu \|T_\nu^*\|\|T_\nu\|$，可取
$$
 |f|\le F:=D_{\rm div}^2\beta^2
 \big(\iota+\iota T_a^2S_{2a}+D_c^2\big).
$$
这里也可直接写 $f=Y_{22}/(d'^*_1d'_1)$，两次可除由刚才的行列推导保证。星乘子在对称复带有相同上界。

对 $q_\nu=c_\nu B_\nu^{-1}T_\nu B'$，(D9) 给 $q_\nu d'=c_\nu d_\nu P_\nu=0$。同一粗变量行除法给 $q_\nu=g_\nu c'$。**先乘细旋度**，再作粗除法，得到
$$
 |g_\nu|\le D_{\rm div} C_d\iota\beta T_a\, L^{-2}\langle\nu\rangle^{-a+1},
 \quad G_\perp=L^2\sum_\nu g_\nu^*g_\nu,\quad
 |G_\perp|\le G/L^2,\qquad G=(D_{\rm div} C_d\iota\beta T_a)^2 S_{2a-2}.
 \tag{D10}
$$
$G_\perp$ 周期解析，实轴非负。粗除法没有 $L$ 损失，求和使用 $L^2$ 内积，$2a-2>2$ 保证可和。$F,G$ 都是按 §1 的初步范围取的共同常数，含 $b_*$ 的依赖，不含下式的 $\Lambda$。一次微分仍带差因子，$G_\perp$ 的导数仍保留 $L^{-2}$。这些是对**平均后**的直接估计，无需把平均前的二次量当成平均后的值。

取 $\epsilon_h=1_{h\ge1}$，对每个正深度用同一常数修正
$$
 \widetilde B^{-1}=B^{-1}+\epsilon_h\Lambda B^{-1}c^*c B^{-1},
 \qquad
 (\widetilde B')^{-1}=(B')^{-1}+\Lambda(B')^{-1}c'^*c'(B')^{-1}.
$$
$cd=0$ 给 $\widetilde B^{-1}Bd=d$，故 $\widetilde B d=Bd$，粗端同理。(D9) 仍成立。将 $U$ 中两个逆换成新逆，得 $\widetilde U$。左右乘原 $B'$，有
$$
 B'\widetilde U B'=c'^*\{f+\Lambda(1-\epsilon_h G_\perp)\}c'.
$$
从 $(\widetilde B')^{-1}$ 的定义右乘 $\widetilde B'$ 再左乘 $c'$，有
$c'(B')^{-1}\widetilde B'=(1+\Lambda c'(B')^{-1}c'^*)^{-1}c'$。因此
$$
 \widetilde B'\widetilde U\widetilde B'=c'^*B_2c',\qquad
 B_2=\frac{f+\Lambda(1-\epsilon_h G_\perp)}
 {(1+\Lambda c'(B')^{-1}c'^*)^2}. \tag{D11}
$$
可选
$$
 \boxed{\quad \Lambda=2(F+1),\qquad
 L\ \text{为二幂},\quad L\ge\max(L_0,4,A,\sqrt{2A},\sqrt{2G}) .\quad}
$$
这是本附录的充分门槛，其他附录可再增大 $L$。实轴分子至少 $-F+\Lambda/2=1$，首步至少 $-F+\Lambda$。由 (D6) 得实轴统一界
$$
 (1+8\Lambda/m_B)^{-2}\le B_2\le F+\Lambda,\qquad
 m_t I_2\le\widetilde B,\widetilde B'\le M_B I_2,\qquad
 m_t=(1/m_B+8\Lambda/m_B^2)^{-1}.
$$
零频也成立，因 $f,g_\nu$ 已解析延拓，未在原点用 $|c'|^{-1}$。取
$0<c_0<\frac12\min(m_t,m_{\rm strip},u^{-1})$，可按热条需要继续缩小。上述下界仅用选定符号常数，不需先代入某个最终 $L$。对复域再缩带，逆、分母及固定正谱围道的预解式一致有界。用
$(2\pi i)^{-1}\oint \sqrt z\,(z-H)^{-1}\,dz$
作主平方根，形状或比较微分在积分内插入预解式及 $\dot H$，保持统一界及差因子。$c_0$、条带、下游小指数与 $0<d_0<c_0/16$ 均可在最终选 $L$ 前固定。

## 5　矩形首步也精确完成

正历史的平方行取堆叠 $A=(\sqrt{c_0}I_2,(\widetilde B-c_0 I_2)^{1/2})^t$，此处 $t$ 只表分块竖排。$A'$ 一律按正历史。平坦参考初值按方向把同一最近邻差拆成两行，分别乘 $\sqrt{c_0}$ 和 $\sqrt{(E_\ell)_{ii}-c_0}$，即以 $E_\ell$ 代上式中的 $\widetilde B$。只在全核上这两行可等距合并为单行。实际作用中直项实行尾部改写，第二行受启用判断，缺失的最近邻能量在初始强制覆盖中补入。热条初值的全平坦行是 $5\times2$ 矩阵，按块行写作
$$
 A=\begin{pmatrix}
 \sqrt{c_0} &0\\
 0&\sqrt{c_0}\\
 \sqrt{\ell^{-1}-c_0}&0\\
 0_{2\times1}&(\mathcal B_\ell(D_2)-c_0 I_2/2)^{1/2}v
 \end{pmatrix}.
$$
竖向第二行有两个分量，行中心为条中点，两端用同一启用判断。竖向直项在相邻两条各分 $c_0/2$，合成第二个直行。因 $v^*v=2$，竖向 Gram 为 $c_0+v^*(\mathcal B_\ell-c_0 I_2/2)v=v^*\mathcal B_\ell v$。水平亦然。若按条端分开直行，只是将一个 $\sqrt{c_0}$ 等距拆成两个 $\sqrt{c_0/2}$。两初值按行种类、位置和端点记入并集，缺行置零，总行数有固定上界。于是所有情形 $A^*A=\widetilde B,\ A'^*A'=\widetilde B'$。

令 $X=Ad,\ X'=A'd',\ S'=A'(\widetilde B')^{-1}A'^*$。定义
$$
 M=\binom{M_f}{M_o}=\binom{A\widetilde B^{-1}TA'^*}{d'^*A'^*},
 \qquad N=\binom{I-S'}{B_2^{1/2}c'(\widetilde B')^{-1}A'^*}.
$$
$S'^*=S'=S'^2$，故 (D11) 给
$N^*N=I-S'+A'\widetilde U A'^*$。
又
$M^*M=A'(T^*\widetilde B^{-1}T+d'd'^*)A'^*=S'-A'\widetilde U A'^*$。
相乘只约去 $A^*A$，从未求矩形 $A$ 的逆。其余三式由 (D9) 及 $K^+=I-QP$ 得出
$$
 \begin{aligned}
 M^*M+N^*N&=I,\\
 M^*(Xu,V-Qu)&=A'(T^*du+d'(V-Qu))=X'V,\\
 MX'&=(A\widetilde B^{-1}T\widetilde B'd',\,d'^*\widetilde B'd')=(XP,I-QP),\\
 NX'&=(0,B_2^{1/2}c'd')=0 .
 \end{aligned}\tag{D12}
$$
四式均在全核上精确成立，含两初行各自的第一次粗化，且正深度对比较路径逐点成立。粗端形状更新后用该形状重算整段 $h+1$ 历史，能量差另作重置，下一步两端与本步重置后吻合，无须维持同一中间插值轨道。

实坐标始终用物理列 $w_x=\tau w'_{[x]}+v_x$，在第二式取 $u=w,V=\tau w'$，细梯度与观测残差整体同乘 $\sqrt\chi$，等式右侧相同乘法。第三式作用于 $\sqrt\chi\,\tau w'$ 后实列的预测仍为 $\tau Pw'$，因为物理实列的精度与源同乘 $\chi$，条件协方差为 $\chi^{-1}C$。无须改变积分坐标或真标志判断。输出动能向量后两项乘 $\tau^2$，即 $D_\tau=\operatorname{diag}(1,1,\tau^2,\tau^2)$，按输入单位重置后统一转换。

**与行反射的相容性。** 以点、正向边、正向面的函数作三个空间，$d,c$ 分别是端点差和绕正向面四边求和。故反射或转轴作用在点上为重编号，在边上还乘重定向号，在面上还乘行列式号，且都交织 $d,c$。由 §3.3 的平均，$\widetilde B,\widetilde B'$、$\widetilde U$ 满足相应共轭等式。由 (D11) 中标量的唯一性，$B_2$ 按面变换，零动量由连续性给出。主平方根经固定围道保此共轭，故 $M,N$ 的各行也交织相应作用。热条初值的空间反射交换两端，$\mathcal B_\ell$ 及其校正根与交换矩阵对易，时间反射重定向两条竖边。

实际模板中，矩形竖向第二行的两分量同用条中点计几何，分别用对应左右竖边端点作片参考。反向时转至另一端按该边符号搬运。若辅助 $N$ 的面行有参考角点的并列选择，可用四个复制行各乘 $1/2$，路径与参考一起变换，平方和在共片上不变。模板中路径对称化先在同一行片上作，几何重编号连参考、接段和重定向一起变换。截断后的转置用真实转置。非平坦处不要求不同路径的输送结果相同。

## 6　实际行与收缩常数

### 6.1　行列矩、差与截断

令 $\zeta>0$ 小于上述所有可用移动宽度。每个核取权 $e^{c_*d}$，$0<c_*<\zeta/2$，距离 $d$ 按下表所列单位。对跨层核取 $|[x]-Y|_1$，与精确行中心的块距相差有固定上界。

| 核 | 行和上界 | 列和上界 | 距离单位 |
|---|---:|---:|---|
| $A,A',M_o,N$ | $C$ | $C$ | 各自格距 |
| $T,M_f$ | $C/L$ | $CL$ | 粗格距 |
| $P$ | $C$ | $CL^2$ | 粗格距 |
| $C$（条件逆） | $C_L$ | $C_L$ | 粗格距 |

单层核用各自的固定复带。$M_{f,\nu}=A_\nu\widetilde B_\nu^{-1}T_\nu A'^*$ 把 (D9) 的 $T_a$ 至多乘 $\sup\|A\|\sup\|\widetilde B^{-1}\|\sup\|A'^*\|$，均已固定。按 (D4) 的反演，对 $T,M_f$ 的 $b$ 次细差行和多 $L^{-b}$，上界中的固定因子至多再乘
$e^{2\zeta} C_d^b S_{a-b}\sum_z e^{-\zeta |z|_1/2}$。
反向列和多 $L^2$ 个细余类。表中各项对形状导数同阶，比较微分带差因子。固定全核路径指数可取 $4C_*\sigma<c_*$，其中 $C_*$ 为正规四阶图的固定路径重数界。孔洞逆的 $c_L$ 不进入此选择。下降固定比例的指数后允许任意固定多项式矩。

在本层以
$R=\lfloor M_j/(K_{\rm win} L^2)\rfloor$
截能量行，固定 $K_{\rm win}$ 足够大。逆窗取细距 $\lfloor M_j/K_{\rm win}\rfloor$，跨层矩阵按同一合成预算的固定子半径取整，粗格模板换回细距乘 $L$。$H$ 最后取大使整块直径、固定次合成和运输在 $M_j/100$ 内。正历史行先截，再将每个输入方向丢失的行和补在距行心 $O(1)$ 的该方向边，最后将此操作按相同群平均。原全核等变，零频校正后各变回项仍具有全核零频。补入值至多是指数尾，按平移每输入边只受固定次局部补偿，故缩小指数后的行列误差 $\le Ce^{-cR}$。参考初值直接用其局部行。

热条用 $Q_\ell(z)=(\mathcal B_\ell(z)-c_0 I_2/2)^{1/2}$ 的 Chebyshev 截断，在 $z=0$ 加常数矩阵校正到全值，继而作用于两端。由 §1、§4，$Q_\ell(2+w+w^{-1})$ 在公共环域 $\rho^{-1}<|w|<\rho$ 解析，取 $1<\rho_1<\rho$，Laurent 系数 $\le C\rho_1^{-n}$（$n\ge0$），负次由 $w\mapsto w^{-1}$ 对称。故第 $n$ 项代入任意带宽一、自伴且谱在 $[0,4]$ 的竖链算子，范数 $\le2C\rho_1^{-n}$，带宽 $\le n$。每行列至多 $C(n+1)$ 个块，路径折回只减少不同位置数。用 $0<c_*<(\log\rho_1)/2$ 再缩指数即有指数尾，校正亦然，取次数为允许半径减固定端点位移。此证明亦适用于实际切断的自伴链。常坡归一只对平坦完整链使用，切断后的真能量差由[附录 E](附录E-球面热条.md)处理。所得
$$
 \sup_i\sum_e (1+d(i,e))^a|\partial_\ell^k A^{\rm num}_{ie}|
 +\sup_e\sum_i (1+d(i,e))^a|\partial_\ell^k A^{\rm num}_{ie}|
 \le C_{a,k} \tag{D17}
$$
对任意固定 $a,k$ 成立。端点形状、两历史的差按同模板处理。正深度带 (D3) 因子，首步用两端上界。

各截断误差在相应较小指数行列矩中 $\le C_Le^{-c_LM_j}$，含一次差的误差再乘 $E$。有限个乘积据信息路径作望远镜，每个差项含一次截断尾。比较微分落在尾上仍带 $E$，落在其他因子也给 $E$。故 (D12) 的数值残差及残差差同价。截断模板、校正位置、路与启用测试保持共同，即使某一端某行系数为零也登记。平坦局部矩形可先减实常数，将数据从矩形有界延拓后验证全核等式，再估截断差。平坦扭周期按提升折回，符号不增绝对行列和。实列有加性绕数时，在覆盖格为仿射加周期，指数矩允许一次线性增长，输入输出须按同一物理增量拟合。有曲率处仅按绝对值表估计。

例如核心中粗输入 $|\zeta_E|\le Ct$，则 $|(M_f\zeta)_i|\le Ct/L,\ |(M_o\zeta)_Y|\le Ct$，固定细输入 $f$ 在反向总和中的损失为
$$
 t\sum_i |A_{if}|\sum_E |(M_f)_{iE}|\le Ct/L .
$$
取 $R_*^{-1}$（启用指数）小于能量行指数的固定小份即可在 $|r_f|\le t e^{d(i,f)/R_*}$ 下保留同一界。矩形第二行各端距中心 $O(1)$，并未引入 $L$ 因子。这些常数先于最终 $L$ 固定，允许在核心不等式中追加 $C/L\ll d_0$。

### 6.2　锚点及重置

由 (D4)，若 $y$ 从粗局部矩形按逐坐标最近点复制，Lipschitz 常数不增，故 $|\nabla_f P y|\le C t/L$。在 $4t'$ 延拓上要用 $4t'\le8t$，再计物理单位及弦坐标的固定系数，先据此放大常数再选 $L$、观测护栏。本节只估计无孔的全核预测。对 $O=[o]$，位移 $m=|r|_1$，用 $e^{2\sigma|Y-O|_1}$ 的行和，沿最短路望远镜给
$$
 \|P(o+r)-P(o)\|_O\le C(m/L)e^{2\sigma m/L},\qquad
 \|P(o+r)-P(o)-r_i\nabla_iP(o)\|_O
 \le C(m/L)^2e^{2\sigma m/L}.
$$
每步的初差与锚点初差再比较一次即至多 $m^2$ 个二阶差，反向步多一个格移。路径上块距至多 $m/L+2$，无窗口点数。此处仅给两项核矩，使用第二项获取 $L^{-3}$ 时须对以同一细锚为心的完整反射轨道先相消。

设 $a=(\mathfrak b/\ell_q,\mathfrak b\ell_q,\mathfrak b\chi/\ell_w,\mathfrak b\chi\ell_w)$，$\mathcal E_h^{\rm num}(a)$ 表带刚度的每锚点数值半能。每一类平移行按端点或近邻顶点均分，分摊对反射不变且和为一。每锚涉及各行族的份额之和各为一，因为每一相对位移恰对应一个行中心。矩形双端行按条中心的四角分摊即可。所有中心距锚点 $O(1)$，在共同完整数值球上作全好延拓。常场每行值为零，仿射切向或实变化的初差恒定。由 (D6) 及校正 $A^{\rm num}(0)=A(0)$，全行的零频 Gram 为 $E_\ell$，热条竖向两端初差相同。因而
$$
 \operatorname{Hess}_{\rm aff}\mathcal E_h^{\rm num}(a)=a . \tag{D13}
$$
读作两色各两轴的对角系数，混合分量为零。变化方向 $d$ 的参数一阶导数的仿射 Hessian 为 $d$，更高参数导数为零。该式对全核相同。

取至八阶正规方向的球范数，单点方向 $\le t'(1+d(x,o))^8$。零阶弦及实差 $\le4t'$。$r\ge1$ 次方向导数作用于球面端点给 $\le C_r(t')^r(1+d(x,o))^{8r}$，实差仅有首微分。由 (D17)，先求行和再取平方，每个等阶形状导数的平方前行值至多 $Ct'$。能量对 $a$ 一次齐次且 $a/J$ 在正紧带，故
$$
 \|D_a^k\mathcal E_h^{\rm num}\|_{\rm ball}\le C_k J^{1-k} t'^2,\qquad
 \|D_a^k(\mathcal E_h^{B,\rm num}-\mathcal E_h^{F,\rm num})(a)\|_{\rm ball}
 \le C_k\rho_h J^{1-k} t'^2 . \tag{D14}
$$
第二式比较相同参数，首步取 $\rho_0=1$。其余真实启用区只需值界，按上段 $R_*$ 估计，停用行同场同掩码两端都为零，直尾另按 $C_kJ^{1-k}t'r'_e$ 计。若 $\delta_i=\mathcal E^i(a_i+d_i)-\mathcal E^i(a_i)$，沿线段积分一次参数导数，再以 (D14) 的 $k=1,2$ 作差得
$$
 \|\delta_1-\delta_2\|_{\rm ball}
 \le C t'^2\left[|d_1-d_2|+|d_2|\left(\rho_h+
 \frac{|a_1-a_2|+|d_1-d_2|}{J}\right)\right]. \tag{D15}
$$
对于最后正则重置，$|d_i|\le C t'^{-2}R,\ |d_1-d_2|\le C t'^{-2}R_\Delta$，$R=O_L(J^{-2.05})$。近邻方向半平方 $Q_{\rm dir}$ 有相同仿射归一及 $Ct'^2$ 的球界，故 $d_i\cdot Q_{\rm dir}-\delta_i$ 的仿射 Hessian 为零，差界
$$
 (C+o_H(1)) R_\Delta + C R(\rho_h+|a_1-a_2|/J) \tag{D16}
$$
中的首常数与 $L$、窗口、槽帽无关。球支撑价仅再乘固定倍数。

正规阶数不超过四的重置可直接在相同能量上展开。令 $\mathcal E_{[k]}$ 记大圆正则角、实差在对齐点的 $k$ 次齐次项，取 $\delta=\alpha+\kappa/\mathfrak b$，$|\alpha|+|\kappa|\le C_L$。能量只含偶次项，这是球面反射全部切方向、实差独立反演的不变性。于是
$$
 \mathcal E(a+\delta)-\mathcal E(a)=
 D_a\mathcal E_{[2]}[\delta]
 +D_a\mathcal E_{[4]}[\alpha]
 +\tfrac12D_a^2\mathcal E_{[2]}[\alpha,\alpha]
 +O_L(J^{-2}t'^2+J^{-1}t'^4+t'^6).
$$
先按参数用 (D14) 至二阶，再按场次数对前两阶参数导数分别保留四次和二次。各尾项的界由 (D17) 的固定多项式矩及球面指数映射的导数界给出，至八阶方向导数仍有同界，因为每个方向自带 $t'$，低于六阶的场导数应用 Taylor 余项。比较时可在积分余项上微分，另乘 $C_L(\rho_h+|\Delta a|/J+|\Delta\alpha|+|\Delta\kappa|)$。这里 $a$ 属于相同紧带，$\alpha,\kappa$ 是用输入单位表示的增量。后两项虽有零仿射 Hessian，仍作为完整系数保留。

### 6.3　无孔窗替换全核的预解式、预测与行列式

本节只在覆盖格无孔平坦图中对照系数，数值模板的真实支撑始终保留。记
$$
 \mathcal A=X^*X+Q^*Q,\qquad
 \mathcal A_s=X_s^*X_s+Q^*Q,\qquad X_s=A^{\rm num}d .
$$
下标 $s$ 在本节专指截断，与比较路径区分。实列两式同乘 $\chi$，无符号法向与球面单色用同一式。由每块内直边与观测，对任意 $x$ 写
$u_x=Qu([x])+\sum_{z\in[x]}b_{z-L[x]}(u_x-u_z)$，沿长 $\le2L$ 的块内路用 Cauchy–Schwarz 并对 $L^2$ 个点求和，得
$\sum_{x\in Y}|u_x|^2\le2L^2|Qu(Y)|^2+4L^3\sum_{e\subset Y}|d_eu|^2$。
因 $c_0$ 固定正，$\mathcal A,\mathcal A_s$ 及任意主子阵均在 $[c_L,C_L]$，主子阵取外部零延拓。两精度均有某正指数的行列矩，按 §6.1 其差在同一较小指数矩中 $\le C_L e^{-c_L M}$，带一次差时再乘 $E$。以下 $M=M_j$。记
$\|D\|_\alpha$ 为权 $e^{\alpha|x-y|_1}$ 下绝对行和、列和的最大值，合成时以三角不等式得乘法界。

令 $\mathcal R_u=(\mathcal A+uI)^{-1},\ \mathcal R_{s,u}=(\mathcal A_s+uI)^{-1}$，$u\ge0$。对任意一组主子阵，权 $e^{b\min(D,|x-o|_1)}$ 共轭所致精度改变量的算子范数至多 $C_L b$，因为 $|e^v-1|\le |v|e^{|v|}$ 和指数行列矩给 Schur 界。取 $b$ 令 $C_L b<c_L/2$，逆的共轭范数 $\le C_L/(1+u)$。令 $D\to\infty$，取 $o$ 为列中心，逐元上界
$C_L e^{-b|x-y|_1}/(1+u)$，对任意窗一致。导数按 $-\mathcal R_u\dot{\mathcal A}\mathcal R_u$，在缩小指数后同界并带 $E$。由此全格和数值全格的预解差满足
$$
 \|\mathcal R_{s,u}-\mathcal R_u\|_\alpha
 =\|\mathcal R_{s,u}(\mathcal A-\mathcal A_s)\mathcal R_u\|_\alpha
 \le C_L e^{-c_LM}(1+u)^{-2}.
$$
这里 $\alpha>0$ 仅需依赖 $L$。再以每列中心 $x$ 为心，取半径 $\lfloor M/K_{\rm win}\rfloor$ 的主子阵逆列，外面补零为 $\Pi_u$。每列残差 $E_u=(\mathcal A_s+uI)\Pi_u-I$ 在窗内为零，窗外只含 $\mathcal A_s\Pi_u$，故缩小指数后
$$
 \|E_u\|_\alpha\le C_L e^{-c_L M}(1+u)^{-1},\qquad
 \|\Pi_u-\mathcal R_u\|_\alpha
 \le \|\mathcal R_{s,u}E_u\|_\alpha+
      \|\mathcal R_{s,u}-\mathcal R_u\|_\alpha
 \le C_L e^{-c_LM}(1+u)^{-2}. \tag{D18}
$$
$\Pi_u$ 的行和同样由逐元指数界求和得到，不要求列窗相同。微分不动窗，残差导数在窗内仍为零，在窗外微分乘积，故 (D18) 两式的比较微分均再乘 $E$。首步按两端各取绝对价。带孔时对照的是相同孔、相同行的全域数值逆，不能直接用此式换成无孔逆。

物理三色的行列式标量从
$\log \mathcal A=\int_0^\infty[(1+u)^{-1}I-\mathcal R_u]\,du$
取块对角迹。该积分在实谱带上绝对收敛。用 $\Pi_u$ 替代 $\mathcal R_u$ 的每块误差由 (D18) 最后一式积分得到 $C_L e^{-c_L M}$，比较微分再带 $E$。$\mathcal A$ 周期为整块，块对角迹等于对粗动量的 $\log\det\mathcal A(p)$ 作归一化积分，这是对覆盖格的块 Fourier 分解，未作有限周期频率平均。实轴谱界及导数
$\operatorname{Tr}(\mathcal R_0(p)\,\partial_\ell\mathcal A(p))$
给 $C_L$ 一致 Lipschitz 界，固定形状的历史差 $\le C_L\rho_h$。辅助法向行局部抵消球面一色，只在无孔体相作此扣除。该对角替换误差可按每锚的纯数值项作有支撑补偿，真实跨窗迹链仍单列。

对预测与有限阶 Wick，$C_s=(\Pi_0+\Pi_0^*)/2$ 与 $\mathcal R_0$ 的差由 (D18) 给出相同指数矩。单色的实际均值按 $-\Pi_0^*D_s^*F_s$，其中 $\mathcal J$ 为块复制，$V$ 是粗球面场或输入单位的实场，$M_s$ 是 (D12) 的截断矩阵，
$$
 D_s=\binom{X_s}{-Q},\qquad
 F_s=\mathcal R\left(\binom{X_s\mathcal J V}{0}-M_s X'_s V\right).
$$
球面行的 $\mathcal R$ 是最近输出参考点切面上的正交投影，并列时平均各投影。实列 $\mathcal R=I$，两式右端均另乘 $\sqrt\chi$。去下标时用全核及同一参考规则。参考只读距名义中心固定块数的点，物理实列的两份 $\sqrt\chi$ 与 $\chi^{-1}$ 配对。逐项换 $\Pi_0^*,D_s^*,F_s$，每次至少一处含 (D18) 或 §6.1 的指数尾。$F_s$ 在无孔全好图只含复制、差分、参考投影和 $M_s X_s'$ 的组合，参考投影在对齐点附近各固定阶变化只有固定个位置，若参考并列取其平均。因而任何预定有限阶的展开系数都有同一个差价，路径上固定位置幂由较小指数吸收。若在短局部球评价，先按 §6.1 延拓，复制、方向权至多另付 $C_L M^D$。在一阶全核预测上 (D12) 给 $\mu=(P-\mathcal J)y$，较高阶则保留所述投影及归一均值的真实展开。

这些替换误差的 $\alpha$ 可以依赖 $L$，只用于实际余项。正式系数的路径指数仍由 §6.1 的全核选取。一个差项同时需要定位和数值小量时，可从上述估计保留 $e^{-c_L M/2}$ 作数值价，$e^{-\alpha d/2}$ 作求和价，其余指数留给固定位置幂和读图载荷。微分落在差核上仍由 (D18) 得 $E$，无需再花一次数值价。此证明没有用跨窗链本身的价格来付主对角或预测误差。

**参数次序。** 先由 §1、§3.1 和 §4 的充分条件确定正补偿、$\Lambda$、$c_0,d_0$、共同指数和几何，再增大 $L$ 满足其余各附录的要求，此后才固定各项系数上界、差权、$P_0,H$。全核恒等式只在无孔平坦图上用于系数计算。数值窗保留全部残差，实际删行和非线性积分另作估计。
