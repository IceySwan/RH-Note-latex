# 第 2 章审校报告：RH 方法求解零边界的 NLS 方程

审校对象：`content/Ch2-RH-solve-ZC-NLS.typ`（原 580 行，修订后 680 行）。
参照：`LaTeX/content/Ch2-RH-solve-ZC-NLS.tex`（仅作推导完整性与教学细节的参照，不作正确性标准）。
交叉核对：`content/Ch3-Inverse-space-time-NLS.typ`、`content/Ch4-3d-Inverse-NLS.typ`、`content/Ch5-NZC-NLS.typ`。

---

## 1. 结论摘要

修订后本章的推导链"Lax 对 → Jost 解 → 散射数据 → RH 问题 → 零点消去 → 势重构 → N 孤子"已经闭合，所有关键公式都经过独立复算，并用数值实验校验了符号与相位。整体可信度：**修订后可以认为正确（在无谱奇异、零点简单的标准假设下）**；修订前**不可直接使用**，因为 Volterra 核、跳跃矩阵的推导、零点消去整段都存在实质性错误。

最严重的 5 个问题（按严重程度排序）：

1. **Volterra 积分方程的核写错（最严重）。** 原文第 111、144–148 行只写了左乘的 $e^{-iz(x-y)\sigma_3}$，丢掉了右乘的 $e^{iz(x-y)\sigma_3}$，因此分量核的指数因子既漏了因子 2、又搞错了符号。正确的核是
   $$e^{-iz(x-y)\sigma_3}P\,e^{iz(x-y)\sigma_3}=\begin{pmatrix}0&qe^{-2iz(x-y)}\\-q^*e^{2iz(x-y)}&0\end{pmatrix}.$$
   原文 remark（第 156–161 行）虽然把左右夹乘写对了，但矩阵符号与正文矛盾，且结论句 `J_-^+ = , J_-^- =` 是空的。
2. **散射关系与跳跃矩阵的推导错误。** 原文把 $J_-=J_+\hat E S$ 当作散射关系，导致 $S$ 实际上依赖 $x,t$，与"S 与 x,t 无关"矛盾。正确关系是 $J_-=J_+E^{-1}SE$；跳跃矩阵为 $G=\begin{pmatrix}1&-e^{-2i\theta}s_{12}\\e^{2i\theta}s_{21}&1\end{pmatrix}$。原文的 $G$ 形式碰巧与正确结果同形（$\hat E^{-1}[[1,-s_{12}],[s_{21},1]]$），但推导（"$\hat E H_j=H_j$"、把 $\hat E^{-1}$ 整体提出）不成立。
3. **零点消去整段矩阵/标量混淆。** 原文第 368 行把 $\Gamma_1$ 写成 $I+\frac{z_1^*-z_1}{w_1w_1^*}\cdots$（标量除矩阵），第 376–379 行把 $x_j$（投影）与 $T_j^{-1}X_jT_j$ 混用并用 `mat(delim:"|",...)` 冒充行列式，第 382–383 行留数分子分母错乱，第 388–390 行把 $\det R_1^+(z_1)$ 的极限写成 0（正确值是 $s_{11}'(z_1)(z_1-z_1^*)\ne0$）。
4. **一般 $N$ 的零点消去与行列式展开是乱码。** 第 412 行 $R_2^+$ 的留数公式含 `z_2^* - z_1 R_1(z_2)` 等无意义表达式；第 560–575 行行列式展开的指标 $k,j$ 混乱，最后一行 `-c_k e^{...}(M^*)_{jk}` 无法成立。
5. **若干独立符号/因子错误。** $J_+$ 积分方程前的负号与定向积分约定冲突；$w_{j,t}+iz_j^2\sigma_3w_j=0$ 漏因子 2；$J_\pm^{-1}$ 的 $(1,2)$ 元写成 $-J^{(2,1)}$（应为 $-J^{(1,2)}$）；Taylor 展开 $x$ 部分 $z^0$ 项写成 $J^{(0)}+2iz[\sigma_3,J^{(1)}]=PJ^{(0)}$；$t$ 部分把 $z^1$ 项误写成 $i[\sigma_3,J^{(1)}]=PJ^{(0)}$。

编译状态：本章单独编译通过（`typst compile tmp-ch2-root.typ docs/check-ch2-standalone.pdf`）；全书编译在撰写本报告时被第 5 章的并发编辑（未闭合块注释）阻断，与本章无关，最终由 leading agent 全量编译。

---

## 2. 实质修订清单（按优先级）

| # | 位置（原行号/标签） | 原问题 | 修正内容与理由 | 验证方式 |
|---|---|---|---|---|
| 1 | 111, 144–148, 156–161（`ch2-eq-integral-mu`, `ch2-eq-Voltarra-mu-1/-2`） | 积分方程缺右乘 $e^{iz(x-y)\sigma_3}$；分量核写成 $e^{\pm iz(x-y)}$，漏因子 2；remark 矩阵与正文矛盾 | 积分方程改为 $J_\pm=I+\int_{\mp\infty}^x e^{-iz(x-y)\sigma_3}PJ_\pm e^{iz(x-y)\sigma_3}dy$；新增核的显式矩阵 `ch2-eq-conjugated-kernel`；重写四条分量方程 | 解析：由 $(\hat EJ)_x=\hat E(PJ)$ 直接积分；数值：RK4 积分 Jost 方程验证增长方向 |
| 2 | 127–131（`ch2-eq-eig-mu-relationship`） | $J_-=J_+\hat E S$ 使 $S$ 依赖 $x,t$ | 改为 $J_-=J_+E^{-1}SE$，并说明 $E$ 必须夹在 $S$ 两侧 | 解析：由 $\psi_-=\psi_+S$ 推出；数值：$S=EJ_+^{-1}J_-E^{-1}$ 在 $x=0$ 与 $x=5$ 处数值相同 |
| 3 | 301, 308–319（`ch2-eq-RHP-2`, `ch2-eq-jump-G`） | $G=\hat E^{-1}[[1,-s_{12}],[s_{21},1]]$ 的推导把 $\hat E$ 与 $H_j$ 当可交换 | 逐元素重推：$G=\begin{pmatrix}1&-e^{-2i\theta}s_{12}\\e^{2i\theta}s_{21}&1\end{pmatrix}$ | 解析：分块乘法；数值：与 $P_-P_+$ 在 $x=5$ 逐元素吻合（见 §3.4） |
| 4 | 68–95（`ch2-eq-mu-Taylor`, `ch2-eq-mu-Taylor-t-z`） | 系数比较写错：$x$ 部分 $z^0$ 写成 $J^{(0)}+2iz[\sigma_3,J^{(1)}]$；$t$ 部分 $z^1$ 写成 $i[\sigma_3,J^{(1)}]=PJ^{(0)}$；极限交换无依据 | 改为 $J_x^{(0)}+i[\sigma_3,J^{(1)}]=PJ^{(0)}$、$J_t^{(0)}+2i[\sigma_3,J^{(1)}]=2PJ^{(0)}$、$J_t^{(1)}+2i[\sigma_3,J^{(2)}]=Q_0J^{(0)}+2PJ^{(1)}$；用"对角部分"论证 $J_x^{(0)}=0$；用一致展开论证极限交换；新增 `ch2-rem-uniform-expansion` | 解析：逐项比较；独立复算 $q=2i(J^{(1)})_{12}$ |
| 5 | 97–98（未标号） | 由 $t$ 部分比较"矩阵对角元素"得 $q=2i(J^{(1)})_{12}$，依据错误 | 改由 $x$ 部分 $i[\sigma_3,J^{(1)}]=P$ 比较 $(1,2)$ 元得 $q=2i(J^{(1)})_{12}$ | 解析：$[\sigma_3,J]_{12}=2J_{12}$ |
| 6 | 340–345（`ch2-eq-RHP-singular`） | $w_j^*$ 是行还是列不清；共轭转置后的关系含混 | 明确 $w_j$ 为列零向量，$\hat w_j=w_j^\dagger$ 为行零向量；第二个等式由第一个取 $\dagger$ 加对称性推出 | 解析：$P_+^\dagger(z_j)=P_-(z_j^*)$ |
| 7 | 349–364（`ch2-eq-Gamma`） | $M_{kj}$ 指标顺序、$\Gamma^{-1}$ 的极点位置、行列式公式未证 | 保留闭式并补完整证明：Step0 由 ansatz 导出 $\xi M=W$；Step1 验证 $\Gamma(z_l)w_l=0$、$\hat w_l\Gamma^{-1}(z_l^*)=0$；Step2 用单项因子乘积证 $\det\Gamma$（$N=1$ 直接算，一般 $N$ 由逐次构造的乘积与闭式相同 + 行列式乘法性）；Step3 留数消去；Step4 可逆性 | 解析：逐步复算；数值：$N=2$ 时乘积 $\Gamma_2\Gamma_1$ 与闭式逐元素吻合到 $10^{-16}$，$\det\Gamma=\prod(z-z_k)/(z-z_k^*)$ 在三点验证 |
| 8 | 368–379 | $\Gamma_1$ 标量/矩阵混淆，`mat(delim:"|")` 误用，$x_j$/$X_j$/$T_j$ 记号混乱 | 用秩一投影 $P_1=w_1\hat w_1/(\hat w_1w_1)$ 重写：$\Gamma_1=I+\frac{z_1^*-z_1}{z-z_1^*}P_1$，$\Gamma_1^{-1}=I-\frac{z_1^*-z_1}{z-z_1}P_1$，$\det\Gamma_1=\frac{z-z_1}{z-z_1^*}$ | 解析：$P_1^2=P_1$，$a+b+ab=0$ |
| 9 | 380–390 | 留数分子分母错；$\det R_1^+(z_1)=0$ 错误 | $\operatorname{Res}_{z_1}R_1^+=-P_+(z_1)w_1\hat w_1/(\hat w_1w_1)=0$；$\lim_{z\to z_1}s_{11}(z)\frac{z-z_1^*}{z-z_1}=s_{11}'(z_1)(z_1-z_1^*)\ne0$ | 解析：简单零点展开；新增 `ch2-eq-simple-zero-limit` |
| 10 | 403–442 | 一般 $N$ 的消去、$R_2^+$ 留数、乘积公式指标混乱 | 改为"逐次消去 + $v_j=\Gamma_1(z_j)w_j$ 的关系 + 乘积公式 `ch2-eq-det-R-j`"，删除无法修正的 $R_2^+$ 留数段 | 解析：归纳；数值：$N=1$ 退化检查 |
| 11 | 487–509（`ch2-eq-P-x`, `ch2-eq-P-t`, `ch2-eq-w-evolution`） | $J_{-,x}$ 的交换子符号写反；$w_{j,t}+iz_j^2\sigma_3w_j=0$ 漏因子 2；未处理 $w_{j,x}+iz_j\sigma_3w_j=\mu_jw_j$ 的标量 | 两列都用 $-iz[\sigma_3,J_\pm]+PJ_\pm$；$t$ 方程系数改为 $2iz_j^2$；补"规范固定消去标量 $\mu_j$"的说明 | 解析：代入 $P_+w_j=0$；与标准单孤子相位对照 |
| 12 | 513–535（`ch2-eq-P-plus-1`） | $P_+^{-1}-P_-=\hat GP_+$ 少负一次；把 $P_+^{(1)}$ 与 $P_+^{-1}$ 混为一谈 | 改为 $P_+^{-1}-P_-=CP_+^{-1}$；区分 $\hat P_+$ 与 $\hat P_+^{-1}$ 的 $1/z$ 系数；反射情形写 $P_+^{(1)}=\sum w_k(M^{-1})_{kj}\hat w_j$ | 解析：Plemelj 展开后取逆 |
| 13 | 538–547 | $\hat w_j$ 的指数写成 $e^{-\lambda_j}$（应为 $e^{-\lambda_j^*}$）；$M_{kj}$ 的指数写成 $e^{-\lambda_k-\lambda_j}$ | 改为 $\hat w_j=(c_j^*e^{\lambda_j^*},e^{-\lambda_j^*})$，$M_{kj}=\frac{c_k^*c_je^{\lambda_k^*+\lambda_j}+e^{-(\lambda_k^*+\lambda_j)}}{z_k^*-z_j}$ | 解析：$w_j=e^{-i\theta(z_j)\sigma_3}w_{j0}$；$N=1$ 数值 |
| 14 | 560–575 | 行列式展开指标混乱、末行 $(M^*)_{jk}$ 笔误 | 改为分块行列式（Schur 补）：$\det R=-\det M\,a^TM^{-1}b$，并加 `ch2-rem-bordered-det` 说明指标顺序 | 解析 + 数值（$2\times2$ 例子） |
| 15 | 578–580 | 最终公式结果对但推导错 | 保留 $q=-2i\det R/\det M$，用第 14 项重推；加 `ch2-rem-N1-check` 用标准亮孤子回验 | 解析 + 数值 |

其他较小修订（不逐条列表）：第 51、59 行 `hat(sigma)`→`sigma_3`；第 118 行 $\theta$ 漏因子 2；第 132–136 行行列式论证补全；第 227 行逆矩阵元素错位；第 258 行 $\hat E(J_+^{-1}J_-)$ 应为 $\hat E^{-1}$；第 264 行 $s_{21}^*=-s_{12}$；第 279 行"$P_\pm\to I,|x|\to\infty$"是错的（已删）；第 291 行 Grönwall 常数 4→1；第 636 行 $M$ 的分母与共轭位置。

---

## 3. 逐段核对记录

### 3.1 完整推导链：Lax 对 → Jost 解

取 $J=\psi E$，$E=e^{i\theta\sigma_3}$，$\theta=zx+2z^2t$。由 $E_x=iz\sigma_3E$、$E_t=2iz^2\sigma_3E$，
$$\psi_x=(J_xE^{-1}+J(E^{-1})_x)=(J_x-izJ\sigma_3)E^{-1},$$
与 $\psi_x=-iz\sigma_3\psi+P\psi=(-iz\sigma_3J+PJ)E^{-1}$ 比较得
$$J_x=PJ-iz[\sigma_3,J],\quad\text{即}\quad J_x+iz[\sigma_3,J]=PJ.$$
$t$ 方向同理得 $J_t+2iz^2[\sigma_3,J]=QJ$。两个符号都对。独立复算 $q$：由 $x$ 部分 $z^0$ 项（$J^{(0)}=I$）
$$i[\sigma_3,J^{(1)}]=P,\qquad [\sigma_3,J^{(1)}]_{12}=2J^{(1)}_{12}\ \Rightarrow\ 2iJ^{(1)}_{12}=q\ \Rightarrow\ q=2i(J^{(1)})_{12}.$$
符号正确（原文此式结论对，但所引的 $t$ 部分依据错误）。

### 3.2 完整推导链：Volterra 表示与解析性

由 $(\hat EJ)_x=\hat E(PJ)$ 从 $-\infty$ 积到 $x$，左乘 $E(x)^{-1}$、右乘 $E(x)$，得
$$J_-=I+\int_{-\infty}^x e^{-iz(x-y)\sigma_3}PJ_-e^{iz(x-y)\sigma_3}dy,$$
同理 $J_+=I+\int_{+\infty}^x(\cdots)dy$（**都是正号**；定向积分已含负号）。展开核：
$$e^{-iz(x-y)\sigma_3}Pe^{iz(x-y)\sigma_3}=\begin{pmatrix}0&qe^{-2iz(x-y)}\\-q^*e^{2iz(x-y)}&0\end{pmatrix}.$$
于是第一列满足
$$J_{11}=1+\int qJ_{21},\qquad J_{21}=-\int q^*e^{2iz(x-y)}J_{11},$$
$y<x$ 时 $|e^{2iz(x-y)}|\le1\iff \operatorname{Im}z\ge0$，故 $J_-^{(1)}\in C_+$；第二列含 $e^{-2iz(x-y)}$，故 $J_-^{(2)}\in C_-$。$J_+$ 因 $y>x$ 反过来：$J_+^{(1)}\in C_-$、$J_+^{(2)}\in C_+$。

Neumann 级数：$c_0=(1,0)^T$，$c_{n+1}^{(1)}=\int qc_n^{(2)}$，$c_{n+1}^{(2)}=\int p e^{2iz(x-y)}c_n^{(1)}$（$p=-q^*$）。估计
$$|c_{2n}^{(1)}|\le\frac{u^nv^n}{(n!)^2},\qquad |c_{2n+1}^{(2)}|\le\frac{u^{n+1}v^n}{(n+1)!\,n!},\qquad u=v=\int_{-\infty}^x|q|.$$
$1/n!$ 的来源：有序区域 $\{y_1<\cdots<y_n<x\}$ 上的 $n$ 重积分等于全立方体积分的 $1/n!$（新增 `ch2-rem-ordered-integral`）。原证中 $c_1^{(2)}\le v(x)$ 应为 $\le u(x)$，且归纳步中的等号应为 $\le$（已改）。唯一性用 max 范数：$\|h\|\le\int|q|\|h\|$，Grönwall 即可；常数 4 够用但非必要。

### 3.3 完整推导链：散射矩阵、跳跃矩阵、零点

由 $\psi_-=\psi_+S$ 得 $J_-=J_+E^{-1}SE$，故 $J_+^{-1}J_-=E^{-1}SE$，$S=EJ_+^{-1}J_-E^{-1}$ 与 $x,t$ 无关。于是
$$P_-P_+=H_1(E^{-1}S^{-1}E)H_2+H_2(E^{-1}SE)H_1+H_1+H_2=\begin{pmatrix}1&-e^{-2i\theta}s_{12}\\e^{2i\theta}s_{21}&1\end{pmatrix}.$$
对称性：$P_+^\dagger(z^*)=H_1J_-^\dagger+H_2J_+^\dagger=H_1J_-^{-1}+H_2J_+^{-1}=P_-(z)$（列选择不变时成立）。$\det P_+=s_{11}$、$\det P_-=s_{22}$ 由
$$P_+=J_+\begin{pmatrix}s_{11}&0\\e^{2i\theta}s_{21}&1\end{pmatrix},\qquad P_-=\begin{pmatrix}s_{22}&-e^{-2i\theta}s_{12}\\0&1\end{pmatrix}J_+^{-1}$$
直接读出。

零点：$\det P_+(z_j)=0$ 给出列零向量 $w_j$（简单零点保证核一维）；$\hat w_j:=w_j^\dagger$ 是 $P_-(z_j^*)$ 的行零向量。$\Gamma(z_l)w_l=0$ 的验证：
$$\Gamma(z_l)w_l=w_l+\sum_{k,j}w_k(M^{-1})_{kj}\frac{\hat w_jw_l}{z_l-z_j^*}=w_l-\sum_{k,j}w_k(M^{-1})_{kj}M_{jl}=0,$$
关键是 $\frac{\hat w_jw_l}{z_l-z_j^*}=-M_{jl}$。同理 $\hat w_l\Gamma^{-1}(z_l^*)=0$。$\det\Gamma$ 的计算用单项因子：每个 $\Gamma_j=I+c_jP_j$ 满足 $\det\Gamma_j=1+c_j=(z-z_j)/(z-z_j^*)$，而逐次构造的乘积 $\Gamma_z=\Gamma_N\cdots\Gamma_1$ 与闭式相同，故
$$\det\Gamma=\det\Gamma_z=\prod_j\det\Gamma_j=\prod_j\frac{z-z_j}{z-z_j^*}.$$
极点消去：$\operatorname{Res}_{z_l}(P_+\Gamma^{-1})=-P_+(z_l)w_l\rho_l=0$；$\operatorname{Res}_{z_l^*}(\Gamma P_-)=\xi_l\hat w_lP_-(z_l^*)=0$。可逆性：$\det\hat P_+=s_{11}\prod_l\frac{z-z_l^*}{z-z_l}$ 在 $C_+$ 内只有可去奇点，且
$$\det\hat P_+(z_l)=s_{11}'(z_l)(z_l-z_l^*)\prod_{k\ne l}\frac{z_l-z_k^*}{z_l-z_k}\ne0.$$

### 3.4 独立复算与数值验证

1. **$q=2i(J^{(1)})_{12}$**：$[\sigma_3,J]_{12}=2J_{12}$，$i[\sigma_3,J^{(1)}]=P$ 给出 $2iJ^{(1)}_{12}=q$。✓
2. **$N=1$ 的 $\Gamma_1$**：$\Gamma_1(z_1)w_1=w_1-P_1w_1=0$，$\hat w_1\Gamma_1^{-1}(z_1^*)=\hat w_1-\hat w_1=0$，$\det\Gamma_1=(z-z_1)/(z-z_1^*)$。✓
3. **$N=1$ 的孤子**：取 $z_1=\xi+i\eta$，$c_1=e^{\sigma+i\delta}$，由 $q=2ic_1e^{\lambda_1-\lambda_1^*}/M_{11}$ 得
   $q=2\eta\,e^{i\delta-2i\phi}\operatorname{sech}(2\eta X+\sigma)$，$X=x+4\xi t$，$\phi=\xi x+2(\xi^2-\eta^2)t$，
   与聚焦 NLS 标准亮孤子（振幅 $2\eta$、速度 $-4\xi$、相位 $-2\xi x-4(\xi^2-\eta^2)t$）完全一致。✓
4. **跳跃矩阵数值验证**：对 $q=\operatorname{sech}^2x$、$z=0.7$（实数轴），用 RK4（$L=28$，$N=7\times10^5$）分别从 $\mp L$ 积分得 $J_\pm$，在 $x=5$（$\theta=3.5$）处算得
   $P_-P_+=\begin{pmatrix}1&-0.3153+0.2748i\\-0.3153-0.2748i&1\end{pmatrix}$，
   与 $[[1,-e^{-2i\theta}s_{12}],[e^{2i\theta}s_{21},1]]$ 的四位有效数字完全吻合；相位方向相反的候选式不吻合。同时 $S=EJ_+^{-1}J_-E^{-1}$ 在 $x=0$ 与 $x=5$ 处给出相同的 $s_{12}=0.4182$、$s_{21}=-0.4182$，$\det S=1$。✓
5. **增长方向（判定列解析性）**：对 $z=1+0.5i$，同样积分到 $x=10$ 得 $|J_{12}|\approx5.5\times10^3$、$|J_{21}|\approx1.1\times10^{-5}$，即 $(1,2)$ 元按 $e^{-2i\zeta x}$ 增长、$(2,1)$ 元按 $e^{2i\zeta x}$ 衰减。这与"第一列核含 $e^{2i\zeta(x-y)}$、在 $C_+$ 解析"一致；若按相反约定（第一列含 $e^{-2i\zeta(x-y)}$），增长模式应互换，与数值矛盾。✓
6. **分块行列式**：对 $M=\begin{pmatrix}1&2\\3&4\end{pmatrix}$、$a=(1,0)^T$、$b=(0,1)^T$ 直接算 $\det R=2$，公式 $-\det M\,a^TM^{-1}b=-(-2)(1)=2$。✓
7. **$N=2$ 的 $\Gamma$ 与行列式**：取 $z_1=0.4+0.7i$、$z_2=-0.6+0.9i$ 与随机复向量 $w_1,w_2$，按逐次构造算 $\Gamma_2\Gamma_1$（其中 $v_2=\Gamma_1(z_2)w_2$），与闭式 $\Gamma$ 比较，逐元素最大误差 $4\times10^{-16}$；两者在 $z=0.2+0.5i,1.3+1.1i,2i$ 处的行列式都等于 $\prod_k(z-z_k)/(z-z_k^*)$（六位有效数字）。✓
8. **$N=1$ 的 $\Gamma_1$ 与行列式**：$\Gamma_1(z_1)w_1=0$，$\hat w_1\Gamma_1^{-1}(z_1^*)=0$，$\det\Gamma_1=(z-z_1)/(z-z_1^*)$（见第 2 条）。✓

### 3.5 关于 lead 提供的"列解析性"结论的复核（重要）

lead 给出
$$e^{-i\zeta(x-y)\sigma_3}Pe^{i\zeta(x-y)\sigma_3}=\begin{pmatrix}0&qe^{-2i\zeta(x-y)}\\-q^*e^{2i\zeta(x-y)}&0\end{pmatrix},$$
**这个矩阵本身是对的**，但据此断言"$J_-$ 第一列含 $e^{-2i\zeta(x-y)}$、在 $C_-$ 解析"不成立。原因是指标顺序：正确的积分方程是
$$J=I+\int e^{-i\zeta(x-y)\sigma_3}\,P\,J\,e^{i\zeta(x-y)\sigma_3}dy,$$
其中 $J$ 夹在两个指数因子**之间**，不能把 $e^{i\zeta(x-y)\sigma_3}$ 移到 $J$ 的右边（$D=e^{-i\zeta(x-y)\sigma_3}$ 是对角阵，一般不与 $J$ 交换）。逐元素计算 $DPJD^{-1}$：
$$(DPJD^{-1})_{11}=(PJ)_{11}=qJ_{21},\qquad (DPJD^{-1})_{21}=-q^*e^{2i\zeta(x-y)}J_{11}.$$
$(1,1)$ 元**没有**指数因子，$(2,1)$ 元带 $e^{+2i\zeta(x-y)}$。所以第一列只需要 $\operatorname{Im}\zeta\ge0$，即 $J_-^{(1)}\in C_+$。lead 的式子 $e^{-i\zeta(x-y)\sigma_3}Pe^{i\zeta(x-y)\sigma_3}\cdot J$ 相当于把 $D^{-1}$ 直接乘在 $J$ 上，得到的是 $(DPD^{-1})J$ 而非 $DPJD^{-1}$，两者相差一个对角共轭。

因此：**现有 $P_+=(J_-^{(1)},J_+^{(2)})$、$P_-=(\text{row}_1J_-^{-1};\text{row}_2J_+^{-1})$ 的列选择是正确的**，不需要互换；若按 lead 的建议互换，$P_+$ 的两列会同时落在 $C_-$，与 $P_-$ 的解析区域重合，RH 问题不成立。第 3.4 节第 5 条的数值实验（$z=1+0.5i$ 时 $|J_{12}|\gg|J_{21}|$）也支持这一结论。故本报告**没有**采用 lead 建议的替换表；实际替换表见下。

### 3.6 列解析性约定相关的替换表（实际采用）

| 对象 | 原稿 | 修订后 | 依据 |
|---|---|---|---|
| Volterra 核 | $e^{-iz(x-y)\sigma_3}PJ_-$（缺右因子） | $e^{-iz(x-y)\sigma_3}PJ_-e^{iz(x-y)\sigma_3}$ | $(\hat EJ)_x=\hat E(PJ)$ 积分 |
| $J_-^{(1)}$ 方程 | $\mathrm{diag}(1,e^{iz(x-y)})PJ$，前置负号 | $J_{11}=1+\int qJ_{21}$，$J_{21}=-\int q^*e^{2iz(x-y)}J_{11}$ | 逐元素展开 |
| $J_-^{(2)}$ 方程 | $\mathrm{diag}(e^{-iz(x-y)},1)PJ$ | $J_{12}=\int qe^{-2iz(x-y)}J_{22}$，$J_{22}=1-\int q^*J_{12}$ | 同上 |
| $J_+$ 方程 | $I-\int_{+\infty}^x$ | $I+\int_{+\infty}^x$（定向积分） | 积分方向 |
| 列解析性 | $J_-^{(1)},J_-^{(2)}$ 在 $C_+,C_-$（结论对，核错） | 不变（$J_-^{(1)}\in C_+$，$J_+^{(2)}\in C_+$） | 正确核 |
| 散射关系 | $J_-=J_+\hat ES$ | $J_-=J_+E^{-1}SE$ | $\psi_-=\psi_+S$ |
| $S$ 的展开 | $S=J_+^{-1}J_-$ 或 $\hat E(J_+^{-1}J_-)$ | $J_+^{-1}J_-=E^{-1}SE$ | 常数性 |
| 跳跃矩阵 | $\hat E^{-1}[[1,-s_{12}],[s_{21},1]]$（形式对、推导错） | $\begin{pmatrix}1&-e^{-2i\theta}s_{12}\\e^{2i\theta}s_{21}&1\end{pmatrix}$ | 分块乘法 + 数值 |
| $P_+$ 列 | $(J_-^{(1)},J_+^{(2)})$ | 不变 | 解析性 |
| $P_-$ 行 | $(\text{row}_1J_-^{-1};\text{row}_2J_+^{-1})$ | 不变 | 解析性 |
| $\det P_+/\det P_-$ | $s_{11}/s_{22}$（结果对） | 不变，重写推导 | 行列式 |
| $w_j$ / $\hat w_j$ | $w_j,w_j^*$ 行列不分 | $w_j$ 列，$\hat w_j=w_j^\dagger$ 行 | Hermitian 转置 |
| $\Gamma$ | 指标/共轭多处错 | $I+\sum w_k(M^{-1})_{kj}\hat w_j/(z-z_j^*)$ | $N=1$ 验证 |
| $\Gamma_1$ | 标量/矩阵混淆 | $I+\frac{z_1^*-z_1}{z-z_1^*}P_1$，$P_1=w_1\hat w_1/(\hat w_1w_1)$ | 秩一投影 |
| $\det R_1^+(z_1)$ | $0$ | $s_{11}'(z_1)(z_1-z_1^*)\ne0$ | 简单零点 |
| $w_j$ 时间演化 | $w_{j,t}+iz_j^2\sigma_3w_j=0$ | $w_{j,t}+2iz_j^2\sigma_3w_j=0$ | Lax 对 $t$ 部分 |
| $M_{kj}$ 指数 | $e^{-\lambda_k-\lambda_j}$ | $e^{-(\lambda_k^*+\lambda_j)}$ | $\hat w_j=w_j^\dagger$ |
| $q$ 重构 | $2i(P_+^{(1)})_{12}$ | 不变 | $i[\sigma_3,P_+^{(1)}]=Q$ |
| 最终公式 | $q=-2i\det R/\det M$ | 不变，重推 | Schur 补 + $N=1$ |

---

## 4. 符号、证明与文字修订

1. **$A^*$ 与 $A^\dagger$ 的区分。** 原稿用 $w_j^*$ 同时表示行向量和逐项共轭，至少三处自相矛盾。修订后统一为：$w_j$ 列向量，$\hat w_j=w_j^\dagger$ 行向量（Hermitian 转置，不是逐项共轭）。这与第 4 章用 $\bar v_k$ 表示行零向量的做法一致。
2. **直立体与半角标点。** 全文 $rm(i)$、$rm(d)$、$rm(e)$ 统一；数学环境内用半角逗号、句号、冒号；中文与数学之间留空格。
3. **逆矩阵。** 原稿 $J_\pm^{-1}=\begin{pmatrix}J^{(22)}&-J^{(21)}\\-J^{(12)}&J^{(11)}\end{pmatrix}$ 元素错位，已改为 $\begin{pmatrix}J^{(22)}&-J^{(12)}\\-J^{(21)}&J^{(11)}\end{pmatrix}$，并加一句提醒。
4. **"$P_\pm\to I,|x|\to\infty$"删除。** 固定 $z$ 时 $P_+$ 在 $x\to+\infty$ 的极限是 $E^{-1}SE$ 的相应列，不是 $I$；RH 问题的归一化只在 $z\to\infty$ 处成立。这一条原稿写错，且会影响读者对 RH 问题归一化的理解。
5. **Grönwall 常数。** 原稿用 4，改为 max 范数下的 1，并说明 Euclid 范数下为 $\sqrt2$，常数大小不影响结论。
6. **$1/n!$ 的解释。** 新增有序积分体积的说明（`ch2-rem-ordered-integral`），把原稿中"凑出来"的阶乘解释清楚。
7. **$N=1\to N=2$ 的新增内容。** 新增 remark 说明 $v_j=\Gamma_1(z_j)w_j$ 的必要性，指出 $N\ge2$ 时两个秩一因子不可交换，这是原稿指标混乱的根源。
8. **$J_+$ 的积分号。** 明确"定向积分"约定，两个积分号前都是正号；并指出写成 $I-\int_{+\infty}^x$ 会得到反向传播子。
9. **展开的严格性。** 新增 `ch2-rem-uniform-expansion`，说明 $J-I=O(1/|z|)$ 对 $x$ 一致，极限交换合法；同时把"$J$ 的展开"改为"逐列在各自半平面内展开"。
10. **表述。** 删除"显然""同理可得"中不成立的几处；把"原式的错误"之类元评论改为正面陈述。

---

## 5. 标签与交叉引用问题

1. **保留全部原标签**，未重命名：`ch2-ZC-NLS`、`ch2-eq-Focus-NLS`、`ch2-eq-Focus-NLS-Lax-x/-t`、`ch2-eq-mu-asymptomatic`、`ch2-eq-Focus-NLS-Lax-x-Asymptotic`、`ch2-eq-Focus-NLS-Lax-t-Asymptotic`、`ch2-eq-diffision-mu`、`ch2-eq-mu-Taylor`、`ch2-eq-mu-Taylor-t-z`、`ch2-sec-analytic-symmetry`、`ch2-eq-integral-mu`、`ch2-eq-mu-1-matrix`、`ch2-eq-Voltarra-mu-1/-2`、`ch2-eq-Neumann-series-mu-1-plus`、`ch2-eq-Neumann-series-coefficient`、`ch2-eq-Neumann-series-coefficient-identity`、`ch2-eq-Recurrence-relation`、`ch2-eq-mu-det`、`ch2-eq-mu-1-2-inverse-matrix`、`ch2-eq-eig-mu-relationship`、`ch2-eq-mu-diff-x`、`ch2-eq-mu-Hermitian-asymptotic`、`ch2-eq-S-symmetry`、`ch2-eq-P-symmetry`、`ch2-eq-RHP-1/-2/-3`、`ch2-eq-RHP-regular`、`ch2-eq-RHP-singular`、`ch2-eq-RHP-singular-Hermitian`、`ch2-eq-RHP-decomposition`、`ch2-eq-Gamma`、`ch2-eq-Gamma-j`、`ch2-eq-Gamma-composition`、`ch2-eq-Gamma-expRession`、`ch2-eq-Focus-NLS-Lax-x-t-Asymptotic`、`ch2-eq-P-x`、`ch2-eq-P-t`、`ch2-eq-Gamma-Asymptotic`、`ch2-eq-P-plus-1`、`ch2-eq-NLS-N-soliton`、`ch2-eq-q`。
2. **新增标签**（按 `<ch2-eq-kebab>` 约定）：`ch2-eq-q-from-J1`、`ch2-eq-q-reconstruct-J`、`ch2-eq-conjugated-kernel`、`ch2-eq-Voltarra-mu-plus`、`ch2-eq-Neumann-series`、`ch2-eq-J-symmetry`、`ch2-eq-P-def`、`ch2-eq-jump-G`、`ch2-eq-Plemelj`、`ch2-eq-Gamma-det`、`ch2-eq-simple-zero-limit`、`ch2-eq-det-R-j`、`ch2-eq-w-evolution`、`ch2-eq-wbar-evolution`、`ch2-eq-M-soliton`、`ch2-eq-det-R`、`ch2-eq-N-soliton-final`；remark 标签 `ch2-rem-uniform-expansion`、`ch2-rem-ordered-integral`、`ch2-rem-gamma-N1`、`ch2-rem-bordered-det`、`ch2-rem-N1-check`；表标签 `ch2-tab-analyticity`。
3. **误导性标签（暂不改名，记录于此）**：`ch2-eq-Focus-NLS-Lax-x-t-Asymptotic` 实际标在 $P_{+,x}w_j+P_+w_{j,x}=0$ 上，与 Lax 对的渐近形式无关，建议改名为 `ch2-eq-w-j-differentiation`；`ch2-eq-mu-1-2-inverse-matrix` 名称含混，建议 `ch2-eq-J-inverse`；`ch2-eq-q` 实际是"$\sum c_ke^{\lambda_k-\lambda_j^*}(M^{-1})_{kj}=-\det R/\det M$"，建议 `ch2-eq-soliton-sum`。改名需统一执行，调用点仅在章内。
4. **下游一致性**：
   - 第 3 章第 199–200 行取 $P^+=(\phi_{-,1},\phi_{+,2})e^{i\zeta x\sigma_3}$，与本章 $P_+=(J_-^{(1)},J_+^{(2)})$、$J=\psi e^{i\theta\sigma_3}$ 一致，**不受影响**。
   - 第 4 章第 336 行 $G=E(H_1+H_2S)(H_1+S^{-1}H_2)E^{-1}$ 与本修订后的 $G=E^{-1}[[1,-s_{12}],[s_{21},1]]E$ 相位方向相反。原因是第 4 章采用 $\phi=JE$（而本章 $\psi=JE^{-1}$），两者各自自洽但**跨章不统一**。建议第 4 章审校员核对 $E$ 与 $J$ 的乘侧；本章不改为迁就第 4 章（否则会破坏本章的自洽性）。
   - 第 5 章仅引用章标签 `<ch2-ZC-NLS>`（第 6 行），无公式依赖。
5. **交叉引用检查**：本章所有 `@` 引用均指向本章存在的标签；编译无 "label not found" 警告。

---

## 6. 新增解释/图

1. **表 `ch2-tab-analyticity`（§2.1 解析性讨论之后）**：列出 $J_-^{(1)},J_-^{(2)},J_+^{(1)},J_+^{(2)}$ 的指数因子、有界条件与解析区域。解决的阅读障碍：原稿只用一句话说"$J_-^\pm$ 分别在 $C_\pm$ 解析"，读者无法复算下一步；有了表，任何一列的解析性都可以直接读出。读图说明：只看该列出现的指数因子，它在积分区域（$y<x$ 或 $y>x$）上模长 $\le1$ 的半平面即解析区域；两列的因子互为倒数，故区域互补；$J_-$ 与 $J_+$ 积分方向相反，故同一因子的条件相反。
2. **有序积分 remark（`ch2-rem-ordered-integral`）**：解释 Neumann 估计中 $1/n!$ 的来源（有序区域占全立方体的 $1/n!$）。解决"阶乘像凑出来的"这一阅读障碍。
3. **秩一投影 remark（`ch2-rem-gamma-N1`）**：用 $P_1=w_1\hat w_1/(\hat w_1w_1)$ 解释 $\Gamma_1$ 的去零点因子，并说明 $\det\Gamma_1=1+$标量系数。解决原稿"标量除矩阵"的量纲错误。
4. **$N=1\to N=2$ remark**：说明中间零向量 $v_j$ 与最终 $w_j$ 的关系，解决 $N\ge2$ 的指标混乱。
5. **分块行列式 remark（`ch2-rem-bordered-det`）**：给出 $\det\begin{pmatrix}0&a^T\\b&M\end{pmatrix}=-\det M\,a^TM^{-1}b$ 及其指标顺序，替代原稿无法修正的逐项展开。
6. **$N=1$ 孤子回验 remark（`ch2-rem-N1-check`）**：用标准亮孤子检验 $q=-2i\det R/\det M$ 的符号与因子，给出振幅、速度、相位。
7. **未新增插图**：本章的解析区域用表格已足够；若后续需要示意图，建议在表 `ch2-tab-analyticity` 旁加一张 $C_\pm$ 与 $J_\pm$ 两列的半平面示意图（$z$ 平面，实轴为跳跃曲线，$z_j$ 在 $C_+$、$z_j^*$ 在 $C_-$），但需要 `cetz` 或外部图，本轮未引入以免增加依赖。

---

## 7. 未决问题

1. **谱奇异假设。** 本章默认 $s_{11}(z)\ne0$（$z\in\mathbb R$），否则 $P_+$ 在实轴上的边界值不可逆，Plemelj 公式与"正则 RH 问题"的提法都要改。原稿未提；修订后已在 Case1（`ch2-eq-RHP-regular`）中显式写出"实轴上 $det P_\pm\ne0$"并说明其必要性，但谱奇异（$s_{11}$ 在实轴上有零点）情形本身未展开。**缺少的假设：实轴上无谱奇异。**
2. **零点重数。** 只处理了简单零点。若 $z_j$ 是 $m$ 重零点，$\ker P_+(z_j)$ 与广义零空间、$\Gamma$ 的高阶极点、$\det\hat P_+$ 的极限都要重写；本章未涉及。**缺少的假设：所有零点简单。**
3. **大 $z$ 展开的一致常数。** `ch2-rem-uniform-expansion` 只给出 $J-I=O(1/|z|)$ 的一致估计，未给出 $C$ 的显式表达；若要量化，需要 $q,q'\in L^1$ 并做一次分部积分。对 Schwartz 位势这不是问题。
4. **规范固定。** $w_j$ 的标量因子通过"消去 $\mu_j$"固定，但 $\mu_j$ 与 $\nu_j$ 的可积性（$\mu_{j,t}=\nu_{j,x}$）未逐行验证；标准做法是直接取 $w_j=e^{-i\theta(z_j)\sigma_3}w_{j0}$ 并验证它满足两个方程，本章采用了后者，但"先有 $\mu_j$ 再消去"的过渡只写了一句。
5. **$\Gamma_z$ 乘积与闭式的一致性。** 本章验证了闭式 $\Gamma$ 满足全部要求（Step1–4），并说明逐次乘积给出同一分解，但"乘积 $=\Gamma$ 闭式"的逐项证明未展开（可由两者极点、零点、留数与无穷远行为相同推出）。若作者要求完全自洽，可补一个"两个亚纯矩阵函数在同一组极点上有相同留数且同时趋于 $I$，故相等"的引理。
6. **第 4 章的 $E$/$J$ 乘侧。** 见第 5 节第 4 条；需要第 4 章审校员确认其 $\phi=JE$ 的约定，否则两章的跳跃矩阵相位方向不一致。
7. **非零边界（第 5 章）的对照。** 第 5 章的 NZC 情形与本章结构相似，但其 $\Gamma$、$M$、重构公式的符号约定需要单独核对；本章的修订不自动适用于第 5 章。
8. **数值验证的范围。** 第 3.4 节的数值只用了 $q=\operatorname{sech}^2x$ 与少数 $z$，用于判定符号与相位方向，不构成对全部公式的证明；解析证明仍是主要依据。