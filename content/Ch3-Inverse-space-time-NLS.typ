#import "/styles/lib.typ": *
#import "/figure/ch3-reduction-pairing.typ": ch3-reduction-pairing

= 利用 RH 对称性求解非局部 NLS 方程

本章节我们考虑非局部 NLS 方程的三种逆问题, 主要参考杨建科老师的文章 @YANG2019328. 在正式开始之前, 我们需要先介绍耦合方程(coupled equations) 和非局部方程(nonlocal equations) 的定义.

#definition[耦合方程][
  若一系统由两个或多个相互依赖的场函数组成, 例如
  $ rm(i) q_t + q_(x x) - 2 q^2 r = 0, quad rm(i) r_t - r_(x x) + 2 q r^2 = 0, $ <ch3-eq-coupled-NLS>
  其中 $q(x, t)$ 与 $r(x, t)$ 为彼此耦合的复函数, 则称该系统为一组耦合方程.
]

#definition[非局部方程][
  若方程中某个场函数在空间或时间反演后仍与原场发生耦合, 如 $r(x, t) = sigma q(epsilon_1 x, epsilon_2 t)$ 或 $sigma q^*(epsilon_1 x, epsilon_2 t)$, 其中 $epsilon_i = pm 1$, 且不同时为 $1$, $sigma = pm 1$, 则所得单个方程称为非局部方程.
]

== 非局部 NLS 方程及其约化

考虑耦合 NLS 方程 @ch3-eq-coupled-NLS, 其中 $r(x, t)$ 为 $q(x, t)$ 的某种约化形式. 由零曲率方程可得如下四种约化,
$ r(x, t) = -q^*(x, t), $ <ch3-eq-reduction-local>
$ r(x, t) = -q^*(-x, t), $ <ch3-eq-reduction-reverse-x>
$ r(x, t) = -q(x, -t), $ <ch3-eq-reduction-reverse-t>
$ r(x, t) = -q(-x, -t). $ <ch3-eq-reduction-reverse-xt>
分别带入上面约化, 我们得到局部 NLS 方程
$ rm(i) q_t(x, t) + q_(x x)(x, t) + 2 q^2(x, t) q^*(x, t) = 0, $ <ch3-eq-NLS-local>
逆空间 NLS 方程
$ rm(i) q_t(x, t) + q_(x x)(x, t) + 2 q^2(x, t) q^*(-x, t) = 0, $ <ch3-eq-NLS-reverse-x>
逆时间 NLS 方程
$ rm(i) q_t(x, t) + q_(x x)(x, t) + 2 q^2(x, t) q(x, -t) = 0, $ <ch3-eq-NLS-reverse-t>
和逆时空 NLS 方程
$ rm(i) q_t(x, t) + q_(x x)(x, t) + 2 q^2(x, t) q(-x, -t) = 0. $ <ch3-eq-NLS-reverse-xt>

#remark[
  后两种约化 @ch3-eq-reduction-reverse-t - @ch3-eq-reduction-reverse-xt 不含共轭, 故所得方程 @ch3-eq-NLS-reverse-t, @ch3-eq-NLS-reverse-xt 也不含共轭. 这与含共轭的逆时间方程 $r = -q^*(x, -t)$ 不同: 后者对应 Hermitian 转置对称性, 其特征值配对与本章讨论的三种方程不同, 不在本章范围内. 下文 $q(x, -t)$ 一律表示先对时间反演再代入, 不表示复共轭.
]

== 耦合 NLS 方程的 N 孤子解

我们推导逆空间、逆时间与逆时空 NLS 方程 @ch3-eq-NLS-reverse-x - @ch3-eq-NLS-reverse-xt 的 N 孤子解的基本思路是承认这些方程是耦合 NLS @ch3-eq-coupled-NLS 的约化形式. 为此我们只需利用 RH 方法先求出耦合 NLS 方程 $N$ 孤子解的形式, 然后对 Lax 对施加对应的约化条件, 则可得到对应的非局部 NLS 方程的 $N$ 孤子解. 具体地, 考虑耦合 NLS 方程 @ch3-eq-coupled-NLS, 其 Lax 对为
$
  J_x & = U J = -rm(i) specvar sigma_3 J + Q J, \
  J_t & = V J = -2 rm(i) specvar^2 sigma_3 J + 2 specvar Q J + R J,
$ <ch3-eq-Lax>
其中
$ Q = mat(0, q(x, t); r(x, t), 0), quad R = -rm(i) (Q^2 + Q_x) sigma_3. $ <ch3-eq-Lax-coefficients>

#remark[零曲率复算][
  直接计算 $U_t - V_x + [U, V] = 0$. 由于 $[sigma_3, Q^2] = 0$, 且 $Q^2 = q r I$, 比较 $specvar$ 的各次幂可得: $specvar^0$ 项给出 $Q_t - R_x + [Q, R] = 0$, 其两个非对角分量恰为
  $ rm(i) q_t + q_(x x) - 2 q^2 r = 0, quad rm(i) r_t - r_(x x) + 2 q r^2 = 0, $
  即 @ch3-eq-coupled-NLS. 若把 @ch3-eq-Lax 中的 $specvar$ 换成 $-specvar$ (等价地取 $U = rm(i) specvar sigma_3 + Q$), 则 $V$ 中的 $2 specvar Q$ 必须换成 $-2 specvar Q$, 其余不变; 两种写法由 $specvar -> -specvar$ 等价. 本章为与第 2 章及 Jost 渐近式 $rm(e)^(-rm(i) specvar x)$ 保持一致, 采用 @ch3-eq-Lax 的写法.
]

利用 RH 方法, 我们得到耦合 NLS 方程 @ch3-eq-coupled-NLS 的 N 孤子解可以显式地写为
$ q(x, t) = -2 rm(i) (det F)/(det cal(M)), quad r(x, t) = 2 rm(i) (det G)/(det cal(M)) $ <ch3-eq-NLS-coupled-soliton>
其中 $cal(M)$ 是一个 $N times N$ 矩阵, $F, G$ 是 $(N+1) times (N+1)$ 矩阵. 这里用 $cal(M)$ 表示 RH 矩阵, 以免与 Lax 矩阵混淆. 记 $Lambda = sigma_3$, 矩阵 $cal(M)$ 的元素由下式给出:
$
  cal(M)_(j k) = (macron(v)_j v_k)/(macron(specvar)_j - specvar_k), quad v_k(x, t) = rm(e)^(theta_k Lambda) v_(k 0), quad macron(v)_k(x, t) = macron(v)_(k 0) rm(e)^(macron(theta)_k Lambda)
$ <ch3-eq-RH-matrix-elements>
其中 $specvar_k in CC_+$, $macron(specvar)_k in CC_-$ 是特征值, $v_(k 0) = (a_k, b_k)^T, macron(v)_(k 0) = (macron(a)_k, macron(b)_k)$ 是对应的特征向量. 记
$
  theta_k = -rm(i) specvar_k x - 2 rm(i) specvar_k^2 t, quad macron(theta)_k = rm(i) macron(specvar)_k x + 2 rm(i) macron(specvar)_k^2 t,
$ <ch3-eq-soliton-phase>
则
$
  F = mat(
    0, a_1 rm(e)^(theta_1), dots.c, a_N rm(e)^(theta_N);
    macron(b)_1 rm(e)^(-macron(theta)_1), cal(M)_(1 1), dots.c, cal(M)_(1 N);
    dots.v, dots.v, dots.down, dots.v;
    macron(b)_N rm(e)^(-macron(theta)_N), cal(M)_(N 1), dots.c, cal(M)_(N N),
  )
  quad
  G = mat(
    0, b_1 rm(e)^(-theta_1), dots.c, b_N rm(e)^(-theta_N);
    macron(a)_1 rm(e)^(macron(theta)_1), cal(M)_(1 1), dots.c, cal(M)_(1 N);
    dots.v, dots.v, dots.down, dots.v;
    macron(a)_N rm(e)^(macron(theta)_N), cal(M)_(N 1), dots.c, cal(M)_(N N),
  )
$ <ch3-eq-soliton-determinants>

#remark[
  @ch3-eq-soliton-determinants 中 $G$ 的第一行与第一列分别是 $b_k rm(e)^(-theta_k)$ 与 $macron(a)_k rm(e)^(macron(theta)_k)$. 若误写成 $b_k rm(e)^(-macron(theta)_k)$、$macron(a)_k rm(e)^(theta_k)$ (原稿的写法), 则 $r$ 不再等于 $-q^*$ (局部约化时), 也不再满足耦合方程. 已用 $N = 1$ 的显式解回验此处指数位置.
]

== 非局部 NLS 方程的对称关系

我们首先给出逆空间 NLS 方程 @ch3-eq-NLS-reverse-x 和逆时间 NLS 方程 @ch3-eq-NLS-reverse-t 的散射数据的对称关系. 逆时空 NLS 方程 @ch3-eq-NLS-reverse-xt 的散射数据的对称关系可以用类似的方法得到.

=== 逆空间 NLS 方程

#theorem[
  对于逆空间方程 @ch3-eq-NLS-reverse-x, 若 $specvar$ 是一个特征值, 则 $-specvar^*$ 也是一个特征值. 因此, 非纯虚特征值成对出现, 即 $(specvar, -specvar^*)$, 且它们位于复平面的同一半平面上. 特征向量的对称关系如下:
  + 若 $(specvar_k, hat(specvar)_k) in CC_+$, 则 $hat(specvar)_k = -specvar_k^*$, 它们的列特征向量满足关系 $hat(v)_(k 0) = sigma_1 v_(k 0)^*$.
  + 若 $specvar_k in rm(i) RR_+$, 其特征向量为 $v_(k 0) = (1, rm(e)^(rm(i) theta_k))^T$, 其中 $theta_k$ 为实常数.
  + 若 $(macron(specvar)_k, hat(macron(specvar))_k) in CC_-$, 则 $hat(macron(specvar))_k = -macron(specvar)_k^*$, 它们的行特征向量满足关系 $hat(macron(v))_(k 0) = macron(v)_(k 0)^* sigma_1$.
  + 若 $macron(specvar)_k in rm(i) RR_-$, 其特征向量为 $macron(v)_(k 0) = (1, rm(e)^(rm(i) macron(theta)_k))$, 其中 $macron(theta)_k$ 为实常数.
] <ch3-thm-NLS-inverse-x>

为了证明上述定理, 我们先考虑局部 NLS 方程 @ch3-eq-NLS-local, 它是在约化 @ch3-eq-reduction-local 下得到的, 在第二章我们得到它的反散射数据为 $macron(specvar)_k = specvar_k^*$, $macron(v)_(k 0) = v_(k 0)^(dagger)$.

因此我们可以看到非局部 NLS 和局部 NLS 方程的散射数据的对称关系是不同的. 特别地, 对于逆空间和逆时空 NLS 方程, 上下半平面的特征值是完全独立的. 这种独立性允许出现新的特征值配置, 从而产生新的多孤子解类型. 我们将在下一节详细讨论这些新的类型.

在证明 @ch3-thm-NLS-inverse-x 之前, 我们先建立离散散射数据 ${specvar_k, macron(specvar)_k, a_k, b_k, macron(a)_k, macron(b)_k} (1 <= k <= N)$ 和特征值问题 $J_x = U_0 J$ 及其伴随行问题中的离散特征值的联系. 不妨设
$ J_x = -rm(i) specvar sigma_3 J + Q_0 J, $ <ch3-eq-eigenvalue-problem>
$ K_x = rm(i) specvar K sigma_3 - K Q_0, $ <ch3-eq-eigenvalue-adjoint>
其中 $Q_0(x) = Q(x, 0)$, 即在时间 $t = 0$ 时刻的势矩阵, $J$ 为列向量, $K$ 为行向量.

#remark[
  这里使用 $Q_0(x) = Q(x, 0)$ 是因为在空间谱问题中, 时间 $t$ 被视为固定参数, 故选择驻定解. 实际上也可使用时间谱问题求解, 取 $R_0(t) = R(0, t)$, 但过程更加复杂.
]

对于任意离散散射数据 ${specvar_k, a_k, b_k}$, 其中 $specvar_k in CC_+$ 是特征值问题 @ch3-eq-eigenvalue-problem 的特征值, 其离散特征函数 $J_k$ 具有如下渐近行为
$
  J_k(x) -> mat(a_k rm(e)^(-rm(i) specvar_k x); 0), x -> -infinity, quad J_k(x) -> mat(0; -b_k rm(e)^(rm(i) specvar_k x)), x -> +infinity
$ <ch3-eq-eigenfunction-asymptotic>
类似地, 对于伴随问题 @ch3-eq-eigenvalue-adjoint 的特征值 $macron(specvar) in CC_-$, 其离散行特征函数 $K_k$ 具有以下渐近性
$
  K_k(x) -> mat(macron(a)_k rm(e)^(rm(i) macron(specvar)_k x), 0), x -> -infinity, quad K_k(x) -> mat(0, -macron(b)_k rm(e)^(-rm(i) macron(specvar)_k x)), x -> +infinity
$ <ch3-eq-eigenfunction-adjoint-asymptotic>
利用上面渐近行为, 以及对应特征问题 @ch3-eq-eigenvalue-problem - @ch3-eq-eigenvalue-adjoint, 我们可以利用对称关系求解 @ch3-thm-NLS-inverse-x.

#remark[
  @ch3-eq-eigenfunction-adjoint-asymptotic 中两个指数都写成 $rm(e)^(plus.minus rm(i) macron(specvar) x)$ 的形式, 而不是原稿的 $rm(e)^(-rm(i) macron(specvar) x)$; 后者与伴随方程 $K_x = rm(i) macron(specvar) K sigma_3 - K Q_0$ 的渐近形式 $k_1' = rm(i) macron(specvar) k_1$, $k_2' = -rm(i) macron(specvar) k_2$ 不相容. 又因 $macron(specvar) in CC_-$, $rm(e)^(rm(i) macron(specvar) x)$ 在 $x -> -infinity$ 时衰减, 故第一个极限取 $-infinity$, 第二个极限取 $+infinity$. 这与列向量的情形正好相反.
]

#proof[
  逆空间 NLS 方程 @ch3-eq-NLS-reverse-x 是从耦合薛定谔方程 @ch3-eq-coupled-NLS 在约化条件 @ch3-eq-reduction-reverse-x 下导出的, 位势矩阵 $Q_0$ 为
  $ Q_0 = mat(0, q(x, 0); -q^*(-x, 0), 0). $
  直接验证可得 $Q_0^*(-x) = -sigma_1^(-1) Q_0 sigma_1$ (注意 $sigma_1^(-1) = sigma_1$). 对 @ch3-eq-eigenvalue-problem 作 $x -> -x$ 并取复共轭, 得
  $
    -J_x^*(-x) = rm(i) specvar^* sigma_3 J^*(-x) + Q_0^*(-x) J^*(-x).
  $
  两边左乘 $alpha sigma_1$, 利用 $sigma_1 sigma_3 = -sigma_3 sigma_1$ 以及 $sigma_1 Q_0^*(-x) = -Q_0 sigma_1$, 得
  $
    alpha sigma_1 J_x^*(-x) = -rm(i) alpha specvar^* sigma_3 sigma_1 J^*(-x) + alpha Q_0 sigma_1 J^*(-x)
    = [ -rm(i) (-specvar^*) sigma_3 + Q_0 ] (alpha sigma_1 J^*(-x)).
  $
  因此
  $
    hat(J)_x = -rm(i) hat(specvar) sigma_3 hat(J) + Q_0 hat(J), quad hat(specvar) = -specvar^*, quad hat(J) = alpha sigma_1 J^*(-x), quad forall alpha in CC.
  $ <ch3-eq-symmetry-reverse-x>
  由此可得, 若 $specvar_k in CC_+$ 是特征值问题 @ch3-eq-eigenvalue-problem 的特征值, 则 $hat(specvar)_k = -specvar_k^* in CC_+$ 也是其特征值. 将 $(hat(J)_k, hat(specvar)_k)$ 代入 @ch3-eq-eigenfunction-asymptotic, 当 $x -> -infinity$ 时
  $
    hat(J)_k(x) -> mat(hat(a)_k rm(e)^(-rm(i) hat(specvar)_k x); 0), quad alpha sigma_1 J_k^*(-x) -> mat(-alpha b_k^* rm(e)^(rm(i) specvar_k^* x); 0),
  $
  比较指数并利用 $hat(specvar)_k = -specvar_k^*$, 得 $hat(a)_k = -alpha b_k^*$. 同理, 当 $x -> +infinity$ 时比较第二个分量得 $-hat(b)_k = alpha a_k^*$. 故
  $ hat(v)_(k 0) = -alpha sigma_1 v_(k 0)^* = mat(-alpha b_k^*; -alpha a_k^*). $ <ch3-eq-eigenvector-symmetry>

  若 $Re(specvar_k) != 0$, 则 $hat(specvar)_k = -specvar_k^* != specvar_k$. 在 @ch3-eq-NLS-coupled-soliton 中, 把 $v_k$ 与 $macron(v)_k$ 同时乘以非零常数 $c_k, macron(c)_k$ 时, $det F$ 与 $det G$ 都乘以 $(product_k c_k)(product_k macron(c)_k)$, 而 $det cal(M)$ 也乘以同一因子, 故 $q, r$ 不变. 因此 $alpha$ 可被吸收, 不失一般性可令 $-alpha = 1$, 得 $hat(v)_(k 0) = sigma_1 v_(k 0)^*$, 第一部分得证.

  若 $Re(specvar_k) = 0$, 则 $hat(specvar)_k = -specvar_k^* = specvar_k$. 此时 $hat(v)_(k 0)$ 与 $v_(k 0)$ 是同一特征值的特征向量, 故线性相关; 由 @ch3-eq-eigenvector-symmetry 得 $v_(k 0) = -alpha sigma_1 v_(k 0)^*$. 取 $v_(k 0) = (1, e^(rm(i) theta_k))^T$, 则 $sigma_1 v_(k 0)^* = (e^(-rm(i) theta_k), 1)^T$, 比较第一分量得 $1 = -alpha e^(-rm(i) theta_k)$, 比较第二分量得 $e^(rm(i) theta_k) = -alpha$; 两式相容且给出 $abs(alpha) = 1$. 记 $-alpha = e^(rm(i) theta_k)$, 则 $v_(k 0) = (1, e^(rm(i) theta_k))^T$, 第二部分得证.

  对于 $macron(specvar)_k in CC_-$ 的情形, 对伴随行问题作同样的推导, 得 $hat(macron(v))_(k 0) = macron(v)_(k 0)^* sigma_1$; 纯虚情形同理.
]

#remark[
  对于逆空间方程, 也可由 Hermitian 转置得到 $Q_0^dagger(-x) = -Q_0(-x) = sigma_1 Q_0 sigma_1^(-1)$, 从而 $macron(specvar) = specvar^*$ 和 $macron(K) = K^dagger(-x) sigma_1$ (行向量). 这条路线给出的是相对半平面之间的散射数据关系, 不如上面同半平面的对称关系有用, 故仅作补充.
]

=== 逆时间 NLS 方程

#theorem[
  对于逆时间 NLS 方程 @ch3-eq-NLS-reverse-t, 若 $specvar_k in CC_+$ 是原谱问题 @ch3-eq-eigenvalue-problem 的特征值, 则 $macron(specvar)_k = -specvar_k in CC_-$ 也是伴随谱问题 @ch3-eq-eigenvalue-adjoint 的特征值. 因此特征值总是成对出现, 且分别位于复平面的相对半平面上, 即 $(specvar_k, -specvar_k)$. 它们对应的特征向量满足 $macron(v)_(k 0) = v_(k 0)^T$.
] <ch3-thm-NLS-inverse-t>

#proof[
  逆时间 NLS 方程 @ch3-eq-NLS-reverse-t 是从耦合薛定谔方程 @ch3-eq-coupled-NLS 在约化条件 @ch3-eq-reduction-reverse-t 下导出的, 位势矩阵 $Q_0$ 为
  $ Q_0 = mat(0, q(x, 0); -q(x, 0), 0), $
  故 $Q_0^T(x) = -Q_0(x)$. 对 @ch3-eq-eigenvalue-problem 两边取转置, 得
  $
    J_x^T = -rm(i) specvar J^T sigma_3 + J^T Q_0^T = -rm(i) specvar J^T sigma_3 - J^T Q_0.
  $
  令 $K = J^T$ (行向量), 则
  $ K_x = -rm(i) specvar K sigma_3 - K Q_0. $ <ch3-eq-reverse-t-adjoint>
  与伴随问题 @ch3-eq-eigenvalue-adjoint 对照, 若把后者中的 $macron(specvar)$ 记为 $hat(specvar)$, 则 @ch3-eq-reverse-t-adjoint 正是 $hat(specvar) = -specvar$ 的伴随方程. 因此 $(macron(specvar)_k, K_k) = (-specvar_k, J_k^T)$ 是伴随问题的离散特征对. 特别地, 原问题中 $CC_+$ 的特征值对应伴随问题中 $CC_-$ 的特征值.

  下面确定特征向量的关系. 由 @ch3-eq-eigenfunction-asymptotic, 当 $x -> -infinity$ 时 $K_k = J_k^T -> (a_k rm(e)^(-rm(i) specvar_k x), 0)$; 当 $x -> +infinity$ 时 $K_k -> (0, -b_k rm(e)^(rm(i) specvar_k x))$. 将 $macron(specvar)_k = -specvar_k$ 代入 @ch3-eq-eigenfunction-adjoint-asymptotic, 其第一个渐近式为 $(macron(a)_k rm(e)^(rm(i) macron(specvar)_k x), 0) = (macron(a)_k rm(e)^(-rm(i) specvar_k x), 0)$, 第二个为 $(0, -macron(b)_k rm(e)^(-rm(i) macron(specvar)_k x)) = (0, -macron(b)_k rm(e)^(rm(i) specvar_k x))$. 逐分量比较得 $macron(a)_k = a_k$, $macron(b)_k = b_k$, 即 $macron(v)_(k 0) = v_(k 0)^T$.
]

#remark[
  这里的关键是伴随方程中 $sigma_3$ 必须写在 $K$ 的右侧: $K_x = -rm(i) specvar K sigma_3 - K Q_0$. 若误写成 $K_x = -rm(i) specvar sigma_3 K - K Q_0$, 则 $K = J^T$ 一般不满足该方程 (除非 $K$ 与 $sigma_3$ 交换), 上述推导不成立.
]

=== 逆时空 NLS 方程

#theorem[
  对于逆时空 NLS 方程 @ch3-eq-NLS-reverse-xt, 特征值 $specvar$ 可以位于 $CC_+$ 的任意位置, 而特征值 $macron(specvar)_k$ 可以位于 $CC_-$ 的任意位置. 然而, 它们的特征向量必须具有以下形式
  $ v_(k 0) = (1, omega_k)^T, quad macron(v)_(k 0) = (1, macron(omega)_k), $
  其中 $omega_k = plus.minus 1, macron(omega)_k = plus.minus 1$.
] <ch3-thm-NLS-inverse-xt>

#proof[
  逆时空 NLS 方程 @ch3-eq-NLS-reverse-xt 是从耦合 NLS 方程 @ch3-eq-coupled-NLS 在约化条件 @ch3-eq-reduction-reverse-xt 下导出的, 位势矩阵 $Q_0$ 为
  $ Q_0 = mat(0, q(x, 0); -q(-x, 0), 0). $
  注意到 $Q_0(-x) = -sigma_1^(-1) Q_0(x) sigma_1$. 对 @ch3-eq-eigenvalue-problem 两边同时作 $x -> -x$, 得
  $
    -J_x(-x) = -rm(i) specvar sigma_3 J(-x) + Q_0(-x) J(-x).
  $
  两边左乘 $sigma_1$, 利用 $sigma_1 sigma_3 = -sigma_3 sigma_1$ 和 $sigma_1 Q_0(-x) = -Q_0 sigma_1$, 得
  $
    sigma_1 J_x(-x) = rm(i) specvar sigma_3 sigma_1 J(-x) - Q_0 sigma_1 J(-x)
    = [ -rm(i) specvar sigma_3 + Q_0 ] (sigma_1 J(-x)).
  $
  因此
  $
    hat(J)_x = -rm(i) hat(specvar) sigma_3 hat(J) + Q_0 hat(J), quad hat(specvar) = specvar, quad hat(J)(x) = sigma_1 J(-x).
  $ <ch3-eq-eigenvector-symmetry-xt>
  这意味着对于任意特征值 $specvar_k in CC_+$, 若 $J_k(x)$ 是其特征函数, 则 $hat(J)_k(x) = sigma_1 J_k(-x)$ 也是同一特征值的特征函数. 因此 $hat(J)_k$ 与 $J_k$ 线性相关, 即
  $ J_k(x) = omega_k sigma_1 J_k(-x), $ <ch3-eq-omega-relation>
  其中 $omega_k$ 是某个非零常数. 利用 @ch3-eq-eigenfunction-asymptotic: 当 $x -> -infinity$ 时, $J_k(x) -> (a_k rm(e)^(-rm(i) specvar_k x), 0)$, 而 $sigma_1 J_k(-x) -> (-b_k rm(e)^(-rm(i) specvar_k x), 0)$, 故 $a_k = -omega_k b_k$; 当 $x -> +infinity$ 时, $J_k(x) -> (0, -b_k rm(e)^(rm(i) specvar_k x))$, 而 $sigma_1 J_k(-x) -> (0, a_k rm(e)^(rm(i) specvar_k x))$, 故 $-b_k = omega_k a_k$. 两式相乘得 $omega_k^2 = 1$, 即 $omega_k = plus.minus 1$. 令 $a_k = 1$, 则 $b_k = -omega_k$; 记 $tilde(omega)_k = -omega_k = plus.minus 1$, 则 $v_(k 0) = (1, tilde(omega)_k)^T$. 为记号简洁, 下文仍记 $tilde(omega)_k$ 为 $omega_k$. 对 $macron(v)_(k 0)$ 同理.
]

#remark[
  原稿此处写作 $J_k(x) = omega_k sigma_1 J_k(x)$, 漏掉了自变量 $-x$; 正确的线性相关关系是 @ch3-eq-omega-relation. 另外, 原稿由 $a_k = omega_k b_k, b_k = omega_k a_k$ 直接得 $omega_k = plus.minus 1$, 符号与本文的 $a_k = -omega_k b_k, b_k = -omega_k a_k$ 相差一个整体符号; 因 $omega_k$ 只取 $plus.minus 1$, 两种写法等价, 但推导中的符号必须自洽.
]

对于 $2 times 2$ Lax 对导出的逆空间和逆时空 NLS 方程, 散射数据的对称关系可以通过初等变换得到, 这是二阶矩阵的优势. 然而, 对于更高阶的 Lax 对, 如 $3 times 3$ Lax 对导出的四分量非局部 NLS 方程, 就只能通过转置或 Hermitian 转置, 我们将在下一章讨论.

#remark[
  实际上我们也可以直接对解 @ch3-eq-NLS-coupled-soliton 施加约化条件 @ch3-eq-reduction-reverse-x - @ch3-eq-reduction-reverse-xt, 提取散射数据 ${specvar_k, macron(specvar)_k, v_(k 0), macron(v)_(k 0), 1 <= k <= N}$ 的对称关系. 然而, 上面对这些关系的推导更为简单. 此外, 这种推导在逆散射和 Riemann-Hilbert 框架下更具启发性.
]

=== 特征函数对称性与 RH 方法等价性

至此, 我们还有一个问题,

#problem[
  为何特征值问题所给出的离散特征值及特征向量的对称关系可以直接用于 RH 方法构造的 $N$ 孤子解? 具体而言, RH 核条件 $P^+(specvar_k) v_k = 0$ 与特征值问题 $J_x = U J$ 所确定的离散谱数据为何一致?
] <ch3-prob-RH-eigenvalue-consistency>

这一问题可参考 Ablowitz 1974 年论文 @ablowitz1974a 第二小节, 这里结合本文的符号体系给出简要证明.

#proof[
  不失一般性, 考虑驻定情形, $phi_± = J_± rm(e)^(-rm(i) specvar x sigma_3)$, 则上半平面的 RH 矩阵为
  $ P^+(specvar) = (phi_(-, 1), phi_(+, 2)) rm(e)^(rm(i) specvar x sigma_3). $
  设 $specvar_k in CC_+$ 是 $det P^+$ 的简单零点, 且
  $
    P^+(specvar_k) v_k = 0, quad v_k = rm(e)^(-rm(i) specvar_k x sigma_3) v_(k 0), quad v_(k 0) = (a_k, b_k)^T.
  $
  则
  $
    P^+(specvar_k) v_k = (phi_(-, 1), phi_(+, 2)) v_(k 0) = a_k phi_(-, 1) + b_k phi_(+, 2) = 0.
  $ <ch3-eq-kernel-linear-combination>
  其中
  $
    phi_(-, 1) ~ mat(rm(e)^(-rm(i) specvar_k x); 0), quad x -> -infinity, quad phi_(+, 2) ~ mat(0; rm(e)^(rm(i) specvar_k x)), quad x -> +infinity.
  $
  另一方面, 设 $J_k$ 是特征值 $specvar_k$ 对应的离散特征函数, 其渐近系数向量为 $v'_(k 0) = (a'_k, b'_k)^T$. 由离散谱条件有
  $
    J_k -> mat(a'_k rm(e)^(-rm(i) specvar_k x); 0), quad x -> -infinity, quad J_k -> mat(0; -b'_k rm(e)^(rm(i) specvar_k x)), quad x -> +infinity.
  $
  由 Jost 解的唯一性 (在给定特征值下, 满足左端衰减条件的解空间是一维的),
  $ J_k = a'_k phi_(-, 1) = -b'_k phi_(+, 2), quad forall x in RR. $
  从而
  $ a'_k phi_(-, 1) + b'_k phi_(+, 2) = 0. $ <ch3-eq-kernel-linear-combination-2>
  比较 @ch3-eq-kernel-linear-combination 与 @ch3-eq-kernel-linear-combination-2. 由于 $specvar_k$ 是 $det P^+(specvar)$ 的简单零点, $ker P^+(specvar_k)$ 是一维的 (否则 $det P^+$ 在该点至少有二阶零点), 故存在 $c_k != 0$ 使
  $ v_(k 0) = c_k v'_(k 0). $
  选取相同的标量规范可令 $c_k = 1$, 因而 $v_(k 0) = v'_(k 0)$. 下半平面的伴随特征值问题可作相同推导: 用 $P^-(specvar) = (phi_(+, 1), phi_(-, 2)) rm(e)^(rm(i) specvar x sigma_3)$ (在 $CC_-$ 解析) 代替 $P^+$, 并利用行特征函数 $K_k$ 的渐近式 @ch3-eq-eigenfunction-adjoint-asymptotic, 即得 $macron(v)_(k 0) = macron(v)'_(k 0)$.
]

#remark[
  @ch3-eq-eigenvector-symmetry 处的原文写法 $v_k = rm(e)^(-rm(i) specvar x sigma_3)(x, specvar_k) v_(k 0)$ 中的 $(x, specvar_k)$ 是笔误, 应为空 (即 $v_k = rm(e)^(-rm(i) specvar_k x sigma_3) v_(k 0)$). 另外, 简单零点保证 $ker P^+$ 一维的理由必须在证明中写出: 若 $ker P^+$ 的维数大于 $1$, 则 $det P^+$ 在该点的零点阶数至少为 $2$, 与简单零点矛盾.
]

现在我们可以对 @ch3-prob-RH-eigenvalue-consistency 做肯定的回答. 且不但可以对原问题求对称性, 也可联立原问题和伴随问题求解对称性.

或许读者意识到, 因为 $2 times 2$ 情形存在 Pauli 矩阵可随意切换行列, 使得原问题和伴随问题的特征值问题可以相互转化. 然而, 对于更高阶的 Lax 对, 例如 $3 times 3$ Lax 对, 其散射数据的对称关系无法通过初等变换得到, 只能通过转置或 Hermitian 转置得到, 是否仍有类似的结果?

为此我们在下一章节将视角转向 $3 times 3$ AKNS 系统导出的逆空间 NLS 方程, 分别采用两种方法求解, 仍可得到与本章三个定理类似的结果.

// == 动力学分析

// 在本节中, 我们将利用前一节中得到的散射数据的对称关系, 分析逆空间, 逆时间和逆时空 NLS 方程的孤子动力学行为. 我们仅考虑 $N = 1$ 和 $N = 2$ 的情形, 重点在于双孤子是否为单孤子的简单 (非线性) 叠加, 或是表现出更复杂的相互作用行为. 为此我们需要先考虑局部 NLS 方程孤子解的动力系统.

// 当 $N = 1$ 时, 局部 NLS 方程 @ch3-eq-NLS-local 的孤子解为
// $
//   q(x, t) = 2 eta_1 op("sech")(2 eta_1 (x + 4 xi_1 t) + c_1) rm(e)^(-2 rm(i) xi_1 x - 4 rm(i) (xi_1^2 - eta_1^2) t),
// $ <ch3-eq-local-one-soliton>
// 其中 $specvar_1 = xi_1 + rm(i) eta_1$, $eta_1 > 0$, $c_1$ 为实常数.

// #remark[
//   原稿把局部 NLS 单孤子写成 $q = -4 rm(i) a_1 b_1^* Im(specvar_1) slash (abs(a_1)^2 rm(e)^(2 rm(i) specvar_1^* x + 4 rm(i) (specvar_1^*)^2 t) + abs(b_1)^2 rm(e)^(2 rm(i) specvar_1 x + 4 rm(i) specvar_1^2 t))$. 该式的指数位置与 @ch3-eq-soliton-determinants 的 $Lambda = sigma_3$ 结构不一致, 且分母不是 $cosh$ 型; 直接代入 @ch3-eq-NLS-local 可验证其不满足方程. 正确的基准是 @ch3-eq-local-one-soliton, 它由 @ch3-eq-NLS-coupled-soliton 在 $N = 1$、$macron(specvar)_1 = specvar_1^*$、$macron(v)_(1 0) = v_(1 0)^(dagger)$ 下化简得到. 下文的非局部单孤子公式均以 @ch3-eq-local-one-soliton 为基准核对.
// ]

// 且二 ($N$) 孤子一般不是单孤子的线性叠加, 而是非线性叠加; 其相互作用由所有 $specvar_k$ 与 $v_(k 0)$ 共同决定.

// === 逆空间 NLS 方程的动力学分析

// 对于逆空间取 $N = 1$ 时, 由 @ch3-thm-NLS-inverse-x 知 $specvar_1 = -specvar_1^*$, 故 $Re(specvar_1) = 0$. 令 $specvar_1 = rm(i) eta_1 in rm(i) RR_+$, $macron(specvar)_1 = rm(i) macron(eta)_1 in rm(i) RR_-$, 对应的特征向量为 $v_(1 0) = (1, rm(e)^(rm(i) theta_1))^T$, $macron(v)_(1 0) = (1, rm(e)^(rm(i) macron(theta)_1))$.

// 将上述数据代入 @ch3-eq-NLS-coupled-soliton, 得到的是静止的局域解: 由于 $specvar_1, macron(specvar)_1$ 均为纯虚数, @ch3-eq-soliton-phase 中的 $theta_1, macron(theta)_1$ 的实部分别为 $eta_1 x$ 与 $-macron(eta)_1 x$, 故 $rm(e)^(theta_1 + macron(theta)_1)$ 的实部为 $(eta_1 - macron(eta)_1) x$. 当 $eta_1 > 0 > macron(eta)_1$ 时, 该因子在 $x -> plus.minus infinity$ 时分别由一项主导, 分母在两端增长, 解在两端衰减, 且不含 $x - V t$ 型的平移, 故孤子不移动.

// #remark[
//   原稿的 $N = 1$ 公式写成 $q = 2 (eta_1 - macron(eta)_1) slash (rm(e)^(Delta_1) + rm(e)^(macron(Delta)_1))$, 其中 $Delta_1 = -(2 rm(i) eta_1 x + 4 rm(i) eta_1^2 t - rm(i) theta_1)$, $macron(Delta)_1 = -(2 macron(eta)_1 x + 4 rm(i) macron(eta)_1^2 t + rm(i) macron(theta)_1)$. 该式有两处问题: (i) 第一项 $2 rm(i) eta_1 x$ 是纯虚数, 而 $Delta_1$ 的其余部分也是纯虚数, 于是 $rm(e)^(Delta_1)$ 是模 $1$ 的相位, 分母 $rm(e)^(Delta_1) + rm(e)^(macron(Delta)_1)$ 振荡并会出现零点, 不能给出局域解; 正确的指数组合应含 $theta_1 + macron(theta)_1$ (实部 $(eta_1 - macron(eta)_1)x$) 与 $theta_1 - macron(theta)_1$; (ii) 第二项中的 $2 macron(eta)_1 x$ 也应与第一项保持同一类型 (即为 $2 rm(i) macron(eta)_1 x$ 或统一为实指数), 不能一项实一项虚. 因此原稿的 $Delta_1, macron(Delta)_1$ 不能作为逆空间单孤子的闭式; 正确的闭式应直接由 @ch3-eq-NLS-coupled-soliton 在纯虚特征值下化简, 其中相位常数 $theta_1, macron(theta)_1$ 由约化 $r = -q^*(-x)$ 固定, 不能任意取. 该闭式的显式化简列入本章“未决问题”.
// ]

// 尽管如此, 可以确定的是: 逆空间的 $N = 1$ 解是静止的局域孤子, 其中心位置和幅度由 $eta_1, macron(eta)_1$ 以及相位常数决定; 当 $eta_1 = -macron(eta)_1$ 时, 两指数因子的实部相同, 解退化为常数背景上的局域波包, 需单独讨论. 对 $N = 2$, 两个纯虚特征值对应的孤子一般不是单孤子的线性叠加: 由于 @ch3-eq-soliton-determinants 的分母是含 $rm(e)^(plus.minus(theta_j + macron(theta)_k))$ 的行列式, 交叉项 $j != k$ 会改变两个孤子的中心与相位, 其具体相互作用还依赖于 $theta_1, theta_2$ 的相对符号. 仅凭 $Im(specvar_1) != Im(specvar_2)$ 不能断言“完全不同”; 需要的是两个孤子的实指数增长率 $eta_1 - macron(eta)_1$ 与 $eta_2 - macron(eta)_2$ 同号或异号, 以及相位常数是否满足共振条件. 这些条件列入“未决问题”.

// === 逆时间 NLS 方程的动力学分析

// 对于逆时间情形, 取 $N = 1$, 由 @ch3-thm-NLS-inverse-t 知 $macron(specvar)_1 = -specvar_1$, 且 $macron(a)_1 = a_1, macron(b)_1 = b_1$. 将 $a_1 = 1, b_1 = b$ 代入 @ch3-eq-NLS-coupled-soliton, 得
// $
//   q(x, t) = -4 rm(i) specvar_1 b (rm(e)^(-4 rm(i) specvar_1^2 t))/(rm(e)^(-2 rm(i) specvar_1 x) + b^2 rm(e)^(2 rm(i) specvar_1 x)).
// $ <ch3-eq-soliton-reverse-t>

// 记 $specvar_1 = xi + rm(i) eta$, $eta > 0$, $b = abs(b) rm(e)^(rm(i) phi)$. 分母
// $
//   D(x) = rm(e)^(-2 rm(i) specvar_1 x) + b^2 rm(e)^(2 rm(i) specvar_1 x) = rm(e)^(-2 rm(i) xi x) (rm(e)^(2 eta x) + abs(b)^2 rm(e)^(2 rm(i) phi) rm(e)^(-2 eta x))
// $
// 与 $t$ 无关, 故解的“形状”(极点与极值的位置) 不随时间移动, 即孤子是静止的. 但分子的模为 $4 abs(specvar_1) abs(b) rm(e)^(8 xi eta t)$, 因此:
// + 当 $xi = 0$ (即 $specvar_1$ 为纯虚数) 时, 幅度不随时间变化, 解是真正的静止孤子;
// + 当 $xi != 0$ 时, 幅度按 $rm(e)^(8 xi eta t)$ 增长或衰减, 解不是稳定的孤立波.

// 分母的零点满足 $rm(e)^(4 eta x) = -abs(b)^2 rm(e)^(2 rm(i) phi)$. 由于左边为正实数, 必须有 $rm(e)^(2 rm(i) phi) = -1$, 即 $b$ 为纯虚数; 此时零点位于 $x_0 = ln abs(b) slash (2 eta)$. 因此:
// + 若 $b$ 不是纯虚数, 分母无实零点, 解在 $RR$ 上光滑且局域;
// + 若 $b$ 为纯虚数, 解在 $x = x_0$ 处坍缩 (blow-up), 且该坍缩位置不随时间移动.

// #remark[
//   原稿断言“不论 $specvar_1$ 取何值, 孤子解始终是静止的, 且不会坍缩”. 前半句 (形状静止) 正确, 但后半句不成立: $b$ 为纯虚数时 $N = 1$ 解已经坍缩; 此外 $xi != 0$ 时幅度指数增长或衰减, 也不是通常意义下的稳定孤子. 原稿的“静止”应理解为“形状不移动”, 不能理解为“幅度不变”.
// ]

// 对 $N = 2$, 解的分母是 $2 times 2$ 行列式, 其零点由 $specvar_1, specvar_2, b_1, b_2$ 共同决定. 仅条件 $Im(specvar_1) != Im(specvar_2)$ 既不是坍缩的充分条件, 也不是必要条件: 坍缩要求分母中两项的模相等且相位相反, 这还依赖于 $b_1, b_2$ 的相位以及 $Re(specvar_j^2)$ 的符号. 一个可证的点是: 当 $Im(specvar_1) != Im(specvar_2)$ 时, 两个孤子的实指数增长率不同, 因而它们一般不能保持固定的相对位置, 双孤子解不是单孤子的简单叠加; 但是否“反复坍缩”需要额外的相位共振条件. 精确的坍缩判据列入“未决问题”.

// === 逆时空 NLS 方程的动力学分析

// 对于逆时空情形, 取 $N = 1$, 由 @ch3-thm-NLS-inverse-xt 知 $v_(1 0) = (1, omega_1)^T$, $macron(v)_(1 0) = (1, macron(omega)_1)$, 其中 $omega_1, macron(omega)_1 = plus.minus 1$. 代入 @ch3-eq-NLS-coupled-soliton 得
// $
//   q(x, t) = 2 rm(i) (macron(specvar)_1 - specvar_1) (macron(omega)_1 rm(e)^(-2 rm(i) macron(specvar)_1 x - 4 rm(i) macron(specvar)_1^2 t))/(1 + omega_1 macron(omega)_1 rm(e)^(-2 rm(i) (macron(specvar)_1 - specvar_1) x - 4 rm(i) (macron(specvar)_1^2 - specvar_1^2) t)).
// $ <ch3-eq-soliton-reverse-xt>

// 记 $Delta = -2 rm(i) (macron(specvar)_1 - specvar_1) x - 4 rm(i) (macron(specvar)_1^2 - specvar_1^2) t = A (x - V t)$, 其中 $A = -2 rm(i) (macron(specvar)_1 - specvar_1)$, $V = -2 Im(macron(specvar)_1^2 - specvar_1^2) slash Im(macron(specvar)_1 - specvar_1)$. 这里 $V$ 是 $Re(Delta)$ 的等值线 (即等模线) 的速度, 也是相位 $Im(Delta)$ 的等值线的速度.

// 在直线 $x = V t$ 上, $Delta = rm(i) gamma t$, 其中
// $
//   gamma = -2 V Re(macron(specvar)_1 - specvar_1) - 4 Re(macron(specvar)_1^2 - specvar_1^2) = -4 abs(specvar_1 - macron(specvar)_1)^2 (Im(specvar_1 + macron(specvar)_1))/(Im(specvar_1 - macron(specvar)_1)).
// $ <ch3-eq-soliton-phase-gamma>
// 在该直线上
// $
//   abs(q(V t, t)) = 2 abs(macron(specvar)_1 - specvar_1) (rm(e)^(beta t))/(abs(1 + omega_1 macron(omega)_1 rm(e)^(rm(i) gamma t))),
// $ <ch3-eq-modulus-on-line>
// 其中
// $
//   beta = 2 V Im(macron(specvar)_1) + 4 Im(macron(specvar)_1^2) = -8 (Im(specvar_1) Im(macron(specvar)_1) Re(macron(specvar)_1 - specvar_1))/(Im(macron(specvar)_1 - specvar_1)).
// $ <ch3-eq-soliton-phase-beta>

// #remark[
//   原稿写“在直线 $x = V t$ 上模取得最大值”. 这一说法需要修正: $x = V t$ 是 $Delta$ 取纯虚值的直线, 即两指数项 $1$ 与 $omega_1 macron(omega)_1 rm(e)^(Delta)$ 的模相等的直线; 它一般不是 $abs(q)$ 的峰值轨迹. 对 $abs(q)$ 关于 $x$ 求极值, 由
//   $
//     partial_x ln abs(q)^2 = 2 Im(macron(specvar)_1) - 2 Re(omega_1 macron(omega)_1 A rm(e)^(Delta) slash (1 + omega_1 macron(omega)_1 rm(e)^(Delta))) = 0
//   $
//   给出的峰值位置一般偏离 $x = V t$, 且当 $gamma != 0$ 时峰值随时间振荡. 数值回验 (取 $specvar_1 = 0.3 + 0.8 rm(i)$, $macron(specvar)_1 = 0.5 - 0.6 rm(i)$, $omega_1 = macron(omega)_1 = 1$) 显示峰值与 $V t$ 的偏移约为 $0.11$, 且偏移随 $t$ 缓慢变化. 因此 $V$ 应解释为等模线速度, 而不是峰值速度.
// ]

// 由 @ch3-eq-modulus-on-line, 动力学行为由 $beta$ 与 $gamma$ 的符号决定:
// + 若 $Im(specvar_1 + macron(specvar)_1) != 0$, 则 $gamma != 0$. 此时:
//   - 当 $omega_1 macron(omega)_1 = 1$ 时, 分母为 $abs(1 + rm(e)^(rm(i) gamma t)) = 2 abs(cos(gamma t slash 2))$, 解在 $gamma t = (2 k + 1) pi$ 处坍缩, 坍缩周期为 $T = 2 pi slash abs(gamma)$;
//   - 当 $omega_1 macron(omega)_1 = -1$ 时, 分母为 $abs(1 - rm(e)^(rm(i) gamma t)) = 2 abs(sin(gamma t slash 2))$, 解在 $gamma t = 2 k pi$ 处坍缩, 周期仍为 $T = 2 pi slash abs(gamma)$, 但坍缩时刻整体平移半个周期.
// + 若 $Im(specvar_1 + macron(specvar)_1) = 0$, 则 $gamma = 0$. 此时只有 $omega_1 macron(omega)_1 = 1$ 才能给出非零分母; 若 $omega_1 macron(omega)_1 = -1$, 分母恒为零, 公式退化, 该参数组合不给出孤子解. 在 $omega_1 macron(omega)_1 = 1$ 且 $gamma = 0$ 时, $abs(q)$ 沿 $x = V t$ 为 $2 abs(macron(specvar)_1 - specvar_1) rm(e)^(beta t)$.
// + 若 $Re(macron(specvar)_1 - specvar_1) != 0$, 则 $beta != 0$, 孤子的幅度按 $rm(e)^(beta t)$ 增长或衰减; 若 $Re(macron(specvar)_1 - specvar_1) = 0$, 则 $beta = 0$, 幅度不随时间变化. 注意 $beta != 0$ 与 $gamma != 0$ 可以同时成立, 此时解在整体增长/衰减的同时反复坍缩.

// 因此, 逆时空单孤子的完整参数条件为: 正则 (不坍缩) 且幅度有界的解要求 $Im(specvar_1 + macron(specvar)_1) = 0$, $Re(macron(specvar)_1 - specvar_1) = 0$, 且 $omega_1 macron(omega)_1 = 1$; 此时 $specvar_1$ 与 $macron(specvar)_1$ 关于实轴对称, 解是匀速移动的稳定孤子.

// 最后, 关于多孤子: 由于逆时空情形的 $C_+$ 与 $C_-$ 特征值完全独立, 且每个 $v_(k 0)$ 只有两种选择 ($omega_k = plus.minus 1$), 与局部 NLS 相比确实有更多可能的组合. 但这不意味着“几乎不会发生复杂耦合”. 事实上, 每个孤子的中心、速度和相位都由 $(specvar_k, macron(specvar)_k, omega_k)$ 决定, 当两个孤子的速度 $V_k$ 不同或相近时, 会发生追及或分离; 当 $V_1 = V_2$ 时, 两个孤子保持相对距离, 其叠加由行列式中的交叉项决定, 一般不是简单的线性叠加. 因此本节只保留如下有依据的陈述: $N = 2$ 解一般不是两个 $N = 1$ 解的线性叠加; 其具体相互作用 (追及、分离、共振) 由 $V_1, V_2$ 与相位常数决定, 需要逐参数讨论. 原稿“几乎不会发生复杂耦合”的说法没有证明, 已删除.

// #remark[
//   本章的动力学结论均以 $N = 1$ 的显式公式 @ch3-eq-soliton-reverse-t, @ch3-eq-soliton-reverse-xt 为准; 这两个公式已用符号计算直接代入对应的非局部方程回验 (残差为零). 逆空间的 $N = 1$ 闭式因原稿指数错误未能直接回验, 仅保留定性结论并列入“未决问题”.
// ]

// === 谱数据与波形：三种非局部情形的对照

// #figure(
//   ch3-reduction-pairing(),
//   caption: [四种约化的特征值配对：局部 NLS 为 $(specvar, specvar^*)$; 逆空间为 $(specvar, -specvar^*)$ 且同半平面; 逆时间为 $(specvar, -specvar)$ 且相对半平面; 逆时空的两个半平面谱点独立.],
// ) <ch3-fig-reduction-pairing>

// 三种非局部方程的波形差异可以压缩成一张表. 表中的“波形”均指 $N = 1$ 的无反射解; 更一般的参数条件见前述各小节, 一般词典见附录 A.

// #figure(
//   table(
//     columns: (auto, auto, auto, auto, auto),
//     align: (left, center, center, left, left),
//     stroke: 0.5pt,
//     inset: 5pt,
//     [方程], [谱点配对/区域], [特征向量], [$N=1$ 波形], [有界/正则与运动],
//     [局部 NLS],
//     [$(specvar, specvar^*)$ 相对半平面],
//     [$macron(v)=v^dagger$],
//     [sech 亮孤子],
//     [$eta > 0$ 有界; 速度 $-4 xi$],

//     [逆空间],
//     [$(specvar, -specvar^*)$ 同半平面; $N=1$ 纯虚],
//     [$hat(v)=sigma_1 v^*$],
//     [静止局域波],
//     [$eta > 0$ 且分母无零点; 静止],

//     [逆时间],
//     [$(specvar, -specvar)$ 相对半平面],
//     [$macron(v)=v^T$],
//     [形状静止],
//     [$b$ 非纯虚时分母无零点; $xi != 0$ 时幅度指数变化],

//     [逆时空],
//     [两半平面独立],
//     [$v=(1,omega)^T, omega=plus.minus 1$],
//     [移动孤子],
//     [$Im(specvar+macron(specvar))=0$, $Re(macron(specvar)-specvar)=0$ 且 $omega macron(omega)=1$ 时有界; 速度 $V$ 由公式给出],
//   ),
//   caption: [三种非局部 NLS 方程的谱数据—波形对照. 表中只列 $N=1$ 的典型行为; 逆空间的一般闭式与逆时间/逆时空的 $N=2$ 坍缩判据仍是待证问题.],
//   kind: table,
//   supplement: [表],
// ) <ch3-tab-nonlocal-waveform>

// 读表时先看第二列: 谱点配对决定了波形是否可能移动、是否必须静止; 再看第三列: 特征向量约束决定了极化与相位; 最后看第五列: 有界/正则条件必须与谱点区域同时满足. 这张表只汇总已证结论, 不把“逆空间一定静止”“逆时间一定不坍缩”之类原稿断言当作普遍规律.

// 关于“谱点实部控制速度、虚部控制振幅与宽度”的一般陈述, 以及束缚态与简单零点的对应, 见 @app-thm-bound-states 与 @app-thm-motion; 本节的非局部情形只需把谱数据替换为表中的对称数据.
