#import "/styles/lib.typ": *

= 利用 RH 对称性求解非局部 NLS 方程

本章节我们考虑非局部 NLS 方程的三种逆问题, 主要参考杨建科老师的文章 @YANG2019328. 在正式开始之前, 我们需要先介绍耦合方程(coupled equations) 和非局部方程(nonlocal equations) 的定义.

#definition[耦合方程][
  若一系统由两个或多个相互依赖的场函数组成，例如
  $ rm(i) q_t + q_(x x) - 2 q^2 r = 0, quad rm(i) r_t - r_(x x) - 2 r^2 q = 0, $
  其中 $q(x, t)$ 与 $r(x, t)$ 为彼此耦合的复函数，则称该系统为一组耦合方程.
]

#definition[非局部方程][
  若方程中某个场函数在空间或时间反演后仍与原场发生耦合, 如 $r(x, t) = sigma q(epsilon_1 x, epsilon_2 t)$ 或 $sigma q^*(epsilon_1 x, epsilon_2 t)$, 其中 $epsilon_i = pm 1$, 且不同时为 $1$, $sigma = pm 1$, 且则所得单个方程称为非局部方程.
]

== 非局部 NLS 方程及其约化

考虑非局部 NLS 方程
$ rm(i) q_t + q_(x x) - 2 q^2 r = 0, quad rm(i) r_t - r_(x x) - 2 r^2 q = 0, $ <ch3-eq-coupled-NLS>
其中 $r(x, t)$ 为 $q(x, t)$ 的某种约化形式. 考曲率方程可得如下四种约化,
$ r(x, t) = -q^*(x, t), $ <ch3-eq-local-NLS-reduction>
$ r(x, t) = -q^*(-x, t), $ <ch3-eq-reverse-x-NLS-reduction>
$ r(x, t) = -q(x, -t), $ <ch3-eq-reverse-t-NLS-reduction>
$ r(x, t) = -q(-x, -t), $ <ch3-eq-reverse-x-t-NLS-reduction>
分别带入上面约化, 我们得到局部 NLS 方程
$ rm(i) q_t(x, t) + q_(x x)(x, t) + 2 q^2(x, t) q^*(x, t) = 0, $ <ch3-eq-local-NLS>
逆空间 NLS 方程
$ rm(i) q_t(x, t) + q_(x x)(x, t) + 2 q^2(x, t) q^*(-x, t) = 0, $ <ch3-eq-reverse-x-NLS>
逆时间 NLS 方程
$ rm(i) q_t(x, t) + q_(x x)(x, t) + 2 q^2(x, t) q^*(x, -t) = 0, $ <ch3-eq-reverse-t-NLS>
和逆时空 NLS 方程
$ rm(i) q_t(x, t) + q_(x x)(x, t) + 2 q^2(x, t) q^*(-x, -t) = 0. $ <ch3-eq-reverse-x-t-NLS>

== 耦合 NLS 方程的 N 孤子解

我们推导反空间, 反时间和反时空 NLS 方程 @ch3-eq-reverse-x-NLS - @ch3-eq-reverse-x-t-NLS 的 N 孤子解的基本思路是承认这些方程是耦合NLS @ch3-eq-coupled-NLS 的约化形式. 为此我们只需利用 RH 方法先求出耦合 NLS 方程 $N$ 孤子解的形式, 然后对 Lax 对施加对应的约化条件, 则可得到对应的非局部 NLS 方程的 $N$ 孤子解. 具体地, 我们考虑耦合 NLS 方程 @ch3-eq-coupled-NLS, 其 Lax 对为:

$
  Y_x & = M Y = rm(i) specvar sigma_3 + Q, \
  Y_t & = N Y = -2 rm(i) specvar^2 sigma_3 + R,
$
其中 $R = -2 rm(i) specvar^2 sigma_3 + 2 specvar Q - rm(i) (Q^2 + Q_x) sigma_3$
$ Q = mat(0, q(x, t); r(x, t), 0), $
利用 RH 方法, 我们得到耦合 NLS 方程 @ch3-eq-coupled-NLS 的 N 孤子解可以显式地写为
$ q(x, t) = -2 rm(i) (det F)/(det M), quad r(x, t) = 2 rm(i) (det G)/(det M) $ <ch3-eq-soliton-coupled-NLS>
其中 $M$ 是一个 $N times N$ 矩阵, $F, G$ 是 $(N+1) times (N+1)$ 矩阵. 矩阵 $M$ 的元素 $M_(j k)$ 由下式给出:
$
  M_(j k) = (macron(v)_j v_k)/(macron(specvar)_j - specvar_k), quad v_k(x, t) = rm(e)^(theta_k Lambda) v_(k 0), quad macron(v)_k(x, t) = macron(v)_(k 0) rm(e)^(macron(theta)_k Lambda)
$
其中 $specvar_k in CC_+$, $macron(specvar)_k in CC_-$ 是特征值, $v_(k 0) = (a_k, b_k)^T, macron(v)_(k 0) = (macron(a)_k, macron(b)_k)$ 是对应的特征向量, 若记 $theta_k = -rm(i) specvar_k x - 2 rm(i) specvar_k^2 t$, $macron(theta)_k = rm(i) macron(specvar)_k x + 2 rm(i) macron(specvar)_k^2 t$, 则
$
  F = mat(
    0, a_1 rm(e)^(theta_1), dots.c, a_N rm(e)^(theta_N);
    macron(b)_1 rm(e)^(-macron(theta)_1), M_(1 1), dots.c, M_(1 N);
    dots.v, dots.v, dots.down, dots.v;
    macron(b)_N rm(e)^(-macron(theta)_N), M_(N 1), dots.c, M_(N N);
  )
  quad
  G = mat(
    0, b_1 rm(e)^(-macron(theta)_1), dots.c, b_N rm(e)^(-macron(theta)_N);
    macron(a)_1 rm(e)^(theta_1), M_(1 1), dots.c, M_(1 N);
    dots.v, dots.v, dots.down, dots.v;
    macron(a)_N rm(e)^(theta_N), M_(N 1), dots.c, M_(N N);
  )
$

== 非局部 NLS 方程的对称关系

我们首先给出逆空间 NLS 方程 @ch3-eq-reverse-x-NLS 和逆时间 NLS 方程 @ch3-eq-reverse-t-NLS 的散射数据的对称关系. 逆时空 NLS 方程 @ch3-eq-reverse-x-t-NLS 的散射数据的对称关系可以用类似的方法得到.

=== 逆空间 NLS 方程

#theorem[
  对于逆空间方程 @ch3-eq-reverse-x-NLS, 若 $specvar$ 是一个特征值, 则 $-specvar^*$ 也是一个特征值. 因此, 非纯虚特征值成对出现, 即 $(specvar, -specvar^*)$, 且它们位于复平面的同一半平面上. 特征向量的对称关系如下:
  + 若 $(specvar_k, hat(specvar)_k) in CC_+$, 则 $hat(specvar)_k = -specvar_k^*$, 它们的列特征向量满足关系 $hat(v)_(k 0) = sigma_1 v_(k 0)^*$.
  + 若 $specvar_k in i RR_+$, 其特征向量为 $v_(k 0) = (1, e^(rm(i) theta_k))^T$, 其中 $theta_k$ 为实常数.
  + 若 $(macron(specvar)_k, hat(macron(specvar))_k) in CC_-$, 则 $hat(macron(specvar))_k = -macron(specvar)_k^*$, 它们的行特征向量满足关系 $hat(macron(v))_(k 0) = macron(v)_(k 0)^* sigma_1$.
  + 若 $macron(specvar)_k in i RR_-$, 其特征向量为 $macron(v)_(k 0) = (1, e^(rm(i) macron(theta)_k))$, 其中 $macron(theta)_k$ 为实常数.
] <thm:NLS-inverse-x>

为了证明上述定理, 我们先考虑局部 NLS 方程 @ch3-eq-local-NLS, 它是在约化 @ch3-eq-local-NLS-reduction 下得到的, 在第二章我们得到它的反散射数据为 $macron(specvar)_k = specvar_k^*$, $macron(v)_(k 0) = v_(k 0)^(* T)$.

因此我们可以看到非局部 NLS 和局部 NLS 方程的散射数据的对称关系是不同的. 特别地, 对于逆空间和逆时空 NLS 方程, 上下半平面的特征值是完全独立的. 这种独立性允许出现新的特征值配置, 从而产生新的多孤子解类型. 我们将在下一节详细讨论这些新的类型.

在证明 @thm:NLS-inverse-x 之前, 我们先建立离散散射数据 ${specvar_k, macron(specvar)_k, a_k, b_k, macron(a)_k, macron(b)_k} (1 <= k <= N)$ 和特征值问题 $Y_x = M Y$ 及其伴随问题 $K_x = -K M$ 中的离散特征值的联系, 不妨设
$ Y_x = rm(i) specvar sigma_3 Y + Q_0 Y, $ <ch3-eq-reverse-x-NLS-eigenvalue>
$ K_x = -rm(i) specvar sigma_3 K - K Q_0 $ <ch3-eq-reverse-x-NLS-adjoint-eigenvalue>
其中 $Q_0(x) = Q(x, 0)$, 即在时间 $t = 0$ 时刻的势矩阵.

#remark[
  这里使用 $Q_0(x) = Q(x, 0)$ 是因为在空间谱问题中, 时间 $t$ 被视为固定参数, 故选择驻定解. 实际上也可使用时间谱问题求解, 取 $R_0(t) = R(0, t)$, 但过程更加复杂.
]

对于任意离散散射数据 ${specvar_k, a_k, b_k}$, 其中 $specvar in CC_+$ 是特征值问题 @ch3-eq-reverse-x-NLS-eigenvalue 的特征值, 其离散特征函数 $Y_k$ 具有如下渐近行为
$
  Y_k(x) -> mat(delim: "[", a_k rm(e)^(-rm(i) specvar_k x); 0), x -> -infinity, quad Y_k(x) -> mat(delim: "[", 0; -b_k rm(e)^(rm(i) specvar_k x)), x -> +infinity
$ <ch3-eq-large-x-asymptotics-of-reverse-x-NLS-eigenfunction>
类似地, 对于伴随问题 @ch3-eq-reverse-x-NLS-adjoint-eigenvalue 的特征值 $macron(specvar) in CC_-$, 离散特征函数 $K_k$ 具有以下渐近性
$
  K_k(x) -> mat(delim: "[", macron(a)_k rm(e)^(-rm(i) macron(specvar)_k x), 0), x -> -infinity, quad K_k(x) -> mat(delim: "[", 0, -macron(b)_k rm(e)^(-rm(i) macron(specvar)_k x)), x -> +infinity
$ <ch3-eq-large-x-asymptotics-of-reverse-x-NLS-adjoint-eigenfunction>
利用上面渐近行为, 以及对应特征问题 @ch3-eq-reverse-x-NLS-eigenvalue - @ch3-eq-reverse-x-NLS-adjoint-eigenvalue, 我们可以利用对称关系求解 @thm:NLS-inverse-x.

#proof[
  逆空间 NLS 方程 @ch3-eq-reverse-x-NLS 是从耦合薛定谔方程 @ch3-eq-coupled-NLS 在约化条件 @ch3-eq-reverse-x-NLS-reduction 下导出的, 位势矩阵 $Q_0$ 为
  $ Q_0 = mat(0, q(x, 0); -q^*(-x, 0), 0) $
  明显地, 我们有 $Q_0^*(-x) = -sigma_1^(-1) Q_0 sigma_1$, 故
  $
    Y_x = rm(i) specvar sigma_3 Y + Q_0 Y & ==> -Y_x(-x) = rm(i) specvar sigma_3 Y(-x) + Q_0(-x) Y(-x) \
    & ==> -Y_(-x)^*(-x) = -rm(i) specvar^* sigma_3 Y^*(-x) + Q_0^*(-x) Y^*(-x) \
    & ==> -alpha sigma_1 Y_(-x)^*(-x) = -rm(i) alpha sigma_1 specvar^* sigma_3 Y^*(-x) - alpha sigma_1 (sigma_1^(-1) Q_0 sigma_1) Y^*(-x) \
    & ==> alpha sigma_1 Y_(-x)^*(-x) = alpha [rm(i) (-specvar^*) sigma_3 Y^*(-x) + Q_0] sigma_1 Y^*(-x)
  $
  则 $hat(Y)_x = rm(i) hat(specvar) sigma_3 hat(Y) + Q hat(Y)$, 其中
  $ hat(specvar) = -specvar^*, quad hat(Y) = alpha sigma_1 Y^*(-x), quad forall alpha in CC $ <symmetry-reverse-x>
  由此可得, 若 $specvar_k in CC_+$ 是特征值问题 @ch3-eq-reverse-x-NLS-eigenvalue 的特征值, 则 $hat(specvar)_k = -specvar_k^* in CC_+$ 也是其特征值. 另外将 $(hat(Y)_k, hat(specvar)_k)$ 带入 @ch3-eq-large-x-asymptotics-of-reverse-x-NLS-eigenfunction 可得 $x -> -infinity$ 时
  $
    hat(Y)_k(x) -> mat(hat(a)_k rm(e)^(-rm(i) hat(specvar)_k x); 0), quad alpha sigma_1 Y_k(-x) -> mat(-alpha b_k^* rm(e)^(rm(i) specvar_k^* x); 0), ==> hat(a)_k = -alpha b_k^*
  $
  类似的可得 $-hat(b)_k = alpha a_k^*$, 故有
  $ hat(v)_(k 0) = -alpha sigma_1 v_(k 0)^* = mat(-alpha b_k^*; -alpha a_k^*) $ <ch3-eq-reverse-x-NLS-eigenvector>

  若 $op("Re")(specvar_k) != 0 ==> hat(specvar)_k = -specvar_k^* != specvar_k$. 将 $hat(v)_(k 0)$ 带入 @ch3-eq-soliton-coupled-NLS, 则 $-alpha$ 会被消去, 不失一般性, 可令 $-alpha = 1$, 则 $hat(v)_(k 0) = sigma_1 v_(k 0)^*$, 故第一部分得证.

  若 $op("Re")(specvar_k) = 0 ==> hat(specvar)_k = -specvar_k^* = specvar_k$. 则 $hat(v)_(k 0) = v_(k 0)$, 不失一般性, 可将特征向量 $v_(k 0)$ 进行缩放, 令 $a_k = 1$, 将其带入 @ch3-eq-reverse-x-NLS-eigenvector, 则有 $abs(alpha) = 1, v_(k 0) = (1, -alpha)^T$, 记 $-alpha = e^(rm(i) theta_k), theta_k in RR$, 则有 $v_(k 0) = (1, e^(rm(i) theta_k))^T$, 故第二部分得证.

  类似地, 对于 $macron(specvar)_k in CC_-$ 的情形同理可得.
]

#remark[
  注意到对于逆空间方程, 我们有 $Q_0^dagger(-x) = -Q_0(-x) = sigma_1 Q_0 sigma_1^(-1)$, 我们可得到 $macron(specvar) = -specvar^*$ 和 $macron(Y) = sigma_1 Y^dagger(-x)$. 然而, 这种方法得到的是相对半平面之间散射数据的关系, 不如在相同半平面的对称关系更有价值.
]

=== 逆时间 NLS 方程

#theorem[
  对于逆时间 NLS 方程 @ch3-eq-reverse-t-NLS, 若 $specvar_k in CC_+$ 是原谱问题 @ch3-eq-reverse-x-NLS-eigenvalue 的特征值, 则 $macron(specvar)_k = -specvar_k in CC_-$ 也是伴随谱问题 @ch3-eq-reverse-x-NLS-adjoint-eigenvalue 的特征值. 因此特征值总是成对出现, 且分别位于复平面的相对半平面上, 即 $(specvar_k, -specvar_k)$. 它们对应的特征向量满足 $macron(v)_(k 0) = v_(k 0)^T$.
] <thm:NLS-inverse-t>

#proof[
  逆空间 NLS 方程 @ch3-eq-reverse-t-NLS 是从耦合薛定谔方程 @ch3-eq-coupled-NLS 在约化条件 @ch3-eq-reverse-t-NLS-reduction 下导出的, 位势矩阵 $Q_0$ 为
  $ Q_0 = mat(0, q(x, 0); -q(x, 0), 0) $
  注意到 $Q_0^T(x) = -Q_0(x)$, 对 @ch3-eq-reverse-x-NLS-eigenvalue 两边同时取转置, 得
  $
    Y_x = rm(i) specvar sigma_3 Y + ""_0 Y ==> Y_x^T = rm(i) specvar Y^T sigma_3 + Y^T Q_0^T ==> Y_x^T = rm(i) specvar Y^T sigma_3 - Y^T Q_0
  $
  则有 $macron(Y)_x = rm(i) macron(Y) Lambda - Y^T Q_0$, 其中
  $ macron(specvar) = -specvar, quad macron(Y)(x) = Y^T(x) $
  这意味着 $(macron(specvar), macron(Y)(x))$ 满足伴随特征值问题 @ch3-eq-reverse-x-NLS-adjoint-eigenvalue.

  因此若 $specvar_k in CC_+$ 是原谱问题 @ch3-eq-reverse-x-NLS-eigenvalue 的特征值, 则 $macron(specvar)_k = -specvar_k in CC_-$ 也是伴随谱问题 @ch3-eq-reverse-x-NLS-adjoint-eigenvalue 的特征值. 利用特征值的关系和特征函数的渐近行为 @ch3-eq-large-x-asymptotics-of-reverse-x-NLS-eigenfunction - @ch3-eq-large-x-asymptotics-of-reverse-x-NLS-adjoint-eigenfunction, 我们很容易得到 $macron(a)_k = a_k, macron(b)_k = b_k$ 和 $macron(v)_(k 0) = v_(k 0)^T$.
]

=== 逆时空 NLS 方程

#theorem[
  对于逆时空 NLS 方程 @ch3-eq-reverse-x-t-NLS, 特征值 $specvar$ 可以位于 $CC_+$ 的任意位置, 而特征值 $macron(specvar)_k$ 可以位于 $CC_-$ 的任意位置. 然而, 它们的特征向量必须具有以下形式
  $ v_(k 0) = (1, omega_k)^T, quad macron(v)_(k 0) = (1, macron(omega)_k) $
  其中 $omega_k = pm 1, macron(omega)_k = pm 1$
] <thm:NLS-inverse-x-t>

#proof[
  逆时空 NLS 方程 @ch3-eq-reverse-x-t-NLS 是从耦合NLS 方程 @ch3-eq-coupled-NLS 在约化条件 @ch3-eq-reverse-x-t-NLS-reduction 下导出的, 位势矩阵 $Q_0$ 为
  $ Q_0 = mat(0, q(x, 0); -q(-x, 0), 0) $
  注意到 $Q_0(-x) = -sigma_1^(-1) Q_0(x) sigma_1$, 则对 @ch3-eq-reverse-x-NLS-eigenvalue 两边同时取 $x -> -x$, 得
  $
    Y_x = rm(i) specvar sigma_3 Y + Q_0 Y
    & ==> -Y_x(-x) = rm(i) specvar sigma_3 Y(-x) + Q_0(-x) Y(-x) \
    & ==> -sigma_1 Y_x(-x) = rm(i) specvar sigma_1 sigma_3 Y(-x) - sigma_1 Q_0(-x) Y(-x) \
    & ==> sigma_1 Y_x(-x) = [rm(i) specvar sigma_3 + Q_0(-x)] sigma_1 Y(-x)
  $
  则有 $hat(Y)_x(x) = rm(i) hat(specvar) sigma_3 hat(Y)(x) + Q_0(x) hat(Y)(x)$, 其中
  $ hat(specvar) = specvar, quad hat(Y)(x) = sigma_1 Y(-x) $ <ch3-eq-reverse-x-t-NLS-eigenvector>
  这意味着对于任意特征值 $specvar_k in CC_+$, 若 $Y_k(x)$ 是其特征函数, 则 $hat(Y)_k(x) = sigma_1 Y(-x)$ 也是其特征函数. 因此 $hat(Y)_k$ 和 $Y_k$ 是线性相关的, 即
  $ Y_k(x) = omega_k sigma_1 Y_k(x) $
  其中 $omega_k$ 是某个常数. 利用这个关系和特征函数 $Y_k(x)$ 的渐近行为 @ch3-eq-large-x-asymptotics-of-reverse-x-NLS-eigenfunction, 我们很容易得到 $a_k = omega_k b_k, b_k = omega_k a_k$, 故 $omega_k = pm 1$. 不失一般性, 我们记 $a_k = 1$, 则 $v_(k 0) = (1, omega_k)^T$.
]

对于 $2 times 2$ Lax 对导出的逆空间和逆时空 NLS 方程, 散射数据的对称关系可以通过初等变换得到, 这是二阶矩阵的优势. 然而, 对于更高阶的 Lax 对, 如 $3 times 3$ Lax 对导出的四分量非局部 NLS 方程, 就只能通过转置或 Hermitian 转置, 我们将在下一章讨论.

#remark[
  实际上我们也可以直接解 @ch3-eq-soliton-coupled-NLS 施加约化条件 @ch3-eq-reverse-x-NLS-reduction - @ch3-eq-reverse-x-t-NLS-reduction, 提取散射数据 ${specvar_k, macron(specvar)_k, v_(k 0), macron(v)_(k 0), 1 <= k <= N}$ 的对称关系. 然而, 上面对这些关系的推导更为简单. 此外, 这种推导在逆散射和 Riemann-Hilbert 框架下更具启发性.
]

// 这里需要改为二阶矩阵情形, todo

=== 特征函数对称性与 RH 方法等价性

至此, 我们还有一个问题,

#problem[
  为何特征值问题所给出的离散特征值及特征向量的对称关系可以直接用于 RH 方法构造的 $N$ 孤子解? 具体而言, RH 核条件 $P^+(specvar_k) v_k = 0$ 与特征值问题 $Y_x = M Y$ 所确定的离散谱数据为何一致?
] <ch3-question-RH-and-eigenvalue-problem>

这一问题可参考 Ablowitz 1974 年论文 @ablowitz1974a 第二小节, 这里结合本文的符号体系给出简要证明.

#proof[
  不失一般性, 考虑驻定情形, $phi_± = J_± e^(-rm(i) specvar x sigma_3)$, 则上半平面的 RH 矩阵为
  $ P^+(specvar) = (phi_(-, 1), phi_(+, 2)) e^(rm(i) specvar x sigma_3). $
  设 $specvar_k in CC_+$ 是 $det P^+$ 的简单零点, 且
  $
    P^+(specvar_k) v_k = 0, quad v_k = e^(-rm(i) specvar x sigma_3)(x, specvar_k) v_(k 0), quad v_(k 0) = (a_k, b_k)^T.
  $
  则
  $
    P^+(specvar_k) v_k = (phi_(-, 1), phi_(+, 2)) v_(k 0) = a_k phi_(-, 1) + b_k phi_(+, 2) = 0.
  $ <ch3-eq-reverse-x-phi-linear-combination>
  其中
  $
    phi_(-, 1) ~ mat(rm(e)^(-rm(i) specvar_k x); 0), quad x -> -infinity, quad phi_(+, 2) ~ mat(0; rm(e)^(rm(i) specvar_k x)), quad x -> +infinity.
  $
  另一方面, 设 $Y_k$ 是特征值 $specvar_k$ 对应的离散特征函数, 其渐近系数向量为 $v'_(k 0) = (a'_k, b'_k)^T$. 由离散谱条件有
  $
    Y_k -> mat(a'_k rm(e)^(-rm(i) specvar_k x); 0), quad x -> -infinity, quad Y_k -> mat(0; -b'_k rm(e)^(rm(i) specvar_k x)), quad x -> +infinity.
  $
  由 Jost 解的唯一性,
  $ Y_k = a'_k phi_(-, 1) = -b'_k phi_(+, 2), quad forall x in RR. $
  从而
  $ a'_k phi_(-, 1) + b'_k phi_(+, 2) = 0. $ <ch3-eq-reverse-x-phi-linear-combination-2>
  比较 @ch3-eq-reverse-x-phi-linear-combination 与 @ch3-eq-reverse-x-phi-linear-combination-2, 由于 $specvar_k$ 是简单零点, $ker P^+(specvar_k)$ 为一维空间, 故存在 $c_k != 0$ 使
  $ v_(k 0) = c_k v'_(k 0). $
  选取相同的标量规范可令 $c_k = 1$, 因而 $v_(k 0) = v'_(k 0)$. 下半平面的伴随特征值问题可作相同推导, 得到 $macron(v)_(k 0) = macron(v)'_(k 0)$.
]

现在我们可以对 @ch3-question-RH-and-eigenvalue-problem 做肯定的回答. 且不但可以对原问题求对称性, 也可联立原问题和伴随问题求解对称性.

或许读者意识到, 因为 $2 times 2$ 情形存在Paoli 矩阵可随意切换行列, 使得原问题和伴随问题的特征值问题可以相互转化. 然而, 对于更高阶的 Lax 对, 例如 $3 times 3$ Lax 对, 其散射数据的对称关系无法通过初等变换得到, 只能通过转置或 Hermitian 转置得到, 是否仍有类似的结果?

为此我们在下一章节将视角转向 $3 times 3$ AKSN 系统导出的逆空间 NLS 方程, 分别采用两种方法求解, 仍可得到与本章三个定理类似的结果.

== 动力学分析

在本节中, 我们将利用前一节中得到的散射数据的对称关系, 分析逆空间, 逆时间和逆时空 NLS 方程的孤子动力学行为. 我们仅考虑 $N = 1$ 和 $N = 2$ 的情形, 重点在于双孤子是否为单孤子的简单(非线性)叠加, 或是表现出更复杂的相互作用行为. 为此我们需要先考虑局部 NLS 方程孤子解的动力系统. 当 $N = 1$ 时, 局部 NLS 方程的孤子解为
$
  q(x, t) = -(4 rm(i) a_1 b_1^* op("Im")(specvar_1))/(abs(a_1)^2 e^(2 rm(i) specvar_1^* x + 4 rm(i) (specvar_1^*)^2 t) + abs(b_1)^2 e^(2 rm(i) specvar_1 x + 4 rm(i) specvar_1^2 t))
$
且二 ($N$) 孤子为单孤子的非线性叠加. 下面我们分析逆空间, 逆时间和逆时空 NLS 方程的孤子动力学行为.

=== 逆空间 NLS 方程的动力学分析

对于逆空间取 $N = 1$ 时, 则有 $specvar_1 in rm(i) RR$, 这是因为 $specvar_1 = -specvar_1^* ==> op("Re")(specvar_1) = 0$. 令 $specvar_1 = rm(i) eta_1 in RR_+, macron(specvar)_1 = rm(i) macron(eta)_1 in RR_-$, 对应的特征值为 $v_(1 0) = (1, e^(rm(i) theta_1))^T, macron(v)_(1 0) = (1, e^(rm(i) macron(theta)_1))$, 则孤子解为
$ q(x, t) = 2(eta_1 - macron(eta)_1) 1/(e^(Delta_1) + e^(macron(Delta)_1)) $
其中
$
  Delta_1 = -(2 rm(i) eta_1 x + 4 rm(i) eta_1^2 t - rm(i) theta_1), quad macron(Delta)_1 = -(2 macron(eta)_1 x + 4 rm(i) macron(eta)_1^2 t + rm(i) macron(theta)_1)
$
很容易发现 $Delta_1$ 和 $macron(Delta)_1$ 中的 $theta_1$ 和 $macron(theta)_1$ 符号不同, 这导致二($N$)孤子解与单孤子解的动力系统完全不同, 不为单孤子的非线性叠加. 故其与局部 NLS 方程的孤子解的动力系统完全不同.

=== 逆时间 NLS 方程的动力学分析

对于逆时间情形, 取 $N = 1$, 则有
$
  q(x, t) = -4 rm(i) specvar_1 b_1 (e^(-4 rm(i) specvar_1^2 t))/(e^(-2 rm(i) specvar_1 x) + b_1^2 e^(2 rm(i) specvar_1 x))
$ <ch3-eq-one-soliton-reverse-t-NLS>
可以发现, 不论 $specvar_1$ 取何值, 孤子解始终是静止的, 且不会坍缩. 而 $N = 2$ 时, 若 $op("Im")(specvar_1) != op("Im")(specvar_2)$, 则解会反复坍缩, 所以双孤子解并非单孤子的简单叠加. 这种坍缩现象在局部 NLS 方程中是不存在的, 这说明逆时间 NLS 方程的动力学行为与局部 NLS 方程有本质的不同.

=== 逆时空 NLS 方程的动力学分析

对于逆时空情形, 取 $N = 1$ 时,
$
  q(x, t) = 2 rm(i) (macron(specvar)_1 - specvar_1) (macron(omega)_1 e^(-2 rm(i) macron(specvar)_1 x - 4 rm(i) macron(specvar)_1^2 t))/(1 + omega_1 macron(omega)_1 e^(-2 rm(i) (macron(specvar)_1 - specvar_1) x - 4 rm(i) (macron(specvar)_1^2 - specvar_1^2) t))
$ <ch3-eq-one-soliton-reverse-x-t-NLS>
很容易发现逆时空情形的多孤子解为简单孤子的非线性叠加, 这是因为特征值 $(specvar_k, macron(specvar)_k)$ 是完全独立的, 且对应的特征向量 $v_(k 0) = (1, omega_k)^T, macron(v)_(k 0) = (1, macron(omega)_k)$ 仅有四种可能的组合, 且几乎不会发生复杂耦合, 这限制了孤子间的相互作用.

另外, 这是唯一可以移动的孤子解, 其速度为 $V = -2 op("Im")(macron(specvar)_1^2 - specvar_1^2) slash op("Im")(macron(specvar)_1 - specvar_1)$. 在直线 $x = V t$ 上模取得最大值,
$ abs(q(x, t)) = 2 abs(macron(specvar)_1 - specvar_1) (e^(beta t))/(1 + omega_1 macron(omega)_1 e^(rm(i) gamma t)) $
其中
$
  beta = 2 V op("Im")(macron(specvar)_1) + 4 op("Im")(macron(specvar)_1^2) = -8 (op("Im")(specvar_1) op("Im")(macron(specvar)_1) op("Re")(macron(specvar)_1 - specvar_1))/(op("Im")(macron(specvar)_1 - specvar_1)),
$ <ch3-eq-beta>
$
  gamma = -2 V op("Re")(macron(specvar)_1 - specvar_1) - 4 op("Re")(macron(specvar)_1^2 - specvar_1^2) = -4 abs(specvar_1 - macron(specvar)_1)^2 (op("Im")(specvar_1 + macron(specvar)_1))/(op("Im")(specvar_1 - macron(specvar)_1))
$ <ch3-eq-gamma>
如果 $op("Im")(specvar_1 + macron(specvar)_1) != 0$, 则 $gamma != 0$, 孤子解会反复坍缩, 坍缩周期为 $T = 2 pi / abs(gamma)$. 若 $op("Re")(specvar_1 - macron(specvar)_1) != 0 ==> beta != 0$, 则孤子解会增加或减小, 具体取决于 $beta$ 的正负号. 只有当 $op("Im")(specvar_1 + macron(specvar)_1) = 0$ 时, 孤子解才不会坍缩, 且当 $op("Re")(specvar_1 - macron(specvar)_1) = 0$ 时, 孤子解的幅值保持不变.
