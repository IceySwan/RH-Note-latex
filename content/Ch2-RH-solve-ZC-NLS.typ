#import "/styles/lib.typ": *
#import "/figure/ch2-spectral-plane.typ": ch2-spectral-plane

= RH 方法求解零边界的 NLS 方程 <ch2-chap-ZC-NLS>

本章节我们以聚焦 NLS 方程为例, 介绍 RH 方法求解零边界非线性偏微分方程的基本步骤. 主要参考复旦大学范恩贵老师的讲义 @Fan-RH 的第五章.

== 聚焦 NLS 方程

对于二阶 AKNS 系统, 为表示方便, 我们引入 Pauli 矩阵
$
  sigma_1 = mat(0, 1; 1, 0), quad
  sigma_2 = mat(0, -rm(i); rm(i), 0), quad
  sigma_3 = mat(1, 0; 0, -1)
$
下文如无特别声明, 默认 $sigma_i, (i = 1, 2, 3)$ 表示 Pauli 矩阵.

=== 特征函数

考虑聚焦 NLS 方程
$ rm(i) q_t(x, t) + q_(x x)(x, t) + 2 q(x, t) abs(q(x, t))^2 = 0 $ <ch2-eq-NLS>
满足的初值问题 $q(x, 0) = q_0(x) in cal(S)(RR)$, 其中 $cal(S)(RR)$ 表示 Schwartz 空间.

方程 @ch2-eq-NLS 具有如下矩阵形式的 Lax 对
$ psi_x = -rm(i) z sigma_3 psi + P psi $ <ch2-eq-NLS-Lax-x>
$ psi_t = -2 rm(i) z^2 sigma_3 psi + Q psi $ <ch2-eq-NLS-Lax-t>
其中
$
  P = mat(, q; -q^*,), quad
  Q = mat(rm(i) abs(q)^2, rm(i) q_x; rm(i) q_x^*, -rm(i) abs(q)^2) + 2 z P
$
满足零曲率方程 $U_t - V_x + [U, V] = 0$, 即
$ (P - rm(i) z sigma_3)_t - (Q - 2 rm(i) z^2 sigma_3)_x + [P - rm(i) z sigma_3, Q - 2 rm(i) z^2 sigma_3] = 0 $

#remark[
  这里把 $z$ 视为谱参数. 由于 $P$ 与 $Q$ 都显含 $q$, 零曲率方程对任意 $z$ 成立等价于 $q$ 满足 @ch2-eq-NLS; 反过来, 给定 @ch2-eq-NLS 的解 $q(x, t)$, 其 Lax 对 @ch2-eq-NLS-Lax-x - @ch2-eq-NLS-Lax-t 的相容性条件正是零曲率方程. 本章的出发点是后者: 先用散射理论求解 Lax 对, 再由解的渐近展开重构 $q$.
]

=== 渐近性

由于 $q_0(x) in cal(S)(RR)$, 且 $q(x, t), q_x(x, t) -> 0, (x -> plus.minus infinity)$, 故 $abs(x)$ 足够大时, $P, Q$ 可忽略, 从而 Lax 对 @ch2-eq-NLS-Lax-x - @ch2-eq-NLS-Lax-t 可近似为
$ psi_x ~ -rm(i) z sigma_3 psi, quad psi_t ~ -2 rm(i) z^2 sigma_3 psi $
可得渐近形式的 Jost 解 $psi ~ rm(e)^(-rm(i) theta(z) sigma_3), (x -> plus.minus infinity)$, 其中 $theta(z) = z x + 2 z^2 t$. 下面为表示方便, 不妨记
$ E := rm(e)^(rm(i) theta(z) sigma_3), quad theta(z) = z x + 2 z^2 t, $
做变换 $J(x, t, z) = psi(x, t, z) E$, 则有
$
  E^(-1) = rm(e)^(-rm(i) theta(z) sigma_3), quad J(x, t, z) -> I, quad (x -> plus.minus infinity)
$ <ch2-eq-Jost-normalization>
由 $E_x = rm(i) z sigma_3 E$, $E_t = 2 rm(i) z^2 sigma_3 E$ (注意 $E$ 与 $sigma_3$ 可交换) 可得
$
  J_x = psi_x E + psi E (rm(i) sigma_3 z), quad
  J_t = psi_t E + psi E (2 rm(i) sigma_3 z^2)
$
代入 Lax 对 @ch2-eq-NLS-Lax-x - @ch2-eq-NLS-Lax-t, 并注意 $psi E = J$, 得
$
  J_x & = (P psi - rm(i) z sigma_3 psi) E + psi E (rm(i) sigma_3 z) = P J - rm(i) z sigma_3 J + rm(i) z J sigma_3, \
  J_t & = (Q psi - 2 rm(i) z^2 sigma_3 psi) E + psi E (2 rm(i) sigma_3 z^2) = Q J - 2 rm(i) z^2 sigma_3 J + 2 rm(i) z^2 J sigma_3,
$
即
$ J_x + rm(i) z [sigma_3, J] = P J $ <ch2-eq-Jost-x>
$ J_t + 2 rm(i) z^2 [sigma_3, J] = Q J $ <ch2-eq-Jost-t>
这里符号的选择值得强调: 因 $E = rm(e)^(rm(i) theta sigma_3)$ 而 $theta_x = z$, 变换 $J = psi E$ 恰好把自由方程 $psi_x = -rm(i) z sigma_3 psi$ 的指数因子消去, 剩下的正是交换子项 $rm(i) z [sigma_3, J]$; 若把 $E$ 写成 $rm(e)^(-rm(i) theta sigma_3)$, 则 @ch2-eq-Jost-x 中交换子的符号随之反号, 后面的解析半平面也会整体互换.

记 $hat(sigma)_3 X = [sigma_3, X]$, 并在 @ch2-eq-Jost-x 两边左乘 $E$、右乘 $E^(-1)$:
$
  E J_x E^(-1) + rm(i) z [sigma_3, E J E^(-1)] = E (P J) E^(-1),
$
即 $(hat(E) J)_x = hat(E) (P J)$, 其中 $hat(E) X := E X E^(-1)$. 对 $t$ 同理, 故有 Lax 对的全微分形式
$ rm(d)(hat(E) J) = hat(E) [ (P rm(d) x + Q rm(d) t) J ] $ <ch2-eq-Jost-total-differential>
这里 $hat(E) = rm(e)^(rm(i) theta(z) hat(sigma)_3)$, 且 $hat(E) X = E X E^(-1)$.

为构造规范的 Riemann-Hilbert 问题, 即其解在 $z -> infinity$ 时渐近于单位阵, 现只需证明 $J -> I (z -> infinity)$.

#proof[
  将 $J$ 的每一列在相应的解析半平面内作渐近展开 (由 Volterra 迭代, 各列展开式的系数相同):
  $ J = J^((0)) + 1/z J^((1)) + dots.c = J^((0)) + O(z^(-1)), quad z -> infinity $ <ch2-eq-Jost-taylor>
  其中 $J^((0)), J^((1))$ 与 $z$ 无关, 且展开对 $x in RR$ 一致 (这一点在 @ch2-rem-uniform-expansion 中说明). 将上式代入 @ch2-eq-Jost-x 与 @ch2-eq-Jost-t, 比较 $z$ 的各次幂. $x$ 部分给出
  $
    z^1 &: quad [sigma_3, J^((0))] = 0, \
    z^0 &: quad J_x^((0)) + rm(i) [sigma_3, J^((1))] = P J^((0)), \
    z^(-1) &: quad J_x^((1)) + rm(i) [sigma_3, J^((2))] = P J^((1)),
  $
  $t$ 部分给出
  $
    z^2 &: quad [sigma_3, J^((0))] = 0, \
    z^1 &: quad J_t^((0)) + 2 rm(i) [sigma_3, J^((1))] = 2 P J^((0)), \
    z^0 &: quad J_t^((1)) + 2 rm(i) [sigma_3, J^((2))] = Q_0 J^((0)) + 2 P J^((1)),
  $
  其中 $Q = Q_0 + 2 z P$, $Q_0 = mat(rm(i) abs(q)^2, rm(i) q_x; rm(i) q_x^*, -rm(i) abs(q)^2)$.

  由 $z^1$ 项知 $J^((0))$ 为对角阵, 于是 $J_x^((0))$ 为对角阵, 而 $rm(i)[sigma_3, J^((1))]$ 与 $P J^((0))$ 均为反对角阵. 对 $x$ 部分的 $z^0$ 项取对角元即得
  $ J_x^((0)) = 0, $
  故 $J^((0))$ 为与 $x$ 无关的常对角阵. 再将其代回 $x$ 部分的 $z^0$ 项, 比较 $(1, 2)$ 元素, 得
  $ rm(i) [sigma_3, J^((1))] = P, quad "即" quad 2 rm(i) (J^((1)))_(1 2) = q. $ <ch2-eq-potential-from-J1>
  (这里 $[sigma_3, J^((1))]_(1 2) = 2 (J^((1)))_(1 2)$, 故 $rm(i)[sigma_3, J^((1))]_(1 2) = 2 rm(i) (J^((1)))_(1 2)$.)

  最后确定 $J^((0))$. 由展开 @ch2-eq-Jost-taylor 对 $x$ 一致,
  $
    J^((0)) = lim_(x -> -infinity) lim_(z -> infinity) J(x, t, z) = lim_(z -> infinity) lim_(x -> -infinity) J(x, t, z) = lim_(z -> infinity) I = I,
  $
  其中第二个等号交换了两个极限 (一致收敛保证其合法), 第三个等号用到 @ch2-eq-Jost-normalization. 故 $J -> I (z -> infinity)$.
]

#remark[
  展开 @ch2-eq-Jost-taylor 的合法性. 将 @ch2-eq-Jost-total-differential 沿 $(-infinity, t) -> (x, t)$ 积分 (即下一节的 @ch2-eq-Jost-volterra), 并把核写成 @ch2-eq-Jost-volterra-kernel 的形式. 逐列来看: 对 $y < x$, 第一列对应的因子 $rm(e)^(2 rm(i) z (x - y))$ 在 $Im z >= 0$ 时模长不超过 $1$, 第二列对应的因子 $rm(e)^(-2 rm(i) z (x - y))$ 在 $Im z <= 0$ 时模长不超过 $1$. 于是在各自的半平面内, $J - I$ 的 Neumann 级数在 $|z| >= 1$ 上一致收敛, 且
  $ norm(J - I) <= C abs(z)^(-1), quad z -> infinity, $
  其中 $C$ 只依赖于 $norm(q)_(L^1)$ 而与 $x$ 无关. 把 $J = I + O(z^(-1))$ 代回 Lax 对再比较一次, 即得 $J^((1))$ 的存在性与上述展开; 逐次代入可得任意阶. 因此 @ch2-eq-Jost-taylor 中的 $O(z^(-1))$ 对 $x$ 一致, 上一段交换极限的做法是合法的.
] <ch2-rem-uniform-expansion>

再将 $J^((0)) = I$ 代入 @ch2-eq-potential-from-J1 得
$ q(x, t) = 2 rm(i) (J^((1)))_(1 2) = 2 rm(i) lim_(z -> infinity) (z J)_(1 2) $ <ch2-eq-potential-reconstruct>

#remark[
  上式可将 NLS 方程与特征函数联系起来, 接下来将特征函数与 RH 问题建立联系. 从而 NLS 方程的解可用 RH 问题的解表示, 然后通过 RH 问题反接触 NLS 方程的解, 即
  $ "NLS" harpoons.rtlb "特征函数" harpoons.rtlb "RH 问题" $
]

== 解析性与对称性 <ch2-sec-analytic-symmetry>

由于 @ch2-eq-Jost-total-differential 为全微分形式, 积分与路径无关, 故选择两个特殊路径:
$ (-infinity, t) -> (x, t), quad (+infinity, t) -> (x, t) $
因此可获得 Lax 对 @ch2-eq-Jost-x, @ch2-eq-Jost-t 的两个特征函数.

#proof[
  由 @ch2-eq-Jost-total-differential, 沿 $t$ 不变的方向有 $(hat(E) J)_x = hat(E) (P J)$, 从 $-infinity$ 积分到 $x$:
  $
    hat(E) J |_(-infinity)^x = integral_(-infinity)^x hat(E) (P J) rm(d) y.
  $
  左端为 $E(x) J(x) E(x)^(-1) - I$ (因为 $J -> I, x -> -infinity$ 时 $hat(E) J -> I$), 右端为 $integral_(-infinity)^x E(y) P(y) J(y) E(y)^(-1) rm(d) y$. 左乘 $E(x)^(-1)$、右乘 $E(x)$, 并注意
  $ E(x)^(-1) E(y) = rm(e)^(-rm(i) z (x - y) sigma_3), quad E(y)^(-1) E(x) = rm(e)^(rm(i) z (x - y) sigma_3), $
  即得 $J_-$. 同理从 $+infinity$ 积到 $x$ 可得 $J_+$. 为免符号混淆, 以下所有积分都理解为定向积分, 即 $integral_a^b = -integral_b^a$; 于是
  $
    J_- & = I + integral_(-infinity)^x rm(e)^(-rm(i) z (x - y) sigma_3) P J_- rm(e)^(rm(i) z (x - y) sigma_3) rm(d) y, \
    J_+ & = I + integral_(+infinity)^x rm(e)^(-rm(i) z (x - y) sigma_3) P J_+ rm(e)^(rm(i) z (x - y) sigma_3) rm(d) y.
  $ <ch2-eq-Jost-volterra>
  两个积分号前都是正号: 从 $+infinity$ 积到 $x$ 时, 上限 $x$ 小于下限 $+infinity$, 定向积分本身已经包含了负号, 不需要再补一个 $-$. 若把 @ch2-eq-Jost-volterra 的第二式写成 $I - integral_(+infinity)^x$, 等价于取 $I + integral_x^(+infinity)$, 那将得到不满足 Lax 对的反向传播子.
]

注意 @ch2-eq-Jost-volterra 中 $P$ 的两侧各有一个指数因子, 二者不能省略任何一个: 若只写 $rm(e)^(-rm(i) z (x - y) sigma_3) P J_-$, 则相当于把 $P$ 直接与 $J_-$ 相乘, 得到的是另一个 (不满足 Lax 对的) 积分方程. 由于 $P = mat(, q; -q^*,)$ 为反对角阵, 直接计算得
$ rm(e)^(-rm(i) z (x - y) sigma_3) P rm(e)^(rm(i) z (x - y) sigma_3) = mat(0, q rm(e)^(-2 rm(i) z (x - y)); -q^* rm(e)^(2 rm(i) z (x - y)), 0) $ <ch2-eq-Jost-volterra-kernel>

#remark[
  @ch2-eq-Jost-volterra-kernel 中两个指数因子的符号相反: $(1, 2)$ 元带 $rm(e)^(-2 rm(i) z (x - y))$, $(2, 1)$ 元带 $rm(e)^(2 rm(i) z (x - y))$. 这不是笔误, 而是 $P$ 为反对角阵的直接结果. 正是这个符号差异使 $J_-$ 的两列落在不同的半平面: 第一列的两个分量只需要 $(2, 1)$ 元的因子有界, 第二列只需要 $(1, 2)$ 元的因子有界. 若把两个因子写成同一个符号, 就会把两列的解析半平面互换, 进而把 $P_+$ 的列取反.
]

显然, 其仍具有如下性质
$ J_-, J_+ -> I quad (x -> plus.minus infinity). $
在 $z -> infinity$ 时的渐近性要逐列陈述, 因为两列所在的半平面不同:
$
  J_-^((1)), J_+^((2)) -> (1, 0)^T, (0, 1)^T quad (z -> infinity, z in overline(CC)_+), quad
  J_-^((2)), J_+^((1)) -> (0, 1)^T, (1, 0)^T quad (z -> infinity, z in overline(CC)_-).
$

由于 $psi_- = J_- E^(-1), psi_+ = J_+ E^(-1)$, 为 Lax 对的两个解, 而 Lax 对为一阶齐次线性方程组, 故这两个解线性相关, 即存在与 $x, t$ 无关的矩阵 $S(z)$ 使 $psi_- = psi_+ S$, 等价地
$
  J_-(x, t, z) = J_+(x, t, z) E^(-1) S(z) E, quad
  S(z) = mat(s_(1 1)(z), s_(1 2)(z); s_(2 1)(z), s_(2 2)(z))
$ <ch2-eq-Jost-scattering-relation>
其中矩阵 $S(z)$ 与 $x, t$ 无关, 称为谱函数矩阵 (散射矩阵). 这里 $E$ 必须夹在 $S$ 的两侧而不能移到 $S$ 的同一侧: 由 $psi_- = psi_+ S$ 直接得 $J_- = psi_- E = psi_+ S E = J_+ E^(-1) S E$, 若写成 $J_+ E S E^(-1)$ 则 $S$ 会依赖于 $x, t$, 与"谱函数矩阵与 $x, t$ 无关"矛盾.

再由 $J = psi E$ 可知 $det(J_±) = det(psi_±)$. 又因为 $tr(P - rm(i) z sigma_3) = tr(Q - 2 rm(i) z^2 sigma_3) = 0$, 由 Abel 定理可得
$ det(psi_±)_x = det(psi_±)_t = 0 $
故有 $det(J_±)_x = det(J_±)_t = 0$, 这说明 $det(J_±)$ 与 $x, t$ 无关, 再由渐近性可得
$ det(J_±) = lim_(abs(x) -> infinity) det(J_±) = 1 $ <ch2-eq-Jost-determinant>
故对 @ch2-eq-Jost-scattering-relation 两边取行列式 (注意 $det E = 1$) 有 $det S(z) = 1$.

=== 解析性

下面我们考虑特征函数 $J_-, J_+$ 和谱矩阵 $S(z)$ 的解析性, 记 $J_-$ 的第一二列分别为
$ J_- = mat(J_-^((1 1)), J_-^((1 2)); J_-^((2 1)), J_-^((2 2))) = (J_-^((1)), J_-^((2))) $ <ch2-eq-Jost-columns>
则由积分方程 @ch2-eq-Jost-volterra 与 @ch2-eq-Jost-volterra-kernel 可得如下 Volterra 积分方程. 对 $J_-$ 的第一列,
$
  J_-^((1 1)) & = 1 + integral_(-infinity)^x q J_-^((2 1)) rm(d) y, &
  J_-^((2 1)) & = -integral_(-infinity)^x q^* rm(e)^(2 rm(i) z (x - y)) J_-^((1 1)) rm(d) y,
$ <ch2-eq-Volterra-minus-1>
对 $J_-$ 的第二列,
$
  J_-^((1 2)) & = integral_(-infinity)^x q rm(e)^(-2 rm(i) z (x - y)) J_-^((2 2)) rm(d) y, &
  J_-^((2 2)) & = 1 - integral_(-infinity)^x q^* J_-^((1 2)) rm(d) y.
$ <ch2-eq-Volterra-minus-2>
对 $J_+$ 完全类似, 积分路径换成从 $+infinity$ 到 $x$, 但积分号前仍为正号, 被积函数与 $J_-$ 相同:
$
  J_+^((1 1)) & = 1 + integral_(+infinity)^x q J_+^((2 1)) rm(d) y, &
  J_+^((2 1)) & = -integral_(+infinity)^x q^* rm(e)^(2 rm(i) z (x - y)) J_+^((1 1)) rm(d) y, \
  J_+^((1 2)) & = integral_(+infinity)^x q rm(e)^(-2 rm(i) z (x - y)) J_+^((2 2)) rm(d) y, &
  J_+^((2 2)) & = 1 - integral_(+infinity)^x q^* J_+^((1 2)) rm(d) y.
$ <ch2-eq-Volterra-plus>

#remark[
  上面 Volterra 积分的推导: 考虑到 $rm(e)^(hat(sigma)_3) X = rm(e)^(sigma_3) X rm(e)^(-sigma_3)$, 故有
  $
    J_- & = I + integral_(-infinity)^x rm(e)^(-rm(i) z (x - y) hat(sigma)_3) (P J_-) rm(d) y = I + integral_(-infinity)^x rm(e)^(-rm(i) z (x - y) sigma_3) P rm(e)^(rm(i) z (x - y) sigma_3) J_- rm(d) y \
    & = I + integral_(-infinity)^x mat(, q rm(e)^(-2 rm(i) z (x - y)); -q^* rm(e)^(2 rm(i) z (x - y)),) J_- rm(d) y,
  $
  其中第二个等号把作用在 $P J_-$ 上的算子 $rm(e)^(-rm(i) z (x - y) hat(sigma)_3)$ 写成 $P$ 的左右夹乘, 第三个等号用到 @ch2-eq-Jost-volterra-kernel. 注意 $rm(e)^(rm(i) z (x - y) sigma_3)$ 必须留在 $J_-$ 的左侧 (它与 $J_-$ 不对易), 不能并入 $P$ 或 $J_-$ 之中.
]

对于上面两方程, 由于积分变量 $y$ 满足 $y < x$, 可得
$
  abs(rm(e)^(2 rm(i) z (x - y))) = rm(e)^(-2 (x - y) Im z), quad abs(rm(e)^(-2 rm(i) z (x - y))) = rm(e)^(2 (x - y) Im z).
$
因此当 $q(x) in L^1(RR)$ 时, 通过构造序列与 Neumann 级数, 可得 $J_-^((1)), J_-^((2))$ 分别在 $CC_+, CC_-$ 上解析; 对 $J_+$ 因 $y > x$, 不等号反向, 第一、二列分别在 $CC_-, CC_+$ 上解析. 汇总如下.

#figure(
  table(
    columns: (auto, auto, auto, auto),
    align: (center, center, center, center),
    stroke: 0.5pt,
    inset: 6pt,
    [列], [出现的指数因子], [有界条件], [解析区域],
    [$J_-^((1))$], [$rm(e)^(2 rm(i) z (x - y))$], [$y < x, Im z >= 0$], [$CC_+$],
    [$J_-^((2))$], [$rm(e)^(-2 rm(i) z (x - y))$], [$y < x, Im z <= 0$], [$CC_-$],
    [$J_+^((1))$], [$rm(e)^(2 rm(i) z (x - y))$], [$y > x, Im z <= 0$], [$CC_-$],
    [$J_+^((2))$], [$rm(e)^(-2 rm(i) z (x - y))$], [$y > x, Im z >= 0$], [$CC_+$],
  ),
  caption: [Jost 解各列的指数因子与解析区域. 表中"有界条件"指该指数因子在积分区域上模长不超过 $1$ 的半平面; 由于 Neumann 级数的每一项都由这些因子乘 $q$ 或 $q^*$ 再积分得到, 该条件正是级数一致收敛、从而解解析的充分条件.],
  kind: table,
  supplement: [表],
) <ch2-tab-analyticity>

@ch2-tab-analyticity 的读法是: 只看每一列中出现的那个指数因子, 它在积分区域上有界当且仅当 $z$ 落在所示半平面. 第一列与第二列的因子互为倒数, 故解析区域互为补集; $J_-$ 与 $J_+$ 的积分方向相反, 故同一因子的有界条件也相反. 这解释了为什么 $J_-$ 与 $J_+$ 的"好列"恰好错开: $J_-$ 的第一列与 $J_+$ 的第二列都在 $CC_+$ 解析, 下一节构造 $P_+$ 时正是取这两列.

#proof[
  下证 $J_-^((1))$ 的解析性.

  Step1. 解的存在性: 方程 @ch2-eq-Volterra-minus-1 有如下 Neumann 级数分解
  $
    J_-^((1)) = sum_(n = 0)^infinity c_n(x, z), quad
    c_(n + 1) = integral_(-infinity)^x mat(0, q; -q^* rm(e)^(2 rm(i) z (x - y)), 0) c_n(y, z) rm(d) y,
  $ <ch2-eq-Neumann-series>
  其中 $c_0 = (1, 0)^T$. 其分量形式为
  $
    c_(n + 1)^((1))(x, z) = integral_(-infinity)^x q(y) c_n^((2))(y, z) rm(d) y, quad
    c_(n + 1)^((2))(x, z) = integral_(-infinity)^x rm(e)^(2 rm(i) z (x - y)) p(y) c_n^((1))(y, z) rm(d) y,
  $
  其中 $c_n = (c_n^((1)), c_n^((2)))^T, p = -q^*$. 由 $c_0^((2)) = 0$ 得 $c_(2 n + 1)^((1)) = c_(2 n)^((2)) = 0$, 故上面方程可简化为
  $
    c_(2 n)^((1))(x, z) = integral_(-infinity)^x q(y) c_(2 n - 1)^((2))(y, z) rm(d) y, quad
    c_(2 n + 1)^((2))(x, z) = integral_(-infinity)^x rm(e)^(2 rm(i) z (x - y)) p(y) c_(2 n)^((1))(y, z) rm(d) y.
  $
  对上面方程组进一步简化, 引入如下恒等式
  $
    & 1/j! integral_(-infinity)^x abs(f(xi)) [integral_(-infinity)^xi abs(f(eta)) rm(d) eta]^j rm(d) xi = 1/(j + 1)! integral_(-infinity)^x rm(d)/(rm(d) xi) [integral_(-infinity)^xi abs(f(eta)) rm(d) eta]^(j + 1) rm(d) xi \
    = & 1/(j + 1)! [integral_(-infinity)^x abs(f(xi)) rm(d) xi]^(j + 1) quad (f in L^1(RR)).
  $ <ch2-eq-Neumann-identity>
  利用归纳法可证明当 $Im(z) >= 0$ 时, 有
  $
    abs(c_(2 n + 1)^((2))) <= (u^(n + 1)(x))/(n + 1)! (v^n(x))/n!, quad abs(c_(2 n)^((1))) <= (u^n(x))/n! (v^n(x))/n!,
  $ <ch2-eq-Neumann-estimate>
  其中
  $ u(x) = integral_(-infinity)^x abs(p(y)) rm(d) y, quad v(x) = integral_(-infinity)^x abs(q(y)) rm(d) y. $
  事实上, 当 $Im(z) >= 0$ 且 $y < x$ 时 $abs(rm(e)^(2 rm(i) z (x - y))) <= 1$, 利用 $c_0^((1)) = 1$ 得
  $
    c_1^((2))(x, z) = integral_(-infinity)^x rm(e)^(2 rm(i) z (x - y)) p(y) rm(d) y, quad
    abs(c_1^((2))(x, z)) <= integral_(-infinity)^x abs(p(y)) rm(d) y = u(x),
  $
  以及
  $
    abs(c_2^((1))(x, z)) & <= integral_(-infinity)^x abs(q(y)) abs(c_1^((2))(y, z)) rm(d) y <= integral_(-infinity)^x v'(y) u(y) rm(d) y \
    & = u(x) v(x) - integral_(-infinity)^x u'(y) v(y) rm(d) y <= u(x) v(x),
  $
  这里用到 $u' = abs(p) >= 0, v' = abs(q) >= 0$ 及分部积分. 进而
  $
    abs(c_3^((2))(x, z)) <= integral_(-infinity)^x abs(p) u(y) v(y) rm(d) y = 1/2 u^2(x) v(x) - integral_(-infinity)^x 1/2 u^2(y) v'(y) rm(d) y <= 1/2 u^2(x) v(x).
  $
  设 $n <= l$ 时 @ch2-eq-Neumann-estimate 成立, 则当 $n = l + 1$ 时, 利用 $u, v$ 单调不减 (故 $u(y) <= u(x), v(y) <= v(x)$) 与 @ch2-eq-Neumann-identity 得
  $
    abs(c_(2 l + 2)^((1))) & <= integral_(-infinity)^x abs(q(y)) (u^(l + 1)(y))/(l + 1)! (v^l(y))/l! rm(d) y <= (u^(l + 1)(x))/(l + 1)! integral_(-infinity)^x v'(y) (v^l(y))/l! rm(d) y \
    & = (u^(l + 1)(x))/(l + 1)! (v^(l + 1)(x))/(l + 1)!,
  $
  及
  $
    abs(c_(2 l + 3)^((2))) & <= integral_(-infinity)^x abs(p(y)) (u^(l + 1)(y))/(l + 1)! (v^(l + 1)(y))/(l + 1)! rm(d) y <= (v^(l + 1)(x))/(l + 1)! integral_(-infinity)^x u'(y) (u^(l + 1)(y))/(l + 1)! rm(d) y \
    & = (u^(l + 2)(x))/(l + 2)! (v^(l + 1)(x))/(l + 1)!.
  $
  从而 @ch2-eq-Neumann-estimate 得证. 注意到 $abs(q(x)) = abs(p(x))$, 故 $v(x) = u(x)$, @ch2-eq-Neumann-estimate 可化简为
  $ abs(c_(2 n + 1)^((2))) <= u^(2 n + 1)/(n! (n + 1)!), quad abs(c_(2 n)^((1))) <= u^(2 n)/(n! n!). $
  当 $q in L^1(RR)$ 时 $u(x) <= norm(q)_(L^1)$, 故对 $x in RR$ 一致地有 $sum_n abs(c_n) <= rm(e)^(3 norm(q)_(L^1)) < infinity$, Neumann 级数绝对且一致收敛. 于是 $J_-^((1))$ 在 $Im z > 0$ 上解析, 且在 $Im z >= 0$ 上连续.

  Step2. 解的唯一性: 设 $tilde(J)_-^((1))$ 为方程 @ch2-eq-Volterra-minus-1 的另一个解, 记 $h = J_-^((1)) - tilde(J)_-^((1))$, 则
  $
    h(x, z) = integral_(-infinity)^x mat(0, q; -q^* rm(e)^(2 rm(i) z (x - y)), 0) h(y, z) rm(d) y.
  $
  取 $norm(h)(x) = max(abs(h_1(x)), abs(h_2(x)))$. 当 $Im z >= 0$ 时矩阵中唯一的指数因子 $rm(e)^(2 rm(i) z (x - y))$ 的模不超过 $1$, 故
  $
    norm(h)(x) <= integral_(-infinity)^x abs(q(y)) norm(h)(y) rm(d) y.
  $
  由 Grönwall 不等式得 $norm(h)(x) <= 0$, 即 $h equiv 0$. 故 $J_-^((1))$ 为方程的唯一解. 同理可得 $J_-^((2))$ 的解析性与唯一性.
]

#remark[
  这里用常数 $1$ 就够了: 若取 $norm(h) = max(abs(h_1), abs(h_2))$, 则 $abs((P h)_1) = abs(q h_2) <= abs(q) norm(h)$, $abs((P h)_2) = abs(q^* h_1) <= abs(q) norm(h)$, 再乘上模不超过 $1$ 的对角指数因子即可. 若改用 Euclid 范数, 相应常数是 $sqrt(2)$; 常数取多少不影响 Grönwall 的结论, 只要有限即可.
]

#remark[
  Neumann 估计中 $1/n!$ 的来源. 设 $f in L^1(RR)$, 考虑有序区域 $-infinity < y_1 < dots.c < y_n < x$ 上的 $n$ 重积分
  $
    integral_(-infinity)^x abs(f(y_n)) integral_(-infinity)^(y_n) abs(f(y_(n - 1))) dots.c integral_(-infinity)^(y_2) abs(f(y_1)) rm(d) y_1 dots.c rm(d) y_n.
  $
  被积函数 $product_(i = 1)^n abs(f(y_i))$ 关于 $y_1, dots.c, y_n$ 对称, 而有序区域只占全立方体 $(-infinity, x)^n$ 的 $1/n!$, 故上式等于
  $
    1/n! [integral_(-infinity)^x abs(f(eta)) rm(d) eta]^n.
  $
  这正是 @ch2-eq-Neumann-identity 的 $n$ 重版本: 每做一次"给 $c_n$ 再积一次分"的迭代, 就多出一层有序积分, 从而多出因子 $1/n!$. 这也说明 @ch2-eq-Neumann-estimate 中的阶乘不是凑出来的, 而是有序积分的体积因子.
] <ch2-rem-ordered-integral>

所以可得 $J_-^((1)), J_-^((2))$ 分别在 $CC_+, CC_-$ 上解析. 同理可得 $J_+$ 的第一二列分别在 $CC_-, CC_+$ 上解析. 记作
$ J_+ = mat(J_+^((1 1)), J_+^((1 2)); J_+^((2 1)), J_+^((2 2))) = (J_+^((1)), J_+^((2))) $
由 @ch2-eq-Jost-determinant 可知 $J_-, J_+$ 可逆, 且 $det J_± = 1$, 故逆矩阵为其伴随阵:
$ J_±^(-1) = mat(J_±^((2 2)), -J_±^((1 2)); -J_±^((2 1)), J_±^((1 1))). $ <ch2-eq-Jost-inverse>
(注意 $(1, 2)$ 元是 $-J_±^((1 2))$ 而不是 $-J_±^((2 1))$: 二阶矩阵 $mat(a, b; c, d)$ 的逆在 $det = 1$ 时为 $mat(d, -b; -c, a)$.) 基于 $J_-, J_+$ 的列向量函数的解析性, 可得 $J_-^(-1)$ 的第一、二行分别在 $CC_-, CC_+$ 上解析, $J_+^(-1)$ 的第一、二行分别在 $CC_+, CC_-$ 上解析.

利用 @ch2-eq-Jost-scattering-relation, @ch2-eq-Jost-columns, @ch2-eq-Jost-inverse 可得谱函数 $S(z)$ 的解析性. 由 @ch2-eq-Jost-scattering-relation,
$
  J_+^(-1) J_- = E^(-1) S(z) E = mat(s_(1 1)(z), rm(e)^(-2 rm(i) theta) s_(1 2)(z); rm(e)^(2 rm(i) theta) s_(2 1)(z), s_(2 2)(z)),
$
其中对角元不受 $E$ 的左右夹乘影响, 非对角元各带一个相位因子. 于是
$
  s_(1 1)(z) = (J_+^(-1) J_-)_(1 1), quad s_(2 2)(z) = (J_+^(-1) J_-)_(2 2).
$
可见 $s_(1 1)(z)$ 在 $CC_+$ 解析, $s_(2 2)(z)$ 在 $CC_-$ 解析, $s_(1 2), s_(2 1)$ 在 $CC_+, CC_-$ 均不解析, 但连续到边界.

=== 对称性

#theorem[
  如上构造的特征函数 $J_-, J_+$ 与谱函数 $S(z)$ 具有如下对称性
  $ J_±^dagger(x, t, z^*) = J_±^(-1)(x, t, z), quad S^dagger(z^*) = S^(-1)(z) $ <ch2-eq-Jost-symmetry>
]

#proof[
  由 @ch2-eq-Jost-x 有
  $ J_(±, x)(x, t, z) = -rm(i) z [sigma_3, J_±(x, t, z)] + P J_±(x, t, z). $ <ch2-eq-Jost-x-derivative>
  将 $z$ 替换为 $z^*$, 并在两边同时取 Hermitian 转置. 注意 $P^dagger = -P$, $sigma_3^dagger = sigma_3$, $[sigma_3, J]^dagger = -[sigma_3, J^dagger]$, 得
  $ J_(±, x)^dagger(x, t, z^*) = -rm(i) z [sigma_3, J_±^dagger(x, t, z^*)] - J_±^dagger(x, t, z^*) P. $
  另外对 $J_± J_±^(-1) = I$ 关于 $x$ 求偏导有
  $ J_(±, x) J_±^(-1) + J_± J_(±, x)^(-1) = 0, quad "即" quad J_(±, x)^(-1) = -J_±^(-1) J_(±, x) J_±^(-1). $
  将 @ch2-eq-Jost-x-derivative 代入上式, 并利用 $J_±^(-1)[sigma_3, J_±]J_±^(-1) = -[sigma_3, J_±^(-1)]$, 得
  $ J_(±, x)^(-1) = -rm(i) z [sigma_3, J_±^(-1)] - J_±^(-1) P. $
  比较两式可知 $K = J_±^dagger(z^*)$ 与 $K = J_±^(-1)(z)$ 满足同一个一阶线性方程
  $ K_x + rm(i) z [sigma_3, K] = -K P, $
  且有相同的渐近性
  $ J_±^dagger(x, t, z^*), J_±^(-1)(x, t, z) -> I, quad abs(x) -> infinity. $ <ch2-eq-Jost-hermitian-asymptotic>
  由 Volterra 表示 @ch2-eq-Jost-volterra 得到的解的唯一性 (与 @ch2-eq-Volterra-minus-1 的证明相同), 两者相等, 即 $J_±^dagger(x, t, z^*) = J_±^(-1)(x, t, z)$.

  接下来考虑 $S$ 的对称性. 由 @ch2-eq-Jost-scattering-relation,
  $ S(z) = E J_+^(-1)(z) J_-(z) E^(-1). $
  注意 $E(z)^dagger = rm(e)^(-rm(i) theta(z)^* sigma_3) = E(z^*)^(-1)$, 即 $E(z^*)^dagger = E(z)^(-1)$, 故
  $
    S^dagger(z^*) & = (E(z^*) J_+^(-1)(z^*) J_-(z^*) E(z^*)^(-1))^dagger = E(z) J_-(z)^(-1) J_+(z) E(z)^(-1) \
    & = (E(z) J_+^(-1)(z) J_-(z) E(z)^(-1))^(-1) = S^(-1)(z).
  $
  比较对应元素, 并利用 $S^(-1) = mat(s_(2 2), -s_(1 2); -s_(2 1), s_(1 1))$, 有
  $ s_(1 1)^*(z^*) = s_(2 2)(z), quad s_(1 2)^*(z^*) = -s_(2 1)(z). $ <ch2-eq-scattering-symmetry>
]

== 相关的 RH 问题

=== 规范 RH 问题

基于第 #ref(<ch2-sec-analytic-symmetry>, supplement: none) 节的结论, 我们构造 RH 问题, 引入记号
$ H_1 = mat(1, ; , 0), quad H_2 = mat(0, ; , 1), $
并定义两个矩阵
$
  P_+(x, t, z) & = J_- H_1 + J_+ H_2 = (J_-^((1)), J_+^((2))) = mat(J_-^((1 1)), J_+^((1 2)); J_-^((2 1)), J_+^((2 2))), \
  P_-(x, t, z) & = H_1 J_-^(-1) + H_2 J_+^(-1) = mat(J_-^((2 2)), -J_-^((1 2)); -J_+^((2 1)), J_+^((1 1))).
$ <ch2-eq-RHP-P-definition>
这里 $P_+$ 取 $J_-$ 的第一列与 $J_+$ 的第二列, 二者都在 $CC_+$ 解析; $P_-$ 取 $J_-^(-1)$ 的第一行与 $J_+^(-1)$ 的第二行, 二者都在 $CC_-$ 解析. 列的选择不能随意更换: 若把 $P_+$ 改成 $(J_-^((2)), J_+^((1)))$, 则它的两列分别落在 $CC_-$ 与 $CC_-$, 与 $P_-$ 的解析区域重合, 无法构成跳跃问题. 因此由 $J_±, J_±^(-1)$ 的解析性与渐近性, 直接可得 $P_+$ 在 $CC_+$ 上解析, $P_-$ 在 $CC_-$ 上解析, 且具有如下渐近性
$ P_+ -> I quad (z -> infinity, z in overline(CC)_+), quad P_- -> I quad (z -> infinity, z in overline(CC)_-). $
注意归一化只对 $z -> infinity$ 成立; 对固定的 $z$, $P_±$ 在 $x -> plus.minus infinity$ 时并不趋于 $I$ (由 @ch2-eq-Jost-scattering-relation, $P_+$ 的极限是 $E^(-1) S E$ 的相应列), 因此 RH 问题 @ch2-eq-RHP-analytic - @ch2-eq-RHP-normalization 的归一化条件必须写在 $z = infinity$ 处.
由此可证明如下对称关系.

#theorem[
  $P_+(x, t, z), P_-(x, t, z)$ 具有如下对称性
  $ P_+^dagger(x, t, z^*) = P_-(x, t, z) $ <ch2-eq-RHP-symmetry>
]

#proof[
  利用 @ch2-eq-Jost-hermitian-asymptotic 可得
  $
    P_+^dagger(x, t, z^*) & = (J_-(x, t, z) H_1 + J_+(x, t, z) H_2)^dagger = H_1 J_-^dagger(z^*) + H_2 J_+^dagger(z^*) \
    & = H_1 J_-^(-1)(x, t, z) + H_2 J_+^(-1)(x, t, z) = P_-(x, t, z),
  $
  其中用到 $H_j^dagger = H_j$.
]

#definition[
  概括上面结果, 我们可以得到下面 RH 问题
  $ P_±(x, t, z) in C(CC_±) $ <ch2-eq-RHP-analytic>
  $ P_- P_+ = G(x, t, z), quad z in RR $ <ch2-eq-RHP-jump>
  $ P_± -> I quad z -> infinity $ <ch2-eq-RHP-normalization>
  其中跳跃矩阵为
  $ G(x, t, z) = mat(1, -rm(e)^(-2 rm(i) theta(z)) s_(1 2)(z); rm(e)^(2 rm(i) theta(z)) s_(2 1)(z), 1). $ <ch2-eq-RHP-jump-matrix>
  进一步 NLS 方程的解 $q(x, t)$ 可由 RH 问题的解给出
  $ q(x, t) = 2 rm(i) lim_(z -> infinity) (z P_+)_(1 2) = 2 rm(i) (P_+^((1)))_(1 2), $ <ch2-eq-potential-from-P>
  其中 $P_+ = I + P_+^((1))/z + O(z^(-2))$.
]

#remark[
  跳跃矩阵 @ch2-eq-RHP-jump-matrix 中的两个相位因子方向相反: $(1, 2)$ 元带 $rm(e)^(-2 rm(i) theta)$, $(2, 1)$ 元带 $rm(e)^(2 rm(i) theta)$. 它们不是可以随意约去的整体相位: 二者分别来自 $J_+^(-1)J_- = E^(-1) S E$ 中 $E^(-1)$ 与 $E$ 对 $(1, 2)$、$(2, 1)$ 元的左右夹乘. 若把两个相位写成同一个方向, 跳跃关系在实轴上就不再成立 (可直接用 $P_±$ 的定义逐元素验证).
]

#proof[
  先证跳跃关系. 由 @ch2-eq-Jost-scattering-relation 有
  $ J_+^(-1) J_- = E^(-1) S E, quad J_-^(-1) J_+ = E^(-1) S^(-1) E. $
  代入 $P_- P_+$ 并按 $H_1, H_2$ 分块, 注意 $H_j^2 = H_j$, $H_1 H_2 = H_2 H_1 = 0$:
  $
    P_- P_+ & = H_1 J_-^(-1) J_+ H_2 + H_2 J_+^(-1) J_- H_1 + H_1^2 + H_2^2 \
    & = mat(1, (E^(-1) S^(-1) E)_(1 2); (E^(-1) S E)_(2 1), 1) = mat(1, -rm(e)^(-2 rm(i) theta(z)) s_(1 2)(z); rm(e)^(2 rm(i) theta(z)) s_(2 1)(z), 1),
  $
  其中用到 $(S^(-1))_(1 2) = -s_(1 2)$ (因 $det S = 1$). 再证行列式. 由 $J_- = J_+ E^(-1) S E$ 得
  $
    P_+ = J_+ [(E^(-1) S E) H_1 + H_2] = J_+ mat(s_(1 1), 0; rm(e)^(2 rm(i) theta) s_(2 1), 1),
  $
  故 $det P_+ = det J_+ dot s_(1 1) = s_(1 1)(z)$. 同理
  $
    P_- = [H_1 (E^(-1) S^(-1) E) + H_2] J_+^(-1) = mat(s_(2 2), -rm(e)^(-2 rm(i) theta) s_(1 2); 0, 1) J_+^(-1),
  $
  故 $det P_- = s_(2 2)(z)$. 最后, 由 $P_+$ 的展开与 @ch2-eq-potential-reconstruct 即得 @ch2-eq-potential-from-P.
]

=== RH 问题的可解性

下面分两种情况讨论 RH 问题 @ch2-eq-RHP-analytic - @ch2-eq-RHP-normalization 的解.

Case1. 如果
$ det P_±(z) != 0, quad forall z in CC_±, quad "且" quad det P_±(z) != 0, quad z in RR, $ <ch2-eq-RHP-regular>
则称 RH 问题 @ch2-eq-RHP-analytic - @ch2-eq-RHP-normalization 为正则的. 实轴上的非零条件不能省略: $det P_+$ 在实轴上的零点对应谱奇异, 此时 $P_+^(-1)$ 的边界值无界, Plemelj 公式不适用. 将方程 @ch2-eq-RHP-jump 改写为
$ P_+^(-1) - P_- = (I - G) P_+^(-1) := C P_+^(-1), $
由 Plemelj 公式可得
$
  P_+^(-1)(z) = I + 1/(2 pi rm(i)) integral_(-infinity)^infinity (C(s) P_+^(-1)(s))/(s - z) rm(d) s, quad z in CC_+.
$ <ch2-eq-Plemelj-scalar>
这里 $C = I - G$ 在实轴上连续且当 $abs(s) -> infinity$ 时趋于零 (因 $s_(1 2), s_(2 1)$ 衰减), 故上述积分收敛.

Case2. 如果条件 @ch2-eq-RHP-regular 不满足, 则称 RH 问题为非正则的. 假设 $det P_±$ 在某些离散的点处为零, 由谱函数对称性 @ch2-eq-scattering-symmetry 有
$ det P_+(z) = s_(1 1)(z) = s_(2 2)^*(z^*) = det P_-(z^*), $
故
$ det P_+(z) = 0 <==> det P_-(z^*) = 0. $
因此 $det P_+(z)$ 与 $det P_-(z)$ 有相同的零点个数, 且彼此共轭. 即若设 $z_j (j = 1, 2, dots.c, N)$ 为 $det P_+(z)$ 在 $CC_+$ 上的单零点, 则 $z_j^* (j = 1, 2, dots.c, N)$ 为 $det P_-(z)$ 在 $CC_-$ 上的单零点.

#remark[
  为什么 $det P_+(z_j) = 0$ 会给出一个向量? 因为 $P_+(z_j)$ 是 $2 times 2$ 矩阵, 行列式为零等价于两列线性相关, 即存在非零列向量 $w_j$ 使 $P_+(z_j) w_j = 0$. 又因为 $z_j$ 是 $s_(1 1) = det P_+$ 的简单零点, $P_+(z_j)$ 的秩恰为 $1$ (而不是 $0$), 故右零空间是一维的, $w_j$ 在相差非零标量的意义下唯一. 这个一维性在后面把 $P_+ (w_(j, x) + rm(i) z_j sigma_3 w_j) = 0$ 化为标量方程时反复用到.
]

由于 $det P_+(z_j) = det P_-(z_j^*) = 0$, 取 $w_j$ 为 $P_+(z_j)$ 的列零向量, 并记 $macron(w)_j := w_j^dagger$ (行向量):
$ P_+(z_j) w_j = 0, quad macron(w)_j P_-(z_j^*) = 0. $ <ch2-eq-RHP-singular>
这里第二个等式不是假设, 而是第一个等式的推论: 对 $P_+(z_j) w_j = 0$ 取 Hermitian 转置得 $w_j^dagger P_+^dagger(z_j) = 0$, 再由对称性 @ch2-eq-RHP-symmetry 有 $P_+^dagger(z_j) = P_-(z_j^*)$, 即得
$ macron(w)_j P_-(z_j^*) = 0. $ <ch2-eq-RHP-kernel-adjoint>
必须区分 $macron(w)_j = w_j^dagger$ 与逐项共轭 $w_j^*$: 前者是行向量, 后者仍是列向量. 下面所有出现 $macron(w)_j$ 的地方都指行向量.

非正则 RH 问题 @ch2-eq-RHP-analytic - @ch2-eq-RHP-normalization 的解可由下面定理给出.

#theorem[Zakharov, Shabat, 1979][
  带有零点结构 @ch2-eq-RHP-singular 的非正则 RH 问题 @ch2-eq-RHP-analytic - @ch2-eq-RHP-normalization 可分解为
  $ P_+(z) = hat(P)_+(z) Gamma(z), quad P_-(z) = Gamma^(-1)(z) hat(P)_-(z) $ <ch2-eq-RHP-decomposition>
  其中
  $
    Gamma(z) & = I + sum_(k, j = 1)^N (w_k (M^(-1))_(k j) macron(w)_j)/(z - z_j^*), \
    Gamma^(-1)(z) & = I - sum_(k, j = 1)^N (w_k (M^(-1))_(k j) macron(w)_j)/(z - z_k),
  $ <ch2-eq-Gamma>
  这里 $M$ 为 $N times N$ 矩阵, 其 $(k, j)$ 元素由下式给定
  $
    M_(k j) = (macron(w)_k w_j)/(z_k^* - z_j), quad k, j = 1, 2, dots.c, N, quad
    det Gamma(z) = product_(k = 1)^N (z - z_k)/(z - z_k^*).
  $ <ch2-eq-Gamma-determinant>
  而 $hat(P)_±$ 为正则 RH 问题的唯一解, 且
  + $hat(P)_±$ 在 $CC_±$ 上解析, 在 $CC_±$ 内可逆,
  + $hat(P)_- hat(P)_+ = Gamma(z) G(z) Gamma^(-1)(z), quad z in RR$,
  + $hat(P)_±(z) -> I, quad z -> infinity$.
]

#proof[
  Step0. 为什么要用 $M$. 先设 $Gamma$ 具有"单极点 + 秩一留数"的形式
  $
    Gamma(z) = I + sum_(j = 1)^N (xi_j macron(w)_j)/(z - z_j^*), quad Gamma^(-1)(z) = I - sum_(j = 1)^N (xi_j macron(w)_j)/(z - z_j),
  $ <ch2-eq-Gamma-sum>
  其中 $xi_j$ 为待定的列向量. 要求 $Gamma(z_l) w_l = 0$, 代入得
  $
    w_l + sum_(j = 1)^N xi_j (macron(w)_j w_l)/(z_l - z_j^*) = w_l - sum_(j = 1)^N xi_j M_(j l) = 0,
  $
  即 $sum_j xi_j M_(j l) = w_l, (l = 1, dots.c, N)$. 写成矩阵形式
  $
    (xi_1, dots.c, xi_N) M = (w_1, dots.c, w_N),
  $
  故 $(xi_1, dots.c, xi_N) = (w_1, dots.c, w_N) M^(-1)$, 即 $xi_j = sum_(k = 1)^N w_k (M^(-1))_(k j)$. 代回 @ch2-eq-Gamma-sum 即得 @ch2-eq-Gamma. 这一步同时说明了 $M$ 的指标顺序: 第 $l$ 个方程对应 $M$ 的第 $l$ 列, 故 $M$ 必须右乘在行向量组上.

  Step1. 验证零点结构. 由 $M_(j l) = (macron(w)_j w_l)/(z_j^* - z_l)$ 得 $(macron(w)_j w_l)/(z_l - z_j^*) = -M_(j l)$, 于是
  $
    Gamma(z_l) w_l = w_l - sum_(k, j = 1)^N w_k (M^(-1))_(k j) M_(j l) = w_l - w_l = 0.
  $
  同理, 由 $(macron(w)_l w_k)/(z_l^* - z_k) = M_(l k)$,
  $
    macron(w)_l Gamma^(-1)(z_l^*) = macron(w)_l - sum_(k, j = 1)^N M_(l k) (M^(-1))_(k j) macron(w)_j = macron(w)_l - macron(w)_l = 0.
  $

  Step2. 计算 $det Gamma$. 先看 $N = 1$: 此时 $Gamma_1(z) = I + (z_1^* - z_1)/(z - z_1^*) P_1$, 其中 $P_1$ 是秩一投影, 故
  $
    det Gamma_1(z) = 1 + (z_1^* - z_1)/(z - z_1^*) = (z - z_1)/(z - z_1^*).
  $
  对一般的 $N$, 由逐次构造 (见 @ch2-eq-Gamma-single 与 @ch2-eq-Gamma-composition) $Gamma$ 可写成 $N$ 个单项因子 $Gamma_j$ 的乘积, 每个 $Gamma_j$ 都是"单位阵 + 标量乘秩一投影", 故 $det Gamma_j(z) = (z - z_j)/(z - z_j^*)$. 由行列式的乘法性即得 @ch2-eq-Gamma-determinant. 这里用到逐次构造的乘积与闭式 @ch2-eq-Gamma 相同; 这是 Zakharov-Shabat dressing 的标准结论, 也可由两者在 $z_j^*$ 的留数与在 $z -> infinity$ 的展开逐项比较直接验证.

  Step3. 极点消去. $Gamma^(-1)$ 只有单极点 $z_l$, 留数为 $-w_l rho_l$, 其中 $rho_l = sum_(j = 1)^N (M^(-1))_(l j) macron(w)_j$ 为行向量. 于是
  $
    limits(Res)_(z = z_l) (P_+ Gamma^(-1)) = -P_+(z_l) w_l rho_l = 0,
  $
  故 $hat(P)_+ = P_+ Gamma^(-1)$ 在 $CC_+$ 解析. 同理, $Gamma$ 在 $z_l^*$ 的留数为 $xi_l macron(w)_l$, 其中 $xi_l = sum_(k = 1)^N w_k (M^(-1))_(k l)$, 故
  $
    limits(Res)_(z = z_l^*) (Gamma P_-) = xi_l macron(w)_l P_-(z_l^*) = 0,
  $
  即 $hat(P)_- = Gamma P_-$ 在 $CC_-$ 解析.

  Step4. 可逆性. 极点消去只说明 $hat(P)_+$ 解析, 并不说明它可逆; 而正则 RH 问题的求解需要 $det hat(P)_+$ 在 $CC_+$ 内处处非零. 由 @ch2-eq-Gamma-determinant 与 $det P_+ = s_(1 1)$,
  $
    det hat(P)_+(z) = s_(1 1)(z) product_(l = 1)^N (z - z_l^*)/(z - z_l).
  $
  右端在 $CC_+$ 内只在 $z = z_l$ 处可能为零 (因 $z_l^* in CC_-$ 使 $z - z_l^* != 0$), 而由 $s_(1 1)$ 的简单零点,
  $
    det hat(P)_+(z_l) = s'_(1 1)(z_l) (z_l - z_l^*) product_(k != l) (z_l - z_k^*)/(z_l - z_k) != 0.
  $
  故 $det hat(P)_+$ 在 $CC_+$ 内无零点, $hat(P)_+$ 在 $CC_+$ 内可逆. 同理 $det hat(P)_-(z) = s_(2 2)(z) product_(l = 1)^N (z - z_l)/(z - z_l^*)$ 在 $CC_-$ 内无零点, $hat(P)_-$ 在 $CC_-$ 内可逆.

  最后, 由分解式与 $P_- P_+ = G$ 直接得
  $
    hat(P)_- hat(P)_+ = Gamma P_- P_+ Gamma^(-1) = Gamma G Gamma^(-1), quad z in RR,
  $
  且由 $hat(P)_±$ 的渐近性得 $hat(P)_± -> I (z -> infinity)$. 定理得证.
]

#remark[
  用 $N = 1$ 显式验证 @ch2-eq-Gamma. 此时 $M_(1 1) = (macron(w)_1 w_1)/(z_1^* - z_1)$, 记 $P_1 = (w_1 macron(w)_1)/(macron(w)_1 w_1)$, 则 $P_1$ 是秩一投影 ($P_1^2 = P_1$), 且
  $ Gamma_1(z) = I + (z_1^* - z_1)/(z - z_1^*) P_1, quad Gamma_1^(-1)(z) = I - (z_1^* - z_1)/(z - z_1) P_1. $
  直接计算:
  $
    Gamma_1(z_1) w_1 = w_1 + (z_1^* - z_1)/(z_1 - z_1^*) P_1 w_1 = w_1 - w_1 = 0, quad
    macron(w)_1 Gamma_1^(-1)(z_1^*) = macron(w)_1 - (z_1^* - z_1)/(z_1^* - z_1) macron(w)_1 P_1 = 0,
  $
  且
  $ det Gamma_1(z) = 1 + (z_1^* - z_1)/(z - z_1^*) = (z - z_1)/(z - z_1^*), $
  与 @ch2-eq-Gamma-determinant 一致. 注意 $Gamma_1$ 是"单位阵 + 标量乘秩一投影", 而不是"标量除 $w_1 macron(w)_1$": 后者是矩阵除矩阵, 没有意义. 用投影表示的好处是 $Gamma_1^(-1)$ 可以直接写出 (两个标量系数之和加乘积为零), 并且 $det Gamma_1 = 1 + "标量系数"$ 只需用到 $P_1$ 的秩为 $1$, 与 $P_1$ 的具体方向无关.
] <ch2-rem-gamma-n1>

特别地, 单零点消去的行列式极限为
$
  lim_(z -> z_1) s_(1 1)(z) (z - z_1^*)/(z - z_1) = s'_(1 1)(z_1) (z_1 - z_1^*) != 0,
$ <ch2-eq-zero-limit>
因为 $z_1 in CC_+$ 蕴含 $z_1 - z_1^* = 2 rm(i) Im z_1 != 0$, 而简单零点保证 $s'_(1 1)(z_1) != 0$. 同理
$
  lim_(z -> z_1^*) s_(2 2)(z) (z - z_1)/(z - z_1^*) = s'_(2 2)(z_1^*) (z_1^* - z_1) != 0.
$
这里不能把 $z$ 先取成 $z_1$ 再算 $(z - z_1^*)$: 极限值是 $s_(1 1)'(z_1) (z_1 - z_1^*) != 0$, 而不是 $s_(1 1)'(z_1) dot 0 = 0$. 简单零点只保证 $s_(1 1)'(z_1) != 0$, 而 $z_1 - z_1^* = 2 rm(i) Im z_1$ 也非零, 两个因子都不能丢.

更一般地, 逐次消去 $z_1, dots.c, z_j$ 后, 记 $R_j^+ = P_+ Gamma_1^(-1) dots.c Gamma_j^(-1)$, 其中
$
  Gamma_j(z) = I + (z_j^* - z_j)/(z - z_j^*) (v_j macron(v)_j)/(macron(v)_j v_j), quad
  Gamma_j^(-1)(z) = I - (z_j^* - z_j)/(z - z_j) (v_j macron(v)_j)/(macron(v)_j v_j), $ <ch2-eq-Gamma-single>
$v_j$ 为 $R_(j - 1)^+$ 在 $z_j$ 处的列零向量, 且它与原来的 $w_j$ 相差一个左乘因子
$ w_j = Gamma_1^(-1)(z_j) dots.c Gamma_(j - 1)^(-1)(z_j) v_j. $
于是
$
  det R_j^+(z_k) = s'_(1 1)(z_k) (product_(l = 1)^j (z_k - z_l^*))/(product_(l = 1, l != k)^j (z_k - z_l)) != 0, quad k = 1, dots.c, j,
$
且 $R_j^+(z_(j + 1)) = 0$, 故第 $j + 1$ 个零点可以继续消去. 最后令
$
  Gamma_z = Gamma_N dots.c Gamma_1, quad Gamma_z^(-1) = Gamma_1^(-1) dots.c Gamma_N^(-1), quad
  hat(P)_+ = P_+ Gamma_z^(-1), quad hat(P)_- = Gamma_z P_-, $ <ch2-eq-Gamma-composition>
即得 @ch2-eq-RHP-decomposition 中的分解 (乘积与 @ch2-eq-Gamma 的闭式一致, 也可以直接由 @ch2-eq-Gamma 满足全部零点条件看出).

#remark[
  从 $N = 1$ 到 $N = 2$ 新增的不是"再来一个 $Gamma_1$", 而是两个不可交换的秩一因子. 消去 $z_1$ 后, $R_1^+$ 在 $z_2$ 处的零向量不再是 $w_2$, 而是 $v_2 = Gamma_1(z_2) w_2$ (等价地 $w_2 = Gamma_1^(-1)(z_2) v_2$); 因此 $Gamma_2$ 必须用 $v_2$ 构造. 若直接用 $w_2$ 构造 $Gamma_2$, 则 $P_+ Gamma_1^(-1) Gamma_2^(-1)$ 在 $z_2$ 处一般不为零. 这就是 $N >= 2$ 时指标最容易写错的地方: 中间步骤用 $v_j$, 最终公式用 $w_j$, 两者之间相差前面所有因子的乘积.
]

== NLS 方程的 $N$ 孤子解

=== 矩阵向量解的时空演化

对方程 @ch2-eq-RHP-singular 第一个式子两边分别对 $x, t$ 求导, 可得
$ P_(+, x) w_j + P_+ w_(j, x) = 0, quad P_(+, t) w_j + P_+ w_(j, t) = 0. $ <ch2-eq-kernel-evolution>
利用 $P_+$ 的定义与 Lax 对 @ch2-eq-Jost-x, @ch2-eq-Jost-t 可得
$
  P_(+, x) & = J_(+, x) H_2 + J_(-, x) H_1 = (-rm(i) z [sigma_3, J_+] + P J_+) H_2 + (-rm(i) z [sigma_3, J_-] + P J_-) H_1 \
  & = -rm(i) z [sigma_3, P_+] + P P_+,
$ <ch2-eq-RHP-P-plus-x>
同理有
$ P_(+, t) = -2 rm(i) z^2 [sigma_3, P_+] + Q P_+. $ <ch2-eq-RHP-P-plus-t>
将 @ch2-eq-RHP-P-plus-x, @ch2-eq-RHP-P-plus-t 代入 @ch2-eq-kernel-evolution, 在 $z = z_j$ 处利用 $P_+ w_j = 0$ 得
$
  (-rm(i) z_j [sigma_3, P_+] + P P_+) w_j + P_+ w_(j, x) = 0.
$
由 $[sigma_3, P_+] w_j = sigma_3 P_+ w_j - P_+ sigma_3 w_j = -P_+ sigma_3 w_j$ 与 $P P_+ w_j = 0$, 上式化为
$ P_+ (w_(j, x) + rm(i) z_j sigma_3 w_j) = 0. $
由于 $z_j$ 是简单零点, $ker P_+(z_j)$ 是一维的, 故 $w_(j, x) + rm(i) z_j sigma_3 w_j$ 与 $w_j$ 平行, 即等于某个标量乘以 $w_j$. 这个标量可以通过重新选取 $w_j$ 的标量因子 (规范固定) 消去, 于是可令
$
  w_(j, x) + rm(i) z_j sigma_3 w_j = 0, quad w_(j, t) + 2 rm(i) z_j^2 sigma_3 w_j = 0,
$
故
$
  w_j = rm(e)^(-rm(i) theta(z_j) sigma_3) w_(j, 0), quad theta(z_j) = z_j x + 2 z_j^2 t,
$ <ch2-eq-kernel-w-evolution>
其中 $w_(j, 0)$ 为 2 维常向量, 从而
$ macron(w)_j = w_(j, 0)^dagger rm(e)^(rm(i) theta(z_j^*) sigma_3). $ <ch2-eq-kernel-wbar-evolution>
注意 $t$ 的方程中系数是 $2 rm(i) z_j^2$ 而不是 $rm(i) z_j^2$: 它来自 @ch2-eq-Jost-t 中的 $2 rm(i) z^2 [sigma_3, J]$. 若漏掉因子 $2$, 得到的 $w_j$ 将不满足 Lax 对的 $t$ 部分, 由它所构造的 $P_+$ 也不再给出 NLS 的解 (孤子的速度会错).

=== N 维孤子解公式

由 $P_- P_+ = G$ 得 $P_+^(-1) - P_- = C P_+^(-1)$ (其中 $C = I - G$), 又由 @ch2-eq-RHP-decomposition 与 @ch2-eq-Gamma-composition,
$
  hat(P)_- hat(P)_+ = Gamma_z G Gamma_z^(-1) =: G_Gamma, quad
  I - G_Gamma = Gamma_z C Gamma_z^(-1).
$
于是
$
  hat(P)_+^(-1) - hat(P)_- & = (I - hat(P)_- hat(P)_+) hat(P)_+^(-1) = (I - G_Gamma) hat(P)_+^(-1) = Gamma_z C Gamma_z^(-1) hat(P)_+^(-1).
$
由 Taylor 公式 $1/(s - z) = -1/z (1/(1 - s/z)) = -1/z (1 + s/z + dots.c)$, 故 Plemelj 公式可写为
$
  hat(P)_+^(-1)(z) & = I + 1/(2 pi rm(i)) integral_(-infinity)^(+infinity) (Gamma_z(s) C(s) Gamma_z^(-1)(s) hat(P)_+^(-1)(s))/(s - z) rm(d) s \
  & = I - 1/(2 pi rm(i) z) integral_(-infinity)^(+infinity) Gamma_z(s) C(s) Gamma_z^(-1)(s) hat(P)_+^(-1)(s) rm(d) s + O(z^(-2)).
$
两边取逆 (注意 $hat(P)_+^(-1) = I - hat(P)_+^((1))/z + O(z^(-2))$, 故 $hat(P)_+ = I + hat(P)_+^((1))/z + O(z^(-2))$), 得
$
  hat(P)_+(z) = I + 1/(2 pi rm(i) z) integral_(-infinity)^(+infinity) Gamma_z(s) C(s) Gamma_z^(-1)(s) hat(P)_+^(-1)(s) rm(d) s + O(z^(-2)).
$
再由
$
  Gamma_z(z) = I + 1/z sum_(k, j = 1)^N w_k (M^(-1))_(k j) macron(w)_j + O(z^(-2)) $ <ch2-eq-Gamma-asymptotic>
及 $P_+ = hat(P)_+ Gamma_z$, 比较 $z^(-1)$ 的系数得
$
  P_+^((1)) = 1/(2 pi rm(i)) integral_(-infinity)^(+infinity) Gamma_z(s) C(s) Gamma_z^(-1)(s) hat(P)_+^(-1)(s) rm(d) s + sum_(k, j = 1)^N w_k (M^(-1))_(k j) macron(w)_j.
$
特别的, 当散射数据 $s_(1 2) = s_(2 1) = 0$ 时 $G = I$, $C = 0$, 故 $hat(P)_+ = hat(P)_- = I$, $P_+ = Gamma_z$, $P_- = Gamma_z^(-1)$, 上式简化为
$
  P_+^((1)) = sum_(k, j = 1)^N w_k (M^(-1))_(k j) macron(w)_j. $ <ch2-eq-RHP-P1>
不妨取 $lambda_j = -rm(i)(z_j x + 2 z_j^2 t)$ (即 $lambda_j = -rm(i) theta(z_j)$), 并取 $w_(j, 0) = (c_j, 1)^T$, 则有
$
  w_j = mat(rm(e)^(lambda_j), ; , rm(e)^(-lambda_j)) mat(c_j; 1) = mat(c_j rm(e)^(lambda_j); rm(e)^(-lambda_j)),
$
从而
$ macron(w)_j = w_(j, 0)^dagger rm(e)^(lambda_j^* sigma_3) = (c_j^* rm(e)^(lambda_j^*), rm(e)^(-lambda_j^*)). $
故
$
  M_(k, j) = (macron(w)_k w_j)/(z_k^* - z_j) = 1/(z_k^* - z_j) (c_k^* c_j rm(e)^(lambda_k^* + lambda_j) + rm(e)^(-(lambda_k^* + lambda_j))).
$
再由 @ch2-eq-Gamma-asymptotic 与 @ch2-eq-potential-from-P,
$
  q(x, t) & = 2 rm(i) lim_(z -> infinity) (z P_+)_(1 2) = 2 rm(i) (P_+^((1)))_(1 2) \
  & = 2 rm(i) sum_(k, j = 1)^N (w_k macron(w)_j)_(1 2) (M^(-1))_(k j) = 2 rm(i) sum_(k, j = 1)^N c_k rm(e)^(lambda_k - lambda_j^*) (M^(-1))_(k j).
$ <ch2-eq-NLS-soliton>
令
$
  R = mat(
    0, c_1 rm(e)^(lambda_1), dots.c, c_N rm(e)^(lambda_N);
    rm(e)^(-lambda_1^*), M_(1 1), dots.c, M_(1 N);
    dots.v, dots.v, dots.down, dots.v;
    rm(e)^(-lambda_N^*), M_(N 1), dots.c, M_(N N);
  )
$
记 $a = (c_1 rm(e)^(lambda_1), dots.c, c_N rm(e)^(lambda_N))^T$, $b = (rm(e)^(-lambda_1^*), dots.c, rm(e)^(-lambda_N^*))^T$, 则 $R = mat(0, a^T; b, M)$ 为分块矩阵. 由 Schur 补公式 (或分块行列式的标准引理)
$
  det mat(0, a^T; b, M) = det M dot (0 - a^T M^(-1) b) = -det M sum_(k, j = 1)^N c_k rm(e)^(lambda_k - lambda_j^*) (M^(-1))_(k j). $ <ch2-eq-soliton-bordered-determinant>
因此
$ sum_(k, j = 1)^N c_k rm(e)^(lambda_k - lambda_j^*) (M^(-1))_(k j) = -(det R)/(det M). $ <ch2-eq-soliton-determinant>
将 @ch2-eq-soliton-determinant 带入 @ch2-eq-NLS-soliton 可得 NLS 方程的 N 孤子解
$ q = -2 rm(i) (det R)/(det M). $

#remark[
  行列式引理 @ch2-eq-soliton-bordered-determinant 的符号值得单独核对. 对 $2 times 2$ 分块矩阵 $mat(A, B; C, D)$ 且 $A = 0$, 有
  $
    det mat(0, a^T; b, M) = det M dot det(0 - a^T M^(-1) b) = -det M dot a^T M^(-1) b,
  $
  这是 Schur 补的直接推论, 不需要逐项展开. 若把 $a^T M^(-1) b$ 写成 $sum_(k, j) a_k (M^(-1))_(k j) b_j$, 其指标顺序正好是 @ch2-eq-NLS-soliton 中 $c_k rm(e)^(lambda_k - lambda_j^*)$ 的顺序; 交换 $k, j$ 会得到 $a^T (M^(-1))^T b$, 一般不等于该和式 (除非 $M$ 对称, 而 $M$ 并不对称).
] <ch2-rem-bordered-determinant>

#remark[
  用 $N = 1$ 回验符号与因子. 记 $z_1 = xi + rm(i) eta (eta > 0)$, $c_1 = rm(e)^(sigma + rm(i) delta)$, 则
  $ lambda_1 = eta X - rm(i) phi, quad X = x + 4 xi t, quad phi = xi x + 2 (xi^2 - eta^2) t. $
  由 @ch2-eq-NLS-soliton,
  $
    q = 2 rm(i) c_1 rm(e)^(lambda_1 - lambda_1^*)/(M_(1 1)) = 2 eta rm(e)^(rm(i) delta - 2 rm(i) phi) op("sech")(2 eta X + sigma),
  $
  这正是聚焦 NLS 方程的标准亮孤子解: 振幅 $2 eta$, 速度 $-4 xi$, 中心由 $sigma$ 决定, 相位为 $-2 xi x - 4 (xi^2 - eta^2) t + delta$. 这一步同时检验了 $lambda_j$ 的符号、$M$ 的分母 $z_k^* - z_j$ 以及 $q = -2 rm(i) (det R)/(det M)$ 前的系数: 三者中任何一个出错, 都会使 $abs(q)$ 的峰值或相位符号与标准解不符.
] <ch2-rem-n1-check>

== 从谱数据到单孤子波形 <ch2-sec-spectral-waveform>

前几节完成了“谱数据 → RH 问题 → 位势”的构造. 本节把 $N = 1$ 的显式公式翻译成波形参数, 作为附录 A 的一般词典在局部 NLS 上的具体实现; 更系统的定义与证明见 @app-def-soliton-parameters 与 @app-thm-one-soliton.

#figure(
  ch2-spectral-plane(),
  caption: [$z$ 平面上的简单零点 $z_j in C^+$ 与共轭零点 $z_j^* in C^-$; 实轴为跳跃曲线, $J_-$ 的第一列与 $J_+$ 的第二列在 $C^+$ 解析.],
) <ch2-fig-spectral-plane>

=== 单孤子参数字典

设 $z_1 = xi + rm(i) eta$, $eta > 0$, 并取 $c_1 = rm(e)^(sigma + rm(i) delta)$. 由 @ch2-rem-n1-check, 单孤子解可写成
$ q(x, t) = 2 eta rm(e)^(rm(i)(delta - 2 xi x - 4 (xi^2 - eta^2) t)) op("sech")(2 eta (x + 4 xi t) + sigma). $ <ch2-eq-one-soliton-dictionary>

因此四个波形参数与谱数据的关系为
$
  A = 2 eta, quad W = 1/(2 eta), quad V = -4 xi, quad x_0(t) = -4 xi t - sigma/(2 eta),
$ <ch2-eq-soliton-parameter-map>
相位为 $Phi = delta - 2 xi x - 4 (xi^2 - eta^2) t$. 这里 $A, W, V, x_0, Phi$ 分别是振幅、宽度、速度、中心与相位; 其推导与一般陈述见 @app-def-soliton-parameters 和 @app-thm-one-soliton.

=== 有界性、正则性与单调性

由 @ch2-eq-one-soliton-dictionary 与 $0 < op("sech") s <= 1$ 得
$ abs(q(x, t)) <= 2 eta, quad abs(q(x, t)) = 2 eta <==> x = x_0(t). $
$op("sech")$ 在全实轴光滑且无零点, 故 $q in C^infinity(RR^2)$; 当 $abs(x - x_0(t)) -> infinity$ 时 $abs(q) ~ 4 eta rm(e)^(-2 eta abs(x - x_0(t))) -> 0$. 这给出单孤子的有界性与正则性, 也说明 $eta$ 同时控制振幅和衰减率.

固定 $t$, 令 $s = (x - x_0(t))/W$. 则 $abs(q) = 2 eta op("sech") s$, 在 $(-infinity, x_0(t))$ 上严格递增, 在 $(x_0(t), infinity)$ 上严格递减, 峰值 $2 eta$ 在 $x = x_0(t)$ 处唯一取得. 对参数的单调性: 振幅 $A = 2 eta$ 随 $eta$ 严格递增, 宽度 $W = 1/(2 eta)$ 随 $eta$ 严格递减, 速度 $V = -4 xi$ 随 $xi$ 线性递减. 因此“谱点越靠上, 孤子越高越窄; 实部越大, 孤子越快”.

=== 束缚态、运动与静止

$P_+$ 在 $CC_+$ 的简单零点 $z_k$ 对应空间谱问题的 $L^2$ 束缚态: 对应的 Jost 列解按 $rm(e)^(-eta_k abs(x))$ 衰减, 孤子振幅为 $2 eta_k$, 速度为 $-4 xi_k$. 在无反射、无谱奇异、零点简单的标准假设下, $N$ 个简单零点对应 $N$ 个渐近孤子分量; $N=1$ 时就是单个孤子, $N>=2$ 时这一对应要在 $t -> plus.minus infinity$ 的渐近意义下理解. 其证明与一般陈述见 @app-thm-bound-states.

运动与静止由 $xi$ 决定: $xi = 0$ 时 $V = 0$, 孤子静止, 中心固定在 $-sigma/(2 eta)$; $xi != 0$ 时孤子以速度 $-4 xi$ 匀速移动. 相位的时间频率为 $-4 (xi^2 - eta^2)$, 空间频率为 $-2 xi$; 当 $xi != 0$ 时相位速度 $2 (xi^2 - eta^2) / xi$ 一般不等于群速度 $V$, 因此“波形移动”和“载波相位移动”不是同一件事.

#remark[
  对 $N >= 2$, @ch2-eq-NLS-soliton 仍给出显式解, 但“每个谱点对应一个独立孤子”只在 $t -> plus.minus infinity$ 的渐近意义下成立; 有限时刻的交叉项、$det M$ 的零点与碰撞需要单独分析. 本节的波形词典不应被直接线性叠加到多孤子情形. 相关条件见 @app-prop-N-soliton-regular 与 @app-rem-nonlocal-adaptation.
]