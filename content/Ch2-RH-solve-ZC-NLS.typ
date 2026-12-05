#import "/styles/lib.typ": *
#import "/figure/ch2-spectral-plane.typ": ch2-spectral-plane

= RH 方法求解零边界的 NLS 方程 <ch2-chap-ZC-NLS>

本章节我们以聚焦 NLS 方程为例, 介绍 RH 方法求解零边界非线性偏微分方程的基本步骤. 主要参考复旦大学范恩贵老师的讲义 @Fan-RH 的第五章.

== 聚焦 NLS 方程

对于二阶 AKNS 系统, 为表示方便, 我们引入 Pauli 矩阵
$
  sigma_1 = mat(0, 1; 1, 0), quad
  sigma_2 = mat(0, -rm(i); rm(i), 0), quad
  sigma_3 = mat(1, 0; 0, -1),
$
下文如无特别声明, 默认 $sigma_i, (i = 1, 2, 3)$ 表示 Pauli 矩阵.

=== 特征函数

考虑聚焦 NLS 方程
$
  rm(i) q_t(x, t) + q_(x x)(x, t) + 2 q(x, t) abs(q(x, t))^2 = 0 ,
$ <ch2-eq-NLS>
满足的初值问题 $q(x, 0) = q_0(x) in cal(S)(RR)$, 其中 $cal(S)(RR)$ 表示 Schwartz 空间.

方程 @ch2-eq-NLS 具有如下矩阵形式的 Lax 对
$
  Phi_x & = -rm(i) specvar sigma_3 Phi + P Phi, \
  Phi_t & = -2 rm(i) specvar^2 sigma_3 Phi + Q Phi,
$ <ch2-eq-NLS-Lax>
其中
$
  P = mat(, q; -q^*,), quad
  Q = mat(rm(i) abs(q)^2, rm(i) q_x; rm(i) q_x^*, -rm(i) abs(q)^2) + 2 specvar P,
$
易见 @ch2-eq-NLS-Lax 满足零曲率方程 $U_t - V_x + [U, V] = 0$, 即
$
  (P - rm(i) specvar sigma_3)_t - (Q - 2 rm(i) specvar^2 sigma_3)_x + [P - rm(i) specvar sigma_3, Q - 2 rm(i) specvar^2 sigma_3] = 0.
$

#remark[
  这里把 $specvar$ 视为谱参数. 由于 $P$ 与 $Q$ 都显含 $q$, 零曲率方程对任意 $specvar$ 成立等价于 $q$ 满足 @ch2-eq-NLS; 反过来, 给定 @ch2-eq-NLS 的解 $q(x, t)$, 其 Lax 对 @ch2-eq-NLS-Lax 的相容性条件正是零曲率方程. 本章的出发点是后者: 先用散射理论求解 Lax 对, 再由解的渐近展开重构 $q$.
]

=== 渐近性

由于 $q_0(x) in cal(S)(RR)$, 且 $q(x, t), q_(x)(x, t) -> 0, (x -> plus.minus infinity)$, 故 $abs(x)$ 足够大时, $P, Q$ 可忽略, 从而 Lax 对 @ch2-eq-NLS-Lax 可近似为
$ Phi_x ~ -rm(i) specvar sigma_3 Phi, quad Phi_t ~ -2 rm(i) specvar^2 sigma_3 Phi $
可得渐近形式的 Jost 解 $Phi ~ rm(e)^(-rm(i) theta(specvar) sigma_3)$, 其中 $theta(specvar) = specvar x + 2 specvar^2 t$. 下面为表示方便, 不妨记
$E := rm(e)^(rm(i) theta(specvar) sigma_3)$.
做变换 $J(x, t, specvar) = Phi(x, t, specvar) E$, 则有
$
  E^(-1) = rm(e)^(-rm(i) theta(specvar) sigma_3), quad J(x, t, specvar) -> I, quad (x -> plus.minus infinity)
$ <ch2-eq-Jost-normalization>
由 $E_x = rm(i) specvar sigma_3 E$, $E_t = 2 rm(i) specvar^2 sigma_3 E$ 可得
$
  J_x = Phi_x E + Phi E (rm(i) sigma_3 specvar), quad
  J_t = Phi_t E + Phi E (2 rm(i) sigma_3 specvar^2)
$
代入 Lax 对 @ch2-eq-NLS-Lax, 并注意 $J = Phi E$, 得
$
  J_x & = (P Phi - rm(i) specvar sigma_3 Phi) E + Phi E (rm(i) sigma_3 specvar) = P J - rm(i) specvar sigma_3 J + rm(i) specvar J sigma_3, \
  J_t & = (Q Phi - 2 rm(i) specvar^2 sigma_3 Phi) E + Phi E (2 rm(i) sigma_3 specvar^2) = Q J - 2 rm(i) specvar^2 sigma_3 J + 2 rm(i) specvar^2 J sigma_3,
$
即
$ J_x + rm(i) specvar [sigma_3, J] = P J $ <ch2-eq-Jost-x>
$ J_t + 2 rm(i) specvar^2 [sigma_3, J] = Q J $ <ch2-eq-Jost-t>

为表示方便不妨记 $hat(sigma)_3 X := [sigma_3, X], hat(E) X := E X E^(-1)$, 其中 $hat(E) = rm(e)^(rm(i) theta(specvar) hat(sigma)_3)$, 则在 @ch2-eq-Jost-x 两边左乘 $E$、右乘 $E^(-1)$:
$
  E J_x E^(-1) + rm(i) specvar [sigma_3, E J E^(-1)] = E (P J) E^(-1),
$
对 $t$ 同理, 故有 Lax 对的全微分形式
$ rm(d)(hat(E) J) = hat(E) [ (P rm(d) x + Q rm(d) t) J ] $ <ch2-eq-Jost-total-differential>

为构造规范的 Riemann-Hilbert 问题, 即其解在 $specvar -> infinity$ 时渐近于单位阵, 现只需证明 $J -> I (specvar -> infinity)$.

#proof[
  在无穷远点对 $J$ 做渐近展开
  $
    J = J^((0)) + 1/specvar J^((1)) + O(specvar^(-2)), quad specvar -> infinity.
  $
  其中 $J^((0)), J^((1))$ 与 $specvar$ 无关. 代入 @ch2-eq-Jost-x, 比较 $specvar^1$ 与 $specvar^0$ 项:
  $
    specvar^1 & : quad [sigma_3, J^((0))] = 0 ==> J^((0)) "为对角阵", \
    specvar^0 & : quad J_x^((0)) + rm(i)[sigma_3, J^((1))] = P J^((0)) ==> tr(J_x^((0))) = tr(P J^((0))) = 0.
  $<ch2-eq-Jost-taylor-compare>
  另一方面, 由 $det J = 1, tr J_x^((0)) = 0$ 及 Abel 定理可得 $J_x^((0)) = 0$, 所以 $J^((0))$ 是与 $x$ 无关的常对角阵, 因此可交换极限次序:
  $
    lim_(x -> -infinity) lim_(specvar -> infinity) J
    = lim_(specvar -> infinity) lim_(x -> -infinity) J^((0)) + O(specvar^(-1)) = I.
  $
  故 $J -> I (specvar -> infinity)$.
]

将 $J^((0)) = I$ 带入 @ch2-eq-Jost-taylor-compare 比较对应元素可得
$
  q(x, t) = 2 rm(i) (J^((1)))_(1 2) = 2 rm(i) lim_(specvar -> infinity) (specvar J)_(1 2)
$ <ch2-eq-potential-reconstruct>

#remark[
  上式可将 NLS 方程与特征函数联系起来, 接下来将特征函数与 RH 问题建立联系. 从而 NLS 方程的解可用 RH 问题的解表示, 然后通过 RH 问题反接触 NLS 方程的解, 即
  $ "NLS" harpoons.rtlb "特征函数" harpoons.rtlb "RH 问题" $
]

== 解析性与对称性 <ch2-sec-analytic-symmetry>

由于 @ch2-eq-Jost-total-differential 为全微分形式, 积分与路径无关, 故选择两个特殊路径:
$ (-infinity, t) -> (x, t), quad (+infinity, t) -> (x, t) $
因此可获得两个 Jost 矩阵
$
  J_- = I + int_(-infinity)^x rm(e)^(-rm(i) specvar (x - y) sigma_3) P J_- rm(e)^(rm(i) specvar (x - y) sigma_3) rm(d) y, quad
  J_+ = I + int_(+infinity)^x rm(e)^(-rm(i) specvar (x - y) sigma_3) P J_+ rm(e)^(rm(i) specvar (x - y) sigma_3) rm(d) y.
$<ch2-eq-Jost-volterra>
#proof[
  由 @ch2-eq-Jost-total-differential, 沿 $t$ 不变的方向有 $(hat(E) J)_x = hat(E) (P J)$, 从 $-infinity$ 积分到 $x$:
  $
    hat(E) J |_(-infinity)^x = int_(-infinity)^x hat(E) (P J) rm(d) y.\
    "LHS" = hat(E) J - hat(E) I, quad "RHS" = int_(-infinity)^x hat(E) (P J) rm(d) y
  $
  两边同时乘以 $hat(E)^(-1)$ 即得 $J_-$. 同理从 $+infinity$ 积到 $x$ 可得 $J_+$.
]


显然, 其仍具有如下性质 $J_(pm) -> I, (x -> pm infinity)$, 因解析区域不同, $specvar -> infinity$ 时的渐近性将在下一节展示

由于 $Phi_(pm) = J_(pm) E^(-1)$ 为 Lax 对的两个解, 而 Lax 对为一阶齐次线性方程组, 故这两个解线性相关, 即存在与 $x, t$ 无关的矩阵 $S(specvar)$ 使 $Phi_- = Phi_+ S$, 等价地
$
  J_-(x, t, specvar) E = J_+(x, t, specvar) E S(specvar), quad
  S(specvar) = mat(s_(1 1)(specvar), s_(1 2)(specvar); s_(2 1)(specvar), s_(2 2)(specvar))
$ <ch2-eq-Jost-scattering-relation>
其中矩阵 $S(specvar)$ 与 $x, t$ 无关, 称为谱函数矩阵 (散射矩阵).

再由 $J = Phi E$ 可知 $det(J_(pm)) = det(Phi_(pm))$. 又因为 $tr(P - rm(i) specvar sigma_3) = tr(Q - 2 rm(i) specvar^2 sigma_3) = 0$, 由 Abel 定理可得
$ det(Phi_(pm))_x = det(Phi_(pm))_t = 0 $
故有 $det(J_(pm))_x = det(J_(pm))_t = 0$, 这说明 $det(J_(pm))$ 与 $x, t$ 无关, 再由渐近性可得
$ det(J_(pm)) = lim_(abs(x) -> infinity) det(J_(pm)) = 1 $ <ch2-eq-Jost-determinant>
故对 @ch2-eq-Jost-scattering-relation 两边取行列式 (注意 $det E = 1$) 有 $det S(specvar) = 1$.
// 2026-11-29 7:10 看到这里 待更新
// deepseek 4.1f 数学能力很差, 需要仔细核对重写信息
=== 解析性

下面我们考虑特征函数 $J_(pm)$ 和谱矩阵 $S(specvar)$ 的解析性, 记 $J_-$ 的第一二列分别为
$ J_- = mat(J_-^((1 1)), J_-^((1 2)); J_-^((2 1)), J_-^((2 2))) = (J_-^((1)), J_-^((2))) $ <ch2-eq-Jost-columns>
则由积分方程 @ch2-eq-Jost-volterra 可得如下 Volterra 积分方程. 对 $J_-$ 的第一列,
$
  J_-^((1 1)) & = 1 + int_(-infinity)^x q rm(e)^(-2 rm(i) specvar (x - y)) J_-^((2 1)) rm(d) y, &
  J_-^((2 1)) & = -int_(-infinity)^x q^* rm(e)^(2 rm(i) specvar (x - y)) J_-^((1 1)) rm(d) y,
$ <ch2-eq-Volterra-minus-1>
对 $J_-$ 的第二列,
$
  J_-^((1 2)) & = int_(-infinity)^x q rm(e)^(-2 rm(i) specvar (x - y)) J_-^((2 2)) rm(d) y, &
  J_-^((2 2)) & = 1 - int_(-infinity)^x q^* rm(e)^(2 rm(i) specvar (x - y)) J_-^((1 2)) rm(d) y.
$ <ch2-eq-Volterra-minus-2>
对 $J_+$ 完全类似, 积分路径换成从 $+infinity$ 到 $x$.

#remark[
  上面 Volterra 积分的推导: 考虑到 $rm(e)^(hat(sigma)_3) X = rm(e)^(sigma_3) X rm(e)^(-sigma_3)$, 故有
  $
    J_- & = I + int_(-infinity)^x rm(e)^(-rm(i) specvar (x - y) hat(sigma)_3) (P J_-) rm(d) y = I + int_(-infinity)^x rm(e)^(-rm(i) specvar (x - y) sigma_3) P rm(e)^(rm(i) specvar (x - y) sigma_3) J_- rm(d) y \
    & = I + int_(-infinity)^x mat(, q rm(e)^(-2 rm(i) specvar (x - y)); -q^* rm(e)^(2 rm(i) specvar (x - y)),) J_- rm(d) y,
  $
]

对于上面两方程, 由于积分变量 $y < x$, 可得
$
  abs(rm(e)^(2 rm(i) specvar (x - y))) = rm(e)^(-2 (x - y) Im specvar), quad abs(rm(e)^(-2 rm(i) specvar (x - y))) = rm(e)^(2 (x - y) Im specvar).
$
因此当 $q(x) in L^1(RR)$ 时, 通过构造序列与 Neumann 级数, 可得 $J_-^((1)), J_-^((2))$ 分别在 $CC_(pm)$ 上解析; 对 $J_+$ 因 $y > x$, 不等号反向, 第一、二列分别在 $CC_-, CC_+$ 上解析.

#proof[
  下证 $J_-^((1))$ 的解析性, $J_-^((2))$ 同理可得.

  Step1. 解的存在性: 事实上方程 @ch2-eq-Volterra-minus-1 有如下 Neumann 级数分解
  $
    J_-^((1)) = sum_(n = 0)^infinity c_n(x, specvar), quad
    c_(n + 1) = int_(-infinity)^x mat(0, q; -q^* rm(e)^(2 rm(i) specvar (x - y)), 0) c_n(y, specvar) rm(d) y,
  $ <ch2-eq-Neumann-series>
  其中 $c_0 = (1, 0)^T$. 其分量形式为
  $
    c_(n + 1)^((1))(x, specvar) = int_(-infinity)^x q(y) c_n^((2))(y, specvar) rm(d) y, quad
    c_(n + 1)^((2))(x, specvar) = int_(-infinity)^x rm(e)^(2 rm(i) specvar (x - y)) p(y) c_n^((1))(y, specvar) rm(d) y,
  $
  其中 $c_n = (c_n^((1)), c_n^((2)))^T, p = -q^*$. 由 $c_0^((2)) = 0$ 得 $c_(2 n + 1)^((1)) = c_(2 n)^((2)) = 0$, 故上面方程可简化为
  $
    c_(2 n)^((1))(x, specvar) = int_(-infinity)^x q(y) c_(2 n - 1)^((2))(y, specvar) rm(d) y, quad
    c_(2 n + 1)^((2))(x, specvar) = int_(-infinity)^x rm(e)^(2 rm(i) specvar (x - y)) p(y) c_(2 n)^((1))(y, specvar) rm(d) y.
  $
  对上面方程组进一步简化, 引入如下恒等式
  $
    1/j! int_(-infinity)^x abs(f(xi)) [int_(-infinity)^xi abs(f(eta)) rm(d) eta]^j rm(d) xi
    = & 1/(j + 1)! int_(-infinity)^x rm(d)/(rm(d) xi) [int_(-infinity)^xi abs(f(eta)) rm(d) eta]^(j + 1) rm(d) xi \
    = & 1/(j + 1)! [int_(-infinity)^x abs(f(xi)) rm(d) xi]^(j + 1) quad (f in L^1(RR)).
  $ <ch2-eq-Neumann-identity>
  利用归纳法可证明当 $Im(specvar) >= 0$ 时, 有
  $
    abs(c_(2 n + 1)^((2))) <= (u^(n + 1)(x))/(n + 1)! (v^n(x))/n!, quad abs(c_(2 n)^((1))) <= (u^n(x))/n! (v^n(x))/n!,
  $ <ch2-eq-Neumann-estimate>
  其中
  $ u(x) = int_(-infinity)^x abs(p(y)) rm(d) y, quad v(x) = int_(-infinity)^x abs(q(y)) rm(d) y. $
  事实上, 当 $Im(specvar) >= 0$ 且 $y < x$ 时 $abs(rm(e)^(2 rm(i) specvar (x - y))) <= 1$, 利用 $c_0^((1)) = 1$ 得
  $
    c_1^((2))(x, specvar) = int_(-infinity)^x rm(e)^(2 rm(i) specvar (x - y)) p(y) rm(d) y, quad
    abs(c_1^((2))(x, specvar)) <= int_(-infinity)^x abs(p(y)) rm(d) y = u(x),
  $
  以及
  $
    abs(c_2^((1))(x, specvar)) & <= int_(-infinity)^x abs(q(y)) abs(c_1^((2))(y, specvar)) rm(d) y <= int_(-infinity)^x v'(y) u(y) rm(d) y \
    & = u(x) v(x) - int_(-infinity)^x u'(y) v(y) rm(d) y <= u(x) v(x),
  $
  进而可得
  $
    abs(c_3^((2))(x, specvar)) <= int_(-infinity)^x abs(p) u(y) v(y) rm(d) y = 1/2 u^2(x) v(x) - int_(-infinity)^x 1/2 u^2(y) v'(y) rm(d) y <= 1/2 u^2(x) v(x).
  $
  设 $n <= l$ 时 @ch2-eq-Neumann-estimate 成立, 下证当 $n = l + 1$ 时仍成立. 利用 @ch2-eq-Neumann-identity 得
  $
    abs(c_(2 l + 2)^((1))) & <= int_(-infinity)^x abs(q(y)) (u^(l + 1)(y))/(l + 1)! (v^l(y))/l! rm(d) y <= (u^(l + 1)(x))/(l + 1)! int_(-infinity)^x v'(y) (v^l(y))/l! rm(d) y = (u^(l + 1)(x))/(l + 1)! (v^(l + 1)(x))/(l + 1)!, \
    abs(c_(2 l + 3)^((2))) & <= int_(-infinity)^x abs(p(y)) (u^(l + 1)(y))/(l + 1)! (v^(l + 1)(y))/(l + 1)! rm(d) y <= (v^(l + 1)(x))/(l + 1)! int_(-infinity)^x u'(y) (u^(l + 1)(y))/(l + 1)! rm(d) y = (u^(l + 2)(x))/(l + 2)! (v^(l + 1)(x))/(l + 1)!.
  $ //这里需要仔细证明
  从而 @ch2-eq-Neumann-estimate 得证. 注意到 $abs(q(x)) = abs(p(x))$, 故 $v(x) = u(x)$, @ch2-eq-Neumann-estimate 可化简为
  $
    abs(c_(2 n + 1)^((2))) <= u^(2 n + 1)/(n! (n + 1)!), quad
    abs(c_(2 n)^((1))) <= u^(2 n)/(n! n!).
  $
  当 $q in L^1(RR)$ 时上述级数收敛, 故 Neumann 级数 @ch2-eq-Neumann-series 绝对且一致收敛. 此时 $J_-^((1))$ 在 $Im specvar > 0$ 上解析, 且在 $Im specvar >= 0$ 上连续.

  Step2. 解的唯一性: 设 $tilde(J)_(-)^((1))$ 为方程 @ch2-eq-Volterra-minus-1 的另一个解, 不妨记 $h = J_-^((1)) - tilde(J)_-^((1))$, 则
  $
    h(x, specvar) = int_(-infinity)^x mat(0, q; -q^* rm(e)^(2 rm(i) specvar (x - y)), 0) h(y, specvar) rm(d) y.
  $
  取 $norm(h)(x) = max(abs(h_1(x)), abs(h_2(x)))$. 当 $Im specvar >= 0$ 时 $abs(rm(e)^(2 rm(i) specvar (x - y))) <= 1$ , 故
  $
    norm(h)(x) <= int_(-infinity)^x abs(q) norm(h) rm(d) y.
  $
  由 Grönwall 不等式得 $h equiv 0$. 故 $J_-^((1))$ 为方程的唯一解.
]

// #remark[
//   Neumann 估计中 $1/n!$ 的来源. 设 $f in L^1(RR)$, 考虑有序区域 $-infinity < y_1 < dots.c < y_n < x$ 上的 $n$ 重积分
//   $
//     int_(-infinity)^x abs(f(y_n)) int_(-infinity)^(y_n) abs(f(y_(n - 1))) dots.c int_(-infinity)^(y_2) abs(f(y_1)) rm(d) y_1 dots.c rm(d) y_n.
//   $
//   被积函数 $product_(i = 1)^n abs(f(y_i))$ 关于 $y_1, dots.c, y_n$ 对称, 而有序区域只占全立方体 $(-infinity, x)^n$ 的 $1/n!$, 故上式等于
//   $
//     1/n! [int_(-infinity)^x abs(f(eta)) rm(d) eta]^n.
//   $
//   这正是 @ch2-eq-Neumann-identity 的 $n$ 重版本: 每做一次"给 $c_n$ 再积一次分"的迭代, 就多出一层有序积分, 从而多出因子 $1/n!$. 这也说明 @ch2-eq-Neumann-estimate 中的阶乘不是凑出来的, 而是有序积分的体积因子.
// ] <ch2-rem-ordered-int>

所以可得 $J_-^((1)), J_-^((2))$ 分别在 $CC_+, CC_-$ 上解析. 同理可得 $J_+$ 的第一二列分别在 $CC_-, CC_+$ 上解析. 记作
$ J_+ = mat(J_+^((1 1)), J_+^((1 2)); J_+^((2 1)), J_+^((2 2))) = (J_+^((1)), J_+^((2))) $
由 @ch2-eq-Jost-determinant 可知 $J_(pm)$ 可逆, 且 $det J_(pm) = 1$, 故逆矩阵为其伴随阵:
$ J_(pm)^(-1) = mat(J_(pm)^((2 2)), -J_(pm)^((1 2)); -J_(pm)^((2 1)), J_(pm)^((1 1))). $ <ch2-eq-Jost-inverse>
基于 $J_(pm)$ 的列向量的解析性, 可得 $J_(-)^(-1)$ 的第一、二行分别在 $CC_-, CC_+$ 上解析, $J_+^(-1)$ 的第一、二行分别在 $CC_+, CC_-$ 上解析.
// 这里或许可以写为分行矩阵
// $
//   J_(-)^(-1) = mat(J_(-)^((1 1)), J_(-)^((1 2)); J_(-)^((2 1)), J_(-)^((2 2))) = (J_(-)^((1)), J_(-)^((2))), quad
//   J_(+)^(-1) = mat(J_(+)^((1 1)), J_(+)^((1 2)); J_(+)^((2 1)), J_(+)^((2 2))) = (J_(+)^((1)), J_(+)^((2)))
// $

利用 @ch2-eq-Jost-scattering-relation, @ch2-eq-Jost-columns, @ch2-eq-Jost-inverse 可得谱函数 $S(specvar)$ 的解析性. 由 @ch2-eq-Jost-scattering-relation 可得,
$
  J_+^(-1) J_- = E^(-1) S(specvar) E = mat(s_(1 1)(specvar), rm(e)^(-2 rm(i) theta) s_(1 2)(specvar); rm(e)^(2 rm(i) theta) s_(2 1)(specvar), s_(2 2)(specvar)),
$ // 这里或许写为分行分列比较好
其中对角元不受 $E$ 的左右夹乘影响, 非对角元各带一个相位因子. 于是
$
  s_(1 1)(specvar) = (J_+^(-1) J_-)_(1 1), quad s_(2 2)(specvar) = (J_+^(-1) J_-)_(2 2).
$
可见 $s_(1 1)(specvar)$ 在 $CC_+$ 解析, $s_(2 2)(specvar)$ 在 $CC_-$ 解析, $s_(1 2), s_(2 1)$ 在 $CC_+, CC_-$ 均不解析, 但连续到边界.

=== 对称性

#theorem[
  如上构造的特征函数 $J_(pm)$ 与谱函数 $S(specvar)$ 具有如下对称性
  $
    J_(pm)^(dagger)(x, t, specvar^*) = J_(pm)^(-1)(x, t, specvar), quad S^(dagger)(specvar^*) = S^(-1)(specvar)
  $ <ch2-eq-Jost-symmetry>
]

#proof[
  由 @ch2-eq-Jost-x 有
  $
    J_(pm, x)(x, t, specvar) = -rm(i) specvar [sigma_3, J_(pm)(x, t, specvar)] + P J_(pm)(x, t, specvar).
  $ <ch2-eq-Jost-x-derivative>
  将 $specvar$ 替换为 $specvar^*$, 并共轭转置. 由 $P^(dagger) = -P$ 则有
  $
    J_(pm, x)^(dagger)(x, t, specvar^*) = -rm(i) specvar [sigma_3, J_(pm)^(dagger)(x, t, specvar^*)] - J_(pm)^(dagger)(x, t, specvar^*) P.
  $
  另外对 $J_(pm) J_(pm)^(-1) = I$ 关于 $x$ 求偏导有
  $
    J_(pm, x) J_(pm)^(-1) + J_(pm) J_(pm, x)^(-1) = 0, ==> J_(pm, x)^(-1) = -J_(pm)^(-1) J_(pm, x) J_(pm)^(-1).
  $
  将 @ch2-eq-Jost-x-derivative 代入上式, 并利用 $J_(pm)^(-1)[sigma_3, J_(pm)]J_(pm)^(-1) = -[sigma_3, J_(pm)^(-1)]$, 得
  $
    J_(pm, x)^(-1) = -rm(i) specvar [sigma_3, J_(pm)^(-1)] - J_(pm)^(-1) P.
  $
  比较两式可知 $K = J_(pm)^(dagger)(specvar^*)$ 与 $K = J_(pm)^(-1)(specvar)$ 满足同一个一阶线性方程
  $ K_x + rm(i) specvar [sigma_3, K] = -K P, $
  且有相同的渐近性
  $
    J_(pm)^(dagger)(x, t, specvar^*), J_(pm)^(-1)(x, t, specvar) -> I, quad x -> pm infinity.
  $ <ch2-eq-Jost-hermitian-asymptotic>
  由 Volterra 积分的唯一性, 两者相等, 得到对称关系 $J_(pm)^(dagger)(x, t, specvar^*) = J_(pm)^(-1)(x, t, specvar)$.

  接下来考虑 $S$ 的对称性. 由 @ch2-eq-Jost-scattering-relation 有,
  $
    S(specvar) = E J_+^(-1)(specvar) J_-(specvar) E^(-1).
  $
  注意到 $E(specvar^*)^(dagger) = E(specvar)^(-1)$, 则有
  $
    S^(dagger)(specvar^*) & = (E(specvar^*) J_+^(-1)(specvar^*) J_-(specvar^*) E(specvar^*)^(-1))^(dagger) = E(specvar) J_-(specvar)^(-1) J_+(specvar) E(specvar)^(-1) \
    & = (E(specvar) J_+^(-1)(specvar) J_-(specvar) E(specvar)^(-1))^(-1) = S^(-1)(specvar).
  $
  比较对应元素有
  $
    s_(1 1)^*(specvar^*) = s_(2 2)(specvar), quad s_(1 2)^*(specvar^*) = -s_(2 1)(specvar).
  $ <ch2-eq-scattering-symmetry>
]

== 相关的 RH 问题

=== 规范 RH 问题

基于第 #ref(<ch2-sec-analytic-symmetry>, supplement: none) 节的结论, 我们构造 RH 问题, 引入记号 $H_1 = diag(1, 0), H_2 = diag(0, 1)$,
并定义两个矩阵
$
  P_+(x, t, specvar) & = J_- H_1 + J_+ H_2 = (J_-^((1)), J_+^((2))) = mat(J_-^((1 1)), J_+^((1 2)); J_-^((2 1)), J_+^((2 2))), \
  P_-(x, t, specvar) & = H_1 J_-^(-1) + H_2 J_+^(-1) = mat(J_-^((2 2)), -J_-^((1 2)); -J_+^((2 1)), J_+^((1 1))).
$ <ch2-eq-RHP-P-definition>
因此由 $J_(pm), J_(pm)^(-1)$ 的解析性与渐近性, 直接可得 $P_+$ 在 $CC_+$ 上解析, $P_-$ 在 $CC_-$ 上解析, 且具有如下渐近性
$
  P_+ -> I quad (specvar -> infinity, specvar in overline(CC)_+), quad P_- -> I quad (specvar -> infinity, specvar in overline(CC)_-).
$
由此可证明如下对称关系.

#theorem[
  $P_+(x, t, specvar), P_-(x, t, specvar)$ 具有如下对称性
  $ P_+^(dagger)(x, t, specvar^*) = P_-(x, t, specvar) $ <ch2-eq-RHP-symmetry>
]

#proof[
  利用 @ch2-eq-Jost-hermitian-asymptotic 可得
  $
    P_+^(dagger)(x, t, specvar^*) & = (J_-(x, t, specvar) H_1 + J_+(x, t, specvar) H_2)^(dagger) = H_1 J_-^(dagger)(specvar^*) + H_2 J_+^(dagger)(specvar^*) \
    & = H_1 J_-^(-1)(x, t, specvar) + H_2 J_+^(-1)(x, t, specvar) = P_-(x, t, specvar),
  $
]

#definition[
  概括上面结果, 我们可以得到下面 RH 问题
  $ P_(pm)(x, t, specvar) in C(CC_(pm)) $ <ch2-eq-RHP-analytic>
  $ P_- P_+ = G(x, t, specvar), quad specvar in RR $ <ch2-eq-RHP-jump>
  $ P_(pm) -> I quad specvar -> infinity $ <ch2-eq-RHP-normalization>
  其中跳跃矩阵为
  $
    G(x, t, specvar) = E^(-1) S E
  $ <ch2-eq-RHP-jump-matrix>
  进一步 NLS 方程的解 $q(x, t)$ 可由 RH 问题的解给出
  $
    q(x, t) = 2 rm(i) lim_(specvar -> infinity) (specvar P_+)_(1 2) = 2 rm(i) (P_+^((1)))_(1 2),
  $ <ch2-eq-potential-from-P>
  其中 $P_+ = I + P_+^((1))/specvar + O(specvar^(-2))$.
]

#proof[
  只需证明跳跃关系. 由 @ch2-eq-Jost-scattering-relation 有
  $ J_+^(-1) J_- = E^(-1) S E, quad J_-^(-1) J_+ = E^(-1) S^(-1) E. $
  代入 $P_- P_+$ 并按 $H_1, H_2$ 分块, 注意 $H_j^2 = H_j$, $H_1 H_2 = H_2 H_1 = 0$:
  $
    P_- P_+ & = H_1 J_-^(-1) J_+ H_2 + H_2 J_+^(-1) J_- H_1 + H_1^2 + H_2^2 \
    & = mat(1, (E^(-1) S^(-1) E)_(1 2); (E^(-1) S E)_(2 1), 1) = mat(1, -rm(e)^(-2 rm(i) theta(specvar)) s_(1 2)(specvar); rm(e)^(2 rm(i) theta(specvar)) s_(2 1)(specvar), 1),
  $
  其中用到 $(S^(-1))_(1 2) = -s_(1 2)$ (因 $det S = 1$). 再证行列式. 由 $J_- = J_+ E^(-1) S E$ 得
  $
    P_+ = J_+ [(E^(-1) S E) H_1 + H_2] = J_+ mat(s_(1 1), 0; rm(e)^(2 rm(i) theta) s_(2 1), 1),
  $
  故 $det P_+ = det J_+ dot s_(1 1) = s_(1 1)(specvar)$. 同理
  $
    P_- = [H_1 (E^(-1) S^(-1) E) + H_2] J_+^(-1) = mat(s_(2 2), -rm(e)^(-2 rm(i) theta) s_(1 2); 0, 1) J_+^(-1),
  $
  故 $det P_- = s_(2 2)(specvar)$. 最后, 由 $P_+$ 的展开与 @ch2-eq-potential-reconstruct 即得 @ch2-eq-potential-from-P.
]

=== RH 问题的可解性

下面分两种情况讨论 RH 问题 @ch2-eq-RHP-analytic - @ch2-eq-RHP-normalization 的解.

Case1. 如果
$
  det P_(pm)(specvar) != 0, quad forall specvar in CC_(pm), quad "且" quad det P_(pm)(specvar) != 0, quad specvar in RR,
$ <ch2-eq-RHP-regular>
则称 RH 问题 @ch2-eq-RHP-analytic - @ch2-eq-RHP-normalization 为正则的. 实轴上的非零条件不能省略: $det P_+$ 在实轴上的零点对应谱奇异, 此时 $P_+^(-1)$ 的边界值无界, Plemelj 公式不适用. 将方程 @ch2-eq-RHP-jump 改写为
$ P_+^(-1) - P_- = (I - G) P_+^(-1) := C P_+^(-1), $
由 Plemelj 公式可得
$
  P_+^(-1)(specvar) = I + 1/(2 pi rm(i)) int_(-infinity)^infinity (C(s) P_+^(-1)(s))/(s - specvar) rm(d) s, quad specvar in CC_+.
$ <ch2-eq-Plemelj-scalar>
这里 $C = I - G$ 在实轴上连续且当 $abs(s) -> infinity$ 时趋于零 (因 $s_(1 2), s_(2 1)$ 衰减), 故上述积分收敛.

Case2. 如果条件 @ch2-eq-RHP-regular 不满足, 则称 RH 问题为非正则的. 假设 $det P_(pm)$ 在某些离散的点处为零, 由谱函数对称性 @ch2-eq-scattering-symmetry 有
$ det P_+(specvar) = s_(1 1)(specvar) = s_(2 2)^*(specvar^*) = det P_-(specvar^*), $
故
$ det P_+(specvar) = 0 <==> det P_-(specvar^*) = 0. $
因此 $det P_+(specvar)$ 与 $det P_-(specvar)$ 有相同的零点个数, 且彼此共轭. 即若设 $specvar_j (j = 1, 2, dots.c, N)$ 为 $det P_+(specvar)$ 在 $CC_+$ 上的单零点, 则 $specvar_j^* (j = 1, 2, dots.c, N)$ 为 $det P_-(specvar)$ 在 $CC_-$ 上的单零点.

#remark[
  为什么 $det P_+(specvar_j) = 0$ 会给出一个向量? 因为 $P_+(specvar_j)$ 是 $2 times 2$ 矩阵, 行列式为零等价于两列线性相关, 即存在非零列向量 $w_j$ 使 $P_+(specvar_j) w_j = 0$. 又因为 $specvar_j$ 是 $s_(1 1) = det P_+$ 的简单零点, $P_+(specvar_j)$ 的秩恰为 $1$ (而不是 $0$), 故右零空间是一维的, $w_j$ 在相差非零标量的意义下唯一. 这个一维性在后面把 $P_+ (w_(j, x) + rm(i) specvar_j sigma_3 w_j) = 0$ 化为标量方程时反复用到.
]

由于 $det P_+(specvar_j) = det P_-(specvar_j^*) = 0$, 取 $w_j$ 为 $P_+(specvar_j)$ 的列零向量, 并记 $macron(w)_j := w_j^(dagger)$ (行向量):
$ P_+(specvar_j) w_j = 0, quad macron(w)_j P_-(specvar_j^*) = 0. $ <ch2-eq-RHP-singular>
这里第二个等式不是假设, 而是第一个等式的推论: 对 $P_+(specvar_j) w_j = 0$ 取 Hermitian 转置得 $w_j^(dagger) P_+^(dagger)(specvar_j) = 0$, 再由对称性 @ch2-eq-RHP-symmetry 有 $P_+^(dagger)(specvar_j) = P_-(specvar_j^*)$, 即得
$ macron(w)_j P_-(specvar_j^*) = 0. $ <ch2-eq-RHP-kernel-adjoint>
必须区分 $macron(w)_j = w_j^(dagger)$ 与逐项共轭 $w_j^*$: 前者是行向量, 后者仍是列向量. 下面所有出现 $macron(w)_j$ 的地方都指行向量.

非正则 RH 问题 @ch2-eq-RHP-analytic - @ch2-eq-RHP-normalization 的解可由下面定理给出.

#theorem[Zakharov, Shabat, 1979][
  带有零点结构 @ch2-eq-RHP-singular 的非正则 RH 问题 @ch2-eq-RHP-analytic - @ch2-eq-RHP-normalization 可分解为
  $
    P_+(specvar) = hat(P)_+(specvar) Gamma(specvar), quad P_-(specvar) = Gamma^(-1)(specvar) hat(P)_-(specvar)
  $ <ch2-eq-RHP-decomposition>
  其中
  $
         Gamma(specvar) & = I + sum_(k, j = 1)^N (w_k (M^(-1))_(k j) macron(w)_j)/(specvar - specvar_j^*), \
    Gamma^(-1)(specvar) & = I - sum_(k, j = 1)^N (w_k (M^(-1))_(k j) macron(w)_j)/(specvar - specvar_k),
  $ <ch2-eq-Gamma>
  这里 $M$ 为 $N times N$ 矩阵, 其 $(k, j)$ 元素由下式给定
  $
    M_(k j) = (macron(w)_k w_j)/(specvar_k^* - specvar_j), quad k, j = 1, 2, dots.c, N, quad
    det Gamma(specvar) = product_(k = 1)^N (specvar - specvar_k)/(specvar - specvar_k^*).
  $ <ch2-eq-Gamma-determinant>
  而 $hat(P)_(pm)$ 为正则 RH 问题的唯一解, 且
  + $hat(P)_(pm)$ 在 $CC_(pm)$ 上解析, 在 $CC_(pm)$ 内可逆,
  + $hat(P)_- hat(P)_+ = Gamma(specvar) G(specvar) Gamma^(-1)(specvar), quad specvar in RR$,
  + $hat(P)_(pm)(specvar) -> I, quad specvar -> infinity$.
]

#proof[
  Step0. 为什么要用 $M$. 先设 $Gamma$ 具有"单极点 + 秩一留数"的形式
  $
    Gamma(specvar) = I + sum_(j = 1)^N (xi_j macron(w)_j)/(specvar - specvar_j^*), quad Gamma^(-1)(specvar) = I - sum_(j = 1)^N (xi_j macron(w)_j)/(specvar - specvar_j),
  $ <ch2-eq-Gamma-sum>
  其中 $xi_j$ 为待定的列向量. 要求 $Gamma(specvar_l) w_l = 0$, 代入得
  $
    w_l + sum_(j = 1)^N xi_j (macron(w)_j w_l)/(specvar_l - specvar_j^*) = w_l - sum_(j = 1)^N xi_j M_(j l) = 0,
  $
  即 $sum_j xi_j M_(j l) = w_l, (l = 1, dots.c, N)$. 写成矩阵形式
  $
    (xi_1, dots.c, xi_N) M = (w_1, dots.c, w_N),
  $
  故 $(xi_1, dots.c, xi_N) = (w_1, dots.c, w_N) M^(-1)$, 即 $xi_j = sum_(k = 1)^N w_k (M^(-1))_(k j)$. 代回 @ch2-eq-Gamma-sum 即得 @ch2-eq-Gamma. 这一步同时说明了 $M$ 的指标顺序: 第 $l$ 个方程对应 $M$ 的第 $l$ 列, 故 $M$ 必须右乘在行向量组上.

  Step1. 验证零点结构. 由 $M_(j l) = (macron(w)_j w_l)/(specvar_j^* - specvar_l)$ 得 $(macron(w)_j w_l)/(specvar_l - specvar_j^*) = -M_(j l)$, 于是
  $
    Gamma(specvar_l) w_l = w_l - sum_(k, j = 1)^N w_k (M^(-1))_(k j) M_(j l) = w_l - w_l = 0.
  $
  同理, 由 $(macron(w)_l w_k)/(specvar_l^* - specvar_k) = M_(l k)$,
  $
    macron(w)_l Gamma^(-1)(specvar_l^*) = macron(w)_l - sum_(k, j = 1)^N M_(l k) (M^(-1))_(k j) macron(w)_j = macron(w)_l - macron(w)_l = 0.
  $

  Step2. 计算 $det Gamma$. 先看 $N = 1$: 此时 $Gamma_1(specvar) = I + (specvar_1^* - specvar_1)/(specvar - specvar_1^*) P_1$, 其中 $P_1$ 是秩一投影, 故
  $
    det Gamma_1(specvar) = 1 + (specvar_1^* - specvar_1)/(specvar - specvar_1^*) = (specvar - specvar_1)/(specvar - specvar_1^*).
  $
  对一般的 $N$, 由逐次构造 (见 @ch2-eq-Gamma-single 与 @ch2-eq-Gamma-composition) $Gamma$ 可写成 $N$ 个单项因子 $Gamma_j$ 的乘积, 每个 $Gamma_j$ 都是"单位阵 + 标量乘秩一投影", 故 $det Gamma_j(specvar) = (specvar - specvar_j)/(specvar - specvar_j^*)$. 由行列式的乘法性即得 @ch2-eq-Gamma-determinant. 这里用到逐次构造的乘积与闭式 @ch2-eq-Gamma 相同; 这是 Zakharov-Shabat dressing 的标准结论, 也可由两者在 $specvar_j^*$ 的留数与在 $specvar -> infinity$ 的展开逐项比较直接验证.

  Step3. 极点消去. $Gamma^(-1)$ 只有单极点 $specvar_l$, 留数为 $-w_l rho_l$, 其中 $rho_l = sum_(j = 1)^N (M^(-1))_(l j) macron(w)_j$ 为行向量. 于是
  $
    limits(Res)_(specvar = specvar_l) (P_+ Gamma^(-1)) = -P_+(specvar_l) w_l rho_l = 0,
  $
  故 $hat(P)_+ = P_+ Gamma^(-1)$ 在 $CC_+$ 解析. 同理, $Gamma$ 在 $specvar_l^*$ 的留数为 $xi_l macron(w)_l$, 其中 $xi_l = sum_(k = 1)^N w_k (M^(-1))_(k l)$, 故
  $
    limits(Res)_(specvar = specvar_l^*) (Gamma P_-) = xi_l macron(w)_l P_-(specvar_l^*) = 0,
  $
  即 $hat(P)_- = Gamma P_-$ 在 $CC_-$ 解析.

  Step4. 可逆性. 极点消去只说明 $hat(P)_+$ 解析, 并不说明它可逆; 而正则 RH 问题的求解需要 $det hat(P)_+$ 在 $CC_+$ 内处处非零. 由 @ch2-eq-Gamma-determinant 与 $det P_+ = s_(1 1)$,
  $
    det hat(P)_+(specvar) = s_(1 1)(specvar) product_(l = 1)^N (specvar - specvar_l^*)/(specvar - specvar_l).
  $
  右端在 $CC_+$ 内只在 $specvar = specvar_l$ 处可能为零 (因 $specvar_l^* in CC_-$ 使 $specvar - specvar_l^* != 0$), 而由 $s_(1 1)$ 的简单零点,
  $
    det hat(P)_+(specvar_l) = s'_(1 1)(specvar_l) (specvar_l - specvar_l^*) product_(k != l) (specvar_l - specvar_k^*)/(specvar_l - specvar_k) != 0.
  $
  故 $det hat(P)_+$ 在 $CC_+$ 内无零点, $hat(P)_+$ 在 $CC_+$ 内可逆. 同理 $det hat(P)_-(specvar) = s_(2 2)(specvar) product_(l = 1)^N (specvar - specvar_l)/(specvar - specvar_l^*)$ 在 $CC_-$ 内无零点, $hat(P)_-$ 在 $CC_-$ 内可逆.

  最后, 由分解式与 $P_- P_+ = G$ 直接得
  $
    hat(P)_- hat(P)_+ = Gamma P_- P_+ Gamma^(-1) = Gamma G Gamma^(-1), quad specvar in RR,
  $
  且由 $hat(P)_(pm)$ 的渐近性得 $hat(P)_(pm) -> I (specvar -> infinity)$. 定理得证.
]

#remark[
  用 $N = 1$ 显式验证 @ch2-eq-Gamma. 此时 $M_(1 1) = (macron(w)_1 w_1)/(specvar_1^* - specvar_1)$, 记 $P_1 = (w_1 macron(w)_1)/(macron(w)_1 w_1)$, 则 $P_1$ 是秩一投影 ($P_1^2 = P_1$), 且
  $
    Gamma_1(specvar) = I + (specvar_1^* - specvar_1)/(specvar - specvar_1^*) P_1, quad Gamma_1^(-1)(specvar) = I - (specvar_1^* - specvar_1)/(specvar - specvar_1) P_1.
  $
  直接计算:
  $
    Gamma_1(specvar_1) w_1 = w_1 + (specvar_1^* - specvar_1)/(specvar_1 - specvar_1^*) P_1 w_1 = w_1 - w_1 = 0, quad
    macron(w)_1 Gamma_1^(-1)(specvar_1^*) = macron(w)_1 - (specvar_1^* - specvar_1)/(specvar_1^* - specvar_1) macron(w)_1 P_1 = 0,
  $
  且
  $
    det Gamma_1(specvar) = 1 + (specvar_1^* - specvar_1)/(specvar - specvar_1^*) = (specvar - specvar_1)/(specvar - specvar_1^*),
  $
  与 @ch2-eq-Gamma-determinant 一致. 注意 $Gamma_1$ 是"单位阵 + 标量乘秩一投影", 而不是"标量除 $w_1 macron(w)_1$": 后者是矩阵除矩阵, 没有意义. 用投影表示的好处是 $Gamma_1^(-1)$ 可以直接写出 (两个标量系数之和加乘积为零), 并且 $det Gamma_1 = 1 + "标量系数"$ 只需用到 $P_1$ 的秩为 $1$, 与 $P_1$ 的具体方向无关.
] <ch2-rem-gamma-n1>

特别地, 单零点消去的行列式极限为
$
  lim_(specvar -> specvar_1) s_(1 1)(specvar) (specvar - specvar_1^*)/(specvar - specvar_1) = s'_(1 1)(specvar_1) (specvar_1 - specvar_1^*) != 0,
$ <ch2-eq-zero-limit>
因为 $specvar_1 in CC_+$ 蕴含 $specvar_1 - specvar_1^* = 2 rm(i) Im specvar_1 != 0$, 而简单零点保证 $s'_(1 1)(specvar_1) != 0$. 同理
$
  lim_(specvar -> specvar_1^*) s_(2 2)(specvar) (specvar - specvar_1)/(specvar - specvar_1^*) = s'_(2 2)(specvar_1^*) (specvar_1^* - specvar_1) != 0.
$
这里不能把 $specvar$ 先取成 $specvar_1$ 再算 $(specvar - specvar_1^*)$: 极限值是 $s_(1 1)'(specvar_1) (specvar_1 - specvar_1^*) != 0$, 而不是 $s_(1 1)'(specvar_1) dot 0 = 0$. 简单零点只保证 $s_(1 1)'(specvar_1) != 0$, 而 $specvar_1 - specvar_1^* = 2 rm(i) Im specvar_1$ 也非零, 两个因子都不能丢.

更一般地, 逐次消去 $specvar_1, dots.c, specvar_j$ 后, 记 $R_j^+ = P_+ Gamma_1^(-1) dots.c Gamma_j^(-1)$, 其中
$
  Gamma_j(specvar) = I + (specvar_j^* - specvar_j)/(specvar - specvar_j^*) (v_j macron(v)_j)/(macron(v)_j v_j), quad
  Gamma_j^(-1)(specvar) = I - (specvar_j^* - specvar_j)/(specvar - specvar_j) (v_j macron(v)_j)/(macron(v)_j v_j),
$ <ch2-eq-Gamma-single>
$v_j$ 为 $R_(j - 1)^+$ 在 $specvar_j$ 处的列零向量, 且它与原来的 $w_j$ 相差一个左乘因子
$ w_j = Gamma_1^(-1)(specvar_j) dots.c Gamma_(j - 1)^(-1)(specvar_j) v_j. $
于是
$
  det R_j^+(specvar_k) = s'_(1 1)(specvar_k) (product_(l = 1)^j (specvar_k - specvar_l^*))/(product_(l = 1, l != k)^j (specvar_k - specvar_l)) != 0, quad k = 1, dots.c, j,
$
且 $R_j^+(specvar_(j + 1)) = 0$, 故第 $j + 1$ 个零点可以继续消去. 最后令
$
  Gamma_specvar = Gamma_N dots.c Gamma_1, quad Gamma_specvar^(-1) = Gamma_1^(-1) dots.c Gamma_N^(-1), quad
  hat(P)_+ = P_+ Gamma_specvar^(-1), quad hat(P)_- = Gamma_specvar P_-,
$ <ch2-eq-Gamma-composition>
即得 @ch2-eq-RHP-decomposition 中的分解 (乘积与 @ch2-eq-Gamma 的闭式一致, 也可以直接由 @ch2-eq-Gamma 满足全部零点条件看出).

#remark[
  从 $N = 1$ 到 $N = 2$ 新增的不是"再来一个 $Gamma_1$", 而是两个不可交换的秩一因子. 消去 $specvar_1$ 后, $R_1^+$ 在 $specvar_2$ 处的零向量不再是 $w_2$, 而是 $v_2 = Gamma_1(specvar_2) w_2$ (等价地 $w_2 = Gamma_1^(-1)(specvar_2) v_2$); 因此 $Gamma_2$ 必须用 $v_2$ 构造. 若直接用 $w_2$ 构造 $Gamma_2$, 则 $P_+ Gamma_1^(-1) Gamma_2^(-1)$ 在 $specvar_2$ 处一般不为零. 这就是 $N >= 2$ 时指标最容易写错的地方: 中间步骤用 $v_j$, 最终公式用 $w_j$, 两者之间相差前面所有因子的乘积.
]

== NLS 方程的 $N$ 孤子解

=== 矩阵向量解的时空演化

对方程 @ch2-eq-RHP-singular 第一个式子两边分别对 $x, t$ 求导, 可得
$ P_(+, x) w_j + P_+ w_(j, x) = 0, quad P_(+, t) w_j + P_+ w_(j, t) = 0. $ <ch2-eq-kernel-evolution>
利用 $P_+$ 的定义与 Lax 对 @ch2-eq-Jost-x, @ch2-eq-Jost-t 可得
$
  P_(+, x) & = J_(+, x) H_2 + J_(-, x) H_1 = (-rm(i) specvar [sigma_3, J_+] + P J_+) H_2 + (-rm(i) specvar [sigma_3, J_-] + P J_-) H_1 \
  & = -rm(i) specvar [sigma_3, P_+] + P P_+,
$ <ch2-eq-RHP-P-plus-x>
同理有
$ P_(+, t) = -2 rm(i) specvar^2 [sigma_3, P_+] + Q P_+. $ <ch2-eq-RHP-P-plus-t>
将 @ch2-eq-RHP-P-plus-x, @ch2-eq-RHP-P-plus-t 代入 @ch2-eq-kernel-evolution, 在 $specvar = specvar_j$ 处利用 $P_+ w_j = 0$ 得
$
  (-rm(i) specvar_j [sigma_3, P_+] + P P_+) w_j + P_+ w_(j, x) = 0.
$
由 $[sigma_3, P_+] w_j = sigma_3 P_+ w_j - P_+ sigma_3 w_j = -P_+ sigma_3 w_j$ 与 $P P_+ w_j = 0$, 上式化为
$ P_+ (w_(j, x) + rm(i) specvar_j sigma_3 w_j) = 0. $
由于 $specvar_j$ 是简单零点, $ker P_+(specvar_j)$ 是一维的, 故 $w_(j, x) + rm(i) specvar_j sigma_3 w_j$ 与 $w_j$ 平行, 即等于某个标量乘以 $w_j$. 这个标量可以通过重新选取 $w_j$ 的标量因子 (规范固定) 消去, 于是可令
$
  w_(j, x) + rm(i) specvar_j sigma_3 w_j = 0, quad w_(j, t) + 2 rm(i) specvar_j^2 sigma_3 w_j = 0,
$
故
$
  w_j = rm(e)^(-rm(i) theta(specvar_j) sigma_3) w_(j, 0), quad theta(specvar_j) = specvar_j x + 2 specvar_j^2 t,
$ <ch2-eq-kernel-w-evolution>
其中 $w_(j, 0)$ 为 2 维常向量, 从而
$ macron(w)_j = w_(j, 0)^(dagger) rm(e)^(rm(i) theta(specvar_j^*) sigma_3). $ <ch2-eq-kernel-wbar-evolution>
注意 $t$ 的方程中系数是 $2 rm(i) specvar_j^2$ 而不是 $rm(i) specvar_j^2$: 它来自 @ch2-eq-Jost-t 中的 $2 rm(i) specvar^2 [sigma_3, J]$. 若漏掉因子 $2$, 得到的 $w_j$ 将不满足 Lax 对的 $t$ 部分, 由它所构造的 $P_+$ 也不再给出 NLS 的解 (孤子的速度会错).

=== N 维孤子解公式

由 $P_- P_+ = G$ 得 $P_+^(-1) - P_- = C P_+^(-1)$ (其中 $C = I - G$), 又由 @ch2-eq-RHP-decomposition 与 @ch2-eq-Gamma-composition,
$
  hat(P)_- hat(P)_+ = Gamma_specvar G Gamma_specvar^(-1) =: G_Gamma, quad
  I - G_Gamma = Gamma_specvar C Gamma_specvar^(-1).
$
于是
$
  hat(P)_+^(-1) - hat(P)_- & = (I - hat(P)_- hat(P)_+) hat(P)_+^(-1) = (I - G_Gamma) hat(P)_+^(-1) = Gamma_specvar C Gamma_specvar^(-1) hat(P)_+^(-1).
$
由 Taylor 公式 $1/(s - specvar) = -1/specvar (1/(1 - s/specvar)) = -1/specvar (1 + s/specvar + dots.c)$, 故 Plemelj 公式可写为
$
  hat(P)_+^(-1)(specvar) & = I + 1/(2 pi rm(i)) int_(-infinity)^(+infinity) (Gamma_specvar(s) C(s) Gamma_specvar^(-1)(s) hat(P)_+^(-1)(s))/(s - specvar) rm(d) s \
  & = I - 1/(2 pi rm(i) specvar) int_(-infinity)^(+infinity) Gamma_specvar(s) C(s) Gamma_specvar^(-1)(s) hat(P)_+^(-1)(s) rm(d) s + O(specvar^(-2)).
$
两边取逆 (注意 $hat(P)_+^(-1) = I - hat(P)_+^((1))/specvar + O(specvar^(-2))$, 故 $hat(P)_+ = I + hat(P)_+^((1))/specvar + O(specvar^(-2))$), 得
$
  hat(P)_+(specvar) = I + 1/(2 pi rm(i) specvar) int_(-infinity)^(+infinity) Gamma_specvar(s) C(s) Gamma_specvar^(-1)(s) hat(P)_+^(-1)(s) rm(d) s + O(specvar^(-2)).
$
再由
$
  Gamma_specvar(specvar) = I + 1/specvar sum_(k, j = 1)^N w_k (M^(-1))_(k j) macron(w)_j + O(specvar^(-2))
$ <ch2-eq-Gamma-asymptotic>
及 $P_+ = hat(P)_+ Gamma_specvar$, 比较 $specvar^(-1)$ 的系数得
$
  P_+^((1)) = 1/(2 pi rm(i)) int_(-infinity)^(+infinity) Gamma_specvar(s) C(s) Gamma_specvar^(-1)(s) hat(P)_+^(-1)(s) rm(d) s + sum_(k, j = 1)^N w_k (M^(-1))_(k j) macron(w)_j.
$
特别的, 当散射数据 $s_(1 2) = s_(2 1) = 0$ 时 $G = I$, $C = 0$, 故 $hat(P)_+ = hat(P)_- = I$, $P_+ = Gamma_specvar$, $P_- = Gamma_specvar^(-1)$, 上式简化为
$
  P_+^((1)) = sum_(k, j = 1)^N w_k (M^(-1))_(k j) macron(w)_j.
$ <ch2-eq-RHP-P1>
不妨取 $lambda_j = -rm(i)(specvar_j x + 2 specvar_j^2 t)$ (即 $lambda_j = -rm(i) theta(specvar_j)$), 并取 $w_(j, 0) = (c_j, 1)^T$, 则有
$
  w_j = mat(rm(e)^(lambda_j), ; , rm(e)^(-lambda_j)) mat(c_j; 1) = mat(c_j rm(e)^(lambda_j); rm(e)^(-lambda_j)),
$
从而
$ macron(w)_j = w_(j, 0)^(dagger) rm(e)^(lambda_j^* sigma_3) = (c_j^* rm(e)^(lambda_j^*), rm(e)^(-lambda_j^*)). $
故
$
  M_(k, j) = (macron(w)_k w_j)/(specvar_k^* - specvar_j) = 1/(specvar_k^* - specvar_j) (c_k^* c_j rm(e)^(lambda_k^* + lambda_j) + rm(e)^(-(lambda_k^* + lambda_j))).
$
再由 @ch2-eq-Gamma-asymptotic 与 @ch2-eq-potential-from-P,
$
  q(x, t) & = 2 rm(i) lim_(specvar -> infinity) (specvar P_+)_(1 2) = 2 rm(i) (P_+^((1)))_(1 2) \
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
  det mat(0, a^T; b, M) = det M dot (0 - a^T M^(-1) b) = -det M sum_(k, j = 1)^N c_k rm(e)^(lambda_k - lambda_j^*) (M^(-1))_(k j).
$ <ch2-eq-soliton-bordered-determinant>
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
  用 $N = 1$ 回验符号与因子. 记 $specvar_1 = xi + rm(i) eta (eta > 0)$, $c_1 = rm(e)^(sigma + rm(i) delta)$, 则
  $ lambda_1 = eta X - rm(i) phi, quad X = x + 4 xi t, quad phi = xi x + 2 (xi^2 - eta^2) t. $
  由 @ch2-eq-NLS-soliton,
  $
    q = 2 rm(i) c_1 rm(e)^(lambda_1 - lambda_1^*)/(M_(1 1)) = 2 eta rm(e)^(rm(i) delta - 2 rm(i) phi) op("sech")(2 eta X + sigma),
  $
  这正是聚焦 NLS 方程的标准亮孤子解: 振幅 $2 eta$, 速度 $-4 xi$, 中心由 $sigma$ 决定, 相位为 $-2 xi x - 4 (xi^2 - eta^2) t + delta$. 这一步同时检验了 $lambda_j$ 的符号、$M$ 的分母 $specvar_k^* - specvar_j$ 以及 $q = -2 rm(i) (det R)/(det M)$ 前的系数: 三者中任何一个出错, 都会使 $abs(q)$ 的峰值或相位符号与标准解不符.
] <ch2-rem-n1-check>

== 从谱数据到单孤子波形 <ch2-sec-spectral-waveform>

前几节完成了“谱数据 → RH 问题 → 位势”的构造. 本节把 $N = 1$ 的显式公式翻译成波形参数, 作为附录 A 的一般词典在局部 NLS 上的具体实现; 更系统的定义与证明见 @app-def-soliton-parameters 与 @app-thm-one-soliton.

#figure(
  ch2-spectral-plane(),
  caption: [$specvar$ 平面上的简单零点 $specvar_j in C^+$ 与共轭零点 $specvar_j^* in C^-$; 实轴为跳跃曲线, $J_-$ 的第一列与 $J_+$ 的第二列在 $C^+$ 解析.],
) <ch2-fig-spectral-plane>

=== 单孤子参数字典

设 $specvar_1 = xi + rm(i) eta$, $eta > 0$, 并取 $c_1 = rm(e)^(sigma + rm(i) delta)$. 由 @ch2-rem-n1-check, 单孤子解可写成
$
  q(x, t) = 2 eta rm(e)^(rm(i)(delta - 2 xi x - 4 (xi^2 - eta^2) t)) op("sech")(2 eta (x + 4 xi t) + sigma).
$ <ch2-eq-one-soliton-dictionary>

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

$P_+$ 在 $CC_+$ 的简单零点 $specvar_k$ 对应空间谱问题的 $L^2$ 束缚态: 对应的 Jost 列解按 $rm(e)^(-eta_k abs(x))$ 衰减, 孤子振幅为 $2 eta_k$, 速度为 $-4 xi_k$. 在无反射、无谱奇异、零点简单的标准假设下, $N$ 个简单零点对应 $N$ 个渐近孤子分量; $N=1$ 时就是单个孤子, $N>=2$ 时这一对应要在 $t -> plus.minus infinity$ 的渐近意义下理解. 其证明与一般陈述见 @app-thm-bound-states.

运动与静止由 $xi$ 决定: $xi = 0$ 时 $V = 0$, 孤子静止, 中心固定在 $-sigma/(2 eta)$; $xi != 0$ 时孤子以速度 $-4 xi$ 匀速移动. 相位的时间频率为 $-4 (xi^2 - eta^2)$, 空间频率为 $-2 xi$; 当 $xi != 0$ 时相位速度 $2 (xi^2 - eta^2) / xi$ 一般不等于群速度 $V$, 因此“波形移动”和“载波相位移动”不是同一件事.

#remark[
  对 $N >= 2$, @ch2-eq-NLS-soliton 仍给出显式解, 但“每个谱点对应一个独立孤子”只在 $t -> plus.minus infinity$ 的渐近意义下成立; 有限时刻的交叉项、$det M$ 的零点与碰撞需要单独分析. 本节的波形词典不应被直接线性叠加到多孤子情形. 相关条件见 @app-prop-N-soliton-regular 与 @app-rem-nonlocal-adaptation.
]
