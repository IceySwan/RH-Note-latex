#import "/styles/lib.typ": *

= RH 方法求解零边界的 NLS 方程 <ch2-ZC-NLS>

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
$ rm(i) q_t(x, t) + q_(x x)(x, t) + 2 q(x, t) abs(q(x, t))^2 = 0 $ <ch2-eq-Focus-NLS>
满足的初值问题 $q(x, 0) = q_0(x) in cal(S)(RR)$, 其中 $cal(S)(RR)$ 表示 Schwartz 空间.

方程 @ch2-eq-Focus-NLS 具有如下矩阵形式的 Lax 对
$ psi_x = -rm(i) z sigma_3 psi + P psi $ <ch2-eq-Focus-NLS-Lax-x>
$ psi_t = -2 rm(i) z^2 sigma_3 psi + Q psi $ <ch2-eq-Focus-NLS-Lax-t>
其中
$
  P = mat(, q; -q^*,), quad
  Q = mat(rm(i) abs(q)^2, rm(i) q_x; rm(i) q_x^*, -rm(i) abs(q)^2) + 2 z P
$
满足零曲率方程 $U_t - V_x + [U, V] = 0$, 即
$ (P - rm(i) z sigma_3)_t - (Q - 2 rm(i) z^2 sigma_3)_x + [P - rm(i) z sigma_3, Q - 2 rm(i) z^2 sigma_3] = 0 $

=== 渐进性

由于 $q_0(x) in cal(S)(RR)$, 且 $q(x, t), q_x(x, t) -> 0, (x -> infinity)$, 故 x 足够大时, $P, Q$ 可忽略, 从而 Lax 对 @ch2-eq-Focus-NLS-Lax-x - @ch2-eq-Focus-NLS-Lax-t 可近似为
$ psi_x ~ -rm(i) z sigma_3 psi, quad psi_t ~ -2 rm(i) z^2 sigma_3 psi $
可得渐进形式的 Jost 解 $psi = e^(-rm(i) theta(z) sigma_3), (x -> infinity)$, 其中 $theta(z) = z x + 2 z^2 t$. 下面为表示方便, 不妨记 $E := e^(rm(i) theta(z) sigma_3)$, 做变换 $J(x, t, z) = psi(x, t, z) E$, 则有
$
  // 这里有问题!!!
  E^(-1) = e^(-rm(i) theta(z) sigma_3), quad J(x, t, z) -> I (x -> infinity)
$ <ch2-eq-mu-asymptomatic>
则可得
$
  J_x = psi_x E + psi E (rm(i) sigma_3 z) \
  J_t = psi_t E + psi E (2 rm(i) sigma_3 z^2)
$
带入 Lax 对 @ch2-eq-Focus-NLS-Lax-x - @ch2-eq-Focus-NLS-Lax-t 可得
$
  J_x = (P psi - rm(i) z sigma_3 psi) E + psi E (rm(i) sigma_3 z) \
  J_t = (Q psi - 2 rm(i) z^2 sigma_3 psi) E + psi E (2 rm(i) hat(sigma)_3 z^2)
$
故有
$ J_x = P J - rm(i) z [sigma_3, J] ==> J_x + rm(i) z [sigma_3, J] = P J $ <ch2-eq-Focus-NLS-Lax-x-Asymptotic>
同理可得
$ J_t + 2 rm(i) z^2 [sigma_3, J] = Q J $ <ch2-eq-Focus-NLS-Lax-t-Asymptotic>
由 @ch2-eq-Focus-NLS-Lax-x-Asymptotic 可得
$
  J_x + rm(i) z hat(sigma) J & = P J \
  e^(rm(i) theta(z) hat(sigma_3)) J_x + rm(i) z hat(sigma)_3 e^(rm(i) theta(z) hat(sigma_3)) J & = e^(rm(i) theta(z) hat(sigma)_3) P J
$
其中 $hat(sigma)_3 X = [sigma_3, X], e^(rm(i) theta(z) hat(sigma)_3) X = E X E^(-1)$, 为表示方便不妨记 $hat(E) = e^(rm(i) theta(z) hat(sigma)_3)$. 易得 Lax 对的全微分形式
$ rm(d)(hat(E) J) = hat(E) [ (P rm(d) x + Q rm(d) t) J ] $ <ch2-eq-diffision-mu>
为构造规范的 Riemann-Hilbert 问题, 即其解在 $z -> infinity$ 时渐进于单位阵, 现只需证明 $J -> I (z -> infinity)$.

#proof[
  将 $J$ 在无穷远点 Taylor 展开
  $ J = J^((0)) + 1/z J^((1)) + dots.c = J^((0)) + O(z^(-1)) $ <ch2-eq-mu-Taylor>
  其中 $J^((0)), J^((1))$ 与 $z$ 无关, 将上式代入 @ch2-eq-Focus-NLS-Lax-x-Asymptotic, @ch2-eq-Focus-NLS-Lax-t-Asymptotic 比较 $z$ 的次数可得
  $
        [J^((0)) + O(z^(-1))]_x + rm(i) z [sigma_3, J^((0)) + J^((1))/z + O(z^(-2))] & = P[J^((0)) + O(z^(-1))] \
    [J^((0)) + O(z^(-1))]_t + 2 rm(i) z^2 [sigma_3, J^((0)) + J^((1))/z + O(z^(-2))] & = (Q_0 + 2 z P)[J^((0)) + O(z^(-1))]
  $
  可得 $x$ 部分:
  $
    cases(
      z\: & quad [sigma_3, J^((0))] = 0,
      z^0\: & quad J^((0)) + 2 rm(i) z [sigma_3, J^((1))] = P J^((0)),
      delim: #none,
    )
    ==> J^((0)) "为对角阵"
  $
  $t$ 部分:
  $
    cases(
      z^2\: & quad [sigma_3, J^((0))] = 0,
      z\: & quad rm(i) [sigma_3, J^((1))] = P J^((0)),
      delim: #none,
    )
    ==> J_x^((0)) = 0
  $ <ch2-eq-mu-Taylor-t-z>
  故 $J^((0))$ 为与 $x$ 无关的对角矩阵, 因此 @ch2-eq-mu-Taylor 对 $x, z$ 同时取极限, 并交换极限顺序可得
  $ lim_(z -> infinity) lim_(x -> infinity) J = lim_(x -> infinity) lim_(z -> infinity) (J^((0)) + O(z^((-1)))) $
  利用 @ch2-eq-mu-asymptomatic, @ch2-eq-mu-Taylor 可得 $J^((0)) = I$, 故 $J -> I (z -> infinity)$.
]

再将 $J^((0)) = I$ 带入 @ch2-eq-mu-Taylor-t-z 比较矩阵对角元素得
$ q(x, t) = 2 rm(i) (J^((1)))_(1 2) = 2 rm(i) lim_(z -> infinity) (z J)_(1 2) $

#remark[
  上式可将 NLS 方程与特征函数联系起来, 接下来将特征函数与 RH 问题建立联系. 从而 NLS 方程的解可用 RH 问题的解表示, 然后通过 RH 问题反接触 NLS 方程的解, 即
  $ "NLS" harpoons.rtlb "特征函数" harpoons.rtlb "RH 问题" $
]

== 解析性与对称性 <ch2-sec-analytic-symmetry>

由于 @ch2-eq-diffision-mu 为全微分形式, 积分与路径无关, 故选择两个特殊路径:
$ (-infinity, t) -> (x, t), quad (+infinity, t) -> (x, t) $
因此可获得 Lax 对 @ch2-eq-Focus-NLS-Lax-x-Asymptotic, @ch2-eq-Focus-NLS-Lax-t-Asymptotic 的两个特征函数
$
  J_- = I + integral_(-infinity)^x e^(-rm(i) z (x - y) sigma_3) P J_- rm(d) x, quad J_+ = I - integral_(+infinity)^x e^(-rm(i) z (x - y) sigma_3) P J_+ rm(d) x
$ <ch2-eq-integral-mu>

#proof[
  由 @ch2-eq-diffision-mu, 由 $(hat(E) J)_x = hat(E) P J$ 可得
  $
        hat(E) J |_(-infinity)^x & = integral_(-infinity)^x hat(E) P J rm(d) y \
    "LHS" = hat(E) J - hat(E) I, & quad "RHS" = integral_(-infinity)^x e^(rm(i)(z y + z^2 t) hat(sigma)_3) P J rm(d) y
  $
  两边同时乘以 $hat(E)^(-1)$, 即得 $J_-$, 同理可得 $J_+$ .
]

显然, 其仍具有如下性质
$ J_-, J_+ -> I (x -> pm infinity), quad J_-, J_+ -> I (z -> +infinity) $
由于 $psi_- = J_- E^(-1), psi_+ = J_+ E^(-1)$, 为 Lax 对的两个解, 而 Lax 对为一节齐次线性方程组, 故这两个解线性相关, 故有
$
  J_-(x, t, z) = J_+(x, t, z) hat(E) S(z), quad
  S(z) = mat(s_(1 1)(z), s_(1 2)(z); s_(2 1)(z), s_(2 2)(z))
$ <ch2-eq-eig-mu-relationship>
其中矩阵 $S(z)$ 与 $x, t$ 无关, 称为谱函数矩阵.

再由 $J = psi E$ 可知 $det(J_±) = det(psi_±)$. 又因为 $tr(P - rm(i) z sigma_3) = tr(Q - 2 rm(i) z^2 sigma_3) = 0$, 由 Abel 定理可得
$ det(psi_±)_x = det(psi_±)_t = 0 $
故有 $det(J_±)_x = det(J_±)_t = 0$, 这说明 $det(J_±)$ 与 $x, t$ 无关, 再由渐进性可得
$ det(J_±) = lim_(abs(x) -> infinity) det(J_±) = 1 $ <ch2-eq-mu-det>
故对 @ch2-eq-eig-mu-relationship 两边取行列式有 $det S(z) = 1$.

=== 解析性

下面我们考虑特征函数 $J_-, J_+$ 和谱矩阵 $S(z)$ 的解析性, 记 $J_-$ 的第一二列分别为
$ J_- = mat(J_-^(1 1), J_-^(1 2); J_-^(2 1), J_-^(2 2)) = (J_-^+, J_-^-) $ <ch2-eq-mu-1-matrix>
则由积分方程 @ch2-eq-integral-mu 可得如下 Voltarra 积分方程
$
  J_-^+(x, t, z) = (1, 0)^T - integral_(-infinity)^x mat(1, ; , e^(rm(i) z (x - y))) P J_-^+ rm(d) y
$ <ch2-eq-Voltarra-mu-1>
$
  J_-^-(x, t, z) = (0, 1)^T - integral_(-infinity)^x mat(e^(-rm(i) z (x - y)), ; , 1) P J_-^- rm(d) y
$ <ch2-eq-Voltarra-mu-2>
对于上面两方程, 由于积分变量 $y < x$, 可得
$
  e^(2 rm(i) Z (x - y)) = e^(2 rm(i) (x - y) op("Re")(z)) e^(-2 rm(i) (x - y) op("Im")(z)), quad e^(-2 rm(i) Z (x - y)) = e^(-2 rm(i) (x - y) op("Re")(z)) e^(2 rm(i) (x - y) op("Im")(z))
$
因此当 $q(x) in L^1(RR)$ 时, 通过构造序列与 Neumann 级数, 可得 $J_-^+, J_-^-$ 分别在 $CC_±$ 解析性.

#remark[
  上面 Voltarra 积分的推导: 考虑到 $e^(hat(sigma)_3) X = e^(sigma_3) X e^(-sigma_3)$, 故有
  $
    J_- & = I + integral_(-infinity)^x e^(-rm(i) z (x - y) hat(sigma)_3) P J_- rm(d) y = I + integral_(-infinity)^x e^(-rm(i) z (x - y) sigma_3) P e^(rm(i) z (x - y) sigma_3) J_- rm(d) y \
    & = I + integral_(-infinity)^x mat(, q e^(2 rm(i) z (x - y)); -q^* e^(-2 rm(i) z (x - y)),) J_- rm(d) y
  $
  故 $J_-^+ = , quad J_-^- =$
]

#proof[
  下证 $J_-^+$ 的解析性.

  Step1. 解的存在性: 事实上方程 @ch2-eq-Voltarra-mu-1 有如下 Neumann 级数分解
  $
    J_-^+ = sum_(n=0)^infinity c_n(x, z), quad c_(n+1) = integral_(-infinity)^x mat(1, ; , e^(rm(i) z (x - y))) P c_n(y, z) rm(d) y
  $ <ch2-eq-Neumann-series-mu-1-plus>
  其分量形式为
  $
    c_(n+1)^((1))(x, z) = integral_(-infinity)^x q(y) c_n^((2))(y, z) rm(d) y, quad c_(n+1)^((2))(x, z) = integral_(-infinity)^x e^(2 rm(i) z (x - y)) p(y) c_n^((1))(y, z) rm(d) y
  $
  其中 $c_(n+1) = (c_(n+1)^((1)), c_(n+1)^((2)))^T, p = -q^*$. 由 $c_0^((2)) = 0 ==> c_(2n+1)^((1)) = c_(2n)^((2)) = 0$, 故上面方程可简化为
  $
    c_(2n)^((1))(x, z) = integral_(-infinity)^x q(y) c_(2n-1)^((2))(y, z) rm(d) y, quad c_(2n+1)^((2))(x, z) = integral_(-infinity)^x e^(2 rm(i) z (x - y)) p(y) c_(2n)^((1))(y, z) rm(d) y
  $ <ch2-eq-Neumann-series-coefficient>
  对上面方程组进一步简化, 引入如下恒等式
  $
    & 1/j! integral_(-infinity)^x abs(f(xi)) [integral_(-infinity)^xi abs(f(eta))]^j rm(d) xi = 1/(j+1)! integral_(-infinity)^x d/(d xi) [integral_(-infinity)^xi abs(f(eta))]^(j+1) rm(d) xi \
    = & 1/(j+1)! [integral_(-infinity)^x abs(f(xi)) d xi]^(j+1) quad (f in L^1(RR))
  $ <ch2-eq-Neumann-series-coefficient-identity>
  利用归纳法可证明当 $op("Im")(z) > 0$ 时, 有
  $
    abs(c_(2n+1)^((2))) = (u^(n+1)(x))/(n+1)! (v^n(x))/n!, quad abs(c_(2n)^((1))) = (u^n(x))/n! (v^n(x))/n!
  $ <ch2-eq-Recurrence-relation>
  其中
  $ u(x) = integral_(-infinity)^x abs(p(y)) rm(d) y, quad v(x) = integral_(-infinity)^x abs(q(y)) rm(d) y $
  事实上, 当 $op("Im")(z) > 0$ 时, $abs(e^(2 rm(i) z (x - y))) <= 1$, 利用 $c_0^((1)) = 1$, 由 @ch2-eq-Recurrence-relation 可得
  $
    c_1^((2))(x, y) = integral_(-infinity)^x e^(2 rm(i) z (x - y)) p(y) rm(d) y, quad c_2^((1))(x, y) = integral_(-infinity)^x e^(2 rm(i) z (x - y)) q(y) c_1^((2)) rm(d) y
  $
  又由 $u(x) >= 0, v(x) >= 0$, 有 $c_1^((2)) <= v(x)$
  $
    abs(c_2^((1))(x, y)) & <= integral_(-infinity)^x abs(q) c_1^((2))(y, z) rm(d) y <= integral_(-infinity)^x abs(q) v(y) rm(d) y = integral_(-infinity)^x v'(y) u(y) rm(d) y \
    & = u(x) v(x) - integral_(-infinity)^x u'(y) v(y) rm(d) y <= u(x) v(x)
  $
  进而可得
  $
    abs(c_3^((2))(x, z)) & <= integral_(-infinity)^x abs(p) c_2^((1))(y, z) rm(d) y <= integral_(-infinity)^x abs(p) u(y) v(y) rm(d) y \
    & <= integral_(-infinity)^x u'(y) u(y) v(y) rm(d) y = 1/2 u^2(x) v(x) - integral_(-infinity)^x 1/2 u^2(x) v'(x) rm(d) y <= 1/2 u^2(x) v(x)
  $
  不妨设对于 $k <= l$ 时满足 $abs(c_(2l+1)^((2))) <= (u^(l+1)(x))/(l+1)! (v^l(x))/l!, abs(c_(2l)^((1))) <= (u^l(x))/l! (v^l(x))/l!$, 下证对于 $k = l + 1$ 仍成立, 利用 @ch2-eq-Neumann-series-coefficient-identity 可得
  $
    abs(c_(2l+2)^((1))) <= integral_(-infinity)^x abs(q(y)) (u^(l+1)(y))/(l+1)! (v^l(y))/l! rm(d) y <= integral_(-infinity)^x v'(y) (u^(l+1)(y))/(l+1)! (v^l(y))/l! rm(d) y = u^(l+1)/(l+1)! v^(l+1)/(l+1)!
  $
  及
  $
    abs(c_(2l+3)^((2))) <= integral_(-infinity)^x abs(p(y)) (u^(l+1)(y))/(l+1)! (v^l(y))/l! rm(d) y <= integral_(-infinity)^x u'(y) (u^(l+1)(y))/(l+1)! (v^l(y))/l! rm(d) y = u^(l+2)/(l+2)! v^(l+1)/(l+1)!
  $
  从而上述 @ch2-eq-Neumann-series-coefficient 得证. 注意到 $abs(q(x)) = abs(p(x))$, 则 $v(x) = u(x)$, 故 @ch2-eq-Neumann-series-coefficient 可化简为
  $ abs(c_(2n+1)^((2))) <= u^(2n+1)/(n! (n+1)!), quad abs(c_(2n)^((1))) <= u^(2n)/(n! n!) $
  当 $q in L^1(RR)$ 时, 有 $u(x)$ 的上述级数均收敛, 故 Neumann 级数 $sum_(n=1)^infinity c_n(x, z)$ 绝对收敛, 此时 $J_-^+$ 在 $op("Im") z > 0$ 上解析, 且在 $op("Im") z >= 0$ 上连续.

  Step2. 解的唯一性: 不妨设 $tilde(J)_-^+$ 为方程 @ch2-eq-Voltarra-mu-1 的另一个解, 不妨设 $h = J_-^+ - tilde(J)_-^+$, 则有
  $
    norm(h(x, t, z)) = norm(integral_(-infinity)^x mat(1, ; , e^(rm(i) z (x - y))) P h rm(d) y) <= 4 integral_(-infinity)^x abs(q) norm(h) rm(d) y
  $
  由 Grönwall 不等式可得 $h = 0$, 故 $J_-^+$ 为方程的唯一解, 同理可得 $J_-^-$ 的解析性.
]

所以可得 $J_-^+, J_-^-$ 分别在 $CC_+, CC_-$ 上解析. 同理可得 $J_+$ 的第一二列分别在 $CC_-, CC_+$ 上解析. 记作
$ J_+ = mat(J_+^((1 1)), J_+^((1 2)); J_+^((2 1)), J_+^((2 2))) = (J_+^-, J_+^+) $
由 @ch2-eq-mu-det 可知, $J_-, J_+$ 可逆, 且逆矩阵为其伴随阵, 另外基于 $J_-, J_+$ 的列向量函数的解析性, 可得 $J_-^(-1)$ 的第一二行在 $CC_-, CC_+$ 上解析, $J_+^(-1)$ 的第一二行在 $CC_+, CC_-$ 上解析. 记为
$
  J_-^(-1) = mat(J_-^((2 2)), -J_-^((2 1)); -J_-^((1 2)), J_-^((1 1))) = mat(-hat(J_-^-); hat(J_-^+)), quad J_+^(-1) = mat(J_+^((2 2)), -J_+^((2 1)); -J_+^((1 2)), J_+^((1 1))) = mat(-hat(J_+^+); hat(J_+^-))
$ <ch2-eq-mu-1-2-inverse-matrix>
利用 @ch2-eq-eig-mu-relationship, @ch2-eq-mu-1-matrix, @ch2-eq-mu-1-2-inverse-matrix 可得谱函数 $S(z)$ 的解析性
$
  S(z) = J_+^(-1) J_- = mat(-hat(J_+^+); hat(J_+^-)) (J_-^+, J_-^-) = mat(-hat(J_+^+) J_-^+, -hat(J_+^+) J_-^-; hat(J_+^-) J_-^+, hat(J_+^-) J_-^-)
$
可见 $s_(1 1)(z)$ 在 $CC_+$ 解析, $s_(2 2)(z)$ 在 $CC_-$ 解析, $s_(1 2), s_(2 1)$ 在 $CC_+, CC_-$ 均不解析, 但连续到边界.

=== 对称性

#theorem[
  如上构造的特征函数 $J_-, J_+$ 与谱函数 $S(z)$ 具有如下对称性
  $ J_±^dagger(x, t, z^*) = J_±^(-1)(x, t, z), quad S^dagger(z^*) = S^(-1)(z) $
]

#proof[
  由 @ch2-eq-Focus-NLS-Lax-x-Asymptotic 有
  $ J_(±, x)(x, t, z) = rm(i) z [sigma_3, J_±(x, t, z)] = P J_±(x, t, z) $ <ch2-eq-mu-diff-x>
  将 $z$ 替换为 $z^*$, 并在两边同时取 Hermite 共轭, 则有
  $ J_(±, x)^dagger(x, t, z^*) + rm(i) z [sigma_3, J_±^dagger(X, t, z^*)] = J_±^dagger(x, t, z^*) P^dagger $
  由于 $P^dagger = -P$, 故上式可化为
  $ J_(±, x)^dagger(x, t, z^*) + rm(i) z [sigma_3, J_±^dagger(X, t, z^*)] = -J_±^dagger(x, t, z^*) P $
  另外对于 $J_± dot J_±^(-1) = I$ 对 $x$ 求偏导有
  $ J_(±, x) J_±^(-1) + J_± J_(±, x)^(-1) = 0 ==> J_(±, x)^(-1) = -J_±^(-1) J_(±, x) J_±^(-1) $
  将 @ch2-eq-mu-diff-x 带入上式有
  $
    J_(±, x)^(-1) = -J_±^(-1) (P J_±(x, t, z) - rm(i) z [sigma_3, J_±(x, t, z)]) J_±^(-1)(x, t, z) ==> J_(±, x)^(-1) + rm(i) z [sigma_3, J_±^(-1)] = J_±^(-1) P
  $
  由 @ch2-eq-Voltarra-mu-1, @ch2-eq-Neumann-series-mu-1-plus 可得 $J_±^dagger, J_±^(-1)$ 满足相同的一次线性微分方程, 具有相同的渐进性, 又因为
  $ J_±^dagger(x, t, z^*), J_±^(-1)(x, t, z) -> I, quad abs(x) -> infinity $ <ch2-eq-mu-Hermitian-asymptotic>
  因此两者相等, 得到对称关系 $J_±^dagger(x, t, z^*) = J_±^(-1)(x, t, z)$. 接下来考虑 $S$ 的对称性, 将 @ch2-eq-eig-mu-relationship 改写为
  $ S(z) = e^(rm(i) theta(z) hat(sigma)_3) (J_+^(-1) J_-) = hat(E)(J_+^(-1) J_-) $
  由 @ch2-eq-mu-Hermitian-asymptotic 可得如下
  $
    S(z^*)^dagger = e^(rm(i) theta(z^*) sigma_3) (J_+^(-1) J_-) e^(-rm(i) theta(z^*)) = E J_+^(-1) J_- E^(-1) = E J_-^dagger (J_+^(-1))^dagger E^(-1) = E J_-^dagger J_+ E^(-1) = S(z)^(-1)
  $
  比较对应元素, 有
  $ s_(1 1)^*(z^*) = s_(2 2)(z), s_(1 2)^*(z^*) = -s_(2 1)(z) $ <ch2-eq-S-symmetry>
]

== 相关的 RH 问题

=== 规范 RH 问题

基于第 #ref(<ch2-sec-analytic-symmetry>, supplement: none) 节的结论, 我们构造 RH 问题, 引入记号
$ H_1 = mat(1, ; , 0), quad H_2 = mat(0, ; , 1) $
并定义两个矩阵
$
  P_+(x, t, z) = J_- H_1 + J_+ H_2 = mat(J_-^((1 1)), J_+^((1 2)); J_-^((2 1)), J_+^((2 2))) = (J_-^+, J_+^+) \
  P_-(x, t, z) = H_1 J_-^(-1) + H_2 J_+^(-1) = mat(J_-^((2 2)), -J_-^((1 2)); -J_+^((2 1)), J_+^((1 1))) = mat(hat(J)_-^-; hat(J)_+^-)
$
则由 $J_±, J_±^(-1)$ 的解析性与渐进性, 直接可得 $P_+$ 在 $CC_+$ 上解析, $P_-$ 在 $CC_-$ 上解析, 且具有如下渐进性
$ P_+, P_- -> I quad abs(x) -> infinity $
由此可证明如下对称关系

#theorem[
  $P_+(x, t, z), P_-(x, t, z)$ 具有如下对称性
  $ P_+^dagger(x, t, z^*) = P_-(x, t, z) $ <ch2-eq-P-symmetry>
]

#proof[
  利用 @ch2-eq-mu-Hermitian-asymptotic 可得
  $
    P_+^dagger(x, t, z^*) & = (J_-(x, t, z) H_1 + J_+(x, t, z) H_2)^dagger = H_1 J_-^dagger(z^*) + H_2 J_+^dagger(z^*) \
                          & = H_1 J_-^(-1)(x, t, z) + H_2 J_+^(-1)(x, t, z) = P_-(x, t, z)
  $
]

#definition[
  概括上面结果, 我们可以得到下面 RH 问题
  $ P_±(x, t, z) in C(CC_±) $ <ch2-eq-RHP-1>
  $ P_- P_+ = G(x, t, z) quad z in RR $ <ch2-eq-RHP-2>
  $ P_± -> I quad z -> infinity $ <ch2-eq-RHP-3>
  其中跳跃矩阵为
  $ G(x, t, z) = hat(E)^(-1) mat(1, -S_(1 2)(z); S_(2 1)(z), 1) $
  进一步 NLS 方程的解 $q(x, t)$ 可由 RH 问题的解给出
  $ q(x, t) = 2 rm(i) lim_(z -> infinity) (z P_+)_(1 2) = 2 rm(i) (P_+^((1)))_(1 2) $
  其中 $P_+ = I + P_+^((1))/z + O(z^(-2))$
]

#proof[
  只需证明跳跃关系即可, 注意到 $hat(E) H_j = H_j, (j = 1, 2)$ 和 @ch2-eq-eig-mu-relationship 可得
  $
    G & = P_- P_+ = (H_1 J_-^(-1) + H_2 J_+^(-1))(J_- H_1 + J_+ H_2) \
      & = [H_1 (hat(E)^(-1) S^(-1)) J_+^(-1) + H_2 J_+^(-1)] [J_+ (hat(E)^(-1) S) H_1 + J_+ H_2] \
      & = hat(E)^(-1) [(H_1 S^(-1) + H_2)(S H_1 + H_2)] = hat(E)^(-1) mat(1, -S_(1 2)(z); S_(2 1)(z), 1)
  $
  直接计算可得
  $
    det(P_+) & = det(J_- H_1 + J_+ H_2) = det(J_+ hat(E)^(-1) S H_1 + J_+ H_2) \
             & = det(J_+) det((hat(E)^(-1) S) H_1 + J_+ H_2) = s_(1 1)(z)
  $
  同理, 有 $det(P_-) = s_(2 2)(z)$
]

=== RH 问题的可解性

下面分两种情况讨论 RH 问题 @ch2-eq-RHP-1 - @ch2-eq-RHP-3 的解

Case1. 如果
$ det P_±(z) != 0 (forall z in CC), $ <ch2-eq-RHP-regular>
则称 RH 问题 @ch2-eq-RHP-1 - @ch2-eq-RHP-3 为正则的, 将方程 @ch2-eq-RHP-2 改写为
$ P_+^(-1) - P_- = (I - G) P_+^(-1) := hat(C) P_+^(-1) $
由 Plemelj 公式可得
$
  P_+ = I + 1/(2 pi rm(i)) integral_(-infinity)^infinity (hat(C)(x, t, z) P_+^(-1)(x, t, z))/(s - z) rm(d) s, quad z in CC_+
$

Case2. 如果条件 @ch2-eq-RHP-regular 不满足, 则称 RH 问题为非正则的, 假设 $det P_±$ 在某些离散的点处为零, 由谱函数对称性 @ch2-eq-S-symmetry 有
$ det P_+(z) = s_(1 1)(z) = s_(2 2)^*(z^*) = det P_-^*(z^*) = det P_-(z^*) $
故
$ det P_+(z) = 0 <==> det P_-(Z^*) = 0, $
因此 $det P_+(z)$ 与 $det P_-(z)$ 有相同的零点个数, 且彼此共轭. 即若设 $z_j (j = 1, 2, dots.h, N)$ 为 $det P_+(z)$ 在 $CC_+$ 上的单零点, 则 $z_j^* (j = 1, 2, dots.h, N)$ 为 $det P_-(z)$ 在 $CC_-$ 上的单零点.

由于 $det P_+(z_j) = det P_-(z_j^*) = 0$, 假设 $w_j, w_j^*$ 分别为下列线性方程组的解
$ P_+(z_j) w_j(z_j) = 0, quad w_j^*(z_j^*) P_-(z_j^*) = 0 $ <ch2-eq-RHP-singular>
对上式取共轭转置, 则有 $w_j^dagger(z_j) P_+^dagger(z_j) = 0$, 再利用对称性 @ch2-eq-P-symmetry 有
$ w_j^dagger(z_j) P_-(z_j^*) = 0 $ <ch2-eq-RHP-singular-Hermitian>
比较可得 $w_j^dagger(z) = w_j^*(z^*)$.

非正则 RH 问题 @ch2-eq-RHP-1 - @ch2-eq-RHP-3 的解可由下面定理给出

#theorem[Zakharov, Shabat, 1979][
  带有零点结构 @ch2-eq-RHP-singular 的非正则 RH 问题 @ch2-eq-RHP-1 - @ch2-eq-RHP-3 可分解为
  $ P_+(z) = hat(P_+)(z) Gamma(z), quad P_-(z) = Gamma^(-1)(z) hat(P_-)(z) $ <ch2-eq-RHP-decomposition>
  其中
  $
    Gamma(z) = I + sum_(k, j = 1)^N (w_k (M^(-1))_(k j) w_j^*)/(z - z_j^*), quad Gamma(z)^(-) = I - sum_(k, j = 1)^N (w_k (M^(-1))_(k j) w_j^*)/(z - z_k)
  $ <ch2-eq-Gamma>
  这里 $M$ 为 $N times N$ 矩阵, 其 $(k, j)$ 元素由下式给定
  $
    M_(k j) = (w_k^* w_j)/(z_k^* - z_j), quad k, j = 1, 2, dots.h, N, quad det Gamma(z) = product_(k=1)^N (z - z_k)/(z - z_k^*)
  $
  而 $hat(P_±)$ 为正则 RH 问题的唯一解, 且
  + $hat(P_±)$ 在 $CC_+$ 上解析,
  + $hat(P_-) hat(P_+) = Gamma(z) G Gamma^(-1)(z), z in RR$
  + $hat(P_±)(z) -> I, quad z -> infinity$,
]

#proof[
  非正则 RH 问题 @ch2-eq-RHP-1 - @ch2-eq-RHP-3 是由于 $2 N$ 个离散谱上的 $det P_+(z_j) = det P_-(Z_(j^*)) = 0 (j = 1, 2, dots.h, N)$ 造成的. 所以主要任务是消除这些零点结构, 并且去除 $P_+(z_j), P_-(z_j^*)$ 在 $z_j, z_j^*$ 上的零点结构, 为此需定义单极点矩阵
  $ Gamma_1(z) = I + (z_1^* - z_1)/(z - z_1^*) dot (w_1 w_1^*)/(w_1^* w_1) $
  其具有如下性质
  $
    F_1^(-1)(z) & = I - (z_1^* - z_1)/(z - z_1) dot (w_1 w_1^*)/(w_1^* w_1) \
    det Gamma_1(z) & = (z - z_1)/(z - z_1^*), quad det Gamma_1^(-1)(z) = (z - z_1^*)/(z - z_1) \
    Gamma_1(z_1) w_1 & = w_1 + (z_1^* - z_1)/(z_1 - z_1^*) dot (w_1 w_1^*)/(w_1^* w_1) dot w_1 = (z^* - z_1)/(z - z_1^*) (w_1 (w_1^* w_1))/(w^* w_1) = w_1 - w_1 = 0 \
    w_1^* Gamma_1^(-1)(z_1^*) & = w_1^* - (z_1^* - z_1)/(z^* - z_1) dot (w_1^* w_1)/(w_1^* w_1) dot w_1^* = w_1^* - w_1^* = 0
  $
  令 $x_j = (w_1 w_1^*)/(w_1^* w_1)$, 则 $x_j$ 为投影算子, 即 $x_j^2 = x_j$, 由上定义知 $x_j$ 为一阶矩阵, 故与矩阵 $"diga"{1, 0}$ 相似, 既有可逆阵 $T_j$ 使得 $T_j^(-1) x_j T_j = diag{1, 0}$, 从而有
  $
    Gamma_1(z) = det(I + (z_1^* - z_1)/(z - z_1^*) T_j^(-1) X_j T_j) = mat(delim: "|", 1 + (z_1^* - z_1)/(z - z_1^*), 0; 0, 1) = (z - z_1)/(z - z_1^*)
  $
  定义矩阵函数 $R_1^+(z) = P_+(z) Gamma_+^(-1)(z), R_1^(-1) = Gamma_1(z) P_-(z)$, 由 @ch2-eq-RHP-singular - @ch2-eq-RHP-singular-Hermitian 知
  $
    limits(op("Res"))_(z = z_1) R_1^+(z) & = limits(op("Res"))_(z = z_1) (P_+(z) - P_+(z) (z_1^* - z_1)/(z - z_1) (w_1 w_1^*)/(w_1^* w_1)) = -(z_1^* - z_1)/(w_1 w_1^*) (P_+(z) w_1) w_1^* = 0 \
    limits(op("Res"))_(z = z_1^*) R_1^(-1)(z) & = limits(op("Res"))_(z = z_(!)^*) (P_1(z) + (z_1^* - z_1)/(z - z_1) (w_1 w_1^*)/(w_1^* w_1) P_-(z)) = -(z_1^* - z_1)/(w_1^* w_1) w_1 (w_1^* P_-(z_1^*)) = 0
  $
  因此 $R_1^+(z), R_1^-(z)$ 分别在 $CC_+, CC_-$ 上解析, 且
  $
    det R_1^+(z_1) & = lim_(z -> z_1) [det P_+(z) dot det Gamma_1^(-1)(z)] = lim_(z -> z_1) s_(1 1)(z) (z - z_1^*)/(z - z_1) \
    & = lim_(z -> z_1) (s_(1 1)(z) - s_(1 1)(z_1))/(z - z_1) (z - z^*) <== (s_(1 1)(z) = 0) \
    & = lim_(z -> z_1) s'_(1 1)(z) (z - z_1^*) = 0 \
    det R_1^(-1)(z_1^*) & = lim_(z -> z_1^*) [det Gamma_1(z) dot det P_-(z)] = lim_(z -> z_1^*) (z - z_1)/(z - z_1^*) s_(2 2)(z) = lim_(z -> z_1^*) s'_(2 2)(z) (z - z_1) = 0
  $
  这说明 $R_1^+(z), R_1^-(z)$ 分别在 $z = z_1, z = z_1^*$ 不再具有零点结构, 然后去除其在 $z_2, z_2^*$ 上的零点结构, 由于
  $
         det R_1^+(z_2) & = det P_+(z_2) det Gamma_1^(-1)(z_2) = s_(1 1)(z_2) (z_2 - z_1^*)/(z_2 - z_1) = 0 \
    det R_1^(-1)(z_2^*) & = det Gamma_1(z_2^*) det P_-(z_2^*) = (z_2^* - z_1)/(z_2^* - z_1) s_(2 2)(z_2^*) = 0
  $
  因此, 下列齐次线性方程组有非零解, 即存在 $v_2(z_2), v_2^*(z_2^*)$, 使得
  $
    R_1^+(z_2) v(z_2) = P_+(z_2) Gamma_1^(-1)(z_2) v_2(z_2) = 0, quad v_2^*(z_2^*) R_1^(-1)(z_2^*) = v_2^*(z_2^*) Gamma_1(z_2^*) P_-(z_2^*) = 0
  $
  与 @ch2-eq-RHP-singular 比较可得
  $ w_2(z_2) = Gamma_1^(-1)(z_2) v_2(z_2), quad w_2^*(z_2^*) = v_2^*(z_2^*) Gamma_1(z_2^*) $
  为去除 $R_1^+(z_2), R_1^-(z_2^*)$ 在 $z_2, z_2^*$ 上的零点结构, 令
  $
    Gamma_2(z) & = I + (z_2^* - z_2)/(z - z_2^*) dot (v_2 v_2^*)/(v_2^* v_2), quad det Gamma_2(z) = (z - z_2)/(z - z_2^*) \
    Gamma_2^(-1)(z) & = I - (z_2^* - z_2)/(z - z_2) dot (v_2 v_2^*)/(v_2^* v_2), quad det Gamma_2^(-1) = (z - z_2^*)/(z - z_2) \
    R_2^+(z) & = P_1^+(z) Gamma_2^(-1)(z) = P_1^+(z) Gamma_1^(-1)(z) Gamma_2^(-1)(z) \
    R_2^(-1)(z) & = Gamma_2(z) P_1^(-1)(z) = Gamma_2(z) Gamma_1(z) P_1^(-1)(z)
  $
  则
  $
    limits(op("Res"))_(z = z_2) R_2^+(z) = limits(op("Res"))_(z = z_2) [(P_+(z) - P_+(z) (z_1^* - z_1)/(z - z_1) dot (w_1 w_1^*)/(w_2^* w_1)) (I - (z_1^* - z_1)/(z - z_1) dot (w_1 w_1^*)/(v_2^* v_1))] = -(z_2^* - z_1 R_1(z_2) v_2 v_2^*)/(v_2^* v_2)
  $
  同理 $limits(op("Res"))_(z = z_2^*) R_2^(-1)(z) = 0$, 由此可得 $R_2^+(z), R_2^(-1)(z)$ 分别在在 $z = z_1, z_2, z = z_1^*, z_2^*$ 上无零点结构, 则
  $
      det R_2^+(z_j) & = lim_(z -> z_j) [det P_+(z) det Gamma_1^(-1)(z) det Gamma_2^(-1)(z)] \
                     & = lim_(z -> z_j) S_(1 1)(z) (z - z_1^*)/(z - z_1) dot (z - z_2^*)/(z - z_2) \
                     & = s'_(1 1)(z_j) ((z_j - z_1^*)(z_j - z_2^*))/(z_j - z_k) != 0 \
    det R_2^-(z_j^*) & != 0 quad (k = 1, 2, k != z)
  $
  更一般的, 可得
  $
            w_j & = Gamma_1^(-1)(z_j) dots.c Gamma_(j-1)^(-1)(z_j) dot v_j(z_j) \
          w_j^* & = v_j^*(z_j^*) dot Gamma_1(z_j^*) dots.c Gamma_(j-1)(z_j^*) \
       R_j^+(z) & = P_+(z) dot Gamma_1^(-1)(z) dots.c Gamma_j^(-1)(z) \
    R_j^(-1)(z) & = Gamma_j(z) dots.c Gamma_1(z) dot P_-(z)
  $
  其中
  $
    Gamma_j(z) = I + (z_j^* - z_j)/(z - z_j^*) dot (v_j v_j^*)/(v_j^* v_j), quad Gamma_j^(-1)(z) = I - (z_j^* - z_j)/(z - z_j) dot (v_j v_j^*)/(v_j^* v_j)
  $ <ch2-eq-Gamma-j>
  则 $R_j^+(z), R_j^(-1)(z)$ 在 $CC_+, CC_-$ 上解析, 且在 $z_k, z_k^* (k = 1, 2, dots.h, j)$ 上无零点结构, 即
  $
    det R_j^+(z_k) = s'_(1 1)(z_k) (product_(l=1)^j (z_k - z_l^*))/(product_(l=1, l != k)^j (z_k - z_l)) != 0 \
    det R_j^(-1)(z_k^*) = s'_(2 2)(z_k^*) (product_(l=1)^j (z_k^* - z_l))/(product_(l=1, l != k)^j (z_k^* - z_l)) != 0
    quad (k = 1, 2, dots.c, j)
  $
  而
  $
         det R_j^+(z_(j+1)) & = s_(1 1)(z_(j+1)) product_(j=1)^j (z_(j+1) - z_k^*)/(z_(j+1) - z_k) = 0 \
    det R_j^(-1)(z_(j+1)^*) & = s_(2 2)(z_(j+1)^*) product_(j=1)^j (z_(j+1)^* - z_k)/(z_(j+1)^* - z_k) = 0
  $
  最后令
  $
    Gamma_z = Gamma_N(z) dots.c Gamma_1(z), quad Gamma_z^(-1) = Gamma_1^(-1)(z) dots.c Gamma_N^(-1)(z)
  $ <ch2-eq-Gamma-composition>
  $ hat(P_+)(z) = P_+(z) Gamma_z^(-1)(z), quad hat(P_-)(z) = Gamma_z(z) P_-(z) $
  则 $hat(P_+)(z), hat(P_-)(z)$ 在 $CC_+, CC_-$ 上解析, 且在 $z_j, z_j^* (j = 1, 2, dots.c, N)$ 上无零点结构 (实际上在解析区域内无零点结构), 即
  $ det hat(P_+)(z_k) != 0, quad det hat(P_-)(z_k^*) != 0 quad (k = 1, 2, dots.c, N) $
  得到分解 @ch2-eq-RHP-decomposition. 下证 @ch2-eq-Gamma. 注意到 $Gamma(z), Gamma^(-1)(z)$ 分别为具有单极点 $z_j, z_j^* (1 <= j <= N)$ 的亚纯函数, 以及分解 @ch2-eq-Gamma-j, @ch2-eq-Gamma-composition, 寻找的向量使得
  $
    Gamma(z) = I + sum_(j=1)^N (xi_j w_j^*)/(z - z_j^*), quad Gamma^(-1)(z) = I - sum_(j=1)^N (w_j^* xi_j)/(z - z_j)
  $ <ch2-eq-Gamma-expRession>
  注意到 $Gamma(z) Gamma^(-1)(z) = I$ 对任意 $z$ 都成立, 当然也在 $z = z_k$ 处成立, 即 $Gamma(z) Gamma^(-1)(z) = I$ 在 $z = z_k$ 处正则, 为保证 $Gamma(z) Gamma^(-1)(z) = I$ 在 $z = z_k$ 处成立, 只需让其留数为 $0$, 因此利用 @ch2-eq-Gamma-expRession 可得
  $
    0 & = limits(op("Res"))_(z = z_k) [Gamma(z) Gamma^(-1)(z)] = limits(op("Res"))_(z = z_k) (Gamma(z) - sum_(j=1)^N Gamma(z) (w_j xi_j^*)/(z - z_j)) = -Gamma(z_k) w_k xi_k^* \
    & - (I + sum_(j=1)^N (xi_j w_j^*)/(z_k - z_j^*)) w_k xi_k^* = (-w_k + sum_(j=1)^N (w_j^* w_k)/(z_j^* - z_k) xi_j^*) xi_k^*
  $
  对上式两边同时作用 $xi_k$, 则有
  $
    (-w_k + sum_(j=1)^N (w_j^* w_k)/(z_j^* - z_k) xi_j) abs(xi_k)^2 = 0 ==> -w_k + sum_(j=1)^N (w_j^* w_k)/(z_j^* - z_k) xi_j = 0 quad (1 <= k <= N)
  $
  将上式改写为 $xi_1, xi_2, dots.c, xi_N$ 的分块矩阵形式的线性方程组, 则有
  $ (xi_1, xi_2, dots.c, xi_N) M = (w_1^*, w_2^*, dots.c, w_N^*) $
  其中 $M = (M_(k j))_(N times N)$, 其中 $M_(k j) = (w_k^* w_j)/(z_k^* - z_j)$ 则
  $
    cases(
      (w_1^* w_1)/(z_1^* - z_1) xi_1 + (w_2^* w_1)/(z_2^* - z_1) xi_2 + dots.c + (w_N^* w_1)/(z_N^* - z_1) xi_N = w_1,
      (w_1^* w_2)/(z_1^* - z_2) xi_1 + (w_2^* w_2)/(z_2^* - z_2) xi_2 + dots.c + (w_N^* w_2)/(z_N^* - z_2) xi_N = w_2,
      dots.v,
      (w_1^* w_N)/(z_1^* - z_N) xi_1 + (w_2^* w_N)/(z_2^* - z_N) xi_2 + dots.c + (w_N^* w_N)/(z_N^* - z_N) xi_N = w_N,
    )
    ==> M = mat(
      (w_1^* w_1)/(z_1^* - z_1), (w_1^* w_2)/(z_1^* - z_2), dots.c, (w_1^* w_N)/(z_1^* - z_N);
      (w_2^* w_1)/(z_2^* - z_1), (w_2^* w_2)/(z_2^* - z_2), dots.c, (w_2^* w_N)/(z_2^* - z_2);
      dots.v, dots.v, dots.down, dots.v;
      (w_N^* w_1)/(z_N^* - z_1), (w_N^* w_2)/(z_N^* - z_2), dots.c, (w_N^* w_N)/(z_N^* - z_N);
    )
  $
  可得 $xi_j = sum_(k=1)^N (M^(-1))_(k j) w_k$. 最后将其带入 @ch2-eq-Gamma-expRession 得到 @ch2-eq-Gamma
]

== NLS 方程的 $N$ 孤子解

=== 矩阵向量解的时空演化

对方程 @ch2-eq-RHP-singular 第一个式子两边分别对 $x, t$ 求导, 可得
$ P_(+, x) w_j + P_+ w_(j, x) = 0, quad P_(+, t) w_j + P_+ w_(j, t) = 0 $ <ch2-eq-Focus-NLS-Lax-x-t-Asymptotic>
利用 $P_+$ 的定义与 Lax 对 @ch2-eq-Focus-NLS-Lax-x-Asymptotic, @ch2-eq-Focus-NLS-Lax-t-Asymptotic 可得
$
  P_(+, x) & = J_(-, x) H_1 + J_(+, x) H_2 = (rm(i) z_j [sigma_3, J_-] + P J_-) H_1 + (-rm(i) z_j [sigma_3, J_+] + P J_+) H_2 \
  & - rm(i) z_j (J_- sigma_3 H_1 - J_+ sigma_3 H_2 + sigma_3 J_- H_1 + sigma_3 J_+ H_2) + P J_- H_1 + P J_+ H_2 \
  & = -rm(i) z [sigma_3, p_+] + P P_+
$ <ch2-eq-P-x>
同理有
$ P_(+, t) = -rm(i) z_j^2 [sigma_3, P_+] + Q P_+ $ <ch2-eq-P-t>
将 @ch2-eq-P-x, @ch2-eq-P-t 代入 @ch2-eq-Focus-NLS-Lax-x-t-Asymptotic 且由于 $P_+ w_j = 0, w_j P = 0$, 有
$
  (-rm(i) z_j [sigma_3, P_+] + P P_+) w_j + P_+ w_(j, x) = 0 ==> rm(i) z_j P_+ sigma_3 w_j + P_+ w_(j, x) = 0 ==> P_+(w_(j, x) + rm(i) z_j sigma_3 w_j) = 0
$
同理有 $P_+(w_(j, t) + rm(i) z_j^2 sigma_3 w_j) = 0$.
$
  cases(
    w_(j, x) + rm(i) z_j sigma_3 w_j = 0,
    w_(j, t) + rm(i) z_j^2 sigma_3 w_j = 0,
  )
  ==> w_j = e^(-rm(i) theta(z_j) sigma_3) w_(j, 0), quad (j = 1, 2, dots.c, N)
$
其中 $w_(j, 0)$ 为 2 维常向量, 从而 $w_j^* = w_(j, 0)^dagger e^(rm(i) theta(z_j^*) sigma_3)$.

=== N 维孤子解公式

已知 $P_- P_+ = G ==> P_+^(-1) - P_- = hat(G) P_+$ (其中 $I - G = hat(G)$), 且 $hat(P_-)(z) hat(P_+)(z) = Gamma(z) G Gamma^(-1)(z) (z in RR)$, 可得
$
  hat(P_+^(-1)) - hat(P_-) & = (I - hat(P_-) hat(P_+)) hat(P_+^(-1)) = (I - Gamma(z) G Gamma^(-1)(z)) hat(P_+^(-1)) = (Gamma(z) Gamma^(-1)(z) - Gamma(z) G Gamma^(-1)(z)) hat(P_+^(-1)) \
  & = Gamma(z) (I - G) Gamma^(-1)(z) hat(P_+^(-1)) = Gamma(z) hat(G) Gamma^(-1)(z) hat(P_+^(-1))
$
由 Taylor 公式 $1/(s - z) = -1/z (1/(1 - s/z)) = -1/z (1 + s/z + dots.c)$, 故 Plemelj 公式可写为
$
  hat(P_+^(-1)) & = I + 1/(2 pi rm(i)) integral_(-infinity)^(+infinity) (Gamma(z) hat(G) Gamma^(-1)(z) hat(P_+^(-1)))/(s - z) rm(d) s \
  & = I - 1/(2 pi rm(i) z) integral_(-infinity)^(+infinity) (1 + s/z + (s/z)^2 + dots.c) Gamma(z) hat(G) Gamma^(-1)(z) hat(P_+^(-1)) rm(d) s \
  & = I - 1/(2 pi rm(i) z) integral_(-infinity)^(+infinity) Gamma(z) hat(G) Gamma^(-1)(z) hat(P_+^(-1)) rm(d) s + O(z^(-2))
$
由 $(I - A)^(-1) = I + A + A^2 + dots.c, (P^(-1) = I + A/z + dots.h, P = B/z + dots.h)$, 可得
$
  hat(P_+) = I + 1/(2 pi rm(i) z) integral_(-infinity)^(+infinity) Gamma(z) hat(G) Gamma^(-1)(z) hat(P_+) rm(d) s + O(z^(-2))
$
再由
$
  Gamma(z) = I + sum_(k, j = 1)^N (w_k (M^(-1))_(k j) w_j^*)/(z - z_j^*) ==> Gamma(z) = I + 1/z sum_(k, j = 1)^N w_k (M^(-1))_(k j) w_j^* + O(z^(-2))
$ <ch2-eq-Gamma-Asymptotic>
将上渐进式带入 @ch2-eq-RHP-decomposition, 比较 $z^(-1)$ 的次数可得
$
  P_+^((1)) = 1/(2 pi rm(i)) integral_(-infinity)^(+infinity) Gamma(z) hat(G) Gamma^(-1)(z) hat(P_+^(-1)) rm(d) s = sum_(k, j = 1)^N w_k (M^(-1))_(k j) w_j^*
$ <ch2-eq-P-plus-1>
特别的, 当散射数据 $S_(1 2) = S_(2 1) = 0$ 时, 有 $hat(G) = I - G = 0$. 故上式 @ch2-eq-P-plus-1 可简化为
$ P_+^(-1) = sum_(k, j = 1)^N w_k (M^(-1))_(k j) w_j^* $
不妨取 $lambda_j = -rm(i)(z_j x + 2 z_j^2 t)$, 并取 $w_(j, 0) = (c_j, 1)^T$, 则有
$ w_j = mat(e^(lambda_j), ; , e^(-lambda_j)) mat(c_j; 1) = mat(c_j e^(lambda_j); e^(-lambda_j)) $
从而 $w_j^* = w_(j, 0)^* dot e^lambda_j sigma_3 = (c_j^* e^(lambda_j^*), e^(-lambda_j))$. 故
$
  M_(k, j) = (w_k^* w_j)/(z_k^* - z_j) = 1/(z_k^* - z_j) (c_k^* c_j e^(lambda_k^* + lambda_j) + e^(-lambda_k - lambda_j))
$
再由 @ch2-eq-Gamma-Asymptotic
$
  q(x, t) & = 2 rm(i) lim_(z -> infinity) (z P_+)_(1 2) = 2 rm(i) (P_+^((1)))_(1 2) \
  & = 2 rm(i) sum_(k, j)^N (w_k w_j^*)_(1 2) (M^(-1))_(k j) = 2 rm(i) sum_(k, j)^N c_k e^(lambda_k - lambda_j^*) (M^(-1))_(k j)
$ <ch2-eq-NLS-N-soliton>
令
$
  R = mat(
    0, c_1 e^(lambda_1), dots.c, c_N e^(lambda_N);
    e^(-lambda_1^*), M_(1 1), dots.c, M_(1 N);
    dots.v, dots.v, dots.down, dots.v;
    e^(-lambda_N^*), M_(N 1), dots.c, M_(N N);
  )
$
则
$
  det R & = sum_(k=1)^N (-1)^(k+2) c_k e^(lambda_k) det mat(
            e^(-lambda_1^*), M_(1 1), dots.c, M_(1, k-1), M_(1, k+1), dots.c, M_(1 N);
            dots.v, dots.v, dots.down, dots.v, dots.v, dots.down, dots.v;
            e^(-lambda_N^*), M_(N 1), dots.c, M_(N, k-1), M_(N, k+1), dots.c, M_(N N);
          ) \
        & = sum_(k=1)^N (-1)^(k+2) c_k e^(lambda_k) sum_(j=1)^N e^(-lambda_j^*) det underline(
            mat(
              M_(1 1), dots.c, M_(1, k-1), M_(1, k+1), dots.c, M_(1 N);
              dots.v, dots.down, dots.v, dots.v, dots.down, dots.v;
              M_(N 1), dots.c, M_(N, k-1), M_(N, k+1), dots.c, M_(N N);
            )
          ) := Delta \
        & = sum_(k=1)^N (-1)^(k+j+3) c_k e^(lambda_k - lambda_j^*) det(Delta) \
  // \overset{\mathclap{\text{这是较长的文本，需要等号自适应}}}{=}
        & = -c_k e^(lambda_k - lambda_j^* (M^*)_(j k)) quad <== ((M^*)_(j k) - (-1)^(k+j) det(Delta)) \
        & = -det M sum c_k e^(lambda_k - lambda_j^*) quad <== ((M^(-1))_(j k) (M^*) = det(M) M^(-1))
$
因此
$ sum_(k=1)^N c_k e^(lambda_k - lambda_j^*) (M^(-1))_(j k) = -(det R)/(det M) $ <ch2-eq-q>
将 @ch2-eq-q 带入 @ch2-eq-NLS-N-soliton 可得 NLS 方程的 N 孤子解
$ q = -2 rm(i) (det R)/(det M) $
