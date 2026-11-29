#import "/styles/lib.typ": *

= $3 times 3$ AKNS 方程组的逆时空约化

现在我们将眼光转向 $3 times 3$ 逆时空非局域 AKNS 系统, 读者在学完本章节后会更加体会到如何利用 RH 方法处理反散射数据的对称性求解逆时空问题. 本章分为四个部分,
1. 首先介绍 $3 times 3$ AKNS 方程组的约化, 这一部分基本照抄了君言师姐的论文;
2. 利用 RH 方法求解耦合 NLS 方程的 $N$ 孤子解, 这部分参考了王灯山的论文 @Wang2010JMP;
3. 证明了特征值问题对称性与 RH 问题对称性的等价性, 这一部分用以回答上一章的 @ch3-prob-RH-eigenvalue-consistency: 为何特征值和特征向量的对称性可替换 $N$ 孤子解相关参数? 这部分为笔者的原创内容;
4. 介绍利用 RH 方法求解 $3 times 3$ 逆时空 NLS 方程组的 N 孤子解, 构成了笔者的第一篇文章.

== AKNS 方程组的约化

首先考虑 $3 times 3$ AKNS 系统, 它的 Lax 对为
$ Phi_x = U Phi = (-rm(i) specvar Lambda + Q) Phi, $ <ch4-eq-AKNS-Lax-x>
$ Phi_t = V Phi = (2 rm(i) specvar^2 Lambda + R) Phi, $ <ch4-eq-AKNS-Lax-t>
其中 $R = -2 specvar Q + rm(i)(Q^2 + Q_x) Lambda$, 且
$
  Q = mat(
    0, 0, p;
    0, 0, q;
    -r_1, -r_2, 0;
  ), quad
  Lambda = mat(
    -1, 0, 0;
    0, -1, 0;
    0, 0, 1;
  )
$
其中 $r_1 = a p_1 + b q_1, r_2 = c p_1 + d q_1$, 这里 $p_1$ 可能为 $p, p(-x), p(-t), p(-x, -t)$ 及其共轭, $q_1$ 同理, 且 $a, b, c, d in CC$ 为任意复数. 此时零曲率方程 $U_t - V_x + [U, V] = 0$ 等价于 $rm(i) Q_t Lambda + Q_(x x) - 2 Q^3 = 0$, 则得到四分量方程
$
  (13): & quad rm(i) p_t + p_(x x) + 2 p (p r_1 + q r_2) = 0, \
  (23): & quad rm(i) q_t + q_(x x) + 2 q (p r_1 + q r_2) = 0, \
  (31): & quad -rm(i) r_(1 t) + r_(1 x x) + 2 r_1 (p r_1 + q r_2) = 0, \
  (32): & quad -rm(i) r_(2 t) + r_(2 x x) + 2 r_2 (p r_1 + q r_2) = 0.
$<ch4-eq-AKNS-components>

#remark[
  令 $S=Q^2+Q_x$, 则 $R=-2 specvar Q+rm(i) S Lambda$. 把
  $ U=-rm(i) specvar Lambda+Q, quad V=2 rm(i) specvar^2 Lambda+R $
  代入零曲率 $U_t-V_x+[U,V]=0$, 得
  $
    U_t-V_x+[U,V]
    &= Q_t-R_x-rm(i) specvar[Lambda,R]+2 rm(i) specvar^2[Q,Lambda]+[Q,R] \
    &= Q_t-rm(i) S_x Lambda+rm(i)[Q,S Lambda]
       + specvar(2Q_x+[Lambda,S Lambda])
       + 2 rm(i) specvar^2([Lambda,Q]+[Q,Lambda]).
  $
  这里 $S Lambda$ 是矩阵乘积, $[Q,S Lambda]=Q S Lambda-S Lambda Q$. 对
  $ Lambda=diag(-1,-1,1), quad Q=mat(0,0,p;0,0,q;-r_1,-r_2,0) $
  逐块计算有恒等式
  $ [Lambda,S Lambda]+2Q_x=0, quad [Lambda,Q]+[Q,Lambda]=0. $
  因此 $specvar^1$ 项与 $specvar^2$ 项都为零, 只剩
  $ Q_t-rm(i) S_x Lambda+rm(i)[Q,S Lambda]=0. $
  设 $D=p r_1+q r_2$, 则其四个非零分量分别为
  + $(1,3)$: $rm(i) p_t+p_(x x)+2 p D=0$;
  + $(2,3)$: $rm(i) q_t+q_(x x)+2 q D=0$;
  + $(3,1)$: $-rm(i) r_(1 t)+r_(1 x x)+2 r_1 D=0$;
  + $(3,2)$: $-rm(i) r_(2 t)+r_(2 x x)+2 r_2 D=0$.
  这正是 (13),(23),(31),(32). 若把 $R$ 中的 $-2 specvar Q$ 改成 $+2 specvar Q$, 则 $specvar^2$ 项变为 $-4 rm(i) specvar^2[Lambda,Q]$, 一般不为零, 故该负号是零曲率条件所必需的.
]

考虑相容性条件. 我们有 $p_1$ 只可能为 $p^*(x, t), p^*(-x, t), p(x, -t), p(-x, -t)$, $q_1$ 同理. 则得到如下四种约化
$ r_1 = a p^*(x, t) + b q^*(x, t), quad r_2 = b^* p^*(x, t) + d q^*(x, t), quad a, d in RR $ <ch4-eq-reduction-local>
$
  r_1 = a p^*(-x, t) + b q^*(-x, t), quad r_2 = b^* p^*(-x, t) + d q^*(-x, t), quad a, d in RR
$ <ch4-eq-reduction-reverse-x>
$ r_1 = a p(x, -t) + b q(x, -t), quad r_2 = b p(x, -t) + d q(x, -t), $ <ch4-eq-reduction-reverse-t>
$ r_1 = a p(-x, -t) + b q(-x, -t), quad r_2 = b p(-x, -t) + d q(-x, -t), $ <ch4-eq-reduction-reverse-xt>

#remark[
  这里的相容性条件指通过 @ch4-eq-AKNS-components 划分为两分量方程, 考虑利用 (13), (23) 式化为 (31) 式, 要将 $rm(i) p_t$ 变为 $-rm(i) r_(1 t)$, 则要么 $t -> -t$, 要么做共轭. 由于对 $t$ 求导, 故与 $x$ 无关, 只能选择 上述四种情形.
]

若进一步考虑将其约化为单分量方程, 则有如下三种可能
$ q(x, t) = p(-x, t), quad a = d, $ <ch4-eq-reduction-q1>
$ q(x, t) = p^*(x, -t), quad a = d^*, $ <ch4-eq-reduction-q2>
$ q(x, t) = p^*(-x, -t), quad a = d^*, $ <ch4-eq-reduction-q3>
接下来我们讨论可能的约化情况, 为表示方便, 记 $Delta = p r_1 + q r_2$.

#heading(level: 3, numbering: none, outlined: false)[情形 1. $p_1 = p^*, q_1 = q^*$]

此时我们有 $r_1 = a p^* + b q^*, r_2 = c p^* + d q^*$, 带入 @ch4-eq-AKNS-components, 得到
$
  (13): & quad rm(i) p_t + p_(x x) + 2 p Delta = 0 \
  (23): & quad rm(i) q_t + q_(x x) + 2 q Delta = 0 \
  (31): & quad a(-rm(i) p_t^* + p_(x x)^* + 2 p^* Delta) + b(-rm(i) q_t^* + q_(x x)^* + 2 q^* Delta) = 0 \
  (32): & quad c(-rm(i) p_t^* + p_(x x)^* + 2 p^* Delta) + d(-rm(i) q_t^* + q_(x x)^* + 2 q^* Delta) = 0
$
要利用 (13), (23) 式消去 (31), (32) 式, 则需要 $Delta = Delta^*$,
$
    Delta & = a p p^* + b p q^* + c p^* q + d q q^* \
  Delta^* & = a^* p^* p + b^* p^* q + c^* p q^* + d^* q^* q
$
可得 $a, d in RR, c = b^*$. 此时我们有
$ (31) = a (13)^* + b (23)^* quad (32) = b^* (13)^* + d (23)^* $
方程约化为
$ rm(i) p_t + p_(x x) + 2 p (a p p^* + b p q^* + b^* p^* q + d q q^*) = 0 $ <ch4-eq-coupled-NLS-p>
$ rm(i) q_t + q_(x x) + 2 q (a p p^* + b p q^* + b^* p^* q + d q q^*) = 0 $ <ch4-eq-coupled-NLS-q>
这个方程即为文献 @Wang2010JMP 提出的具有四波混频效应的耦合广义NLS方程. 下面我们进一步约化, 尝试把两个方程约化为一个方程. 这里 $q$ 可取 $p(-x), p^*(-t), p^*(-x, -t)$.

==== Case 1.1 $q = p(-x)$

带入 @ch4-eq-coupled-NLS-p - @ch4-eq-coupled-NLS-q, 得到 $a = d, b in RR$, 此时 $r_1 = a p^* + b p^*(-x), r_2 = b^* p^* + a p^*(-x)$, 方程约化为
$ rm(i) p_t + p_(x x) + 2 p [a p p^* + b p p^*(-x) + b p^* p(-x) + a p(-x) p^*(-x)] = 0 $
即单分量逆空间非局域 NLS 方程.

==== Case 1.2 $q = p^*(-t)$

此时 $a = d$, 则 $r_1 = a p^* + b p(x, -t), r_2 = b^* p^* + a p(x, -t)$ 方程约化为
$ rm(i) p_t + p_(x x) + 2 p [a p p^* + b p p(-t) + b^* p^* p^*(-t) + a p(-t) p^*(-t)] = 0 $
即单分量逆时间非局域 NLS 方程.

==== Case 1.3 $q = p^*(-x, -t)$

此时 $a = d$, 则 $r_1 = a p^* + b p(-x, -t), r_2 = b^* p^* + a p(-x, -t)$ 方程约化为
$ rm(i) p_t + p_(x x) + 2 p [a p p^* + b p p(-x, -t) + b^* p^* p^*(-x, -t) + a p(-x, -t) p^*(-x, -t)] = 0 $

#heading(level: 3, numbering: none, outlined: false)[情形 2. $p_1 = p^*(-x), q_1 = q^*(-x)$]

此时 $r_1 = a p^*(-x) + b q^*(-x), r_2 = c p^*(-x) + d q^*(-x)$, 要消去 @ch4-eq-AKNS-components 中 $(31), (32)$ 式, 只需 $Delta = Delta^*(-x)$, 其中
$
        Delta & = a p^*(-x) p + b q^*(-x) p + c p^*(-x) q + d q^*(-x) q \
  Delta^*(-x) & = a^* p p^*(-x) + b^* q p^*(-x) + c^* p q^*(-x) + d^* q q^*(-x)
$
则 $a, d in RR, b = c^* in CC$, 此时
$ (31) = a (13)^*(-x) + b (23)^*(-x), quad (32) = b^* (13)^*(-x) + d (23)^*(-x), $
方程 @ch4-eq-AKNS-components 约化为
$
  rm(i) p_t + p_(x x) + 2 p [a p p^*(-x) + b p q^*(-x) + b^* p^*(-x) q + d q^*(-x) q] = 0,
$ <ch4-eq-reduction-reverse-x-p>
$
  rm(i) q_t + q_(x x) + 2 q [a p p^*(-x) + b p q^*(-x) + b^* p^*(-x) q + d q^*(-x) q] = 0
$ <ch4-eq-reduction-reverse-x-q>
则 q 可取 $p^*(-t), p(-x), p^*(-x, -t)$.

==== Case 2.1 $q = p(-x)$

此时 $a = d$, $b in RR$, 方程约化为
$ rm(i) p_t + p_(x x) + 2 p [a p p^*(-x) + b p p^* + b p^*(-x) p(-x) + a p^* p(-x)] = 0 $

==== Case 2.2 $q = p^*(-t)$

此时 $a = d$. 方程约化为
$ rm(i) p_t + p_(x x) + 2 p [a p p^*(-x) + b p p(-x, -t) + b^* p^*(-x) p^*(-t) + a p(-x, -t) p^*(-t)] = 0 $

==== Case 2.3 $q = p^*(-x, -t)$

此时 $r_1 = a p^*(-x) + b p(-t), r_2 = b^* p^*(-x) + a p(-t)$, 方程约化为
$ rm(i) p_t + p_(x x) + 2 p [a p p^*(-x) + b p p(-t) + b^* p^*(-x) p^*(-x, -t) + a p(-t) p^*(-x, -t)] = 0 $

#heading(level: 3, numbering: none, outlined: false)[情形 3. $p_1 = p(-t), q_1 = q(-t)$]

此时 $r_1 = a p(-t) + b q(-t), r_2 = c p(-t) + d q(-t)$
要约化 (31) (32), 需要 $Delta(-t) = Delta$, 其中
$
      Delta & = a p p(-t) + b p q(-t) + c p(-t) q + d q q(-t) \
  Delta(-t) & = a p(-t) p + b p(-t) q + c p q(-t) + d q(-t) q
$
则 $b = c$, 此时有
$ (31) = a (13)(-t) + b (23)(-t), quad (32) = b (13)(-t) + d (23)(-t), $
方程约化为
$ rm(i) p_t + p_(x x) + 2 p [a p p(-t) + b p q(-t) + b p(-t) q + d q q(-t)] = 0, $ <ch4-eq-reduction-reverse-t-p>
$ rm(i) q_t + q_(x x) + 2 q [a p p(-t) + b p q(-t) + b p(-t) q + d q q(-t)] = 0, $ <ch4-eq-reduction-reverse-t-q>
q 取值同上.

==== Case 3.1 $q = p(-x)$

此时 $a = d$, 方程约化为
$ rm(i) p_t + p_(x x) + 2 p [a p p(-t) + b p p(-x, -t) + b p(-t) p(-x) + a p(-x) p(-x, -t)] = 0 $

==== Case 3.2 $q = p^*(-t)$

此时 $a^* = d, b in RR$, 方程约化为
$ rm(i) p_t + p_(x x) + 2 p [a p p(-t) + b p p^* + b p(-t) p^*(-t) + a^* p^* p^*(-t)] = 0 $

==== Case 3.3 $q = p^*(-x, -t)$

此时 $a^* = d, b in RR$, 方程约化为
$ rm(i) p_t + p_(x x) + 2 p [a p p(-t) + b p p^*(-x) + b p(-t) p^*(-x, -t) + a^* p^*(-x) p^*(-x, -t)] = 0 $

#heading(level: 3, numbering: none, outlined: false)[情形 4. $p_1 = p(-x, -t), q_1 = q(-x, -t)$]

此时有 $r_1 = a p(-x, -t) + b q(-x, -t), r_2 = c p(-x, -t) + d q(-x, -t)$, 要约化 (31) (32), 需要 $Delta(-x, -t) = Delta$, 其中
$
          Delta & = a p p(-x, -t) + b p q(-x, -t) + c p(-x, -t) q + d q(-x, -t) q \
  Delta(-x, -t) & = a p(-x, -t) p + b p(-x, -t) q + c p q(-x, -t) + d q q(-x, -t)
$
则 $Delta(-x, -t) = Delta$, 只需 $b = c$, 此时有
$
  (31) & = a (13)(-x, -t) + b (23)(-x, -t) \
  (32) & = b (13)(-x, -t) + d (23)(-x, -t)
$
方程约化为
$
  rm(i) p_t + p_(x x) + 2 p [a p p(-x, -t) + b p q(-x, -t) + b p(-x, -t) q + d q q(-x, -t)] = 0,
$ <ch4-eq-reduction-reverse-xt-p>
$
  rm(i) q_t + q_(x x) + 2 q [a p p(-x, -t) + b p q(-x, -t) + b p(-x, -t) q + d q q(-x, -t)] = 0,
$ <ch4-eq-reduction-reverse-xt-q>

==== Case 4.1 继续增加约化条件 $q = p(-x, t)$

此时 $a = d$, 则 $r_1 = a p(-x, -t) + b p(-t), r_2 = b p(-x, -t) + d p(-t)$, 此时有 $(23) = (13)(-x)$. 方程约化为
$ rm(i) p_t + p_(x x) + 2 p (a p p(-x, -t) + b p p(-t) + b p(-x, -t) p(-x) + a p(-t) p(-x)) = 0 $

==== Case 4.2 继续增加约化条件 $q = p^*(-t)$

此时 $d=a^*, b in RR$, 代入 $q=p^*(x,-t)$ 在 $(-x,-t)$ 的值为 $p^*(-x,t)$. 因而
$ Delta=a p p(-x,-t)+b p p^*(-x,t)+b p^*(x,-t)p(-x,-t)+a^* p^*(x,-t)p^*(-x,t), quad rm(i)p_t+p_(x x)+2p Delta=0. $


==== Case 4.3 继续增加约化条件 $q = p^*(-x, -t)$

此时 $a = d^*, b in RR$, 则 $r_1 = a p(-x, -t) + b p^*, r_2 = b p(-x, -t) + d p^*$, 方程约化为
$ rm(i) p_t + p_(x x) + 2 p [a p p(-x, -t) + b p p^* + b p(-x, -t) p^*(-x, -t) + a^* p^* p^*(-x, -t)] = 0 $
以上列出了本章四种主约化与三种附加场关系的组合.

== 利用 RH 方法求解广义耦合 NLS 方程

本部分我们将利用 RH 方法求解零边界的耦合 NLS 方程 @ch4-eq-coupled-NLS-p, @ch4-eq-coupled-NLS-q. 故 $x -> pm infinity$ 时, $p, q -> 0$, 则
$ phi ~ E := rm(e)^(theta Lambda), quad theta = -rm(i) specvar x + 2 rm(i) specvar^2 t $
注意到
$
  E(x,t,specvar^*)^dagger=E(x,t,specvar)^(-1), quad E(-x,t,-specvar^*)^dagger=E(x,t,specvar)^(-1).
$
Jost 渐近解为 $J = phi E^(-1)$, 则有 $J -> I, x -> pm infinity$. 将其带入 Lax 对 @ch4-eq-AKNS-Lax-x 有
$
  J_x E + J E(-rm(i) specvar Lambda) = (-rm(i) specvar Lambda + Q) J E ==> J_x = -rm(i) specvar [Lambda, J] + Q J
$ <ch4-eq-Jost-x>
同理有
$ J_t = 2 rm(i) specvar^2 [Lambda, J] + R J $ <ch4-eq-Jost-t>
则由上式易见
$ tr(J^(-1) J_x) = -rm(i) specvar (tr(J^(-1) Lambda J) - tr(Lambda)) + tr(J^(-1) Q J) = 0, $
同理有 $tr(J^(-1) J_t) = 0$, 由 Abel 定理有 $det(J)_x = det(J) tr(J^(-1) J_x) = 0, det(J)_t = det(J) tr(J^(-1) J_t) = 0$, 则 $det(J) = 1$. 对上式变换有
$
      hat(E)^(-1) J_x + rm(i) specvar hat(E)^(-1) [Lambda, J] & = hat(E)^(-1) Q J, \
  hat(E)^(-1) J_t - 2 rm(i) specvar^2 hat(E)^(-1) [Lambda, J] & = hat(E)^(-1) R J.
$
其中 $hat(E)^(-1) X = E^(-1) X E$, 则易得全微分形式
$ rm(d)(hat(E)^(-1) J) = hat(E)^(-1) [(Q rm(d) x + R rm(d) t) J]. $ <ch4-eq-Jost-total-differential>

=== 解析性

利用全微分形式 @ch4-eq-Jost-total-differential, 可得 Volterra 积分形式为
$
  J_-(x, t, specvar) & = I + integral_(-infinity)^x rm(e)^(rm(i) specvar (y - x) Lambda) Q(y, t) J_-(y, t, specvar) rm(e)^(-rm(i) specvar (y - x) Lambda) med rm(d) y, \
  J_+(x, t, specvar) & = I - integral_x^(+infinity) rm(e)^(rm(i) specvar (y - x) Lambda) Q(y, t) J_+(y, t, specvar) rm(e)^(-rm(i) specvar (y - x) Lambda) med rm(d) y.
$

#proof[
  这里仅证明 $J_-$, $J_+$ 同理对 @ch4-eq-Jost-total-differential 沿 $-infinity -> x$ 积分, 可得
  $
    hat(E)^(-1) J_-(x, t, specvar) |_(-infinity)^x & = integral_(-infinity)^x hat(E)^(-1)(y, t) Q(y, t) J_-(y, t, specvar) rm(d) y \
    ==> J_- & = I + integral_(-infinity)^x E(x, t) E^(-1)(y, t) Q(y, t) J_-(y, t, specvar) E(y, t) E^(-1)(x, t) rm(d) y \
    & = I + integral_(-infinity)^x rm(e)^(rm(i) specvar (y - x) Lambda) Q(y, t) J_-(y, t, specvar) rm(e)^(-rm(i) specvar (y - x) Lambda) rm(d) y
  $ <ch4-eq-Volterra-J-minus>
  若设 $J_- = ([J_-]_1, [J_-]_2, [J_-]_3)$, 现考虑 $[J_-]_1$, 由上式得
  $
    [J_-]_1(x, t, specvar) & = (1, 0, 0)^T + integral_(-infinity)^x rm(e)^(rm(i) specvar (y - x) Lambda) Q(y, t) J_-(y, t, specvar) rm(e)^(rm(i) specvar (y - x)) (1, 0, 0)^T rm(d) y \
    & = (1, 0, 0)^T + integral_(-infinity)^x D_1(x, y, specvar) Q(y, t) J_(-, 1)(y, t, specvar) rm(d) y
  $
  其中 $D_1(x, y, specvar) = diag(1, 1, rm(e)^(2 rm(i) specvar (y - x)))$. 这里第二个指数因子作用在 $(1, 0, 0)^T$ 上给出标量 $rm(e)^(rm(i) specvar (y - x))$, 再与左因子合并, 前两个分量指数相消, 第三个分量得到 $rm(e)^(2 rm(i) specvar (y - x))$.
  定义 Neumann 级数及递推序列
  $
    [J_-]_1(x, t, specvar) = sum_(n=0)^infinity c_n, quad c_0 = (1, 0, 0)^T, quad c_(n+1) = integral_(-infinity)^x D_1(x, y, specvar) Q(y, t) c_n(y, t, specvar) rm(d) y.
  $ <ch4-eq-Neumann-series>
  对向量取 $ell^1$ 范数 $norm(v)_1 = sum_(j=1)^3 abs(v_j)$, 对矩阵取诱导范数 $norm(A) = max_(1 <= k <= 3) sum_(j=1)^3 abs(A_(j k))$. 若 $specvar in CC_-$, 有 $norm(D(x, y, specvar)) <= 1$, 则
  $ norm(c_(n+1)) <= integral_(-infinity)^x norm(Q(y, t)) norm(c_n(y, t, specvar)) rm(d) y. $
  记
  $ omega = integral_(-infinity)^x norm(Q(y, t)) rm(d) y, $
  由 $Q in L^1$, 则任意固定 $x in RR$, 上述积分存在, 且 $omega_x = norm(Q)$.

  易见 $norm(c_0) <= omega^0 / 0!, norm(c_1) <= omega^1 / 1!$, 由数学归纳法, 不妨设 $norm(c_n) <= omega^n / n!$, 则
  $ norm(c_(n+1)) <= integral_(-infinity)^x omega_x omega^n / n! rm(d) y = omega^(n+1) / (n+1)!. $
  故递推序列存在且有界, 又由于
  $ sum_(n=0)^infinity norm(c_n) <= sum_(n=0)^infinity omega^n / n! = rm(e)^omega. $
  由 Weierstrass 判别法, Neumann 级数 @ch4-eq-Neumann-series 在 $CC_-$ 上一致收敛, 故 $J_(-, 1)(x, t, specvar)$ 在 $CC_-$ 中解析且连续到实轴.

  唯一性: 设 $J'_(-, 1)$ 也为 Volterra 积分的解, 令 $h = J_(-, 1) - J'_(-, 1)$ 则 $h$ 也为 Volterra 积分方程的解, 即
  $
    h(x, t, specvar) = integral_(-infinity)^x D_1(x, y, specvar) Q(y, t) h(y, t, specvar) med rm(d) y,
  $ <ch4-eq-Volterra-uniqueness>
  由 Grönwall 不等式, $h equiv 0$, 唯一性得证.

  同理可得 $J_(-, 1), J_(-, 2), J_(+, 3)$ 在 $CC_-$ 中解析且连续到边界., $J_(+, 1), J_(+, 2), J_(-, 3)$ 在 $CC_+$ 解析且连续到边界.
]

#remark[
  这里 $J=phi E^(-1)$ 且 $phi ~ E$, 因此 Volterra 核必须是双边共轭的 $rm(e)^(rm(i)specvar(y-x)Lambda) Q J rm(e)^(-rm(i)specvar(y-x)Lambda)$. 直接对 $x$ 求导, 边界项给出 $Q J$, 两个指数因子的导数给出 $-rm(i)specvar[Lambda,J]$, 正好是 @ch4-eq-Jost-x. 若改用 $tilde(J)=E^(-1)phi$ 的规范, 方程变为 $tilde(J)_x=-rm(i)specvar[Lambda,tilde(J)]+E^(-1) Q E tilde(J)$, 对应的核只含左因子 $rm(e)^(rm(i)specvar(y-x)Lambda)$; 第 2 章的 $J=psi E$ (其 $E$ 的定义与本章互为逆) 也属于单边核的规范. 两种写法相差一个规范变换, 不能把第 2 章的单边核直接搬到本章.
]

=== 对称性

为表示方便, 我们记 $phi_± = J_± E$, 则 $phi_±$ 为 Lax 对 @ch4-eq-AKNS-Lax-x 的解, 且满足对称关系
$ phi_- = phi_+ S(specvar) ==> J_- E = J_+ E S(specvar), quad specvar in RR, $
则由于 $det(J_±) = 1$, 则 $det(S(specvar)) = 1$. 若记
$ P^+ = [[phi_+]_1, [phi_+]_2, [phi_-]_3] E^(-1) = J_+ H_2 + J_- H_1, quad specvar in CC_+ $ <ch4-eq-RHP-P-plus>
其中 $H_1 = diag(0, 0, 1), H_2 = diag(1, 1, 0)$, 则 $P^+$ 在 $CC_+$ 解析, 联系 @ch4-eq-RHP-P-plus 及 Volterra 积分 @ch4-eq-Volterra-J-minus, 可得
$ P^+(x, specvar) -> I, (specvar in CC_+), $
我们现在考虑 @ch4-eq-Jost-x 的伴随问题
$ K_x = -rm(i) specvar [Lambda, K] - K Q, $ <ch4-eq-Jost-adjoint>
并设 $J_±^(-1)$ 为伴随问题的 Jost 矩阵, 若记
$ phi_±^(-1) = ([hat(phi)_±]_1, [hat(phi)_±]_2, [hat(phi)_±]_3)^T, $
重复上述步骤有
$ [hat(phi)_+]_1, [hat(phi)_+]_2, [hat(phi)_-]_3 in CC_-, quad [hat(phi)_-]_1, [hat(phi)_-]_2, [hat(phi)_+]_3 in CC_+ $
可得
$
  P^- = E ([hat(phi)_+]_1, [hat(phi)_+]_2, [hat(phi)_-]_3)^T = H_2 J_+^(-1) + H_1 J_-^(-1), quad specvar in CC_-
$ <ch4-eq-RHP-P-minus>
同理有 $P^-(x, specvar) -> I (specvar in CC_-)$. 接下来我们考虑对称性, 为表示方便记
$ M_0 = diag(A_1, 1), quad M_1 = diag(A_1, -1), quad M_2 = diag(A_2, 1), quad M_3 = diag(A_2, -1) $
其中
$ A_1 = mat(a, b^*; b, d), quad A_2 = mat(a, b; b, d). $
以下涉及 $M_j^(-1)$ 的对称对应假设对应系数块 $A_1$ 或 $A_2$ 可逆. 记 $u=(p,q)^T$, $v=(r_1,r_2)^T$, 则 $Q$ 的右上块为 $u$, 左下块为 $-v^T$. 由约化条件 $A_1u=v^*$ 且 $v^T A_1^(-1)=u^dagger$, 逐块相乘得 $M_0 Q M_0^(-1)=-Q^dagger$ (右上块为 $A_1u=v^*$, 左下块为 $-v^T A_1^(-1)=-u^dagger$), 即
$ M_0 Q M_0^(-1) = -Q^dagger. $ <ch4-eq-Q-symmetry>
于是有

#proposition[
  耦合 NLS 满足如下对称关系
  $
    J_±^dagger(specvar^*) M_0 = M_0 J_±^(-1)(specvar), quad S^dagger(specvar^*) M_0 = M_0 S^(-1).
  $ <ch4-eq-Jost-symmetry>
]

#proof[
  对 @ch4-eq-Jost-x 做映射 $specvar -> specvar^*$ 有
  $ J_x(specvar^*) = -rm(i) specvar^* [Lambda, J(specvar^*)] + Q J(specvar^*), $
  两边做 Hermitian 转置, 有
  $
    & J_x^dagger(specvar^*) = -rm(i) specvar [Lambda, J^dagger(specvar^*)] + J^dagger(specvar^*) Q^dagger = -rm(i) specvar [Lambda, J^dagger(specvar^*)] - J^dagger(specvar^*) M_0 Q M_0^(-1) \
    & ==> J_x^dagger(specvar^*) M_0 = -rm(i) specvar [Lambda, J^dagger(specvar^*) M_0] - J^dagger(specvar^*) M_0 Q,
  $
  由 Volterra 积分的唯一性, 与伴随问题 @ch4-eq-Jost-adjoint 对比可得 $J^dagger(specvar^*) M_0 = C J^(-1)(specvar)$, 其中 $C$ 为常数矩阵, 由边界条件可得 $x -> pm infinity$ 时
  $ J_±^dagger(specvar^*) M_0 -> M_0, quad C J_±^(-1)(specvar) -> C ==> C = M_0. $
  利用 $J_- E = J_+ E S(specvar)$ 及 $E(specvar^*)^dagger = E^(-1)$ 可得
  $
    S^dagger(specvar^*) = (E^(-1)(specvar^*) J_+^(-1)(specvar^*) J_-(specvar^*) E(specvar^*))^dagger = E^(-1) M_0 J_-^(-1) J_+ M_0^(-1) E = M_0 S^(-1)(specvar) M_0^(-1).
  $
]

进一步可得
$ (P^+(specvar^*))^dagger M_0 = M_0 P^-(specvar), $

#proof[
  $
    (P^+(specvar^*))^dagger M_0 & = (J_+(specvar^*) H_2 + J_-(specvar^*) H_1)^dagger M_0 = H_2 J_+^dagger(specvar^*) M_0 + H_1 J_-^dagger(specvar^*) M_0 \
    & = H_2 M_0 J_+^(-1)(specvar) + H_1 M_0 J_-^(-1)(specvar) = M_0 (H_2 J_+^(-1)(specvar) + H_1 J_-^(-1)(specvar)) = M_0 P^-(specvar).
  $
]

由 @ch4-eq-RHP-P-plus 及 $J_±$ 定义易见
$
  det P^+ = det(J_(+, 1), J_(+, 2), J_(-, 3)) = det J_+ times mat(
    delim: "|",
    1, 0, rm(e)^(-2 theta) s_(1 3);
    0, 1, rm(e)^(-2 theta) s_(2 3);
    0, 0, s_(3 3);
  ) = s_(3 3).
$ <ch4-eq-RHP-determinant>
同理有 $det(P^-) = hat(s)_(3 3)$, 其中 $hat(s)_(3 3) = (S^(-1))_(3 3)$. 注意 @ch4-eq-RHP-determinant 中的 $rm(e)^(-2theta)$ 只出现在上三角的非对角元, 对角元为 $1,1,s_(3 3)$, 故 $det P^+$ 不含额外的指数因子; $det P^-$ 同理.

=== RHP及孤子解

至此我们得到一个 RHP,

#definition[相关 RH 问题][
  由 $J_±, J_±^(-1)$ 的渐近性, 有
  $ P^± -> I, quad specvar -> infinity, quad specvar in CC_± $ <ch4-eq-RHP-normalization>
  在实轴上, 其满足
  $ P^-(x, t, specvar) P^+(x, t, specvar) = G(x, t, specvar), quad specvar in RR $ <ch4-eq-RHP-jump>
  其中跳跃矩阵
  $ G = E(H_1 + H_2 S(specvar))(H_1 + S^(-1)(specvar) H_2) E^(-1). $
]

#proof[
  考虑 $[J_-]_1$ 的 Neumann 级数有
  $
    c_1 = integral_(-infinity)^x D_1(x, y, specvar) Q(y, t) c_0 rm(d) y = integral_(-infinity)^x D_1(x, y, specvar) (0, 0, -r_1) rm(d) y = integral_(-infinity)^x (0, 0, -r_1 rm(e)^(2 rm(i) specvar (y - x))) rm(d) y
  $
  由 Riemann–Lebesgue 引理, $r_1 in L_1(RR)$, 则 $c_1 -> 0, specvar -> infinity$. 同理可得 $c_n -> 0, specvar -> infinity$. 又由 $norm(c_n) <= omega^n / n!$, 故极限和求和可交换
  $
    lim_(specvar -> infinity) [J_-]_1 = lim_(specvar -> infinity) sum_(n=0)^infinity c_n = sum_(n=0)^infinity lim_(specvar -> infinity) c_n = (1, 0, 0)^T
  $
  故可得 $J_±$ 的分列渐近, $J_-^(-1)$ 的分行渐近, 故 @ch4-eq-RHP-normalization 成立. 下证跳跃矩阵:
  $
    G & = (H_2 J_+^(-1) + H_1 J_-^(-1))(J_+ H_2 + J_- H_1) \
    & = H_2^2 + H_2 J_+^(-1) J_+ E S E^(-1) H_1 + H_1 J_-^(-1) J_- E S^(-1) E^(-1) H_2 + H_1^2 \
    & = H_2 + H_1 E S^(-1) E^(-1) H_2 + H_2 E S E^(-1) H_1 + H_1 \
    & = E(H_1 + H_2 S)(H_1 + S^(-1) H_2) E^(-1) \
    & = mat(1, 0, rm(e)^(-2 theta) s_(1 3); 0, 1, rm(e)^(-2 theta) s_(2 3); rm(e)^(2 theta) hat(s)_(3 1), rm(e)^(2 theta) hat(s)_(3 2), 1).
  $ <ch4-eq-RHP-jump-explicit>
  最后一行也可由 $(H_1+H_2S)(H_1+S^(-1)H_2)=mat(1, 0, s_(1 3); 0, 1, s_(2 3); hat(s)_(3 1), hat(s)_(3 2), 1)$ 直接相乘得到. 它与 $P^-P^+$ 的逐块计算一致; $G$ 一般不是单位阵, 非对角块分别含 $rm(e)^(±2theta)$.
]

接下来只需寻找满足 @ch4-eq-RHP-normalization 及 @ch4-eq-RHP-jump 的矩阵函数 $P^±(specvar)$.

==== 正则情形

若 $forall specvar in CC_±, det(P^±) != 0$, 且在实数轴上无奇点, 则为正则 RH 问题, 则由 Plemelj 公式有
$
  (P^+)^(-1) = I + 1/(2 pi rm(i)) integral_RR ((I - G(lambda)) (P^+(lambda))^(-1))/(lambda - specvar) rm(d) lambda, quad specvar in CC_+.
$

==== 非正则情形

若 $det(P^±)$ 仅存在简单零点, 不妨设在 $specvar = specvar_k$ 处, $det(P^±(specvar_k)) = 0$. 为表示方便, 我们记
$
  {specvar_k in CC_+ : s_(3 3)(specvar_k) = 0}, quad {macron(specvar)_k in CC_- : hat(s)_(3 3)(macron(specvar)_k) = 0}, quad k = 1, 2, dots.h, N,
$
均为简单零点, 则 $ker(P^±)$ 的右核或左核各为一维, 选择生成向量 $v_k, macron(v)_k$, 且满足
$ P^+(specvar_k) v_k = 0, quad macron(v)_k P^-(macron(specvar)_k) = 0, quad 1 <= k <= N. $ <ch4-eq-RHP-kernel>
接下来考虑消去零点结构, 构造 $Omega := {(x, t): det M(x, t) != 0}$, 其中
$ M_(j k) = (macron(v)_j v_k)/(macron(specvar)_j - specvar_k), quad 1 <= j, k <= N. $
构造单极点 Gamma 矩阵
$
  Gamma(specvar) = I + sum_(j, k = 1)^N (v_j (M^(-1))_(j k) macron(v)_k)/(specvar - macron(specvar)_k), quad Gamma^(-1)(specvar) = I - sum_(j, k = 1)^N (v_j (M^(-1))_(j k) macron(v)_k)/(specvar - specvar_j).
$ <ch4-eq-Gamma>
由 @ch4-eq-RHP-kernel 可得 $forall l in 1, 2, dots.h, N$,
$
  Gamma(specvar_l) v_l = v_l - sum_(j, k)^N v_j (M^(-1))_(j k) M_(k l) = 0, quad macron(v)_l Gamma^(-1)(macron(specvar)_l) = macron(v)_l - sum_(j, k)^N M_(l j) (M^(-1))_(j k) macron(v)_k = 0,
$ <ch4-eq-Gamma-kernel>
易见 $Gamma Gamma^(-1)$ 可能的极点仅为 $specvar_l, macron(specvar)_l$, 且均为一阶极点. 由留数条件
$
  limits(Res)_(specvar = specvar_l)(Gamma Gamma^(-1)) = -Gamma v_l sum_(k = 1)^N (M^(-1))_(l k) macron(v)_k = 0, quad limits(Res)_(specvar = macron(specvar)_l)(Gamma Gamma^(-1)) = sum_(j = 1)^N v_j (M^(-1))_(j l) macron(v)_l Gamma^(-1)(macron(specvar)_l) = 0,
$
由 @ch4-eq-Gamma-kernel 可得: $det Gamma$ 在 $specvar_l$ 处有简单零点, 在 $macron(specvar)_l$ 处有简单极点, 若记
$ h = det Gamma(specvar) product_(l=1)^N (specvar - macron(specvar)_l)/(specvar - specvar_l), $
则 $h$ 恰好消去所有可能的零点和极点, 故为整函数. 由 $Gamma -> I, specvar -> infinity$ 可得 $h -> 1$, 由 Liouville 定理, $h equiv 1$, 故
$ det Gamma(specvar) = product_(l=1)^N (specvar - specvar_l)/(specvar - macron(specvar)_l). $
定义 $hat(P)^+ = P^+ Gamma^(-1), quad hat(P)^- = Gamma P^-$, 易见它们在 $specvar_l, macron(specvar)_l$ 处无奇点, 且满足
$
  limits(Res)_(specvar = specvar_l) hat(P)^+ = -P^+(specvar_l) v_l sum_(k = 1)^N (M^(-1))_(l k) macron(v)_k = 0, quad limits(Res)_(specvar = macron(specvar)_l) hat(P)^- = sum_(j = 1)^N v_j (M^(-1))_(j l) macron(v)_l P^-(macron(specvar)_l) = 0.
$
且
$
  det hat(P)^+ = det P^+ det Gamma^(-1) = s_(3 3)(specvar) product_(k = 1)^N (specvar - macron(specvar)_k)/(specvar - specvar_k), quad det hat(P)^- = hat(s)_(3 3)(specvar) product_(k = 1)^N (specvar - specvar_k)/(specvar - macron(specvar)_k).
$
在各自零点取极限可得
$
  det hat(P)^+(specvar_l) = s'_(3 3)(specvar_l) (specvar_l - macron(specvar)_l) product_(k != l) (specvar_l - macron(specvar)_k)/(specvar_l - specvar_k) != 0, quad det hat(P)^-(macron(specvar)_l) = hat(s)'_(3 3)(macron(specvar)_l) (macron(specvar)_l - specvar_l) product_(k != l) (macron(specvar)_l - specvar_k)/(macron(specvar)_l - macron(specvar)_k) != 0.
$
其中 $s'_(3 3)(specvar_l)$ 表示在 $specvar = specvar_l$ 处的导数. 以上假设 $M$ 可逆且 $s_(3 3)$ 的零点为一阶; 若出现高阶零点或 $M$ 奇异, 需要更高阶的消去矩阵, 本文不讨论. 故 $hat(P)^±$ 在 $CC_±$ 中解析无奇点, 连续到实轴, 且满足
$
  hat(P)^± -> I, quad specvar -> infinity, quad specvar in CC_±, \
  hat(P)^- hat(P)^+ = Gamma G Gamma^(-1) := hat(G), quad specvar in RR.
$
由上式可得 $I - hat(G) = Gamma (I - G) Gamma^(-1) in L^2(RR) inter L^infinity(RR)$. 对由上述直接散射得到的解, 正则化已给出存在性; 对任意指定的跳跃数据, 存在性另需验证相应奇异积分算子的可解性. 由归一化拼接可得解的唯一性, 同样有 Plemelj 公式
$
  (hat(P)^+)^(-1)(specvar) = I + 1/(2 pi rm(i)) integral_RR ((I - hat(G)(lambda)) (hat(P)^+(lambda))^(-1))/(lambda - specvar) rm(d) lambda, quad specvar in CC_+.
$
对 $P^+$ 利用 Taylor 展开
$ P^+(x, t, specvar) = I + 1/specvar P_1^+(x, t) + O(specvar^(-2)), quad specvar -> infinity $
将其带入 @ch4-eq-Jost-x 比较 $specvar^0$ 的系数可得
$
  Q = rm(i) [Lambda, P_1^+] = -mat(
    0, 0, 2 rm(i) P_(1 3);
    0, 0, 2 rm(i) P_(2 3);
    -2 rm(i) P_(3 1), -2 rm(i) P_(3 2), 0;
  ),
$ <ch4-eq-potential-from-P1>
其中 $P_1^+ = (P_(i j))$,

=== $N$ 孤子解

为找到孤子解, 考虑无反射势情形, 即令 $G = I$, 有 $hat(G) = I$. 此时 $hat(P)^- = I, (specvar in CC_-)$, 和 $hat(P)^+ = I, (specvar in CC_+)$, 则 $P^+ = Gamma$, $P^- = Gamma^(-1)$, 故
$
  P^+(specvar) = I + sum_(j, k = 1)^N (v_j (M^(-1))_(j k) macron(v)_k)/(specvar - macron(specvar)_k), quad M_(j k) = (macron(v)_j v_k)/(macron(specvar)_j - specvar_k)
$ <ch4-eq-RHP-reflectionless>
选取使 $P^+ E$ 的列关系具有常系数的核向量规范. 为找出 $v_k(x, t, specvar)$, 将 $P^+ v_k = 0$ 带入 @ch4-eq-Jost-x - @ch4-eq-Jost-t 得
$
  cases(
    delim: #none,
    P_x^+ = -rm(i) specvar [Lambda, P^+] + Q P^+,
    P_t^+ = 2 rm(i) specvar^2 [Lambda, P^+] + R P^+,
  )
  ==>
  cases(
    delim: #none,
    P^+(specvar_k, x) ((partial v_k)/(partial x) + rm(i) specvar_k Lambda v_k) = 0,
    P^+(specvar_k, x) ((partial v_k)/(partial t) - 2 rm(i) specvar_k^2 Lambda v_k) = 0,
  )
  ==>
  cases(
    delim: #none,
    v_(k x) = -rm(i) specvar_k Lambda v_k,
    v_(k t) = 2 rm(i) specvar_k^2 Lambda v_k,
  ) .
$
则 $v_k=E(specvar_k)v_(k 0)$, $macron(v)_j=v_(j 0)^dagger M_0 E(specvar_j^*)^(-1)$ (局部约化). 在一维核内选定常数向量规范后, 上式给出其时空演化. 令 $v_(k 0)=(alpha_k,beta_k,1)^T$, $theta_k=theta(specvar_k)$, 有
$
  p=-2 rm(i)sum_(j,k=1)^N alpha_j rm(e)^(-theta_j+theta_k^*) (M^(-1))_(j k), quad
  q=-2 rm(i)sum_(j,k=1)^N beta_j rm(e)^(-theta_j+theta_k^*) (M^(-1))_(j k).
$ <ch4-eq-soliton-p-q>

== 逆空间约化情形

或许读者会问, 相较于上一章节 $2 times 2$ 在原方程做变换, 对 $3 times 3$ 情形在原方程和伴随问题下做变换, 并直接取等价是否正确? 我们将以逆空间情形为例, 利用传统 RH 方法进行求解, 并最后证明二者的等价性, 然后在下节直接给出三个定理及简要证明.

=== 对称性

// 实际上, coupled NLS 和 reverse-space NLS 仅对称性不同, 其余内容完全相同, 故我们仅给出对称性证明, 其余内容可参考上一节.
由于仅有耦合 NLS 和逆空间 NLS 仅有对称性不同, 故我们仅给出对称性证明
为表示方便, 我们记 $phi_± = J_± E$, 则 $phi_±$ 为 Lax 对 @ch4-eq-AKNS-Lax-x 的解, 且满足对称关系
$ phi_- = phi_+ S(specvar) ==> J_- E = J_+ E S(specvar), quad specvar in RR, $
则由于 $det(J_±) = 1$, 则 $det(S(specvar)) = 1$. 且
$
  P_o^+ & = ([phi_+]_1, [phi_+]_2, [phi_-]_3) E^(-1) = ([J_+]_1, [J_+]_2, [J_-]_3) = J_+ H_2 + J_- H_1, quad specvar in CC_+, \
  P_o^- & = ([phi_-]_1, [phi_-]_2, [phi_+]_3) E^(-1) = ([J_-]_1, [J_-]_2, [J_+]_3) = J_- H_2 + J_+ H_1, quad specvar in CC_-
$
这里不同于耦合 NLS, 我们约定记号 $P_o^±$ 表示为原谱问题的列解组成的矩阵. $P_a^±$ 表示为伴随谱问题的行解组成的矩阵.

接下来我们考虑伴随问题
$ K_x = -rm(i) specvar [Lambda, K] - K Q. $
由原问题及伴随问题关系, 可得 $J^(-1)$ 亦为伴随问题的解, 若设
$ phi_±^(-1) = E^(-1) J_±^(-1) = (hat(phi)_(±, 1), hat(phi)_(±, 2), hat(phi)_(±, 3))^T, $
重复上述步骤有
$ [hat(phi)_+]_1, [hat(phi)_+]_2, [hat(phi)_-]_3 in CC_-, quad [hat(phi)_-]_1, [hat(phi)_-]_2, [hat(phi)_+]_3 in CC_+, $
则
$
  P_a^+ & = E ([hat(phi)_-]_1, [hat(phi)_-]_2, [hat(phi)_+]_3)^T = ([J_-^(-1)]_1, [J_-^(-1)]_2, [J_+^(-1)]_3)^T = H_2 J_-^(-1) + H_1 J_+^(-1), quad specvar in CC_+, \
  P_a^- & = E ([hat(phi)_+]_1, [hat(phi)_+]_2, [hat(phi)_-]_3)^T = ([J_+^(-1)]_1, [J_+^(-1)]_2, [J_-^(-1)]_3)^T = H_2 J_+^(-1) + H_1 J_-^(-1), quad specvar in CC_-.
$
易见如下结论:

#proposition[对称关系][
  逆空间 NLS 方程满足如下对称关系
  $
    M_1 J_±^(-1) = J_mp^dagger(-x, t, -specvar^*) M_1, quad S^dagger(-specvar^*) = M_1 S M_1^(-1)
  $ <ch4-eq-reverse-x-Jost-symmetry>
]

我们约定符号 $(f(-x, t))_x = (rm(d) f(-x))/(rm(d) x)$, 其中 $f_x(-x)$ 仅作为符号, 不为求导运算.

#proof[
  取 $L(x)=J_+(-x,t,-specvar^*)^dagger M_1$. 链式法则及 $Q(-x,t)^dagger M_1=M_1 Q(x,t)$ 给出
  $ L_x=-rm(i)specvar [Lambda,L]-L Q. $
  当 $x -> -infinity$, $L -> M_1$. 与同一端归一化的伴随解比较得 $L=M_1 J_-^(-1)$. 交换两个端点即得

  $ M_1 J_+^(-1)(x, t, specvar) = J_-^dagger(-x, t, -specvar^*) M_1. $
  由 $J_- E = J_+ E S(specvar)$, 可得
  $
    S^dagger(-specvar^*) = (E^(-1)(-x, t, -specvar^*) J_+^(-1)(-x, t, -specvar^*) J_-(-x, t, -specvar^*) E(-x, t, -specvar^*))^dagger.
  $
  由 $E^dagger(-x, t, -specvar^*) = E^(-1)$, 则
  $
    S^dagger(-specvar^*) & = E^(-1) J_-^dagger(-x, t, -specvar^*) (J_+^(-1)(-x, t, -specvar^*))^dagger E \
                         & = E^(-1) M_1 J_+^(-1)(x, t, specvar) M_1^(-1) M_1 J_-(x, t, specvar) M_1^(-1) E \
                         & = M_1 E^(-1) J_+^(-1) J_- E M_1^(-1) \
                         & = M_1 S(specvar) M_1^(-1).
  $
]

利用上面对称关系, 可得

#proposition[$P_o^±$ 与 $P_a^±$ 对称关系][
  $ M_1 P_a^±(x, t, specvar) = (P_o^±(-x, t, -specvar^*))^dagger M_1, quad specvar in CC_±. $
] <ch4-prop-reverse-x-P-symmetry>

#proof[
  $
    M_1 P_a^+ & = M_1 (H_2 J_-^(-1) + H_1 J_+^(-1)) = H_2 M_1 J_-^(-1) + H_1 M_1 J_+^(-1) \
              & = H_2 J_+^dagger(-x, t, -specvar^*) M_1 + H_1 J_-^dagger(-x, t, -specvar^*) M_1 \
              & = (H_2 J_+^dagger(-x, t, -specvar^*) + H_1 J_-^dagger(-x, t, -specvar^*)) M_1 \
              & = (P_o^+(-x, t, -specvar^*))^dagger M_1.
  $
]

标准 RH 方法中的 $P^±$ 与本问题中的 $P_o^±$ 和 $P_a^±$ 有如下对应关系:
$ P^+ = P_o^+, quad P^- = P_a^-, $
在实轴上 $P_a^-P_o^+=G$, 其中 $G$ 就是 4.2 节由 $J_+H_2+J_-H_1$ 与 $H_2J_+^(-1)+H_1J_-^(-1)$ 算出的跳跃矩阵. 为表示方便, 我们接下来仍以 $P^±$ 表示.

同样的, 我们仍可得到离散核的对称关系, 但请注意 $P_o^±$ 与 $P_a^±$ 的对称性只联系同半平面的对象:
$
  P_o^+(specvar_k) v_k = 0, quad hat(v)_k P_a^+(hat(specvar)_k) = 0, quad
  P_o^-(macron(specvar)_k) macron(v)_k = 0, quad macron(v)_j P_a^-(macron(specvar)_j) = 0,
$
其中 $hat(specvar)_k = -specvar_k^*$. 标准 RH 问题实际使用的是 $P_o^+$ (列核 $v_k$) 与 $P_a^-$ (行核 $macron(v)_j$); $P_a^+$ 与 $P_o^-$ 的作用是通过对称性把 $hat(v)_k$ 与 $v_k$、$hat(macron(v))_k$ 与 $macron(v)_k$ 联系起来.

利用对称关系 @ch4-eq-reverse-x-Jost-symmetry 可得
$ (P_o^+(-x, t, -specvar^*))^dagger = M_1 P_a^+(x, t, specvar) M_1^(-1) $
则两边同左乘 $v_k^dagger(-x, t, -specvar^*)$ 有
$
  v_k(-x, t, -specvar^*)^dagger (P_o^+(-x, t, -specvar^*))^dagger = v_k^dagger(-x, t, -specvar^*) M_1 P_a^+(x, t, specvar) = 0
$
与 $hat(v)_k P_a^+ = 0$ 比较有 $hat(v)_k = v_k^dagger(-x, t, -specvar^*) M_1$. 同理有 $hat(macron(v))_k = M_1^(-1) macron(v)_k^dagger(-x, t, -specvar^*)$.

利用 @ch4-prop-reverse-x-P-symmetry 的对称关系有 $hat(v)_k = (v_k(-x, t, -specvar^*))^dagger M_1$, 则
$ hat(v)_k = v_(k 0)^dagger E^(-1) M_1 quad hat(macron(v))_k = M_1^(-1) E macron(v)_(k 0)^dagger. $

#remark[
  这里是因为 $[theta(-x, t, -specvar^*)]^* = -theta_k$, 和 $M_1^dagger = M_1$.
]

至此, 我们已使用标准 RH 方法求解逆空间 NLS 方程形式上的 $N$ 孤子解, 但是缺少 $v_k, macron(v)_k$ 的具体形式和约束条件, 下面我们考虑这一点.

==== 特征向量约束关系 <ch4-sec-discrete-spectrum-relation>

现在我们考虑同半平面关系标准无反射公式 @ch4-eq-RHP-reflectionless 中 $P^+$ 的列核 $v_k$ 与 $P^-$ 的行核 $macron(v)_j$ 的关系.

由于逆空间约化不联系 $CC_±$, 一般不能将 $macron(v)_j$ 逐项写成 $v_j$ 的某种形式. 离散向量的正确限制应从重构势满足非局域约化这一条件得到, 考虑 $P_1^+$ 的非对角元
$ P_(1, "off")^+ = mat(0, C_(1 2); C_(2 1), 0) $
记 $a_j=(alpha_j,beta_j)^T$, $b_k=(macron(alpha)_k,macron(beta)_k)$, $theta_j=theta(specvar_j)$, $h_k=theta(macron(specvar)_k)$, $K=M^(-1)$. 行解的时空因子是 $E(macron(specvar)_k)^(-1)$. 直接取外积的两个非对角块得
$
  C_(1 2)=sum_(j,k) a_j macron(gamma)_k rm(e)^(-theta_j-h_k) K_(j k), quad
  C_(2 1)=sum_(j,k) gamma_j b_k rm(e)^(theta_j+h_k) K_(j k).
$

由 $Q = rm(i) [Lambda, P_1^+]$ 可得
$ (p, q)^T = -2 rm(i) C_(1 2), quad (r_1, r_2) = -2 rm(i) C_(2 1). $
由 $Q^dagger(-x) = M_1 Q(x) M_1^(-1)$ 可得
$ C_(2 1)(x, t) = -C_(1 2)(-x, t)^dagger A_1. $ <ch4-eq-discrete-spectrum-relation>
因此一般数据须满足整个重构和式的约束. 记 $f^sharp(x, t)=f(-x,t)^*$, 则
$
  sum_(j,k) gamma_j b_k rm(e)^(theta_j+h_k) K_(j k)
  =-sum_(j,k) macron(gamma)_k^* a_j^dagger A_1 (rm(e)^(-theta_j-h_k)K_(j k))^sharp .
$ <ch4-eq-discrete-spectrum-relation-1>
这是一条行向量恒等式. 下面在给定谱点和极化的子类中求解它.

==== 单孤子解

现在我们考虑 $N = 1$ 情形, 为表示方便我们做如下约定
$
  specvar_1 = rm(i) eta_1 in rm(i) RR_+, quad v_1 = (arrow(a)_1 rm(e)^(-theta_1), c_1 rm(e)^(theta_1))^T \
  macron(specvar)_1 = rm(i) macron(eta)_1 in rm(i) RR_-, quad macron(v)_1 = (arrow(b)_1 rm(e)^(macron(theta)_1), d_1 rm(e)^(-macron(theta)_1)) \
  theta_1 = eta_1 x - 2 rm(i) eta_1^2 t, quad macron(theta)_1 = macron(eta)_1 x - 2 rm(i) macron(eta)_1^2 t
$
则易见 $theta(-x)^* = -theta(x), macron(theta)(-x)^* = -macron(theta)(x)$, 其中 $arrow(a)_1$ 为 $2 times 1$ 列向量, $arrow(b)_1$ 为 $1 times 2$ 行向量.

不失一般性可取 $c_1 = d_1 = 1$, 则有
$
  M_(1 1) = (macron(v)_1 v_1)/(macron(specvar)_1 - specvar_1) = (arrow(b)_1 arrow(a)_1 rm(e)^(-(theta_1 - macron(theta)_1)) + rm(e)^(theta_1 - macron(theta)_1))/(rm(i)(macron(eta)_1 - eta_1)) = D_(1 1)/(rm(i)(macron(eta)_1 - eta_1))
$
其中 $D_(j k)(x) = rho_(j k) rm(e)^(-(theta_k - macron(theta)_j)) + rm(e)^(theta_k - macron(theta)_j), rho_(j k) = arrow(b)_j arrow(a)_k$, 则可得
$
  C_(1 2)(x, t) & = rm(e)^(-(theta_1 + macron(theta)_1)) arrow(a)_1 M_(1 1)^(-1) = (rm(i)(macron(eta)_1 - eta_1))/D_(1 1) arrow(a)_1 rm(e)^(-(theta_1 + macron(theta)_1)), \
  C_(2 1)(x, t) & = rm(e)^(theta_1 + macron(theta)_1) arrow(b)_1 M_(1 1)^(-1) = (rm(i)(macron(eta)_1 - eta_1))/D_(1 1) arrow(b)_1 rm(e)^(theta_1 + macron(theta)_1).
$
将上式带入 @ch4-eq-discrete-spectrum-relation 可得
$
  cases(
    delim: #none,
    -C_(1 2)^dagger(-x) A_1 = (rm(i)(macron(eta)_1 - eta_1))/(D_(1 1)^*(-x)) arrow(a)_1^dagger rm(e)^(theta_1 + macron(theta)_1) A_1,
    C_(2 1)(x) = (rm(i)(macron(eta)_1 - eta_1))/(D_(1 1)(x)) arrow(b)_1 rm(e)^(theta_1 + macron(theta)_1),
  )
  ==> arrow(b)_1/(D_(1 1)(x)) = (arrow(a)_1^dagger A_1)/(D_(1 1)^*(-x)).
$
记 $z = rm(e)^(theta_1 - macron(theta)_1)$, 则 $D_(1 1)(x) = rho_(1 1) z^(-1) + z, D_(1 1)^*(-x) = rho_(1 1)^* z + z^(-1)$, 则有
$ arrow(b)_1 (rho_(1 1)^* z + z^(-1)) = arrow(a)_1^dagger A_1 (rho_(1 1) z^(-1) + z) $
比较 $z$ 的次数有
$
  cases(
    delim: #none,
    arrow(b)_1 rho_(1 1)^* = arrow(a)_1^dagger A_1,
    arrow(b)_1 = arrow(a)_1^dagger A_1 rho_(1 1),
  )
  ==> abs(rho_(1 1))^2 = 1 ==> rho_(1 1) = rm(e)^(rm(i) omega), omega in RR.
$
又由于 $rho_(1 1) = arrow(b)_1 arrow(a)_1$, 则有
$
  rho_(1 1) = arrow(b)_1 arrow(a)_1 = 1/rho_(1 1)^* arrow(a)_1^dagger A_1 arrow(a)_1 ==> arrow(a)_1^dagger A_1 arrow(a)_1 = 1.
$
则有
$ arrow(a)_1^dagger A_1 arrow(a)_1 = 1, quad arrow(b)_1 = rho_(1 1) arrow(a)_1^dagger A_1, quad abs(rho_(1 1)) = 1 $
于是单孤子解为
$
  p(x,t)=(2 rm(i)alpha_1(u-l))/(rm(e)^(2 theta(u))+rho_(1 1)rm(e)^(2 theta(l))), quad u=rm(i)eta_1, quad l=rm(i)macron(eta)_1.
$ <ch4-eq-reverse-x-soliton-one>
若 $eta_1=-macron(eta)_1$ 且 $rho_(1 1)!=-1$, 分母为 $rm(e)^(2eta_1 x)+rho_(1 1)rm(e)^(-2eta_1 x)$, 对一切实 $x$ 非零, 解为有界静止孤子; 若 $rho_(1 1)=-1$, 分母在 $x=0$ 为零. 若 $eta_1!=-macron(eta)_1$, 写 $rho_(1 1)=rm(e)^(rm(i)omega)$, 则奇点位于 $x=0$ 且 $t=-(omega+pi+2pi k)/(4(eta_1^2-macron(eta)_1^2))$ ($k in ZZ$), 解不是全局正则的.

==== 多孤子解

取上下半平面谱点均在虚轴上的共极化子类, 各 $v_(k 0)=(a,1)^T$, $macron(v)_(j 0)=(b,1)$, 这里 $a$ 为二分量列, $b$ 为行. 设 $rho=b a$, $abs(rho)=1$. 令 $u_k=specvar_k$, $l_j=macron(specvar)_j$, $h_j=theta(l_j)$. 由行列的时空因子得
$ M_(j k)=(rho rm(e)^(h_j-theta_k)+rm(e)^(theta_k-h_j))/(l_j-u_k). $
因为 $theta_k(-x,t)^*=-theta_k(x,t)$, $h_j(-x,t)^*=-h_j(x,t)$, 且分母共轭后变号, 故
$ M(-x,t)^*=-M(x,t)/rho, quad (M^(-1)(-x,t))^*=-rho M^(-1)(x,t). $
写 $S=sum_(j,k)rm(e)^(theta_j+h_k)(M^(-1))_(j k)$. 上述恒等式给出 $C_(2 1)=S b$, $C_(1 2)^dagger(-x, t)=-rho S a^dagger$. 因此 $b=rho a^dagger A_1$, $a^dagger A_1 a=1$ 给出满足约化的一族数据. 对一般多极化谱数据仍应使用 @ch4-eq-discrete-spectrum-relation.

在共极化子类 $v_(k 0)=(arrow(a),1)^T$, $macron(v)_(j 0)=(arrow(b),1)$ 下, 重构公式给出
$
  p(x,t)=-2 rm(i)sum_(j,k=1)^N alpha_j rm(e)^(-theta_j-h_k)(M^(-1))_(j k), quad h_k=theta(macron(specvar)_k),
$ <ch4-eq-reverse-x-soliton>
其中 $alpha_j$ 为 $arrow(a)$ 的第一分量. 该式对满足 $arrow(b)=rho arrow(a)^dagger A_1$, $abs(rho)=1$, $arrow(a)^dagger A_1arrow(a)=1$ 的一族数据成立; 它不覆盖一般多极化数据.

=== 特征函数对称性与 RH 方法等价性

接下来我们证明利用特征函数对称性得到的特征值和特征向量与 RH 方法得到的结果等价, 也即证明下一节中定理的正确性.

考虑特征值和伴随特征值问题
$
  Y_x & = -rm(i) specvar Lambda Y + Q Y, \
  K_x & = rm(i) specvar K Lambda - K Q.
$
的特征向量分别为 $v'_k$ 和 $hat(v)'_k$. 不失一般性, 我们仅固定 $t=0$.
$
  P^+(specvar_k) v_k & = ([phi_+]_1, [phi_+]_2, [phi_-]_3) E^(-1) v_k = ([phi_+]_1, [phi_+]_2, [phi_-]_3) v_(k 0) \
                     & = alpha_k [phi_+]_1 + beta_k [phi_+]_2 + gamma_k [phi_-]_3 = 0.
$ <ch4-eq-kernel-linear-combination>
其中
$
  [phi_+]_1 ~ (e^(rm(i) specvar_k x), 0, 0)^T, quad [phi_+]_2 ~ (0, rm(e)^(rm(i) specvar_k x), 0)^T, quad x -> +infinity, quad [phi_-]_3 ~ (0, 0, rm(e)^(-rm(i) specvar_k x))^T, quad x -> -infinity
$
又由于
$ Y_(k x) ~ -rm(i) specvar_k Lambda Y_k ==> Y_k = rm(e)^(-rm(i) specvar_k x Lambda) c_± quad x -> pm infinity $
其中 $c_±$ 为常向量, 利用离散谱条件有
$
  Y_k -> (alpha'_k rm(e)^(rm(i) specvar_k x), beta'_k rm(e)^(rm(i) specvar_k x), 0)^T, quad x -> +infinity \
  Y_k -> (0, 0, -gamma'_k rm(e)^(-rm(i) specvar_k x))^T, quad x -> -infinity.
$
可设 $c_+ = (alpha'_k, beta'_k, 0)^T, c_- = (0, 0, -gamma'_k)^T$, 则在 $x in RR$ 上有
$ Y_k = alpha'_k [phi_+]_1 + beta'_k [phi_+]_2 = -gamma'_k [phi_-]_3 $
则有
$ alpha'_k [phi_+]_1 + beta'_k [phi_+]_2 + gamma'_k [phi_-]_3 = 0 $ <ch4-eq-kernel-linear-combination-2>
故 @ch4-eq-kernel-linear-combination 与 @ch4-eq-kernel-linear-combination-2 等价, 故 $v_(k 0) = c v'_(k 0)$, 不失一般性, 可令 $c = 1$, 则 $alpha_k = alpha'_k, beta_k = beta'_k, gamma_k = gamma'_k$, 也即 RH 方法得到的孤子解与特征函数对称性得到的孤子解等价.

现在我们可以对 @ch3-prob-RH-eigenvalue-consistency 做肯定的回答. 利用特征值问题得到的对称关系和 RH 方法得到的对称关系是相同的, 而且不但可以对原问题求对称性, 也可同时联立原问题和伴随问题求解对称性.

== 三种约化下的散射数据对称性

本节我们仿照上一章节, 先考虑 @ch4-eq-reduction-reverse-x - @ch4-eq-reduction-reverse-xt 三种约化下的散射数据对称性. 下一节考虑增加二重约化 @ch4-eq-reduction-q1 - @ch4-eq-reduction-q3 时的散射数据对称性.

=== 三种约化对称性

为表示方便, 我们约定符号 $specvar_k in CC_+, macron(specvar)_k in CC_-$ 为离散特征值, $v_(k 0), macron(v)_(k 0)$ 为对应的特征向量. $hat(specvar), hat(macron(specvar))$ 为我们通过对称关系找到的特征值.

#theorem[逆空间][
  对于逆空间 NLS 方程 @ch4-eq-reduction-reverse-x-p - @ch4-eq-reduction-reverse-x-q, 如果 $specvar$ 是一个特征值, 则 $-specvar^*$ 也是一个特征值. 因此, 非纯虚特征值总是以 $(specvar, -specvar^*)$ 的形式成对出现, 它们位于复平面的同一半平面. 对称关系如下:
  $ C_(2 1)(x, t) = -C_(1 2)(-x, t)^dagger A_1. $
  该约束由 $Q(-x)^dagger=M_1 Q M_1^(-1)$ 与重构公式逐块比较得到, 详细推导见 #link(<ch4-sec-discrete-spectrum-relation>)[特征向量约束关系] 小节.
  特别的, 在上述纯虚谱共极化子类中, 若设
  $
    v_(j 0) = v_0 = (arrow(a), 1)^T, quad macron(v)_(k 0) = macron(v)_0 = (arrow(b), 1), quad forall j, k in 1, 2, dots.h N
  $
  则满足 $arrow(b) = rho arrow(a)^dagger A_1$, 其中 $rho_0 = arrow(b) arrow(a)$, 且 $abs(rho_0) = 1$.

  进一步当上下半平面各包含一个纯虚特征值时. 必有
  $
    specvar_1 = rm(i) eta_1 in rm(i) RR_+, quad macron(specvar)_1 = rm(i) macron(eta)_1 in rm(i) RR_-, quad v_(1 0) = (arrow(a)_1, 1)^T, quad macron(v)_(1 0) = (arrow(b)_1, 1),
  $
  满足
  $ arrow(b)_1 = rho_(1 1) arrow(a)_1^dagger A_1, quad arrow(a)_1^dagger A_1 arrow(a)_1 = 1, quad abs(rho_(1 1)) = 1. $
] <ch4-thm-inverse-space>

在证明开始之前, 我们仿照上一章节, 先建立离散数据之间的关系.

考虑离散数据 ${specvar_k, macron(specvar)_k, alpha_k, beta_k, macron(alpha)_k, macron(beta)_k, gamma_k, macron(gamma)_k, 1 <= k <= N}$ 以及原谱问题 @ch4-eq-eigenvalue-problem 和伴随谱问题 @ch4-eq-eigenvalue-adjoint
$ Y_x = -rm(i) specvar Lambda Y + Q Y $ <ch4-eq-eigenvalue-problem>
$ K_x = rm(i) specvar K Lambda - K Q $ <ch4-eq-eigenvalue-adjoint>
考虑驻定情形, 其中
$
  Q(x) = mat(
    0, 0, p(x, 0);
    0, 0, q(x, 0);
    -r_1(x, 0), -r_2(x, 0), 0;
  )
$
这里 $p(x, 0), q(x, 0), r_1(x, 0), r_2(x, 0)$ 分别为 $p(x, t), q(x, t), r_1(x, t), r_2(x, t)$ 在 $t = 0$ 时的初值. 本节用 $Y_k$ 表示离散特征函数（即 Jost 解在 $specvar_k$ 处的列向量），用 $K_k$ 表示伴随行解；$Y_k$ 不是 §4.2 中的 Jost 矩阵 $J$，保留 $Y$ 只是为了与 $K$ 成对区分. 离散散射数据与离散特征值及特征向量的关系如下: 若 $specvar_k in CC_+$ 为原谱问题 @ch4-eq-eigenvalue-problem 的离散特征值, 则存在非零向量 $v_(k 0) = (alpha_k, beta_k, gamma_k)^T$, 使得对应的离散特征函数 $Y_k(x)$ 满足
$ Y_k(x) -> (alpha_k rm(e)^(rm(i) specvar_k x), beta_k rm(e)^(rm(i) specvar_k x), 0)^T, quad x -> +infinity, $
$
  Y_k(x) -> (0, 0, -gamma_k rm(e)^(-rm(i) specvar_k x))^T, quad x -> -infinity
$ <ch4-eq-eigenfunction-asymptotic>
同理, 若 $macron(specvar)_k in CC_-$ 为伴随谱问题 @ch4-eq-eigenvalue-adjoint 的离散特征值, 则存在非零向量 $macron(v)_(k 0) = (macron(alpha)_k, macron(beta)_k, macron(gamma)_k)$, 使得对应的离散特征函数 $K_k(x)$ 满足
$
  K_k(x) -> (macron(alpha)_k rm(e)^(-rm(i) macron(specvar)_k x), macron(beta)_k rm(e)^(-rm(i) macron(specvar)_k x), 0), quad x -> +infinity,
$
$
  K_k(x) -> (0, 0, -macron(gamma)_k rm(e)^(rm(i) macron(specvar)_k x)), quad x -> -infinity
$ <ch4-eq-eigenfunction-adjoint-asymptotic>
鉴于此联系, 为了推导(离散)散射数据的对称关系, 我们将利用特征值问题中离散特征模的对称关系 @ch4-eq-eigenvalue-problem - @ch4-eq-eigenvalue-adjoint.

#proof[
  此时 $r_1=a p^*(-x)+b q^*(-x)$, $r_2=b^*p^*(-x)+d q^*(-x)$. 冻结 $t=0$, 令 $Z=Y(-x)^dagger M_1$. 则
  $
    Z_x=-Y(-x)^dagger U(-x,0,specvar)^dagger M_1
    =Z(-rm(i) specvar^* Lambda-Q(x,0)).
  $

  故
  $ hat(Y)_x(x) = hat(Y)(x) (rm(i) hat(specvar) Lambda - Q(x)) $ <ch4-eq-eigenvector-symmetry>
  其中
  $ hat(Y)(x) = Y(-x)^dagger M_1, quad hat(specvar) = -specvar^*, $ <ch4-eq-eigenvector-symmetry-parameters>
  故 @ch4-eq-eigenvector-symmetry 显示若 $specvar_k in CC_+$ 为散射问题 @ch4-eq-eigenvalue-problem 的特征值, 则 $hat(specvar)_k = -specvar_k^* in CC_+$ 亦为特征值. 此外, $specvar_k$ 的列特征函数 $Y_k(x)$ 与 $hat(specvar)_k$ 的伴随行特征函数 $hat(Y)_k(x)$ 之间满足关系式 @ch4-eq-eigenvector-symmetry-parameters. 但是注意到 $(specvar, -specvar^*)$ 属于同半平面, 故未能联系起 $P^±$ 及对应特征向量. 我们需要通过约化关系及 $P^±$ 定义求解, 具体证明过程见 #link(<ch4-sec-discrete-spectrum-relation>)[特征向量约束关系] 小节; 其中由 $Q(-x)^dagger=M_1 Q M_1^(-1)$ 与重构公式逐块比较得到 $C_(2 1)=-C_(1 2)^dagger(-x)A_1$.
]

#theorem[逆时间][
  这种情况下 $b = c$, $p_1 = p(-t), q_1 = q(-t)$

  对于逆时间 NLS 方程 @ch4-eq-reduction-reverse-t-p - @ch4-eq-reduction-reverse-t-q. 若 $specvar_k in CC_+$ 是原谱问题的特征值, 则 $macron(specvar)_k = -specvar_k in CC_-$ 是伴随谱问题的特征值. 因此原问题与伴随问题的离散谱关于原点对称, 成对出现在相对半平面中; 注意 $-specvar$ 一般不是原问题的特征值.

  若 $specvar_k in CC_+$ 且 $macron(specvar)_k = -specvar_k in CC_-$, 其对应的特征向量 $v_(k 0)$ 和 $macron(v)_(k 0)$ 满足关系 $macron(v)_(k 0) = v_(k 0)^T M_2$.
] <ch4-thm-inverse-t>

#proof[
  由 $Q(x,-t)^T M_2=-M_2 Q(x,t)$, 令 $Z=Y(x,-t)^T M_2$, 计算得
  $
    Z_x=Y(x,-t)^T U(x,-t,specvar)^T M_2
    = Z(-rm(i)specvar Lambda-Q(x,t))=-Z U(x,t,-specvar).
  $
  在 $t=0$ 比较两端衰减系数, 即得 $macron(v)_(k 0)=v_(k 0)^T M_2$ (相差非零标量规范).

]

#remark[
  逆时间得到的对称关系为 $hat(specvar) = -specvar$, 联系了 $CC_±$ 的特征值, 这是其与逆空间, 逆时空最大的不同.
]

#theorem[逆时空][
  这种情形下 $b = c$, $p_1 = p(-x, -t), q_1 = q(-x, -t)$

  对于逆时空方程 @ch4-eq-reduction-reverse-xt-p - @ch4-eq-reduction-reverse-xt-q, 原问题的特征值 $specvar in CC_+$ 与伴随问题的特征值 $macron(specvar) in CC_-$ 可以在各自半平面内任意选取, 二者之间没有由对称性强制给出的配对. 因此离散谱无对称性限制, 但对应的特征向量必须满足
  $ C_(2 1)(x, t) = C_(1 2)^T(-x, -t) A_2. $
  在共极化子类中, 对任意正整数 $N$, 若
  $
    v_(j 0) = v_0 = (arrow(a), 1)^T, quad macron(v)_(k 0) = macron(v)_0 = (arrow(b), 1), quad forall j, k in 1, 2, dots.h N,
  $
  则其对应的特征向量满足
  $ arrow(b) = rho_0 arrow(a)^T A_2, $ <ch4-eq-eigenvector-symmetry-xt>
  其中 $rho_0=arrow(b) arrow(a)=pm 1$, $arrow(a)^T A_2 arrow(a)=1$. 这是一个共极化解族.
] <ch4-thm-inverse-xt>

#proof[
  取 $Z=Y(-x,-t)^T M_3$, 由 $Q(-x,-t)^T M_3=M_3 Q(x,t)$ 得
  $
    Z_x=-Y(-x,-t)^T U(-x,-t,specvar)^T M_3
    =Z(rm(i)specvar Lambda-Q(x,t)).
  $
  另一方面, 由重构公式 $Q=rm(i)[Lambda,P_1^+]$ 及 $Q(-x,-t)^T=M_3 Q M_3^(-1)$, 逐块比较非对角块即得 $C_(2 1)=C_(1 2)^T(-x,-t)A_2$. 变换保持谱参数, 交换原问题和伴随问题. 在共极化构造中 $rho=b a=plus.minus 1$. 置 $h_j=theta(macron(specvar)_j)$, 有
  $ M_(j k)=(rho rm(e)^(h_j-theta_k)+rm(e)^(theta_k-h_j))/(macron(specvar)_j-specvar_k). $
  反射 $(x,t)$ 使所有相位变号, 于是 $M(-x,-t)=rho M(x,t)$, $M^(-1)(-x,-t)=rho M^(-1)(x,t)$. 在 $S=sum_(j,k)rm(e)^(theta_j+h_k)(M^(-1))_(j k)$ 的记号下,
  $ C_(2 1)=S b, quad C_(1 2)^T(-x,-t) A_2=rho S a^T A_2. $
  因此取 $b=rho a^T A_2$, $a^T A_2 a=1$ 即满足所需的势约化.

]

二阶问题中可用交换矩阵交换自由空间的两个一维特征子空间. $3 times 3$ 情形下 $Lambda$ 的两个特征子空间维数为 $2$ 和 $1$, 因此这里采用原谱问题与伴随问题之间的行列对应.

=== 三种约化下解的动力学分析

逆空间与逆时间的单孤子可由同一行列式公式把 $h_k$ 换成相应的 $theta(macron(specvar)_k)$ 得到, 但奇点条件不同; 本节以逆时空为例, 因为其参数域最宽, 同时包含移动, 坍缩与周期行为.

==== 逆时空单孤子

取 $u=specvar_1 in CC_+$, $l=macron(specvar)_1 in CC_-$, $rho=plus.minus 1$, $alpha$ 为极化向量 $arrow(a)$ 的第一分量. 由 @ch4-eq-RHP-reflectionless 的 $M_(1 1)$ 与 $C_(1 2)$ 得
$
  p=(2 rm(i)alpha(u-l))/(rm(e)^(2 theta(u))+rho rm(e)^(2 theta(l))) =(2 rm(i)alpha(u-l)rm(e)^(-2 theta(u)))/(1+rho rm(e)^(2(theta(l)-theta(u)))).
$ <ch4-eq-reverse-xt-one-soliton>
令 $Delta=l-u$, $D=l^2-u^2$. 由于 $Im(l)<0<Im(u)$, $Im(Delta)!=0$. 分母两项等模等价于
$ 2 Im(Delta)x-4 Im(D)t=0, $
即等模线 $x=V t$, $V=2 Im(D) slash Im(Delta)$. 这里两项的指数都是 $+2theta$: 等模条件为 $Re theta(u)=Re theta(l)$, 因 $Im u>0>Im l$ 这是一条非退化直线; 若把某一项的指数符号写反, 等模线会变成另一条直线, 单孤子的速度与奇点位置都会改变. 在此线上
$
  abs(p(V t,t))=(2 abs(alpha)abs(u-l)rm(e)^(omega_1 t))/(abs(1+rho rm(e)^(rm(i)omega_2 t))), quad omega_1=-2 V Im(u)+4 Im(u^2), quad omega_2=-2 V Re(Delta)+4 Re(D).
$ <ch4-eq-reverse-xt-modulus>

参数条件与行为可归纳如下:
- *无平移*: $Im(D)=0$, 即 $V=0$. 等模线为 $x=0$; 若同时 $omega_1=omega_2=0$ 且 $rho=1$, 则 $abs(p)$ 不随 $t$ 变, 是严格平稳的孤子.
- *移动*: $Im(D)!=0$. 等模线以速度 $V$ 平移.
- *指数增长或衰减*: $omega_1!=0$. 在相邻奇点之间, 幅值按 $rm(e)^(omega_1 t)$ 增长或衰减, 解不是全局有界的.
- *周期坍缩*: $omega_1=0$ 且 $omega_2!=0$. 在等模线上分母零点为 $t_k$ 满足 $rm(e)^(rm(i)omega_2 t_k)=-rho$, 相邻间隔 $2 pi slash abs(omega_2)$; 两次坍缩之间解有界.
- *无坍缩平移波*: $omega_1=omega_2=0$ 且 $rho=1$. 分母不再有相位抵消, 沿等模线 $abs(p)$ 为常数; 若 $V=0$ 则为静止孤子, 若 $V!=0$ 则为平移孤子.
- *整线奇异*: $omega_1=omega_2=0$ 且 $rho=-1$. 分母在整条等模线上为零, 解在该线上奇异.

若 $alpha!=0$, 分母零点给出 $p$ 的奇点. 由 @ch4-eq-reverse-xt-modulus, 若 $omega_2!=0$, 实际奇点为 $(x,t)=(V t_k,t_k)$, 其中 $t_k$ 满足上式; 它们都在等模线上, 但一般不是整条线. 若 $omega_2=0$, 则没有可调的相位: $rho=1$ 时分母无零点, $rho=-1$ 时整条等模线奇异; 但若 $omega_1!=0$, 幅值仍会指数增长或衰减.

等模线只是分母两项模相等的轨迹, 一般不是严格的峰值轨迹. 在 $omega_1=omega_2=0$, $rho=1$ 的平移波情形, $abs(p)$ 沿该线为常数; 其它参数下若要把该线解释为波峰轨迹, 还需另作极值分析, 本文不声称.

对 $N=2$, @ch4-eq-RHP-reflectionless 给出的是行列式解, 一般不是两个单孤子的线性叠加. 若要作 $t->pm infinity$ 的渐近分解, 至少需要: (i) 四个谱点互异且 $M$ 在所需区域可逆; (ii) 两条等模线的速度不同; (iii) 相位函数没有持久共振. 这些条件下的渐近展开本文未给出, 因此不把 "N=2 为弹性或非弹性相互作用" 作为定理.

==== 谱数据与波形：$3 times 3$ 情形

本小节只把附录 A 的“谱数据—波形”词典搬到 $3 times 3$ 的单孤子公式 @ch4-eq-reverse-xt-one-soliton 上, 说明哪些结论可以直接沿用, 哪些仍需额外证明.

+ *参数对应*: $u=specvar_1 in CC_+$ 与 $l=macron(specvar)_1 in CC_-$ 的实部控制移动与相位, 虚部之差控制振幅尺度; 极化向量 $arrow(a)$ 的第一分量 $alpha$ 控制整体幅度与相位, $rho=plus.minus 1$ 控制分母两项的相对符号.
+ *有界性与正则性*: 若 $alpha!=0$, 分母在 $RR^2$ 上无零点, 则 @ch4-eq-reverse-xt-one-soliton 给出光滑有界解; 分母零点给出奇点, 其位置由 @ch4-eq-reverse-xt-modulus 的等模线与相位抵消条件共同决定. 这与附录 A 的单孤子情形结构相同, 但分母是两项指数之和, 不是单个 $op("sech")$.
+ *束缚态*: 离散谱点 $(specvar_k, macron(specvar)_k)$ 对应 $3 times 3$ 谱问题的束缚态; 在共极化子类 $v_(k 0)=(arrow(a),1)^T$, $macron(v)_(k 0)=(arrow(b),1)$, $arrow(b)=rho arrow(a)^dagger A_1$ 中, 单孤子参数与谱点一一对应. 一般多极化数据的分类尚未完成, 不能把共极化结论外推到所有离散数据.
+ *运动与静止*: 速度由等模线速度 $V=2 Im(D) slash Im(Delta)$ 给出; $Im(D)=0$ 时静止, $Im(D)!=0$ 时移动. 但等模线不是峰值轨迹, 峰值位置一般偏离 $x=V t$, 见前述 remark.
+ *$N=2$*: 行列式解一般不是两个单孤子的线性叠加; 只有四个谱点互异、$M$ 可逆、两条等模线速度不同且无持久共振时, 才可望作 $t->pm infinity$ 的渐近分解. 该渐近展开未在本文完成.

#remark[
  上述结论中, 只有“单孤子显式公式 + 分母零点分类”是本文直接证明的; “束缚态一一对应”与“$N=2$ 渐近分解”在 $3 times 3$ 情形仍是条件性/待证陈述. 若要把附录 A 的定理完整推广到 $3 times 3$, 需要先证明 $P^pm$ 的核向量与离散谱数据的一一对应在一般极化下成立, 这一步超出本章范围.
]

== 进一步考虑二重约化情形

4.1 节的 12 个子情形给出了场方程层面的双重约化. 要把它们提升为离散散射数据的分类, 需要对每个子情形重复 4.3 节的核向量约束分析; 本文目前只完成了三种主约化 (4.4 节) 与共极化子类 (4.3 节) 的推导, 二重约化的完整分类留作后续工作.
