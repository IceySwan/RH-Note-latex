#import "/styles/lib.typ": *

= 预备知识

虽然 RH方法的前置知识仅限于线性代数和复分析, 但鉴于读者水平参差不齐, 本章节将介绍若干常用概念.

== Plemelj 公式

#theorem[Abel 定理][
  设 $A in CC$, 对矩阵微分方程 $Y_x = A Y$, 可得标量微分方程
  $ (det Y)_x = tr(A) det Y $
  从而有
  $ det Y(x) = det Y(x_0) dot exp(integral_(x_0)^x tr(A(t)) rm(d) t) $
] <ch1-thm-Abel>

#proof[
  由行列式的求导公式有,
  $ (det Y)_x = tr(adj(Y) Y_x), $
  其中 $adj(Y)$ 表示 $Y$ 的伴随矩阵. 代入 $Y_x = A Y$, 并利用迹的循环不变性, 得
  $ (det Y)_x = tr(adj(Y) A Y) = tr(Y adj(Y) A). $
  根据伴随矩阵恒等式 $Y adj(Y) = (det Y) I$ 可得
  $ (det Y)_x = tr((det Y) A) = tr(A) det Y ==> det Y(x) = c_0 exp(integral_(x_0)^x tr(A(t)) rm(d) t), $
  再令 $x = x_0$, 有 $c_0 = det Y(x_0)$, 即证.
]

#theorem[Morera 定理][
  如果 $f(z)$ 在单连通区域 $D$ 内连续, 且对于 $D$ 内任意闭曲线 $Sigma$, 有 $integral_Sigma f(z) rm(d) z = 0$, 则 $f(z)$ 在 $D$ 内解析.
] <ch1-thm-Morera>

#definition[Schwartz 空间][
  欧几里得空间 $RR^n$ 上的 Schwartz 空间 $cal(S)(RR^n)$ 定义为
  $
    cal(S)(RR^n) = { f in C^infinity(RR^n) : norm(f)_(alpha, beta) = sup_(x in RR^n) abs(x^alpha partial_beta f(x)) < infinity, forall alpha, beta in ZZ }
  $
  其中 $alpha, beta$ 为多重指标, $partial_beta = partial_(x_1)^(beta_1) dots.c partial_(x_n)^(beta_n)$. 这里 $f$ 称为速降函数或 Schwartz 函数.
]

简单来说，速降函数是指当 $x -> pm infinity$ 时, 函数即任意阶导数趋近于零的速度比所有的多项式的倒数都快.

#definition[Bellmann-Gronwall 不等式][
  设 $u(t)$ 和 $g(t)$ 是定义在区间 $[t_0, T]$ 上的非负连续函数, 且满足
  $ u(t) <= A + integral_(t_0)^t g(s) u(s) rm(d) s, quad t in [t_0, T] $
  其中 $A$ 为常数, 则
  $ u(t) <= A exp(integral_(t_0)^t g(s) rm(d) s), quad t in [t_0, T] $
] <ch1-def-Gronwall>

#theorem[Painleve 开拓定理][
  设 $D_1, D_2$ 为两个没有公共点的区域, 边界为 $Gamma$, 并设 $f_1(z), f_2(z)$ 分别在 $D_1, D_2$ 内解析, 在 $D_1 + Gamma, D_2 + Gamma$ 上连续, 且 $f_1(z) = f_2(z), forall z in Gamma$, 则
  $
    f(z) = cases(
      f_1(z) & z in D_1,
      f_1(z) = f_2(z) quad & z in Gamma,
      f_2(z) & z in D_2,
    )
  $
  在 $D_1 + D_2 + Gamma$ 内解析.
] <ch1-thm-Painleve>

#proof[
  显然 $f(Z)$ 在 $D_1 + D_2 + Gamma$ 上连续, 根据 Morera 定理, 只需证明 $f(z)$ 沿任何闭曲线 $Sigma$ 的积分为 $0$.

  如果 $Sigma subset D_1$, 或 $Sigma subset D_2$, 则由 $f(z)$ 的解析性可得
  $ integral_Sigma f(z) rm(d) z = 0, $
  如果 $Sigma$ 同时包含于 $D_1, D_2$ 内, 把 $Gamma$ 在 $Sigma$ 内的曲线记为 $C_gamma$, 则
  $
    integral_(C_1 + C_gamma) f(z) rm(d) z = 0, quad integral_(C_1 + C_gamma)^- f(z) rm(d) z = 0.
  $
  故
  $
    integral_Sigma f(z) rm(d) z = integral_(C_1 + C_2) f(z) rm(d) z = integral_(C_1 + C_gamma) f(z) rm(d) z = integral_(C_1 + C_gamma^-) f(z) rm(d) z = 0.
  $
]

#lemma[
  设 $Sigma$ 为有限分段光滑曲线, $f(xi)$ 在 $z in Sigma$ 处满足 $mu$ 次 Hölder 条件, 即存在常数 $M > 0$ 使得
  $ abs(f(xi) - f(z)) <= M abs(xi - z)^mu, quad forall xi in Sigma. $
  其中 $0 < mu <= 1$. 若 $z' -> z$ ($z' in CC without Sigma$) 时 $h slash d$ 有界, 其中
  $ h = abs(z' - z), quad d = min_(xi in Sigma) abs(xi - z'), $
  则
  $
    lim_(z' -> z) 1/(2 pi rm(i)) integral_Sigma (f(xi) - f(z))/(xi - z') med rm(d) xi = 1/(2 pi rm(i)) integral_Sigma (f(xi)
    - f(z))/(xi - z) med rm(d) xi.
  $
]

#proof[
  由 Hölder 条件知右端积分绝对收敛. 将两式相减得
  $
    1/(2 pi rm(i)) integral_Sigma (f(xi) - f(z))/(xi - z') med rm(d) xi - 1/(2 pi rm(i)) integral_Sigma (f(xi) - f(z))/(xi -z) med rm(d) xi
    = 1/(2 pi rm(i)) integral_Sigma (z' - z)/(xi - z') dot (f(xi) - f(z))/(xi - z) med rm(d) xi.
  $
  对任意 $delta > 0$, 记 $Sigma_delta = {xi in Sigma : abs(xi - z) <= delta}$, 将上述积分拆分为 $Delta_1 + Delta_2$, 其中
  $
    abs(Delta_1) & = abs(1/(2 pi rm(i)) integral_(Sigma_delta) (z' - z)/(xi - z') dot (f(xi) - f(z))/(xi - z) med rm(d) xi) <= (h M)/(2 pi d) integral_(Sigma_delta) abs(xi - z)^(mu - 1) med abs(rm(d) xi) <= (h M)/(2 pi d) integral_0^delta t^(mu - 1) med rm(d) t = (h M delta^mu)/(2 pi d mu) , \
    abs(Delta_2) & = abs(1/(2 pi rm(i)) integral_(Sigma without Sigma_delta) (z' - z)/(xi - z') dot (f(xi) - f(z))/(xi - z) med rm(d) xi).
  $
  固定 $delta > 0$, $forall xi in Sigma without Sigma_delta$, 有 $abs(xi - z) > delta$. 当 $abs(z' - z) < delta / 2$ 时, 有
  $abs(xi - z') >= abs(xi - z) - abs(z' - z) > delta / 2$,
  从而
  $
    abs(Delta_2) <= abs(z' - z)/(2 pi) integral_(Sigma without Sigma_delta) abs(f(xi) - f(z))/(abs(xi - z') abs(xi - z)) med
    abs(rm(d) xi) <= abs(z' - z)/(pi delta) integral_(Sigma without Sigma_delta) abs(f(xi) - f(z))/abs(xi - z) med abs(
      rm(d)
      xi
    ).
  $
  当 $z' -> z$ 时 $abs(Delta_2) -> 0$. 故 $exists eta in (0, delta / 2)$, 使得当 $0 < abs(z' - z) < eta$ 时, 恒有 $abs(Delta_2) < epsilon / 2$.

  综上, 当 $0 < abs(z' - z) < eta$ 时, 有 $abs(Delta_1 + Delta_2) <= abs(Delta_1) + abs(Delta_2) < epsilon$, 引理得证.
]

#theorem[Plemelj 定理][
  设 $Sigma$ 为有向有限分段光滑曲线 (正向左侧与右侧分别记为 $Sigma_+$ 与 $Sigma_-$, 对正定向闭曲线即分别为内部与外部区域), $z in Sigma$ 为正则点且不为端点. 设 $f(xi)$ 在 $z$ 处满足 $mu$ 次 Hölder 条件 ($0 < mu <= 1$), 且当 $z' -> z$ ($z' in Sigma_± subset.eq CC without Sigma$) 时 $h slash d$ 有界, 其中 $h = abs(z' - z), quad d = min_(xi in Sigma) abs(xi - z')$. 若记
  $ F(z') = 1/(2 pi rm(i)) integral_Sigma f(xi)/(xi - z') med rm(d) xi, quad z' in CC without Sigma, $
  并在 $z in Sigma$ 处以 Cauchy 主值积分定义 $F(z) = pv 1/(2 pi rm(i)) integral_Sigma f(xi)/(xi - z) med rm(d) xi$, 则
  $
    F_+(z) & = lim_(z' -> z) F(z') = F(z) + 1/2 f(z), \
    F_-(z) & = lim_(z' -> z) F(z') = F(z) - 1/2 f(z).
  $ <ch1-eq-Plemelj>
]

#proof[
  首先证明正定向闭曲线情形. 当 $z' in Sigma_+$ 时, 由 Cauchy 积分公式有 $1/(2 pi rm(i)) integral_Sigma 1/(xi - z') med rm(d) xi = 1$, 于是
  $
    F(z') = 1/(2 pi rm(i)) integral_Sigma (f(xi) - f(z))/(xi - z') med rm(d) xi + f(z).
  $
  由前面的引理取极限, 得
  $
    F_+(z) = lim_(z' -> z) F(z') = 1/(2 pi rm(i)) integral_Sigma (f(xi) - f(z))/(xi - z) med rm(d) xi + f(z).
  $
  因 $z$ 为光滑点, 记 $Sigma_r = {xi in Sigma : abs(xi - z) <= r}$, 主值积分满足 $pv 1/(2 pi rm(i)) integral_Sigma 1/(xi - z) med rm(d) xi = 1/2$,
  $
    1/(2 pi rm(i)) integral_Sigma (f(xi) - f(z))/(xi - z) med rm(d) xi
    & = lim_(r -> 0^+) (1/(2 pi rm(i)) integral_(Sigma) f(xi)/(xi - z) med rm(d) xi - f(z)/(2 pi rm(i)) integral_(Sigma) 1/(xi - z) med rm(d) xi) \
    & = F(z) - 1/2 f(z),
  $
  从而 $F_+(z) = F(z) + 1/2 f(z)$.

  当 $z' in Sigma_-$ 时, $1/(2 pi rm(i)) integral_Sigma 1/(xi - z') med rm(d) xi = 0$, 同理由引理得
  $
    F_-(z) = lim_(z' -> z \ z' in Sigma_-) 1/(2 pi rm(i)) integral_Sigma (f(xi) - f(z))/(xi - z') med rm(d) xi = 1/(2 pi rm(i)) integral_Sigma (f(xi) - f(z))/(xi - z) med rm(d) xi = F(z) - 1/2 f(z).
  $

  下证 $Sigma$ 为开曲线情形. 补充分段光滑曲线 $Sigma'$, 使得 $Sigma union Sigma'$ 构成正定向闭曲线, 不妨令 $forall xi in Sigma', med f(xi) = 0$. 因为 $z$ 不是 $Sigma$ 的端点, 所以 $z in.not Sigma'$, 扩充后的 $f$ 在 $z$ 处仍满足 $mu$ 次 Hölder 条件, 且
  $
    F(z') = 1/(2 pi rm(i)) integral_(Sigma union Sigma') f(xi)/(xi - z') med rm(d) xi, quad F(z) = pv 1/(2 pi rm(i)) integral_(Sigma union Sigma') f(xi)/(xi - z) med rm(d) xi.
  $
  直接对闭曲线 $Sigma union Sigma'$ 应用上述闭曲线情形的结论, 即得
  $
    F_±(z) = lim_(z' -> z) 1/(2 pi rm(i)) integral_(Sigma union Sigma') f(xi)/(xi - z') med rm(d) xi = F(z) ± 1/2 f(z).
  $
]

#remark[
  如果 $z in Sigma$ 为角点, 记其两条单侧切线在 $Sigma_+$ 一侧的夹角为 $alpha in (0, 2 pi)$, 则在 $z$ 处有主值积分 $pv 1/(2 pi rm(i)) integral_Sigma 1/(xi - z) med rm(d) xi = alpha/(2 pi)$. 与定理证明同理, 当 $z' -> z$ 且 $h slash d$ 有界时可得
  $
    F_+(z) & = lim_(z' -> z \ z' in Sigma_+) 1/(2 pi rm(i)) integral_Sigma f(xi)/(xi - z') med rm(d) xi = 1/(2 pi rm(i)) integral_Sigma (f(xi) - f(z))/(xi - z) med rm(d) xi + f(z) = F(z) + (1 - alpha/(2 pi)) f(z), \
    F_-(z) & = lim_(z' -> z \ z' in Sigma_-) 1/(2 pi rm(i)) integral_Sigma f(xi)/(xi - z') med rm(d) xi = 1/(2 pi rm(i)) integral_Sigma (f(xi) - f(z))/(xi - z) med rm(d) xi = F(z) - alpha/(2 pi) f(z).
  $ <ch1-eq-arc-Plemelj>
  当 $alpha = pi$ 时, 该公式退化为 @ch1-eq-Plemelj
]

#definition[Plemelj 公式][
  由 @ch1-eq-Plemelj, @ch1-eq-arc-Plemelj 可以看出, 无论 $z$ 是正则点还是角点, 都有
  $
    F_+(z) - F_-(z) & = f(z), quad z in Sigma \
    F_+(z) - F_-(z) & = 1/(pi rm(i)) integral_Sigma f(xi)/(xi - z) rm(d) xi =: H(f)(z)
  $
  称为标量 RH 问题, 其解可用 Cauchy 积分给出
  $ F(z) = A + 1/(2 pi rm(i)) integral_Sigma f(xi)/(xi - z) rm(d) xi, quad z in CC $
  其中 $A$ 为任意常数, 一般被边值或渐进条件决定, 这一公式被称为 Plemelj 公式.
]

对于如下 RH 问题
$ G_+(z) = G_-(z) v(z), quad z in Sigma $
只需两边取对数变换则有
$ ln G_+(z) - ln G_-(z) = ln v(z), quad z in Sigma $
由 Plemelj 公式, 则有
$
  ln G(z) = A + 1/(2 pi rm(i)) integral_Sigma v(xi)/(xi - z) rm(d) xi ==> G(z) = B exp(1/(2 pi rm(i)) integral_Sigma f(xi)/(xi - z) rm(d) xi), quad z in Sigma
$
其中 $B$ 为任意常数.

== 矩阵 RH 问题

#definition[RH 问题][
  设 $Sigma$ 为复平面 $CC$ 内的有向路径, 假设存在一个 $Sigma^0$ 上的光滑映射 $v(z) : Sigma -> GL(n, CC)$, 则 $(Sigma, v)$ 决定了一个 RH 问题, 寻找一个 $n$ 阶矩阵 $M(z)$ 满足
  $ M(z) "在" CC without Sigma "上解析", quad M_±(z) = lim_(z' -> z, z' in Sigma_±) M(z'), $ <ch1-eq-RH-analytic>
  $ M_+(z) = M_-(z) v(z), quad z in Sigma, $ <ch1-eq-RH-jump>
  $ M(z) -> I, quad z -> infinity. $ <ch1-eq-RH-asymptotic>
  其中 $M_±$ 表示在正负区域内 $z' -> z$ 时的极限, $Sigma$ 称为跳跃曲线, $v(z)$ 称为跳跃矩阵.
]

根据 Beadls-Coifman 定理, 如上 RH 问题的解可通过如下方式构造: 不妨设跳跃矩阵 $v(z)$ 具有如下分解
$ v = (b_-)^(-1) b_+ $
由此, 可构造
$ w_+ = b_+ - I, quad w_- = I - b_-, quad w = w_+ + w_- = b_+ - b_-, $
进一步可定义 Cauchy 投影算子
$
  (C_± f)(z) = lim_(z' -> z in Sigma \ z' in pm Sigma) 1/(2 pi rm(i)) integral_Sigma f(xi)/(xi - z') rm(d) xi, quad z in Sigma
$ <ch1-eq-Cauchy-projection>
则可以证明如果 $f(z) in L^2(Sigma)$, 则 $C_± : L^2 -> L^2$ 的有界算子, 且 $C_+ - C_- = 1$, 再定义算子
$ C_w f = C_+(f w_-) - C_-(f w_+) $ <ch1-eq-Cauchy-projection-operator>
则 $C_w: L^2 inter L^infinity -> L^2$ 的有界算子.

#theorem[Beals--Coifman 定理][
  设 $v in GL(n, CC)$ 在 $Sigma$ 上 Hölder 连续, $det v = 1$, 且 $v$ 有上述分解, 其中 $b_±, b_±^(-1) in L^infinity(Sigma)$, $w_± in L^2 inter L^infinity(Sigma)$; 若算子 $I - C_w$ 在 $L^2(Sigma)$ 上可逆, 则方程
  $ (I - C_w) mu = I $ <ch1-eq-RH-singular-integral>
  有唯一解 $mu in I + L^2(Sigma)$, 即
  $ mu = I + (I - C_w)^(-1) C_w I, $
  且
  $ M(z) = I + 1/(2 pi rm(i)) integral_Sigma (mu(xi) w(xi))/(xi - z) rm(d) xi $ <ch1-eq-RH-solution-matrix>
  是上述 RH 问题的唯一解. 在 $M - I$ 具有 $L^2$ 边值的意义下, RH 问题的可解性等价于方程 @ch1-eq-RH-singular-integral 的可解性.
]

#proof[
  只需验证 @ch1-eq-RH-solution-matrix 满足跳跃条件与无穷远条件. 由 $C_±$ 的定义,
  $
    M_+ & = I + C_+(mu w) = I + C_+(mu w_-) + C_+(mu w_+) \
        & = I + C_+(mu w_-) + C_-(mu w_+) + mu w_+ \
        & = I + C_w(mu) + mu w_+.
  $
  由 $(I - C_w)mu = I$ 得 $C_w mu = mu - I$, 故
  $ M_+ = mu + mu w_+ = mu (I + w_+) = mu b_+. $
  同理, 由 $C_+(mu w_-) = C_-(mu w_-) + mu w_-$ 得 $C_-(mu w) = C_w(mu) - mu w_-$, 故
  $
    M_- & = I + C_-(mu w) = I + C_-(mu w_-) + C_-(mu w_+) \
        & = I + C_w(mu) - mu w_- = mu - mu w_- = mu (I - w_-) = mu b_-.
  $
  因此
  $ M_+(z) = mu b_+ = mu b_- (b_-)^(-1) b_+ = M_-(z) v(z). $
  又 $mu - I in L^2(Sigma)$ 且 $w in L^2(Sigma)$, 故 $(mu - I) w in L^1(Sigma)$. 若 $Sigma$ 有界, 则 $w in L^1(Sigma)$, 从而当 $z -> infinity$ 时积分项趋于零, 即 $M(z) -> I$; 若 $Sigma$ 无界, 还需额外假设 $mu w in L^1(Sigma)$ (例如 $w$ 有紧支集或足够衰减).

  下证唯一性. 先证 $M$ 可逆. 对 @ch1-eq-RH-jump 取行列式, 由 $det v = 1$ 得 $det M_+ = det M_-$. 由 Painlevé 开拓定理, $det M$ 延拓为 $CC$ 上的解析函数; 又由 @ch1-eq-RH-asymptotic, $det M(z) -> 1$ ($z -> infinity$). 故 $det M$ 有界, 由 Liouville 定理为常数, 再由无穷远极限得 $det M equiv 1$. 特别地, $M(z)$ 处处可逆.

  设 $tilde(M)$ 为另一解. 由同样的行列式论证, $tilde(M)$ 也可逆. 在 $Sigma$ 上,
  $
    (M tilde(M)^(-1))_+ & = M_+ tilde(M)_+^(-1) = M_- v (tilde(M)_- v)^(-1) \
                        & = M_- v v^(-1) (tilde(M)_-)^(-1) = M_- (tilde(M)_-)^(-1) = (M tilde(M)^(-1))_-.
  $
  故 $M tilde(M)^(-1)$ 在 $Sigma$ 两侧有相同的连续边值, 由 Painlevé 开拓定理延拓为 $CC$ 上的解析函数. 又 $M, tilde(M) -> I$ ($z -> infinity$), 故 $M tilde(M)^(-1)$ 有界, 由 Liouville 定理为常矩阵; 再由无穷远极限得 $M tilde(M)^(-1) = I$, 即 $M = tilde(M)$.
]

#remark[
  由 RH 问题解的唯一性, 解 $M$ 与跳跃矩阵 $v$ 的分解无关, 但 $mu$ 依赖于分解. 取平凡分解
  $ b_- = I, quad b_+ = v, $
  则 $w_- = 0, quad w_+ = v - I, quad w = v - I$, 且
  $ C_w f = C_+(f w_-) + C_-(f w_+) = C_-(f(v - I)), quad mu = (I - C_w)^(-1) I. $
  于是 RH 问题的解为
  $ M(z) = I + 1/(2 pi rm(i)) integral_Sigma (mu(xi)(v(xi) - I))/(xi - z) rm(d) xi. $ <ch1-eq-RH-solution>
  直接回验: 由 $(I - C_w)mu = I$ 得 $C_w mu = mu - I$, 故
  $ M_- = I + C_-(mu(v - I)) = I + C_w mu = mu, quad M_+ = M_- + mu(v - I) = mu v = M_- v. $
  这与 $M_+ = mu b_+$, $M_- = mu b_-$ 一致.
]
#problem[
  RH 方法的关键思想是改变积分路径: 通过跳跃矩阵的分解对积分路径作形变, 再取极限去掉跳跃矩阵为单位阵的部分, 把问题化为可解的 RH 问题. 一个自然的问题是: 为什么可以扔掉跳跃矩阵为单位阵的路径? 换句话说, 为什么这类路径对 RH 问题的解没有贡献?
]
由表达式 @ch1-eq-RH-solution 可以直接看出. 将积分路径分解为 $Sigma = Sigma_1 + Sigma_2$, 且
$
  v(z) = cases(
    v_1(z) & z in Sigma_1,
    I & z in Sigma_2,
  )
$
其中 $v_1(z) != I$ 在 $Sigma_1$ 上. 则在 $Sigma_1$ 上 $v - I = v_1 - I != 0$, 在 $Sigma_2$ 上 $v - I = 0$, 故
$
  M(z) & = I + 1/(2 pi rm(i)) integral_Sigma (mu(xi) (v(xi) - I))/(xi - z) rm(d) xi \
  & = I + 1/(2 pi rm(i)) integral_(Sigma_1) (mu(xi) (v_1(xi) - I))/(xi - z) rm(d) xi + 1/(2 pi rm(i)) integral_(Sigma_2) (mu(xi) (I - I))/(xi - z) rm(d) xi \
  & = I + 1/(2 pi rm(i)) integral_(Sigma_1) (mu(xi) (v_1(xi) - I))/(xi - z) rm(d) xi.
$
因此 RH 问题 $(Sigma, v)$ 与 $(Sigma_1, v_1)$ 的解相同: 从积分表示看, $Sigma_2$ 上的被积函数为零; 从跳跃条件看, $Sigma_2$ 上 $M_+ = M_-$, 由 Painlevé 开拓定理, 解可跨过 $Sigma_2$ 解析延拓. 所以跳跃矩阵为单位阵的路径 $Sigma_2$ 对解没有贡献, 可以舍去, 只需求 $Sigma_1$ 上的 RH 问题.

#lemma[
  设 $A, B$ 为 $n$ 阶复矩阵, 且 $A B = B A$. 对 $A$ 的任意特征值 $lambda$, 特征子空间 $E_lambda(A) := ker(A - lambda I)$ 在 $B$ 的作用下保持不变, 即
  $ B E_lambda(A) subset.eq E_lambda(A). $
  特别地, 若 $A$ 有 $n$ 个互不相同的特征值 $lambda_1, dots.h, lambda_n$, 且
  $ A r_i = lambda_i r_i, quad i = 1, dots.h, n, $
  则存在 $mu_i in CC$ 使得
  $ B r_i = mu_i r_i, quad i = 1, dots.h, n. $
  因而 $r_1, dots.h, r_n$ 构成 $A, B$ 的一组公共特征向量基, 且 $A, B$ 可同时对角化.
] <ch1-lem-commuting-matrices>

#proof[
  任取 $v in E_lambda(A)$, 则
  $ (A - lambda I) B v = B (A - lambda I) v = 0. $
  因而 $B v in E_lambda(A)$, 即 $B E_lambda(A) subset.eq E_lambda(A)$.

  设 $A$ 有 $n$ 个互异特征值, $E_(lambda_i)(A) = span {r_i}$. 由于 $B r_i in E_(lambda_i)(A)$, 存在 $mu_i in CC$ 使得 $B r_i = mu_i r_i$. 令 $R = (r_1, dots.h, r_n)$, 则 $R$ 可逆, 且
  $ R^(-1) A R = diag(lambda_1, dots.h, lambda_n), quad R^(-1) B R = diag(mu_1, dots.h, mu_n). $
]

#remark[
  由 $A B = B A$ 也易见 $B rm(e)^(A x) = rm(e)^(A x) B$.
]

考虑常系数齐次线性方程组
$ (rm(d) y)/(rm(d) x) = A y. $ <ch1-eq-linear-system>

#corollary[
  设 $A in CC^(n times n)$ 有 $n$ 个互不相同的特征值 $lambda_1, dots.h, lambda_n$, 相应的特征向量为 $r_1, dots.h, r_n$. 则
  $
    Phi(x) = (rm(e)^(lambda_1 x) r_1, rm(e)^(lambda_2 x) r_2, dots.h, rm(e)^(lambda_n x) r_n) = R diag(rm(e)^(lambda_1 x), dots.h, rm(e)^(lambda_n x))
  $
  为方程 @ch1-eq-linear-system 的基解矩阵 (且 $Phi(0) = R$ 可逆), 其中 $R = (r_1, dots.h, r_n)$.
]

现考虑常系数偏微分方程组
$ (partial y)/(partial x) = A y, quad (partial y)/(partial t) = B y. $ <ch1-eq-linear-system-xt>

#corollary[
  设 $A, B$ 为 $n$ 阶矩阵, 满足 $A B = B A$, 且 $A$ 有 $n$ 个互不相同的特征值. 记
  $ A r_i = lambda_i r_i, quad B r_i = mu_i r_i. $
  则上述方程组的规范化基解矩阵为
  $
    F(x, t) = rm(e)^(A x) rm(e)^(B t) = rm(e)^(A x + B t) = R diag(rm(e)^(lambda_1 x + mu_1 t), dots.h, rm(e)^(lambda_n x + mu_n t)) R^(-1),
  $
  其中 $F(0, 0) = I$. 因而方程组的一般解为 $y(x, t) = rm(e)^(A x + B t) c_0$, 其中 $c_0 in CC^n$ 为常向量. 同理有
  $ Phi(x, t) = F(x, t) R = (rm(e)^(lambda_1 x + mu_1 t) r_1, dots.h, rm(e)^(lambda_n x + mu_n t) r_n) $
  也是该方程组的基解矩阵.
]

#proof[
  对任意解 $y(x, t)$, 令 $c(t) = rm(e)^(-A x) y(x, t)$. 由 $y_x = A y$ 及 $A rm(e)^(-A x) = rm(e)^(-A x) A$ 得 $partial_x c = 0$, 故 $c$ 只依赖于 $t$. 将 $y = rm(e)^(A x) c(t)$ 代入 $partial_t y = B y$, 得
  $ rm(e)^(A x) c'(t) = B rm(e)^(A x) c(t) = rm(e)^(A x) B c(t), $
  其中最后一步用了 $A B = B A$. 因此 $c'(t) = B c(t)$, 从而 $c(t) = rm(e)^(B t) c_0$, 即
  $ y = rm(e)^(A x) rm(e)^(B t) c_0 = rm(e)^(A x + B t) c_0. $
]

#lemma[Riemann--Lebesgue 引理][
  设 $f in L^1(a, b)$, 则
  $ lim_(k -> +infinity) integral_a^b f(x) rm(e)^(rm(i) k x) rm(d) x = 0. $
]

#proof[
  先证阶梯函数情形. 设
  $ s(x) = sum_(j=1)^m c_j chi_([x_(j-1), x_j))(x), quad a = x_0 < x_1 < dots.c < x_m = b, $
  其中 $chi_I$ 表示区间 $I$ 的示性函数. 则
  $
    integral_a^b s(x) rm(e)^(rm(i) k x) rm(d) x = sum_(j=1)^m c_j integral_(x_(j-1))^(x_j) rm(e)^(rm(i) k x) rm(d) x = sum_(j=1)^m c_j (rm(e)^(rm(i) k x_j) - rm(e)^(rm(i) k x_(j-1)))/(rm(i) k).
  $
  因而
  $
    abs(integral_a^b s(x) rm(e)^(rm(i) k x) rm(d) x) <= 2/abs(k) sum_(j=1)^m abs(c_j) -> 0 quad (k -> +infinity).
  $

  现设 $f in L^1(a, b)$, 并任取 $epsilon > 0$. 由阶梯函数在 $L^1(a, b)$ 中的稠密性, 存在阶梯函数 $s$ 使得
  $ norm(f - s)_(L^1(a, b)) < epsilon / 2. $
  于是对任意 $k != 0$,
  $
    abs(integral_a^b f(x) rm(e)^(rm(i) k x) rm(d) x)
    & <= abs(integral_a^b (f(x) - s(x)) rm(e)^(rm(i) k x) rm(d) x) + abs(integral_a^b s(x) rm(e)^(rm(i) k x) rm(d) x) \
    & <= norm(f - s)_(L^1(a, b)) + abs(integral_a^b s(x) rm(e)^(rm(i) k x) rm(d) x) \
    & < epsilon / 2 + abs(integral_a^b s(x) rm(e)^(rm(i) k x) rm(d) x).
  $
  对上述固定的 $s$, 由阶梯函数情形, 存在 $K > 0$, 使得当 $k >= K$ 时
  $ abs(integral_a^b s(x) rm(e)^(rm(i) k x) rm(d) x) < epsilon / 2. $
  故当 $k >= K$ 时,
  $ abs(integral_a^b f(x) rm(e)^(rm(i) k x) rm(d) x) < epsilon. $
  由于 $epsilon > 0$ 任意, 结论成立.
]
