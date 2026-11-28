#import "/styles/lib.typ": *

= 预备知识

虽然 RH方法的前置知识仅限于线性代数和复分析, 但鉴于读者水平参差不齐, 本章节将介绍若干常用概念.

== Plemelj 公式

#theorem[Abel 定理][
  设 $A in CC$, 对矩阵微分方程 $Y_x = A Y$, 可得标量微分方程
  $ (det Y)_x = tr(A) det Y $
  从而有
  $ det Y(x) = det Y(x_0) dot rm(e)^(integral_(x_0)^x tr(A(t)) rm(d) t) $
] <ch1-thm-Abel>

#proof[
  由行列式的求导公式有,
  $ (det Y)_x = tr(adj(Y) Y_x), $
  其中 $adj(Y)$ 表示 $Y$ 的伴随矩阵. 代入 $Y_x = A Y$, 并利用迹的循环不变性, 得
  $ (det Y)_x = tr(adj(Y) A Y) = tr(Y adj(Y) A). $
  根据伴随矩阵恒等式 $Y adj(Y) = (det Y) I$ 可得
  $ (det Y)_x = tr((det Y) A) = tr(A) det Y ==> det Y(x) = c_0 rm(e)^(integral_(x_0)^x tr(A(t)) rm(d) t), $
  再令 $x = x_0$, 有 $c_0 = det Y(x_0)$, 即证.
]

#theorem[Morera 定理][
  如果 $f(z)$ 在单连通区域 $D$ 内连续, 且对于 $D$ 内任意闭曲线 $Sigma$, 有 $integral_Sigma f(z) rm(d) z = 0$, 则有 $f(z)$ 在 $D$ 内解析
] <ch1-thm-Morera>

#definition[Schwartz 空间][
  欧几里得空间 $RR^n$ 上的 Schwartz 空间 $cal(S)(RR^n)$ 定义为
  $
    cal(S)(RR^n) = { f in C^infinity(RR^n) : norm(f)_(alpha, beta) = Sigma_(x in RR^n) abs(x^alpha partial_beta f(x)) < infinity, alpha, beta in ZZ }
  $
  其中 $alpha, beta$ 为多重指标, $partial_beta = partial_(x_1)^(beta_1) dots.c partial_(x_n)^(beta_n)$. $f$ 称为速降函数或 Schwartz 函数.
]

简单来说，速降函数是指当 $x -> pm infinity$ 时趋近于零的速度比所有的多项式的倒数都快，并且任意阶的导数都有这种性质的函数。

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
  $ integral_Sigma f(z) rm(d) z = 0 $
  如果 $Sigma$ 同时包含于 $D_1, D_2$ 内, 把 $Gamma$ 在 $Sigma$ 内的曲线记为 $C_gamma$, 则
  $ integral_(C_1 + C_gamma) f(z) rm(d) z = 0, quad integral_(C_1 + C_gamma)^- f(z) rm(d) z = 0 $
  故
  $
    integral_Sigma f(z) rm(d) z = integral_(C_1 + C_2) f(z) rm(d) z = integral_(C_1 + C_gamma) f(z) rm(d) z = integral_(C_1 + C_gamma^-) f(z) rm(d) z = 0.
  $
]

#lemma[
  设 $f(xi)$ 在 $z in Sigma$ 满足 $mu$ 次 Hölder 条件, 且 $z' -> z$ 时, $h slash d$ 有界, 其中
  $ h = abs(z' - z), quad d = min_(xi in Sigma) abs(xi - z'), $
  则
  $
    lim_(z' -> z) 1/(2 pi rm(i)) integral_Sigma (f(xi) - f(z))/(xi - z') rm(d) xi = 1/(2 pi rm(i)) integral_Sigma (f(xi) - f(z))/(xi - z) rm(d) xi
  $
]

#proof[
  $
    & 1/(2 pi rm(i)) integral_Sigma (f(xi) - f(z))/(xi - z') med rm(d) xi - 1/(2 pi rm(i)) integral_Sigma (f(xi) - f(z))/(xi - z) med rm(d) xi \
    = & 1/(2 pi rm(i)) integral_Sigma ((xi - z)(f(xi) - f(z)) - (xi - z')(f(xi) - f(z)))/((xi - z')(xi - z)) med rm(d) xi = 1/(2 pi rm(i)) integral_Sigma (z' - z)/(xi - z) dot (f(xi) - f(z))/(xi - z) med rm(d) xi \
    = & 1/(2 pi rm(i)) integral_Sigma h/d M (xi - z)^mu/(xi - z) med rm(d) xi = Delta_1 + Delta_2
  $
  其中
  $
    abs(Delta_1) & <= (h M)/(2 pi d) integral_(C_delta) (xi - z)^mu/(xi - z) med rm(d) abs(xi) <= (h M)/(2 pi d) integral_0^delta t^(mu - 1) med rm(d) t = (h M)/(2 pi d delta) delta^mu (C_delta = { abs(xi - z) <= delta }) \
    abs(Delta_2) & = abs(1/(2 pi) integral_(Sigma without C_delta) ((f(xi) - f(z))(z - z'))/(xi - z) med rm(d) xi)
  $
  由于 $Sigma without C_delta$ 不包含 $z$, 故 $Delta_2$ 为关于 $z'$ 的连续函数, 则
  $
    abs(Delta_2) = abs(1/(2 pi rm(i)) integral_(Sigma without C_delta) (f(xi) - f(z))/(xi - z') med rm(d) xi - 1/(2 pi) integral_(Sigma without C_delta) (f(xi) - f(z))/(xi - z) med rm(d) xi) < abs(Delta_1)
  $
  取 $delta -> 0$, 可令 $abs(Delta_1) < epsilon / 2$, 故 $abs(Delta_1) + abs(Delta_2) < epsilon$
]

#theorem[Plemelj 定理][
  设 $z in Sigma$ 为正则点, 且不为边界点, $f(xi)$ 在 $z$ 点满足 $mu$ 次 Hölder 条件, 且 $z' -> z$ 时, $h slash d$ 有界, 其中 $h = abs(z' - z), quad d = min_(xi in Sigma) abs(xi - z')$, 则
  $ F_+ = lim_(z' -> z) F(z') = F(z) + 1/2 f(z), quad z' in Sigma_+, $ <ch1-eq-Plemelj-1>
  $ F_- = lim_(z' -> z) F(z') = F(z) - 1/2 f(z), quad z' in Sigma_-, $ <ch1-eq-Plemelj-2>
]

#proof[
  首先证明闭区线情形: $forall z' in Sigma_+$
  $
    F_+ & = lim_(z' -> z) F(z') = lim_(z' - z) integral_Sigma 1/(2 pi rm(i)) f(xi)/(xi - z') med rm(d) xi \
    & = lim_(z' - z) integral_Sigma 1/(2 pi rm(i)) (f(xi) - f(z))/(xi - z') med rm(d) xi + f(xi)/(2 pi rm(i)) integral_Sigma 1/(xi - z') med rm(d) xi \
    & = lim_(z' - z) 1/(2 pi rm(i)) integral_(Sigma_+) (f(xi) - f(z))/(xi - z') rm(d) xi + f(z) \
    & = lim_(z' - z) 1/(2 pi rm(i)) integral_(Sigma_+) f(xi)/(xi - z') rm(d) xi - f(z)/(2 pi rm(i)) integral_(Sigma_+) 1/(xi - z') rm(d) xi + f(z) \
    & = F(z) + 1/2 f(z)
  $
  $F_-(z')$ 同理, 下证 $Sigma$ 为开曲线情形, 则可补充 $Sigma'$, s.t. $Sigma union Sigma'$ 为闭曲线, 且定义 $forall xi in Sigma', f(xi) = 0$, 则
  $
    F(z) = 1/(2 pi rm(i)) integral_Sigma f(z)/(xi - z) rm(d) xi = 1/(2 pi rm(i)) integral_(Sigma union Sigma') f(z)/(xi - z) rm(d) xi.
  $
  则由开曲线情形可得
  $
    F_+(z) & = lim_(z' -> z \ z' in +Sigma) integral_(Sigma union Sigma') f(xi)/(xi - z) rm(d) xi = integral_(Sigma union Sigma') (f(xi) - f(z))/(xi - z) rm(d) xi + f(z)/(2 pi rm(i)) integral_(Sigma union Sigma') 1/(xi - z') rm(d) xi \
    & = 1/(2 pi rm(i)) integral_Sigma (f(xi) - f(z))/(xi - z) rm(d) xi - f(z)/(2 pi rm(i)) integral_(Sigma') 1/(xi - z) rm(d) xi + f(z) = F(z) + 1/2 f(z)
  $
  $F_-(z')$ 同理
]

#remark[
  如果 $z in Sigma$ 为一个角点, 在其两切线的夹角为 $alpha$, 则可
  $
    F_+(z) & = lim_(z' -> z \ z' in D) 1/(2 pi rm(i)) integral_Sigma f(xi)/(xi - z) rm(d) xi = 1/(2 pi rm(i)) integral_Sigma (f(xi) - f(z))/(xi - z) rm(d) xi + alpha/(2 pi) f(z) + (1 - alpha/(2 pi)) f(z) \
    & = F(z) - alpha/(2 pi) f(z)
  $ <ch1-eq-arc-Plemelj-1>
  $
    F_-(z) & = 1/(2 pi rm(i)) integral_Sigma (f(xi) - f(z))/(xi - z) rm(d) xi = 1/(2 pi rm(i)) integral_Sigma (f(xi) - f(z))/(xi - z) rm(d) xi + alpha/(2 pi) f(z) - alpha/(2 pi) f(z) \
    & = F(z) - alpha/(2 pi) f(z)
  $ <ch1-eq-arc-Plemelj-2>
]

#definition[Plemelj 公式][
  由 @ch1-eq-Plemelj-1,@ch1-eq-Plemelj-2, @ch1-eq-arc-Plemelj-1, @ch1-eq-arc-Plemelj-2 可以看出, 无论 $z$ 是正则点还是角点, 都有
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
  $ M(z) in C, quad (CC without Sigma) $ <ch1-eq-RH-analytical-condition>
  $ M_+(z) = M_-(z) v(z), quad z in Sigma $ <ch1-eq-RH-Matrix-jump-condition>
  $ M(z) -> I, quad z -> infinity $ <ch1-eq-RH-Matrix-asymptotic-condition>
  其中 $M_±$ 表示在正负区域内 $z' -> z$ 时的极限, $Sigma$ 称为跳跃曲线, $v(z)$ 称为跳跃矩阵.
]

根据 Beadls-Coifman 定理, 如上 RH 问题的解可通过如下方式构造: 不妨设跳跃矩阵 $v(z)$ 具有如下分解
$ v = (b_-)^(-1) b_+ $
由此, 可构造
$ w_+ = b_+ - I, quad w_- = I - b_- $
进一步可定义 Cauchy 投影算子
$
  (C_± f)(z) = lim_(z' -> z in Sigma \ z' in pm Sigma) 1/(2 pi rm(i)) integral_Sigma f(xi)/(xi - z') rm(d) xi
$ <ch1-eq-Cauchy-projection>
则可以证明如果 $f(z) in L^2(Sigma)$, 则 $C_± : L^2 -> L^2$ 的有界算子, 且 $C_+ - C_- = 1$, 再定义算子
$ C_w f = C_+(f w_-) - C_-(f w_+) $ <ch1-eq-Cauchy-projection-operator>
则 $C_w: L^2 inter L^infinity -> L^2$ 的有界算子.

#theorem[Beals--Coifman 定理][
  设 $det v = 1$, 算子 $I - C_w$ 在 $L^2(Sigma)$ 上可逆, $mu in I + L^2(Sigma)$ 为下列方程
  $ (I - C_w) mu = I $ <ch1-eq-RH-singular-integral>
  的解, 且
  $ (I - C_w)(mu - I) = C_w I + C_+ w_- + C_- w_+ in L^2(Sigma) $
  则
  $ M(z) = I + 1/(2 pi rm(i)) integral_Sigma (mu(xi) w(xi))/(xi - z) rm(d) xi $ <ch1-eq-RH-singular-integral-matrix>
  为上述 RH 问题的唯一解, RH 问题 $M(z)$ 的可解等价于奇异积分方程 @ch1-eq-RH-singular-integral.
]

#proof[
  只需证明 @ch1-eq-RH-singular-integral-matrix 满足 @ch1-eq-RH-singular-integral
  $
    M_+ & = I + lim_(z' -> z in Sigma) 1/(2 pi rm(i)) integral_Sigma (mu(xi) w(xi))/(xi - z) rm(d) xi limits(=)^(#ref(<ch1-eq-Cauchy-projection>, supplement: none)) I + C_+(mu w) \
    & = I + C_+(mu w_-) + C_+(mu w_+) = I + C_+(mu w_-) + C_-(mu w_+) + C_+(mu w_+) + C_-(mu w_+) \
    & limits(=)^(#ref(<ch1-eq-Cauchy-projection-operator>, supplement: none)) I + C_w(mu) + mu w_+ limits(=)^(#ref(<ch1-eq-RH-singular-integral>, supplement: none)) mu + mu w_+ = mu (I + w_+) = mu b_+
  $
  同理有
  $ M_-(z) = mu b_- $
  故有
  $ M_+(z) = mu b_+ = mu b_- (b_-)^(-1) b_+ = M_-(z) v(z) $
  下证唯一性, 先证 $M$ 可逆, 对 @ch1-eq-RH-Matrix-jump-condition 取行列式, 并注意到 $det v(z) = 1$, 则 $det M_+(z) = det M_-(z)$. 故由 Painleve 开拓定理得 $det M(z)$ 在 $CC$ 上解析. 由 @ch1-eq-RH-Matrix-asymptotic-condition 得
  $ det M(z) -> 1, z -> infinity $
  故由 Liouville 定理可知 $det M(z) = c$, 再由渐进条件得 $c = 1$, 故 $M(z)$ 可逆.

  设 $tilde(M)$ 为上述 RH 问题的另一个解, 则 $tilde(M)$ 可逆, 且在 $CC without Sigma$ 上解析, 且在 $Sigma$ 上满足
  $ (M tilde(M)^(-1)) = M_+ tilde(M)_+^(-1) = M_- v (tilde(M)_- v)^(-1) = M_- (tilde(M)_-)^(-1) = (M tilde(M)^(-1))_- $
  由 Painleve 开拓定理, $M tilde(M)^(-1)$ 在 $CC$ 上解析. 另外由 $M, tilde(M) -> I$, 故 $M tilde(M)^(-1)$ 有界, 故为常矩阵. 由渐进性得
  $ M tilde(M)^(-1) = I ==> M = tilde(M) $
]

#remark[
  由 RH 问题解的唯一性, 解与跳跃矩阵 $v(z)$ 的分解无关, 因此可以考虑 $v(z)$ 的平凡解
  $ b_- = I, quad b_+ = v, $
  故可构造 $w_- = 0, quad w_+ = v - I, quad w = v - I$, 则
  $ C_w f = C_+(f w_-) + C_-(f w_+) = C_+(f(v - I)), quad mu = (I - C_w)^(-1) I $
  则 RH 问题的解可表示为
  $ M(z) = I + 1/(2 pi rm(i)) integral_(+Sigma) (mu(xi) (v(xi) - I))/(xi - z) rm(d) xi $ <ch1-eq-RH-solution>
]

RH 方法的关键思想就是改变积分路径, 通过跳跃矩阵的分解情况, 确定对积分路径进行一系列形变, 再取极限去除跳跃矩阵为单位阵的情形, 将其化解为可解的 RH 问题, 所以一个自然的问题就是:「为什么可以扔掉跳跃矩阵为单位阵的路径? 或者说为什么跳跃矩阵对对 RH 问题的解不产生贡献.」

这很容易通过表达式 @ch1-eq-RH-solution 看出, 我们将积分路径分解为 $Sigma = Sigma_1 + Sigma_2$ 且
$
  v = cases(
    v_1 != I quad Sigma_1,
    v_1 = I quad Sigma_2,
  )
$
则在 $Sigma_1$ 上, $v - I = v_1 - I != 0$, 在 $Sigma_2$ 上, $v - I = v_1 - I = 0$, 故
$
  M(z) & = I + 1/(2 pi rm(i)) integral_Sigma (mu(xi) (v(xi) - I))/(xi - z) rm(d) xi \
  & = I + 1/(2 pi rm(i)) integral_(Sigma_1) (mu(xi) (v_1(xi) - I))/(xi - z) rm(d) xi + 1/(2 pi rm(i)) integral_(Sigma_2) (mu(xi) (v_2(xi) - I))/(xi - z) rm(d) xi \
  & = I + 1/(2 pi rm(i)) integral_(Sigma_1) (mu(xi) (v_1(xi) - I))/(xi - z) rm(d) xi
$
易得 RH 问题 $(Sigma, v(z))$ 的解与 $(Sigma_1, v_1(z))$ 的解相同, 即跳跃矩阵为单位阵的路径 $Sigma_2$ 对 RH 问题的解无贡献, 可以舍去. 只求 $Sigma_1$ 上的 RH 问题

#lemma[
  设 $A, B$ 为 $N$ 阶复矩阵, 且 $A B = B A$, 对任意特征值 $lambda$, 矩阵 $A$ 的特征子空间 $E_lambda(A) := ker(A - lambda I)$ 在矩阵 $B$ 的作用下保持不变, 即
  $ B E_lambda(A) subset.eq E_lambda(A). $
  特别地，若 $A$ 有 $n$ 个互不相同的特征值 $lambda_1, dots.h, lambda_n$，且
  $ A r_i = lambda_i r_i, quad i = 1, dots.h, n, $
  则存在 $mu_i in CC$ 使得
  $ B r_i = mu_i r_i, quad i = 1, dots.h, n. $
  因而 $r_1, dots.h, r_n$ 构成 $A, B$ 的一组公共特征向量基, 且 $A, B$ 可同时对角化。
] <ch1-lem-commuting-matrices>

#proof[
  任取 $v in E_lambda(A)$, 则
  $ (A - lambda I) B v = B (A - lambda I) v = 0. $
  因而 $B v in E_lambda(A)$, 即 $B E_lambda(A) subset.eq E_lambda(A)$。

  设 $A$ 有 $n$ 个互异特征值, $E_(lambda_i)(A) = span {r_i}$. 由于 $B r_i in E_(lambda_i)(A)$, $exists mu_i in CC$ 使得 $B r_i = mu_i r_i$, 令 $R = (r_1, dots.h, r_n)$, 则 $R$ 可逆, 且
  $ R^(-1) A R = diag(lambda_1, dots.h, lambda_n), quad R^(-1) B R = diag(mu_1, dots.h, mu_n). $
]

#remark[
  由 $A B = B A$ 也易见 $B rm(e)^(A x) = rm(e)^(A x) B$.
]

考虑常系数齐次线性方程组
$ (rm(d) y)/(rm(d) x) = A y. $ <ch1-ch1-eq-A-linear-system>

#corollary[
  设 $A in CC^(n times n)$ 有 $n$ 个互不相同的特征值 $lambda_1, dots.h, lambda_n$, 相应的特征向量为 $r_1, dots.h, r_n$. 则
  $
    Phi(x) = (rm(e)^(lambda_1 x) r_1, rm(e)^(lambda_2 x) r_2, dots.h, rm(e)^(lambda_n x) r_n) = R diag(rm(e)^(lambda_1 x), dots.h, rm(e)^(lambda_n x))
  $
  为方程 @ch1-ch1-eq-A-linear-system 的基解矩阵, 其中 $R = (r_1, dots.h, r_n)$.
]

现考虑常系数偏微分方程组
$ (partial y)/(partial x) = A y, quad (partial y)/(partial t) = B y. $ <ch1-ch1-eq-AB-linear-system>

#corollary[
  设 $A, B$ 为 $n$ 阶矩阵, 满足 $A B = B A$, 且 $A$ 有 $n$ 个互不相同的特征值。记
  $ A r_i = lambda_i r_i, quad B r_i = mu_i r_i. $
  则上述方程组的规范化基解矩阵为
  $
    F(x, t) = rm(e)^(A x) rm(e)^(B t) = rm(e)^(A x + B t) = R diag(rm(e)^(lambda_1 x + mu_1 t), dots.h, rm(e)^(lambda_n x + mu_n t)) R^(-1).
  $
  因而方程组的一般解为 $y(x, t) = rm(e)^(A x + B t) c_0$, 其中 $c_0 in CC^n$ 为常向量. 同理有
  $ Phi(x, t) = F(x, t) R = (e^(lambda_1 x r_1), dots.h, e^(lambda_n x r_n)) $
  也是该方程组的基解矩阵。
]

#proof[
  由 @ch1-ch1-eq-AB-linear-system, 不妨设 $y(x, t) = rm(e)^(A x) c(t)$, 将其代入 @ch1-ch1-eq-AB-linear-system 右式可得
  $ rm(e)^(A x) c'(t) = B rm(e)^(A x) c(t) = rm(e)^(A x) B c(t) ==> c'(t) = B c(t) ==> c(t) = rm(e)^(B t) c_0, $
  则 $y = rm(e)^(A x) rm(e)^(B t) c_0 = rm(e)^(A x + B t) c_0$.
]

#lemma[Riemann-Lebesgue 引理][
  设 $f(x)$ 在区间 $[a, b]$ 上可积, 则
  $ lim_(k -> infinity) integral_a^b f(x) rm(e)^(rm(i) k x) rm(d) x = 0 $
]

#proof[
  先证阶梯函数情形. 设
  $ s(x) = sum_(j=1)^m c_j med chi_([x_(j-1), x_j))(x), quad a = x_0 < x_1 < dots.c < x_m = b. $
  则
  $
    integral_a^b s(x) rm(e)^(rm(i) k x) rm(d) x = sum_(j=1)^m c_j integral_(x_(j-1))^(x_j) rm(e)^(rm(i) k x) rm(d) x = sum_(j=1)^m c_j (rm(e)^(rm(i) k x_j) - rm(e)^(rm(i) k x_(j-1)))/(rm(i) k).
  $
  因而
  $
    abs(integral_a^b s(x) rm(e)^(rm(i) k x) rm(d) x) <= 2/abs(k) sum_(j=1)^m abs(c_j) xarrow(position: #bottom, k -> infinity) 0.
  $

  现设 $f in L^1([a, b])$. 由阶梯函数在 $L^1$ 中的稠密性, 对任意 $epsilon > 0$, 存在阶梯函数 $s$ 使得
  $ norm(f - s)_(L^1(a, b)) < epsilon. $
  于是
  $
    abs(integral_a^b f(x) rm(e)^(rm(i) k x) rm(d) x)
    & <= abs(integral_a^b (f(x) - s(x)) rm(e)^(rm(i) k x) rm(d) x) + abs(integral_a^b s(x) rm(e)^(rm(i) k x) rm(d) x) \
    & <= integral_a^b abs(f(x) - s(x)) rm(d) x + abs(integral_a^b s(x) rm(e)^(rm(i) k x) rm(d) x) < epsilon + abs(integral_a^b s(x) rm(e)^(rm(i) k x) rm(d) x).
  $
  由前一步, 对该固定 $s$, 存在 $K > 0$, 使得当 $abs(k) >= K$ 时
  $ abs(integral_a^b s(x) rm(e)^(rm(i) k x) rm(d) x) < epsilon. $
  故当 $abs(k) >= K$ 时,
  $ abs(integral_a^b f(x) rm(e)^(rm(i) k x) rm(d) x) < 2 epsilon. $
  由于 $epsilon$ 任意, 结论成立.
]
