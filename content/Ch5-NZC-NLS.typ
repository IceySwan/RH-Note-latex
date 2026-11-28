#import "/styles/lib.typ": *
#import "/figure/ch5-discrete-spectrum.typ": ch5-discrete-spectrum

= RH 方法求解非零边界 NLS 方程

本章节对应范恩贵第六章, 非零背景的求解和第 #ref(<ch2-ZC-NLS>, supplement: none) 章有很多部分极为相似, 读者可反复对比阅读.

相比于零边界问题, 非零边界在求解渐进谱问题时除了谱参数 $k$, 对角化谱参数矩阵还会出现特征值 $lambda$, 通常其为 $k$ 的多值函数, 为了避免在 Riemann 面上讨论反散射的复杂性, Zakharov 和 Shabat 注意到可通过一致化变换 $z = k + lambda$, 其中 $k = k(z)$, $lambda = lambda(z)$ 为 $z$ 的单值函数, 从而在 $z$ 平面上讨论反散射或 RH 问题, 本部分和范恩贵第六章行文思路类似, 但修改符号使其更加易读.

在正式开始之前, 我们简单梳理一下求解非零边界 NLS 方程的大致思路: 如何处理复杂的渐近边界条件, 以及如何消除谱参数的多值性.

#block(
  fill: accent-tint,
  stroke: (left: 3pt + secondary-color),
  inset: 1em,
  radius: 4pt,
  width: 100%,
)[
  #text(font: heading-font, weight: "bold", fill: primary-color)[大致思路]

  考虑非零边界的 NLS 方程,
  $
    rm(i) q_t + q_(x x) + 2 q abs(q)^2 & = 0, \
        lim_(x -> pm infinity) q(x, t) & = q_± rm(e)^(2 rm(i) q_0^2 t)
  $
  其中 $abs(q_±) = q_0 > 0$. 它的 Lax 对为
  $
    Phi_x = U Phi, quad U = rm(i) k sigma_3 + Q, \
    Phi_t = V Phi, quad V = -2 rm(i) k^2 sigma_3 + rm(i) sigma_3 (Q_x - Q^2) - 2 k Q,
  $
  其中 $Q = mat(0, q; -q^*, 0)$.
  我们分三步将该问题转化为标准的 RH 问题:

  Step1: 为消除边界条件中关于时间 $t$ 的依赖, 做规范变换 $q = hat(q) rm(e)^(2 rm(i) q_0^2 t), Phi = rm(e)^(rm(i) q_0^2 t sigma_3) hat(Phi)$, 则原方程化为
  $
    rm(i) hat(q)_t + hat(q)_(x x) + 2 hat(q) (abs(hat(q))^2 - q_0^2) & = 0, \
                                 lim_(x -> pm infinity) hat(q)(x, t) & = q_±,
  $
  记 $hat(Q)=mat(0, hat(q); -hat(q)^*, 0)$. 此时边界条件与 $t$ 无关, 对应的 Lax 对为
  $
    hat(Phi)_x & = X hat(Phi), quad X = rm(i)k sigma_3 + hat(Q), \
    hat(Phi)_t & = T hat(Phi), quad T = -2k X+rm(i)sigma_3(hat(Q)_x-hat(Q)^2-q_0^2 I).
  $

  Step2: 此时虽消去 $t$, 但空间部分仍存在 $x$. 故我们取 $x -> pm infinity$ 的渐近状态, 此时位势矩阵变为常数矩阵, 得到渐进谱问题
  $
    Phi_x & = X_± Phi, quad X_± = rm(i) k sigma_3 + Q_±, \
    Phi_t & = T_± Phi, quad T_± = -2 k X_±, quad Q_± = mat(0, q_±; -q_±^*, 0).
  $
  为表示方便, 我们仍然记 $hat(q) = q, hat(Phi) = Phi$, 但需要注意变换前后 $q, Phi$ 的含义不同. 求解渐进矩阵 $X_±$ 的特征值, 会得到 $pm rm(i) lambda$, 其中 $lambda = sqrt(k^2 + q_0^2)$.

  Step3: // 引入一致化变换 z = k + lambda (逆变换为 Joukowsky 变换), 在 Riemann 面上消去多值问题, 然后即可进入零边界问题的 RH 求解流程.
  $lambda$ 是关于 $k$ 的多值函数, 直接在 $k$-复平面上讨论解析性极为困难. 因此引入 Riemann 面使其单值化, 利用一致化变换 $z = k + lambda$ 将 Riemann 面映射到标准的复 $z$-平面上 (其逆变换即为 Joukowsky 变换).

  至此, 即可完全套用零边界问题的 RH 求解流程.
]

== 非零边界的 NLS 方程

考虑非零边界的 NLS 方程,
$ rm(i) q_t + q_(x x) + 2 q abs(q)^2 = 0, $ <ch5-eq-nls-orig>
$ lim_(x -> pm infinity) q(x, t) = q_± rm(e)^(2 rm(i) q_0^2 t) $
其中 $q_±$ 与 $t$ 无关且 $abs(q_±) = q_0 > 0$. @ch5-eq-nls-orig 的 Lax 对为,
$
  Phi_x = U Phi, quad U = rm(i) k sigma_3 + Q, \
  Phi_t = V Phi, quad V = -2 rm(i) k^2 sigma_3 + rm(i) sigma_3 (Q_x - Q^2) - 2 k Q,
$ <ch5-eq-lax-orig>
其中 $Q = mat(0, q; -q^*, 0)$.

接下来我们考虑如何将边界条件转化为与 $t$ 无关的形式, 同时为了使得渐进谱问题的时空矩阵出现线性关系, 还需对 Lax 对也做适当调整.

#proposition[
  做变换
  $ q -> hat(q) rm(e)^(2 rm(i) q_0^2 t), quad Phi -> rm(e)^(rm(i) q_0^2 t sigma_3) hat(Phi), $
  则 NLS 方程 @ch5-eq-nls-orig 和边界条件化为
  $ rm(i) hat(q)_t + hat(q)_(x x) + 2 hat(q) (abs(hat(q))^2 - q_0^2) = 0, $ <ch5-eq-nls-gauge>
  $ lim_(x -> pm infinity) hat(q)(x, t) = q_±, $ <ch5-eq-bc-gauge>
  对应的 Lax 对为
  $ hat(Phi)_x = X hat(Phi), quad hat(Phi)_t = T hat(Phi), $ <ch5-eq-lax-gauge>
  其中
  $ X=rm(i)k sigma_3+hat(Q), quad T=-2k X+rm(i)sigma_3(hat(Q)_x-hat(Q)^2-q_0^2 I). $
]

#remark[
  注意到 $X$ 与 $U$ 在相应场变量下同形, $T$ 在共轭后多出 $-rm(i)q_0^2 sigma_3$, 因此变换前后 Lax 对的空间部分不变, 时间部分仅相差一个常数项, 这提醒我们在求解非零边界问题时可以直接使用变换前的空间部分, 而时间部分则需要进行适当调整.
]

#proof[
  不妨设变换 $q -> u rm(e)^(2 rm(i) alpha t), Phi -> rm(e)^(rm(i) beta t sigma_3) hat(Phi)$, 其中 $alpha, beta in RR$. 则原 NLS 方程 @ch5-eq-nls-orig 化为
  $
    & rm(i)u_t rm(e)^(2 rm(i) alpha t) - 2 alpha u rm(e)^(2 rm(i) alpha t) + u_(x x) rm(e)^(2 rm(i) alpha t) + 2 u rm(e)^(2 rm(i) alpha t) abs(u rm(e)^(2 rm(i) alpha t))^2 = 0, \
    & ==> rm(i) u_t + u_(x x) + 2 u (abs(u)^2 - alpha) = 0.
  $ <ch5-eq-nls-alpha>
  Lax 对 @ch5-eq-lax-orig 变为
  $
    Phi_x & = rm(e)^(rm(i) beta t sigma_3) hat(Phi)_x = (rm(i) k sigma_3 + Q) rm(e)^(rm(i) beta t sigma_3) hat(Phi) \
    ==> hat(Phi)_x & = rm(e)^(-rm(i) beta t sigma_3) (rm(i) k sigma_3 + Q) rm(e)^(rm(i) beta t sigma_3) hat(Phi) \
    // = rm(e)^{-i beta t sigma_3} (i k sigma_3 + rm(e)^{i alpha t sigma_3} \hat{Q} rm(e)^{-i alpha t sigma_3}) rm(e)^{i beta t sigma_3} \hat{\Phi}
    & = rm(e)^(rm(i)(alpha - beta) t sigma_3) mat(rm(i) k, u; -u^*, -rm(i) k) rm(e)^(rm(i)(beta - alpha) t sigma_3) hat(Phi) = rm(e)^(rm(i)(alpha - beta) t hat(sigma)_3) mat(rm(i) k, u; -u^*, -rm(i) k) hat(Phi)
    // = rm(e)^{i (alpha - beta) t sigma_3} (i k sigma_3 + \hat{Q}) rm(e)^{i (beta - alpha) t sigma_3} \hat{\Phi} = rm(e)^{i (alpha - beta) t \hat{\sigma}_3} (i k sigma_3 + \hat{Q}) \hat{\Phi},
  $
  其中 $rm(e)^(rm(i)(alpha - beta) t hat(sigma)_3) X = rm(e)^(rm(i)(alpha - beta) t sigma_3) X rm(e)^(-rm(i)(alpha - beta) t sigma_3)$
  同理有
  $
    hat(Phi)_t = rm(e)^(rm(i)(alpha - beta) t hat(sigma)_3) mat(
      -2 rm(i) k^2 + rm(i)(abs(u)^2 - beta), rm(i) u_x - 2 k u;
      rm(i) u_x^* + 2 k u^*, 2 rm(i) k^2 - rm(i)(abs(u)^2 - beta);
    ) hat(Phi).
  $
  取 $alpha = beta$, 则上述 Lax 对简化为
  $
    hat(Phi)_x & = mat(rm(i) k, u; -u^*, -rm(i) k) hat(Phi) = X hat(Phi) \
    hat(Phi)_t & = mat(
                   -2 rm(i) k^2 + rm(i)(abs(u)^2 - beta), rm(i) u_x - 2 k u;
                   rm(i) u_x^* + 2 k u^*, 2 rm(i) k^2 - rm(i)(abs(u)^2 - beta);
                 ) hat(Phi) = T hat(Phi)
  $ <ch5-eq-lax-alpha>
]

对于方程 @ch5-eq-nls-alpha, 其边界条件为
$ lim_(x -> pm infinity) u(x, t) = u_±, $ <ch5-eq-bc-alpha>
其中 $u_±$ 为与 $x, t$ 无关的常数, 且 $abs(u_±) = u_0 > 0$, 因此 $u_± = u_0 rm(e)^(rm(i) theta_±)$, 即两端渐近状态仅差一个相位. 基于此, 渐近 Lax 对为
$
  tilde(Phi)_x & = mat(rm(i) k, u_±; -u_±^*, -rm(i) k) tilde(Phi) = X tilde(Phi) \
  tilde(Phi)_t & = mat(
                   -2 rm(i) k^2 + rm(i)(abs(u_0)^2 - beta), -2 k u_±;
                   2 k u_±^*, 2 rm(i) k^2 - rm(i)(abs(u_0)^2 - beta);
                 ) tilde(Phi) = T tilde(Phi)
$
为使得 $tilde(X), tilde(T)$ 具有线性关系, 只能取 $beta = u_0^2$, 即证.

== Riemann 面和单值化坐标

令 $x -> pm infinity$, 并利用边值条件 @ch5-eq-bc-gauge, 可得
$ lim_(x -> pm infinity) (Q_x - Q^2 - q_0^2 I) = 0 $
可得到渐进谱问题
$ Phi_x = X_± Phi, quad Phi_t = T_± Phi, $ <ch5-eq-lax-asym>
其中
$ X_± = rm(i) k sigma_3 + Q_±, quad T_± = -2 k X_±, Q_± = mat(0, q_±; -q_±^*, 0). $
对 $X_±$ 求特征值, 可得特征方程
$ det(specvar I - X_±) = (specvar - rm(i) k)(specvar + rm(i) k) + q_0^2 = 0 ==> -specvar^2 = k^2 + q_0^2 $
易见 $X_±$ 存在两个特征值 $specvar = pm rm(i) lambda$, 其中 $lambda^2 = k^2 + q_0^2$. 这里面临两个问题
+ $k in CC ==> lambda$ 为 $k$ 的多值函数,
+ 在谱曲面 $cal(S)=lr(\{(k,lambda) mid lambda^2=k^2+q_0^2\})$ 上, $lambda$ 是单值坐标函数.
在 Riemann 面上讨论反散射问题较为复杂, 为避免多值性和 Riemann 面的复杂性, 可引入一个一致化参数 $z$, 使得从参数 $k$ 的复平面转移到 $z$ 的复平面上进行讨论 RH 问题.

为此, 首先考虑方程
$ lambda^2 = k^2 + q_0^2 = (k + rm(i) q_0)(k - rm(i) q_0) $ <ch5-eq-lambda-k>
决定的 Riemann 面, 其由支割线 $[-rm(i) q_0, rm(i) q_0]$ 割开的两张 $k$-平面 $cal(S)_1, cal(S)_2$ 组成, 其中支点为 $k = pm rm(i) q_0$. 在这样的 Riemann 面上, $lambda$ 为 $k$ 的单值函数, 由两个单值解析分支组成, 函数值相差一个负号, 因此可以在 $cal(S)_1$ 上引入局部极坐标, 有
$
  k + rm(i) q_0 = r_1 rm(e)^(rm(i) theta_1), quad k - rm(i) q_0 = r_2 rm(e)^(rm(i) theta_2), quad theta_1,theta_2 in RR,
$ <ch5-eq-k-polar>

#note[
  极角按支割连续选取. 在第一张叶上选取无穷远处满足 $lambda/k -> 1$ 的分支, 第二张叶取其负值.
]

则可以写出 Riemann 面上的两个单值解析分支函数
$
  lambda(k) = cases(
    sqrt(r_1 r_2) rm(e)^(rm(i)(theta_1 + theta_2) / 2) & quad k in cal(S)_1,
    -sqrt(r_1 r_2) rm(e)^(rm(i)(theta_1 + theta_2) / 2) & quad k in cal(S)_2,
  )
$
和
$
  op("Im")(lambda(k)) = cases(
    sqrt(r_1 r_2) sin((theta_1 + theta_2) / 2) & quad k in cal(S)_1,
    -sqrt(r_1 r_2) sin((theta_1 + theta_2) / 2) & quad k in cal(S)_2,
  )
$
定义单值化变量
$ z = k + lambda, $ <ch5-eq-z-def>
则由 @ch5-eq-lambda-k 可得
$ lambda^2 = k^2 + q_0^2 = (z - k)^2 ==> q_0^2 = z^2 - 2 z k ==> k(z) = 1/2 (z - q_0^2/z). $ <ch5-eq-k-of-z>
写 $z=R rm(e)^(rm(i)phi)$, 则 $Im(k)=(R+q_0^2/R)sin(phi)/2$, $Im(lambda)=(R-q_0^2/R)sin(phi)/2$. 第一张叶对应 $R>q_0$, 第二张叶对应 $0<R<q_0$. 因此:

+ 将 $cal(S)_1$ 的 $op("Im")(k) > 0$ 和 $cal(S)_2$ 的 $op("Im")(k) < 0$ 映射到 $z$ 平面上 $op("Im")(lambda) > 0$,
+ 将 $cal(S)_1$ 的 $op("Im")(k) < 0$ 和 $cal(S)_2$ 的 $op("Im")(k) > 0$ 映射到 $z$ 平面上 $op("Im")(lambda) < 0$.
+ 将 $cal(S)_1, cal(S)_2$ 的支割线 $[-rm(i) q_0, rm(i) q_0]$ 映为 $lambda$ 的割线 $[-q_0, q_0]$.
对 $lambda(z) = 1/2 (z + q_0^2/z)$ 利用 Joukowsky 变换

#definition[Joukowsky 变换][
  设 $z$ 为复平面 $CC$ 上的复变量, Joukowsky 变换是一个定义在去掉原点的复平面 $CC without {0}$ 上的解析函数, 其标准形式定义为:
  $ w = f(z) = z + 1/z $
  在更一般的流体力学应用中, 常引入一个非零实常数 $c > 0$, 其一般形式定义为:
  $ w = f(z) = z + c^2/z $
  该变换除了在临界点 $z = pm c$ 处导数为零外, 在定义域内处处是一个共形映射.
]

/*
下面是 Joukowsky 变换的 mma 代码
Manipulate[
Module[{f, c, R, z, plotZ, plotW}, c = 1;
 f[zVar_] := zVar + c^2/zVar;
 (*计算半径, 强制圆通过 z=c*)
 R = Abs[c - (x0 + I y0)];
 z[t_] := (x0 + I y0) + R Exp[I t];

 plotZ =
  ParametricPlot[ReIm[z[t]], {t, 0, 2 Pi}, PlotStyle -> {Thick, Blue},
    PlotRange -> {{-3, 3}, {-3, 3}}, GridLines -> Automatic,
   Epilog -> {Red, PointSize[0.02], Point[{{c, 0}, {-c, 0}}], Black,
     PointSize[0.02], Point[{x0, y0}]}, PlotLabel -> "z-平面 (红点为临界点 c)"];
 plotW =
  ParametricPlot[ReIm[f[z[t]]], {t, 0, 2 Pi},
   PlotStyle -> {Thick, Red}, PlotRange -> {{-3, 3}, {-3, 3}},
   GridLines -> Automatic, PlotLabel -> "w-平面 (变换后形状)"];
 GraphicsRow[{plotZ, plotW}, ImageSize -> 700]
 ],
(*定义滑动条*)
Style["调整圆心位置以改变翼型:", Bold], {{x0, -0.1, "圆心 x 坐标 (厚度)"}, -0.5, 0,
 Appearance -> "Labeled"}, {{y0, 0.15, "圆心 y 坐标 (弯度)"}, -0.5, 0.5,
 Appearance -> "Labeled"}
]
*/

$
  lambda(z) = (z^2 + q_0^2)/(2 z) = (abs(z)^2 z + q_0^2 z^*)/(2 abs(z^2)) = ((abs(z)^2 - q_0^2) z + q_0^2 (z + z^*))/(2 abs(z)^2) = 1/(2 abs(z)^2) [(abs(z)^2 - q_0^2) z + 2 q_0^2 op("Re")(z)].
$
故
$ op("Im")(lambda(z)) = 1/(2 abs(z)^2) (abs(z)^2 - q_0^2) op("Im")(z). $
易见 Joukowsky 变换具有如下映射性质
+ 将 $op("Im")(lambda) > 0$ 映为 $D^+ = {z in CC : (abs(z)^2 - q_0^2) op("Im") z > 0}$;
+ 将 $op("Im")(lambda) < 0$ 映为 $D^- = {z in CC : (abs(z)^2 - q_0^2) op("Im") z < 0}$;
+ 将割线 $[-q_0, q_0]$ 映为圆 $C_0 = {z in CC : abs(z) = q_0}$;
对于 $k in cal(S)_1$ 有
$
  z = k + sqrt(k^2 + q_0^2) = k + k(1 + q_0^2/(2 k^2) + O(k^(-4))) = 2 k + q_0^2/(2k)+O(k^(-3)) -> infinity, quad k -> infinity,
$
对于 $k in cal(S)_2$ 有
$
  z = k - sqrt(k^2 + q_0^2) = k - k(1 + q_0^2/(2 k^2) + O(k^(-4))) = -q_0^2/(2 k) + o(k^(-1)) -> 0, quad k -> infinity,
$
因此, 对于 $k -> infinity$, $z$ 有两种渐进状态:
$ z in cal(S)_1 : k -> infinity ==> z -> infinity, quad z in cal(S)_2 : k -> infinity ==> z -> 0. $

== Jost 函数性质

=== Jost 函数

以下假定两端扰动光滑速降, 需要 $Q_x$ 的极限时也采用导数衰减条件. 连续谱 $Sigma=RR union C_0$ 定向使 $D^+$ 总在左侧. 逆问题假定零点简单, 连续谱无谱奇点, 并采用背景分支点处由 Jost 解给出的可积边界行为. 分支点 $z=pm rm(i) q_0$ 处 $det Y_±=0$, 对角化与含 $Y_±^(-1)$ 的公式仅在其余点使用.

矩阵 $X_±$ 具有两个特征值 $pm rm(i) lambda$, $T_±$ 具有两个特征值 $mp 2 rm(i) k lambda$, 且 $X_±, T_±$ 可利用同一矩阵对角化使得
$ X_± = Y_± (rm(i) lambda sigma_3) Y_±^(-1), quad T_± = Y_± (-2 rm(i) k lambda sigma_3) Y_±^(-1), $ <ch5-eq-xt-diag>
其中
$
  Y_± = mat(
    1, (rm(i) q_±)/z;
    (rm(i) q_±^*)/z, 1;
  ).
$

#proof[
  这里我们做变形 $X_± Y_± = Y_± (rm(i) lambda sigma_3)$ 来进行验证
  $
    "LSH" & = mat(rm(i) k, q_±; -q_±^*, -rm(i) k) mat(1, (rm(i) q_±)/z; (rm(i) q_±^*)/z, 1) \
          & = mat(
              rm(i) k + (rm(i) q_± q_±^*)/z, (rm(i)^2 k q_±)/z + q_±;
              (-rm(i)^2 k q_±^*)/z - q_±^*, -rm(i) k - (rm(i) q_± q_±^*)/z;
            )
  $
  (11) 位置由 Joukowsky 变换和 @ch5-eq-k-of-z 得
  $
    rm(i) k + (rm(i) q_± q_±^*)/z = rm(i) (k + q_0^2/z) = rm(i) (k + q_0^2/(k + lambda)) = rm(i) (k^2 + k lambda + q_0^2)/(k + lambda) = rm(i) (lambda^2 + k lambda)/(k + lambda) = rm(i) lambda.
  $
  (12) 位置元素由 @ch5-eq-z-def,
  $ (rm(i)^2 k q_±)/z + q_± = q_± (1 - k/z) = q_± lambda/z $
  (21), (22) 位置同理.
  $
    "RHS" = Y_± (rm(i) lambda sigma_3) = mat(
      rm(i) lambda, (q_± lambda)/z;
      (-q_±^* lambda)/z, -rm(i) lambda;
    )
  $
]

#remark[
  在处理非零边界的 RH 问题时, 如遇到矩阵等号左右不同, 立即考虑 $z, lambda, k, q_0$ 的关系, 以及 Joukowshy 变换.
]

将 @ch5-eq-xt-diag 带入 @ch5-eq-lax-asym
$
  (Y_±^(-1) Phi)_x = rm(i) lambda sigma_3 (Y_±^(-1) Phi), quad (Y_±^(-1) Phi)_t = -2 rm(i) k lambda sigma_3 (Y_±^(-1) Phi).
$ <ch5-eq-lax-diag>
可得渐进谱问题 @ch5-eq-lax-asym 的解
$ Phi = Y_± E, quad theta(z) = lambda(z) x - 2 k(z) lambda(z) t. $
为表示方便, 我们记 $E = rm(e)^(rm(i) theta(z) sigma_3)$, $hat(E) = rm(e)^(rm(i) theta(z) hat(sigma)_3)$, 因此 Lax 对 @ch5-eq-lax-gauge 的 Jost 函数 $Phi_±$ 可定义为满足如下边界条件的解
$ Phi_± ~ Y_± E, quad x -> pm infinity. $
于是对规范 Lax 对 @ch5-eq-lax-gauge 做变换
$ J_±(x,t,z) = Phi_±(x,t,z) E(x,t,z)^(-1), $ <ch5-eq-mu-def>
则
$ J_± ~ Y_±, quad x -> pm infinity, $ <ch5-eq-mu-asymp>
并得到等价 Lax 对
$ (Y_±^(-1) J_±)_x + rm(i) lambda [Y_±^(-1) J_±, sigma_3] = Y_±^(-1) Delta Q_± J_±, $ <ch5-eq-mu-lax-x>
$ (Y_±^(-1) J_±)_t - 2 rm(i) k lambda [Y_±^(-1) J_±, sigma_3] = Y_±^(-1) Delta T_± J_±, $ <ch5-eq-mu-lax-t>
其中 $Delta Q_± = Q - Q_±$, $Delta T_± = T - T_±$.

#proof[
  首先注意到 $X = X_± + Delta Q_±$, 将 @ch5-eq-mu-def 带入 @ch5-eq-lax-gauge 可得
  $
                                                      (J_± E)_x & = X (J_± E) \
                      J_(±, x) E + J_± E (rm(i) lambda sigma_3) & = (X_± + Delta Q_±) J_± E \
                      ==> J_(±, x) + J_± (rm(i) lambda sigma_3) & = (Y_± (rm(i) lambda sigma_3) Y_±^(-1) + Delta Q_±) J_± \
    ==> (Y_±^(-1) J_±)_x + rm(i) lambda [Y_±^(-1) J_±, sigma_3] & = Y_±^(-1) Delta Q_± J_±.
  $
]

上面两个式子可写为全微分形式
$
  rm(d)(hat(E)^(-1) Y_±^(-1) J_±) = hat(E)^(-1) [Y_±^(-1) (Delta Q_± rm(d) x + Delta T_± rm(d) t) J_±].
$ <ch5-eq-mu-diff>
对全微分形式 @ch5-eq-mu-diff 沿特殊路径 $(-infinity, t) -> (x, t)$ 和 $(infinity, t) -> (x, t)$ 分别积分, 可得 Jost 函数的 Volterra 积分方程
$
  J_-(x, t, z) = Y_- + integral_(-infinity)^x Y_- rm(e)^(rm(i) lambda (x - y) hat(sigma)_3) Y_-^(-1) Delta Q_-(y, t) J_-(y, t, z) rm(d) y,
$ <ch5-eq-volterra-minus>
$
  J_+(x, t, z) = Y_+ - integral_x^infinity Y_+ rm(e)^(rm(i) lambda (x - y) hat(sigma)_3) Y_+^(-1) Delta Q_+(y, t) J_+(y, t, z) rm(d) y.
$ <ch5-eq-volterra-plus>

#proof[Volterra 积分的推导][
  在实连续谱的正则点沿水平路径积分. 记 $B(y)=Y_-^(-1)Delta Q_-(y)J_-(y)$, 有
  $ E(x)^(-1)Y_-^(-1)J_-(x)E(x)-I=integral_(-infinity)^x E(y)^(-1) B(y) E(y) rm(d)y. $
  在左侧乘以 $Y_- E(x)$, 右侧乘以 $E(x)^(-1)$, 并利用 $E(x)E(y)^(-1)=rm(e)^(rm(i)lambda(x-y)sigma_3)$, 即得 @ch5-eq-volterra-minus.

]

=== $J_±$ 的依赖性

由于 $Phi_± = J_± E$ 满足 Lax 对 @ch5-eq-lax-gauge, 且其解线性相关, 因此存在与 $x, t$ 无关的矩阵 $S(z)$ 使得
$ Phi_+ = Phi_- S(z) ==> J_+ E = J_- E S(z) ==> J_+ = J_- E S(z) E^(-1). $ <ch5-eq-scatter-phi>
即
$ J_+(x, t, z) = J_-(x, t, z) hat(E) S(z). $ <ch5-eq-scatter-mu>
其中 $S(z) = (s_(i j)(z))$ 与 $x, t$ 无关, 称为散射矩阵.

=== $J_±$ 和 $S(z)$ 的解析性

#theorem[
  设两侧分别满足 $q-q_± in L^1(RR_±)$, 在 $z!=0,pm rm(i)q_0$ 的相应闭解析域上逐列考虑, 由 @ch5-eq-volterra-minus 和 @ch5-eq-volterra-plus 定义的特征函数 $J_±$ 存在且唯一.
]

#proof[
  仅证明 $J_(-, 1)$, 对 Volterra 积分 @ch5-eq-volterra-minus 左右两边同时乘以 $Y_-^(-1)$ 可得
  $
    Y_-^(-1) J_-(x, t, z) & = I + integral_(-infinity)^x rm(e)^(rm(i) lambda(x - y)sigma_3) (Y_-^(-1) Delta Q_-(y, t) Y_-) (Y_-^(-1) J_-(y, t, z)) rm(e)^(-rm(i) lambda(x - y)sigma_3) rm(d) y. \
    & = I + integral_(-infinity)^x rm(e)^(rm(i) lambda(x - y)sigma_3) (Y_-^(-1) Delta Q_-(y, t) Y_-) (Y_-^(-1) J_-(y, t, z)) rm(e)^(-rm(i) lambda(x - y)sigma_3) rm(d) y.
  $ <ch5-eq-volterra-minus-y>
  不妨记 $J_± = (J_(±, 1), J_(±, 2))$, 令 $w(x, t, z) = Y_-^(-1) J_(-, 1)$, 可将 @ch5-eq-volterra-minus-y 中 $J_(-, 1)$ 的积分方程写为
  $ w(x, t, z) = mat(1; 0) + integral_(-infinity)^x F w(y, t, z) rm(d) y. $
  其中
  $ F = F(x - y, z) = diag(1, rm(e)^(-2 rm(i) lambda (x - y))) Y_-^(-1) Delta Q_-(y, t) Y_-. $ <ch5-eq-volterra-f>
  记 $D_-^epsilon = (D^- without {0}) without (B_epsilon(rm(i) q_0) union B_epsilon(-rm(i) q_0))$, 其中 $B_epsilon(pm rm(i) q_0) = {z in CC : abs(z mp rm(i) q_0) < epsilon}$, 且 $0 < epsilon < 1$. 定义递推序列
  $
          w^0 & = (1, 0)^T, \
    w^((n+1)) & = integral_(-infinity)^x F w^((n))(y, t, z) rm(d) y, quad n = 0, 1, 2, dots.c.
  $ <ch5-eq-volterra-iter>
  由此构建 Neumann 级数
  $ w(x, t, z) = sum_(n=0)^infinity w^((n))(x, t, z). $ <ch5-eq-volterra-neumann>
  接下来只需证明 $w(x, t, z)$ 为方程 @ch5-eq-volterra-minus 在 $D_-^epsilon$ 上的解. 仅需证明级数收敛且唯一即可.

  Step 1. $w(x, t, z)$的存在性

  定义向量的 $L^1$ 范数为 $norm(w) = abs(w_1) + abs(w_2)$, 则
  $ norm(w^((n+1))) <= integral_(-infinity)^x norm(F) norm(w^((n))) rm(d) y, $ <ch5-eq-volterra-est>
  直接计算可得如下估计
  $
    norm(F) <= norm(diag(1, rm(e)^(-2 rm(i) lambda (x - y)))) dot norm(Y_-^(-1)) dot norm(Delta Q_-(y, t)) dot norm(Y_-),
  $ <ch5-eq-volterra-est-f>
  $
    c_epsilon = sup_(z in D_-^epsilon) (1 + q_0 / abs(z))^2 / abs(1 + q_0^2 / z^2) < infinity,
  $ <ch5-eq-volterra-est-ceps>
  $
    norm(diag(1, rm(e)^(-2 rm(i) lambda (x - y)))) <= 1 + rm(e)^(2 op("Im") lambda (x - y)) <= 2,
  $ <ch5-eq-volterra-est-diag>
  $ norm(Delta Q_-) <= 2 abs(q(x) - q_-) $ <ch5-eq-volterra-est-dx>
  将上述估计带入 @ch5-eq-volterra-est, 可得
  $
    norm(w^((n+1))(x, t, z)) <= 4 c_epsilon integral_(-infinity)^x abs(q - q_-) dot norm(w^((n))(y, t, z)) rm(d) y.
  $ <ch5-eq-volterra-est2>
  不妨记
  $ rho(x, t) = 4 c_epsilon integral_(-infinity)^x abs(q - q_-) rm(d) y, $
  则易得当 $q(x) - q_- in L^1(RR_-)$ 时, 对于任意固定 $x$, $rho(x, t) < infinity$, 积分存在, 且
  $ rho_x(x, t) = 4 c_epsilon abs(q - q_-), quad norm(w^((1))) <= rho(x, t), $
  由数学归纳法, 假设 $norm(w^((n))) <= rho^n / n!$, 则由 @ch5-eq-volterra-est2 可得
  $
    norm(w^((n+1))) & <= 4 c_epsilon integral_(-infinity)^x abs(q - q_-) (rho^n(y, t))/n! rm(d) y \
                    & = integral_(-infinity)^x rho_x(y, t) (rho^n(y, t))/n! rm(d) y = rho^(n+1)/(n+1)!.
  $
  由此可得 @ch5-eq-volterra-minus 的级数解积分收敛且有界, 另外由于 $w^((0)), F$ 对于 $z$ 的解析性, 递推可得 $w^((n)), n >= 1$ 时解析.

  由于 $q(x) - q_- in L^1(RR_-)$, 则对 $x <= a in RR$ 及 $z in D_-^epsilon$, 有
  $ rho(x, t) <= 4 c_epsilon integral_(-infinity)^a abs(q - q_-) rm(d) y = sigma < infinity, $
  其中 $sigma$ 为与 $x$ 无关的常数, 故
  $ norm(w^((n))) <= sigma^n / n!, $
  故 @ch5-eq-volterra-neumann 定义的 Neumann 级数在 $x in (-infinity, a)$ 上绝对一致收敛, 且在 $z in D_-^epsilon$ 内解析.
  利用 @ch5-eq-volterra-iter - @ch5-eq-volterra-neumann, 有
  $
    w(x, t, z) & = w^((0)) + sum_(n=1)^infinity w^((n)) \
    & = w^((0)) + sum_(n=1)^infinity integral_(-infinity)^x F w^((n))(y, t, z) rm(d) y = w^((0)) + integral_(-infinity)^x F sum_0^(+infinity) w^((n))(y, t, z) rm(d) y \
    & = w^((0)) + integral_(-infinity)^x F w(y, t, z) rm(d) y,
  $
  故 @ch5-eq-volterra-neumann 定义的 $w(x, t, z)$ 是方程 @ch5-eq-volterra-minus 的解.

  Step 2. $w(x, t, z)$的唯一性:

  为证明唯一性, 不妨设 $tilde(w)(x, t, z)$ 也是方程 @ch5-eq-volterra-minus 的解, 令 $h = tilde(w)(x, t, z) - w(x, t, z)$, 则
  $ norm(h(x, t, z)) <= integral_(-infinity)^x norm(F) dot norm(h(y, t, z)) rm(d) y. $
  利用 @ch5-eq-volterra-est-f - @ch5-eq-volterra-est-dx 估计得
  $
    norm(h(x, t, z)) <= 4 c_epsilon integral_(-infinity)^x abs(q - q_-) dot norm(h(y, t, z)) rm(d) y = integral_(-infinity)^x rho_x(y, t) norm(h(y, t, z)) rm(d) y.
  $
  由 Gronwall 不等式可得 $h(x, t, z) = 0$, 从而证明了 $w(x, t, z)$ 的唯一性.
  // 因此, 级数 \eqref{ch5-eq-volterra-minus} 在 $D_-^epsilon$ 上收敛, 从而证明了 $w(x, t, z)$ 的存在性.
]

由 @ch5-eq-volterra-f 可得 $J_(-, 1)$ 在 $D_-$ 上解析. 同理有 $J_(+, 2)$ 在 $D_-$ 上解析, $J_(-, 2)$ 和 $J_(+, 1)$ 在 $D_+$ 上解析. 即
$
  J_+ = mat(
    J_+^((1 1)), J_+^((1 2));
    J_+^((2 1)), J_+^((2 2));
  ) = (J_(+, 1), J_(+, 2)), quad
  J_- = mat(
    J_-^((1 1)), J_-^((1 2));
    J_-^((2 1)), J_-^((2 2));
  ) = (J_(-, 1), J_(-, 2)).
$
由 Lax 对 @ch5-eq-lax-gauge 可得 $tr(X) = tr(T) = 0$, 由 Abel 定理可得
$ det(Phi_±)_x = det(Phi_±)_t = 0 ==> det(Phi_±) = C, $
而由变换 @ch5-eq-mu-def 可得
$ det(J_±) = det(Phi_± E^(-1)) = det(Phi_±). $
故 $det(J_±) = c(z)$ 与 $x, t$ 无关, 再利用 @ch5-eq-mu-asymp 有
$ det(J_±) = lim_(x -> pm infinity) det(J_±) = det(Y_±) = 1 + q_0^2 / z^2 = gamma != 0 $ <ch5-eq-det-mu>
故 $J_±$ 可逆, 计算可得
$
  J_+^(-1) & = 1/gamma mat(J_+^((2 2)), -mu_+^((1 2)); -mu_+^((2 1)), J_+^((1 1))) = (hat(J)_+^-, hat(J)_+^+)^T, \
  J_-^(-1) & = 1/gamma mat(J_-^((2 2)), -mu_-^((1 2)); -mu_-^((2 1)), J_-^((1 1))) = (hat(J)_-^+, hat(J)_-^-)^T.
$
由 @ch5-eq-scatter-mu, @ch5-eq-det-mu 可得 $det S = 1$, 且
$
  hat(E) S(z) & = hat(E) mat(s_(1 1), s_(1 2); s_(2 1), s_(2 2)) \
  & = J_-^(-1) J_+ = mat(hat(J)_-^+; hat(J)_-^-) mat(J_(+, 1), J_(+, 2)) = mat(hat(J)_-^+ J_(+, 1), hat(J)_-^+ J_(+, 2); hat(J)_-^- J_(+, 1), hat(J)_-^- J_(+, 2))
$
由此可见, $s_(1 1)(z)$ 在 $D^+$ 上解析, $s_(2 2)(z)$ 在 $D^-$ 上解析, $s_(1 2)(z), s_(2 1)(z)$ 连续到边界 $Sigma$.

#remark[
  这里也可以用另一种方法证明 $S(z)$ 的解析性, 将 @ch5-eq-scatter-mu 展开得
  $ J_(+, 1)(z) = s_(1 1)(z) J_(-, 1)(z) + s_(2 1)(z) rm(e)^(-2 rm(i) theta(z)) J_(-, 2)(z), $ <ch5-eq-scatter-mu1>
  $ J_(+, 2)(z) = s_(1 2)(z) rm(e)^(2 rm(i) theta(z)) J_(-, 1)(z) + s_(2 2)(z) J_(-, 2)(z), $ <ch5-eq-scatter-mu2>
  则
  $
    s_(1 1)(z) = 1/gamma det(J_(+, 1), J_(-, 2)), quad s_(2 1)(z) = 1/gamma rm(e)^(2 rm(i) theta(z)) det(J_(-, 1), J_(+, 1)),
  $ <ch5-eq-scatter-s11-s21>
  $
    s_(1 2)(z) = 1/gamma rm(e)^(-2 rm(i) theta(z)) det(J_(+, 2), J_(-, 2)), quad s_(2 2)(z) = 1/gamma det(J_(-, 1), J_(+, 2)).
  $ <ch5-eq-scatter-s12-s22>
  由 $J_±$ 各列的解析性可知, $s_(1 1)$ 在 $D^+$ 上解析, $s_(2 2)$ 在 $D^-$ 上解析, $s_(1 2), s_(2 1)$ 连续到边界.
]

=== $J_±$ 和 $S(z)$ 的对称性

#theorem[
  $J_±$ 和 $S(z)$ 具有如下对称性
  $
    J_±(x, t, z) & = -sigma J_±^*(x, t, z^*) sigma \
    J_±(x, t, z) & = rm(i)/z J_±(x, t, -q_0^2/z) sigma_3 Q_± \
        S^*(z^*) & = -sigma S(z) sigma \
            S(z) & = (sigma_3 Q_-)^(-1) S(-q_0^2/z) (sigma_3 Q_+)
  $
  其中 $sigma = rm(i) sigma_2$, $sigma_3$ 为 Pauli 矩阵.
]

#remark[
  这里使用 $sigma$ 而非 $sigma_2$ 是因为实矩阵无需考虑共轭以及直觉性更强. 若使用 $sigma_2$ 则失去了这样的简洁性.
]

上述对称性按照矩阵列展开为
$ J_(±, 1)(x, t, z) = sigma J_(±, 2)^*(x, t, z^*) $ <ch5-eq-sym-mu1>
$ J_(±, 2)(x, t, z) = -sigma J_(±, 1)^*(x, t, z^*) $ <ch5-eq-sym-mu2>
$ J_(±, 1)(x, t, z) = (rm(i) q_±^*)/z J_(±, 2)(x, t, -q_0^2/z) $ <ch5-eq-sym-mu3>
$ J_(±, 2)(x, t, z) = (rm(i) q_±)/z J_(±, 1)(x, t, -q_0^2/z) $ <ch5-eq-sym-mu4>
$ s_(1 1)(z) = s_(2 2)^*(z^*), quad s_(1 2)(z) = -s_(2 1)^*(z^*), $ <ch5-eq-sym-scatter>
$ s_(1 1)(z) = q_-/q_+ s_(2 2)(-q_0^2/z), quad s_(1 2)(z) = q_+/q_-^* s_(2 1)(-q_0^2/z). $ <ch5-eq-sym-scatter2>

#proof[
  定义 $cal(C)A(z)=-sigma A(z^*)^*sigma$, 因 $sigma^2=-I$, 此变换保持矩阵乘积. 直接代入得到
  $ cal(C) X=X, quad cal(C)T=T, quad cal(C)Y_±=Y_±, quad cal(C)E=E. $ <ch5-eq-sym-id>
  例如对 $Phi_x=X Phi$ 逐项取共轭, 有
  $ partial_x Phi(z^*)^* = X(z^*)^* Phi(z^*)^*. $ <ch5-eq-sym-ode-conj>
  左乘 $-sigma$, 右乘 $sigma$, 利用 $sigma^2=-I$, 得
  $ partial_x(cal(C)Phi)=(cal(C) X)(cal(C)Phi)=X(cal(C)Phi). $ <ch5-eq-sym-ode2>
  时间方程同理. 端点条件给出
  $ (cal(C)Phi_±) E^(-1) -> (cal(C)Y_±)=Y_±, quad x -> plus.minus infinity. $ <ch5-eq-sym-asymp>
  逐列应用 Volterra 唯一性可得
  $ J_±(z)=-sigma J_±(z^*)^*sigma. $ <ch5-eq-sym-mu>
  实连续谱及圆上的正则点由 $S=Phi_-^(-1)Phi_+$ 得 $cal(C)S=S$. 对于换叶对称性, 记 $w=-q_0^2/z$, $B_±=sigma_3 Q_±$. 由于 $B_±^2=q_0^2 I$, 有
  $ Y_±(z)=Y_±(w)rm(i)B_±/z, quad E(w)B_±=B_± E(z). $
  又 $k(w)=k(z)$, $lambda(w)=-lambda(z)$, 故 $Phi_±(w)rm(i) B_±/z$ 满足 $z$ 处的 Lax 对和边界条件. 用唯一性和散射关系得到
  $ Phi_±(z)=Phi_±(w)rm(i)B_±/z, quad S(z)=B_-^(-1)S(w)B_+. $

]

=== $J_±$ 和 $S(z)$ 的渐近性

由 Lax 对 @ch5-eq-lax-orig 及渐近替换 $Phi = J E$ 出发, 易见
$ J_± = I + (D_±+rm(i)sigma_3 Q)/z + cal(O)(z^(-2)), quad z -> infinity. $ <ch5-eq-mu-zinf>
$ J_± = rm(i)/z sigma_3 Q_± + cal(O)(1), quad z -> 0. $ <ch5-eq-mu-z0>
更进一步可得
$
  S(z) = I + cal(O)(z^(-1)), quad z -> infinity, quad S(z) = diag(q_-/q_+, q_+/q_-) + cal(O)(z), quad z -> 0.
$ <ch5-eq-S-asymptotic>

#proof[这里书上证明过于繁琐, 我给出一个更简洁地证明][
  仅证明 $z -> infinity$ 时的渐近行为, 考虑空间部分的 Lax 方程. 将 $Phi = J_± E$ 代入 $Phi_x = (rm(i) k sigma_3 + Q) Phi$, 两边右乘 $E^(-1)$
  $ J_(±, x) - rm(i) k sigma_3 J_± + rm(i) lambda J_± sigma_3 = Q J_±. $ <ch5-eq-mu-ode-simple>

  由单值化参数定义 $z = k + lambda$ 及 $lambda^2 = k^2 + q_0^2$ 可知, 当 $z -> infinity$ 时:
  $ lambda = z/2 + q_0^2/(2 z), quad k = z/2 - q_0^2/(2 z). $
  $J_±$ 在 $z -> infinity$ 处的渐进展开为:
  $ J_± = J_0^± + J_1^± / z + cal(O)(z^(-2)). $ <ch5-eq-mu-exp>
  将展开式带入方程 @ch5-eq-mu-ode-simple 中, 并按 $z$ 的幂次收集各项:
  $
    (J_(0, x)^± + J_(1, x)^± / z) - rm(i) (z/2 - q_0^2/(2 z)) sigma_3 (J_0^± + J_1^± / z) + rm(i) (z/2 + q_0^2/(2 z)) (J_0^± + J_1^± / z) sigma_3 = Q (J_0^± + J_1^± / z).
  $
  比较等式两端 $z$ 的各次幂系数:
  $ z^1 : quad rm(i)/2 [J_0^±, sigma_3] = 0, $ <ch5-eq-exp-z1>
  $ z^0 : quad J_(0, x)^± + rm(i)/2 [J_1^±, sigma_3] = Q J_0^±. $ <ch5-eq-exp-z0>

  由 @ch5-eq-exp-z1 可知, $J_0^±$ 为对角矩阵, 故其 $J_(0, x)^±$ 也是对角阵. 又由于 $[J_1^±, sigma_3]$ 的对角线元素为 $0$, 同时位势矩阵 $Q$ 纯为非对角阵, 故 $Q J_0^±$ 也只有非对角元素. 分离 @ch5-eq-exp-z0 的对角部分与非对角部分
  $ J_(0, x)^± = 0, quad rm(i)/2 [J_1^±, sigma_3] = Q J_0^±. $ <ch5-eq-offdiag>
  又 $Y_±(z) -> I$ ($z -> infinity$), 由 Volterra 归一化确定对角首项, 且 $J_(0, x)^± = 0$, 故在全空间恒有 $J_0^± = I$, 代入 @ch5-eq-offdiag, 得:
  $ rm(i)/2 [J_1^±, sigma_3] = Q. $
  令 $D_±$ 为 $J_1^±$ 的对角部分, $F_±$ 为非对角部分. 由 $[J_1^±,sigma_3]=2 F_± sigma_3$ 得
  $ F_±=rm(i)sigma_3 Q, quad (D_±)_x=rm(i)(abs(q)^2-q_0^2)sigma_3. $
  第二式来自 $z^(-1)$ 项的对角部分, $D_±$ 在各自归一化端取零. 因此重构场只需比较非对角元:


  $ q(x, t) = -rm(i) (J_1^±)_(1 2) = -rm(i) lim_(z -> infinity) z (J_±)_(1 2). $
]

== 相关广义 RH 问题

由 @ch5-eq-scatter-mu1 和 @ch5-eq-scatter-mu2 可定义在 $D^±$ 内除离散极点外解析的矩阵
$ M^+ = (J_(+, 1)/s_(1 1), J_(-, 2)), quad M^- = (J_(-, 1), J_(+, 2)/s_(2 2)). $
易见 $M^±$ 分别在 $D^±$ 上解析, 利用 Jost 函数和散射系数的渐进性, 容易证明
$ M^± = I + O(z^(-1)), quad z -> infinity, quad M^± = rm(i)/z sigma_3 Q_- + O(1), quad z -> 0. $
由此我们可得到下面广义 RH 问题

#theorem[
  $M^±(x, t, z)$ 在 $CC without Sigma$ 上亚纯, 在零点集 $s_(1 1)$ 在 $D^+$ 的零点和 $s_(2 2)$ 在 $D^-$ 的零点 上满足留数条件, 且满足如下跳跃条件
  $ M^-(x, t, z) = M^+(x, t, z) (I - G(x, t, z)), z in Sigma $ <ch5-eq-rh-jump>
  $
    M^± & = I + O(z^(-1)), z -> infinity \
    M^± & = rm(i)/z sigma_3 Q_- + O(1), z -> 0
  $
  其中跳跃矩阵为
  $ G(x, t, z) = hat(E) mat(0, -tilde(rho)(z); rho(z), rho(z) tilde(rho)(z)), $
  这里反射系数为 $rho(z) = s_(2 1) / s_(1 1), tilde(rho)(z) = s_(1 2) / s_(2 2)$, 则 NLS 方程解可表示为
  $ q(x, t) = -rm(i) lim_(z -> infinity) (z M^+)_(1 2). $
]

#proof[跳跃矩阵 $G(x, t, z)$ 的推导][
  由分片解析矩阵 $M^±$ 的定义可知, 它们的列向量分别为:
  $ M_1^+ = J_(+, 1)/s_(1 1), quad M_2^+ = J_(-, 2), quad M_1^- = J_(-, 1), quad M_2^- = J_(+, 2)/s_(2 2). $
  则有
  $
    M_1^+ = M_1^- + rho rm(e)^(-2 rm(i) theta) M_2^+, quad M_2^- = tilde(rho) rm(e)^(2 rm(i) theta) M_1^- + M_2^+
  $ <ch5-eq-M-minus-1>
  将散射关系 @ch5-eq-scatter-mu1 - @ch5-eq-scatter-mu2 两边分别同除 $s_(1 1), s_(2 2)$, 并利用反射系数的定义得:
  $
    J_(+, 1)/s_(1 1) = J_(-, 1) + s_(2 1)/s_(1 1) rm(e)^(-2 rm(i) theta) J_(-, 2) ==> M_1^+ = M_1^- + rho rm(e)^(-2 rm(i) theta) M_2^+.
  $ <ch5-eq-M-col1>
  $
    J_(+, 2)/s_(2 2) = s_(1 2)/s_(2 2) rm(e)^(2 rm(i) theta) J_(-, 1) + J_(-, 2) ==> M_2^- = tilde(rho) rm(e)^(2 rm(i) theta) M_1^- + M_2^+.
  $ <ch5-eq-M-col2>
  将 @ch5-eq-M-minus-1 代入 @ch5-eq-M-col2 中, 以消去 $M_1^-$:
  $
    M_2^- & = tilde(rho) rm(e)^(2 rm(i) theta) (M_1^+ - rho rm(e)^(-2 rm(i) theta) M_2^+) + M_2^+ = tilde(rho) rm(e)^(2 rm(i) theta) M_1^+ - rho tilde(rho) M_2^+ + M_2^+ \
    & = tilde(rho) rm(e)^(2 rm(i) theta) M_1^+ + (1 - rho tilde(rho)) M_2^+.
  $ <ch5-eq-M-minus-2>
  联立 @ch5-eq-M-minus-1 和 @ch5-eq-M-minus-2:
  $
    M^- = (M_1^-, M_2^-) = (M_1^+, M_2^+) mat(
      1, tilde(rho) rm(e)^(2 rm(i) theta);
      -rho rm(e)^(-2 rm(i) theta), 1 - rho tilde(rho);
    ).
  $
  则
  $
    G(x, t, z) = mat(e^(rm(i) theta), 0; 0, rm(e)^(-rm(i) theta))
    mat(0, -tilde(rho)(z); rho(z), rho(z) tilde(rho)(z))
    mat(e^(-rm(i) theta), 0; 0, rm(e)^(rm(i) theta))
    = hat(E) mat(0, -tilde(rho)(z); rho(z), rho(z) tilde(rho)(z)).
  $
]

== 离散谱和留数条件

假设 $z_n, (n = 1, 2, dots.c, N)$ 是 $s_(1 1)(z)$ 在 $D^+$ 上的零点, 则由对称性 @ch5-eq-sym-scatter - @ch5-eq-sym-scatter2 可得
$ s_(1 1)(z_n) = 0 <==> s_(2 2)(z_n^*) = 0 <==> s_(2 2)(-q_0^2/z_n) = 0 <==> s_(1 1)(-q_0^2/z_n^*) = 0 $
因此我们有四个离散谱 $z_n, -q_0^2/z_n^*, z_n^*, -q_0^2/z_n, (n = 1, dots.c, N)$. 我们对这 $4 N$ 个离散谱重新编号, 记
$ xi_n = z_n, quad xi_(n + N) = -q_0^2 / z_n^*, $
则离散谱集合为 $Z = {xi_n, xi_n^* : n = 1, 2, dots.c, 2 N}$. 每组选择 $D^+$ 中位于圆外的上半平面点 $z_n$. 共轭把它映至圆外下半平面, 换叶把它映到圆内上半平面, 两种映射的复合给出圆内下半平面点. 换叶前后 $k$ 相同, $lambda$ 变号, 其在 $z$-复平面上的分布与映射关系见 @ch5-fig-discrete-spectrum.

#figure(
  ch5-discrete-spectrum(),
  caption: [$z$-复平面离散谱点分布与对称映射关系],
) <ch5-fig-discrete-spectrum>

接下来我们考虑留数关系. 首先, 对 $z = xi_n$, 由 $s_(1 1)(xi_n) = 0$, 以及散射关系 @ch5-eq-scatter-s11-s21 推知 $J_(+, 1)(xi_n)$ 与 $J_(-, 2)(xi_n)$ 线性相关, 提取出震荡因子后记为:
$ J_(+, 1)(xi_n) = b_n rm(e)^(-2 rm(i) theta(xi_n)) J_(-, 2)(xi_n), quad n = 1, 2, dots.c, 2 N, $ <ch5-eq-mu11-mu22>
其中 $b_n$ 为与 $x, t$ 无关的常数. 由此可计算 $J_(+, 1) / s_(1 1)$ 在此简单极点处的留数:
$
  limits(op("Res"))_(z = xi_n) (J_(+, 1)(z))/(s_(1 1)(z)) = (J_(+, 1)(xi_n))/(s'_(1 1)(xi_n)) = C_n rm(e)^(-2 rm(i) theta(xi_n)) J_(-, 2)(xi_n), quad C_n = b_n / (s'_(1 1)(xi_n)).
$ <ch5-eq-mu11-res>
同理, 对 $z = xi_n^*$, 由 $s_(2 2)(xi_n^*) = 0$, 以及散射关系 @ch5-eq-scatter-s12-s22 可得:
$
  J_(+, 2)(xi_n^*) = d_n rm(e)^(2 rm(i) theta(xi_n^*)) J_(-, 1)(xi_n^*), quad n = 1, 2, dots.c, 2 N,
$ <ch5-eq-mu22-mu11>
其中 $d_n$ 为与 $x, t$ 无关但 $b_n$ 有关的常数. 对上式两边同时取复共轭, 并在左乘 $sigma$ 可得:
$ sigma J_(+, 2)^*(xi_n^*) = d_n^* rm(e)^(-2 rm(i) theta^*(xi_n^*)) sigma J_(-, 1)^*(xi_n^*). $
利用对称性 @ch5-eq-sym-mu1 和 @ch5-eq-sym-mu2, 且注意到 $theta^*(z^*) = theta(z)$, 上式可化为:
$ J_(+, 1)(xi_n) = -d_n^* rm(e)^(-2 rm(i) theta(xi_n)) J_(-, 2)(xi_n). $
将其与 @ch5-eq-mu11-mu22 比较, 可得: $d_n^* = -b_n$. 由此计算 $J_(+, 2) / s_(2 2)$ 在 $xi_n^*$ 处的留数:
$
  limits(op("Res"))_(z = xi_n^*) (J_(+, 2)(z))/(s_(2 2)(z)) = (J_(+, 2)(xi_n^*))/(s'_(2 2)(xi_n^*)) = D_n rm(e)^(2 rm(i) theta(xi_n^*)) J_(-, 1)(xi_n^*), quad D_n = d_n / (s'_(2 2)(xi_n^*)).
$ <ch5-eq-mu22-res>
利用散射系数的对称性 @ch5-eq-sym-scatter 有
$
  D_n^* = (d_n / (s'_(2 2)(xi_n^*)))^* = (d_n^*) / ((s'_(2 2)(xi_n^*))^*) = (-b_n) / (s'_(1 1)(xi_n)) = -C_n ==> D_n = -C_n^*.
$
同一四元组内的留数常数也相关. 对 $w=-q_0^2/z_n^*$, 用两列的换叶公式及 $s_(1 1)(w)=(q_-/q_+)s_(2 2)(z_n^*)$, 经链式求导得 $C_(n+N)=-w^2 C_n^* slash q_-^2$. 故每个四元组只需独立指定一个范数常数.

联立 @ch5-eq-mu11-res 和 @ch5-eq-mu22-res 及 $D_n = -C_n^*$, 可得分片解析矩阵 $M^±$ 的留数条件:
$
    limits(op("Res"))_(z = xi_n) M^+ & = mat(C_n rm(e)^(-2 rm(i) theta(xi_n)) J_(-, 2)(xi_n), 0) \
  limits(op("Res"))_(z = xi_n^*) M^- & = mat(0, -C_n^* rm(e)^(2 rm(i) theta(xi_n^*)) J_(-, 1)(xi_n^*))
$

== RH 问题的可解性

=== 重构公式

为利用 Plemelj 公式求解 RH 问题, 我们需要去除 $M$ 的奇性, 将原来的 RH 问题转化为规范 RH 问题, 将 @ch5-eq-rh-jump 改写为
$
  & M^- - I - rm(i)/z sigma_3 Q_- - sum_(n=1)^(2 N) (limits(op("Res"))_(z = xi_n^*) M^-)/(z - xi_n^*) - sum_(n=1)^(2 N) (limits(op("Res"))_(z = xi_n) M^+)/(z - xi_n) \
  = & M^+ - I - rm(i)/z sigma_3 Q_- - sum_(n=1)^(2 N) (limits(op("Res"))_(z = xi_n^*) M^-)/(z - xi_n^*) - sum_(n=1)^(2 N) (limits(op("Res"))_(z = xi_n) M^+)/(z - xi_n) - M^+ G.
$ <ch5-eq-mu-plemelj>
上述方程左边前四项在 $D^-$ 上解析, 且第五项极点为 $z = xi in D^+$, 因此在 $D^-$ 上解析. 于是 @ch5-eq-mu-plemelj 左边在 $D^-$ 上解析且渐近于 $O(1/z), (z -> infinity)$. 同理 @ch5-eq-mu-plemelj 右边的正则化部分 $D^+$ 上解析, 且 $O(1/z), (z -> infinity)$. 于是由 Plemelj 公式可得
$
  M(x, t, z) = I + rm(i)/z sigma_3 Q_- + sum_(n=1)^(2 N) (limits(op("Res"))_(z = xi_n^*) M^-)/(z - xi_n^*) + sum_(n=1)^(2 N) (limits(op("Res"))_(z = xi_n) M^+)/(z - xi_n) + 1/(2 pi rm(i)) integral_Sigma (M^+(s) G(x, t, s))/(s - z) rm(d) s. quad z in CC without Sigma
$ <ch5-eq-mu-plemelj-sol>

#remark[
  这里是因为若记 @ch5-eq-mu-plemelj 的左边为 $F^-$, 右边为 $F^+ - M^+ G$, 则
  $ F^+(z) - F^-(z) = M^+ G, quad lim_(z -> infinity) F^± = 0 $
  满足标准 Plemelj 公式.
]

分别在 $D^+$ 和 $D^-$ 上考虑 @ch5-eq-mu-plemelj-sol 的第二, 第一列:

函数在点 $z = xi_n in D^+$ 上, 考虑 $M^+$ 的 12 位置元素, 有
$
  J_(-, 2)(xi_n) = mat((rm(i) q_-)/xi_n; 1) - sum_(k=1)^(2 N) (C_k^* rm(e)^(2 rm(i) theta(xi_k^*)) J_(-, 1)(xi_k^*))/(xi_n - xi_k^*) + 1/(2 pi rm(i)) integral_Sigma ((M^+ G)_2)/(s - xi_n) rm(d) s, quad n = 1, 2, dots.c, 2 N.
$ <ch5-eq-mu-12>
函数在点 $z = xi_n^* in D^-$ 上, 考虑 $M^-$ 的 21 位置元素, 有
$
  J_(-, 1)(xi_n^*) = mat(1; (rm(i) q_-^*)/xi_n^*) + sum_(k=1)^(2 N) (C_k rm(e)^(-2 rm(i) theta(xi_k)) J_(-, 2)(xi_k))/(xi_n^* - xi_k) + 1/(2 pi rm(i)) integral_Sigma ((M^+ G)_1)/(s - xi_n^*) rm(d) s, quad n = 1, 2, dots.c, 2 N.
$ <ch5-eq-mu-21>
故 $z -> infinity$ 时, @ch5-eq-mu-plemelj-sol 的渐近展开为
$
  M(x, t, z) = I + 1/z { rm(i) sigma_3 Q_- + sum_(n=1)^(2 N) (limits(op("Res"))_(xi_n) M^+ + limits(op("Res"))_(xi_n^*) M^-) - 1/(2 pi rm(i)) integral_Sigma M^+(s) G(s) rm(d) s } + O(z^(-2)).
$ <ch5-eq-mu-zinf-plemelj>
取 $M = M^+$, 比较矩阵 @ch5-eq-mu-zinf-plemelj 和 @ch5-eq-mu-zinf 的 12 位置元素, 可得 NLS 方程位势函数和 RH 问题解相联系的重构公式
$
  q(x, t) = -rm(i) lim_(z -> infinity) z (M^+)_(1 2) = q_- + rm(i) sum_(n=1)^(2 N) C_n^* rm(e)^(2 rm(i) theta(xi_n^*)) (J_(-,1)(xi_n^*))_1 + 1/(2 pi) integral_Sigma (M^+(s) G(s))_(1 2) rm(d) s.
$

=== 迹公式和 $theta$ 条件

由前面指导 $s_(1 1)$ 和 $s_(2 2)$ 分别在 $D^+$ 和 $D^-$ 上解析, 其离散零点分别为 ${xi_n}$ 和 ${xi_n^*}$, 则
$
  beta^+ = s_(1 1)(z) product_(j=1)^(2 N) (z - xi_j^*)/(z - xi_j), quad beta^- = s_(2 2)(z) product_(j=1)^(2 N) (z - xi_j)/(z - xi_j^*).
$ <ch5-eq-beta>
仍在 $D^+$ 和 $D^-$ 上分别解析, 但不再有零点, 且 $beta^+ beta^- = s_(1 1) s_(2 2) (z in Sigma)$. 由
$
  det S(z) = s_(1 1)(z) s_(2 2)(z) - s_(1 2)(z) s_(2 1)(z) = 1 ==> 1/(s_(1 1)(z) s_(2 2)(z)) = 1 - rho(z) tilde(rho)(z) = 1 + rho(z) rho^*(z^*),
$
则
$
  beta^+ beta^- = s_(1 1) s_(2 2) = 1/(1 + rho(z) rho^*(z^*)) ==> ln beta^+ + ln beta^- = -ln(1 + rho(z) rho^*(z^*)), quad z in Sigma.
$ <ch5-eq-beta-jump>
由 Plemelj 公式可得
$
  ln beta^±(z) = mp 1/(2 pi rm(i)) integral_Sigma (ln(1 + rho(s) rho^*(s^*)))/(s - z) rm(d) s, quad z in D^±.
$ <ch5-eq-beta-plemelj>
将上式带入 @ch5-eq-beta 可得迹公式
$
  s_(1 1)(z) = exp[-1/(2 pi rm(i)) integral_Sigma (ln(1 + rho(s) rho^*(s^*)))/(s - z) rm(d) s] product_(j=1)^(2 N) (z - xi_j)/(z - xi_j^*), quad z in D^+,
$ <ch5-eq-trace-s11>
$
  s_(2 2)(z) = exp[1/(2 pi rm(i)) integral_Sigma (ln(1 + rho(s) rho^*(s^*)))/(s - z) rm(d) s] product_(j=1)^(2 N) (z - xi_j^*)/(z - xi_j), quad z in D^-.
$ <ch5-eq-trace-s22>
特别的, 无反射情形下, $s_(1 2) = s_(2 1) = 0$, 则上述迹公式可简化为
$
  s_(1 1) = product_(j=1)^(2 N) (z - xi_j)/(z - xi_j^*), quad z in D^+; quad s_(2 2) = product_(j=1)^(2 N) (z - xi_j^*)/(z - xi_j), quad z in D^-.
$
令 $z -> 0$ 则 @ch5-eq-trace-s11 化为 (此时 $s_(1 1) = q_- / q_+$, 见 @ch5-eq-S-asymptotic)
$
  q_- / q_+ = exp[rm(i)/(2 pi) integral_Sigma (ln(1 + rho(s) rho^*(s^*)))/s rm(d) s] exp[4 rm(i) sum_(j=1)^N arg(z_j)], z in D^+,
$
因为 $xi_(j+N)=-q_0^2/z_j^*$, 同一四元组在乘积中给出 $rm(e)^(4 rm(i)arg(z_j))$. 取连续对数支, 以下相位等式均按模 $2pi$ 理解. 因此可得 $theta$ 条件
$ arg(q_- / q_+) = 1/(2 pi) integral_Sigma (ln(1 + rho(s) rho^*(s^*)))/s rm(d) s + 4 sum_(j=1)^N arg(z_j). $
特别的, 在无反射情形下, $theta$ 条件化为
$ arg(q_- / q_+) = 4 sum_(j=1)^N arg(z_j). $

#remark[
  这里的 $theta$ 条件 (相位差条件#footnote[这里 $Delta theta$ (相位跳变, Phase shift) 为物理方面的叫法, 数学方面叫相位差( Phase difference)]) 揭示了非零边界 NLS 方程中宏观边界与微观散射数据之间的物理一致性: 系统在空间两端 ($x -> pm infinity$) 的背景相位差 $Delta theta = theta_- - theta_+ = arg(q_- / q_+)$, 为系统内部所有孤子(离散谱) 的相位贡献与色散辐射 (连续谱) 的相位贡献之和. 本章讨论聚焦非零背景, 离散相位贡献由四元组的位置决定.
]

=== 无反射势情形

令 $U_j=(J_(-,2)(xi_j))_1$, $X_n=(J_(-,1)(xi_n^*))_1$, $F_j=C_j rm(e)^(-2 rm(i)theta(xi_j))$. 对无反射数据, 取 @ch5-eq-mu-12 和 @ch5-eq-mu-21 的第一分量得
$ U_j=rm(i)q_-/xi_j-sum_(k=1)^(2N)(F_k^* X_k)/(xi_j-xi_k^*), $ <ch5-eq-mu-12-sol>
$ X_n=1+sum_(j=1)^(2N)(F_j U_j)/(xi_n^*-xi_j). $ <ch5-eq-mu-11-sol>
相应的势为
$ q=q_-+rm(i)sum_(n=1)^(2N) F_n^* X_n. $ <ch5-eq-q>
记 $c_j(z)=F_j/(z-xi_j)$. 将 $U_j$ 代回第二式得
$
  X_n=1+rm(i)q_-sum_j c_j(xi_n^*)/xi_j
  -sum_(j,k)c_j(xi_n^*)c_k(xi_j^*)^* X_k.
$ <ch5-eq-mu11>
这里共轭作用于整个 $c_k(xi_j^*)$, 因此分母为 $xi_j-xi_k^*$.

=== NLS 方程的 $N$ 孤子解

引入记号
$ X = (X_1, X_2, dots.c, X_(2 N))^T, quad B = (B_1, B_2, dots.c, B_(2 N))^T, A = (A_(n k)) $
其中
$
  B_n=1+rm(i)q_-sum_(j=1)^(2N)c_j(xi_n^*)/xi_j, quad A_(n k)=sum_(j=1)^(2N)c_j(xi_n^*) c_k(xi_j^*)^*,
$
则方程组 @ch5-eq-mu11 改写为
$ M X = B, quad M = I + A = (M_1, dots.c, M_(2 N)). $
由 Cramer 规则可得
$ X_n = (det M_n^("rep"))/(det M), quad n = 1, 2, dots.c, 2 N, $
其中
$ M_n^("rep") = (M_1, dots.c, M_(n-1), B, M_(n+1), dots.c, M_(2 N)). $
因此 NLS 方程的 $N$ 孤子解可表示为
$
  q(x, t) & = q_- + rm(i)/(det M) sum_(n=1)^(2 N) Y_n det M_n^("rep"), \
          & = q_- + rm(i) Y M^(-1) B \
          & = q_- - rm(i) (det M^("aug"))/(det M),
$
其中 $Y_n=F_n^*$, $M^("aug")$ 为带边矩阵. 由 Schur 补, $det M^("aug")=-(det M)Y M^(-1)B$, 上式适用于 $det M!=0$ 的区域.
$ M^("aug") = mat(0, Y; B, M), quad Y = (Y_1, Y_2, dots.c, Y_(2 N)). $
以上 $q$ 为常背景规范下的场. 乘回 $rm(e)^(2 rm(i)q_0^2 t)$ 即得到 @ch5-eq-nls-orig 的解.

接下来的时间笔者要将注意力转移至利用 RH 方法激发怪波的研究上, 故该笔记暂缓更新. 2026.05.18
