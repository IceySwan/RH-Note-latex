# LaTeX 数学写作与转换规范

本文档规定本项目以及后续同类文档的 LaTeX 源码风格。规范同时服务于人工阅读和 LaTeX → Typst 自动转换：LaTeX 源码必须明确表达数学语义，转换器不应依靠变量名称猜测范数、绝对值、行列式或导数。

规范中的“必须”“禁止”是转换契约；“推荐”属于可读性约定。完整参考文件见 [`typst/tools/latex-style-reference.tex`](typst/tools/latex-style-reference.tex)。

## 1. 基本原则

1. `.tex` 是内容源文件，生成的 `.typ` 不作为独立事实来源。
2. 一个记号只表达一种语义；不同语义不得仅依靠上下文区分。
3. 优先使用标准 LaTeX 数学命令，不使用纯视觉技巧模拟数学结构。
4. 新增自定义数学命令前，必须同步更新转换器的 Pandoc preamble、转换规则和审计样例。
5. 数学定界符内部不添加装饰性空格；逗号直接写作 `,`，禁止用 `\,` 表示逗号。

## 2. 上下标与符号主体

上下标必须使用大括号，并始终先写下标、后写上标：

```latex
A_{a}^{b}
\mu_{j}^{-1}
z_{k}^{*}
```

禁止：

```latex
A^b_a
A_a^b
A_{a}^b
```

即使上下标只有一个字符，也不得省略大括号。重音只作用于符号主体：

```latex
\hat{z}_{1}
\bar{\zeta}_{k}^{*}
```

禁止写成 `\hat{z_{1}}` 或 `\bar{\zeta_{k}^{*}}`。

## 3. 范数、绝对值、行列式与代入符号

这四类竖线必须严格区分。

| 语义 | LaTeX 规范写法 | Typst 目标写法 |
| --- | --- | --- |
| 范数 | `\|f\|` | `norm(f)` |
| 带下标范数 | `\|f\|_{\alpha,\beta}` | `norm(f)_(alpha, beta)` |
| 绝对值或模 | `|f|` | `abs(f)` |
| 行列式 | `\det(A)` | `det(A)` |
| 端点代入 | `\left.F(x)\right|_{a}^{b}` | 保留单竖线及上下限 |
| 条件或整除关系 | `a \mid b` | 对应关系符 |

当内容较高时允许使用自动伸缩形式：

```latex
\left\|\int_{a}^{b} f(x)\rmd x\right\|
\left|\frac{f(x)}{g(x)}\right|
```

禁止使用 `|A|` 表示矩阵行列式，也禁止使用 `\|f\|` 表示绝对值。集合描述优先使用冒号：

```latex
D^{+}=\{z\in\mathbb{C}:\Im z>0\}.
```

## 4. 导数与撇号

撇号属于符号名称的一部分，不表示求导。例如 `z'` 表示与 `z` 不同的新符号。

导数统一写成下标：

```latex
u_{x},\qquad u_{xx},\qquad u_{xt},\qquad s_{11,z}.
```

需要分式形式时统一使用偏导符号：

```latex
\frac{\partial f}{\partial x},\qquad
\frac{\partial^{2}f}{\partial x^{2}},\qquad
\frac{\partial^{2}f}{\partial x\partial t}.
```

转换器分别生成 `u_(x)` 和 `pd(f)/pd(x)` 一类 Typst 表达式。禁止使用 `u'`、`\frac{df}{dx}` 或 `\frac{\rmd f}{\rmd x}` 表示本项目中的导数。

多重指标微分可写为 `\partial_{\beta}f`。

## 5. 常数、微元与算符

以下语义命令必须统一使用：

| 语义 | LaTeX |
| --- | --- |
| 自然常数 | `\rme` |
| 虚数单位 | `\rmi` |
| 积分微元 | `\rmd` |
| 迹 | `\tr` |
| 留数 | `\Res` |
| 对角算符 | `\diag` |
| 实部、虚部 | `\Re`、`\Im` |
| 行列式 | `\det` |

示例：

```latex
\rme^{2\rmi\theta},\qquad
\int_{\mathbb{R}} f(x)\rmd x,\qquad
\tr(A),\qquad \Res_{z=z_{0}}f(z).
```

`\rmd` 已负责微元前的正确间距，不应额外添加 `\,`。重复使用的自定义算符应通过 `\DeclareMathOperator` 定义；禁止在正文中反复使用 `\mathrm{}` 拼接算符。

## 6. 函数、逗号与括号

函数参数和坐标中的逗号直接写出，逗号后不在源码中人为填充数学空格：

```latex
f(x,t),\qquad q(x,0),\qquad (x,t,z)\in\mathbb{R}^{3}.
```

转换后的 Typst 源码允许直接使用 `f(x, t)`。禁止写成 `f(x\,t)` 或通过 `\quad` 模拟逗号间距。

普通括号直接使用 `(...)`。仅当内容高度需要时使用 `\left...\right`：

```latex
f(x),\qquad
\left(\int_{a}^{b}f(x)\rmd x\right)^{2}.
```

已知固定尺寸时，可使用 `\bigl...\bigr`、`\Bigl...\Bigr`。左右定界符必须成对出现；端点代入是唯一允许使用 `\left.` 空定界符的常见情形。

## 7. 分式、乘法与常用关系

简单原子比值可以直接写成 `x/y`；复杂结构使用 `\frac`：

```latex
x/y,
\qquad
\frac{z-z_{1}}{z-z_{1}^{*}}.
```

标量乘法优先使用并置。可能产生歧义时使用 `\cdot`；笛卡尔积或向量叉积使用 `\times`。禁止使用普通字符 `*` 表示乘法。

关系和箭头使用标准语义命令：

| LaTeX | Typst 目标 |
| --- | --- |
| `\to` | `->` |
| `\implies` | `==>` |
| `\Longleftarrow` | `<==` |
| `\iff` | `<=>` |
| `\leq`、`\geq`、`\neq` | `<=`、`>=`、`!=` |
| `\pm`、`\mp` | `pm`、`mp` |

`\sim` 是关系符；它与表示重音的 `\tilde{...}` 不得混用。

## 8. 集合、求和与标准函数

数集使用 `\mathbb{R}`、`\mathbb{C}`、`\mathbb{Z}`。普通花体对象使用 `\mathcal{S}`。

集合运算使用 `\cup`、`\cap`、`\setminus`。求和必须使用 `\sum`；大写希腊字母 `\Sigma` 只表示命名的集合、轮廓或矩阵，不得代替求和算符。

标准函数使用相应命令：

```latex
\exp(x),\quad \ln(x),\quad \sin(x),\quad
\max_{x\in D}f(x),\quad \lim_{x\to\infty}f(x).
```

自定义多字母标识符若是算符，应使用 `\operatorname{...}` 或项目级命令；若是若干变量的乘积，则分别书写。

## 9. 共轭、转置与逆

本项目采用：

```latex
z^{*}          % 标量复共轭
A^{T}          % 转置
A^{\dagger}   % Hermitian 共轭
A^{-1}         % 逆
```

同一对象不得在 `z^{*}`、`\bar{z}`、`\overline{z}` 之间无理由切换。若某一章节因文献约定必须使用横线共轭，应在章节开头声明并保持一致。

## 10. 矩阵、分段函数与多行公式

矩阵使用 `pmatrix`、`bmatrix`、`vmatrix` 等语义环境。零元素必须显式写成 `0`，不得用空单元暗示零：

```latex
\begin{pmatrix}
    0 & q \\
    -q^{*} & 0
\end{pmatrix}
```

行列式优先写成 `\det(A)`；只有需要展示元素展开时才使用 `vmatrix`。

多行推导使用 `align`，并将 `&` 放在主要关系符之前：

```latex
\begin{align}
    f(x) & = g(x)+h(x), \\
         & = k(x).
\end{align}
```

不使用 `eqnarray`、`$$...$$` 或手工空格对齐。分段函数使用 `cases`；各行内部不添加仅用于排版停顿的逗号，整条公式的终止标点放在 `cases` 之后。

## 11. 公式环境、标点与引用

行内公式使用 `$...$`，定界符内不留首尾空格：

```latex
设 $x\in\mathbb{R}$，则……
```

行间公式根据结构选用 `equation`、`align`、`gather` 或 `multline`。仅当公式需要引用或后文讨论时编号。公式是句子的一部分，末尾应有逗号或句号。

标签是稳定接口：已有标签必须保持原始拼写、大小写和标点，尤其不得把 `AKNS`、`NLS`、`RH` 等专有缩写改成小写。公式引用统一使用 `\eqref`；章节、定理、命题和问题等非公式对象使用正文名称配合 `\ref`。本项目不使用 `cleveref`。

## 12. 转换器不接受的写法

以下写法即使能够由 LaTeX 编译，也不得进入规范源码：

- 使用 `\,`、`\!`、`\hspace` 等命令修补普通公式布局；
- 用 `|A|` 表示行列式，或让转换器根据变量名猜测竖线含义；
- 用撇号表示导数；
- 省略上下标大括号或先写上标；
- 用 `\Sigma` 代替 `\sum`；
- 使用未登记的自定义数学宏；
- 通过 `\def`、活动字符或宏展开动态生成公式结构；
- 使用空矩阵单元表示零；
- 用粗体、文本或人工间距模拟数学算符。

## 13. 提交前检查

每次修改数学内容后至少执行：

```powershell
latexmk -xelatex RH.tex
python typst/tools/tex_to_typst.py convert
python typst/tools/tex_to_typst.py check
python typst/tools/audit_math.py
typst compile --root . typst/main.typ typst/RH-typst.pdf
```

同时确认：

- LaTeX 与 Typst 均无编译错误；
- 数学保真审计通过；
- 没有新增 `tex-inline`、`tex-block` 或 MiTeX 包装；
- 生成结果没有遗留 `parallel ... parallel`、错误的 `abs(A)` 或无法辨认的上下标；
- 长公式、矩阵、范数和分段函数已经人工抽查。
