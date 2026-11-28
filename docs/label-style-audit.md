# 标签、样式与交叉引用审计（全书）

- 审计基线：`git HEAD`（`content/Ch0–Ch5`、`figure/ch5-discrete-spectrum.typ`、`styles/*.typ`、`RH.typ`）。
- 工具链：Typst 0.15.0；正则盘点脚本（定义 / `@` / `#ref` / `#link`）+ `typst compile`（PDF 与 HTML 导出）+ 计数器探针（在临时副本中读取 theorion richer-counter 的实际值）。
- **重要提示**：审计期间 `content/Ch1`、`content/Ch2` 正被并行改写，工作树标签数已由 227 增至 251（新增 24 个，见 §2.5）。本报告的行号、引用计数、映射表全部以 **HEAD** 为准；执行改名时请**按标签名匹配**，不要按行号。HEAD 全量编译为 **0 error / 0 warning**。
- **主分支合并说明**：按作者要求，`main` 的 `content/Ch1-pre-knowledges.typ` 保留手动版本；本报告第 1 章的改名建议未在主分支执行，Ch1 标签仍为原命名。第 2–5 章与附录的映射已执行。

## 1. 总览

| 指标 | 数值 | 说明 |
|---|---:|---|
| 标签定义 | 227 | 6 个章文件；distinct = 227 |
| 重复定义 | 0 | 同一名字未被定义两次 |
| 引用记录 | 280 | 275 处标签引用（269 `@` + 5 `#ref` + 1 `#link`）+ 5 处文献引用 |
| 悬空引用 | **0** | 全量编译通过；14 处带尾标点的标签引用（`@label.`/`@label:`）均被 Typst 正确剥离（§6.1） |
| 未被引用 | 61 | 见映射表“引用”列为 0 者 |
| 仅 1 处引用 | 110 | 单点引用，多为推导链中间式 |
| ≥2 处引用 | 56 | 核心定义/定理/跳跃条件 |
| 被引用标签数 | 166 | 166 + 61 = 227 |
| 硬编码编号 | 0 | 正文未出现 `(2.3.4)`、`定理 3.1` 之类手写编号，全部走引用 |

类型分布（按名字第二段统计，人工校正前缀错误者）：公式 210、定理 9、节 2、定义 1、引理 1、命题 1、图 1、问题 1、章 1。
其中 12 个定理/命题/公式标签使用旧式 `namespace:name`（`thm:`、`eq:`、`prop:`），2 个带重复章前缀（`ch1-ch1-eq-*`），1 个无章前缀（`symmetry-reverse-x`），1 个类型词与对象不符（`ch3-question-*` 实为 `#problem`）。

按章统计：

| 章 | 标签数 | 引用数 | 未引用 | 仅 1 次 | 主要问题 |
|---|---:|---:|---:|---:|---|
| Ch1 预备知识 | 19 | 16 | 6 | 11 | `ch1-ch1-eq-*` 重复前缀；三条件命名不一致 |
| Ch2 零边界 NLS | 44 | 74 | 1 | 27 | 5 个拼写错误标签（4 类）；3 个标签名实不符；`mu` 实为 Jost 矩阵 |
| Ch3 非局部 NLS | 27 | 50 | 8 | 7 | 旧式 `thm:` 命名空间；无前缀标签；过泛的 `beta/gamma` |
| Ch4 3×3 逆时空 | 55 | 54 | 19 | 24 | 9 个旧式标签；`inverse/reverse` 混用；重复定义的伴随方程 |
| Ch5 非零边界 NLS | 82 | 81 | 27 | 41 | `mu` 命名贯穿全章；大量 `-est`/`-col`/`-minus` 缩写不可读 |

命名决策汇总（227 行映射表，§3）：

| 决策 | 数量 |
|---|---:|
| 必须改名（拼写/前缀/命名空间/类型不符/重名） | 39 |
| 建议改名（可读性、大小写、词序统一） | 153 |
| 保持不动（已符合规范，含被引用者） | 34 |
| 合并（同一方程重复定义） | 1 |

### 1.1 未被引用的标签（61 个）

按章列出（括号内为 HEAD 行号）；这些标签本身未必错，只是当前正文没有 `@`/`#ref` 指向它们。保留/删除建议见 §4.3。

- **Ch1（6）**：`ch1-thm-Abel` (Ch1:14)、`ch1-thm-Morera` (Ch1:28)、`ch1-def-Gronwall` (Ch1:45)、`ch1-thm-Painleve` (Ch1:57)、`ch1-eq-RH-analytical-condition` (Ch1:163)、`ch1-lem-commuting-matrices` (Ch1:246)
- **Ch2（1）**：`ch2-eq-Voltarra-mu-2` (Ch2:148)
- **Ch3（8）**：`symmetry-reverse-x` (Ch3:116)、`thm:NLS-inverse-t` (Ch3:139)、`thm:NLS-inverse-x-t` (Ch3:161)、`ch3-eq-reverse-x-t-NLS-eigenvector` (Ch3:174)、`ch3-eq-one-soliton-reverse-t-NLS` (Ch3:255)、`ch3-eq-one-soliton-reverse-x-t-NLS` (Ch3:263)、`ch3-eq-beta` (Ch3:271)、`ch3-eq-gamma` (Ch3:274)
- **Ch4（19）**：`ch4-eq-AKNS-Lax-Pair-t` (Ch4:13)、`ch4-eq-reduction-local` (Ch4:35)、`ch4-eq-reduction-reverse-t` (Ch4:39)、`ch4-eq-reduction-q2` (Ch4:48)、`ch4-eq-H-minus-first` (Ch4:254)、`ch4-eq-RHP-P-minus` (Ch4:277)、`ch4-eq-J-symmetry` (Ch4:286)、`ch4-eq-det-P-s` (Ch4:323)、`ch4-eq-Gamma-N` (Ch4:379)、`ch4-eq-Q-from-P1` (Ch4:422)、`ch4-eq-NLS-solution-q` (Ch4:455)、`ch4-eq-reverse-x-Lax-adjoint` (Ch4:475)、`ch4-eq-reverse-x-discrete-spectrum-relation-1` (Ch4:611)、`ch4-thm:inverse-space` (Ch4:741)、`eq:large-x-asymptotics-of-reverse-x-3d-NLS-eigenfunction` (Ch4:760)、`eq:large-x-asymptotics-of-reverse-x-3d-NLS-adjoint-eigenfunction` (Ch4:767)、`ch4-thm:inverse-time` (Ch4:790)、`eq:3-NLS-reverse-x-t-eigenvector-symmetry` (Ch4:816)、`ch4-thm:inverse-space-time` (Ch4:818)
- **Ch5（27）**：`ch5-eq-nls-gauge` (Ch5:76)、`ch5-eq-lax-alpha` (Ch5:117)、`ch5-eq-bc-alpha` (Ch5:121)、`ch5-eq-k-polar` (Ch5:152)、`ch5-eq-lax-diag` (Ch5:285)、`ch5-eq-mu-lax-x` (Ch5:295)、`ch5-eq-mu-lax-t` (Ch5:296)、`ch5-eq-scatter-phi` (Ch5:331)、`ch5-eq-volterra-est-ceps` (Ch5:371)、`ch5-eq-volterra-est-diag` (Ch5:374)、`ch5-eq-sym-mu3` (Ch5:479)、`ch5-eq-sym-mu4` (Ch5:480)、`ch5-eq-sym-id` (Ch5:486)、`ch5-eq-sym-ode-conj` (Ch5:488)、`ch5-eq-sym-ode2` (Ch5:490)、`ch5-eq-sym-asymp` (Ch5:492)、`ch5-eq-sym-mu` (Ch5:494)、`ch5-eq-mu-z0` (Ch5:506)、`ch5-eq-mu-exp` (Ch5:519)、`ch5-eq-M-col1` (Ch5:571)、`ch5-eq-mu22-mu11` (Ch5:618)、`ch5-eq-beta-jump` (Ch5:691)、`ch5-eq-beta-plemelj` (Ch5:695)、`ch5-eq-trace-s22` (Ch5:702)、`ch5-eq-mu-12-sol` (Ch5:723)、`ch5-eq-mu-11-sol` (Ch5:724)、`ch5-eq-q` (Ch5:726)

仅 1 处引用的 110 个标签不逐一列出，可在 §3 映射表按“引用 = 1”筛选；其中不少是范围端点或成对引用的一半（如 `ch2-eq-RHP-2` 仅 1 次，而同组的 RHP-1/RHP-3 各 5 次）。



### 1.2 复现命令

```powershell
# 定义/引用盘点（在仓库根执行；结果用于 §1、§3）
Select-String content\*.typ -Pattern '<([A-Za-z0-9_][A-Za-z0-9_:.\-]*)>'
Select-String content\*.typ -Pattern '(?<![#\w])@([A-Za-z0-9_][A-Za-z0-9_:.\-]*)'

# 编译（HEAD 基线 0 error）
typst compile RH.typ docs/check.pdf --diagnostic-format short

# 引用渲染核对（得到每个 @ 的实际读法）
typst compile RH.typ book.html --format html --features html
```

## 2. 必须修复的问题（按优先级，文件:行）

> 行号 = HEAD。每条都给出“为什么必须改”，以及涉及的调用点（改名时必须同步）。

### 2.1 P0：会误导读者 / 污染检索的标签

1. **`ch2-eq-q` → `ch2-eq-soliton-determinant`**（Ch2:578）。
   名为 q，内容却是 `Σ c_k e^{λ_k-λ_j*}(M^{-1})_{jk} = -det R / det M` 的行列式恒等式；正文 Ch2:579 用 `@ch2-eq-q` 引出真正的 q 公式（Ch2:580，未加标签），读者会以为 (2.4.7) 就是 q。
2. **`ch2-eq-Focus-NLS-Lax-x-t-Asymptotic` → `ch2-eq-kernel-evolution`**（Ch2:488）。
   标签声称是“Lax 对 x/t 渐近”，实际是核向量演化 `P_{+,x}w_j+P_+w_{j,x}=0`；调用点 Ch2:497 的正文也写成“将 (2.4.2),(2.4.3) 代入 (2.4.1)”，进一步坐实名实不符。
3. **`ch2-eq-Focus-NLS-Lax-x-Asymptotic` / `-t-Asymptotic` → `ch2-eq-Jost-x` / `ch2-eq-Jost-t`**（Ch2:54、56）。
   两式是 Jost 矩阵 `J` 的 Lax 型方程，不是原 Lax 对；正文 Ch2:109 因此写成“Lax 对 (2.1.5),(2.1.6)”，属于把公式当 Lax 对引用（§6.3）。
4. **`ch4-eq-reverse-x-volterra` → `ch4-eq-Jost-total-differential`**（Ch4:212）。
   该式位于 §4.2“利用 RH 方法求解广义耦合 NLS 方程”，与逆空间（reverse-x）无关；调用点 Ch4:216、223 都据此称“全微分形式”，前缀严重误导。
5. **`ch3-eq-beta` / `ch3-eq-gamma` → `ch3-eq-soliton-phase-beta` / `-gamma`**（Ch3:271、274）。
   `beta/gamma` 在全书另有特征向量分量、Gamma 矩阵等含义，过泛；且两式是逆时空单孤子的相位参数。
6. **拼写错误标签**（会被复制进后续引用与检索）：
   - `ch2-eq-Voltarra-mu-1`（Ch2:145）、`ch2-eq-Voltarra-mu-2`（Ch2:148）；正文同错 Ch2:142“Voltarra 积分方程”（全书正确写法 Volterra 共 38 处）。
   - `ch2-eq-mu-asymptomatic`（Ch2:42）——asymptomatic（无症状）≠ asymptotic。
   - `ch2-eq-diffision-mu`（Ch2:63）——diffision ≠ differential。
   - `ch2-eq-Gamma-expRession`（Ch2:453）——驼峰拼写错误。

### 2.2 P0：命名空间 / 前缀 / 类型词错误（14 处）

| 旧标签 | 位置 | 问题 | 建议 |
|---|---|---|---|
| `thm:NLS-inverse-x` | Ch3:80 | 旧式 `namespace:name`，无章前缀 | `ch3-thm-NLS-inverse-x` |
| `thm:NLS-inverse-t` | Ch3:139 | 同上 | `ch3-thm-NLS-inverse-t` |
| `thm:NLS-inverse-x-t` | Ch3:161 | 同上；`-x-t` 应统一 `-xt` | `ch3-thm-NLS-inverse-xt` |
| `symmetry-reverse-x` | Ch3:116 | **无章前缀、无类型词**，孤立标签 | `ch3-eq-symmetry-reverse-x` |
| `ch3-question-RH-and-eigenvalue-problem` | Ch3:194 | 对象是 `#problem` 环境，`question` 不在方案内 | `ch3-prob-RH-eigenvalue-consistency` |
| `ch4-prop:reverse-x-P-symmetry` | Ch4:519 | 旧式 `prop:` | `ch4-prop-reverse-x-P-symmetry` |
| `ch4-thm:inverse-space` | Ch4:741 | 旧式 `thm:` | `ch4-thm-inverse-space` |
| `ch4-thm:inverse-time` | Ch4:790 | 同上 | `ch4-thm-inverse-t` |
| `ch4-thm:inverse-space-time` | Ch4:818 | 同上 | `ch4-thm-inverse-xt` |
| `eq:3-NLS-eigenvalue-problem` | Ch4:746 | 缺章前缀 | `ch4-eq-eigenvalue-problem` |
| `eq:3-NLS-adjoint-eigenvalue-problem` | Ch4:747 | 缺章前缀 | `ch4-eq-eigenvalue-adjoint` |
| `eq:3-NLS-reverse-x-t-eigenvector-symmetry` | Ch4:816 | 缺章前缀 | `ch4-eq-eigenvector-symmetry-xt` |
| `eq:large-x-asymptotics-of-reverse-x-3d-NLS-eigenfunction` | Ch4:760 | 缺章前缀 + 超长 | `ch4-eq-eigenfunction-asymptotic` |
| `eq:large-x-asymptotics-of-reverse-x-3d-NLS-adjoint-eigenfunction` | Ch4:767 | 同上 | `ch4-eq-eigenfunction-adjoint-asymptotic` |

另有 `ch1-ch1-eq-A-linear-system`（Ch1:262）、`ch1-ch1-eq-AB-linear-system`（Ch1:273）重复章前缀，改为 `ch1-eq-linear-system`、`ch1-eq-linear-system-xt`；调用点 Ch1:269、288。

### 2.3 P0：范围引用依赖“名字+编号顺序”，改名必须成组

`@ch2-eq-RHP-1 - @ch2-eq-RHP-3` 共出现 5 次（Ch2:324、328、347、350、367），渲染为 `(2.3.2) - (2.3.4)`。这三个标签是**唯一定义 RHP 三条件**的锚点，且 `RHP-2` 还被单独引用（Ch2:328“将方程 (2.3.3) 改写为”）。改名（若采纳 `RHP-analytic/jump/normalization`）必须**同时替换 5 处范围端点**，并保持三式在文档中的先后顺序不变。

### 2.4 P1：样式与编号（详见 §5）

1. **推论编号为四级**（实测 `1.2.5.1`）：`styles/theorems.typ:13–30` 的修正被注释，cosmos.fancy 的 `corollary` 使用 `inherited-from: theorem-counter`，比定理多继承一层。见 §5.3 补丁。
2. **图编号为全局 `图 1`**：`styles/book.typ` 未设置 `figure.numbering`，与公式/定理的三段编号不一致。见 §5.3 补丁。
3. **Ch3 前两个定义显示为 `定义 3.1`、`定义 3.2`**：`content/Ch3:7`、`:13` 位于章标题与首节之间，theorion 只继承到章号（实测计数器值 `(3, 1)`）。见 §5.3。
4. **公式“只给有标签的式子编号”靠计数器回滚**（`styles/book.typ:231–239`）：当前输出连续、可用，但 `counter(math.equation)` 在 `context`/`query` 中不可信；见 §5.3 风险说明。
5. **`styles/operator.typ` 的 4 类问题**与 **70 处 `op("Re"/"Im"/"Res")` 绕过**：见 §5.1–5.2。
6. **标点**：`Ch1:241`（`$...$，且`）、`Ch1:245`、`Ch1:251`（`$...$。`）全角标点与公式直接粘连，违反项目约定；另有 `Ch1:38、276、284` 与 `Ch3:8、10` 的全角逗号/句号与全书半角风格不一致（抽样）。
7. **文献**：`reference.bib` 中 `NightPhysics`、`Wu2025ReverseSpaceManakov` 从未被引用；`Ch0:45` 引“A. Zee 所言”却未加 `@NightPhysics`；Ch4 逆空间约化疑似应引 `@Wu2025ReverseSpaceManakov`。`@icey` 不是误引用——它是 `Ch0:5` 的 `mailto:hi@icey.one` 字符串内容，仅会被粗心 grep 误报。

### 2.5 并行编辑新增标签的命名（工作树，供 lead 合并时统一）

工作树 Ch2 新增 24 个标签，已出现三类新偏差，建议在合并前就地改正：

- 拼写错误被复制：`ch2-eq-Voltarra-mu-plus`（应 `Volterra`）。
- 新类型未登记：`ch2-rem-*`（4 个 `#remark`）、`ch2-tab-analyticity`（表格）。建议方案正式纳入 `rem`、`tab`，或这些环境不加标签。
- 命名与既有对象撞词：`ch2-eq-J-symmetry` 与 Ch4 的 `ch4-eq-J-symmetry` 同名不同义；`ch2-eq-P-def`、`ch2-eq-jump-G`、`ch2-eq-M-soliton` 过短，建议按 `<对象>-<限定>` 补全（如 `ch2-eq-RHP-jump-matrix`）。


## 3. 统一命名方案与完整 old→new 映射（227 行）

### 3.1 命名规则

**形式**：`<chN>-<type>-<name>`，N = 1…5。

**类型词（type）**：

| type | 对象 | 备注 |
|---|---|---|
| `eq` | 公式（含定义/定理内部的展示式） | 最常用 |
| `thm` | `#theorem` | |
| `lem` | `#lemma` | |
| `def` | `#definition` | |
| `prop` | `#proposition` | |
| `cor` | `#corollary` | 当前无标签，预留 |
| `sec` | 1–4 级标题 | 4 级标题也归入 sec |
| `chap` | 章标题（新增） | 仅 `ch2-ZC-NLS` 一个 |
| `fig` | `#figure` | |
| `prob` | `#problem`（新增） | 替换原 `question` |
| `rem` | `#remark`（新增，按需） | 工作树已出现 `ch2-rem-*` |
| `tab` | `#table`（新增，按需） | 工作树已出现 `ch2-tab-*` |

**name 的写法**：
1. 用连字符连接，全小写；**例外**：专有名词（Jost、Volterra、Neumann、Plemelj、Abel、Morera、Painleve、Cauchy、Lax、Gamma、Hermitian）与公认缩写（NLS、RH、RHP、ZC、AKNS、GL）保留大写。
2. **禁止驼峰**（`expRession`）、**禁止多词大写**（`Matrix`、`Asymptotic`、`Condition`、`Focus`、`Orig`、`Pair`）、**禁止冗余词**（`condition`、`matrix`、`components`、`simple`）。
3. 词序统一为「对象 → 限定 → 细节」：
   - `ch3-eq-NLS-reverse-x`（而不是 `reverse-x-NLS`）
   - `ch3-eq-eigenfunction-adjoint-asymptotic`（而不是 `large-x-asymptotics-of-…`）
   - `ch5-eq-RHP-jump-column-1`（而不是 `M-col1`）
4. 方向统一 `reverse-x` / `reverse-t` / `reverse-xt`；**弃用** `inverse-*` 与 `-x-t` 两种写法。
5. 序号后缀 `-1/-2/-3` 只用于真正有序、需要成组引用的公式组（RHP 三条件、Volterra 两列、对称性四式），且组内语义一致。
6. 标签名**不得以** `.` `:` `,` `;` 结尾（§6.1 实测：定义保留标点、引用剥离标点，二者不对称）。
7. 不追求“每个公式都有标签”：只给被引用者或结构锚点加标签。

**决策图例**：

- **必须改名**：拼写错误、重复章前缀、命名空间式（`thm:`/`eq:`/`prop:`）、类型词与对象不符、名实不符、过泛到会歧义。
- **建议改名**：可读性、大小写、词序统一（不阻塞本轮，可与后续排版调整合并）。
- **保持**：已符合规则（含当前未被引用、但作为结构锚点保留者）。
- **合并**：同一方程被重复定义，保留其一。

### 3.2 完整映射表（227 行）

> 列说明：位置 = git HEAD 行号；引用 = 对该标签的 `@`/`#ref` 次数；新标签为“—”表示保持原名。合并行的新名与 `ch4-eq-Lax-adjoint` 共用（见 §4.2）。


### 第 1 章（19 个）

| # | 旧标签 | 位置（HEAD） | 引用 | 决策 | 新标签 | 说明 |
|---:|---|---|---:|---|---|---|
| 1 | `ch1-thm-Abel` | Ch1:14 | 0 | 保持 | — | 已符合规范（专有名词大写）；未被引用，作为稳定锚点保留 |
| 2 | `ch1-thm-Morera` | Ch1:28 | 0 | 保持 | — | 已符合规范；未被引用 |
| 3 | `ch1-def-Gronwall` | Ch1:45 | 0 | 保持 | — | 已符合规范；未被引用 |
| 4 | `ch1-thm-Painleve` | Ch1:57 | 0 | 保持 | — | 已符合规范；未被引用 |
| 5 | `ch1-eq-Plemelj-1` | Ch1:101 | 1 | 保持 | — | 已符合规范且被引用 |
| 6 | `ch1-eq-Plemelj-2` | Ch1:102 | 1 | 保持 | — | 已符合规范且被引用 |
| 7 | `ch1-eq-arc-Plemelj-1` | Ch1:131 | 1 | 建议改名 | `ch1-eq-Plemelj-corner-1` | "arc" 不达意（正文称角点公式），且与 Plemelj-1/2 语序不一致 |
| 8 | `ch1-eq-arc-Plemelj-2` | Ch1:135 | 1 | 建议改名 | `ch1-eq-Plemelj-corner-2` | 同上 |
| 9 | `ch1-eq-RH-analytical-condition` | Ch1:163 | 0 | 必须改名 | `ch1-eq-RH-analytic` | 三条件命名不统一（analytical vs jump vs asymptotic），Matrix 大写、condition 冗余 |
| 10 | `ch1-eq-RH-Matrix-jump-condition` | Ch1:164 | 1 | 必须改名 | `ch1-eq-RH-jump` | Matrix 大写、condition 冗余，与 analytic/asymptotic 对齐 |
| 11 | `ch1-eq-RH-Matrix-asymptotic-condition` | Ch1:165 | 1 | 必须改名 | `ch1-eq-RH-asymptotic` | 同上 |
| 12 | `ch1-eq-Cauchy-projection` | Ch1:176 | 1 | 保持 | — | 已符合规范且被引用 |
| 13 | `ch1-eq-Cauchy-projection-operator` | Ch1:178 | 1 | 建议改名 | `ch1-eq-Cauchy-operator` | 内容定义 C_w，name 中 projection-operator 易与 C_± 混淆 |
| 14 | `ch1-eq-RH-singular-integral` | Ch1:183 | 3 | 保持 | — | 已符合规范且被引用（3 处） |
| 15 | `ch1-eq-RH-singular-integral-matrix` | Ch1:187 | 1 | 建议改名 | `ch1-eq-RH-solution-matrix` | 内容为 M(z) 重构公式，原名易被误读为"奇异积分矩阵" |
| 16 | `ch1-eq-RH-solution` | Ch1:218 | 1 | 保持 | — | 已符合规范且被引用 |
| 17 | `ch1-lem-commuting-matrices` | Ch1:246 | 0 | 保持 | — | 已符合规范；未被引用 |
| 18 | `ch1-ch1-eq-A-linear-system` | Ch1:262 | 1 | 必须改名 | `ch1-eq-linear-system` | 重复章前缀 ch1-ch1；A 大写 |
| 19 | `ch1-ch1-eq-AB-linear-system` | Ch1:273 | 2 | 必须改名 | `ch1-eq-linear-system-xt` | 重复章前缀；用 -xt 表示含 t 的方程组 |

### 第 2 章（44 个）

| # | 旧标签 | 位置（HEAD） | 引用 | 决策 | 新标签 | 说明 |
|---:|---|---|---:|---|---|---|
| 20 | `ch2-ZC-NLS` | Ch2:3 | 1 | 必须改名 | `ch2-chap-ZC-NLS` | 章标题缺类型词；建议方案新增 chap 类型 |
| 21 | `ch2-eq-Focus-NLS` | Ch2:20 | 1 | 建议改名 | `ch2-eq-NLS` | Focus 冗余且大写，与章内其余 NLS 公式不统一 |
| 22 | `ch2-eq-Focus-NLS-Lax-x` | Ch2:24 | 2 | 建议改名 | `ch2-eq-NLS-Lax-x` | 同上 |
| 23 | `ch2-eq-Focus-NLS-Lax-t` | Ch2:25 | 2 | 建议改名 | `ch2-eq-NLS-Lax-t` | 同上 |
| 24 | `ch2-eq-mu-asymptomatic` | Ch2:42 | 1 | 必须改名 | `ch2-eq-Jost-normalization` | 拼写错误 asymptomatic；mu 实指 Jost 矩阵 J |
| 25 | `ch2-eq-Focus-NLS-Lax-x-Asymptotic` | Ch2:54 | 5 | 必须改名 | `ch2-eq-Jost-x` | 驼峰后缀；内容为 J 的 x 方程，非 Lax 对（正文却称"Lax 对"） |
| 26 | `ch2-eq-Focus-NLS-Lax-t-Asymptotic` | Ch2:56 | 3 | 必须改名 | `ch2-eq-Jost-t` | 同上 |
| 27 | `ch2-eq-diffision-mu` | Ch2:63 | 2 | 必须改名 | `ch2-eq-Jost-total-differential` | 拼写错误 diffision |
| 28 | `ch2-eq-mu-Taylor` | Ch2:68 | 2 | 建议改名 | `ch2-eq-Jost-taylor` | mu→Jost |
| 29 | `ch2-eq-mu-Taylor-t-z` | Ch2:91 | 1 | 建议改名 | `ch2-eq-Jost-leading-order` | 名称 t-z 不描述内容（逐阶比较得 J_x^(0)=0） |
| 30 | `ch2-sec-analytic-symmetry` | Ch2:105 | 1 | 保持 | — | 已符合规范且被引用 |
| 31 | `ch2-eq-integral-mu` | Ch2:112 | 1 | 建议改名 | `ch2-eq-Jost-volterra` | 内容为 J± 的 Volterra 积分方程 |
| 32 | `ch2-eq-eig-mu-relationship` | Ch2:129 | 4 | 建议改名 | `ch2-eq-Jost-scattering-relation` | eig 语义不明；实为 J_- = J_+ Ê S |
| 33 | `ch2-eq-mu-det` | Ch2:135 | 1 | 建议改名 | `ch2-eq-Jost-determinant` | mu→Jost |
| 34 | `ch2-eq-mu-1-matrix` | Ch2:141 | 1 | 建议改名 | `ch2-eq-Jost-columns` | 原名不可读；内容为 J_- 的列分解 |
| 35 | `ch2-eq-Voltarra-mu-1` | Ch2:145 | 3 | 必须改名 | `ch2-eq-Volterra-minus-1` | 拼写错误 Voltarra（∈ 正文与标签共 7 处） |
| 36 | `ch2-eq-Voltarra-mu-2` | Ch2:148 | 0 | 必须改名 | `ch2-eq-Volterra-minus-2` | 同上 |
| 37 | `ch2-eq-Neumann-series-mu-1-plus` | Ch2:170 | 1 | 建议改名 | `ch2-eq-Neumann-series` | 冗余后缀，且 mu 误用 |
| 38 | `ch2-eq-Neumann-series-coefficient` | Ch2:178 | 2 | 建议改名 | `ch2-eq-Neumann-coefficient` | 去冗余 series |
| 39 | `ch2-eq-Neumann-series-coefficient-identity` | Ch2:183 | 1 | 建议改名 | `ch2-eq-Neumann-identity` | 去冗余 series/coefficient |
| 40 | `ch2-eq-Recurrence-relation` | Ch2:187 | 1 | 建议改名 | `ch2-eq-Neumann-estimate` | 内容为 c_n 的递推估计 |
| 41 | `ch2-eq-mu-1-2-inverse-matrix` | Ch2:228 | 1 | 建议改名 | `ch2-eq-Jost-inverse` | 原名不可读 |
| 42 | `ch2-eq-mu-diff-x` | Ch2:244 | 1 | 建议改名 | `ch2-eq-Jost-x-derivative` | mu→Jost |
| 43 | `ch2-eq-mu-Hermitian-asymptotic` | Ch2:256 | 2 | 建议改名 | `ch2-eq-Jost-hermitian-asymptotic` | mu→Jost |
| 44 | `ch2-eq-S-symmetry` | Ch2:264 | 1 | 建议改名 | `ch2-eq-scattering-symmetry` | S 大写；补全 scattering |
| 45 | `ch2-eq-P-symmetry` | Ch2:284 | 1 | 建议改名 | `ch2-eq-RHP-symmetry` | P± 是 RH 解，归入 RHP 语义 |
| 46 | `ch2-eq-RHP-1` | Ch2:297 | 5 | 建议改名 | `ch2-eq-RHP-analytic` | 编号后缀不表意，且与 Ch1/Ch4 的语义命名不一致 |
| 47 | `ch2-eq-RHP-2` | Ch2:298 | 1 | 建议改名 | `ch2-eq-RHP-jump` | 同上 |
| 48 | `ch2-eq-RHP-3` | Ch2:299 | 5 | 建议改名 | `ch2-eq-RHP-normalization` | 同上 |
| 49 | `ch2-eq-RHP-regular` | Ch2:327 | 1 | 保持 | — | 已符合规范且被引用 |
| 50 | `ch2-eq-RHP-singular` | Ch2:342 | 4 | 保持 | — | 已符合规范且被引用（4 处） |
| 51 | `ch2-eq-RHP-singular-Hermitian` | Ch2:344 | 1 | 建议改名 | `ch2-eq-RHP-kernel-adjoint` | Hermitian 描述的是取共轭转置后的核条件 |
| 52 | `ch2-eq-RHP-decomposition` | Ch2:351 | 2 | 保持 | — | 已符合规范且被引用 |
| 53 | `ch2-eq-Gamma` | Ch2:355 | 2 | 保持 | — | 已符合规范且被引用 |
| 54 | `ch2-eq-Gamma-j` | Ch2:431 | 1 | 建议改名 | `ch2-eq-Gamma-single` | j 不表意（单个极点因子） |
| 55 | `ch2-eq-Gamma-composition` | Ch2:446 | 1 | 保持 | — | 已符合规范且被引用 |
| 56 | `ch2-eq-Gamma-expRession` | Ch2:453 | 2 | 必须改名 | `ch2-eq-Gamma-sum` | 驼峰拼写错误 expRession |
| 57 | `ch2-eq-Focus-NLS-Lax-x-t-Asymptotic` | Ch2:488 | 1 | 必须改名 | `ch2-eq-kernel-evolution` | 名称与内容完全不符：实为核向量 w_j 的 x/t 演化 |
| 58 | `ch2-eq-P-x` | Ch2:494 | 1 | 建议改名 | `ch2-eq-RHP-P-plus-x` | P_x 指 P_+ 的 x 导数，需消歧 |
| 59 | `ch2-eq-P-t` | Ch2:496 | 1 | 建议改名 | `ch2-eq-RHP-P-plus-t` | 同上 |
| 60 | `ch2-eq-Gamma-Asymptotic` | Ch2:531 | 1 | 建议改名 | `ch2-eq-Gamma-asymptotic` | 驼峰后缀 |
| 61 | `ch2-eq-P-plus-1` | Ch2:535 | 1 | 建议改名 | `ch2-eq-RHP-P1` | 与 P-plus-x/t 统一 |
| 62 | `ch2-eq-NLS-N-soliton` | Ch2:548 | 1 | 建议改名 | `ch2-eq-NLS-soliton` | N 冗余 |
| 63 | `ch2-eq-q` | Ch2:578 | 1 | 必须改名 | `ch2-eq-soliton-determinant` | 名为 q，实为 Σ…= -det R/det M 的行列式恒等式 |

### 第 3 章（27 个）

| # | 旧标签 | 位置（HEAD） | 引用 | 决策 | 新标签 | 说明 |
|---:|---|---|---:|---|---|---|
| 64 | `ch3-eq-coupled-NLS` | Ch3:20 | 6 | 保持 | — | 已符合规范且被引用（6 处） |
| 65 | `ch3-eq-local-NLS-reduction` | Ch3:22 | 1 | 建议改名 | `ch3-eq-reduction-local` | "约化"统一作前缀（reduction-*），与 Ch4 对齐 |
| 66 | `ch3-eq-reverse-x-NLS-reduction` | Ch3:23 | 2 | 建议改名 | `ch3-eq-reduction-reverse-x` | 同上 |
| 67 | `ch3-eq-reverse-t-NLS-reduction` | Ch3:24 | 1 | 建议改名 | `ch3-eq-reduction-reverse-t` | 同上 |
| 68 | `ch3-eq-reverse-x-t-NLS-reduction` | Ch3:25 | 2 | 建议改名 | `ch3-eq-reduction-reverse-xt` | 同上；-x-t 统一为 -xt |
| 69 | `ch3-eq-local-NLS` | Ch3:27 | 1 | 建议改名 | `ch3-eq-NLS-local` | 对象在前、限定词在后 |
| 70 | `ch3-eq-reverse-x-NLS` | Ch3:29 | 4 | 建议改名 | `ch3-eq-NLS-reverse-x` | 同上 |
| 71 | `ch3-eq-reverse-t-NLS` | Ch3:31 | 3 | 建议改名 | `ch3-eq-NLS-reverse-t` | 同上 |
| 72 | `ch3-eq-reverse-x-t-NLS` | Ch3:33 | 4 | 建议改名 | `ch3-eq-NLS-reverse-xt` | 同上 |
| 73 | `ch3-eq-soliton-coupled-NLS` | Ch3:46 | 2 | 建议改名 | `ch3-eq-NLS-coupled-soliton` | 词序混乱 |
| 74 | `thm:NLS-inverse-x` | Ch3:80 | 2 | 必须改名 | `ch3-thm-NLS-inverse-x` | 使用旧式 namespace:name，缺章前缀与类型词 |
| 75 | `ch3-eq-reverse-x-NLS-eigenvalue` | Ch3:87 | 7 | 建议改名 | `ch3-eq-eigenvalue-problem` | 该谱问题与 reverse-x 无关（一般谱问题），前缀误导 |
| 76 | `ch3-eq-reverse-x-NLS-adjoint-eigenvalue` | Ch3:88 | 5 | 建议改名 | `ch3-eq-eigenvalue-adjoint` | 同上 |
| 77 | `ch3-eq-large-x-asymptotics-of-reverse-x-NLS-eigenfunction` | Ch3:98 | 3 | 建议改名 | `ch3-eq-eigenfunction-asymptotic` | 超长且含 of-，建议极限情形按 <对象>-<限定> 命名 |
| 78 | `ch3-eq-large-x-asymptotics-of-reverse-x-NLS-adjoint-eigenfunction` | Ch3:102 | 1 | 建议改名 | `ch3-eq-eigenfunction-adjoint-asymptotic` | 同上 |
| 79 | `symmetry-reverse-x` | Ch3:116 | 0 | 必须改名 | `ch3-eq-symmetry-reverse-x` | 缺章前缀与类型词，孤立标签 |
| 80 | `ch3-eq-reverse-x-NLS-eigenvector` | Ch3:122 | 1 | 建议改名 | `ch3-eq-eigenvector-symmetry` | 内容为特征向量的对称关系 |
| 81 | `thm:NLS-inverse-t` | Ch3:139 | 0 | 必须改名 | `ch3-thm-NLS-inverse-t` | 旧式 namespace |
| 82 | `thm:NLS-inverse-x-t` | Ch3:161 | 0 | 必须改名 | `ch3-thm-NLS-inverse-xt` | 旧式 namespace；-x-t 统一 -xt |
| 83 | `ch3-eq-reverse-x-t-NLS-eigenvector` | Ch3:174 | 0 | 建议改名 | `ch3-eq-eigenvector-symmetry-xt` | 内容为 (ζ,Y) 在逆时空下的对称变换，不是"特征向量" |
| 84 | `ch3-question-RH-and-eigenvalue-problem` | Ch3:194 | 3 | 必须改名 | `ch3-prob-RH-eigenvalue-consistency` | 对象是 #problem 环境，类型词 question 不在方案内；建议新增 prob |
| 85 | `ch3-eq-reverse-x-phi-linear-combination` | Ch3:208 | 1 | 建议改名 | `ch3-eq-kernel-linear-combination` | phi 是 Jost 列解，kernel 更贴近 P^+v=0 |
| 86 | `ch3-eq-reverse-x-phi-linear-combination-2` | Ch3:220 | 1 | 建议改名 | `ch3-eq-kernel-linear-combination-2` | 同上 |
| 87 | `ch3-eq-one-soliton-reverse-t-NLS` | Ch3:255 | 0 | 建议改名 | `ch3-eq-soliton-reverse-t` | 词序统一（对象-限定） |
| 88 | `ch3-eq-one-soliton-reverse-x-t-NLS` | Ch3:263 | 0 | 建议改名 | `ch3-eq-soliton-reverse-xt` | 同上 |
| 89 | `ch3-eq-beta` | Ch3:271 | 0 | 必须改名 | `ch3-eq-soliton-phase-beta` | 过泛（beta 在全书多处出现），需限定为孤子相位参数 |
| 90 | `ch3-eq-gamma` | Ch3:274 | 0 | 必须改名 | `ch3-eq-soliton-phase-gamma` | 同上 |

### 第 4 章（55 个）

| # | 旧标签 | 位置（HEAD） | 引用 | 决策 | 新标签 | 说明 |
|---:|---|---|---:|---|---|---|
| 91 | `ch4-eq-AKNS-Lax-Pair-x` | Ch4:12 | 3 | 建议改名 | `ch4-eq-AKNS-Lax-x` | Pair 冗余、大写混乱 |
| 92 | `ch4-eq-AKNS-Lax-Pair-t` | Ch4:13 | 0 | 建议改名 | `ch4-eq-AKNS-Lax-t` | 同上 |
| 93 | `ch4-eq-4-component-AKNS-components` | Ch4:33 | 4 | 必须改名 | `ch4-eq-AKNS-components` | "4-component…components" 重复且不可读 |
| 94 | `ch4-eq-reduction-local` | Ch4:35 | 0 | 保持 | — | 已符合规范；未被引用（作为四种约化首项保留） |
| 95 | `ch4-eq-reduction-reverse-x` | Ch4:38 | 1 | 保持 | — | 已符合规范且被引用（范围端点） |
| 96 | `ch4-eq-reduction-reverse-t` | Ch4:39 | 0 | 保持 | — | 已符合规范；范围中间项 |
| 97 | `ch4-eq-reduction-reverse-x-t` | Ch4:40 | 1 | 建议改名 | `ch4-eq-reduction-reverse-xt` | -x-t 统一 -xt |
| 98 | `ch4-eq-reduction-q1` | Ch4:47 | 1 | 保持 | — | 与 q2/q3 成组，已被范围引用 |
| 99 | `ch4-eq-reduction-q2` | Ch4:48 | 0 | 保持 | — | 范围中间项 |
| 100 | `ch4-eq-reduction-q3` | Ch4:49 | 1 | 保持 | — | 范围端点 |
| 101 | `ch4-eq-Coupled-NLS-p` | Ch4:69 | 2 | 建议改名 | `ch4-eq-coupled-NLS-p` | 大小写统一 |
| 102 | `ch4-eq-Coupled-NLS-q` | Ch4:70 | 2 | 建议改名 | `ch4-eq-coupled-NLS-q` | 同上 |
| 103 | `ch4-eq-reduction-inverse-x-p` | Ch4:102 | 1 | 必须改名 | `ch4-eq-reduction-reverse-x-p` | inverse/reverse 混用，与 4.1.5 的 reverse-x 指同一约化 |
| 104 | `ch4-eq-reduction-inverse-x-q` | Ch4:105 | 1 | 必须改名 | `ch4-eq-reduction-reverse-x-q` | 同上 |
| 105 | `ch4-eq-reduction-inverse-t-p` | Ch4:134 | 1 | 必须改名 | `ch4-eq-reduction-reverse-t-p` | 同上 |
| 106 | `ch4-eq-reduction-inverse-t-q` | Ch4:135 | 1 | 必须改名 | `ch4-eq-reduction-reverse-t-q` | 同上 |
| 107 | `ch4-eq-reduction-inverse-xt-p` | Ch4:168 | 1 | 必须改名 | `ch4-eq-reduction-reverse-xt-p` | 同上 |
| 108 | `ch4-eq-reduction-inverse-xt-q` | Ch4:171 | 1 | 必须改名 | `ch4-eq-reduction-reverse-xt-q` | 同上 |
| 109 | `ch4-eq-Lax-mod-x` | Ch4:201 | 4 | 建议改名 | `ch4-eq-Jost-x` | "Lax-mod" 不表意；内容为 J 的 x 方程 |
| 110 | `ch4-eq-Lax-mod-t` | Ch4:203 | 1 | 建议改名 | `ch4-eq-Jost-t` | 同上 |
| 111 | `ch4-eq-reverse-x-volterra` | Ch4:212 | 2 | 必须改名 | `ch4-eq-Jost-total-differential` | 前缀严重误导：该式在 4.2 一般耦合 NLS 一节，与 reverse-x 无关 |
| 112 | `ch4-eq-volterra-J` | Ch4:228 | 1 | 建议改名 | `ch4-eq-Volterra-J-minus` | 明确 J_- |
| 113 | `ch4-eq-J-minus-Neumann-series` | Ch4:238 | 1 | 建议改名 | `ch4-eq-Neumann-series` | 去冗余 |
| 114 | `ch4-eq-H-minus-first` | Ch4:254 | 0 | 建议改名 | `ch4-eq-Volterra-uniqueness` | H-minus-first 不可读；实为唯一性证明中的 h |
| 115 | `ch4-eq-RHP-P1` | Ch4:265 | 2 | 建议改名 | `ch4-eq-RHP-P-plus` | P1 与 P_1^(+) 易混 |
| 116 | `ch4-eq-Lax-adjoint` | Ch4:269 | 1 | 建议改名 | `ch4-eq-Jost-adjoint` | 内容为伴随 Jost 方程 |
| 117 | `ch4-eq-RHP-P-minus` | Ch4:277 | 0 | 保持 | — | 已符合规范；未被引用 |
| 118 | `ch4-eq-J-symmetry` | Ch4:286 | 0 | 建议改名 | `ch4-eq-Jost-symmetry` | mu/J 统一；另建议给所在命题加标签 |
| 119 | `ch4-eq-det-P-s` | Ch4:323 | 0 | 建议改名 | `ch4-eq-RHP-determinant` | det P^+ = s_33，原名含混 |
| 120 | `ch4-eq-RHP-normalization` | Ch4:332 | 2 | 保持 | — | 已符合规范且被引用 |
| 121 | `ch4-eq-RHP-jump` | Ch4:334 | 1 | 保持 | — | 已符合规范且被引用 |
| 122 | `ch4-eq-RHP-kernel` | Ch4:373 | 2 | 保持 | — | 已符合规范且被引用 |
| 123 | `ch4-eq-Gamma-N` | Ch4:379 | 0 | 建议改名 | `ch4-eq-Gamma` | -N 冗余 |
| 124 | `ch4-eq-Gamma-kernel` | Ch4:383 | 1 | 保持 | — | 已符合规范且被引用 |
| 125 | `ch4-eq-Q-from-P1` | Ch4:422 | 0 | 建议改名 | `ch4-eq-potential-from-P1` | Q 是位势矩阵，写全更清楚 |
| 126 | `ch4-eq-RHP-nonreflection` | Ch4:430 | 1 | 建议改名 | `ch4-eq-RHP-reflectionless` | 用语统一（无反射 = reflectionless） |
| 127 | `ch4-eq-NLS-solution-q` | Ch4:455 | 0 | 建议改名 | `ch4-eq-soliton-p-q` | 内容同时给出 p 与 q |
| 128 | `ch4-eq-reverse-x-Lax-adjoint` | Ch4:475 | 0 | 合并 | `ch4-eq-Jost-adjoint` | 与 269 行 ch4-eq-Lax-adjoint 是同一方程，重复定义 |
| 129 | `ch4-eq-reverse-x-symmetry` | Ch4:491 | 1 | 建议改名 | `ch4-eq-reverse-x-Jost-symmetry` | 与 491 行 J/S 对称区分 |
| 130 | `ch4-prop:reverse-x-P-symmetry` | Ch4:519 | 1 | 必须改名 | `ch4-prop-reverse-x-P-symmetry` | 旧式 namespace（prop:） |
| 131 | `ch4-sec-reverse-x-discrete-spectrum-relation` | Ch4:591 | 1 | 建议改名 | `ch4-sec-discrete-spectrum-relation` | 所在小节已限定 reverse-x，前缀冗余 |
| 132 | `ch4-eq-reverse-x-discrete-spectrum-relation` | Ch4:606 | 2 | 建议改名 | `ch4-eq-discrete-spectrum-relation` | 同上 |
| 133 | `ch4-eq-reverse-x-discrete-spectrum-relation-1` | Ch4:611 | 0 | 建议改名 | `ch4-eq-discrete-spectrum-relation-1` | 同上 |
| 134 | `ch4-eq-reverse-x-phi-linear-combination` | Ch4:682 | 1 | 建议改名 | `ch4-eq-kernel-linear-combination` | 与 Ch3 同名对象保持同词 |
| 135 | `ch4-eq-reverse-x-phi-linear-combination-2` | Ch4:697 | 1 | 建议改名 | `ch4-eq-kernel-linear-combination-2` | 同上 |
| 136 | `ch4-thm:inverse-space` | Ch4:741 | 0 | 必须改名 | `ch4-thm-inverse-space` | 旧式 namespace |
| 137 | `eq:3-NLS-eigenvalue-problem` | Ch4:746 | 3 | 必须改名 | `ch4-eq-eigenvalue-problem` | 缺章前缀，namespace 式 |
| 138 | `eq:3-NLS-adjoint-eigenvalue-problem` | Ch4:747 | 2 | 必须改名 | `ch4-eq-eigenvalue-adjoint` | 同上 |
| 139 | `eq:large-x-asymptotics-of-reverse-x-3d-NLS-eigenfunction` | Ch4:760 | 0 | 必须改名 | `ch4-eq-eigenfunction-asymptotic` | 缺章前缀且超长 |
| 140 | `eq:large-x-asymptotics-of-reverse-x-3d-NLS-adjoint-eigenfunction` | Ch4:767 | 0 | 必须改名 | `ch4-eq-eigenfunction-adjoint-asymptotic` | 同上 |
| 141 | `ch4-eq-reverse-x-symmetry-relation` | Ch4:778 | 1 | 建议改名 | `ch4-eq-eigenvector-symmetry` | 内容为 hat Y 的对称关系 |
| 142 | `ch4-eq-reverse-x-symmetry-parameters` | Ch4:780 | 1 | 建议改名 | `ch4-eq-eigenvector-symmetry-parameters` | 同上 |
| 143 | `ch4-thm:inverse-time` | Ch4:790 | 0 | 必须改名 | `ch4-thm-inverse-t` | 旧式 namespace；与 Ch3 的 -t 统一 |
| 144 | `eq:3-NLS-reverse-x-t-eigenvector-symmetry` | Ch4:816 | 0 | 必须改名 | `ch4-eq-eigenvector-symmetry-xt` | 缺章前缀 |
| 145 | `ch4-thm:inverse-space-time` | Ch4:818 | 0 | 必须改名 | `ch4-thm-inverse-xt` | 旧式 namespace；-xt 统一 |

### 第 5 章（82 个）

| # | 旧标签 | 位置（HEAD） | 引用 | 决策 | 新标签 | 说明 |
|---:|---|---|---:|---|---|---|
| 146 | `ch5-eq-nls-orig` | Ch5:61 | 4 | 建议改名 | `ch5-eq-NLS` | orig 冗余 |
| 147 | `ch5-eq-lax-orig` | Ch5:67 | 2 | 建议改名 | `ch5-eq-Lax` | orig 冗余 |
| 148 | `ch5-eq-nls-gauge` | Ch5:76 | 0 | 建议改名 | `ch5-eq-NLS-gauged` | 该式是规范变换后的方程，gauge→gauged |
| 149 | `ch5-eq-bc-gauge` | Ch5:77 | 1 | 建议改名 | `ch5-eq-boundary-gauged` | bc 缩写不明 |
| 150 | `ch5-eq-lax-gauge` | Ch5:79 | 5 | 建议改名 | `ch5-eq-Lax-gauged` | 同上 |
| 151 | `ch5-eq-nls-alpha` | Ch5:93 | 1 | 建议改名 | `ch5-eq-NLS-scaled` | alpha 是参数名，不表对象 |
| 152 | `ch5-eq-lax-alpha` | Ch5:117 | 0 | 建议改名 | `ch5-eq-Lax-scaled` | 同上 |
| 153 | `ch5-eq-bc-alpha` | Ch5:121 | 0 | 建议改名 | `ch5-eq-boundary-scaled` | 同上 |
| 154 | `ch5-eq-lax-asym` | Ch5:137 | 2 | 建议改名 | `ch5-eq-Lax-asymptotic` | asym 缩写 |
| 155 | `ch5-eq-lambda-k` | Ch5:148 | 1 | 建议改名 | `ch5-eq-dispersion-relation` | 内容为 λ²=k²+q0² 的色散关系 |
| 156 | `ch5-eq-k-polar` | Ch5:152 | 0 | 建议改名 | `ch5-eq-branch-polar` | 支点极坐标 |
| 157 | `ch5-eq-z-def` | Ch5:173 | 1 | 建议改名 | `ch5-eq-uniformization` | z-def 不表意（一致化变量） |
| 158 | `ch5-eq-k-of-z` | Ch5:175 | 1 | 建议改名 | `ch5-eq-k-inverse` | 逆映射 k(z) |
| 159 | `ch5-eq-xt-diag` | Ch5:245 | 1 | 建议改名 | `ch5-eq-Lax-diagonalization` | xt 不明 |
| 160 | `ch5-eq-lax-diag` | Ch5:285 | 0 | 建议改名 | `ch5-eq-Lax-diagonal` | 同上 |
| 161 | `ch5-eq-mu-def` | Ch5:291 | 2 | 建议改名 | `ch5-eq-Jost-definition` | mu 实为 Jost 矩阵 J |
| 162 | `ch5-eq-mu-asymp` | Ch5:293 | 1 | 建议改名 | `ch5-eq-Jost-normalization` | 同上 |
| 163 | `ch5-eq-mu-lax-x` | Ch5:295 | 0 | 建议改名 | `ch5-eq-Jost-Lax-x` | 同上 |
| 164 | `ch5-eq-mu-lax-t` | Ch5:296 | 0 | 建议改名 | `ch5-eq-Jost-Lax-t` | 同上 |
| 165 | `ch5-eq-mu-diff` | Ch5:312 | 1 | 建议改名 | `ch5-eq-Jost-total-differential` | 同上 |
| 166 | `ch5-eq-volterra-minus` | Ch5:316 | 7 | 保持 | — | 已符合规范且被引用（7 处） |
| 167 | `ch5-eq-volterra-plus` | Ch5:319 | 1 | 保持 | — | 已符合规范且被引用 |
| 168 | `ch5-eq-scatter-phi` | Ch5:331 | 0 | 建议改名 | `ch5-eq-scattering-relation-phi` | scatter 名词/动词混用，补全 scattering |
| 169 | `ch5-eq-scatter-mu` | Ch5:333 | 2 | 建议改名 | `ch5-eq-scattering-Jost` | 同上 |
| 170 | `ch5-eq-volterra-minus-y` | Ch5:347 | 1 | 建议改名 | `ch5-eq-Volterra-minus-scaled` | -y 不表意（乘 Y_-^(-1) 后的方程） |
| 171 | `ch5-eq-volterra-f` | Ch5:351 | 1 | 建议改名 | `ch5-eq-Volterra-kernel` | F 为积分核 |
| 172 | `ch5-eq-volterra-iter` | Ch5:356 | 1 | 建议改名 | `ch5-eq-Neumann-iteration` | 递推序列 |
| 173 | `ch5-eq-volterra-neumann` | Ch5:358 | 3 | 建议改名 | `ch5-eq-Neumann-series` | Neumann 级数 |
| 174 | `ch5-eq-volterra-est` | Ch5:364 | 1 | 建议改名 | `ch5-eq-Volterra-estimate` | 缩写 est |
| 175 | `ch5-eq-volterra-est-f` | Ch5:368 | 1 | 建议改名 | `ch5-eq-estimate-kernel` | 核范数估计 |
| 176 | `ch5-eq-volterra-est-ceps` | Ch5:371 | 0 | 建议改名 | `ch5-eq-estimate-ceps` | 估计链第 2 式 |
| 177 | `ch5-eq-volterra-est-diag` | Ch5:374 | 0 | 建议改名 | `ch5-eq-estimate-diagonal` | 对角因子估计 |
| 178 | `ch5-eq-volterra-est-dx` | Ch5:375 | 1 | 建议改名 | `ch5-eq-estimate-potential` | -dx 不表意（位势差估计） |
| 179 | `ch5-eq-volterra-est2` | Ch5:379 | 1 | 建议改名 | `ch5-eq-estimate-induction` | est2 不可读 |
| 180 | `ch5-eq-det-mu` | Ch5:432 | 1 | 建议改名 | `ch5-eq-Jost-determinant` | mu→Jost |
| 181 | `ch5-eq-scatter-mu1` | Ch5:447 | 2 | 建议改名 | `ch5-eq-scattering-column-1` | mu1/mu2 与 s_ij 混淆 |
| 182 | `ch5-eq-scatter-mu2` | Ch5:448 | 2 | 建议改名 | `ch5-eq-scattering-column-2` | 同上 |
| 183 | `ch5-eq-scatter-s11-s21` | Ch5:452 | 1 | 保持 | `ch5-eq-scattering-s11-s21` | 已符合规范且被引用 |
| 184 | `ch5-eq-scatter-s12-s22` | Ch5:455 | 1 | 保持 | `ch5-eq-scattering-s12-s22` | 已符合规范且被引用 |
| 185 | `ch5-eq-sym-mu1` | Ch5:477 | 1 | 建议改名 | `ch5-eq-symmetry-Jost-1` | mu 指 Jost 列 |
| 186 | `ch5-eq-sym-mu2` | Ch5:478 | 1 | 建议改名 | `ch5-eq-symmetry-Jost-2` | 同上 |
| 187 | `ch5-eq-sym-mu3` | Ch5:479 | 0 | 建议改名 | `ch5-eq-symmetry-Jost-3` | 同上 |
| 188 | `ch5-eq-sym-mu4` | Ch5:480 | 0 | 建议改名 | `ch5-eq-symmetry-Jost-4` | 同上 |
| 189 | `ch5-eq-sym-scatter` | Ch5:481 | 2 | 建议改名 | `ch5-eq-symmetry-scattering-1` | 补全 scattering；两组对称性加序号 |
| 190 | `ch5-eq-sym-scatter2` | Ch5:482 | 1 | 建议改名 | `ch5-eq-symmetry-scattering-2` | 同上 |
| 191 | `ch5-eq-sym-id` | Ch5:486 | 0 | 建议改名 | `ch5-eq-symmetry-invariance` | id 不表意 |
| 192 | `ch5-eq-sym-ode-conj` | Ch5:488 | 0 | 建议改名 | `ch5-eq-symmetry-ode-conjugate` | 缩写 |
| 193 | `ch5-eq-sym-ode2` | Ch5:490 | 0 | 建议改名 | `ch5-eq-symmetry-ode-solution` | ode2 不表意 |
| 194 | `ch5-eq-sym-asymp` | Ch5:492 | 0 | 建议改名 | `ch5-eq-symmetry-asymptotic` | 缩写 |
| 195 | `ch5-eq-sym-mu` | Ch5:494 | 0 | 建议改名 | `ch5-eq-symmetry-Jost` | mu→Jost |
| 196 | `ch5-eq-mu-zinf` | Ch5:505 | 1 | 建议改名 | `ch5-eq-Jost-z-infinity` | zinf 缩写 |
| 197 | `ch5-eq-mu-z0` | Ch5:506 | 0 | 建议改名 | `ch5-eq-Jost-z-zero` | z0 缩写 |
| 198 | `ch5-eq-S-asymptotic` | Ch5:510 | 1 | 建议改名 | `ch5-eq-scattering-asymptotic` | S 大写 |
| 199 | `ch5-eq-mu-ode-simple` | Ch5:514 | 1 | 建议改名 | `ch5-eq-Jost-ode` | simple 无语义 |
| 200 | `ch5-eq-mu-exp` | Ch5:519 | 0 | 建议改名 | `ch5-eq-Jost-expansion` | exp 易与指数混淆 |
| 201 | `ch5-eq-exp-z1` | Ch5:525 | 1 | 建议改名 | `ch5-eq-expansion-z1` | 补全 |
| 202 | `ch5-eq-exp-z0` | Ch5:526 | 1 | 建议改名 | `ch5-eq-expansion-z0` | 补全 |
| 203 | `ch5-eq-offdiag` | Ch5:529 | 1 | 建议改名 | `ch5-eq-expansion-separation` | 内容为对角/非对角分离 |
| 204 | `ch5-eq-rh-jump` | Ch5:550 | 1 | 建议改名 | `ch5-eq-RHP-jump` | RH/RHP 统一 |
| 205 | `ch5-eq-M-minus-1` | Ch5:567 | 2 | 建议改名 | `ch5-eq-RHP-jump-system` | M-minus-1 不可读 |
| 206 | `ch5-eq-M-col1` | Ch5:571 | 0 | 建议改名 | `ch5-eq-RHP-jump-column-1` | 同上 |
| 207 | `ch5-eq-M-col2` | Ch5:574 | 1 | 建议改名 | `ch5-eq-RHP-jump-column-2` | 同上 |
| 208 | `ch5-eq-M-minus-2` | Ch5:579 | 1 | 建议改名 | `ch5-eq-RHP-jump-reduced` | 同上 |
| 209 | `ch5-fig-discrete-spectrum` | Ch5:607 | 1 | 保持 | — | 已符合规范且被引用 |
| 210 | `ch5-eq-mu11-mu22` | Ch5:610 | 1 | 建议改名 | `ch5-eq-residue-kernel-pair` | mu11-mu22 不可读 |
| 211 | `ch5-eq-mu11-res` | Ch5:614 | 1 | 建议改名 | `ch5-eq-residue-plus` | 同上 |
| 212 | `ch5-eq-mu22-mu11` | Ch5:618 | 0 | 建议改名 | `ch5-eq-residue-relation` | 同上 |
| 213 | `ch5-eq-mu22-res` | Ch5:626 | 1 | 建议改名 | `ch5-eq-residue-minus` | 同上 |
| 214 | `ch5-eq-mu-plemelj` | Ch5:647 | 3 | 建议改名 | `ch5-eq-Plemelj-regularization` | 内容为正则化 RH 问题 |
| 215 | `ch5-eq-mu-plemelj-sol` | Ch5:651 | 2 | 建议改名 | `ch5-eq-Plemelj-solution` | 同上 |
| 216 | `ch5-eq-mu-12` | Ch5:664 | 1 | 建议改名 | `ch5-eq-singular-equation-12` | mu-12 不可读 |
| 217 | `ch5-eq-mu-21` | Ch5:668 | 1 | 建议改名 | `ch5-eq-singular-equation-21` | mu-21 不可读 |
| 218 | `ch5-eq-mu-zinf-plemelj` | Ch5:672 | 1 | 建议改名 | `ch5-eq-Plemelj-asymptotic` | 同上 |
| 219 | `ch5-eq-beta` | Ch5:683 | 1 | 建议改名 | `ch5-eq-beta-function` | 过泛（beta 亦为相位参数） |
| 220 | `ch5-eq-beta-jump` | Ch5:691 | 0 | 保持 | — | 已符合规范；未被引用（保留作相位分解锚点） |
| 221 | `ch5-eq-beta-plemelj` | Ch5:695 | 0 | 建议改名 | `ch5-eq-beta-Plemelj` | Plemelj 统一大写 |
| 222 | `ch5-eq-trace-s11` | Ch5:699 | 1 | 建议改名 | `ch5-eq-trace-formula-s11` | 补全 trace formula |
| 223 | `ch5-eq-trace-s22` | Ch5:702 | 0 | 建议改名 | `ch5-eq-trace-formula-s22` | 同上 |
| 224 | `ch5-eq-mu-12-sol` | Ch5:723 | 0 | 建议改名 | `ch5-eq-reflectionless-U` | 内容为无反射情形的 U_j 方程 |
| 225 | `ch5-eq-mu-11-sol` | Ch5:724 | 0 | 建议改名 | `ch5-eq-reflectionless-X` | 内容为无反射情形的 X_n 方程 |
| 226 | `ch5-eq-q` | Ch5:726 | 0 | 建议改名 | `ch5-eq-reflectionless-q` | 过泛 |
| 227 | `ch5-eq-mu11` | Ch5:731 | 1 | 建议改名 | `ch5-eq-reflectionless-system` | mu11 不可读 |

（共 227 行；位置为 git HEAD 行号；工作树因并行编辑已有偏移，改名请按标签名匹配。）


## 4. 合并 / 保留建议

### 4.1 范围引用逐组判定

下表的“渲染”来自 HTML 导出（HEAD 内容）中每个 `@` 的实际编号，用于核对范围是否覆盖正确的一组公式。

| 位置 | 写法 | 实际渲染 | 判定 |
|---|---|---|---|
| Ch2:36、48、109 | `@…Lax-x - @…Lax-t` | (2.1.2) - (2.1.3) | 保留（恰为 Lax 对两式） |
| Ch2:69 | `@…Lax-x-Asymptotic, @…Lax-t-Asymptotic` | (2.1.5), (2.1.6) | 保留；但正文措辞应改为“J 的方程”（§2.1-3） |
| Ch2:324、328、347、350、367 | `@…RHP-1 - @…RHP-3` | (2.3.2) - (2.3.4) | **保留**：恰为定义的三条件（解析、跳跃、归一），且 RHP-2 另有单引 (Ch2:328)，不可合并 |
| Ch2:380 | `@…RHP-singular - @…RHP-singular-Hermitian` | (2.3.6) - (2.3.7) | 建议改为“由 (2.3.6) 及其共轭转置 (2.3.7)”的列举写法；二者是“条件→推论”关系，不宜读成一组 |
| Ch2:450 | `@…Gamma-j, @…Gamma-composition` | (2.3.10), (2.3.11) | 保留（逗号列举） |
| Ch3:37 | `@…reverse-x-NLS - @…reverse-x-t-NLS` | (3.1.7) - (3.1.9) | 保留（三种非局部方程） |
| Ch3:103 | `@…eigenvalue - @…adjoint-eigenvalue` | (3.3.1) - (3.3.2) | 保留（原问题与伴随问题） |
| Ch3:152 | `@…eigenfunction - @…adjoint-eigenfunction` | (3.3.3) - (3.3.4) | 保留 |
| Ch3:183 | `@…reduction-reverse-x - @…reduction-reverse-x-t` | (3.1.3) - (3.1.5) | **正确但易误读**：只含三种非局部约化，不含 (3.1.2) 局部约化；若 remark 意图“四种约化”则过窄，建议显式列举三条 |
| Ch4:75（Ch4:192 为逗号列举） | `@…Coupled-NLS-p - @…Coupled-NLS-q` | (4.1.11) - (4.1.12) | 保留（p、q 两分量方程） |
| Ch4:704 | `@…reduction-reverse-x - @…reduction-reverse-x-t` | (4.1.5) - (4.1.7) | 保留（三种约化，且不含 local） |
| Ch4:704 | `@…reduction-q1 - @…reduction-q3` | (4.1.8) - (4.1.10) | 保留（三种二重约化） |
| Ch4:431 | `@…Lax-mod-x - @…Lax-mod-t` | (4.2.1) - (4.2.2) | 保留 |
| Ch5:396 | `@…volterra-iter - @…volterra-neumann` | (5.3.14) - (5.3.15) | 保留 |
| Ch5:408 | `@…volterra-est-f - @…volterra-est-dx` | (5.3.17) - (5.3.20) | **保留**：范围恰含 est-f、est-ceps、est-diag、est-dx 四式，估计链完整 |
| Ch5:568 | `@…scatter-mu1 - @…scatter-mu2` | (5.3.23) - (5.3.24) | 保留 |
| Ch5:598 | `@…sym-scatter - @…sym-scatter2` | (5.3.31) - (5.3.32) | 保留 |

结论：**没有发现端点错位或范围跨组的硬错误**；问题集中在“把两步推导写成范围”（Ch2:380、Ch3:183 的歧义）与“端点改名不同步”的风险。

### 4.2 建议合并 / 删除的重复

| 合并对象 | 依据 | 建议 |
|---|---|---|
| `ch4-eq-Lax-adjoint`（Ch4:269）与 `ch4-eq-reverse-x-Lax-adjoint`（Ch4:475） | 两处是同一方程 `K_x = -iζ[Λ,K] - KQ`，仅出现在不同小节 | 保留 269 行的标签并改名为 `ch4-eq-Jost-adjoint`；删除 475 行标签（无引用），正文沿用同一引用 |
| `ch2-eq-P-x` / `ch2-eq-P-t`（Ch2:494、496） | 只成对出现在 Ch2:497 | 可合并为一个 aligned 环境、单标签 `ch2-eq-RHP-P-plus-derivative`；若保留则按表改名 |
| `ch5-eq-M-col1` / `-col2`（Ch5:571、574） | col1 无引用，col2 仅 1 处引用 | 可合并为 `ch5-eq-RHP-jump-columns` |
| `ch5-eq-sym-mu3` / `-mu4`（Ch5:479、480） | 两者均无引用，且与 mu1/mu2 同组 | 可合并进同一 aligned 块（保留 mu1/mu2 的标签） |
| `ch5-eq-volterra-est-ceps` / `-diag`（Ch5:371、374） | 无单独引用，仅作为范围中段 | 可保留（范围已覆盖）；若要减少维护面可删除这两个标签，范围端点不受影响 |

**不建议合并**的公式组：Ch1 的四个 Plemelj 公式（正则点/角点、± 两侧共 4 式，各自独立引用）、Ch3 的四个约化条件（各自对应不同方程）、Ch5 的四个 Volterra 估计（对应不同假设）、RHP 三条件（RHP-2 被单引）。

### 4.3 未被引用但应保留的标签

| 类别 | 标签 | 理由 |
|---|---|---|
| 定理/命题环境 | `thm:NLS-inverse-t`、`thm:NLS-inverse-x-t`、`ch4-thm:inverse-space`、`ch4-thm:inverse-time`、`ch4-thm:inverse-space-time`、`ch4-prop:reverse-x-P-symmetry`（仅 1 次） | 定理是稳定锚点与编号对象；删除标签会使“本章三个定理”“下一节定理”无法加引用。建议**补引用**：Ch3:230、Ch4:459、Ch4:671 |
| 范围端点/成员 | `ch4-eq-reduction-local`、`ch4-eq-reduction-reverse-t`、`ch4-eq-reduction-q2`、`ch5-eq-sym-mu3/4` 等 | 范围引用依赖端点顺序；成员标签便于以后单引 |
| 结构性公式 | `ch4-eq-RHP-P-minus`、`ch5-eq-lax-alpha`、`ch5-eq-bc-alpha`、`ch5-eq-mu-z0` | 与相邻公式成组（P±、规范前后的 Lax 对、z→0 渐近），删标签会破坏对称性 |
| 可删（可选） | `ch2-eq-Voltarra-mu-2`（与 mu-1 对称但从未引用）、`ch5-eq-mu22-mu11`（中间式）、`ch5-eq-mu-12-sol`/`mu-11-sol`（若合并到无反射方程组） | 纯中间步骤，保留成本低；若追求“只给需要引用的式子加标签”，可删 |

## 5. operator.typ 与样式修订建议

### 5.1 `styles/operator.typ` 诊断

| 类别 | 位置 | 问题 | 建议 |
|---|---|---|---|
| 重复定义 | 62/63 | `span` 与 `Span` 都渲染 “span” | 删 `Span` |
| 重复定义 | 55/47 | `tr` 与 `Tr` 分别渲染 “tr”/“Tr” | 删 `Tr`（未用） |
| 重复定义 | 23/24 | `ker` 与 `Ker` | 删 `Ker`（未用） |
| 重复定义 | 29/30 | `Im` 与 `im` | 保留 `Im`，删 `im`（未用） |
| 与内置冲突 | 23、29、49、50、55、56、100 | `ker`、`Im`、`Re`、`tr`、`det`、`gcd`、`lcm` 在 Typst 0.15 中已是内置算子（实测），此处为冗余遮蔽 | 删除这些 `#let`，直接用内置；若需要统一风格再加注释说明 |
| 与内置冲突（有害） | 77 | `#let U = math.op("U")`：正文出现 `U` 约 76 次，主要是 Ch4 的 Lax 矩阵 `U = -iζΛ+Q`，被强制直立，与其余斜体矩阵不一致 | 删除 `U` 定义 |
| 与内置冲突（可保留） | 78 | `#let O = math.op("O")`：`O(z^-2)` 直立是正确的大 O 记号；但 Ch5:505 又写 `cal(O)(z^-2)` | 保留 `O`，正文统一为 `O(...)`（去掉 `cal(O)`） |
| 语义错误 | 48 | `#let Nr = math.op("N")`：名字与字形不符 | 删除（未用）或改 `math.op("Nr")` |
| 大小写错误 | 63 | `Span = math.op("span")` | 删除 |
| 未使用 | 共 62 个 | `oplus/otimes/bigoplus/bigotimes/prod/langle/rangle/ip/Hom/Ext/Tor/Ann/im/Coker/coker/Coim/coim/End/Aut/Gal/Inn/Spec/Supp/Ass/Jac/Nil/Frac/Cl/deg/Tr/Nr/gcd/lcm/ev/rad/rank/sgn/cof/Span/Row/Col/Null/nullity/pf/proj/dist/Char/SL/SO/SU/Sp/PSL/PGL/Stab/Orb/Syl/Lie/vdots/ddots/ol/pv/density` | 精简到实际使用集合（约 12 个：`specvar`、`rm`、`pm`、`mp`、`diag`、`adj`、`span`、`GL`、`O`、`bra/ket/pairing`），减少维护面 |
| 缺少算子 | — | 正文 25 处 `op("Res")` 无对应定义 | 新增 `#let Res = math.op("Res")` |

**建议补丁（`styles/operator.typ`）**：

```typst
// —— 删除（与内置重复）——
// #let ker = math.op("ker")
// #let Im  = math.op("Im")
// #let Re  = math.op("Re")
// #let tr  = math.op("tr")
// #let det = math.op("det")
// #let gcd = math.op("gcd")
// #let lcm = math.op("lcm")

// —— 删除（错误/未使用/遮蔽变量）——
// #let Nr   = math.op("N")
// #let Span = math.op("span")
// #let U    = math.op("U")

// —— 新增 ——
#let Res = math.op("Res")   // 留数，正文 25 处 op("Res") 统一改为 Res
```

> 注意：`specvar`（ζ，388 处）、`rm`（939 处）、`diag`（20 处）、`adj`（5 处）、`span`（1 处）、`GL`（1 处）确有使用，保留；`pm/mp`、`bra/ket/pairing` 保留。

### 5.2 正文绕过 operator.typ 的位置（`op("Re"/"Im"/"Res")`，共 70 处 / 36 行）

| 文件 | 行（HEAD） | 次数 |
|---|---|---:|
| Ch2 | 151、184、190、214、382、383、412、414、456 | 17 |
| Ch3 | 124、126、236、242、256、266、270、273、275 | 22 |
| Ch4 | 386、394 | 4 |
| Ch5 | 167、178、179、219、222、224、225、373、613、625、635、636、645、646、650、671 | 27 |

处理建议：
1. `op("Re")` → `Re`、`op("Im")` → `Im`、`op("Res")` → `Res`（补定义后），一次全局替换，注意不要动 `"Re"`/`"Im"` 字符串内部。
2. Ch4:845、847、853 与 Ch5:176 已经直接写 `Im(...)`（走定义），替换后全书统一。
3. 替换后 `operator.typ` 的 `Re/Im/Res` 成为唯一入口，便于以后改字形（如 `Re` 用 `frak` 或斜体）。

### 5.3 `styles/book.typ` / `styles/theorems.typ` 补丁

**(a) 图编号与公式/定理一致（实测当前为全局“图 1”）**

```typst
// styles/book.typ，math-note 内、body 之前
#set figure(numbering: n => context {
  let h = counter(heading).get()
  numbering("1.1.1", h.at(0, default: 0), h.at(1, default: 0), n)
}, supplement: auto)
```
> 需编译验证 `numbering` 回调内可用 `context`；若不行，改用 `#show figure: it => ...` 手动拼号。

**(b) 推论编号（实测 4 级 `1.2.5.1`）**

`styles/theorems.typ:13–30` 的修正被注释，cosmos.fancy 的 `corollary` 用 `inherited-from: theorem-counter`，因此比定理多一层。两种改法：

```typst
// 方案 A（作者原意，最小改动）：恢复被注释的 frame，但把 render-fn 换成 fancy-box
#let (_, _, corollary, show-corollary-fixed) = make-frame(
  "corollary",
  theorion-i18n-map.at("corollary"),
  inherited-levels: 2,   // 或 counter: theorem-counter（与定理共用序号，作者注释的写法）
  render: fancy-box.with(
    get-border-color: get-secondary-border-color,
    get-body-color: get-secondary-body-color,
    get-symbol: get-secondary-symbol,
  ),
)
```

```typst
// 方案 B（推荐，改动更小）：在 show-theorems 内重置继承源，推论独立编号 1.2.1
#let show-theorems(body) = {
  show: show-theorion
  corollary-counter.set-inherited-from(heading)
  corollary-counter.set-inherited-levels(2)
  body
}
```
> 二者都需编译验证；验收标准：`#corollary` 显示三段编号（如“推论 1.2.1”），且与定理编号不冲突。附录若启用，`appendix-corollary` 需同样处理。

**(c) 章首无节时的编号（实测 Ch3 两个定义为“定义 3.1/3.2”）**

优先改内容：把 `content/Ch3:7`、`:13` 两个 `#definition` 移到 `== 非局部 NLS 方程及其约化`（Ch3:17）之后，使编号成为 3.1.x。防御性样式补丁：

```typst
// styles/theorems.typ 或 book.typ
#set-zero-fill(true)   // 缺失的节号补 0 → 显示 3.0.1，而不是 3.1
```

**(d) “只给有标签公式编号”的计数器回滚（`styles/book.typ:231–239`）**

现状：对无标签块级公式先 `counter(math.equation).update(n => n - 1)` 再重建为 `numbering: none`。输出连续（实测 (2.1.1)–(2.4.7) 无跳号），但代价是 `counter(math.equation)` 在 `context`/`query` 中不可信，且同一公式若被重复布局（如被 `query` 或 `context` 重排）可能再次回滚。建议：
- 保留现有实现，但加注释说明“计数器回滚是刻意的”；
- 增加编号回归检查（§7）：每节首末公式号必须连续，总号数 = 有标签公式数；
- 若将来需要“按公式查询编号”，再评估改为显式 show 分支（有标签才编号）；该改法需单独验证，不建议与本次改名批量执行。

### 5.4 标点（抽样）

| 类别 | 位置 | 现状 | 建议 |
|---|---|---|---|
| 全角标点与公式粘连（明确违规） | Ch1:241 | `…$lambda_n$，且` | 改为 `$lambda_n$, 且` |
| 同上 | Ch1:245 | `…$A, B$ 可同时对角化。` | 句号改半角 `.` |
| 同上 | Ch1:251 | `…E_lambda(A)$。` | 改 `.` |
| 全角标点与全书半角风格不一致 | Ch1:38、276、284；Ch3:8、10 | 中文正文中的 `，`/`。` | 统一为半角 `,`/`.`（或全书统一全角，二者择一） |
| 引用列举缺空格 | Ch1:139 | `@ch1-eq-Plemelj-1,@ch1-eq-Plemelj-2, …` | 改为 `@a, @b`，避免“,”被误读为标签字符（虽实测安全） |

> 说明：全书 2600+ 行中全角标点仅 9 行（含 1 行注释），半角约定执行得相当好；上述是抽样到的全部明显位置。

### 5.5 页眉页脚、目录与语言

| 项目 | 现状 | 评估 / 建议 |
|---|---|---|
| 页眉 | `note-header` 每页执行 4 次全文档 `query`（1 级、2 级标题各两次），并在含 1 级标题的页抑制 | 功能正确，但页数多时是 O(页数×标题数)；建议用一个 `state` 缓存“当前章/节”，或改为 `context` 内单次 `query` |
| 页眉字号/颜色 | `text(size: 8.5pt, fill: luma(100))` | `luma(100)`≈39% 灰，8.5pt 下偏淡；建议 `luma(90)` 或 `stroke-color` |
| 页脚 | `note-footer` 仅页码；前言 `i`、正文 `1` | 正常 |
| 目录深度 | `#outline(depth: 2)` | 只到 `==`，`===` 小节（如 3.3.1、Lax 对求解）不进目录；建议 `depth: 3`，或保留 2 但确保每章 `==` 足够概括 |
| 语言 | `math-note` 内 `set text(lang: "en")`，`RH.typ` 又在顶层 `#set text(lang: "zh")` | 实测正文为中文（图/定理/问题标题均为中文），但优先级依赖 set 规则嵌套；建议把 `lang` 作为 `math-note` 参数显式传入，避免以后调整样式时中文标题变英文 |
| 标题 supplement | `mainmatter` 设 `[Chapter]`/`[Section]`（英文） | 当前正文都用 `supplement: none`，不显示；建议改 `[章]`/`[节]` 以防直接 `@heading` 时中英混排 |

## 6. 交叉引用语义问题

### 6.1 尾随标点的实测结论（重要）

用最小样例实测（Typst 0.15）：

```typst
$ x = 1 $ <a:>      // 定义时冒号属于标签：标签名是 “a:”
Ref1 @a:            // 引用时解析为 “a”（冒号被当作标点剥离）→ label <a> does not exist
$ y = 2 $ <b>
Ref2 @b.  Ref3 @b:  Ref4 @b,   // 均解析为 “b”，仅报“equation without numbering”
```

结论：
1. **`@label` 末尾的 `.`、`:`、`,`、`;` 一律被 Typst 当作正文标点剥离**，不是标签字符；
2. **标签定义 `<label:>` 会保留冒号**，这种标签永远无法被 `@label` 引用（只能用 `#ref(<label:>)`）；
3. 因此规则应是：**标签名不得以 `.`/`:`/`,`/`;` 结尾**。当前 227 个标签**无一**以标点结尾，所以 Ch2:450、Ch4:7、Ch5:580 等 14 处 `@label.`/`@label:` 目前全部安全，渲染时标点正确保留在引用之后（如“问题 3.3.7:”）。

### 6.2 `#ref(..., supplement: none)` 与 `@` 的读法一致性

| 引用 | 渲染结果 | 一致性 |
|---|---|---|
| `@ch2-eq-RHP-1` | (2.3.2) | 与 `#ref(<…>, supplement: none)` 相同（公式 supplement 已设为 none） |
| `#ref(<ch1-eq-Cauchy-projection>, supplement: none)` | (1.2.4) | 一致 |
| `#ref(<ch2-sec-analytic-symmetry>, supplement: none)` | 2.2 | 与正文“第 2.2 节”一致 |
| `#ref(<ch2-ZC-NLS>, supplement: none)` | 2 | 与正文“第 2 章”一致（Ch5:6） |
| `@ch5-fig-discrete-spectrum` | **图 1** | 与公式/定理的三段编号不一致（§5.3a） |
| `@ch3-question-RH-and-eigenvalue-problem` | 问题 3.3.7 | 类型正确（`#problem`） |
| `#link(<ch4-sec-reverse-x-discrete-spectrum-relation>)[特征向量约束关系]` | 特征向量约束关系（无编号） | 该标题是 4 级标题，无编号，用 `#link` 合理；若以后给 4 级标题编号需改回 `#ref` |

风险提示：`mainmatter` 里把 1/2 级标题的 supplement 设为英文 `[Chapter]`/`[Section]`。当前正文都用 `supplement: none`，所以不显示；但**一旦有人直接写 `@ch2-ZC-NLS`**，会在中文句子里渲染出 “Chapter 2”。建议把 supplement 改为 `[章]`/`[节]`，或在样式层强制 `supplement: none`。

### 6.3 引用目标类型与正文读法不符

| 位置 | 正文读法 | 实际目标 | 问题 |
|---|---|---|---|
| Ch2:109 | “Lax 对 (2.1.5), (2.1.6)” | Jost 方程 | 公式被当成 Lax 对（标签名也同样错，§2.1-3） |
| Ch2:497 | “将 (2.4.2),(2.4.3) 代入 (2.4.1)” | 核向量演化式 | (2.4.1) 是 `P_{+,x}w_j+…=0`，不是 Lax 渐近 |
| Ch2:579 | “将 (2.4.7) 带入 (2.4.6)” | (2.4.7) 是行列式恒等式 | 名为 `ch2-eq-q`，读作 q 会误解 |
| Ch4:192 | “耦合 NLS 方程 (4.1.11), (4.1.12)” | p、q 两分量方程 | 正确（但标签名 `Coupled-NLS-p/q` 大小写混杂） |
| Ch4:727 | “逆空间 NLS 方程 (4.1.13)-(4.1.14)” | 约化后的耦合 p、q 方程 | 读作“逆空间 NLS 方程”略宽；实为耦合系统 |
| Ch5:6 | “第 2 章” | 章标题 | 正确（supplement: none） |
| Ch4:7 | “上一章节 问题 3.3.7:” | `#problem` 环境 | 类型正确，但“上一章节”+“问题”语义重复，建议改“上一章的问题 3.3.7” |
| Ch4:781 | `#link(...)[特征向量约束关系]` | 4 级标题 | 无编号引用，可接受 |

### 6.4 范围“过宽/过窄”

- **过窄**：Ch3:183 的 `(3.1.3)-(3.1.5)` 不含局部约化 `(3.1.2)`；若 remark 想说“四种约化”则漏了第一种。按上下文（只讨论三种非局部方程）是正确的，**建议改写为显式列举**以免读者误解。
- **过宽**：未发现跨组范围。`Ch5:408` 的 `(5.3.17)-(5.3.20)` 看似跨越 4 个编号，实测恰为 `est-f/ceps/diag/dx` 四个估计，**正确**。
- **语义边界**：`Ch2:380` 的 `(2.3.6)-(2.3.7)` 把“方程”和“它的共轭转置推论”连成一个范围，读起来像并列条件，建议改列举。
- **端点顺序**：所有范围都满足“起点在前、终点在后”（同一节内），改名时只要不改公式顺序就不会错位。

### 6.5 未被引用的定理标签：保留还是删除？

结论：**保留**。理由：
1. 定理/命题是编号对象，标签是唯一稳定锚点；删除后无法在“本章三个定理”“下一节定理”处补引用；
2. 与公式不同，定理标签不影响排版与编号（只是锚点），维护成本极低；
3. 审稿意见常要求“定理需可被引用”，保留可避免二次返工。

实测引用数：`thm:NLS-inverse-x` 2 次（Ch3:86、Ch3:103），`thm:NLS-inverse-t`、`thm:NLS-inverse-x-t`、`ch4-thm:inverse-space`、`ch4-thm:inverse-time`、`ch4-thm:inverse-space-time` 均为 0 次；`ch4-prop:reverse-x-P-symmetry` 1 次（Ch4:582）。

同时建议**补 3 处引用**（当前是“裸描述”）：
- Ch3:230 “与本章三个定理类似” → 列出 `@thm:NLS-inverse-x`、`@thm:NLS-inverse-t`、`@thm:NLS-inverse-x-t`；
- Ch4:459 “三个定理及简要证明” → 同上（Ch4 版本）；
- Ch4:671 “证明下一节中定理的正确性” → `@ch4-thm:inverse-space`。

另：Ch2 的三个定理环境（Ch2:237 对称性、Ch2:282 P± 对称性、Ch2:349 Zakharov–Shabat 分解）**没有标签**（只有内部公式有）。若希望正文能引用“定理 2.x”，应给这三个 `#theorem` 补 `ch2-thm-*` 标签；否则维持现状。

## 7. 执行顺序与验证清单

### 7.1 顺序（务必按此顺序，避免“改一半”）

1. **冻结基线**：以 HEAD 的 227 个标签为准，先把 §3 映射表落到 `docs/labels.csv`（old,new,decision），供脚本使用。
2. **先做样式（与改名解耦）**：§5.3(a)(b)(c) + §5.1 operator 补丁 + §5.2 统一 `op(...)` + §5.5 页眉/目录；编译并核对编号（图、推论、Ch3 定义、公式连续性）。样式改动不涉及标签，风险最低。
3. **逐章改名**（推荐顺序：Ch1 → Ch2 → Ch3 → Ch4 → Ch5）：
   - 每章内**先改定义、再改同章引用、再改跨章引用**；每章结束编译一次。
   - 跨章引用清单：`ch2-ZC-NLS`（Ch5:6）、`ch3-question-…`（Ch4:7 与 Ch4:700）、`ch4-prop:reverse-x-P-symmetry`（Ch4 内）；其余标签均只在章内被引用。
   - **不要**先全局改引用再改定义：那样中间状态会有 200+ 悬空引用，编译无法定位真正问题。
4. **合并项**（§4.2）：先给合并后的公式块加新标签、把旧引用改指新标签，再删除旧标签；`ch4-eq-reverse-x-Lax-adjoint` 无引用，可直接删。
5. **收尾**：统一标点（§5.4）、正文拼写（Joukowshy/Lebesuge/AKSN/Paoli/diga/考曲率）、文献（§2.4-7）。

### 7.2 改名脚本的四个坑

1. **前缀包含**：`ch2-eq-Gamma` 是 `ch2-eq-Gamma-j` / `ch2-eq-Gamma-composition` 的前缀；必须整词匹配：`(?<![A-Za-z0-9_-])OLD(?![A-Za-z0-9_-])`。
2. **三种写法**：`<old>`、`@old`、`#ref(<old>`（以及 `#link(<old>`）；`@old.`/`@old:` 中的标点不属于标签，替换时保留。
3. **数学环境内的 `#ref(<old>, supplement: none)`**（Ch1 有 5 处）：正则要能跨进 `$...$`，不要只处理行首。
4. **注释与 LaTeX 残留**：Ch4:548–580、Ch2:573 等 `/* ... */` 块内含 `\label{...}` 与旧标签文本，替换前先确认是否在注释内，避免误改/漏改。

### 7.3 验证清单（逐项打勾）

- [ ] `typst compile RH.typ docs/check.pdf --diagnostic-format short` → 0 error / 0 warning。
- [ ] 定义集合与引用集合相等（脚本比对）：悬空 = 0、重复 = 0。
- [ ] 旧标签零残留：对映射表中每个 old 执行 `git grep -n -- '<old>'`、`git grep -n -- '@old'`，结果为空（注释除外）。
- [ ] 新标签唯一：`new` 列无重复（当前仅合并项允许重复）。
- [ ] 渲染一致性抽查：随机 20 个 `@` 与对应 `#ref(..., supplement: none)` 渲染文本一致。
- [ ] 范围抽查：§4.1 表中 17 组范围，起止编号与语义组一致（重点：Ch2 (2.3.2)-(2.3.4)、Ch4 (4.1.5)-(4.1.7)/(4.1.8)-(4.1.10)、Ch5 (5.3.17)-(5.3.20)）。
- [ ] 编号回归：每节首末公式号连续；推论为三段编号；图号为 `图 5.x.y`；Ch3 定义为 `3.1.x`。
- [ ] 文献：`@NightPhysics`、`@Wu2025ReverseSpaceManakov` 已引用或从 bib 删除；无 `@icey` 误报。
- [ ] 全文 `typst compile` 后页数、目录深度（当前 depth: 2）符合预期。










