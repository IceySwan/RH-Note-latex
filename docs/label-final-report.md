# 标签清理与统一命名：最终执行报告

本报告记录本轮全书审校中实际执行的标签改名、合并、删除与校验结果。历史标签盘点与完整 227 行映射表见 [`label-style-audit.md`](label-style-audit.md)；本报告只记录**最终落地**的规则与统计。

## 1. 最终命名规则

形式：`<chN>-<type>-<kebab-case>`，其中：

| type | 对象 |
|---|---|
| `eq` | 公式（含定义/定理内部的展示式） |
| `thm` / `lem` / `def` / `prop` / `prob` | 定理、引理、定义、命题、问题 |
| `sec` / `chap` | 节标题、章标题 |
| `fig` / `tab` | 图、表 |
| `rem` | 需要长期引用的注记 |
| `app-<type>` | 附录中的定义、定理、命题、注记（如 `app-def-soliton-parameters`） |

约定：

- 全小写、连字符分词；专有名词与缩写保留大写：`Jost`、`Volterra`、`Neumann`、`Plemelj`、`Cauchy`、`Lax`、`Gamma`、`Hermitian`、`NLS`、`RH`、`RHP`、`AKNS`、`ZC`、`GL`。
- 词序为“对象 → 限定 → 细节”：`ch3-eq-NLS-reverse-x`、`ch5-eq-RHP-jump-column-1`。
- 方向统一为 `reverse-x` / `reverse-t` / `reverse-xt`，不再使用 `inverse-*` 与 `-x-t`。
- 标签名不以 `.`、`:`、`,`、`;` 结尾；正文引用后的标点由 Typst 自动剥离，不进入标签。
- 只为被引用者或结构锚点保留标签；纯中间式不再加标签。

代表性改名：

| 旧标签 | 新标签 |
|---|---|
| `ch1-ch1-eq-A-linear-system` | `ch1-eq-linear-system` |
| `ch2-eq-Focus-NLS-Lax-x-Asymptotic` | `ch2-eq-Jost-x` |
| `ch2-eq-Voltarra-mu-1` | `ch2-eq-Volterra-minus-1` |
| `ch2-eq-q` | `ch2-eq-soliton-determinant` |
| `thm:NLS-inverse-x` | `ch3-thm-NLS-inverse-x` |
| `ch3-question-RH-and-eigenvalue-problem` | `ch3-prob-RH-eigenvalue-consistency` |
| `ch4-prop:reverse-x-P-symmetry` | `ch4-prop-reverse-x-P-symmetry` |
| `eq:3-NLS-eigenvalue-problem` | `ch4-eq-eigenvalue-problem` |
| `ch5-eq-M-col1` | `ch5-eq-RHP-jump-column-1` |
| `ch5-eq-mu11-res` | `ch5-eq-residue-plus` |

## 2. 执行统计

| 项目 | 数量 |
|---|---:|
| 当前标签定义 | 270 |
| 重命名的标签定义 | 226（Ch2–Ch5 与附录；Ch1 保留作者原标签） |
| 删除的标签 | 12 |
| 合并的重复定义 | 1 组（Ch4 两处伴随 Jost 方程） |
| 重复定义 | 0 |
| 悬空引用 | 0 |
| 未被引用的标签 | 76 |

说明：

- 删除的 12 个标签中，1 个是 Ch4 重复定义的 `ch4-eq-reverse-x-Lax-adjoint`（与 `ch4-eq-Jost-adjoint` 同式），其余 11 个是纯中间式标签（如 `ch2-eq-Neumann-term`、`ch2-eq-soliton-M`、`ch5-eq-RHP-jump-column-1`、`ch5-eq-reflectionless-q/U/X`），删除后不影响任何交叉引用。
- 76 个未被引用的标签按类别保留：定理/引理/定义/命题环境、范围引用的端点、成对公式的另一半（如 `ch2-eq-Volterra-minus-2`）、以及读者需要反复查找的结构锚点。它们不是“失效标签”，只是当前正文没有 `@` 指向。
- 原审计报告中 227 行映射表基于迁移前 HEAD；并行修订新增了约 38 个标签，已按同一规则补充映射（`ch2-eq-Jost-volterra-kernel`、`ch2-eq-RHP-jump-matrix`、`ch5-eq-symmetry-scattering-3` 等）。新增附录 A 与第 2、3 章图后，主分支当前为 270 个标签，统一使用 `app-` 前缀或 `chN-{sec,fig,tab}-*` 形式。

## 3. 范围引用核对

改名后逐组检查了 `@a - @b` 的语义，未发现端点错位：

- Ch2 RHP 三条件：`@ch2-eq-RHP-analytic - @ch2-eq-RHP-normalization` 仍恰为解析、跳跃、归一化三条件；`RHP-jump` 另有单引。
- Ch3 三种非局部方程：`@ch3-eq-NLS-reverse-x - @ch3-eq-NLS-reverse-xt` 恰含逆空间、逆时间、逆时空三式，不含局部 NLS。
- Ch4 约化：`@ch4-eq-reduction-reverse-x - @ch4-eq-reduction-reverse-xt` 与 `@ch4-eq-reduction-q1 - @ch4-eq-reduction-q3` 分别对应三种主约化与三种二重约化。
- Ch5 估计链：`@ch5-eq-estimate-kernel - @ch5-eq-estimate-potential` 仍覆盖四个估计式；`@ch5-eq-symmetry-scattering-1 - @ch5-eq-symmetry-scattering-3` 覆盖三组换叶/共轭关系。

## 4. 校验方式

```powershell
node docs/apply-labels.js --dry-run   # 0 duplicate definitions, 0 dangling refs
typst compile RH.typ RH.pdf           # exit 0, 85 pages
pdftotext -layout RH.pdf docs/RH-final.txt
```

最终 PDF 中未出现 `??`、`undefined`、`label` 等未解析引用；公式、定理、图、表编号均由 Typst 自动生成，正文没有手写编号。