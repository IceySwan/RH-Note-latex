#import "@preview/cetz:0.4.2"
#import "../styles/theme.typ": *

/// 单独的 Riemann-Hilbert 与反散射方法（IST）主题封面视觉：
/// 左列展示物理空间的初值、Lax 对与重构孤立子；主视区构建对齐的复谱面与 RH 跳跃结构卡片；
/// 上下以正散射与反散射重构水平桥梁、右侧以线性时间演化弧线形成完整的 IST 闭环。
#let rh-ist-cover-art(width: 210mm, height: 150mm) = {
  let w-cm = width / 1cm
  let h-cm = height / 1cm

  let sky-top = rgb("#071832")
  let sky-mid = rgb("#0c294e")
  let sky-bot = rgb("#113761")

  let spec-cyan = rgb("#7ad4f7")
  let spec-gold = rgb("#f3c279")
  let wave-copper = rgb("#e6a870")
  let jump-coral = rgb("#ed7a65")
  let card-bg = rgb("#092140")

  box(
    width: width,
    height: height,
    clip: true,
    fill: gradient.linear(sky-top, sky-mid, sky-bot, angle: 90deg),
    cetz.canvas(length: 1cm, {
      import cetz.draw: *

      set-style(content: (padding: 2pt))

      // 锁定画布边框为精确页面顶部全出血尺寸
      rect((0, 0), (w-cm, h-cm), fill: none, stroke: none)

      // 0. 极淡背景网格
      let grid-col = white.transparentize(95.5%)
      for gx in range(1, 14) {
        let x = gx * 1.5
        line((x, 0), (x, h-cm), stroke: 0.35pt + grid-col)
      }
      for gy in range(1, 10) {
        let y = gy * 1.5
        line((0, y), (w-cm, y), stroke: 0.35pt + grid-col)
      }

      // 顶部装饰标语
      content(
        (1.25, h-cm - 0.88),
        anchor: "west",
        text(font: heading-font, size: 7.2pt, tracking: 1.4pt, fill: spec-cyan.transparentize(22%))[
          RIEMANN–HILBERT PROBLEM · INVERSE SCATTERING TRANSFORM
        ],
      )
      content(
        (w-cm - 1.25, h-cm - 0.88),
        anchor: "east",
        text(font: heading-font, size: 7.2pt, tracking: 1.1pt, fill: spec-gold.transparentize(25%))[
          INTEGRABLE NONLINEAR PDEs
        ],
      )

      // ----------------------------------------------------------
      // 1. 左列：物理空间 [1.25, 6.25]，上卡 y in [9.75, 13.05]，下卡 y in [2.25, 5.55]
      // ----------------------------------------------------------
      let card-x1 = 1.25
      let card-x2 = 6.25
      let card-cx = (card-x1 + card-x2) / 2
      let sech(u) = 1.0 / calc.cosh(u)

      // (a) 上方卡片：初值位势 q(x, 0)
      rect(
        (card-x1, 9.75),
        (card-x2, 13.05),
        fill: card-bg.transparentize(22%),
        stroke: 0.65pt + spec-cyan.transparentize(55%),
        radius: 0.16,
      )
      content(
        (card-x1 + 0.24, 12.72),
        anchor: "west",
        text(font: heading-font, size: 7.5pt, fill: spec-cyan, weight: "medium")[
          初值位势 #h(0.35em) $q(x, 0)$
        ],
      )
      line((card-x1 + 0.32, 11.15), (card-x2 - 0.32, 11.15), stroke: 0.4pt + white.transparentize(80%))
      let init-pts = range(81).map(k => {
        let x = card-x1 + 0.32 + (card-x2 - card-x1 - 0.64) * k / 80
        let u = (x - card-cx) * 1.55
        let y = 11.15 + 1.02 * sech(0.92 * u) * calc.cos(1.65 * u + 0.25)
        (x, y)
      })
      line(..init-pts, stroke: 1.15pt + spec-cyan)
      content(
        (card-cx, 10.06),
        anchor: "center",
        text(size: 6.8pt, fill: rgb("#c6e5f8").transparentize(28%))[$x in RR, quad q(x, 0) -> q_± " 或 " 0$],
      )

      // (b) 物理空间直接非线性演化路径与 Lax 对铭牌
      line(
        (card-cx, 9.70),
        (card-cx, 5.62),
        stroke: (paint: white.transparentize(65%), thickness: 0.65pt, dash: "dashed"),
        mark: (end: "stealth", fill: white.transparentize(55%), stroke: white.transparentize(55%), length: 0.14, width: 0.10),
      )
      rect(
        (card-x1 + 0.32, 6.88),
        (card-x2 - 0.32, 8.42),
        fill: rgb("#0a2344"),
        stroke: 0.6pt + spec-cyan.transparentize(58%),
        radius: 0.14,
      )
      content(
        (card-cx, 8.00),
        anchor: "center",
        text(font: heading-font, size: 7.2pt, fill: spec-cyan.transparentize(12%))[非线性演化 · Lax 对],
      )
      content(
        (card-cx, 7.36),
        anchor: "center",
        text(size: 7.1pt, fill: rgb("#e6f2ff"))[
          $Phi_x = U Phi, quad Phi_t = V Phi$
        ],
      )

      // (c) 下方卡片：重构多孤子解 q(x, t)
      rect(
        (card-x1, 2.25),
        (card-x2, 5.55),
        fill: card-bg.transparentize(20%),
        stroke: 0.75pt + wave-copper.transparentize(42%),
        radius: 0.16,
      )
      content(
        (card-x1 + 0.24, 5.22),
        anchor: "west",
        text(font: heading-font, size: 7.5pt, fill: spec-gold, weight: "medium")[
          孤立子重构 #h(0.35em) $q(x, t)$
        ],
      )
      line((card-x1 + 0.32, 3.20), (card-x2 - 0.32, 3.20), stroke: 0.4pt + white.transparentize(78%))
      let sol-pts = range(91).map(k => {
        let x = card-x1 + 0.32 + (card-x2 - card-x1 - 0.64) * k / 90
        let y = 3.20 + 1.45 * sech(2.45 * (x - 3.12)) + 1.00 * sech(2.20 * (x - 4.68))
        (x, y)
      })
      line(..sol-pts, stroke: 1.35pt + spec-gold)
      content(
        (card-cx, 2.62),
        anchor: "center",
        text(size: 7.2pt, fill: wave-copper)[$q(x, t) = -2 upright(i) (M_1)_(1 2)$],
      )

      // ----------------------------------------------------------
      // 2. 主视区卡片：Riemann-Hilbert 复谱面 C \ Sigma [8.95, 17.35] × [2.25, 13.05]
      // ----------------------------------------------------------
      let rh-x1 = 8.95
      let rh-x2 = 17.35
      let cx = (rh-x1 + rh-x2) / 2 // 13.15
      let cy = 8.45
      let r0 = 1.92

      rect(
        (rh-x1, 2.25),
        (rh-x2, 13.05),
        fill: card-bg.transparentize(26%),
        stroke: 0.65pt + spec-cyan.transparentize(58%),
        radius: 0.18,
      )
      content(
        (rh-x1 + 0.28, 12.70),
        anchor: "west",
        text(font: heading-font, size: 7.6pt, fill: spec-gold, weight: "medium")[
          Riemann–Hilbert 复谱面 #h(0.35em) $CC without Sigma$
        ],
      )

      // 谱平面内置解析区域框 [cx +- 3.70] × [cy +- 2.75]，四角微收
      let span-x = 3.65
      let span-y = 2.75
      let d-plus-tint = wave-copper.transparentize(89%)
      let d-minus-tint = spec-cyan.transparentize(90%)
      rect((cx - span-x, cy), (cx + span-x, cy + span-y), fill: d-plus-tint, stroke: none)
      rect((cx - span-x, cy - span-y), (cx + span-x, cy), fill: d-minus-tint, stroke: none)
      arc((cx + r0, cy), start: 0deg, stop: 180deg, radius: r0, mode: "CLOSE", fill: d-minus-tint, stroke: none)
      arc((cx - r0, cy), start: 180deg, stop: 360deg, radius: r0, mode: "CLOSE", fill: d-plus-tint, stroke: none)
      rect((cx - span-x, cy - span-y), (cx + span-x, cy + span-y), fill: none, stroke: 0.35pt + white.transparentize(86%), radius: 0.08)

      // 坐标轴与实轴连续谱定向
      let axis-col = spec-cyan.transparentize(28%)
      let ax-mark = (fill: axis-col, stroke: axis-col, length: 0.14, width: 0.10)
      line((cx - span-x - 0.12, cy), (cx + span-x + 0.18, cy), stroke: 0.65pt + axis-col, mark: (end: ">", ..ax-mark))
      line((cx, cy - span-y - 0.12), (cx, cy + span-y + 0.22), stroke: 0.65pt + axis-col, mark: (end: ">", ..ax-mark))

      let dir-mark = (fill: spec-cyan.transparentize(12%), stroke: spec-cyan.transparentize(12%), length: 0.13, width: 0.11)
      line((cx - 2.95, cy), (cx - 2.70, cy), stroke: none, mark: (end: ">", ..dir-mark))
      line((cx - 1.10, cy), (cx - 0.90, cy), stroke: none, mark: (start: ">", ..dir-mark))
      line((cx + 0.90, cy), (cx + 1.10, cy), stroke: none, mark: (start: ">", ..dir-mark))
      line((cx + 2.70, cy), (cx + 2.95, cy), stroke: none, mark: (end: ">", ..dir-mark))

      // 支割/连续谱圆周 C_0 : |z| = q_0
      circle((cx, cy), radius: r0, stroke: 1.35pt + jump-coral)
      let c-mark = (fill: jump-coral, stroke: jump-coral, length: 0.14, width: 0.12)
      arc(
        (cx + r0 * calc.cos(64deg), cy + r0 * calc.sin(64deg)),
        start: 64deg,
        stop: 54deg,
        radius: r0,
        stroke: 1.35pt + jump-coral,
        mark: (end: ">", ..c-mark),
      )
      arc(
        (cx + r0 * calc.cos(-64deg), cy + r0 * calc.sin(-64deg)),
        start: -64deg,
        stop: -54deg,
        radius: r0,
        stroke: 1.35pt + jump-coral,
        mark: (end: ">", ..c-mark),
      )

      // 离散谱四元组及对称连接
      let r-out = 2.85
      let phi = 34deg
      let r-in = r0 * r0 / r-out
      let dx-o = r-out * calc.cos(phi)
      let dy-o = r-out * calc.sin(phi)
      let dx-i = r-in * calc.cos(phi)
      let dy-i = r-in * calc.sin(phi)

      let p1 = (cx + dx-o, cy + dy-o) // z_k in D+
      let p2 = (cx + dx-o, cy - dy-o) // z_k* in D-
      let p3 = (cx - dx-i, cy + dy-i) // -q_0^2/z_k in D-
      let p4 = (cx - dx-i, cy - dy-i) // -q_0^2/z_k* in D+

      let sym-dash = (paint: spec-cyan.transparentize(42%), thickness: 0.55pt, dash: "dashed")
      let sym-mark-col = spec-cyan.transparentize(25%)
      line(p1, p2, stroke: sym-dash, mark: (end: "stealth", fill: sym-mark-col, stroke: sym-mark-col, length: 0.12, width: 0.09))
      line(p3, p4, stroke: sym-dash, mark: (end: "stealth", fill: sym-mark-col, stroke: sym-mark-col, length: 0.12, width: 0.09))
      line(p1, p4, stroke: (paint: spec-gold.transparentize(48%), thickness: 0.55pt, dash: "densely-dashed"))
      bezier(p1, p3, (cx + 1.75, cy + 2.75), (cx - 0.15, cy + 2.45), stroke: sym-dash)

      // 离散谱点
      circle(p1, radius: 0.085, fill: spec-gold, stroke: 0.65pt + white)
      circle(p4, radius: 0.085, fill: spec-gold, stroke: 0.65pt + white)
      circle(p2, radius: 0.075, fill: sky-mid, stroke: 0.95pt + spec-cyan)
      circle(p3, radius: 0.075, fill: sky-mid, stroke: 0.95pt + spec-cyan)

      // 谱面内标注
      content((cx + span-x + 0.14, cy + 0.25), anchor: "south-east", text(size: 7.0pt, fill: spec-cyan.transparentize(15%))[$op("Re") z$])
      content((cx + 0.10, cy + span-y + 0.25), anchor: "south-west", text(size: 7.0pt, fill: spec-cyan.transparentize(15%))[$op("Im") z$])

      content((p1.at(0) + 0.10, p1.at(1) + 0.05), anchor: "south-west", text(size: 7.6pt, fill: spec-gold)[$z_k$])
      content((p2.at(0) + 0.10, p2.at(1) - 0.05), anchor: "north-west", text(size: 7.6pt, fill: spec-cyan)[$z_k^*$])
      content((p3.at(0) - 0.10, p3.at(1) + 0.02), anchor: "east", text(size: 6.8pt, fill: spec-cyan)[$-q_0^2 / z_k$])
      content((p4.at(0) + 0.08, p4.at(1) - 0.12), anchor: "north", text(size: 6.8pt, fill: spec-gold)[$-q_0^2 / z_k^*$])

      content((cx - 2.65, cy + 2.15), anchor: "center", text(size: 8.2pt, fill: wave-copper, weight: "bold")[$M^+(z) in D^+$])
      content((cx - 2.65, cy - 2.15), anchor: "center", text(size: 8.2pt, fill: spec-cyan, weight: "bold")[$M^-(z) in D^-$])
      content((cx - 1.50, cy - 1.48), anchor: "north-east", text(size: 7.0pt, fill: jump-coral)[$Sigma = RR union C_0$])

      // 卡片底部的 RH 跳跃条件与渐近展开条
      rect(
        (rh-x1 + 0.35, 2.55),
        (rh-x2 - 0.35, 5.20),
        fill: rgb("#081d39").transparentize(20%),
        stroke: 0.5pt + jump-coral.transparentize(45%),
        radius: 0.12,
      )
      content(
        (cx, 4.45),
        anchor: "center",
        text(size: 7.6pt, fill: rgb("#ffe6df"))[
          $M^-(x, t, z) = M^+(x, t, z) (I - G(x, t, z)), quad z in Sigma$
        ],
      )
      line((rh-x1 + 0.70, 3.85), (rh-x2 - 0.70, 3.85), stroke: 0.35pt + white.transparentize(85%))
      content(
        (cx, 3.18),
        anchor: "center",
        text(size: 7.2pt, fill: spec-cyan.transparentize(15%))[
          $M(z) = I + M_1 / z + O(z^(-2)) quad (z -> infinity)$
        ],
      )

      // ----------------------------------------------------------
      // 3. 反散射变换闭环桥梁 (正散射 · 线性时间演化 · RH 重构)
      // ----------------------------------------------------------
      let bridge-col = spec-cyan.transparentize(10%)
      let inv-col = spec-gold.transparentize(8%)

      // (a) 正散射箭头：左顶卡 (6.25, 11.40) -> 谱面卡 (8.95, 11.40)
      line(
        (6.30, 11.40),
        (8.90, 11.40),
        stroke: 1.0pt + bridge-col,
        mark: (end: "stealth", fill: bridge-col, stroke: bridge-col, length: 0.16, width: 0.11),
      )
      content(
        (7.60, 11.62),
        anchor: "south",
        text(font: heading-font, size: 7.4pt, fill: spec-cyan)[直接散射],
      )
      content(
        (7.60, 11.15),
        anchor: "north",
        text(size: 7.0pt, fill: rgb("#c6e8fc"))[$J_± -> S(z), thick {z_k}$],
      )

      // (b) 反散射重构箭头：谱面卡 (8.95, 3.90) -> 左底卡 (6.25, 3.90)
      line(
        (8.90, 3.90),
        (6.30, 3.90),
        stroke: 1.05pt + inv-col,
        mark: (end: "stealth", fill: inv-col, stroke: inv-col, length: 0.17, width: 0.12),
      )
      content(
        (7.60, 4.12),
        anchor: "south",
        text(font: heading-font, size: 7.4pt, fill: spec-gold)[RH 反散射],
      )
      content(
        (7.60, 3.65),
        anchor: "north",
        text(size: 7.0pt, fill: wave-copper)[$M(z) -> q(x, t)$],
      )

      // (c) 右侧线性时间演化括号弧线
      bezier(
        (17.40, 11.00),
        (17.40, 4.30),
        (19.15, 10.75),
        (19.15, 4.55),
        stroke: 0.9pt + spec-gold.transparentize(20%),
        mark: (end: "stealth", fill: spec-gold.transparentize(15%), stroke: spec-gold.transparentize(15%), length: 0.15, width: 0.11),
      )
      rect(
        (17.75, 6.95),
        (20.15, 8.35),
        fill: rgb("#0b2649"),
        stroke: 0.55pt + spec-gold.transparentize(45%),
        radius: 0.12,
      )
      content(
        (18.95, 7.95),
        anchor: "center",
        text(font: heading-font, size: 7.1pt, fill: spec-gold)[线性时间演化],
      )
      content(
        (18.95, 7.35),
        anchor: "center",
        text(size: 6.9pt, fill: rgb("#fce8c5"))[$rho(z, t) = rho_0 upright(e)^(-4 upright(i) z^2 t)$],
      )

      // 底部流程标尺
      content(
        (1.25, 0.78),
        anchor: "west",
        text(size: 7.4pt, fill: rgb("#c8e4fb").transparentize(28%))[
          $q(x,0) |-> "Lax & Jost " J_± |-> "Scattering " S(z) |-> "RHP on " Sigma |-> N"-Soliton " q(x,t)$
        ],
      )
      content(
        (w-cm - 1.25, 0.78),
        anchor: "east",
        text(size: 7.4pt, fill: wave-copper.transparentize(20%))[
          $op("Res")_(z=xi_k) M^+ = C_k upright(e)^(-2 upright(i) theta) v_k$
        ],
      )
    }),
  )
}
