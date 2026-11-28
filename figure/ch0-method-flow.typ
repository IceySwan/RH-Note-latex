#import "@preview/cetz:0.4.2"
#import "../styles/theme.typ": *

/// 全书方法路线图：Lax 对 → Jost → 散射 → RH → 重构 → 动力学
#let ch0-method-flow(unit: 0.92cm) = {
  [
    #set text(font: body-font, size: 8.2pt, fill: text-color, lang: "zh")
    #cetz.canvas(length: unit, {
      import cetz.draw: *

      set-style(content: (padding: 2pt), mark: (fill: text-color, stroke: text-color))

      let box(pos, w, h, fill, body) = {
        let (x, y) = pos
        rect((x - w / 2, y - h / 2), (x + w / 2, y + h / 2), radius: 0.10, fill: fill, stroke: 0.7pt + text-color)
        content(pos, anchor: "center", body)
      }
      let arrow(a, b, label: none, label-pos: none) = {
        line(a, b, stroke: 0.9pt + text-color, mark: (end: ">", length: 0.16, width: 0.12))
        if label != none {
          content(label-pos, anchor: "center", text(size: 7.2pt, fill: luma(90), label))
        }
      }

      let c1 = rgb("#f6d5da")
      let c2 = rgb("#d3e7f7")
      let c3 = rgb("#e8f0d8")

      box((-4.85, 2.15), 2.35, 1.10, c1, [Lax 对 / 零曲率 $U, V$])
      box((-1.85, 2.15), 2.35, 1.10, c1, [Jost 解 / Volterra $J_plus.minus$])
      box((1.15, 2.15), 2.35, 1.10, c2, [散射数据 $S(z)$])
      box((4.15, 2.15), 2.35, 1.10, c2, [RH 问题 $P_plus.minus, G$])
      box((4.15, 0.00), 2.35, 1.10, c3, [零点消去 / 正则化 $Gamma$])
      box((1.15, -2.05), 2.35, 1.10, c3, [位势重构 $q(x,t)$])
      box((-1.85, -2.05), 2.35, 1.10, c1, [孤子动力学 $eta, xi, c$])

      arrow((-3.65, 2.15), (-3.10, 2.15), label: [衰减], label-pos: (-3.38, 2.48))
      arrow((-0.65, 2.15), (0.00, 2.15), label: [解析性], label-pos: (-0.33, 2.48))
      arrow((2.35, 2.15), (2.95, 2.15), label: [跳跃], label-pos: (2.65, 2.48))
      arrow((4.15, 1.60), (4.15, 0.58), label: [简单零点], label-pos: (4.72, 1.09))
      arrow((4.15, -0.58), (4.15, -1.50), label: [$det M != 0$], label-pos: (4.78, -1.04))
      arrow((2.95, -2.05), (2.35, -2.05), label: [参数], label-pos: (2.65, -1.72))

      content((-4.85, 0.35), anchor: "center", text(size: 7.0pt, fill: luma(105))[输入：方程、边界条件、对称性])
      content((1.15, -0.40), anchor: "center", text(size: 7.0pt, fill: luma(105))[输出：孤子参数与波形])
    })
  ]
}