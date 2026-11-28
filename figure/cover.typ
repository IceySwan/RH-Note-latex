#import "@preview/cetz:0.4.2"
#import "../styles/theme.typ": *

/// 封面主视觉：左上方展现 Riemann-Hilbert 复谱面与离散谱四元组对称结构，
/// 中下方以层叠孤子波包演化（致敬 Cover-wave）呈现可积系统的孤立子动力学。
#let rh-cover-art(width: 210mm, height: 150mm) = {
  let w-cm = width / 1cm
  let h-cm = height / 1cm

  let sky-top = rgb("#081c38")
  let sky-mid = rgb("#0d2c52")
  let sky-bot = rgb("#123c63")

  let wave-copper = rgb("#e6a870")
  let wave-ice = rgb("#6dbce8")
  let spec-cyan = rgb("#7ad4f7")
  let spec-gold = rgb("#f3c279")

  box(
    width: width,
    height: height,
    clip: true,
    fill: gradient.linear(sky-top, sky-mid, sky-bot, angle: 90deg),
    cetz.canvas(length: 1cm, {
      import cetz.draw: *

      // 锁定画布边框为精确页面顶部全出血尺寸
      rect((0, 0), (w-cm, h-cm), fill: none, stroke: none)

      // ----------------------------------------------------------
      // 1. 孤子波包层叠演化曲线 (NLS Breather / Wave-Packet Waterfall)
      // ----------------------------------------------------------
      let n-slices = 28
      let n-pts = 160
      let y-top-base = 8.10
      let y-step = 0.185
      let sech(u) = 1.0 / calc.cosh(u)

      for i in range(n-slices) {
        let s = i / (n-slices - 1)
        let y0 = y-top-base - i * y-step
        // 轻微横移与相位调制，使两端趋于平静而中心形成交织波包棱线
        let x-center = 13.10 - 0.72 * s
        let phase = 0.42 + 0.65 * s
        let amp = 2.38 * (0.86 + 0.14 * calc.sin(s * calc.pi))

        let pts = range(n-pts + 1).map(k => {
          let x = w-cm * k / n-pts
          let u = (x - x-center) / 1.08
          let env1 = sech(0.62 * u)
          let env2 = 0.38 * sech(0.72 * (u - 1.22))
          let wval = env1 * calc.cos(1.88 * u + phase) + env2 * calc.sin(1.45 * (u - 0.45) - 0.5 * phase)
          (x, y0 + amp * wval)
        })

        // 颜色由后排冷蓝渐变为前排暖铜金，呼应 Cover-wave 与 Logo 色系
        let col = color.mix(
          (wave-ice, (1 - s) * 45%),
          (wave-copper, (55% + s * 45%)),
        )
        let alpha = 42% + s * 46%
        let lw = 0.42pt + s * 0.28pt

        line(..pts, stroke: (paint: col.transparentize(100% - alpha), thickness: lw))
      }

      // ----------------------------------------------------------
      // 2. 左上方：Riemann-Hilbert 复谱面与对称四元组
      // ----------------------------------------------------------
      let cx = 4.95
      let cy = 10.45
      let r0 = 1.40

      // 柔和径向羽化光晕，无硬边界
      circle(
        (cx, cy),
        radius: 3.3,
        fill: gradient.radial(
          rgb("#1d5f94").transparentize(48%),
          rgb("#0d2c52").transparentize(100%),
        ),
        stroke: none,
      )

      // 复平面坐标轴 (Re z, Im z) 及局部连续谱定向
      let spec-axis-col = spec-cyan.transparentize(38%)
      let spec-mark = (fill: spec-axis-col, stroke: spec-axis-col, length: 0.13, width: 0.09)
      line((cx - 3.25, cy), (cx + 3.45, cy), stroke: 0.55pt + spec-axis-col, mark: (end: ">", ..spec-mark))
      line((cx, cy - 2.25), (cx, cy + 2.40), stroke: 0.55pt + spec-axis-col, mark: (end: ">", ..spec-mark))

      // 实轴定向小箭头 (D+ 恒在左侧)
      let dir-mark = (fill: spec-cyan.transparentize(20%), stroke: spec-cyan.transparentize(20%), length: 0.11, width: 0.10)
      line((cx - 2.55, cy), (cx - 2.30, cy), stroke: none, mark: (end: ">", ..dir-mark))
      line((cx - 0.80, cy), (cx - 0.60, cy), stroke: none, mark: (start: ">", ..dir-mark))
      line((cx + 0.60, cy), (cx + 0.80, cy), stroke: none, mark: (start: ">", ..dir-mark))
      line((cx + 2.30, cy), (cx + 2.55, cy), stroke: none, mark: (end: ">", ..dir-mark))

      // 支割圆周 C_0 : |z| = q_0
      circle((cx, cy), radius: r0, stroke: 1.05pt + spec-gold.transparentize(18%))
      let circ-mark = (fill: spec-gold.transparentize(12%), stroke: spec-gold.transparentize(12%), length: 0.12, width: 0.10)
      arc(
        (cx + r0 * calc.cos(65deg), cy + r0 * calc.sin(65deg)),
        start: 65deg,
        stop: 55deg,
        radius: r0,
        stroke: 1.05pt + spec-gold.transparentize(18%),
        mark: (end: ">", ..circ-mark),
      )
      arc(
        (cx + r0 * calc.cos(-65deg), cy + r0 * calc.sin(-65deg)),
        start: -65deg,
        stop: -55deg,
        radius: r0,
        stroke: 1.05pt + spec-gold.transparentize(18%),
        mark: (end: ">", ..circ-mark),
      )

      // 对称四元组位置
      let r-out = 2.42
      let phi = 33deg
      let r-in = r0 * r0 / r-out
      let dx-o = r-out * calc.cos(phi)
      let dy-o = r-out * calc.sin(phi)
      let dx-i = r-in * calc.cos(phi)
      let dy-i = r-in * calc.sin(phi)

      let p1 = (cx + dx-o, cy + dy-o) // z_n in D+
      let p2 = (cx + dx-o, cy - dy-o) // z_n* in D-
      let p3 = (cx - dx-i, cy + dy-i) // -q_0^2/z_n in D-
      let p4 = (cx - dx-i, cy - dy-i) // -q_0^2/z_n* in D+

      let sym-line = (paint: spec-cyan.transparentize(45%), thickness: 0.5pt, dash: "dashed")
      line(p1, p2, stroke: sym-line)
      line(p3, p4, stroke: sym-line)
      line(p1, p4, stroke: (paint: spec-gold.transparentize(50%), thickness: 0.5pt, dash: "densely-dashed"))
      bezier(p1, p3, (cx + 1.38, cy + 2.22), (cx - 0.15, cy + 2.05), stroke: sym-line)

      // 离散特征值发光点
      circle(p1, radius: 0.08, fill: spec-gold, stroke: 0.6pt + white)
      circle(p4, radius: 0.08, fill: spec-gold, stroke: 0.6pt + white)
      circle(p2, radius: 0.07, fill: sky-mid, stroke: 0.85pt + spec-cyan)
      circle(p3, radius: 0.07, fill: sky-mid, stroke: 0.85pt + spec-cyan)

      // 轻盈的数学注解与角标
      set-style(content: (padding: 2pt))
      content((cx + 3.52, cy), anchor: "west", text(size: 7pt, fill: spec-cyan.transparentize(22%))[$op("Re") z$])
      content((cx, cy + 2.46), anchor: "south", text(size: 7pt, fill: spec-cyan.transparentize(22%))[$op("Im") z$])
      content((p1.at(0) + 0.10, p1.at(1) + 0.05), anchor: "south-west", text(size: 7.5pt, fill: spec-gold)[$z_n$])
      content((p2.at(0) + 0.10, p2.at(1) - 0.05), anchor: "north-west", text(size: 7.5pt, fill: spec-cyan.transparentize(10%))[$z_n^*$])
      content((cx - 1.12, cy - 1.18), anchor: "north-east", text(size: 6.8pt, fill: spec-gold.transparentize(15%))[$Sigma = RR union C_0$])

      // ----------------------------------------------------------
      // 3. 顶部与底部精细数学水印装饰
      // ----------------------------------------------------------
      content(
        (1.8, h-cm - 1.10),
        anchor: "west",
        text(
          font: heading-font,
          size: 7.5pt,
          tracking: 1.5pt,
          fill: spec-cyan.transparentize(25%),
        )[RIEMANN–HILBERT METHOD · INTEGRABLE SOLITON SYSTEMS],
      )

      content(
        (1.8, 0.55),
        anchor: "west",
        text(
          size: 8.2pt,
          fill: rgb("#d8ecff").transparentize(28%),
        )[$M_-(x, t, z) = M_+(x, t, z) (I - G(x, t, z)), quad z in Sigma$],
      )

      content(
        (w-cm - 1.8, 0.55),
        anchor: "east",
        text(
          size: 8.2pt,
          fill: wave-copper.transparentize(20%),
        )[$upright(i) q_t + q_(x x) + 2 abs(q)^2 q = 0$],
      )
    }),
  )
}
