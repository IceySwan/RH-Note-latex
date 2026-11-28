#import "@preview/cetz:0.4.2"
#import "../styles/theme.typ": *

/// 第 2 章谱平面：C±、实轴跳跃曲线、简单零点 z_j 与 z_j*
#let ch2-spectral-plane(unit: 1.0cm) = {
  [
    #set text(font: body-font, size: 8.2pt, fill: text-color, lang: "zh")
    #cetz.canvas(length: unit, {
      import cetz.draw: *

      set-style(content: (padding: 2pt), mark: (fill: text-color, stroke: text-color))

      let xmin = -4.2
      let xmax = 4.2
      let ymax = 2.7
      let dplus = rgb("#f6d5da")
      let dminus = rgb("#d3e7f7")

      rect((xmin, 0), (xmax, ymax), fill: dplus, stroke: none)
      rect((xmin, -ymax), (xmax, 0), fill: dminus, stroke: none)

      line((xmin - 0.2, 0), (xmax + 0.35, 0), stroke: 0.9pt + text-color, mark: (end: ">", length: 0.16, width: 0.12))
      line((0, -ymax - 0.2), (0, ymax + 0.25), stroke: 0.9pt + text-color, mark: (end: ">", length: 0.16, width: 0.12))
      content((xmax + 0.45, 0), anchor: "west", $op("Re") z$)
      content((0, ymax + 0.35), anchor: "south", $op("Im") z$)

      content((-3.6, 2.25), text(size: 10pt, fill: alert-color.darken(25%), weight: "bold")[$C^+$])
      content((-3.6, -2.3), text(size: 10pt, fill: secondary-color.darken(25%), weight: "bold")[$C^-$])

      // 实轴上的双向箭头，表示跳跃曲线
      line((-2.9, 0.18), (-2.1, 0.18), stroke: 0.8pt + accent, mark: (end: ">", length: 0.12, width: 0.10))
      line((2.1, 0.18), (2.9, 0.18), stroke: 0.8pt + accent, mark: (start: ">", length: 0.12, width: 0.10))
      content((0, 0.30), anchor: "south", text(size: 7.5pt, fill: accent.darken(20%))[实轴跳跃曲线 $Sigma = RR$])

      let z1 = (1.35, 1.15)
      let z2 = (1.35, -1.15)
      circle(z1, radius: 0.06, fill: ink, stroke: 0.6pt + ink)
      circle(z2, radius: 0.06, fill: white, stroke: 0.6pt + ink)
      content((z1.at(0) + 0.15, z1.at(1) + 0.10), anchor: "south-west", $z_j in C^+$)
      content((z2.at(0) + 0.15, z2.at(1) - 0.10), anchor: "north-west", $z_j^* in C^-$)
      line(z1, z2, stroke: (paint: ink.lighten(30%), thickness: 0.6pt, dash: "dashed"))

      content((-3.55, 0.85), anchor: "west", text(size: 7.5pt)[$J_-$ 第一列、$J_+$ 第二列解析])
      content((-3.55, -0.85), anchor: "west", text(size: 7.5pt)[$J_-$ 第二列、$J_+$ 第一列解析])
      content((0.0, -2.35), anchor: "center", text(size: 7.2pt, fill: luma(95))[简单零点：$det P_+(z_j) = 0$; 共轭零点 $z_j^*$ 对应 $P_-$])
    })
  ]
}