// ============================================================
// Theorem Environments Interface
// Decoupled from operators; wraps Theorion with clean academic styling
// ============================================================

#import "@preview/theorion:0.6.0": *
#import cosmos.fancy
#import cosmos.fancy: *
#import "theme.typ": heading-font, primary-color, secondary-color, tint

// 无边框轻量渲染器（用于 remark 与 note，兼容段落首行缩进与跨页断开）
#let _render-borderless(
  prefix: none,
  title: "",
  full-title: auto,
  accent: secondary-color,
  body,
) = {
  block(
    width: 100%,
    breakable: true,
    inset: (top: 0.25em, bottom: 0.25em),
    {
      if full-title != "" {
        text(font: heading-font, weight: "semibold", fill: accent)[#full-title.]
        h(0.5em)
      }
      body
    },
  )
  context {
    let b = par(box())
    b
    v(-measure(b + b).height)
  }
}

// 允许所有带框定理类环境跨页断行 (breakable: true)
#let theorem = fancy.theorem.with(breakable: true)
#let theorem-box = fancy.theorem-box.with(breakable: true)
#let lemma = fancy.lemma.with(breakable: true)
#let lemma-box = fancy.lemma-box.with(breakable: true)
#let corollary = fancy.corollary.with(breakable: true)
#let corollary-box = fancy.corollary-box.with(breakable: true)
#let axiom = fancy.axiom.with(breakable: true)
#let axiom-box = fancy.axiom-box.with(breakable: true)
#let postulate = fancy.postulate.with(breakable: true)
#let postulate-box = fancy.postulate-box.with(breakable: true)
#let definition = fancy.definition.with(breakable: true)
#let definition-box = fancy.definition-box.with(breakable: true)
#let proposition = fancy.proposition.with(breakable: true)
#let proposition-box = fancy.proposition-box.with(breakable: true)
#let assumption = fancy.assumption.with(breakable: true)
#let assumption-box = fancy.assumption-box.with(breakable: true)
#let property = fancy.property.with(breakable: true)
#let property-box = fancy.property-box.with(breakable: true)
#let conjecture = fancy.conjecture.with(breakable: true)
#let conjecture-box = fancy.conjecture-box.with(breakable: true)
#let example = fancy.example.with(breakable: true)
#let example-box = fancy.example-box.with(breakable: true)
#let exercise = fancy.exercise.with(breakable: true)
#let exercise-box = fancy.exercise-box.with(breakable: true)
#let problem = fancy.problem.with(breakable: true)
#let problem-box = fancy.problem-box.with(breakable: true)
#let emph-block = cosmos.default.emph-block.with(breakable: true)

// remark 与 note 改用无边框且无编号模式
#let (remark-counter, remark-box, _remark, show-remark) = make-frame(
  "remark",
  theorion-i18n-map.at("remark"),
  counter: theorem-counter,
  render: _render-borderless.with(accent: secondary-color),
)
#let remark = remark-box.with(outlined: false)

#let (note-counter, note-box, _note, show-note) = make-frame(
  "note",
  theorion-i18n-map.at("note"),
  counter: theorem-counter,
  render: _render-borderless.with(accent: primary-color),
)
#let note = note-box.with(outlined: false)

/// Unified show rule that activates all Theorion environments
/// and our borderless remark/note environments.
#let show-theorems(body) = {
  show: show-theorion
  show: show-remark
  show: show-note
  body
}
