#import "/styles/lib.typ": appendix, frontmatter, mainmatter, math-note
#import "/figure/cover.typ": rh-cover-art
// #import "/figure/cover-rh-ist.typ": rh-ist-cover-art

#show: math-note.with(
  title: "Riemann-Hilbert 学习笔记",
  subtitle: "利用反散射数据对称关系初探局部与非局部动力系统",
  author: "Icey Swan",
  date: datetime.today(),
  version: "beta-0.3.6 | CC BY-NC-SA",
  //logo: image("figure/Logo.png", width: 32mm),
  cover: rh-cover-art(), // 如需切换为纯 RH & 反散射封面，取消第 3 行注释并改为 rh-ist-cover-art()
)
#set text(lang: "zh")
#frontmatter[
  #include "content/Ch0-preface.typ"
  #pagebreak()
  #outline(title: [目录], depth: 2, indent: auto)
]
#mainmatter[
  #include "content/Ch1-pre-knowledges.typ"
  #include "content/Ch2-RH-solve-ZC-NLS.typ"
  #include "content/Ch3-Inverse-space-time-NLS.typ"
  #include "content/Ch4-3d-Inverse-NLS.typ"
  #include "content/Ch5-NZC-NLS.typ"
]
#appendix[
  #include "content/Appendix-A-spectral-waveform.typ"
]
#bibliography("reference.bib", title: [参考文献])
