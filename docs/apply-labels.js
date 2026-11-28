// Apply docs/label-map.json to content/*.typ in a single exact-name pass.
// Usage: node docs/apply-labels.js [--dry-run]
const fs = require("fs");
const path = require("path");
const root = path.resolve(__dirname, "..");
const dry = process.argv.includes("--dry-run");
const mapArg = process.argv.find(a => a.startsWith("--map="));
const mapFile = mapArg ? mapArg.slice("--map=".length) : "docs/label-map.json";
const map = JSON.parse(fs.readFileSync(path.join(root, mapFile), "utf8"));
const files = fs.readdirSync(path.join(root, "content")).filter(f => f.endsWith(".typ"));
const esc = s => s.replace(/[.*+?^${}()|[\]\\]/g, "\\$&");
const names = Object.keys(map).sort((a, b) => b.length - a.length);
const nameAlt = names.map(esc).join("|");
const defRe = new RegExp(`<(${nameAlt})>`, "g");
const refRe = new RegExp(`@(${nameAlt})(?![A-Za-z0-9_\\-])`, "g");
let changed = 0, defs = 0, refs = 0;
for (const file of files) {
  const p = path.join(root, "content", file);
  const before = fs.readFileSync(p, "utf8");
  let nd = 0, nr = 0;
  let text = before.replace(defRe, (m, name) => {
    nd++;
    const target = map[name];
    return target === "__DELETE_LABEL__" ? "" : `<${target}>`;
  });
  text = text.replace(refRe, (m, name) => {
    nr++;
    return `@${map[name]}`;
  });
  defs += nd; refs += nr;
  if (text !== before) {
    changed++;
    if (!dry) fs.writeFileSync(p, text, "utf8");
    console.log(`${file}: defs ${nd}, refs ${nr}`);
  }
}
console.log(`${dry ? "[dry-run] " : ""}files changed: ${changed}; definitions renamed: ${defs}; @refs renamed: ${refs}`);

// Post-check on resulting text.
const all = {};
const refsAll = {};
for (const file of files) {
  let text = fs.readFileSync(path.join(root, "content", file), "utf8");
  if (dry) {
    text = text.replace(defRe, (m, name) => map[name] === "__DELETE_LABEL__" ? "" : `<${map[name]}>`)
               .replace(refRe, (m, name) => `@${map[name]}`);
  }
  // Definitions: skip <...> immediately preceded by ref( or link(
  for (const m of text.matchAll(/<([A-Za-z0-9][A-Za-z0-9:_\-\.]*)>/g)) {
    const pre = text.slice(Math.max(0, m.index - 6), m.index);
    if (/(?:ref|link)\($/.test(pre)) continue;
    (all[m[1]] ||= []).push(file);
  }
  for (const m of text.matchAll(/@([A-Za-z0-9][A-Za-z0-9:_\-\.]*)/g)) {
    let name = m[1];
    while ((name.endsWith(":") || name.endsWith(".")) && !all[name]) name = name.slice(0, -1);
    (refsAll[name] ||= []).push(file);
  }
}
const dups = Object.entries(all).filter(([, v]) => v.length > 1);
const dangling = Object.keys(refsAll).filter(k => !all[k] && !/^(ablowitz|Fan|Wang|YANG|icey|Night|Wu)/.test(k));
console.log(`labels: ${Object.keys(all).length}; duplicate definitions: ${dups.length}; dangling refs: ${dangling.length}`);
for (const [k, v] of dups) console.log(`  DUP ${k}: ${v.join(", ")}`);
for (const k of dangling) console.log(`  DANGLING ${k}`);