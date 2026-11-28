// Parse docs/label-style-audit.md mapping table and add manual overrides.
// Usage: node docs/build-label-map.js
const fs = require("fs");
const path = require("path");
const root = path.resolve(__dirname, "..");
const audit = fs.readFileSync(path.join(root, "docs", "label-style-audit.md"), "utf8");
const lines = audit.split(/\r?\n/);
const map = {};
for (const line of lines) {
  const m = line.match(/^\|\s*\d+\s*\|\s*`([^`]+)`\s*\|.*?\|\s*(必须改名|建议改名|保持|合并)\s*\|\s*`([^`]+)`\s*\|/);
  if (!m) continue;
  const [, oldName, decision, newName] = m;
  if (decision === "保持" || newName === "—") continue;
  map[oldName] = newName;
}
// Manual overrides for labels added during parallel editing (not in the audit table).
const overrides = {
  "ch2-eq-conjugated-kernel": "ch2-eq-Jost-volterra-kernel",
  "ch2-eq-det-R": "ch2-eq-soliton-bordered-determinant",
  "ch2-eq-det-R-j": "ch2-eq-soliton-determinant-j",
  "ch2-eq-Gamma-det": "ch2-eq-Gamma-determinant",
  "ch2-eq-J-symmetry": "ch2-eq-Jost-symmetry",
  "ch2-eq-jump-G": "ch2-eq-RHP-jump-matrix",
  "ch2-eq-M-soliton": "ch2-eq-soliton-M",
  "ch2-eq-N-soliton-final": "ch2-eq-NLS-soliton-final",
  "ch2-eq-Neumann-series": "ch2-eq-Neumann-term",
  "ch2-eq-P-def": "ch2-eq-RHP-P-definition",
  "ch2-eq-Plemelj": "ch2-eq-Plemelj-scalar",
  "ch2-eq-q-from-J1": "ch2-eq-potential-from-J1",
  "ch2-eq-q-from-P": "ch2-eq-potential-from-P",
  "ch2-eq-q-reconstruct-J": "ch2-eq-potential-reconstruct",
  "ch2-eq-simple-zero-limit": "ch2-eq-zero-limit",
  "ch2-eq-Voltarra-mu-plus": "ch2-eq-Volterra-plus",
  "ch2-eq-w-evolution": "ch2-eq-kernel-w-evolution",
  "ch2-eq-wbar-evolution": "ch2-eq-kernel-wbar-evolution",
  "ch2-rem-bordered-det": "ch2-rem-bordered-determinant",
  "ch2-rem-gamma-N1": "ch2-rem-gamma-n1",
  "ch2-rem-N1-check": "ch2-rem-n1-check",
  "ch2-rem-ordered-integral": "ch2-rem-ordered-integral",
  "ch2-rem-uniform-expansion": "ch2-rem-uniform-expansion",
  "ch2-tab-analyticity": "ch2-tab-analyticity",
  "ch4-eq-inverse-xt-modulus": "ch4-eq-reverse-xt-modulus",
  "ch4-eq-inverse-xt-one-soliton": "ch4-eq-reverse-xt-one-soliton",
  "ch4-eq-jump-G-explicit": "ch4-eq-RHP-jump-explicit",
  "ch4-eq-Q-symmetry-M0": "ch4-eq-Q-symmetry",
  "ch4-eq-reverse-x-Lax-adjoint": "__DELETE_LABEL__",
  "ch4-eq-reverse-x-N-soliton": "ch4-eq-reverse-x-soliton",
  "ch4-eq-reverse-x-one-soliton": "ch4-eq-reverse-x-soliton-one",
  "ch5-eq-sym-scatter3": "ch5-eq-symmetry-scattering-3",
};
Object.assign(map, overrides);
fs.writeFileSync(path.join(root, "docs", "label-map.json"), JSON.stringify(map, null, 2) + "\n");
const conflicts = {};
for (const [oldName, newName] of Object.entries(map)) {
  (conflicts[newName] ||= []).push(oldName);
}
const dupTargets = Object.entries(conflicts).filter(([, v]) => v.length > 1);
console.log(`mapped ${Object.keys(map).length} labels; duplicate targets: ${dupTargets.length}`);
for (const [target, sources] of dupTargets) console.log(`  ${target} <- ${sources.join(", ")}`);